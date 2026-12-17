import json
import math
import time


def get_system(n):
    def canon(i, j, a, b):
        if i < j or (i == j and a < b):
            return (j, i, b, a)
        return (i, j, a, b)

    states = []
    idx = {}
    for i in range(n + 1):
        for j in range(n + 1):
            for a in (0, 1):
                for b in (0, 1):
                    c = canon(i, j, a, b)
                    if c not in idx:
                        idx[c] = len(states)
                        states.append(c)
    N = 2 * n + 2
    non_abs = [s for s in states if 0 < s[0] + s[1] + s[2] + s[3] < N]
    non_abs.sort(key=lambda s: (s[0] + s[1] + s[2] + s[3], s))
    na_idx = {s: idx_s for idx_s, s in enumerate(non_abs)}
    M = len(non_abs)
    block_end = [0] * (N + 2)
    for idx_s, s in enumerate(non_abs):
        k = s[0] + s[1] + s[2] + s[3]
        block_end[k] = idx_s + 1
    block_end[N] = M

    rows = []
    row_k = []
    for row, (i, j, a, b) in enumerate(non_abs):
        k = i + j + a + b
        row_k.append(k)
        trans_r, trans_1 = {}, {}

        def add(ns, wr, w1):
            c = canon(*ns)
            if c != (i, j, a, b):
                if wr:
                    trans_r[c] = trans_r.get(c, 0) + wr
                if w1:
                    trans_1[c] = trans_1.get(c, 0) + w1

        if i > 0:
            add((i + 1, j, a, b), i * (n - i) * (n + 1), 0)
            add((i, j + 1, a, b), i * (n - j) * (n + 1), 0)
            if a == 0:
                add((i, j, 1, b), i * (n + 1), 0)
        if n - i > 0:
            add((i - 1, j, a, b), 0, (n - i) * i * (n + 1))
            add((i, j - 1, a, b), 0, (n - i) * j * (n + 1))
            if a == 1:
                add((i, j, 0, b), 0, (n - i) * (n + 1))
        if j > 0:
            add((i + 1, j, a, b), j * (n - i) * (n + 1), 0)
            add((i, j + 1, a, b), j * (n - j) * (n + 1), 0)
            if b == 0:
                add((i, j, a, 1), j * (n + 1), 0)
        if n - j > 0:
            add((i - 1, j, a, b), 0, (n - j) * i * (n + 1))
            add((i, j - 1, a, b), 0, (n - j) * j * (n + 1))
            if b == 1:
                add((i, j, a, 0), 0, (n - j) * (n + 1))
        if a == 1:
            add((i + 1, j, 1, b), (n - i) * 2 * n, 0)
            if b == 0:
                add((i, j, 1, 1), 2 * n, 0)
        else:
            add((i - 1, j, 0, b), 0, i * 2 * n)
            if b == 1:
                add((i, j, 0, 0), 0, 2 * n)
        if b == 1:
            add((i, j + 1, a, 1), (n - j) * 2 * n, 0)
            if a == 0:
                add((i, j, 1, 1), 2 * n, 0)
        else:
            add((i, j - 1, a, 0), 0, j * 2 * n)
            if a == 1:
                add((i, j, 0, 0), 0, 2 * n)

        diag_r = sum(trans_r.values())
        diag_1 = sum(trans_1.values())
        row_entries = [(row, diag_r, diag_1)]
        rhs_r, rhs_1 = 0, 0
        for ns in set(trans_r.keys()) | set(trans_1.keys()):
            wr, w1 = trans_r.get(ns, 0), trans_1.get(ns, 0)
            k_ns = ns[0] + ns[1] + ns[2] + ns[3]
            if k_ns == N:
                rhs_r += wr
                rhs_1 += w1
            elif k_ns > 0:
                row_entries.append((na_idx[ns], -wr, -w1))
        rows.append((row_entries, rhs_r, rhs_1))

    return M, rows, na_idx[canon(1, 0, 0, 0)], na_idx[canon(0, 0, 1, 0)], row_k, block_end


def solve_det_and_num_mod_p(M, rows, idx_A, idx_a, n, r_val, p, row_k, block_end):
    mat = [[0] * (M + 1) for _ in range(M)]
    for i, (entries, rr, r1) in enumerate(rows):
        row_i = mat[i]
        for col, cr, c1 in entries:
            row_i[col] = (cr * r_val + c1) % p
        row_i[M] = (rr * r_val + r1) % p
    det = 1
    max_col = [block_end[min(len(block_end) - 1, row_k[i] + 1)] - 1 for i in range(M)]
    max_row_for_col = [block_end[min(len(block_end) - 1, row_k[i] + 1)] for i in range(M)]
    for col in range(M):
        r_lim = max_row_for_col[col]
        piv = -1
        for r_i in range(col, M):
            if mat[r_i][col]:
                piv = r_i
                break
        if piv == -1:
            return 0, 0
        if piv != col:
            mat[col], mat[piv] = mat[piv], mat[col]
            max_col[col], max_col[piv] = max_col[piv], max_col[col]
            det = p - det
        piv_val = mat[col][col]
        det = (det * piv_val) % p
        inv = pow(piv_val, p - 2, p)
        row_c = mat[col]
        mc = max_col[col]
        nz = [c for c in range(col + 1, mc + 1) if row_c[c]]
        limit = r_lim if piv < r_lim else M
        for r_i in range(col + 1, limit):
            if mat[r_i][col]:
                f = (mat[r_i][col] * inv) % p
                row_r = mat[r_i]
                row_r[col] = 0
                for c in nz:
                    row_r[c] = (row_r[c] - f * row_c[c]) % p
                row_r[M] = (row_r[M] - f * row_c[M]) % p
                if mc > max_col[r_i]:
                    max_col[r_i] = mc
    x = [0] * M
    for i in range(M - 1, -1, -1):
        s = mat[i][M]
        row_i = mat[i]
        for c in range(i + 1, max_col[i] + 1):
            if row_i[c]:
                s = (s - row_i[c] * x[c]) % p
        x[i] = (s * pow(row_i[i], p - 2, p)) % p
    num_sum = ((2 * n * x[idx_A] + 2 * x[idx_a]) % p) * det % p
    return det, num_sum


def hadamard_bound(M, rows, r_max, n):
    log2_b = math.log2(2 * n + 2) + 2.0
    for entries, rr, r1 in rows:
        s2 = (abs(rr) * r_max + abs(r1)) ** 2
        for col, cr, c1 in entries:
            s2 += (abs(cr) * r_max + abs(c1)) ** 2
        log2_b += 0.5 * math.log2(max(1, s2))
    return math.ceil(log2_b)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def get_primes(count):
    res = []
    cand = (1 << 61) - 1
    while len(res) < count:
        if is_prime(cand):
            res.append(cand)
        cand -= 2
    return res


def reconstruct_poly_int(xs, ys_per_prime, primes):
    P_tot = 1
    for p in primes:
        P_tot *= p
    inv_prods = []
    for p in primes:
        Mp = P_tot // p
        inv_prods.append((Mp, pow(Mp % p, p - 2, p)))
    K = len(xs)
    vals = []
    for j in range(K):
        acc = 0
        for t, p in enumerate(primes):
            Mp, inv = inv_prods[t]
            acc = (acc + ys_per_prime[t][j] * inv * Mp) % P_tot
        if acc > P_tot // 2:
            acc -= P_tot
        vals.append(acc)
    dd = list(vals)
    for j in range(1, K):
        for i in range(K - 1, j - 1, -1):
            num = dd[i] - dd[i - 1]
            den = xs[i] - xs[i - j]
            assert num % den == 0
            dd[i] = num // den
    poly = [dd[K - 1]]
    for i in range(K - 2, -1, -1):
        npoly = [0] * (len(poly) + 1)
        for idx_c, c in enumerate(poly):
            npoly[idx_c] -= c * xs[i]
            npoly[idx_c + 1] += c
        npoly[0] += dd[i]
        poly = npoly
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def poly_shift_plus_1(poly):
    cur = [0]
    for c in reversed(poly):
        ncur = [0] * (len(cur) + 1)
        for i, v in enumerate(cur):
            ncur[i] += v
            ncur[i + 1] += v
        ncur[0] += c
        cur = ncur
    while len(cur) > 1 and cur[-1] == 0:
        cur.pop()
    return cur


def certify_order(n):
    N = 2 * n + 2
    M, rows, idx_A, idx_a, row_k, block_end = get_system(n)
    bits = hadamard_bound(M, rows, M + 1, n)
    n_primes = math.ceil((bits + 2) / 60)
    primes = get_primes(n_primes)
    xs = list(range(1, M + 2))
    det_primes, num_primes = [], []
    for p in primes:
        dp, np_ = [], []
        for r in xs:
            d, nu = solve_det_and_num_mod_p(M, rows, idx_A, idx_a, n, r, p, row_k, block_end)
            dp.append(d)
            np_.append(nu)
        det_primes.append(dp)
        num_primes.append(np_)
    D_poly = reconstruct_poly_int(xs, det_primes, primes)
    N_poly = reconstruct_poly_int(xs, num_primes, primes)

    len_p = max(len(D_poly) + N - 1, len(N_poly) + N - 1)
    P_diff = [0] * len_p
    for i, c in enumerate(D_poly):
        P_diff[i + N - 1] += N * c
    for i, c in enumerate(N_poly):
        for j in range(N):
            P_diff[i + j] -= c
    while len(P_diff) > 1 and P_diff[-1] == 0:
        P_diff.pop()

    D_shift = poly_shift_plus_1(D_poly)
    P_shift = poly_shift_plus_1(P_diff)
    assert all(c >= 0 for c in D_shift) and any(c > 0 for c in D_shift), f"D(1+u) not positive for N={N}"
    assert all(c >= 0 for c in P_shift) and any(c > 0 for c in P_shift), f"P_diff(1+u) not positive for N={N}"
    return N, M, len(D_poly) - 1, len(P_shift) - 1


def main():
    t0 = time.time()
    max_N = 0
    for n in range(2, 10):
        N, M, deg_D, deg_P = certify_order(n)
        max_N = N
        print(f"Certified l_{N}: M={M}, deg(D)={deg_D}, deg(P_diff)={deg_P}, D(1+u)>0 & P_diff(1+u)>0 (elapsed {time.time()-t0:.1f}s)", flush=True)
    print(json.dumps({"interval": [str(max_N), str(max_N)]}))


if __name__ == "__main__":
    main()
