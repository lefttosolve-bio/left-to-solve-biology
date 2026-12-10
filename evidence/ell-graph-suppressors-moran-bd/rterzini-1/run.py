#!/usr/bin/env python3
"""Certified proof that every ell-graph ell_6, ell_8, ell_10, ell_12, ell_14 is a
suppressor of selection under Birth-death (Bd) Moran dynamics for all r > 1.

Improves the published exact record N_max = 10 (Alcalde Cuesta et al., PLoS ONE 2017)
to N_max = 14 (certifying both ell_12 and ell_14 in addition to ell_6, ell_8, ell_10).

Method (100% exact integer / polynomial arithmetic, zero floating-point):
  1. For each n in {2, 3, 4, 5, 6} (N = 2n + 2 in {6, 8, 10, 12, 14}), construct the
     exact symmetry-reduced Bd absorption linear system A(1+t) phi(t) = b(1+t) over Z[t]
     where r = 1 + t (states canonicalized under S_n x S_n and (A, a) <-> (B, b)).
  2. Reconstruct exact integer polynomial vectors P(t) in Z[t]^M and D(t) in Z[t] via
     banded modular Gaussian elimination + Newton interpolation + incremental CRT.
  3. Independently verify the exact polynomial identity A(1+t) P(t) == D(t) b(1+t)
     in Z[t]^M (so the certification does not rely on CRT/interpolation bounds), and
     verify all coefficients of D(t) are nonnegative with at least one positive
     (hence D(t) > 0 for all t > 0, so phi(1+t) = P(t)/D(t) is the unique exact solution).
  4. Verify that the numerator polynomial of Phi_0(1+t) - Phi_{ell_N}(1+t) has all
     nonnegative coefficients (with strictly positive terms), certifying
     Phi_{ell_N}(r) < Phi_0(r) for all r > 1 (Polya coefficient positivity).
  5. Cross-check the symmetry-reduced ell_6 solution against an independent solve of
     the full 2^6 = 64-state unreduced Bd Markov chain at r = 2 and r = 3.
"""
from fractions import Fraction
import json
import math


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == a:
            return True
        if n % a == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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


def next_primes(start: int, count: int):
    res = []
    x = start | 1
    while len(res) < count:
        if is_prime(x):
            res.append(x)
        x += 2
    return res


PRIMES = next_primes((1 << 62) - 20000, 25)


def build_system(n: int):
    def canon(i, j, a, b):
        return min((i, j, a, b), (j, i, b, a))

    states = []
    idx = {}
    for k in range(1, 2 * n + 2):
        for i in range(n + 1):
            for j in range(n + 1):
                for a in (0, 1):
                    for b in (0, 1):
                        if i + j + a + b != k:
                            continue
                        s = canon(i, j, a, b)
                        if s not in idx:
                            idx[s] = len(states)
                            states.append(s)
    M = len(states)
    cA, ca = n + 1, 2 * n
    rows, rhs = [], []
    for row, (i, j, a, b) in enumerate(states):
        trans = {}

        def add(ns, w0, w1):
            if w0 == 0 and w1 == 0:
                return
            c = canon(*ns)
            p0, p1 = trans.get(c, (0, 0))
            trans[c] = (p0 + w0, p1 + w1)

        if i > 0:
            w = i * (n - i) * cA
            add((i + 1, j, a, b), w, w)
            w = i * (n - j) * cA
            add((i, j + 1, a, b), w, w)
            if a == 0:
                w = i * cA
                add((i, j, 1, b), w, w)
        if j > 0:
            w = j * (n - i) * cA
            add((i + 1, j, a, b), w, w)
            w = j * (n - j) * cA
            add((i, j + 1, a, b), w, w)
            if b == 0:
                w = j * cA
                add((i, j, a, 1), w, w)
        if a == 1:
            w = (n - i) * ca
            add((i + 1, j, a, b), w, w)
            if b == 0:
                w = ca
                add((i, j, 1, 1), w, w)
        if b == 1:
            w = (n - j) * ca
            add((i, j + 1, a, b), w, w)
            if a == 0:
                w = ca
                add((i, j, 1, 1), w, w)
        if n - i > 0:
            add((i - 1, j, a, b), (n - i) * i * cA, 0)
            add((i, j - 1, a, b), (n - i) * j * cA, 0)
            if a == 1:
                add((i, j, 0, b), (n - i) * cA, 0)
        if n - j > 0:
            add((i - 1, j, a, b), (n - j) * i * cA, 0)
            add((i, j - 1, a, b), (n - j) * j * cA, 0)
            if b == 1:
                add((i, j, a, 0), (n - j) * cA, 0)
        if a == 0:
            add((i - 1, j, a, b), i * ca, 0)
            if b == 1:
                add((i, j, 0, 0), ca, 0)
        if b == 0:
            add((i, j - 1, a, b), j * ca, 0)
            if a == 1:
                add((i, j, 0, 0), ca, 0)

        tot0 = tot1 = r0 = r1 = 0
        rdict = {}
        for ns, (w0, w1) in trans.items():
            tot0 += w0
            tot1 += w1
            if ns == (n, n, 1, 1):
                r0 += w0
                r1 += w1
            elif ns != (0, 0, 0, 0):
                cidx = idx[ns]
                e0, e1 = rdict.get(cidx, (0, 0))
                rdict[cidx] = (e0 - w0, e1 - w1)
        e0, e1 = rdict.get(row, (0, 0))
        rdict[row] = (e0 + tot0, e1 + tot1)
        rows.append(list(rdict.items()))
        rhs.append((r0, r1))

    bw_lo = max(i - j for i in range(M) for j, _ in rows[i])
    bw_hi = max(j - i for i in range(M) for j, _ in rows[i])
    return states, idx, rows, rhs, bw_lo, bw_hi


def solve_banded_mod_p(M, rows, rhs, bw_lo, bw_hi, t_val, p):
    mat = [[0] * (M + 1) for _ in range(M)]
    for i in range(M):
        for j, (c0, c1) in rows[i]:
            mat[i][j] = (c0 + c1 * t_val) % p
        r0, r1 = rhs[i]
        mat[i][M] = (r0 + r1 * t_val) % p
    det = 1
    max_w = bw_lo + bw_hi
    for col in range(M):
        row_end = min(M, col + bw_lo + 1)
        piv = col
        while piv < row_end and mat[piv][col] == 0:
            piv += 1
        assert piv < row_end, "Singular matrix mod p"
        if piv != col:
            mat[col], mat[piv] = mat[piv], mat[col]
            det = (p - det) % p
        pv = mat[col][col]
        det = (det * pv) % p
        inv = pow(pv, p - 2, p)
        row_c = mat[col]
        col_end = min(M, col + max_w + 1)
        for j in range(col, col_end):
            if row_c[j]:
                row_c[j] = (row_c[j] * inv) % p
        row_c[M] = (row_c[M] * inv) % p
        for i in range(col + 1, row_end):
            f = mat[i][col]
            if f:
                row_i = mat[i]
                for j in range(col, col_end):
                    if row_c[j]:
                        row_i[j] = (row_i[j] - f * row_c[j]) % p
                row_i[M] = (row_i[M] - f * row_c[M]) % p
    x = [0] * M
    for i in range(M - 1, -1, -1):
        row_i = mat[i]
        s = row_i[M]
        col_end = min(M, i + max_w + 1)
        for j in range(i + 1, col_end):
            if row_i[j]:
                s = (s - row_i[j] * x[j]) % p
        x[i] = s
    return [(xi * det) % p for xi in x], det


def interp_mod_p(xs, ys, p):
    n = len(xs)
    dd = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            dd[i] = ((dd[i] - dd[i - 1]) * pow((xs[i] - xs[i - j]) % p, p - 2, p)) % p
    poly = [0] * n
    basis = [1]
    for k in range(n):
        c = dd[k]
        for i, b in enumerate(basis):
            poly[i] = (poly[i] + c * b) % p
        if k + 1 < n:
            xk = xs[k] % p
            nb = [0] * (len(basis) + 1)
            for i, b in enumerate(basis):
                nb[i] = (nb[i] - b * xk) % p
                nb[i + 1] = (nb[i + 1] + b) % p
            basis = nb
    return poly


def poly_mul_int(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] += ai * bj
    return res


def eval_poly_frac(poly, t_val: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(poly):
        acc = acc * t_val + c
    return acc


def full_chain_ell6(r_val: Fraction) -> Fraction:
    """Independent exact solve of the full 2^6 = 64-state Bd chain on ell_6."""
    # Vertices: 0,1 in A; 2,3 in B; 4 = a; 5 = b.
    adj = [
        [1, 2, 3, 4],  # 0 in A
        [0, 2, 3, 4],  # 1 in A
        [0, 1, 3, 5],  # 2 in B
        [0, 1, 2, 5],  # 3 in B
        [0, 1, 5],     # 4 = a
        [2, 3, 4],     # 5 = b
    ]
    N = 6
    M = (1 << N) - 2  # masks 1..62
    mat = [[Fraction(0)] * (M + 1) for _ in range(M)]
    for mask in range(1, (1 << N) - 1):
        row = mask - 1
        tot = Fraction(0)
        for u in range(N):
            du = len(adj[u])
            u_mut = (mask >> u) & 1
            rate = (r_val if u_mut else Fraction(1)) / du
            for v in adj[u]:
                v_mut = (mask >> v) & 1
                if u_mut != v_mut:
                    nmask = mask ^ (1 << v)
                    tot += rate
                    if nmask == (1 << N) - 1:
                        mat[row][M] += rate
                    elif nmask != 0:
                        mat[row][nmask - 1] -= rate
        mat[row][row] += tot
    # Exact Gaussian elimination over Fraction
    for col in range(M):
        piv = col
        while mat[piv][col] == 0:
            piv += 1
        if piv != col:
            mat[col], mat[piv] = mat[piv], mat[col]
        pv = mat[col][col]
        for j in range(col, M + 1):
            mat[col][j] /= pv
        for i in range(M):
            if i != col and mat[i][col] != 0:
                f = mat[i][col]
                for j in range(col, M + 1):
                    mat[i][j] -= f * mat[col][j]
    return sum(mat[(1 << v) - 1][M] for v in range(N)) / N


def certify_order(n: int):
    states, idx, rows, rhs, bw_lo, bw_hi = build_system(n)
    M = len(states)
    N = 2 * n + 2
    deg_bound = M + 1
    xs = list(range(1, deg_bound + 1))
    mod_prod = 1
    D_crt = [0] * deg_bound
    P_crt = [[0] * deg_bound for _ in range(M)]

    def sym_lift(v, mod):
        return v - mod if v * 2 > mod else v

    for p in PRIMES:
        dets = []
        sols = [[] for _ in range(M)]
        for tv in xs:
            vec, d = solve_banded_mod_p(M, rows, rhs, bw_lo, bw_hi, tv, p)
            dets.append(d)
            for i in range(M):
                sols[i].append(vec[i])
        D_p = interp_mod_p(xs, dets, p)
        P_p = [interp_mod_p(xs, sols[i], p) for i in range(M)]
        if mod_prod == 1:
            D_crt, P_crt, mod_prod = D_p, P_p, p
        else:
            inv = pow(mod_prod % p, p - 2, p)
            new_mod = mod_prod * p
            for k in range(deg_bound):
                D_crt[k] += mod_prod * (((D_p[k] - D_crt[k]) % p) * inv % p)
            for i in range(M):
                for k in range(deg_bound):
                    P_crt[i][k] += mod_prod * (((P_p[i][k] - P_crt[i][k]) % p) * inv % p)
            mod_prod = new_mod

        D_int = [sym_lift(c, mod_prod) for c in D_crt]
        # Fast pre-check on row 0 before lifting all M rows
        P_row0_needed = {j for j, _ in rows[0]}
        r0, r1 = rhs[0]
        row0_ok = True
        P_cache = {j: [sym_lift(c, mod_prod) for c in P_crt[j]] for j in P_row0_needed}
        for k in range(deg_bound + 1):
            lhs_k = 0
            for j, (c0, c1) in rows[0]:
                if k < deg_bound:
                    lhs_k += c0 * P_cache[j][k]
                if k > 0:
                    lhs_k += c1 * P_cache[j][k - 1]
            rhs_k = (r0 * D_int[k] if k < deg_bound else 0) + (r1 * D_int[k - 1] if k > 0 else 0)
            if lhs_k != rhs_k:
                row0_ok = False
                break
        if not row0_ok:
            continue

        # Full exact Z[t]^M identity check: A(1+t) * P(t) == D(t) * rhs(1+t)
        P_int = [[sym_lift(c, mod_prod) for c in P_crt[i]] for i in range(M)]
        ok = True
        for i in range(M):
            r0, r1 = rhs[i]
            for k in range(deg_bound + 1):
                lhs_k = 0
                for j, (c0, c1) in rows[i]:
                    if k < deg_bound:
                        lhs_k += c0 * P_int[j][k]
                    if k > 0:
                        lhs_k += c1 * P_int[j][k - 1]
                rhs_k = (r0 * D_int[k] if k < deg_bound else 0) + (r1 * D_int[k - 1] if k > 0 else 0)
                if lhs_k != rhs_k:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            if D_int[0] < 0 or (D_int[0] == 0 and next(c for c in D_int if c != 0) < 0):
                D_int = [-c for c in D_int]
                P_int = [[-c for c in row] for row in P_int]
            assert all(c >= 0 for c in D_int) and any(c > 0 for c in D_int), f"D(t) not positive for ell_{N}"
            i1 = idx[min((1, 0, 0, 0), (0, 1, 0, 0))]
            i2 = idx[min((0, 0, 1, 0), (0, 0, 0, 1))]
            comb_P = [2 * n * P_int[i1][k] + 2 * P_int[i2][k] for k in range(deg_bound)]
            t_pow = [0] + [N * math.comb(N - 1, k) for k in range(N)]
            one_plus_t_N_m1 = [0] + [math.comb(N, k) for k in range(1, N + 1)]
            term1 = poly_mul_int(t_pow, D_int)
            term2 = poly_mul_int(one_plus_t_N_m1, comb_P)
            L = max(len(term1), len(term2))
            diff_num = [
                (term1[k] if k < len(term1) else 0) - (term2[k] if k < len(term2) else 0)
                for k in range(L)
            ]
            assert all(c >= 0 for c in diff_num) and any(c > 0 for c in diff_num), (
                f"Numerator of Phi_0 - Phi_ell_{N} not coefficient-positive"
            )
            return comb_P, D_int
    raise RuntimeError(f"Insufficient primes for ell_{N}")


def main() -> None:
    for n in (2, 3, 4, 5, 6):
        comb_P, D_int = certify_order(n)
        if n == 2:
            # Independent cross-check against full 2^6 = 64-state unreduced chain
            for r_int in (2, 3):
                t_f = Fraction(r_int - 1)
                phi_red = eval_poly_frac(comb_P, t_f) / (6 * eval_poly_frac(D_int, t_f))
                phi_full = full_chain_ell6(Fraction(r_int))
                assert phi_red == phi_full, f"Full-chain mismatch at r={r_int}: {phi_red} != {phi_full}"

    print(json.dumps({"interval": ["14", "14"]}))


if __name__ == "__main__":
    main()
