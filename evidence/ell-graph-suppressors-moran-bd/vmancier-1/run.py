"""Certified computation for ell-graph-suppressors-moran-bd.

Certifies that the ell-graphs ell_6, ell_8, ell_10, and ell_12 (all even orders
6 <= 2n+2 <= 12) are strict suppressors of selection for the Birth-death (Bd)
Moran process for all fitness values r > 1.

Method:
1. Build the exact symmetry-reduced Bd Moran Markov chain for ell_{2n+2} under
   permutations of A, permutations of B, and the swap (A, a) <-> (B, b).
   Clearing state-fitness and degree denominators yields a linear system
   (A0 + r*A1) x(r) = b0 + r*b1 with integer matrices A0, A1 and vectors b0, b1.
2. Reconstruct the exact integer polynomials den(r) = det(A(r)) and
   num(r) = det(A(r)) * (n*x_A(r) + x_a(r)) (so Phi_{ell_{2n+2}}(r) = num(r) / ((n+1)*den(r)))
   using modular Gaussian elimination at m+1 distinct integer points r = 2..m+2,
   Newton interpolation mod p, and Chinese Remainder Theorem (CRT) over 31-bit
   primes until the centered coefficients stabilize with a >40-bit safety margin.
3. Independently check num(r) / ((n+1)*den(r)) against a direct exact
   fractions.Fraction solve of the linear system at r = 3/2.
4. Compute the exact numerator and denominator of Phi_0(r) - Phi_{ell_{2n+2}}(r)
   after substituting r = 1 + t, divide out the common factor t (from r - 1),
   orient the denominator positively, and verify that all coefficients of both
   polynomials in t are non-negative (with at least one strictly positive).
   Hence Phi_0(r) - Phi_{ell_{2n+2}}(r) > 0 for every r > 1.

Prints {"interval": ["12", "12"]} on the last line.
Dependencies: Python 3.12 standard library only (no floats, no network).
"""
from fractions import Fraction
import json
from math import isqrt


def build_system(n):
    def canon(s):
        i, j, a, b = s
        s2 = (j, i, b, a)
        return s if s <= s2 else s2

    states = []
    idx = {}
    for i in range(n + 1):
        for j in range(n + 1):
            for a in (0, 1):
                for b in (0, 1):
                    c = canon((i, j, a, b))
                    if c not in idx:
                        if c == (0, 0, 0, 0) or c == (n, n, 1, 1):
                            continue
                        idx[c] = len(states)
                        states.append(c)

    states.sort(key=lambda s: (s[0] + s[1] + s[2] + s[3], s))
    idx = {s: k for k, s in enumerate(states)}
    m = len(states)

    A0 = [[0] * m for _ in range(m)]
    A1 = [[0] * m for _ in range(m)]
    b0 = [0] * m
    b1 = [0] * m

    scale_AB = n + 1
    scale_ab = 2 * n

    for row, (i, j, a, b) in enumerate(states):
        trans0, trans1 = {}, {}

        def add(d, ns, wt):
            if wt == 0:
                return
            c = canon(ns)
            if c == (i, j, a, b):
                return
            d[c] = d.get(c, 0) + wt

        # Reproduction from A (degree 2n)
        wA_m = i * scale_AB
        add(trans1, (i + 1, j, a, b), wA_m * (n - i))
        add(trans1, (i, j + 1, a, b), wA_m * (n - j))
        if a == 0:
            add(trans1, (i, j, 1, b), wA_m)
        wA_r = (n - i) * scale_AB
        add(trans0, (i - 1, j, a, b), wA_r * i)
        add(trans0, (i, j - 1, a, b), wA_r * j)
        if a == 1:
            add(trans0, (i, j, 0, b), wA_r)

        # Reproduction from B (degree 2n)
        wB_m = j * scale_AB
        add(trans1, (i + 1, j, a, b), wB_m * (n - i))
        add(trans1, (i, j + 1, a, b), wB_m * (n - j))
        if b == 0:
            add(trans1, (i, j, a, 1), wB_m)
        wB_r = (n - j) * scale_AB
        add(trans0, (i - 1, j, a, b), wB_r * i)
        add(trans0, (i, j - 1, a, b), wB_r * j)
        if b == 1:
            add(trans0, (i, j, a, 0), wB_r)

        # Reproduction from a (degree n+1)
        if a == 1:
            add(trans1, (i + 1, j, 1, b), scale_ab * (n - i))
            if b == 0:
                add(trans1, (i, j, 1, 1), scale_ab)
        else:
            add(trans0, (i - 1, j, 0, b), scale_ab * i)
            if b == 1:
                add(trans0, (i, j, 0, 0), scale_ab)

        # Reproduction from b (degree n+1)
        if b == 1:
            add(trans1, (i, j + 1, a, 1), scale_ab * (n - j))
            if a == 0:
                add(trans1, (i, j, 1, 1), scale_ab)
        else:
            add(trans0, (i, j - 1, a, 0), scale_ab * j)
            if a == 1:
                add(trans0, (i, j, 0, 0), scale_ab)

        A0[row][row] = sum(trans0.values())
        A1[row][row] = sum(trans1.values())
        for c, wt in trans0.items():
            if c == (n, n, 1, 1):
                b0[row] += wt
            elif c != (0, 0, 0, 0):
                A0[row][idx[c]] -= wt
        for c, wt in trans1.items():
            if c == (n, n, 1, 1):
                b1[row] += wt
            elif c != (0, 0, 0, 0):
                A1[row][idx[c]] -= wt

    return idx[canon((1, 0, 0, 0))], idx[canon((0, 0, 1, 0))], A0, A1, b0, b1


def det_and_solve_mod(A0, A1, b0, b1, r_val, p):
    m = len(b0)
    M = [
        [(A0[i][j] + r_val * A1[i][j]) % p for j in range(m)]
        + [(b0[i] + r_val * b1[i]) % p]
        for i in range(m)
    ]
    det = 1
    for col in range(m):
        piv = col
        while M[piv][col] == 0:
            piv += 1
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = (-det) % p
        pv = M[col][col]
        det = (det * pv) % p
        inv = pow(pv, p - 2, p)
        Mc = M[col]
        for j in range(col, m + 1):
            Mc[j] = (Mc[j] * inv) % p
        for row in range(m):
            if row != col and M[row][col] != 0:
                fac = M[row][col]
                Mr = M[row]
                for j in range(col, m + 1):
                    Mr[j] = (Mr[j] - fac * Mc[j]) % p
    return det, [M[i][m] for i in range(m)]


def solve_exact_fraction(A0, A1, b0, b1, r_val):
    m = len(b0)
    M = [
        [Fraction(A0[i][j]) + r_val * A1[i][j] for j in range(m)]
        + [Fraction(b0[i]) + r_val * b1[i]]
        for i in range(m)
    ]
    for col in range(m):
        piv = col
        while M[piv][col] == 0:
            piv += 1
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        Mc = M[col]
        for j in range(col, m + 1):
            Mc[j] /= pv
        for row in range(m):
            if row != col and M[row][col] != 0:
                fac = M[row][col]
                Mr = M[row]
                for j in range(col, m + 1):
                    Mr[j] -= fac * Mc[j]
    return [M[i][m] for i in range(m)]


def interpolate_newton_mod(xs, ys, p):
    k = len(xs)
    dd = list(ys)
    for j in range(1, k):
        for i in range(k - 1, j - 1, -1):
            dd[i] = ((dd[i] - dd[i - 1]) * pow((xs[i] - xs[i - j]) % p, p - 2, p)) % p
    res = [dd[k - 1]]
    for i in range(k - 2, -1, -1):
        nxt = [0] * (len(res) + 1)
        xi = (-xs[i]) % p
        for j, c in enumerate(res):
            nxt[j] = (nxt[j] + c * xi) % p
            nxt[j + 1] = (nxt[j + 1] + c) % p
        nxt[0] = (nxt[0] + dd[i]) % p
        res = nxt
    return res


def crt_pair(a1, m1, a2, m2):
    t = ((a2 - a1) * pow(m1 % m2, -1, m2)) % m2
    return a1 + m1 * t, m1 * m2


def centered(x, M):
    return x - M if 2 * x > M else x


def poly_eval_frac(coeffs, r_val):
    val = Fraction(0)
    for c in reversed(coeffs):
        val = val * r_val + c
    return val


def poly_trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def poly_mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] += ai * bj
    return poly_trim(res)


def poly_sub(a, b):
    L = max(len(a), len(b))
    res = [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(L)]
    return poly_trim(res)


def poly_sub_t(coeffs):
    """Substitute r = 1 + t into sum coeffs[k] * r^k."""
    cur = [coeffs[-1]]
    for k in range(len(coeffs) - 2, -1, -1):
        nxt = [0] * (len(cur) + 1)
        for j, c in enumerate(cur):
            nxt[j] += c
            nxt[j + 1] += c
        nxt[0] += coeffs[k]
        cur = nxt
    return poly_trim(cur)


def is_prime(x):
    if x < 2:
        return False
    if x % 2 == 0:
        return x == 2
    for d in range(3, isqrt(x) + 1, 2):
        if x % d == 0:
            return False
    return True


def next_primes(start, count):
    ps = []
    x = start
    while len(ps) < count:
        if is_prime(x):
            ps.append(x)
        x += 1
    return ps


def certify_order(n, max_primes=30):
    N = 2 * n + 2
    iA, ia, A0, A1, b0, b1 = build_system(n)
    m = len(b0)
    xs = list(range(2, m + 3))
    primes = next_primes(2000000000, max_primes)

    mod_prod = 1
    num_crt = [0] * (m + 1)
    den_crt = [0] * (m + 1)
    num_c = None
    den_c = None

    for p in primes:
        ys_den = []
        ys_num = []
        for rv in xs:
            d, sol = det_and_solve_mod(A0, A1, b0, b1, rv, p)
            nm = (d * (n * sol[iA] + sol[ia])) % p
            ys_den.append(d)
            ys_num.append(nm)
        pn = interpolate_newton_mod(xs, ys_num, p)
        pd = interpolate_newton_mod(xs, ys_den, p)
        if mod_prod == 1:
            num_crt = list(pn)
            den_crt = list(pd)
            mod_prod = p
        else:
            new_mod = mod_prod * p
            num_crt = [crt_pair(num_crt[k], mod_prod, pn[k], p)[0] for k in range(m + 1)]
            den_crt = [crt_pair(den_crt[k], mod_prod, pd[k], p)[0] for k in range(m + 1)]
            mod_prod = new_mod

        num_c = [centered(c, mod_prod) for c in num_crt]
        den_c = [centered(c, mod_prod) for c in den_crt]
        mx = max(max(abs(c) for c in num_c), max(abs(c) for c in den_c))
        if mx.bit_length() + 40 < mod_prod.bit_length():
            break
    else:
        raise RuntimeError(f"CRT did not stabilize for n={n}")

    # Independent exact Fraction verification at r = 3/2
    r_check = Fraction(3, 2)
    sol_check = solve_exact_fraction(A0, A1, b0, b1, r_check)
    phi_exact = (n * sol_check[iA] + sol_check[ia]) / (n + 1)
    phi_poly = poly_eval_frac(num_c, r_check) / ((n + 1) * poly_eval_frac(den_c, r_check))
    assert phi_exact == phi_poly, f"Mismatch at r=3/2 for n={n}"

    # Positivity certificate for Phi_0(1+t) - Phi_{ell_N}(1+t) > 0 for all t > 0
    p_rN_minus_rNm1 = [0] * (N + 1)
    p_rN_minus_rNm1[N - 1] = -(n + 1)
    p_rN_minus_rNm1[N] = (n + 1)
    p_rN_minus_1 = [0] * (N + 1)
    p_rN_minus_1[0] = -1
    p_rN_minus_1[N] = 1

    full_num_r = poly_sub(poly_mul(p_rN_minus_rNm1, den_c), poly_mul(p_rN_minus_1, num_c))
    full_num_t = poly_sub_t(full_num_r)
    full_den_r = poly_mul(p_rN_minus_1, den_c)
    full_den_t = poly_sub_t(full_den_r)

    z_n = 0
    while z_n < len(full_num_t) and full_num_t[z_n] == 0:
        z_n += 1
    z_d = 0
    while z_d < len(full_den_t) and full_den_t[z_d] == 0:
        z_d += 1
    z = min(z_n, z_d)
    full_num_t = full_num_t[z:]
    full_den_t = full_den_t[z:]

    if full_den_t[-1] < 0:
        full_num_t = [-c for c in full_num_t]
        full_den_t = [-c for c in full_den_t]

    assert all(c >= 0 for c in full_num_t) and any(c > 0 for c in full_num_t)
    assert all(c >= 0 for c in full_den_t) and any(c > 0 for c in full_den_t)
    return True


def main():
    n_max = 0
    for n in (2, 3, 4, 5):
        if certify_order(n):
            n_max = 2 * n + 2
    print(json.dumps({"interval": [str(n_max), str(n_max)]}))


if __name__ == "__main__":
    main()
