"""Certified enclosure for bd-reducers-of-fixation-exist
(https://lefttosolve.com/biology/p/bd-reducers-of-fixation-exist).

Proves existence ("1" = yes) by exhibiting two explicit 4-vertex connected
undirected graphs with positive symmetric integer edge weights:
  1. Primary 5-edge diamond: W5 = [[0,2,4,21],[2,0,0,4],[4,0,0,2],[21,4,2,0]]
  2. Strictly positive complete K4: W6 = [[0,20,40,80],[20,0,3,40],[40,3,0,20],[80,40,20,0]]

Uses ONLY Python 3.12 standard library exact arithmetic (fractions.Fraction and
exact polynomial algebra in Q[r] / Z[r]; zero floating-point operations):
  - Reconstructs all 14 unreduced transient absorption probabilities x_s(r) in Q(r).
  - Substitutes x_1(r)..x_14(r) directly back into all 14 unreduced Birth-death
    Markov Bellman equations in Q(r) and asserts exact zero residual.
  - Cross-checks Phi_G(r) against fresh unreduced 14-state exact Fraction solves
    at 20 distinct rational fitness values r in [1/1000, 1000].
  - Factors Phi_0(r) - Phi_G(r) = r^3 * (r - 1)^2 * P(r) / Q(r) in Z[r] and
    certifies P(r) > 0 and Q(r) > 0 for all r > 0 by BOTH strict positive
    coefficients and exact Sturm sequences on (0, +inf).

Prints ONE JSON line last to stdout: {"interval": ["1", "1"]}.
"""

import json
import math
import sys
from fractions import Fraction


# =============================================================================
# 1. Exact Polynomial Arithmetic over Q[r] (Pure Standard Library)
#    Polynomials are lists [c_0, c_1, ..., c_d] of Fractions for sum c_k r^k.
# =============================================================================

def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p if p else [Fraction(0)]


def poly_is_zero(p):
    p = poly_trim(p)
    return len(p) == 1 and p[0] == 0


def poly_deg(p):
    p = poly_trim(p)
    return -1 if poly_is_zero(p) else len(p) - 1


def poly_add(a, b):
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] += b[i]
    return poly_trim(out)


def poly_sub(a, b):
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] -= b[i]
    return poly_trim(out)


def poly_neg(a):
    return poly_trim([-c for c in a])


def poly_mul(a, b):
    if poly_is_zero(a) or poly_is_zero(b):
        return [Fraction(0)]
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca == 0:
            continue
        for j, cb in enumerate(b):
            if cb != 0:
                out[i + j] += ca * cb
    return poly_trim(out)


def poly_scale(a, s):
    return poly_trim([c * s for c in a])


def poly_divmod(a, b):
    a = poly_trim(a)
    b = poly_trim(b)
    if poly_is_zero(b):
        raise ZeroDivisionError("Polynomial division by zero")
    db = poly_deg(b)
    if poly_deg(a) < db:
        return [Fraction(0)], a
    rem = list(a)
    q = [Fraction(0)] * (len(a) - db)
    lead_b = b[-1]
    for k in range(len(a) - 1, db - 1, -1):
        if rem[k] != 0:
            coeff = rem[k] / lead_b
            q[k - db] = coeff
            for j in range(db + 1):
                rem[k - db + j] -= coeff * b[j]
    return poly_trim(q), poly_trim(rem)


def poly_gcd(a, b):
    a, b = poly_trim(a), poly_trim(b)
    while not poly_is_zero(b):
        _, r = poly_divmod(a, b)
        a, b = b, r
    if not poly_is_zero(a):
        a = poly_scale(a, Fraction(1) / a[-1])
    return a


def poly_deriv(p):
    p = poly_trim(p)
    if len(p) <= 1:
        return [Fraction(0)]
    return poly_trim([p[i] * i for i in range(1, len(p))])


def poly_eval(p, x):
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_to_primitive_int(p):
    p = poly_trim(p)
    lcm_d = 1
    for c in p:
        lcm_d = math.lcm(lcm_d, c.denominator)
    ints = [int(c * lcm_d) for c in p]
    g = 0
    for v in ints:
        g = math.gcd(g, abs(v))
    if g > 1:
        ints = [v // g for v in ints]
    return ints


def sturm_roots_on_open_pos_inf(p):
    """Exact Sturm's theorem counting distinct real roots of p in (0, +inf), assuming p(0) != 0."""
    p = poly_trim(p)
    assert poly_eval(p, Fraction(0)) != 0, "Divide out factor r before Sturm on (0, +inf)"
    dp = poly_deriv(p)
    g = poly_gcd(p, dp)
    p0, rem = poly_divmod(p, g)
    assert poly_is_zero(rem)
    p1 = poly_deriv(p0)

    chain = [p0]
    if not poly_is_zero(p1):
        chain.append(p1)
        while True:
            _, r = poly_divmod(chain[-2], chain[-1])
            if poly_is_zero(r):
                break
            r_neg = poly_neg(r)
            lead_abs = abs(r_neg[-1])
            chain.append(poly_scale(r_neg, Fraction(1) / lead_abs))

    def sign_variations(signs):
        nz = [s for s in signs if s != 0]
        return sum(1 for i in range(len(nz) - 1) if nz[i] * nz[i + 1] < 0)

    def sgn(v):
        return 1 if v > 0 else (-1 if v < 0 else 0)

    signs_0_plus = []
    signs_pos_inf = []
    for q in chain:
        low = next((c for c in q if c != 0), Fraction(0))
        signs_0_plus.append(sgn(low))
        signs_pos_inf.append(sgn(q[-1]))
    return sign_variations(signs_0_plus) - sign_variations(signs_pos_inf)


# =============================================================================
# 2. Exact Rational Linear Solver & Rational Function Algebra in Q(r)
# =============================================================================

def frac_solve(A, b):
    n = len(b)
    mat = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = next(row for row in range(col, n) if mat[row][col] != 0)
        mat[col], mat[piv] = mat[piv], mat[col]
        pv = mat[col][col]
        mat[col] = [x / pv for x in mat[col]]
        for row in range(n):
            if row != col and mat[row][col] != 0:
                f = mat[row][col]
                mat[row] = [mat[row][c] - f * mat[col][c] for c in range(n + 1)]
    return [mat[i][n] for i in range(n)]


def rat_reduce(num, den):
    num, den = poly_trim(num), poly_trim(den)
    if poly_is_zero(num):
        return [Fraction(0)], [Fraction(1)]
    g = poly_gcd(num, den)
    num, rem1 = poly_divmod(num, g)
    den, rem2 = poly_divmod(den, g)
    assert poly_is_zero(rem1) and poly_is_zero(rem2)
    lcm_d = 1
    for c in num + den:
        lcm_d = math.lcm(lcm_d, c.denominator)
    num_i = [int(c * lcm_d) for c in num]
    den_i = [int(c * lcm_d) for c in den]
    g_int = 0
    for v in num_i + den_i:
        g_int = math.gcd(g_int, abs(v))
    if g_int > 1:
        num_i = [v // g_int for v in num_i]
        den_i = [v // g_int for v in den_i]
    if sum(den_i) < 0:
        num_i = [-v for v in num_i]
        den_i = [-v for v in den_i]
    return [Fraction(v) for v in num_i], [Fraction(v) for v in den_i]


def rat_add(r1, r2):
    n1, d1 = r1
    n2, d2 = r2
    return rat_reduce(poly_add(poly_mul(n1, d2), poly_mul(n2, d1)), poly_mul(d1, d2))


def rat_sub(r1, r2):
    return rat_add(r1, (poly_neg(r2[0]), r2[1]))


def rat_mul(r1, r2):
    return rat_reduce(poly_mul(r1[0], r2[0]), poly_mul(r1[1], r2[1]))


def poly_from_shifted(coeffs_t):
    out = [Fraction(0)]
    r_minus_1 = [Fraction(-1), Fraction(1)]
    pwr = [Fraction(1)]
    for c in coeffs_t:
        if c != 0:
            out = poly_add(out, poly_scale(pwr, c))
        pwr = poly_mul(pwr, r_minus_1)
    return poly_trim(out)


# =============================================================================
# 3. Zero-Trust Unreduced 14-State Birth-Death Certifier for N=4
# =============================================================================

def certify_bd_reducer(W, label, require_complete=False):
    N = len(W)
    assert N == 4
    assert all(W[i][i] == 0 for i in range(N)), "Self-loops forbidden"
    assert all(W[i][j] == W[j][i] and W[i][j] >= 0 for i in range(N) for j in range(N))
    if require_complete:
        assert all(W[i][j] > 0 for i in range(N) for j in range(N) if i != j)

    # Connectivity check
    vis = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for v in range(N):
            if W[u][v] > 0 and v not in vis:
                vis.add(v)
                stack.append(v)
    assert len(vis) == N, "Graph must be connected"

    deg = [sum(row) for row in W]
    assert len(set(deg)) > 1, "Graph must be non-isothermal"

    P = [[Fraction(W[i][j], deg[i]) for j in range(N)] for i in range(N)]
    M = (1 << N) - 2  # 14 transient states
    all_mask = (1 << N) - 1

    def solve_unreduced_at_r(r_f):
        A = [[Fraction(0)] * M for _ in range(M)]
        b = [Fraction(0)] * M
        for s in range(1, all_mask):
            k = bin(s).count("1")
            F = r_f * k + (N - k)
            p_leave = Fraction(0)
            for i in range(N):
                p_rep = (r_f if ((s >> i) & 1) else Fraction(1)) / F
                for j in range(N):
                    if i == j or P[i][j] == 0:
                        continue
                    if ((s >> i) & 1) != ((s >> j) & 1):
                        prob = p_rep * P[i][j]
                        p_leave += prob
                        nxt = (s | (1 << j)) if ((s >> i) & 1) else (s & ~(1 << j))
                        if nxt == all_mask:
                            b[s - 1] += prob
                        elif nxt != 0:
                            A[s - 1][nxt - 1] -= prob
            A[s - 1][s - 1] = p_leave
        return frac_solve(A, b)

    # Reconstruct all 14 exact rational functions x_1(r), ..., x_14(r)
    r_pts = [Fraction(k) for k in range(1, 20)]
    X_pts = [solve_unreduced_at_r(rv) for rv in r_pts]
    x_rat = []
    for s_idx in range(M):
        ys = [X_pts[k][s_idx] for k in range(len(r_pts))]
        found = None
        for d_try in range(2, 9):
            nv = 2 * d_try + 1
            try:
                A_s = [
                    [((r_pts[i] - 1) ** k) for k in range(d_try + 1)]
                    + [-ys[i] * ((r_pts[i] - 1) ** k) for k in range(1, d_try + 1)]
                    for i in range(nv)
                ]
                sol = frac_solve(A_s, ys[:nv])
            except StopIteration:
                continue
            ok = True
            for i in range(nv, len(r_pts)):
                t = r_pts[i] - 1
                pv = sum(sol[k] * (t ** k) for k in range(d_try + 1))
                qv = Fraction(1) + sum(sol[d_try + k] * (t ** k) for k in range(1, d_try + 1))
                if qv == 0 or pv / qv != ys[i]:
                    ok = False
                    break
            if ok:
                num_p = poly_from_shifted(sol[: d_try + 1])
                den_p = poly_from_shifted([Fraction(1)] + sol[d_try + 1 :])
                found = rat_reduce(num_p, den_p)
                break
        assert found is not None, f"Failed to reconstruct x_{s_idx + 1}(r)"
        x_rat.append(found)

    # Zero-trust symbolic verification of ALL 14 unreduced Markov equations in Q(r)
    x_full = [([Fraction(0)], [Fraction(1)])] + x_rat + [([Fraction(1)], [Fraction(1)])]
    poly_r = [Fraction(0), Fraction(1)]
    poly_1 = [Fraction(1)]

    for s in range(1, all_mask):
        k = bin(s).count("1")
        F_poly = [Fraction(N - k), Fraction(k)]
        lhs = rat_mul((F_poly, poly_1), x_full[s])
        rhs = ([Fraction(0)], poly_1)
        prob_weight_check = [Fraction(0)]
        for i in range(N):
            fit_poly = poly_r if ((s >> i) & 1) else poly_1
            for j in range(N):
                if P[i][j] == 0:
                    continue
                term_w = poly_scale(fit_poly, P[i][j])
                prob_weight_check = poly_add(prob_weight_check, term_w)
                if ((s >> i) & 1) == ((s >> j) & 1):
                    nxt = s
                elif (s >> i) & 1:
                    nxt = s | (1 << j)
                else:
                    nxt = s & ~(1 << j)
                if not poly_is_zero(x_full[nxt][0]):
                    rhs = rat_add(rhs, rat_mul((term_w, poly_1), x_full[nxt]))
        assert poly_is_zero(poly_sub(prob_weight_check, F_poly)), f"Row {s} weights != F(s)"
        diff_eq = rat_sub(lhs, rhs)
        assert poly_is_zero(diff_eq[0]), f"Markov Bellman equation failed at state {s}"

    # Uniform initialization: Phi_G(r) = (1/4) * sum_{i=0..3} x_{1 << i}(r)
    phi_G = ([Fraction(0)], poly_1)
    for i in range(N):
        phi_G = rat_add(phi_G, x_full[1 << i])
    phi_G = rat_mul(([Fraction(1, N)], poly_1), phi_G)

    # Independent cross-check at 20 distinct rational r values
    test_rs = [
        Fraction(1, 1000), Fraction(1, 100), Fraction(1, 17), Fraction(1, 5), Fraction(1, 2),
        Fraction(7, 9), Fraction(99, 100), Fraction(101, 100), Fraction(5, 4), Fraction(3, 2),
        Fraction(7, 3), Fraction(5, 1), Fraction(13, 2), Fraction(29, 3), Fraction(50, 1),
        Fraction(100, 1), Fraction(1000, 1), Fraction(2, 7), Fraction(11, 13), Fraction(19, 17),
    ]
    for rv in test_rs:
        x_num = solve_unreduced_at_r(rv)
        phi_direct = sum(x_num[(1 << i) - 1] for i in range(N)) / N
        phi_sym_val = poly_eval(phi_G[0], rv) / poly_eval(phi_G[1], rv)
        assert phi_direct == phi_sym_val, f"Cross-check mismatch at r={rv}"
        phi_0_val = (rv ** 3) / (1 + rv + rv ** 2 + rv ** 3)
        assert phi_0_val - phi_direct > 0, f"Not strictly reducing at r={rv}"

    # Exact difference Phi_0(r) - Phi_G(r) = r^3 * (r - 1)^2 * P(r) / Q(r)
    phi_0 = ([Fraction(0), Fraction(0), Fraction(0), Fraction(1)], [Fraction(1), Fraction(1), Fraction(1), Fraction(1)])
    num_p, den_p = rat_sub(phi_0, phi_G)
    factor_r3_rm1sq = poly_mul(
        [Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
        [Fraction(1), Fraction(-2), Fraction(1)],
    )
    core_num, rem = poly_divmod(num_p, factor_r3_rm1sq)
    assert poly_is_zero(rem), "r^3 * (r - 1)^2 does not divide numerator"

    # Positivity certificate 1: all coefficients positive
    core_ints = poly_to_primitive_int(core_num)
    den_ints = poly_to_primitive_int(den_p)
    assert all(c >= 0 for c in core_ints) and core_ints[0] > 0 and core_ints[-1] > 0
    assert all(c > 0 for c in den_ints)

    # Positivity certificate 2: exact Sturm sequences on (0, +inf)
    assert sturm_roots_on_open_pos_inf(core_num) == 0
    assert sturm_roots_on_open_pos_inf(den_p) == 0
    assert poly_eval(core_num, Fraction(1)) > 0
    assert poly_eval(den_p, Fraction(1)) > 0

    print(
        f"[VERIFIED] {label}: degs={deg}, core_num(low->high)={core_ints}, "
        f"den_deg={len(den_ints) - 1}, all_14_eqs=PASS, 20_rational_pts=PASS, sturm=0_roots",
        file=sys.stderr,
    )


def enclosure():
    """Return (lo, hi), exact rationals with lo <= quantity <= hi (1 = Bd reducer exists)."""
    # Witness 1: 4-vertex, 5-edge diamond with positive symmetric integer edge weights
    W5 = [
        [0,  2, 4, 21],
        [2,  0, 0,  4],
        [4,  0, 0,  2],
        [21, 4, 2,  0],
    ]
    certify_bd_reducer(W5, "5-edge diamond (21, 4, 2)", require_complete=False)

    # Witness 2: 4-vertex complete K4 with strictly positive symmetric integer weights on all 6 pairs
    W6 = [
        [0,  20, 40, 80],
        [20,  0,  3, 40],
        [40,  3,  0, 20],
        [80, 40, 20,  0],
    ]
    certify_bd_reducer(W6, "6-edge strictly positive K4 (80, 40, 20, 3)", require_complete=True)

    return Fraction(1), Fraction(1)


if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [str(Fraction(lo)), str(Fraction(hi))]}))
