"""Certified existence proof for bd-reducers-of-fixation-exist (YES: 4-vertex weighted diamond).

Settles the open question of Allen et al. (PLoS Comput. Biol. 2020) in the affirmative:
Birth-death (Bd) reducers of fixation DO exist, already on N = 4 vertices with positive
symmetric integer edge weights.

Witness graph G = (V, E, w) on V = {0, 1, 2, 3} (weighted diamond K_4 minus edge {2, 3}):
    w(0, 1) = 6,   w(0, 2) = w(0, 3) = w(1, 2) = w(1, 3) = 1,   w(2, 3) = 0.
(Connected, symmetric, zero self-loops, positive integer weights on all 5 edges, non-isothermal
with vertex temperatures T_0 = T_1 = 7/4 and T_2 = T_3 = 1/4.)

Exact verification pipeline (100% pure Python stdlib exact rational/integer arithmetic, zero floats):
  1. Verifies graph symmetry, connectivity, positive edge weights, and non-isothermality.
  2. Solves the FULL 2^4 - 2 = 14-state raw Birth-death Moran harmonic balance system
     symbolically over Q(r) (no symmetry reduction assumed) to obtain exact coprime integer
     polynomials P_G(r), Q_G(r) in Z[r] with Phi_G(r) = P_G(r) / Q_G(r):
       P_G(r) = r^3 * (2005 + 7846 r + 13437 r^2 + 6928 r^3 + 2464 r^4)
       Q_G(r) = 2464 + 9392 r + 26042 r^2 + 27462 r^3 + 27462 r^4 + 26042 r^5 + 9392 r^6 + 2464 r^7.
  3. Independently solves the raw 14x14 exact Fraction linear system at 20 distinct positive
     rationals (10 in (0, 1) and 10 in (1, inf)) plus r = 1, verifying exact agreement with
     P_G(r) / Q_G(r) and Phi_G(1) = 1/4.
  4. Forms the exact difference Phi_0(r) - Phi_G(r) with Phi_0(r) = r^3 / (1 + r + r^2 + r^3),
     certifying the exact polynomial identity:
       Phi_0(r) - Phi_G(r) = 459 * r^3 * (r - 1)^2 * (1 + 7 r^2) / ((1 + r^2) * Q_G(r)).
  5. Certifies strict positivity of Q_G(r) > 0 for all r > 0 and of Phi_0(r) - Phi_G(r) > 0
     for all r in (0, 1) U (1, inf) via BOTH strictly positive polynomial coefficients AND
     exact primitive Sturm root counts (0 roots on (0, 1) and 0 roots on (1, inf)).

Prints progress to stderr and ONE final JSON line to stdout: {"interval": ["1", "1"]} (1 = Yes).
"""
import json
import sys
import time
from fractions import Fraction
from math import gcd

N = 4
WEIGHTS = [
    [0, 6, 1, 1],
    [6, 0, 1, 1],
    [1, 1, 0, 0],
    [1, 1, 0, 0],
]


# --- Exact polynomial & rational-function arithmetic over Q and Z ---------------------------

def ptrim_q(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def padd_q(a, b):
    L = max(len(a), len(b))
    r = [Fraction(0)] * L
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += x
    return ptrim_q(r)


def psub_q(a, b):
    L = max(len(a), len(b))
    r = [Fraction(0)] * L
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] -= x
    return ptrim_q(r)


def pmul_q(a, b):
    if not a or not b:
        return []
    r = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] += x * y
    return ptrim_q(r)


def pdivmod_q(a, b):
    a = ptrim_q(a)
    b = ptrim_q(b)
    db, lb = len(b) - 1, b[-1]
    if len(a) - 1 < db:
        return [], a
    q = [Fraction(0)] * (len(a) - db)
    while len(a) - 1 >= db and a:
        sh = len(a) - 1 - db
        c = a[-1] / lb
        q[sh] = c
        for j in range(db + 1):
            a[sh + j] -= c * b[j]
        a = ptrim_q(a)
    return ptrim_q(q), a


def pgcd_q(a, b):
    a = ptrim_q(a)
    b = ptrim_q(b)
    while b:
        _, r = pdivmod_q(a, b)
        a, b = b, r
    if a:
        lc = a[-1]
        a = [x / lc for x in a]
    return a


class RF:
    """Exact rational function over Q(r), kept in lowest terms with monic denominator."""
    __slots__ = ("n", "d")

    def __init__(self, n, d=None):
        n = ptrim_q(n)
        d = [Fraction(1)] if d is None else ptrim_q(d)
        assert d, "Zero denominator in RF"
        if not n:
            self.n, self.d = [], [Fraction(1)]
        else:
            g = pgcd_q(n, d)
            if len(g) > 1:
                n, _ = pdivmod_q(n, g)
                d, _ = pdivmod_q(d, g)
            lc = d[-1]
            self.n = [x / lc for x in n]
            self.d = [x / lc for x in d]

    def __add__(self, o):
        return RF(padd_q(pmul_q(self.n, o.d), pmul_q(o.n, self.d)), pmul_q(self.d, o.d))

    def __sub__(self, o):
        return RF(psub_q(pmul_q(self.n, o.d), pmul_q(o.n, self.d)), pmul_q(self.d, o.d))

    def __mul__(self, o):
        return RF(pmul_q(self.n, o.n), pmul_q(self.d, o.d))

    def __truediv__(self, o):
        assert not o.is_zero()
        return RF(pmul_q(self.n, o.d), pmul_q(self.d, o.n))

    def is_zero(self):
        return not self.n


def to_coprime_int_polys(num_q, den_q):
    lcm_d = 1
    for c in num_q + den_q:
        lcm_d = (lcm_d * c.denominator) // gcd(lcm_d, c.denominator)
    num_z = [c.numerator * (lcm_d // c.denominator) for c in num_q]
    den_z = [c.numerator * (lcm_d // c.denominator) for c in den_q]
    g = 0
    for c in num_z + den_z:
        g = gcd(g, abs(c))
    if g > 1:
        num_z = [c // g for c in num_z]
        den_z = [c // g for c in den_z]
    if den_z[-1] < 0:
        num_z = [-c for c in num_z]
        den_z = [-c for c in den_z]
    return num_z, den_z


def poly_trim_z(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_content_z(p):
    g = 0
    for c in p:
        g = gcd(g, abs(c))
        if g == 1:
            return 1
    return g


def poly_primitive_z(p):
    p = poly_trim_z(p)
    if not p:
        return []
    g = poly_content_z(p)
    return [c // g for c in p] if g > 1 else p


def poly_deriv_z(p):
    return poly_trim_z([i * p[i] for i in range(1, len(p))]) if len(p) > 1 else []


def poly_pseudo_rem_z(a, b):
    r = poly_trim_z(a)
    b = poly_trim_z(b)
    db, lb = len(b) - 1, b[-1]
    while len(r) - 1 >= db and r:
        sh = len(r) - 1 - db
        lr = r[-1]
        g = gcd(abs(lr), abs(lb))
        mul_r = abs(lb) // g
        mul_b = (lr // g) * (1 if lb > 0 else -1)
        for i in range(len(r)):
            r[i] *= mul_r
        for i in range(db + 1):
            r[i + sh] -= mul_b * b[i]
        r = poly_trim_z(r)
    return r


def poly_exact_div_z(a, b):
    r = poly_trim_z(a)
    b = poly_trim_z(b)
    da, db, lb = len(r) - 1, len(b) - 1, b[-1]
    q = [0] * (da - db + 1)
    for k in range(da - db, -1, -1):
        c = r[k + db]
        assert c % lb == 0
        qk = c // lb
        q[k] = qk
        if qk:
            for j in range(db + 1):
                r[k + j] -= qk * b[j]
    assert not poly_trim_z(r)
    return poly_trim_z(q)


def sturm_root_count_on_pos_interval(p_z, lo_frac, hi_frac):
    """Exact root count of squarefree integer polynomial p_z on (lo_frac, hi_frac),
    where hi_frac=None denotes +infinity."""
    p = poly_primitive_z(p_z)
    if p[-1] < 0:
        p = [-c for c in p]
    chain = [p, poly_primitive_z(poly_deriv_z(p))]
    while len(chain[-1]) > 1:
        rem = poly_pseudo_rem_z(chain[-2], chain[-1])
        assert rem, "Polynomial is not squarefree"
        neg_rem = [-c for c in rem]
        c = poly_content_z(neg_rem)
        chain.append([v // c for v in neg_rem] if c > 1 else neg_rem)
    assert len(chain[-1]) == 1 and chain[-1][0] != 0

    def eval_at(poly, x):
        if x is None:
            return poly[-1]  # sign at +infinity
        num, den = x.numerator, x.denominator
        d = len(poly) - 1
        acc = poly[d]
        dp = 1
        for k in range(d - 1, -1, -1):
            dp *= den
            acc = acc * num + poly[k] * dp
        return acc

    def variations(x):
        s = [1 if v > 0 else -1 for v in (eval_at(poly, x) for poly in chain) if v != 0]
        return sum(1 for i in range(len(s) - 1) if s[i] != s[i + 1])

    assert eval_at(p, lo_frac) != 0
    if hi_frac is not None:
        assert eval_at(p, hi_frac) != 0
    return variations(lo_frac) - variations(hi_frac)


def eval_poly_z_frac(p, x):
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + Fraction(c)
    return acc


# --- Graph & raw 2^N-state Birth-death Moran chain ------------------------------------------

def validate_graph(W):
    assert len(W) == N and all(len(row) == N for row in W)
    for i in range(N):
        assert W[i][i] == 0
        for j in range(N):
            assert W[i][j] == W[j][i] and W[i][j] >= 0
    # Connectivity BFS
    seen = {0}
    queue = [0]
    while queue:
        u = queue.pop()
        for v in range(N):
            if W[u][v] > 0 and v not in seen:
                seen.add(v)
                queue.append(v)
    assert len(seen) == N, "Graph is not connected"
    deg = [sum(row) for row in W]
    P = [[Fraction(W[u][v], deg[u]) for v in range(N)] for u in range(N)]
    temps = [sum(P[u][v] for u in range(N)) for v in range(N)]
    assert any(t != Fraction(1) for t in temps), "Graph is isothermal"
    return P, temps


def solve_full_bd_symbolic(P):
    """Solve the raw (2^N - 2) x (2^N - 2) Birth-death system symbolically over Q(r)."""
    T = (1 << N) - 2
    full = (1 << N) - 1
    M = [[RF([]) for _ in range(T + 1)] for _ in range(T)]
    for mask in range(1, full):
        idx = mask - 1
        for u in range(N):
            u_mut = (mask >> u) & 1
            for v in range(N):
                puv = P[u][v]
                if puv == 0:
                    continue
                if ((mask >> v) & 1) != u_mut:
                    w = RF([Fraction(0), puv]) if u_mut else RF([puv])
                    nmask = mask ^ (1 << v)
                    M[idx][idx] = M[idx][idx] + w
                    if nmask == full:
                        M[idx][T] = M[idx][T] + w
                    elif nmask > 0:
                        M[idx][nmask - 1] = M[idx][nmask - 1] - w
    for col in range(T):
        piv = next(r2 for r2 in range(col, T) if not M[r2][col].is_zero())
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [val / pv for val in M[col]]
        for r2 in range(T):
            if r2 != col and not M[r2][col].is_zero():
                fac = M[r2][col]
                M[r2] = [M[r2][j] - fac * M[col][j] for j in range(T + 1)]
    phi = RF([])
    for v in range(N):
        phi = phi + M[(1 << v) - 1][T]
    return phi * RF([Fraction(1, N)])


def solve_full_bd_at_rational(P, r_val):
    """Independent exact Fraction solve of the raw 14x14 Bd system at rational r_val."""
    T = (1 << N) - 2
    full = (1 << N) - 1
    M = [[Fraction(0)] * (T + 1) for _ in range(T)]
    for mask in range(1, full):
        idx = mask - 1
        for u in range(N):
            u_mut = (mask >> u) & 1
            fit = r_val if u_mut else Fraction(1)
            for v in range(N):
                puv = P[u][v]
                if puv == 0:
                    continue
                if ((mask >> v) & 1) != u_mut:
                    w = fit * puv
                    nmask = mask ^ (1 << v)
                    M[idx][idx] += w
                    if nmask == full:
                        M[idx][T] += w
                    elif nmask > 0:
                        M[idx][nmask - 1] -= w
    for col in range(T):
        piv = next(r2 for r2 in range(col, T) if M[r2][col] != 0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [val / pv for val in M[col]]
        for r2 in range(T):
            if r2 != col and M[r2][col] != 0:
                fac = M[r2][col]
                M[r2] = [M[r2][j] - fac * M[col][j] for j in range(T + 1)]
    return sum(M[(1 << v) - 1][T] for v in range(N)) / N


def main():
    t0 = time.monotonic()
    P, temps = validate_graph(WEIGHTS)
    print(f"Witness graph: N={N} weighted diamond w(0,1)=6, others=1; temperatures={[str(t) for t in temps]}",
          file=sys.stderr, flush=True)

    # 1. Exact symbolic solve of the full 14-state raw Bd chain over Q(r)
    phi_G = solve_full_bd_symbolic(P)
    PG, QG = to_coprime_int_polys(phi_G.n, phi_G.d)
    assert PG == [0, 0, 0, 2005, 7846, 13437, 6928, 2464]
    assert QG == [2464, 9392, 26042, 27462, 27462, 26042, 9392, 2464]
    print(f"Exact P_G(r) = {PG}", file=sys.stderr, flush=True)
    print(f"Exact Q_G(r) = {QG}", file=sys.stderr, flush=True)

    # 2. Independent exact Fraction verification at 21 distinct positive rationals
    test_rs = [
        Fraction(1, 100), Fraction(1, 20), Fraction(1, 7), Fraction(1, 3), Fraction(1, 2),
        Fraction(2, 3), Fraction(3, 4), Fraction(5, 6), Fraction(9, 10), Fraction(19, 20),
        Fraction(1, 1),
        Fraction(21, 20), Fraction(11, 10), Fraction(5, 4), Fraction(3, 2), Fraction(2, 1),
        Fraction(3, 1), Fraction(5, 1), Fraction(10, 1), Fraction(25, 1), Fraction(100, 1),
    ]
    for r_val in test_rs:
        phi_direct = solve_full_bd_at_rational(P, r_val)
        phi_rf = eval_poly_z_frac(PG, r_val) / eval_poly_z_frac(QG, r_val)
        assert phi_direct == phi_rf
        phi_0_val = (r_val ** 3) / (1 + r_val + r_val ** 2 + r_val ** 3)
        if r_val == 1:
            assert phi_direct == Fraction(1, N) and phi_direct == phi_0_val
        else:
            assert phi_direct < phi_0_val, f"Not a reducer at r={r_val}"

    # 3. Exact algebraic certificate for Phi_0(r) - Phi_G(r) > 0 on (0, 1) U (1, inf)
    phi_0 = RF([Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
               [Fraction(1), Fraction(1), Fraction(1), Fraction(1)])
    diff_rf = phi_0 - phi_G
    ND, DD = to_coprime_int_polys(diff_rf.n, diff_rf.d)

    # Verify exact reduced denominator DD == (1 + r^2) * Q_G(r) (factor (1 + r) cancels from 1+r+r^2+r^3)
    expected_DD = [0] * (len(QG) + 2)
    for i, c in enumerate(QG):
        expected_DD[i] += c
        expected_DD[i + 2] += c
    assert DD == expected_DD
    # Verify positive denominator on all r > 0 (all strictly positive coefficients)
    assert all(c > 0 for c in QG) and all(c > 0 for c in DD)

    # Factor out r^3 * (r - 1)^2 from ND exactly:
    # r^3 * (r - 1)^2 = [0, 0, 0, 1, -2, 1]
    rem_factor = poly_exact_div_z(ND, [0, 0, 0, 1, -2, 1])
    assert rem_factor == [459, 0, 3213]  # 459 * (1 + 7 r^2)
    assert all(c >= 0 for c in rem_factor) and rem_factor[0] > 0 and rem_factor[-1] > 0

    # Double-check with exact Sturm root counts on (0, 1) and (1, +inf)
    assert sturm_root_count_on_pos_interval(rem_factor, Fraction(0), Fraction(1)) == 0
    assert sturm_root_count_on_pos_interval(rem_factor, Fraction(1), None) == 0
    assert sturm_root_count_on_pos_interval(QG, Fraction(0), Fraction(1)) == 0
    assert sturm_root_count_on_pos_interval(QG, Fraction(1), None) == 0
    assert eval_poly_z_frac(rem_factor, Fraction(1, 2)) > 0
    assert eval_poly_z_frac(rem_factor, Fraction(2)) > 0

    dt = time.monotonic() - t0
    print(
        f"Certified exact Bd reducer on N={N} vertices: "
        f"Phi_0(r) - Phi_G(r) = 459*r^3*(r-1)^2*(1+7r^2) / ((1+r^2)*Q_G(r)) > 0 for all r>0, r!=1 ({dt:.3f}s)",
        file=sys.stderr, flush=True,
    )
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    main()
