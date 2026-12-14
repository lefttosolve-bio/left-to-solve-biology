#!/usr/bin/env python3
"""Exact rational certification of 2n - 1 nondegenerate positive steady states
for the sequential distributive n-site phosphorylation/dephosphorylation network
for n = 5 (9 steady states, primary target), plus n = 6 (11) and n = 7 (13).

Zero floating-point trust: every check uses exact Python fractions.Fraction
interval arithmetic (standard library only).

For each n in {5, 6, 7}, given explicit positive rational rate constants (6n)
and three positive rational conservation totals (E_tot, F_tot, S_tot), this script:
  1. Verifies positivity of all 6n rate constants and 3 totals.
  2. Eliminates the steady-state equations + conservation laws to a univariate
     integer polynomial Q(u) in u = [E]/[F], checks squarefreeness gcd(Q, Q') = 1,
     and isolates all positive roots via an exact rational Sturm sequence.
  3. Independently certifies each of the 2n - 1 steady states directly on the
     3n-dimensional reduced mass-action ODE system F_red(z) = 0 on the
     stoichiometric compatibility class using the Krawczyk operator in exact
     rational interval arithmetic:
       - strict positivity of all 3n + 3 species concentrations over each box,
       - strict interior inclusion K(Z_k) subset int(Z_k),
       - weighted sup-norm contraction ||I - M_k J_red(Z_k)||_{w,inf} < 1
         (proving existence, uniqueness, and nonsingularity of J_red on Z_k),
       - pairwise disjointness of all 2n - 1 certified boxes.

Progress is written to stderr; the final stdout line is the exact JSON interval
for the primary n = 5 problem target: {"interval": ["9", "9"]}.
"""

from decimal import Decimal, getcontext
from fractions import Fraction
import json
import math
import sys

getcontext().prec = 75


# Explicit positive rational problem instances:
# For each step i = 0, ..., n - 1, rates[i] = (k1, k2, k3, l1, l2, l3) for:
#   S_i + E  --(k1)--> ES_i  --(k3)--> S_{i+1} + E,   ES_i    --(k2)--> S_i + E
#   S_{i+1} + F --(l1)--> FS_{i+1} --(l3)--> S_i + F, FS_{i+1} --(l2)--> S_{i+1} + F
INSTANCES = {
    5: {
        "rates": [
            ("12500/32241", "50000/212193", "50000/212193", "200000/894953", "2500000/53987", "2500000/53987"),
            ("200000/894953", "10000/229329", "10000/229329", "40000/23723", "100000/606589", "100000/606589"),
            ("40000/23723", "100/42249", "100/42249", "1000000/129149", "125/13161", "125/13161"),
            ("1000000/129149", "1000000/898523", "1000000/898523", "6250/3047", "10000000/520541", "10000000/520541"),
            ("6250/3047", "100000/126457", "100000/126457", "200000/27889", "200000/70449", "200000/70449"),
        ],
        "E_tot": "452829853/1000000",
        "F_tot": "1127797839/10000000",
        "S_tot": "5804161049/10000000",
    },
    6: {
        "rates": [
            ("50000000/59662471", "10000000/350480273", "10000000/350480273", "5000000/96952887", "10000000000/336672547", "10000000000/336672547"),
            ("5000000/96952887", "1000000/681747323", "1000000/681747323", "20000000000/128210217", "12500000/106611693", "12500000/106611693"),
            ("20000000000/128210217", "200/3881987", "200/3881987", "25000000/64425823", "500000/119988507", "500000/119988507"),
            ("25000000/64425823", "125000/115227647", "125000/115227647", "200000000/182546919", "1000000/11320861", "1000000/11320861"),
            ("200000000/182546919", "25000/150914597", "25000/150914597", "10000000/360074013", "1000000/74086943", "1000000/74086943"),
            ("10000000/360074013", "12500/18540753", "12500/18540753", "20000000000/604895119", "1250000/22936437", "1250000/22936437"),
        ],
        "E_tot": "285693956463/10000000",
        "F_tot": "3532965702947/10000000000",
        "S_tot": "290409275183983/10000000000",
    },
    7: {
        "rates": [
            ("2000000000/420653641", "10000000/181739609", "10000000/181739609", "500000/130305469", "5000000000/286583259", "5000000000/286583259"),
            ("500000/130305469", "100000/113080451", "100000/113080451", "50000000000/67278669", "10000000/256962359", "10000000/256962359"),
            ("50000000000/67278669", "5000000/460635881", "5000000/460635881", "200000000000/270289071", "20000000/43719369", "20000000/43719369"),
            ("200000000000/270289071", "10000000/43742749", "10000000/43742749", "8000000/8778011", "10000000000/102706401", "10000000000/102706401"),
            ("8000000/8778011", "2000/26734657", "2000/26734657", "500000000/144841117", "1000000/304285697", "1000000/304285697"),
            ("500000000/144841117", "10000000/290687261", "10000000/290687261", "2000000/894627357", "500000000/6624607", "500000000/6624607"),
            ("2000000/894627357", "100000000/461141621", "100000000/461141621", "400000000/74218349", "1000000000/122637257", "1000000000/122637257"),
        ],
        "E_tot": "1464748856431/100000000",
        "F_tot": "3333713751129/10000000000",
        "S_tot": "1639828017906437/100000000000",
    },
}


def require(cond, msg):
    """Unconditional proof obligation check (never stripped by python -O)."""
    if not cond:
        raise RuntimeError(msg)


class Iv:
    """Exact closed rational interval [lo, hi] using fractions.Fraction."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = lo if isinstance(lo, Fraction) else Fraction(lo)
        self.hi = self.lo if hi is None else (hi if isinstance(hi, Fraction) else Fraction(hi))
        if self.lo > self.hi:
            raise ValueError("Invalid interval: lo > hi")

    def __add__(self, o):
        if not isinstance(o, Iv):
            o = Iv(o)
        return Iv(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o):
        if not isinstance(o, Iv):
            o = Iv(o)
        return Iv(self.lo - o.hi, self.hi - o.lo)

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __mul__(self, o):
        if not isinstance(o, Iv):
            o = Iv(o)
        ps = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Iv(min(ps), max(ps))

    def __truediv__(self, o):
        if not isinstance(o, Iv):
            o = Iv(o)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("Interval division by zero")
        return self * Iv(Fraction(1, 1) / o.hi, Fraction(1, 1) / o.lo)

    def __pow__(self, k):
        if not isinstance(k, int) or isinstance(k, bool) or k < 0:
            raise ValueError("Interval power requires a nonnegative integer exponent")
        if k == 0:
            return Iv(1)
        if self.lo >= 0:
            return Iv(self.lo ** k, self.hi ** k)
        res = Iv(1)
        for _ in range(k):
            res = res * self
        return res

    def abs_max(self):
        return max(abs(self.lo), abs(self.hi))


def frac_to_dec(f):
    return Decimal(f.numerator) / Decimal(f.denominator)


def dec_to_frac(d, sig=36):
    if d == 0:
        return Fraction(0)
    tup = d.normalize().as_tuple()
    digs = tup.digits[:sig]
    exp = tup.exponent + (len(tup.digits) - len(digs))
    val = int("".join(str(x) for x in digs))
    if tup.sign:
        val = -val
    if exp >= 0:
        return Fraction(val * (10 ** exp), 1)
    return Fraction(val, 10 ** (-exp))


def approx_inverse_rational(M_frac):
    """Compute a high-precision approximate inverse via 75-digit Decimal Gauss-Jordan
    and round entries to compact exact Fractions. Note: any fixed matrix M suffices
    for a rigorous Krawczyk proof once ||I - M J(Z)|| < 1 is verified in exact Fraction arithmetic."""
    m = len(M_frac)
    A = [
        [frac_to_dec(M_frac[r][c]) for c in range(m)]
        + [Decimal(1 if r == c else 0) for c in range(m)]
        for r in range(m)
    ]
    for col in range(m):
        piv = max(range(col, m), key=lambda r: abs(A[r][col]))
        if A[piv][col] == 0:
            raise ZeroDivisionError("Singular Jacobian at candidate point")
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        row_c = [v / pv for v in A[col]]
        A[col] = row_c
        for r in range(m):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                A[r] = [A[r][k] - fac * row_c[k] for k in range(2 * m)]
    return [[dec_to_frac(A[r][m + c], sig=34) for c in range(m)] for r in range(m)]


# Exact polynomial arithmetic over Q (low-degree first: p[k] is coeff of u^k)
def p_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def p_add(p, q):
    m = max(len(p), len(q))
    r = [Fraction(0)] * m
    for i, c in enumerate(p):
        r[i] += c
    for i, c in enumerate(q):
        r[i] += c
    return p_trim(r)


def p_sub(p, q):
    return p_add(p, [-c for c in q])


def p_mul(p, q):
    r = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a_ in enumerate(p):
        for j, b_ in enumerate(q):
            r[i + j] += a_ * b_
    return p_trim(r)


def p_eval(p, x):
    acc = Fraction(0) if not isinstance(x, Iv) else Iv(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def p_deriv(p):
    if len(p) <= 1:
        return [Fraction(0)]
    return p_trim([p[i] * i for i in range(1, len(p))])


def p_divmod(p, q):
    p, q = p_trim(p), p_trim(q)
    dq = len(q) - 1
    if len(p) - 1 < dq:
        return [Fraction(0)], p
    rem = list(p)
    quo = [Fraction(0)] * (len(p) - dq)
    lc = q[-1]
    for i in range(len(p) - 1, dq - 1, -1):
        c = rem[i] / lc
        quo[i - dq] = c
        for j in range(dq + 1):
            rem[i - dq + j] -= c * q[j]
    return p_trim(quo), p_trim(rem)


def p_gcd(p, q):
    p, q = p_trim(p), p_trim(q)
    while not (len(q) == 1 and q[0] == 0):
        _, r = p_divmod(p, q)
        p, q = q, r
    if p[-1] != 0:
        p = [c / p[-1] for c in p]
    return p


def to_int_poly(p):
    den = 1
    for c in p:
        den = math.lcm(den, c.denominator)
    ints = [int(c * den) for c in p]
    g = 0
    for v in ints:
        g = math.gcd(g, abs(v))
    if g > 1:
        ints = [v // g for v in ints]
    return ints


def certify_instance(n, spec):
    rates = [tuple(Fraction(s) for s in row) for row in spec["rates"]]
    E_tot = Fraction(spec["E_tot"])
    F_tot = Fraction(spec["F_tot"])
    S_tot = Fraction(spec["S_tot"])

    require(len(rates) == n, "Expected n steps")
    for row in rates:
        require(len(row) == 6 and all(c > 0 for c in row), "All 6n rate constants must be strictly positive")
    require(E_tot > 0 and F_tot > 0 and S_tot > 0, "All three totals must be strictly positive")

    # Step 1: Exact rational parametrization in u = [E]/[F] directly from 6n rates and 3 totals.
    # For each step i = 0..n-1:
    #   [ES_i] = (k1/(k2+k3)) [E][S_i],  [FS_{i+1}] = (l1/(l2+l3)) [F][S_{i+1}],
    #   k3 [ES_i] = l3 [FS_{i+1}]  =>  [S_{i+1}]/[S_i] = ((k3 k1/(k2+k3)) / (l3 l1/(l2+l3))) * u.
    alpha = [Fraction(1)]
    beta = []
    gamma = []
    for k1, k2, k3, l1, l2, l3 in rates:
        invK = k1 / (k2 + k3)
        invL = l1 / (l2 + l3)
        lam = (k3 * invK) / (l3 * invL)
        beta.append(alpha[-1] * invK)
        gamma.append(alpha[-1] * invK * (k3 / l3))
        alpha.append(alpha[-1] * lam)

    u_p = [Fraction(0), Fraction(1)]
    uC_minus_B = p_sub(p_mul(u_p, gamma), beta)
    EC_minus_FB = p_sub([E_tot * c for c in gamma], [F_tot * c for c in beta])
    uF_minus_E = [-E_tot, F_tot]
    B_plus_C = p_add(beta, gamma)

    lhs = p_mul([Fraction(0), S_tot], p_mul(EC_minus_FB, uC_minus_B))
    rhs = p_mul(uF_minus_E, p_add(p_mul(alpha, uC_minus_B), p_mul(u_p, p_mul(EC_minus_FB, B_plus_C))))
    Q_f = [Fraction(v) for v in to_int_poly(p_sub(lhs, rhs))]
    require(len(Q_f) - 1 == 2 * n + 1, "Expected degree 2n + 1")
    require(len(p_gcd(Q_f, p_deriv(Q_f))) == 1, "Q(u) is not squarefree")

    # Step 2: Exact rational Sturm sequence to isolate all positive roots of Q(u)
    seq = [Q_f, p_deriv(Q_f)]
    while len(seq[-1]) > 1:
        _, r = p_divmod(seq[-2], seq[-1])
        if len(r) == 1 and r[0] == 0:
            break
        m = max(abs(c) for c in r)
        seq.append([-c / m for c in r])

    def sgn_chg(vals):
        nz = [1 if v > 0 else -1 for v in vals if v != 0]
        return sum(1 for i in range(len(nz) - 1) if nz[i] * nz[i + 1] < 0)

    def sturm_count(lo, hi):
        return sgn_chg([p_eval(f, lo) for f in seq]) - sgn_chg([p_eval(f, hi) for f in seq])

    cauchy_num = math.ceil(1 + max(abs(c) for c in Q_f[:-1]) / abs(Q_f[-1])) + 1
    hi_bound = Fraction(cauchy_num)
    require(p_eval(Q_f, Fraction(0)) != 0 and p_eval(Q_f, hi_bound) != 0, "Root at Sturm outer boundary")
    total_pos = sturm_count(Fraction(0), hi_bound)

    def pick_nonroot_split(lo, hi):
        # Deterministically find a split strictly inside (lo, hi) that is not a root of Q_f.
        k = 1
        while True:
            split = (k * lo + hi) / (k + 1)
            if p_eval(Q_f, split) != 0:
                return split
            k += 1

    def isolate(lo, hi, cnt):
        if cnt == 0:
            return []
        if cnt == 1:
            return [(lo, hi)]
        split = pick_nonroot_split(lo, hi)
        c1 = sturm_count(lo, split)
        return isolate(lo, split, c1) + isolate(split, hi, cnt - c1)

    ivs = isolate(Fraction(0), hi_bound, total_pos)

    sturm_admissible = []
    sturm_rejected = 0
    for lo, hi in ivs:
        flo = p_eval(Q_f, lo)
        fhi = p_eval(Q_f, hi)
        require(flo != 0 and fhi != 0 and (flo > 0) != (fhi > 0), "Isolating interval is not a strict sign bracket")
        for _ in range(130):
            mid = (lo + hi) / 2
            fmid = p_eval(Q_f, mid)
            if fmid == 0:
                lo = hi = mid
                break
            if (flo > 0) == (fmid > 0):
                lo, flo = mid, fmid
            else:
                hi = mid
        u_iv = Iv(lo, hi)
        den_iv = p_eval(uC_minus_B, u_iv)
        require(den_iv.hi < 0 or den_iv.lo > 0, "Inconclusive sign for u*C(u) - B(u) on isolated root bracket")
        e_iv = (u_iv * p_eval(EC_minus_FB, u_iv)) / den_iv
        y_iv = p_eval(uF_minus_E, u_iv) / den_iv
        if e_iv.lo > 0 and y_iv.lo > 0:
            sturm_admissible.append((lo, hi))
        elif e_iv.hi < 0 or y_iv.hi < 0:
            sturm_rejected += 1
        else:
            raise RuntimeError("Inconclusive sign for e(u) or y(u) on isolated root bracket")
    require(len(sturm_admissible) + sturm_rejected == total_pos, "Not all positive roots of Q(u) accounted for")

    # Step 3: Independent direct 3n-dimensional Krawczyk certification on the raw mass-action ODE!
    # Species order (3n + 3):
    #   x[0] = [E], x[1] = [S_0], x[2] = [F],
    #   for i = 1..n: x[3i] = [ES_{i-1}], x[3i+1] = [S_i], x[3i+2] = [FS_i].
    # Conservation laws eliminate x[0], x[1], x[2] in terms of reduced coordinates z = x[3:] in R^{3n}.
    Nsp = 3 + 3 * n
    Nrx = 6 * n
    dim = 3 * n

    S_mat = [[0] * Nrx for _ in range(Nsp)]
    for i in range(1, n + 1):
        idx_E, idx_F = 0, 2
        idx_Sprev, idx_ES, idx_Scurr, idx_FS = 1 + 3 * (i - 1), 3 * i, 1 + 3 * i, 2 + 3 * i
        col = 6 * (i - 1)
        S_mat[idx_Sprev][col] = -1; S_mat[idx_E][col] = -1; S_mat[idx_ES][col] = 1
        S_mat[idx_Sprev][col + 1] = 1; S_mat[idx_E][col + 1] = 1; S_mat[idx_ES][col + 1] = -1
        S_mat[idx_ES][col + 2] = -1; S_mat[idx_Scurr][col + 2] = 1; S_mat[idx_E][col + 2] = 1
        S_mat[idx_Scurr][col + 3] = -1; S_mat[idx_F][col + 3] = -1; S_mat[idx_FS][col + 3] = 1
        S_mat[idx_Scurr][col + 4] = 1; S_mat[idx_F][col + 4] = 1; S_mat[idx_FS][col + 4] = -1
        S_mat[idx_FS][col + 5] = -1; S_mat[idx_Sprev][col + 5] = 1; S_mat[idx_F][col + 5] = 1

    # Verify conservation rows are strictly in left kernel of S_mat
    Z_rows = [[0] * Nsp for _ in range(3)]
    Z_rows[0][0] = 1
    Z_rows[1][2] = 1
    Z_rows[2][1] = 1
    for i in range(1, n + 1):
        Z_rows[0][3 * i] = 1
        Z_rows[1][2 + 3 * i] = 1
        Z_rows[2][3 * i] = 1
        Z_rows[2][1 + 3 * i] = 1
        Z_rows[2][2 + 3 * i] = 1
    for zr in Z_rows:
        for c in range(Nrx):
            require(sum(zr[r] * S_mat[r][c] for r in range(Nsp)) == 0, "Conservation law failed Z S = 0")

    B_mat = [[0] * dim for _ in range(Nsp)]
    for col in range(dim):
        var = col + 3
        B_mat[var][col] = 1
        if var % 3 == 0:
            B_mat[0][col] = -1
            B_mat[1][col] = -1
        elif var % 3 == 1:
            B_mat[1][col] = -1
        else:
            B_mat[2][col] = -1
            B_mat[1][col] = -1

    def lift_z(z):
        is_iv = isinstance(z[0], Iv)
        zero = Iv(0) if is_iv else Fraction(0)
        e = (Iv(E_tot) if is_iv else E_tot) - sum((z[3 * i - 3] for i in range(1, n + 1)), zero)
        f = (Iv(F_tot) if is_iv else F_tot) - sum((z[3 * i - 1] for i in range(1, n + 1)), zero)
        s0 = (Iv(S_tot) if is_iv else S_tot) - sum((z[j] for j in range(dim)), zero)
        return [e, s0, f] + list(z)

    def F_red(z):
        x = lift_z(z)
        zero = Iv(0) if isinstance(z[0], Iv) else Fraction(0)
        rv = []
        for i in range(1, n + 1):
            k1, k2, k3, l1, l2, l3 = rates[i - 1]
            idx_E, idx_F = 0, 2
            idx_Sprev, idx_ES, idx_Scurr, idx_FS = 1 + 3 * (i - 1), 3 * i, 1 + 3 * i, 2 + 3 * i
            rv.append(x[idx_E] * x[idx_Sprev] * k1)
            rv.append(x[idx_ES] * k2)
            rv.append(x[idx_ES] * k3)
            rv.append(x[idx_F] * x[idx_Scurr] * l1)
            rv.append(x[idx_FS] * l2)
            rv.append(x[idx_FS] * l3)
        return [
            sum((rv[c] * S_mat[r + 3][c] for c in range(Nrx) if S_mat[r + 3][c] != 0), zero)
            for r in range(dim)
        ]

    def J_red(z):
        x = lift_z(z)
        is_iv = isinstance(z[0], Iv)
        zero = Iv(0) if is_iv else Fraction(0)
        dr = [[zero] * Nsp for _ in range(Nrx)]
        for i in range(1, n + 1):
            k1, k2, k3, l1, l2, l3 = rates[i - 1]
            idx_E, idx_F = 0, 2
            idx_Sprev, idx_ES, idx_Scurr, idx_FS = 1 + 3 * (i - 1), 3 * i, 1 + 3 * i, 2 + 3 * i
            col = 6 * (i - 1)
            dr[col][idx_E] = x[idx_Sprev] * k1
            dr[col][idx_Sprev] = x[idx_E] * k1
            dr[col + 1][idx_ES] = Iv(k2) if is_iv else k2
            dr[col + 2][idx_ES] = Iv(k3) if is_iv else k3
            dr[col + 3][idx_F] = x[idx_Scurr] * l1
            dr[col + 3][idx_Scurr] = x[idx_F] * l1
            dr[col + 4][idx_FS] = Iv(l2) if is_iv else l2
            dr[col + 5][idx_FS] = Iv(l3) if is_iv else l3
        J_rows = [[zero] * Nsp for _ in range(dim)]
        for r in range(dim):
            sr = S_mat[r + 3]
            for c in range(Nsp):
                acc = zero
                for k in range(Nrx):
                    if sr[k] != 0:
                        acc = acc + dr[k][c] * sr[k]
                J_rows[r][c] = acc
        J_out = [[zero] * dim for _ in range(dim)]
        for r in range(dim):
            for c in range(dim):
                acc = zero
                for j in range(Nsp):
                    if B_mat[j][c] != 0:
                        acc = acc + J_rows[r][j] * B_mat[j][c]
                J_out[r][c] = acc
        return J_out

    certified = []
    for lo, hi in sturm_admissible:
        u_mid = (lo + hi) / 2
        den_m = p_eval(uC_minus_B, u_mid)
        e_m = (u_mid * p_eval(EC_minus_FB, u_mid)) / den_m
        y_m = p_eval(uF_minus_E, u_mid) / den_m
        s0_m = y_m / e_m
        z0 = []
        for i in range(1, n + 1):
            z0.append((u_mid ** (i - 1)) * y_m * beta[i - 1])
            z0.append((u_mid ** i) * s0_m * alpha[i])
            z0.append((u_mid ** (i - 1)) * y_m * gamma[i - 1])
        z0_short = [dec_to_frac(frac_to_dec(v), sig=42) for v in z0]
        J0 = J_red(z0_short)
        M = approx_inverse_rational(J0)
        F0 = F_red(z0_short)
        MF0 = [sum(M[r][k] * F0[k] for k in range(dim)) for r in range(dim)]
        rel_err = max(abs(MF0[i]) / z0_short[i] for i in range(dim))
        eps_rel = max(rel_err * 100, Fraction(1, 10 ** 28))
        r_vec = [eps_rel * z0_short[i] for i in range(dim)]
        Z_box = [Iv(z0_short[i] - r_vec[i], z0_short[i] + r_vec[i]) for i in range(dim)]

        # Check all 3n + 3 concentrations are strictly positive over the entire 3n-dimensional box
        X_box = lift_z(Z_box)
        require(all(v.lo > 0 for v in X_box), "Concentration enclosure is not strictly positive")

        # Exact Krawczyk inclusion and contraction on the raw reduced mass-action ODE
        J_box = J_red(Z_box)
        contraction = Fraction(0)
        for r in range(dim):
            term = Iv(0)
            row_w = Fraction(0)
            for c in range(dim):
                entry = Iv(1 if r == c else 0)
                for k in range(dim):
                    entry = entry - J_box[k][c] * M[r][k]
                term = term + entry * Iv(-r_vec[c], r_vec[c])
                row_w += entry.abs_max() * r_vec[c] / r_vec[r]
            if row_w > contraction:
                contraction = row_w
            k_iv = Iv(z0_short[r] - MF0[r]) + term
            require(Z_box[r].lo < k_iv.lo and k_iv.hi < Z_box[r].hi, f"Krawczyk inclusion failed at coord {r}")
        require(contraction < 1, f"Krawczyk contraction failed: {contraction}")

        certified.append((u_mid, Z_box, contraction, min(v.lo for v in X_box)))

    # Verify pairwise disjointness of all certified boxes in R^{3n}
    for i in range(len(certified)):
        for j in range(i + 1, len(certified)):
            bi, bj = certified[i][1], certified[j][1]
            require(any(bi[k].hi < bj[k].lo or bj[k].hi < bi[k].lo for k in range(dim)), "Overlapping steady-state boxes")

    require(len(certified) == len(sturm_admissible) == 2 * n - 1, "Certified steady-state count mismatch")
    max_contr = max(c[2] for c in certified)
    print(
        f"[n={n}] CERTIFIED {len(certified)}/{2*n-1} nondegenerate positive steady states "
        f"(Sturm + {dim}D exact Krawczyk, max contraction = {float(max_contr):.2e} < 1)",
        file=sys.stderr,
    )
    for idx, (u_m, _, contr, minc) in enumerate(certified, 1):
        print(
            f"  SS #{idx:2d}: u = {float(u_m):.8g}, min_conc_lo = {float(minc):.3e}, contraction = {float(contr):.2e}",
            file=sys.stderr,
        )
    return len(certified)


def main():
    counts = {}
    for n in (5, 6, 7):
        counts[n] = certify_instance(n, INSTANCES[n])
    # Primary problem target is n = 5 (Wang-Sontag upper bound 2*5 - 1 = 9);
    # n = 6 (11) and n = 7 (13) are also certified in the same run above.
    n5 = counts[5]
    print(json.dumps({"interval": [str(n5), str(n5)]}))


if __name__ == "__main__":
    main()
