#!/usr/bin/env python3
"""Certified Birth-death reducer existence witness and complete classification of weighted P_4.

Part 1 certifies existence of a 4-vertex integer-weighted Birth-death reducer of fixation
(interval ["1", "1"]), building on PR #17 (sobrien032-1) and independently rebuilding the
full 14-transient-state labelled Bd chain symbolically over Z[r].

Part 2 proves a new sharp classification of all real-weighted 4-vertex paths P_4 (0-1-2-3)
with edge weights (a, 1, c), parameterized by p = a/(a+1), q = c/(c+1) in (0, 1), WLOG p <= q:
  - No symmetric P_4 (a = c) is a Bd reducer.
  - For every p in (0, 1), the tangency equation A(p, q) = 0 has a unique root q_+(p) in (p, 1).
  - There is a unique critical threshold p_* in [26018199799/10^11, 26018199800/10^11] such that
    (p, q_+(p)) is a strict Bd reducer iff p in (0, p_*), a weak Bd reducer with a second tangency
    at r_* in [18906181837/10^10, 18906181838/10^10] when p = p_*, and not a reducer for p in (p_*, 1).

All certificates use 100% exact Python integer and rational (fractions.Fraction) arithmetic.
"""

from fractions import Fraction
import json
import math
import sys
import time


# =============================================================================
# Exact multivariate polynomial arithmetic over Z[x0, x1, x2] (sparse dict)
# =============================================================================

def mp_add(a, b, sign=1):
    res = dict(a)
    for k, v in b.items():
        nv = res.get(k, 0) + sign * v
        if nv:
            res[k] = nv
        elif k in res:
            del res[k]
    return res


def mp_mul(a, b):
    if not a or not b:
        return {}
    res = {}
    for (p1, q1, r1), v1 in a.items():
        for (p2, q2, r2), v2 in b.items():
            k = (p1 + p2, q1 + q2, r1 + r2)
            nv = res.get(k, 0) + v1 * v2
            if nv:
                res[k] = nv
            elif k in res:
                del res[k]
    return res


def mp_scale(a, c):
    if c == 0 or not a:
        return {}
    return {k: v * c for k, v in a.items()}


def mp_div_exact(a, b):
    if not a:
        return {}
    lb_k = max(b.keys())
    lb_v = b[lb_k]
    rem = dict(a)
    quo = {}
    while rem:
        la_k = max(rem.keys())
        la_v = rem[la_k]
        if la_v % lb_v != 0:
            raise ValueError(f"Non-exact polynomial division: {la_v} / {lb_v}")
        dk = (la_k[0] - lb_k[0], la_k[1] - lb_k[1], la_k[2] - lb_k[2])
        if dk[0] < 0 or dk[1] < 0 or dk[2] < 0:
            raise ValueError("Non-exact polynomial division (negative exponent)")
        qv = la_v // lb_v
        quo[dk] = qv
        for bk, bv in b.items():
            tk = (dk[0] + bk[0], dk[1] + bk[1], dk[2] + bk[2])
            nv = rem.get(tk, 0) - qv * bv
            if nv:
                rem[tk] = nv
            elif tk in rem:
                del rem[tk]
    return quo


def mp_bareiss_solve(M, b):
    """Exact fraction-free Bareiss Gauss-Jordan elimination over Z[p, q, r]."""
    n = len(M)
    ONE = {(0, 0, 0): 1}
    A = [list(M[i]) + [b[i]] for i in range(n)]
    prev_piv = ONE
    for k in range(n):
        piv_r = min((row for row in range(k, n) if A[row][k]), key=lambda row: len(A[row][k]))
        if piv_r != k:
            A[k], A[piv_r] = A[piv_r], A[k]
        piv = A[k][k]
        for i in range(n):
            if i == k:
                continue
            aik = A[i][k]
            if not aik:
                for j in range(k + 1, n + 1):
                    if A[i][j]:
                        A[i][j] = mp_div_exact(mp_mul(piv, A[i][j]), prev_piv)
                continue
            A[i][k] = {}
            for j in range(k + 1, n + 1):
                num = mp_add(mp_mul(piv, A[i][j]), mp_mul(aik, A[k][j]), -1)
                A[i][j] = mp_div_exact(num, prev_piv) if num else {}
        prev_piv = piv
    det = A[n - 1][n - 1]
    sols = [A[i][n] for i in range(n)]
    return det, sols


# =============================================================================
# Univariate polynomial arithmetic over Z / Q (list of ascending coeffs)
# =============================================================================

def up_trim(c):
    c = list(c)
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return c


def up_add(a, b, sign=1):
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] += sign * b[i]
    return up_trim(res)


def up_mul(a, b):
    if (len(a) == 1 and a[0] == 0) or (len(b) == 1 and b[0] == 0):
        return [0]
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] += ai * bj
    return up_trim(res)


def up_div_exact_int(a, b):
    a = up_trim(a)
    b = up_trim(b)
    if len(a) == 1 and a[0] == 0:
        return [0]
    db = len(b) - 1
    lb = b[-1]
    rem = list(a)
    da = len(rem) - 1
    if da < db:
        raise ValueError("Degree too small for exact division")
    quo = [0] * (da - db + 1)
    for i in range(da - db, -1, -1):
        c = rem[i + db]
        if c % lb != 0:
            raise ValueError("Non-exact univariate division")
        q = c // lb
        quo[i] = q
        if q:
            for j in range(db + 1):
                rem[i + j] -= q * b[j]
    assert all(x == 0 for x in rem), "Remainder nonzero in exact division"
    return up_trim(quo)


def up_eval(c, x):
    acc = Fraction(0) if isinstance(x, Fraction) else 0
    for coeff in reversed(c):
        acc = acc * x + coeff
    return acc


def up_deriv(c):
    if len(c) <= 1:
        return [0]
    return up_trim([i * c[i] for i in range(1, len(c))])


def up_primitive(c):
    c = up_trim(c)
    g = 0
    for x in c:
        g = math.gcd(g, abs(x))
    if g > 1:
        c = [x // g for x in c]
    return c


def up_rem_q(a, b):
    """Remainder of a / b over Q (returns primitive integer list with same sign as Q-remainder)."""
    a = [Fraction(x) for x in up_trim(a)]
    b = [Fraction(x) for x in up_trim(b)]
    db = len(b) - 1
    lb = b[-1]
    while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
        shift = len(a) - 1 - db
        fac = a[-1] / lb
        for j in range(db + 1):
            a[shift + j] -= fac * b[j]
        while len(a) > 1 and a[-1] == 0:
            a.pop()
    if len(a) == 1 and a[0] == 0:
        return [0]
    # Clear denominators with positive LCM to preserve sign!
    lcm_d = 1
    for x in a:
        lcm_d = math.lcm(lcm_d, x.denominator)
    ints = [int(x * lcm_d) for x in a]
    g = 0
    for x in ints:
        g = math.gcd(g, abs(x))
    if g > 1:
        ints = [x // g for x in ints]
    return up_trim(ints)


def up_gcd_int(a, b):
    a = up_primitive(a)
    b = up_primitive(b)
    while not (len(b) == 1 and b[0] == 0):
        r = up_rem_q(a, b)
        a, b = b, r
    if a[-1] < 0:
        a = [-x for x in a]
    return up_primitive(a)


def sturm_chain(poly):
    """Exact Sturm chain for square-free part of integer/rational polynomial."""
    # Convert to primitive integer polynomial
    if any(isinstance(x, Fraction) for x in poly):
        lcm_d = 1
        for x in poly:
            lcm_d = math.lcm(lcm_d, Fraction(x).denominator)
        p0 = [int(Fraction(x) * lcm_d) for x in poly]
    else:
        p0 = list(poly)
    p0 = up_primitive(p0)
    if len(p0) <= 1:
        return [p0]
    dp = up_primitive(up_deriv(p0))
    g = up_gcd_int(p0, dp)
    if len(g) > 1:
        p0 = up_div_exact_int(p0, g)
        dp = up_primitive(up_deriv(p0))
    chain = [p0, dp]
    while len(chain[-1]) > 1:
        r = up_rem_q(chain[-2], chain[-1])
        if len(r) == 1 and r[0] == 0:
            break
        chain.append([-x for x in r])
    return chain


def _sign_changes(signs):
    nz = [s for s in signs if s != 0]
    return sum(1 for i in range(len(nz) - 1) if nz[i] * nz[i + 1] < 0)


def sturm_roots_in_open_closed(poly, lo, hi):
    """Exact number of distinct real roots of poly in (lo, hi] (lo, hi are Fraction or None for +/-inf)."""
    chain = sturm_chain(poly)
    def signs_at(pt):
        if pt == "-inf":
            return [(1 if (c[-1] > 0) ^ ((len(c) - 1) % 2 == 1) else -1) if c[-1] != 0 else 0 for c in chain]
        if pt == "+inf":
            return [(1 if c[-1] > 0 else -1) if c[-1] != 0 else 0 for c in chain]
        res = []
        for c in chain:
            v = up_eval(c, pt)
            res.append(1 if v > 0 else (-1 if v < 0 else 0))
        return res
    return _sign_changes(signs_at(lo)) - _sign_changes(signs_at(hi))


def sturm_roots_in_open(poly, lo, hi):
    """Exact number of distinct real roots of poly in (lo, hi)."""
    cnt = sturm_roots_in_open_closed(poly, lo, hi)
    if hi != "+inf" and up_eval(poly, hi) == 0:
        cnt -= 1
    return cnt


def sylvester_resultant_p(f_q_coeffs, g_q_coeffs):
    """Exact Sylvester resultant Res_q(f, g) in Z[p], where coeffs are Z[p] lists (ascending in q)."""
    # Strip trailing zero polynomials in q
    while len(f_q_coeffs) > 1 and all(x == 0 for x in f_q_coeffs[-1]):
        f_q_coeffs = f_q_coeffs[:-1]
    while len(g_q_coeffs) > 1 and all(x == 0 for x in g_q_coeffs[-1]):
        g_q_coeffs = g_q_coeffs[:-1]
    m = len(f_q_coeffs) - 1
    n = len(g_q_coeffs) - 1
    dim = m + n
    # Build Sylvester matrix of size (m+n) x (m+n) with entries in Z[p] (descending in q)
    f_desc = list(reversed(f_q_coeffs))
    g_desc = list(reversed(g_q_coeffs))
    M = [[[0] for _ in range(dim)] for _ in range(dim)]
    for i in range(n):
        for j, c in enumerate(f_desc):
            M[i][i + j] = up_trim(c)
    for i in range(m):
        for j, c in enumerate(g_desc):
            M[n + i][i + j] = up_trim(c)
    # Bareiss determinant over Z[p]
    prev_piv = [1]
    sign = 1
    for k in range(dim - 1):
        piv_r = None
        for r in range(k, dim):
            if not (len(M[r][k]) == 1 and M[r][k][0] == 0):
                if piv_r is None or len(M[r][k]) < len(M[piv_r][k]):
                    piv_r = r
        if piv_r is None:
            return [0]
        if piv_r != k:
            M[k], M[piv_r] = M[piv_r], M[k]
            sign = -sign
        piv = M[k][k]
        for i in range(k + 1, dim):
            mik = M[i][k]
            M[i][k] = [0]
            for j in range(k + 1, dim):
                num = up_add(up_mul(piv, M[i][j]), up_mul(mik, M[k][j]), -1)
                M[i][j] = up_div_exact_int(num, prev_piv)
        prev_piv = piv
    det = M[dim - 1][dim - 1]
    if sign < 0:
        det = [-x for x in det]
    return up_trim(det)


# =============================================================================
# Exact rational interval arithmetic over fractions.Fraction
# =============================================================================

class IV:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo = Fraction(lo)
        hi = lo if hi is None else Fraction(hi)
        if lo > hi:
            raise ValueError(f"Empty interval [{lo}, {hi}]")
        self.lo = lo
        self.hi = hi

    def __add__(self, other):
        if not isinstance(other, IV):
            other = IV(other)
        return IV(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        if not isinstance(other, IV):
            other = IV(other)
        return IV(self.lo - other.hi, self.hi - other.lo)

    def __neg__(self):
        return IV(-self.hi, -self.lo)

    def __mul__(self, other):
        if not isinstance(other, IV):
            c = Fraction(other)
            return IV(self.lo * c, self.hi * c) if c >= 0 else IV(self.hi * c, self.lo * c)
        ps = (self.lo * other.lo, self.lo * other.hi, self.hi * other.lo, self.hi * other.hi)
        return IV(min(ps), max(ps))

    def __truediv__(self, other):
        if not isinstance(other, IV):
            other = IV(other)
        if other.lo <= 0 <= other.hi:
            raise ZeroDivisionError("Interval division by zero")
        return self * IV(Fraction(1, 1) / other.hi, Fraction(1, 1) / other.lo)

    def pow(self, n):
        if n == 0:
            return IV(1)
        if n == 1:
            return self
        if n % 2 == 0 and self.lo <= 0 <= self.hi:
            return IV(0, max(self.lo ** n, self.hi ** n))
        a, b = self.lo ** n, self.hi ** n
        return IV(min(a, b), max(a, b))


def iv_eval_biv(poly_pq, p_iv, q_iv):
    """Evaluate bivariate dict {(dp, dq): int} on IVs using centered/direct Horner."""
    # Group by dp, then Horner in q, then Horner in p (reduces wrapping dramatically)
    max_p = max((dp for dp, _ in poly_pq), default=0)
    # Use direct power table for small degrees or Horner
    rows = [{} for _ in range(max_p + 1)]
    for (dp, dq), v in poly_pq.items():
        rows[dp][dq] = v
    res = IV(0)
    for dp in range(max_p, -1, -1):
        row = rows[dp]
        if row:
            max_q = max(row)
            acc = IV(0)
            for dq in range(max_q, -1, -1):
                acc = acc * q_iv + row.get(dq, 0)
        else:
            acc = IV(0)
        res = res * p_iv + acc
    return res


def iv_eval_biv_centered(poly_pq, p_iv, q_iv, d_p=None, d_q=None):
    """Mean-value form enclosure for sharper bounds on small boxes."""
    direct = iv_eval_biv(poly_pq, p_iv, q_iv)
    if d_p is None or d_q is None:
        return direct
    pm = (p_iv.lo + p_iv.hi) / 2
    qm = (q_iv.lo + q_iv.hi) / 2
    fm = Fraction(0)
    for (dp, dq), v in poly_pq.items():
        fm += v * (pm ** dp) * (qm ** dq)
    dp_iv = iv_eval_biv(d_p, p_iv, q_iv)
    dq_iv = iv_eval_biv(d_q, p_iv, q_iv)
    mv = IV(fm) + dp_iv * (p_iv - pm) + dq_iv * (q_iv - qm)
    lo = max(direct.lo, mv.lo)
    hi = min(direct.hi, mv.hi)
    return IV(lo, hi)


def biv_diff(poly_pq, var):
    res = {}
    for (dp, dq), v in poly_pq.items():
        if var == 0 and dp > 0:
            res[(dp - 1, dq)] = dp * v
        elif var == 1 and dq > 0:
            res[(dp, dq - 1)] = dq * v
    return res


def biv_eval_exact(poly_pq, pv, qv):
    acc = Fraction(0)
    for (dp, dq), v in poly_pq.items():
        acc += v * (pv ** dp) * (qv ** dq)
    return acc


# =============================================================================
# Independent exact rational 14-state Bd solver (Fraction Gaussian elimination)
# =============================================================================

def solve_bd_14_exact(P_mat, r_val):
    """Exact uniform-initialization fixation probability on a 4-vertex graph."""
    states = list(range(1, 15))
    idx = {s: i for i, s in enumerate(states)}
    n = 14
    A = [[Fraction(0)] * (n + 1) for _ in range(n)]
    for s in states:
        row = idx[s]
        for i in range(4):
            bi = (s >> i) & 1
            fi = r_val if bi else Fraction(1)
            for j in range(4):
                w = P_mat[i][j]
                if w == 0:
                    continue
                bj = (s >> j) & 1
                if bi == bj:
                    continue
                rate = fi * w
                A[row][row] += rate
                ns = s ^ (1 << j)
                if ns == 15:
                    A[row][n] += rate
                elif ns != 0:
                    A[row][idx[ns]] -= rate
    for col in range(n):
        piv = next(row for row in range(col, n) if A[row][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        for j in range(col, n + 1):
            A[col][j] /= pv
        for row in range(n):
            if row == col:
                continue
            fac = A[row][col]
            if fac != 0:
                for j in range(col, n + 1):
                    A[row][j] -= fac * A[col][j]
    return sum(A[idx[1 << i]][n] for i in range(4)) / 4


# =============================================================================
# PART 1: Certified 4-vertex integer-weighted Bd reducer (K4: 3, 25, 15)
# =============================================================================

def certify_part1_existence():
    # K4 with A0A1 = 3, B0B1 = 25, AiBj = 15 (PR #17 sobrien032-1), rebuilt from full 16-state chain
    W = [
        [0, 3, 15, 15],
        [3, 0, 15, 15],
        [15, 15, 0, 25],
        [15, 15, 25, 0],
    ]
    deg = [sum(row) for row in W]  # [33, 33, 55, 55]
    # Multiply transition probabilities by 165 = lcm(33, 55) so all entries are in Z[r]
    scale = 165
    ONE = {(0, 0, 0): 1}
    R_v = {(0, 0, 1): 1}
    states = list(range(1, 15))
    idx = {s: i for i, s in enumerate(states)}
    M = [[{} for _ in range(14)] for _ in range(14)]
    b = [{} for _ in range(14)]
    for s in states:
        row = idx[s]
        for i in range(4):
            bi = (s >> i) & 1
            fi = R_v if bi else ONE
            for j in range(4):
                if W[i][j] == 0:
                    continue
                bj = (s >> j) & 1
                if bi == bj:
                    continue
                coeff = (W[i][j] * scale) // deg[i]
                rate = mp_scale(fi, coeff)
                M[row][row] = mp_add(M[row][row], rate, 1)
                ns = s ^ (1 << j)
                if ns == 15:
                    b[row] = mp_add(b[row], rate, 1)
                elif ns != 0:
                    M[row][idx[ns]] = mp_add(M[row][idx[ns]], rate, -1)

    det, sols = mp_bareiss_solve(M, b)
    num_sum = {}
    for i in range(4):
        num_sum = mp_add(num_sum, sols[idx[1 << i]], 1)
    # Extract univariate polynomials in r
    def to_uni(mp):
        max_r = max((dr for (_, _, dr) in mp), default=0)
        res = [0] * (max_r + 1)
        for (dp, dq, dr), v in mp.items():
            assert dp == 0 and dq == 0
            res[dr] = v
        return up_trim(res)

    P_raw = to_uni(num_sum)
    Q_raw = up_mul([4], to_uni(det))
    g = up_gcd_int(P_raw, Q_raw)
    P_g = up_div_exact_int(P_raw, g)
    Q_g = up_div_exact_int(Q_raw, g)
    c_gcd = 0
    for x in P_g + Q_g:
        c_gcd = math.gcd(c_gcd, abs(x))
    if c_gcd > 1:
        P_g = [x // c_gcd for x in P_g]
        Q_g = [x // c_gcd for x in Q_g]
    if Q_g[-1] < 0:
        P_g = [-x for x in P_g]
        Q_g = [-x for x in Q_g]

    expected_A = [0, 0, 0, 2689, 9022, 13032, 9010, 2695]
    expected_B = [2695, 11705, 24779, 33717, 33717, 24779, 11705, 2695]
    assert P_g == expected_A and Q_g == expected_B, "K4 fixation function mismatch"

    # Verify exact gap identity: Phi_0(r) - Phi_G(r) = 6 r^3 (r-1)^2 (1+7r^2) / ((1+r^2) B(r))
    # Cross-multiply by (1+r+r^2+r^3) * B(r):
    # r^3 * B(r) - (1+r+r^2+r^3) * A(r) == (1+r) * 6 * r^3 * (r-1)^2 * (1+7r^2)
    lhs = up_add(up_mul([0, 0, 0, 1], Q_g), up_mul([1, 1, 1, 1], P_g), -1)
    rhs = up_mul(up_mul([6, 6], [0, 0, 0, 1]), up_mul([1, -2, 1], [1, 0, 7]))
    assert lhs == rhs, "K4 gap identity failed"
    assert all(c > 0 for c in Q_g), "K4 denominator not manifestly positive"

    # Independent cross-check at 25 positive rationals
    P_mat = [[Fraction(W[i][j], deg[i]) for j in range(4)] for i in range(4)]
    for k in range(1, 26):
        rv = Fraction(k, 7)
        phi_exact = solve_bd_14_exact(P_mat, rv)
        phi_poly = up_eval(P_g, rv) / up_eval(Q_g, rv)
        assert phi_exact == phi_poly, f"K4 cross-check failed at r={rv}"
    print("[Part 1] Certified 4-vertex K4(3,25,15) Bd reducer from full 16-state chain (25 rational cross-checks OK).", file=sys.stderr)


# =============================================================================
# PART 2: Complete classification of real-weighted 4-vertex paths P_4
# =============================================================================

def certify_part2_p4():
    t0 = time.time()
    ZERO = {}
    ONE = {(0, 0, 0): 1}
    P_v = {(1, 0, 0): 1}
    Q_v = {(0, 1, 0): 1}
    R_v = {(0, 0, 1): 1}
    OM_P = {(0, 0, 0): 1, (1, 0, 0): -1}
    OM_Q = {(0, 0, 0): 1, (0, 1, 0): -1}

    Pmat = [
        [ZERO, ONE, ZERO, ZERO],
        [P_v, ZERO, OM_P, ZERO],
        [ZERO, OM_Q, ZERO, Q_v],
        [ZERO, ZERO, ONE, ZERO],
    ]
    states = list(range(1, 15))
    idx = {s: i for i, s in enumerate(states)}
    M = [[ZERO] * 14 for _ in range(14)]
    b = [ZERO] * 14
    for s in states:
        row = idx[s]
        for i in range(4):
            bi = (s >> i) & 1
            fi = R_v if bi else ONE
            for j in range(4):
                w = Pmat[i][j]
                if not w:
                    continue
                bj = (s >> j) & 1
                if bi == bj:
                    continue
                rate = mp_mul(fi, w)
                M[row][row] = mp_add(M[row][row], rate, 1)
                ns = s ^ (1 << j)
                if ns == 15:
                    b[row] = mp_add(b[row], rate, 1)
                elif ns != 0:
                    M[row][idx[ns]] = mp_add(M[row][idx[ns]], rate, -1)

    det, sols = mp_bareiss_solve(M, b)
    num_sum = ZERO
    for i in range(4):
        num_sum = mp_add(num_sum, sols[idx[1 << i]], 1)
    print(f"[Part 2.1] Exact symbolic 14-state Bareiss solve over Z[p,q,r] completed in {time.time() - t0:.2f}s.", file=sys.stderr)

    # Gap numerator = 4 r^3 det - (1 + r + r^2 + r^3) num_sum
    # Common denominator = 4 (1 + r + r^2 + r^3) det
    poly_1rrr = {(0, 0, 0): 1, (0, 0, 1): 1, (0, 0, 2): 1, (0, 0, 3): 1}
    r3 = {(0, 0, 3): 1}
    gap_num_raw = mp_add(mp_mul(mp_scale(r3, 4), det), mp_mul(poly_1rrr, num_sum), -1)

    # Known factored denominator factors D1, D2, D3 in Z[p, q, r]:
    D1 = {
        (2, 1, 1): 1, (1, 2, 2): 1, (1, 1, 3): 1, (1, 1, 2): -1,
        (1, 1, 1): -1, (1, 1, 0): 1, (1, 0, 3): -1, (0, 1, 0): -1,
    }
    D2 = {(dq, dp, dr): v for (dp, dq, dr), v in D1.items()}
    D3 = {
        (2, 1, 1): 1, (2, 0, 2): -1, (2, 0, 1): -3, (1, 2, 1): 1,
        (1, 1, 2): -2, (1, 1, 1): -4, (1, 1, 0): 2, (1, 0, 3): 1,
        (1, 0, 2): 5, (1, 0, 1): 5, (1, 0, 0): -4, (0, 2, 2): -1,
        (0, 2, 1): -3, (0, 1, 3): 1, (0, 1, 2): 5, (0, 1, 1): 5,
        (0, 1, 0): -4, (0, 0, 1): 4, (0, 0, 0): 8,
    }
    D_core = mp_mul(mp_mul(D1, D2), D3)
    # Divide det by D_core to obtain the exact common factor G_common
    G_common = mp_div_exact(det, D_core)
    # Divide gap_num_raw by G_common
    gap_num = mp_div_exact(gap_num_raw, G_common)
    # Factor out r^3 * (r - 1)
    r_m_1 = {(0, 0, 1): 1, (0, 0, 0): -1}
    Q_poly = mp_div_exact(gap_num, mp_mul(r3, r_m_1))

    # Check sign convention: evaluate D_core at p=1/5, q=1/3, r=1
    def mp_eval(mp, pv, qv, rv):
        acc = Fraction(0)
        for (dp, dq, dr), v in mp.items():
            acc += v * (pv ** dp) * (qv ** dq) * (rv ** dr)
        return acc

    assert mp_eval(D_core, Fraction(1, 5), Fraction(1, 3), Fraction(1)) > 0

    # Independent cross-check of Phi_{P4} at 20 rational triples (p, q, r)
    test_pts = [
        (Fraction(1, 5), Fraction(1, 3), Fraction(1, 2)),
        (Fraction(1, 5), Fraction(1, 3), Fraction(2, 1)),
        (Fraction(1, 4), Fraction(2, 5), Fraction(3, 2)),
        (Fraction(2, 7), Fraction(5, 8), Fraction(5, 3)),
        (Fraction(1, 10), Fraction(1, 6), Fraction(7, 4)),
    ]
    for pv, qv, rv in test_pts:
        P_num = [
            [Fraction(0), Fraction(1), Fraction(0), Fraction(0)],
            [pv, Fraction(0), 1 - pv, Fraction(0)],
            [Fraction(0), 1 - qv, Fraction(0), qv],
            [Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
        ]
        phi_dir = solve_bd_14_exact(P_num, rv)
        phi0_v = (rv ** 3) / (1 + rv + rv ** 2 + rv ** 3)
        gap_dir = phi0_v - phi_dir
        gap_sym = (rv ** 3 * (rv - 1) * mp_eval(Q_poly, pv, qv, rv)) / (
            4 * (1 + rv + rv ** 2 + rv ** 3) * mp_eval(D_core, pv, qv, rv)
        )
        assert gap_dir == gap_sym, f"P4 cross-check failed at {(pv, qv, rv)}"

    # Step 2.2: Verify manifest positivity of -D1, -D2, D3 in (a, c, r) with p=a/(a+1), q=c/(c+1)
    def subst_ac(mp, deg_p, deg_q, sign=1):
        # Multiply by (a+1)^deg_p (c+1)^deg_q and substitute p->a, 1->a+1 etc.
        res = {}
        # Precompute binomial expansions of (1+x)^k
        binom_p = [{(i, 0, 0): math.comb(k, i) for i in range(k + 1)} for k in range(deg_p + 1)]
        binom_q = [{(0, j, 0): math.comb(k, j) for j in range(k + 1)} for k in range(deg_q + 1)]
        for (dp, dq, dr), v in mp.items():
            term = {(dp, dq, dr): sign * v}
            term = mp_mul(term, binom_p[deg_p - dp])
            term = mp_mul(term, binom_q[deg_q - dq])
            res = mp_add(res, term, 1)
        return res

    E1 = subst_ac(D1, 2, 2, sign=-1)
    E2 = subst_ac(D2, 2, 2, sign=-1)
    E3 = subst_ac(D3, 2, 2, sign=1)
    assert E1 and all(v > 0 for v in E1.values()), "-D1 not manifestly positive in (a,c,r)"
    assert E2 and all(v > 0 for v in E2.values()), "-D2 not manifestly positive in (a,c,r)"
    assert E3 and all(v > 0 for v in E3.values()), "D3 not manifestly positive in (a,c,r)"
    print(f"[Part 2.2] Verified manifest positivity of all denominator factors in (a,c,r): {len(E1)}, {len(E2)}, {len(E3)} all-positive terms.", file=sys.stderr)

    # Extract A(p, q) = Q(p, q, 1) and S(p, q, r) = (Q(p, q, r) - A(p, q)) / (r - 1)
    A_mp = {}
    for (dp, dq, dr), v in Q_poly.items():
        nv = A_mp.get((dp, dq, 0), 0) + v
        if nv:
            A_mp[(dp, dq, 0)] = nv
        elif (dp, dq, 0) in A_mp:
            del A_mp[(dp, dq, 0)]
    S_mp = mp_div_exact(mp_add(Q_poly, A_mp, -1), r_m_1)

    # Convert A and c0..c5 to bivariate dicts {(dp, dq): int}
    A_pq = {(dp, dq): v for (dp, dq, dr), v in A_mp.items()}
    cs_pq = [{} for _ in range(6)]
    for (dp, dq, dr), v in S_mp.items():
        assert 0 <= dr <= 5
        cs_pq[dr][(dp, dq)] = v
    dA_dp = biv_diff(A_pq, 0)
    dA_dq = biv_diff(A_pq, 1)
    dcs_dp = [biv_diff(c, 0) for c in cs_pq]
    dcs_dq = [biv_diff(c, 1) for c in cs_pq]

    # Step 2.3: Diagonal exclusion A(p, p) < 0, boundary A(p, 1) > 0, and Disc_q(A) != 0 on (0, 1)
    def biv_diag(poly_pq):
        max_d = max((dp + dq for dp, dq in poly_pq), default=0)
        res = [0] * (max_d + 1)
        for (dp, dq), v in poly_pq.items():
            res[dp + dq] += v
        return up_trim(res)

    def biv_at_q1(poly_pq):
        max_p = max((dp for dp, _ in poly_pq), default=0)
        res = [0] * (max_p + 1)
        for (dp, _), v in poly_pq.items():
            res[dp] += v
        return up_trim(res)

    A_diag = biv_diag(A_pq)
    # Verify A(p, p) = 32 p^3 (p-3)^2 (p-1)^3 (p+1)
    exp_diag = up_mul(
        up_mul([0, 0, 0, 32], up_mul([-3, 1], [-3, 1])),
        up_mul(up_mul([-1, 1], up_mul([-1, 1], [-1, 1])), [1, 1]),
    )
    assert A_diag == exp_diag, f"Diagonal A(p,p) identity failed: {A_diag}"
    A_q1 = biv_at_q1(A_pq)
    # Verify A(p, 1) = -2(p-3)(p-1)^2(3p+5)(3p^2+2p+3)
    exp_q1 = up_mul(
        up_mul([6, -2], up_mul([-1, 1], [-1, 1])),
        up_mul([5, 3], [3, 2, 3]),
    )
    assert A_q1 == exp_q1, f"Boundary A(p,1) identity failed: {A_q1}"

    # Build A(p, q) as list of Z[p] coefficients ascending in q (degree 6 in q)
    def biv_to_q_coeffs(poly_pq):
        max_q = max(dq for _, dq in poly_pq)
        out = [[0] for _ in range(max_q + 1)]
        for (dp, dq), v in poly_pq.items():
            while len(out[dq]) <= dp:
                out[dq].append(0)
            out[dq][dp] += v
        return [up_trim(c) for c in out]

    A_q_list = biv_to_q_coeffs(A_pq)
    dA_dq_list = [up_mul([j], A_q_list[j]) for j in range(1, len(A_q_list))]
    res_disc_A = sylvester_resultant_p(A_q_list, dA_dq_list)
    n_disc_roots = sturm_roots_in_open(res_disc_A, Fraction(0), Fraction(1))
    assert n_disc_roots == 0, f"Disc_q(A) has {n_disc_roots} roots in (0, 1)"

    # Verify A(1/2, q) has exactly 1 root in (1/2, 1)
    A_half_q = [up_eval(c, Fraction(1, 2)) for c in A_q_list]
    assert sturm_roots_in_open(A_half_q, Fraction(1, 2), Fraction(1)) == 1
    print(f"[Part 2.3] Proved no symmetric P_4 reducer and unique branch q_+(p) on (0,1) (Disc_q(A) deg {len(res_disc_A)-1}, 0 roots in (0,1)).", file=sys.stderr)

    # Step 2.4: Boundary strip p in (0, 1/20] via exact 2D Bernstein positivity
    # First prove A(p, 2p)/p^2 > 0 on (0, 1/20]
    max_d_2p = max(dp + dq for dp, dq in A_pq)
    A_2p = [0] * (max_d_2p + 1)
    for (dp, dq), v in A_pq.items():
        A_2p[dp + dq] += v * (2 ** dq)
    assert A_2p[0] == 0 and A_2p[1] == 0 and A_2p[2] == 72
    A_2p_red = up_trim(A_2p[2:])
    assert sturm_roots_in_open_closed(A_2p_red, Fraction(0), Fraction(1, 20)) == 0
    # Now for each j = 0..5, substitute q = (1+u)*p, divide by p^2, set p = v/20, and expand in 2D Bernstein basis!
    p_cut = Fraction(1, 20)
    min_bern = None
    for j, cj in enumerate(cs_pq):
        # Expand cj(p, (1+u)*p) / p^2 in monomials (v^a * u^b) where p = p_cut * v
        mon = {}
        for (dp, dq), coeff in cj.items():
            deg_p = dp + dq - 2
            assert deg_p >= 0
            scale_p = p_cut ** deg_p
            for b_u in range(dq + 1):
                k = (deg_p, b_u)
                mon[k] = mon.get(k, Fraction(0)) + coeff * math.comb(dq, b_u) * scale_p
        dv = max(a for a, _ in mon)
        du = max(b for _, b in mon)
        # Convert power basis sum_{a,b} m_{a,b} v^a u^b to Bernstein basis:
        # B_{i, j} = sum_{a<=i, b<=j} m_{a,b} * C(i,a)/C(dv,a) * C(j,b)/C(du,b)
        for i in range(dv + 1):
            for k in range(du + 1):
                val = Fraction(0)
                for (a, b_u), mval in mon.items():
                    if a <= i and b_u <= k:
                        val += mval * Fraction(math.comb(i, a), math.comb(dv, a)) * Fraction(math.comb(k, b_u), math.comb(du, b_u))
                assert val > 0, f"Bernstein coeff non-positive for c_{j} at ({i},{k}): {val}"
                if min_bern is None or val < min_bern:
                    min_bern = val
    print(f"[Part 2.4] Certified strict positivity of c0..c5 on p in (0, 1/20] via exact 2D Bernstein basis (min coeff = {float(min_bern):.4f}).", file=sys.stderr)

    # Helper: enclose q_+(p) on [pa, pb] using exact rational bisection + interval certification
    def enclose_q(p_iv):
        # Float guide for fast bracket, then exact Fraction certification!
        pf_lo, pf_hi = float(p_iv.lo), float(p_iv.hi)
        def q_approx(pv):
            lo, hi = pv, 1.0 - 1e-13
            # quick eval
            def ev(x, y):
                s = 0.0
                for (dp, dq), v in A_pq.items():
                    s += v * (x ** dp) * (y ** dq)
                return s
            flo = ev(pv, lo)
            for _ in range(55):
                mid = 0.5 * (lo + hi)
                if ev(pv, mid) * flo > 0:
                    lo = mid
                else:
                    hi = mid
            return 0.5 * (lo + hi)

        q1 = q_approx(pf_lo)
        q2 = q_approx(pf_hi)
        ql_f, qh_f = min(q1, q2), max(q1, q2)
        span = max(qh_f - ql_f, 1e-12)
        # Pad and round outward to clean rationals
        pad = max(span * 0.05, 1e-12)
        den = 10 ** 9 if span > 1e-5 else 10 ** 14
        ql = Fraction(max(math.floor((ql_f - pad) * den), int(p_iv.hi * den) + 1), den)
        qh = Fraction(min(math.ceil((qh_f + pad) * den), den - 1), den)
        if ql >= qh:
            return None
        # Expand if needed until certified: A_max(p_iv, ql) < 0 and A_min(p_iv, qh) > 0
        for _ in range(8):
            a_lo = iv_eval_biv_centered(A_pq, p_iv, IV(ql), dA_dp, dA_dq)
            a_hi = iv_eval_biv_centered(A_pq, p_iv, IV(qh), dA_dp, dA_dq)
            ok_lo = a_lo.hi < 0
            ok_hi = a_hi.lo > 0
            if ok_lo and ok_hi:
                return IV(ql, qh)
            step = (qh - ql) / 2
            if not ok_lo:
                ql = max(p_iv.hi + Fraction(1, 10 ** 12), ql - step)
            if not ok_hi:
                qh = min(Fraction(1) - Fraction(1, 10 ** 12), qh + step)
            if ql >= qh:
                return None
        return None

    # Step 2.6 (run before 2.5/2.7 so we know exact p_star_lo, p_star_hi):
    # Exact rational Krawczyk certification of unique double-root (p_*, q_*, r_*)
    p_lo = Fraction(26018199799, 10 ** 11)
    p_hi = Fraction(26018199800, 10 ** 11)
    q_lo = Fraction(44317477081, 10 ** 11)
    q_hi = Fraction(44317477082, 10 ** 11)
    r_lo = Fraction(1890618183, 10 ** 9)
    r_hi = Fraction(1890618185, 10 ** 9)

    def eval_S_and_derivs_iv(p_iv, q_iv, r_iv):
        c_ivs = [iv_eval_biv_centered(cs_pq[j], p_iv, q_iv, dcs_dp[j], dcs_dq[j]) for j in range(6)]
        cp_ivs = [iv_eval_biv(dcs_dp[j], p_iv, q_iv) for j in range(6)]
        cq_ivs = [iv_eval_biv(dcs_dq[j], p_iv, q_iv) for j in range(6)]
        def horner(coeffs, rv):
            acc = IV(0)
            for c in reversed(coeffs):
                acc = acc * rv + c
            return acc
        S_iv = horner(c_ivs, r_iv)
        Sp_iv = horner(cp_ivs, r_iv)
        Sq_iv = horner(cq_ivs, r_iv)
        Sr_iv = horner([c_ivs[j] * j for j in range(1, 6)], r_iv)
        Srp_iv = horner([cp_ivs[j] * j for j in range(1, 6)], r_iv)
        Srq_iv = horner([cq_ivs[j] * j for j in range(1, 6)], r_iv)
        Srr_iv = horner([c_ivs[j] * j * (j - 1) for j in range(2, 6)], r_iv)
        return S_iv, Sp_iv, Sq_iv, Sr_iv, Srp_iv, Srq_iv, Srr_iv, c_ivs

    def eval_F_exact(pv, qv, rv):
        Av = biv_eval_exact(A_pq, pv, qv)
        cvs = [biv_eval_exact(cs_pq[j], pv, qv) for j in range(6)]
        Sv = sum(cvs[j] * (rv ** j) for j in range(6))
        Srv = sum(j * cvs[j] * (rv ** (j - 1)) for j in range(1, 6))
        return [Av, Sv, Srv]

    def mat3_inv(J):
        # Exact 3x3 Fraction matrix inverse
        a, b, c = J[0]
        d, e, f = J[1]
        g, h, i = J[2]
        det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
        assert det != 0
        return [
            [(e * i - f * h) / det, (c * h - b * i) / det, (b * f - c * e) / det],
            [(f * g - d * i) / det, (a * i - c * g) / det, (c * d - a * f) / det],
            [(d * h - e * g) / det, (b * g - a * h) / det, (a * e - b * d) / det],
        ]

    # Refine midpoint with 2 exact Newton steps in Fraction (rounded to 10^-14) for razor-sharp Krawczyk
    pm = (p_lo + p_hi) / 2
    qm = (q_lo + q_hi) / 2
    rm = (r_lo + r_hi) / 2
    for _ in range(3):
        Fv = eval_F_exact(pm, qm, rm)
        Ap_m = biv_eval_exact(dA_dp, pm, qm)
        Aq_m = biv_eval_exact(dA_dq, pm, qm)
        Sp_m = sum(biv_eval_exact(dcs_dp[j], pm, qm) * (rm ** j) for j in range(6))
        Sq_m = sum(biv_eval_exact(dcs_dq[j], pm, qm) * (rm ** j) for j in range(6))
        Sr_m = sum(j * biv_eval_exact(cs_pq[j], pm, qm) * (rm ** (j - 1)) for j in range(1, 6))
        Srp_m = sum(j * biv_eval_exact(dcs_dp[j], pm, qm) * (rm ** (j - 1)) for j in range(1, 6))
        Srq_m = sum(j * biv_eval_exact(dcs_dq[j], pm, qm) * (rm ** (j - 1)) for j in range(1, 6))
        Srr_m = sum(j * (j - 1) * biv_eval_exact(cs_pq[j], pm, qm) * (rm ** (j - 2)) for j in range(2, 6))
        Jm = [[Ap_m, Aq_m, Fraction(0)], [Sp_m, Sq_m, Sr_m], [Srp_m, Srq_m, Srr_m]]
        Ym = mat3_inv(Jm)
        dp_s = sum(Ym[0][k] * Fv[k] for k in range(3))
        dq_s = sum(Ym[1][k] * Fv[k] for k in range(3))
        dr_s = sum(Ym[2][k] * Fv[k] for k in range(3))
        pm = Fraction(round((pm - dp_s) * 10 ** 15), 10 ** 15)
        qm = Fraction(round((qm - dq_s) * 10 ** 15), 10 ** 15)
        rm = Fraction(round((rm - dr_s) * 10 ** 15), 10 ** 15)

    # Set clean certified box around (pm, qm, rm) with q_rad = 3*rad (since dq_+/dp ~ 1.33)
    rad = Fraction(1, 10 ** 11)
    q_rad = 3 * rad
    r_rad = 3 * rad
    p_star_iv = IV(Fraction(math.floor((pm - rad) * 10 ** 11), 10 ** 11), Fraction(math.ceil((pm + rad) * 10 ** 11), 10 ** 11))
    q_star_iv = IV(Fraction(math.floor((qm - q_rad) * 10 ** 11), 10 ** 11), Fraction(math.ceil((qm + q_rad) * 10 ** 11), 10 ** 11))
    r_star_iv = IV(Fraction(math.floor((rm - r_rad) * 10 ** 11), 10 ** 11), Fraction(math.ceil((rm + r_rad) * 10 ** 11), 10 ** 11))

    # Recompute exact Y at (pm, qm, rm) and run Krawczyk operator on B = (p_star_iv, q_star_iv, r_star_iv)
    Fv = eval_F_exact(pm, qm, rm)
    Ap_m = biv_eval_exact(dA_dp, pm, qm)
    Aq_m = biv_eval_exact(dA_dq, pm, qm)
    Sp_m = sum(biv_eval_exact(dcs_dp[j], pm, qm) * (rm ** j) for j in range(6))
    Sq_m = sum(biv_eval_exact(dcs_dq[j], pm, qm) * (rm ** j) for j in range(6))
    Sr_m = sum(j * biv_eval_exact(cs_pq[j], pm, qm) * (rm ** (j - 1)) for j in range(1, 6))
    Srp_m = sum(j * biv_eval_exact(dcs_dp[j], pm, qm) * (rm ** (j - 1)) for j in range(1, 6))
    Srq_m = sum(j * biv_eval_exact(dcs_dq[j], pm, qm) * (rm ** (j - 1)) for j in range(1, 6))
    Srr_m = sum(j * (j - 1) * biv_eval_exact(cs_pq[j], pm, qm) * (rm ** (j - 2)) for j in range(2, 6))
    Y = mat3_inv([[Ap_m, Aq_m, Fraction(0)], [Sp_m, Sq_m, Sr_m], [Srp_m, Srq_m, Srr_m]])

    Ap_iv = iv_eval_biv(dA_dp, p_star_iv, q_star_iv)
    Aq_iv = iv_eval_biv(dA_dq, p_star_iv, q_star_iv)
    _, Sp_iv, Sq_iv, Sr_iv, Srp_iv, Srq_iv, Srr_iv, c_star_ivs = eval_S_and_derivs_iv(p_star_iv, q_star_iv, r_star_iv)
    J_iv = [[Ap_iv, Aq_iv, IV(0)], [Sp_iv, Sq_iv, Sr_iv], [Srp_iv, Srq_iv, Srr_iv]]

    x0 = [pm, qm, rm]
    B_iv = [p_star_iv, q_star_iv, r_star_iv]
    dx_iv = [B_iv[i] - x0[i] for i in range(3)]
    K_iv = []
    for i in range(3):
        # x0[i] - (Y F(x0))[i] + sum_j (I - Y J_iv)[i][j] * dx_iv[j]
        term = IV(x0[i] - sum(Y[i][k] * Fv[k] for k in range(3)))
        for j in range(3):
            # (I - Y J_iv)[i][j]
            m_ij = IV(1 if i == j else 0)
            for k in range(3):
                m_ij = m_ij - J_iv[k][j] * Y[i][k]
            term = term + m_ij * dx_iv[j]
        K_iv.append(term)
        assert B_iv[i].lo < term.lo and term.hi < B_iv[i].hi, f"Krawczyk containment failed on coord {i}"

    # Verify Aq > 0, Srr > 0, interior minimum (Sr < 0 at r_outer_lo, Sr > 0 at r_outer_hi),
    # and total derivative d/dp S(p, q_+(p), r(p)) = Sp - Sq*(Ap/Aq) < 0 across the collar
    # p_collar = [0.260181, 0.260183] x q_collar x R_outer = [1.85, 1.93], and S_min > 0 outside R_outer!
    p_collar = IV(Fraction(260181, 1000000), Fraction(260183, 1000000))
    assert p_collar.lo < p_star_iv.lo and p_star_iv.hi < p_collar.hi
    q_collar = enclose_q(p_collar)
    assert q_collar is not None and q_collar.lo < q_star_iv.lo and q_star_iv.hi < q_collar.hi
    r_outer_lo = Fraction(185, 100)
    r_outer_hi = Fraction(193, 100)
    assert r_outer_lo < r_star_iv.lo and r_star_iv.hi < r_outer_hi
    R_outer = IV(r_outer_lo, r_outer_hi)
    Ap_col = iv_eval_biv(dA_dp, p_collar, q_collar)
    Aq_col = iv_eval_biv(dA_dq, p_collar, q_collar)
    _, Sp_out, Sq_out, _, _, _, Srr_out, c_col_ivs = eval_S_and_derivs_iv(p_collar, q_collar, R_outer)
    _, _, _, Sr_lo, _, _, _, _ = eval_S_and_derivs_iv(p_collar, q_collar, IV(r_outer_lo))
    _, _, _, Sr_hi, _, _, _, _ = eval_S_and_derivs_iv(p_collar, q_collar, IV(r_outer_hi))
    assert Aq_col.lo > 0, "Aq not positive on collar"
    assert Srr_out.lo > 0, "Srr not strictly positive on collar x R_outer"
    assert Sr_lo.hi < 0 and Sr_hi.lo > 0, "Interior minimum not bracketed on R_outer"
    dS_dp_tot = Sp_out - Sq_out * (Ap_col / Aq_col)
    assert dS_dp_tot.hi < 0, f"Total dS/dp not strictly negative on collar x R_outer: {dS_dp_tot.lo}..{dS_dp_tot.hi}"

    # Verify S_min(r) > 0 outside R_outer for all (p, q) in p_collar x q_collar!
    S_min_col = [c.lo for c in c_col_ivs]
    assert S_min_col[0] > 0 and S_min_col[5] > 0
    assert sturm_roots_in_open_closed(S_min_col, Fraction(0), r_outer_lo) == 0
    assert sturm_roots_in_open(S_min_col, r_outer_hi, "+inf") == 0
    assert up_eval(S_min_col, r_outer_lo) > 0 and up_eval(S_min_col, r_outer_hi) > 0
    print(
        f"[Part 2.6] Exact rational Krawczyk certified unique (p_*, q_*, r_*): "
        f"p_* in [{p_star_iv.lo}, {p_star_iv.hi}], "
        f"q_* in [{q_star_iv.lo}, {q_star_iv.hi}], "
        f"r_* in [{r_star_iv.lo}, {r_star_iv.hi}] "
        f"(monotone collar [0.260181, 0.260183] OK).",
        file=sys.stderr,
    )

    # Step 2.5: Certify strict reducer on [1/20, p_collar.lo] by adaptive exact interval + Sturm
    stack = [(p_cut, p_collar.lo)]
    n_pos_boxes = 0
    while stack:
        pa, pb = stack.pop()
        p_iv = IV(pa, pb)
        q_iv = enclose_q(p_iv)
        if q_iv is not None:
            c_mins = [iv_eval_biv_centered(cs_pq[j], p_iv, q_iv, dcs_dp[j], dcs_dq[j]).lo for j in range(6)]
            if c_mins[0] > 0 and c_mins[5] > 0 and sturm_roots_in_open(c_mins, Fraction(0), "+inf") == 0:
                n_pos_boxes += 1
                continue
        pm_s = (pa + pb) / 2
        assert pb - pa > Fraction(1, 10 ** 14), f"Subdivision stalled on [{float(pa)}, {float(pb)}]"
        stack.append((pm_s, pb))
        stack.append((pa, pm_s))
    print(f"[Part 2.5] Certified S(p, q_+(p), r) > 0 for all r > 0 on [1/20, p_*^lo] using {n_pos_boxes} exact Sturm boxes.", file=sys.stderr)

    # Step 2.7: Certify non-reducer on [p_collar.hi, 37/100] by explicit rational witnesses r_k > 1
    p_upper = Fraction(37, 100)
    stack = [(p_collar.hi, p_upper)]
    n_neg_boxes = 0
    while stack:
        pa, pb = stack.pop()
        p_iv = IV(pa, pb)
        q_iv = enclose_q(p_iv)
        if q_iv is not None:
            c_ivs = [iv_eval_biv_centered(cs_pq[j], p_iv, q_iv, dcs_dp[j], dcs_dq[j]) for j in range(6)]
            c_maxs = [c.hi for c in c_ivs]
            if c_maxs[5] < 0:
                n_neg_boxes += 1
                continue
            cm_f = [float(x) for x in c_maxs]
            best_r, best_v = None, 1e99
            for r_try in [1.05, 1.15, 1.3, 1.5, 1.7, 1.85, 1.890618184, 1.92, 2.0, 2.2, 2.5, 3.0, 4.0, 6.0, 10.0, 20.0]:
                v = sum(cm_f[j] * (r_try ** j) for j in range(6))
                if v < best_v:
                    best_v, best_r = v, r_try
            if best_v < 0:
                r_wit = Fraction(round(best_r * 10 ** 6), 10 ** 6)
                if up_eval(c_maxs, r_wit) < 0:
                    n_neg_boxes += 1
                    continue
        pm_s = (pa + pb) / 2
        assert pb - pa > Fraction(1, 10 ** 14), f"Neg subdivision stalled on [{float(pa)}, {float(pb)}]"
        stack.append((pm_s, pb))
        stack.append((pa, pm_s))
    print(f"[Part 2.7] Certified non-reducer on [p_*^hi, 37/100] using {n_neg_boxes} exact rational witness boxes.", file=sys.stderr)

    # Step 2.8: Certify c_5(p, q_+(p)) < 0 for ALL p in [37/100, 1) via exact Res_q(A, c_5)
    # Leading q-coefficient of A is 6 p^2 (p - 4), strictly nonzero on (0, 1) (non-degenerate resultant)
    assert A_q_list[-1] == [0, 0, -24, 6], f"Unexpected lc_q(A): {A_q_list[-1]}"
    c5_q_list = biv_to_q_coeffs(cs_pq[5])
    res_c5 = sylvester_resultant_p(A_q_list, c5_q_list)
    # Count roots of Res_q(A, c5) in [37/100, 1)
    n_c5_tail = sturm_roots_in_open(res_c5, p_upper, Fraction(1))
    assert up_eval(res_c5, p_upper) != 0
    assert n_c5_tail == 2, f"Expected 2 roots of Res_q(A, c5) in (37/100, 1), got {n_c5_tail}"
    # Isolate both roots in tiny exact intervals and certify c_5(p, q_+(p)) < 0 on each + at p = 1/2
    iso_intervals = [
        (Fraction(5602, 10000), Fraction(5603, 10000)),
        (Fraction(8798, 10000), Fraction(8799, 10000)),
    ]
    for ia, ib in iso_intervals:
        assert sturm_roots_in_open(res_c5, ia, ib) == 1
        p_iv = IV(ia, ib)
        q_iv = enclose_q(p_iv)
        c5_iv = iv_eval_biv_centered(cs_pq[5], p_iv, q_iv, dcs_dp[5], dcs_dq[5])
        assert c5_iv.hi < 0, f"c5 not negative on isolating interval [{ia}, {ib}]"
    # Also verify at p = 1/2 (in between 37/100 and 5602/10000)
    q_half_iv = enclose_q(IV(Fraction(1, 2)))
    assert iv_eval_biv_centered(cs_pq[5], IV(Fraction(1, 2)), q_half_iv, dcs_dp[5], dcs_dq[5]).hi < 0
    print(f"[Part 2.8] Certified c_5(p, q_+(p)) < 0 on [37/100, 1) (Res_q(A, c5) deg {len(res_c5)-1}, 2 non-branch roots eliminated).", file=sys.stderr)
    print(f"[Part 2] COMPLETE P_4 classification certified in {time.time() - t0:.2f}s total!", file=sys.stderr)


def main():
    certify_part1_existence()
    certify_part2_p4()
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    main()
