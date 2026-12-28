#!/usr/bin/env python3
"""
Certified computation: a cubic Kolmogorov system  x' = x p(x,y), y' = y q(x,y),  deg p, q <= 2,
with a weak focus of order 6 at A = (1,1) and a weak focus of order 1 at B = (103/40, 107/125),
the six Lyapunov conditions at A being independent.  By the Bautin argument (see README.md)
this gives 6 + 1 = 7 small-amplitude limit cycles in the open first quadrant for suitable
rational p, q (the 7-cycle system lies in an explicit small neighbourhood of the certified one,
but is not written down).

Standard library only.  All certified quantities are computed in exact rational arithmetic or in
interval arithmetic with rational endpoints rounded outward; floats are used only to choose the
preconditioning matrix Y of the Krawczyk test, which does not affect rigour.  Prints a summary and,
on its last line, {"interval": ["7", "7"]} if every check passes (otherwise it exits with an error).
"""
import json
import math
import sys
from fractions import Fraction as F
from decimal import Decimal, getcontext

# ----------------------------------------------------------------------------------------------
# 1. Interval arithmetic: endpoints are Fractions, rounded outward to PREC significant bits.
# ----------------------------------------------------------------------------------------------
PREC = 400


def _down(x):
    if x == 0:
        return x
    e = (abs(x.numerator).bit_length() - x.denominator.bit_length()) - PREC
    if e < 0:
        s = 1 << (-e)
        return F(math.floor(x * s), s)
    s = 1 << e
    return F(math.floor(x / s) * s)


def _up(x):
    return -_down(-x)


class I:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        lo, hi = F(lo), F(hi)
        assert lo <= hi
        self.lo, self.hi = lo, hi

    @staticmethod
    def r(lo, hi):
        return I(_down(lo), _up(hi))

    @staticmethod
    def _c(o):
        return o if isinstance(o, I) else I(F(o))

    def __add__(s, o):
        o = I._c(o)
        return I.r(s.lo + o.lo, s.hi + o.hi)
    __radd__ = __add__

    def __sub__(s, o):
        o = I._c(o)
        return I.r(s.lo - o.hi, s.hi - o.lo)

    def __rsub__(s, o):
        return I._c(o) - s

    def __neg__(s):
        return I(-s.hi, -s.lo)

    def __mul__(s, o):
        o = I._c(o)
        ps = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi)
        return I.r(min(ps), max(ps))
    __rmul__ = __mul__

    def __truediv__(s, o):
        o = I._c(o)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError('interval division by an interval containing 0')
        qs = (s.lo / o.lo, s.lo / o.hi, s.hi / o.lo, s.hi / o.hi)
        return I.r(min(qs), max(qs))

    def __rtruediv__(s, o):
        return I._c(o) / s

    def contains0(s):
        return s.lo <= 0 <= s.hi

    def mag(s):
        return max(abs(s.lo), abs(s.hi))

    def mig(s):
        return F(0) if s.contains0() else min(abs(s.lo), abs(s.hi))

    def mid(s):
        return (s.lo + s.hi) / 2

    def __repr__(s):
        return '[%.10e, %.10e]' % (float(s.lo), float(s.hi))


# ----------------------------------------------------------------------------------------------
# 2. First-order forward-mode derivatives over any number type (Fraction or I).
#    GD(v, g): value v, gradient g (list, or None for a constant).
# ----------------------------------------------------------------------------------------------
class GD:
    __slots__ = ('v', 'g')

    def __init__(self, v, g):
        self.v, self.g = v, g

    @staticmethod
    def _c(o):
        return o if isinstance(o, GD) else GD(o, None)

    def __add__(s, o):
        o = GD._c(o)
        if o.g is None:
            return GD(s.v + o.v, s.g)
        if s.g is None:
            return GD(s.v + o.v, o.g)
        return GD(s.v + o.v, [a + b for a, b in zip(s.g, o.g)])
    __radd__ = __add__

    def __neg__(s):
        return GD(-s.v, None if s.g is None else [-a for a in s.g])

    def __sub__(s, o):
        return s + (-GD._c(o))

    def __rsub__(s, o):
        return GD._c(o) + (-s)

    def __mul__(s, o):
        o = GD._c(o)
        if o.g is None:
            return GD(s.v * o.v, None if s.g is None else [a * o.v for a in s.g])
        if s.g is None:
            return GD(s.v * o.v, [s.v * b for b in o.g])
        return GD(s.v * o.v, [s.v * b + o.v * a for a, b in zip(s.g, o.g)])
    __rmul__ = __mul__

    def __truediv__(s, o):
        o = GD._c(o)
        q = s.v / o.v
        if o.g is None:
            return GD(q, None if s.g is None else [a / o.v for a in s.g])
        sg = s.g if s.g is not None else [F(0)] * len(o.g)
        return GD(q, [(a - q * b) / o.v for a, b in zip(sg, o.g)])

    def __rtruediv__(s, o):
        return GD._c(o) / s


def pick_exact(col):
    """pivot for exact (Fraction or GD-over-Fraction) elimination: first nonzero value"""
    for i, c in enumerate(col):
        v = c.v if isinstance(c, GD) else c
        if v != 0:
            return i
    raise ZeroDivisionError('singular system')


def pick_interval(col):
    """pivot for interval elimination: largest mignitude; refuse if it contains 0"""
    vals = [c.v if isinstance(c, GD) else I._c(c) for c in col]
    best = max(range(len(vals)), key=lambda i: vals[i].mig())
    if vals[best].contains0():
        raise ZeroDivisionError('no pivot bounded away from 0')
    return best


# ----------------------------------------------------------------------------------------------
# 3. Focal values by the formal first integral.  Equilibrium (x0, y0), u = x - x0, v = y - y0:
#    u' = (x0+u) p(x0+u, y0+v) = X_1 + X_2 + X_3,  v' = (y0+v) q(...),  X_j homogeneous of degree j.
#    The linear part [[a, b], [c, -a]] (zero trace) has the quadratic first integral
#    H2 = c u^2 - 2a uv - b v^2 (positive or negative definite when det = -a^2 - bc > 0).
#    We solve degree by degree for H = H2 + H3 + ... + H_{2K+2} with
#        X(H) = V_1 H2^2 + V_2 H2^3 + ... + V_K H2^{K+1}   (up to degree 2K+2).
#    At degree n:  D H_n = -sum_{j>=2} X_j . grad H_{n+1-j}  (+ V_{n/2-1} H2^{n/2} if n is even),
#    D = X_1 . grad on degree-n forms.  For n odd D is invertible; for n even its kernel is spanned
#    by H2^{n/2} and is complementary to its range; we normalise the coefficient of u^n in H_n to 0
#    (allowed as c != 0) and solve for (H_n, V) together.  V_1 = ... = V_{k-1} = 0 != V_k means a
#    weak focus of order k; the V_k agree with the return-map coefficients up to a positive factor
#    modulo the earlier ones (README.md; also cross-checked numerically in section 6).
# ----------------------------------------------------------------------------------------------
def shift_poly(P, x0, y0, zero):
    out = {}
    for (i, j), c in P.items():
        for a in range(i + 1):
            for b in range(j + 1):
                t = c * (math.comb(i, a) * math.comb(j, b) * x0 ** (i - a) * y0 ** (j - b))
                out[(a, b)] = out.get((a, b), zero) + t
    return out


def homog(Pd, n, zero):
    """coefficients of u^(n-k) v^k, k = 0..n"""
    return [Pd.get((n - k, k), zero) for k in range(n + 1)]


def pmul(f, g, zero):
    out = [zero] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            out[i + j] = out[i + j] + a * b
    return out


def d_du(h):
    n = len(h) - 1
    return [h[k] * (n - k) for k in range(n)]


def d_dv(h):
    n = len(h) - 1
    return [h[k] * k for k in range(1, n + 1)]


def solve(A, rhs, zero, pick):
    """Gaussian elimination (no entry is skipped, so derivative parts are always eliminated)."""
    n = len(A)
    M = [row[:] + [rhs[i]] for i, row in enumerate(A)]
    for c in range(n):
        r = pick([M[i][c] for i in range(c, n)]) + c
        M[c], M[r] = M[r], M[c]
        piv = M[c][c]
        for i in range(c + 1, n):
            f = M[i][c] / piv
            for k in range(c, n + 1):
                M[i][k] = M[i][k] - f * M[c][k]
    x = [zero] * n
    for i in range(n - 1, -1, -1):
        s = M[i][n]
        for k in range(i + 1, n):
            s = s - M[i][k] * x[k]
        x[i] = s / M[i][i]
    return x


def field_parts(p, q, x0, y0, zero):
    """homogeneous parts (P_n, Q_n), n = 1..3, of u' = (x0+u) p, v' = (y0+v) q.
    Uses p(x0,y0) = q(x0,y0) = 0 (true for every system of the family, by construction)."""
    ps, qs = shift_poly(p, x0, y0, zero), shift_poly(q, x0, y0, zero)
    parts = {}
    for n in (1, 2, 3):
        P = [c * x0 for c in homog(ps, n, zero)]       # x0 * p_n
        Q = [c * y0 for c in homog(qs, n, zero)]       # y0 * q_n
        if n >= 2:
            pn1, qn1 = homog(ps, n - 1, zero), homog(qs, n - 1, zero)
            P = [P[k] + (pn1[k] if k < n else zero) for k in range(n + 1)]       # + u * p_{n-1}
            Q = [Q[k] + (qn1[k - 1] if k >= 1 else zero) for k in range(n + 1)]  # + v * q_{n-1}
        parts[n] = (P, Q)
    return parts


def focal(p, q, x0, y0, K, zero, one, pick):
    """returns (trace, det, a, b, c, [V_1..V_K]); the V_k assume trace 0 (exactly 0 in the family)"""
    parts = field_parts(p, q, x0, y0, zero)
    (a11, a12), (a21, a22) = parts[1]
    tr = a11 + a22
    det = a11 * a22 - a12 * a21
    a, b, c = (a11 - a22) / 2, a12, a21
    parts[1] = ([a, b], [c, -a])
    H2 = [c, -2 * a, -b]
    H, V, H2pow = {2: H2}, [], {1: H2}
    for n in range(3, 2 * K + 3):
        R = [zero] * (n + 1)
        for j in (2, 3):
            m = n + 1 - j
            if m < 2:
                continue
            Pj, Qj = parts[j]
            t1, t2 = pmul(Pj, d_du(H[m]), zero), pmul(Qj, d_dv(H[m]), zero)
            R = [R[k] - t1[k] - t2[k] for k in range(n + 1)]
        D = [[zero] * (n + 1) for _ in range(n + 1)]
        for i in range(n + 1):           # D(u^(n-i) v^i) = a(n-2i) e_i + b(n-i) e_{i+1} + c i e_{i-1}
            D[i][i] = a * (n - 2 * i)
            if i + 1 <= n:
                D[i + 1][i] = b * (n - i)
            if i >= 1:
                D[i - 1][i] = c * i
        if n % 2 == 1:
            H[n] = solve(D, R, zero, pick)
        else:
            k = n // 2
            if k not in H2pow:
                H2pow[k] = pmul(H2pow[k - 1], H2, zero)
            W = H2pow[k]
            A = [D[r][:] + [-W[r]] for r in range(n + 1)]
            A.append([one] + [zero] * n + [zero])          # normalisation: coefficient of u^n is 0
            sol = solve(A, R + [zero], zero, pick)
            H[n] = sol[:n + 1]
            V.append(sol[n + 1])
    return tr, det, a, b, c, V


# ----------------------------------------------------------------------------------------------
# 4. The family.  p = sum p_ij x^i y^j, q = sum q_ij x^i y^j over MON.  Six linear conditions:
#    p(A) = q(A) = 0, trace at A = 0, p(B) = q(B) = 0, trace at B = 0 (trace at an equilibrium (x,y)
#    of the Kolmogorov field is x p_x + y q_y).  Their exact rational null space is 6-dimensional
#    (so the six conditions are independent); its basis vectors are indexed by the free coefficients
#    p_11, p_02, q_01, q_20, q_11, q_02.  We work in the chart q_02 = 1, unknowns
#    z = (p_11, p_02, q_01, q_20, q_11); time rescaling makes q_02 = 1 no restriction.
# ----------------------------------------------------------------------------------------------
MON = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
XA, YA = F(1), F(1)
XB, YB = F(103, 40), F(107, 125)


def lin_rows():
    rows = []
    for (x, y) in ((XA, YA), (XB, YB)):
        ev = [x ** i * y ** j for (i, j) in MON]
        dx = [i * x ** (i - 1) * y ** j if i > 0 else F(0) for (i, j) in MON]
        dy = [j * x ** i * y ** (j - 1) if j > 0 else F(0) for (i, j) in MON]
        zero6 = [F(0)] * 6
        rows.append(ev + zero6)                                       # p(x,y) = 0
        rows.append(zero6 + ev)                                       # q(x,y) = 0
        rows.append([x * t for t in dx] + [y * t for t in dy])        # x p_x + y q_y = 0
    return rows


def nullspace(rows, n):
    M = [r[:] for r in rows]
    piv, rk = [], 0
    for c in range(n):
        pr = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if pr is None:
            continue
        M[rk], M[pr] = M[pr], M[rk]
        f = M[rk][c]
        M[rk] = [x / f for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c] != 0:
                g = M[i][c]
                M[i] = [a - g * b for a, b in zip(M[i], M[rk])]
        piv.append(c)
        rk += 1
    free = [c for c in range(n) if c not in piv]
    basis = []
    for fc in free:
        v = [F(0)] * n
        v[fc] = F(1)
        for i, pc in enumerate(piv):
            v[pc] = -M[i][fc]
        basis.append(v)
    return basis, free


ROWS = lin_rows()
NB, FREE = nullspace(ROWS, 12)


def coeffs(z):
    """coefficient vector (p_00..p_02, q_00..q_02) = sum_k z_k NB[k] + NB[5]"""
    out = []
    for i in range(12):
        acc = NB[5][i]
        for k in range(5):
            acc = z[k] * NB[k][i] + acc
        out.append(acc)
    return out


def evaluate(z, zero, one, pick, KA=6, KB=1):
    c = coeffs(z)
    p = {m: c[i] for i, m in enumerate(MON)}
    q = {m: c[6 + i] for i, m in enumerate(MON)}
    return focal(p, q, XA, YA, KA, zero, one, pick), focal(p, q, XB, YB, KB, zero, one, pick)


# ----------------------------------------------------------------------------------------------
# 5. The certificate.  ZHAT is an approximate zero of (V_1..V_5 at A); Krawczyk's test on the box
#    X = ZHAT + [-RAD, RAD]^5 proves a unique exact zero z* in X and that the Jacobian of
#    (V_1..V_5) is nonsingular on X; interval enclosures over X then bound V_6(A), det(A), det(B),
#    V_1(B) away from 0.
# ----------------------------------------------------------------------------------------------
ZHAT = [F(n, 10 ** 45) for n in (
    2226670261383524937875026525875786435971612514,
    -748278136098402216695497735155291460681123630,
    -1936700843408463794307789743154741544751574215,
    -1011178227230425770741171271398343291083834061,
    -53911588216638116952099609724868948317782964)]
RAD = F(1, 10 ** 20)


def invert_float(A):
    n = len(A)
    M = [row[:] + [1.0 if i == j else 0.0 for j in range(n)] for i, row in enumerate(A)]
    for c in range(n):
        r = max(range(c, n), key=lambda i: abs(M[i][c]))
        M[c], M[r] = M[r], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for i in range(n):
            if i != c:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[c])]
    return [row[n:] for row in M]


def dec(x, digits):
    """decimal display of a Fraction (display only)"""
    getcontext().prec = digits
    return str(Decimal(x.numerator) / Decimal(x.denominator))


def fail(msg):
    print('CHECK FAILED: ' + msg)
    sys.exit(1)


def main():
    out = []
    say = out.append
    # 5a. the linear conditions
    if len(NB) != 6 or FREE != [4, 5, 8, 9, 10, 11]:
        fail('unexpected null space of the linear conditions')
    for v in NB:
        if any(sum(r[i] * v[i] for i in range(12)) != 0 for r in ROWS):
            fail('null space basis does not satisfy the linear conditions')
    if not (XA > 0 and YA > 0 and XB > 0 and YB > 0 and (XA, YA) != (XB, YB)):
        fail('A, B not two distinct points of the open quadrant')
    say('linear conditions: 6 independent rows; family = 6-dim null space, chart q02 = 1')

    # 5b. exact residual at ZHAT
    n = 5
    (trA0, detA0, aA0, bA0, cA0, VA0), (trB0, detB0, _, bB0, _, VB0) = evaluate(ZHAT, F(0), F(1), pick_exact)
    Fz = VA0[:5]
    if trA0 != 0 or trB0 != 0:
        fail('traces not exactly zero at ZHAT')
    say('exact residual max |V_k(A)|, k=1..5, at ZHAT: %.3e' % float(max(abs(x) for x in Fz)))

    # 5c. Krawczyk test
    X = [I(zz - RAD, zz + RAD) for zz in ZHAT]
    Zv = [GD(X[k], [I(1) if j == k else I(0) for j in range(n)]) for k in range(n)]
    (trAX, detAX, aAX, bAX, cAX, VAX), (trBX, detBX, _, bBX, _, VBX) = evaluate(Zv, GD(I(0), None), GD(I(1), None), pick_interval)
    JX = [[g for g in VAX[k].g] for k in range(5)]            # interval Jacobian over X
    Y = [[F(x) for x in row] for row in invert_float([[float(e.mid()) for e in row] for row in JX])]
    YF = [sum((Y[i][k] * Fz[k] for k in range(n)), F(0)) for i in range(n)]
    M = [[(I(1) if i == j else I(0)) - sum((JX[k][j] * Y[i][k] for k in range(n)), I(0)) for j in range(n)]
         for i in range(n)]
    Dx = [I(-RAD, RAD) for _ in range(n)]
    K = [I(ZHAT[i] - YF[i]) + sum((M[i][j] * Dx[j] for j in range(n)), I(0)) for i in range(n)]
    inside = all(X[i].lo < K[i].lo and K[i].hi < X[i].hi for i in range(n))
    normM = max(sum(M[i][j].mag() for j in range(n)) for i in range(n))
    say('Krawczyk: K(X) inside interior of X: %s   ||I - Y J(X)||_inf <= %.3e   radius %.0e'
        % (inside, float(normM), float(RAD)))
    if not inside:
        fail('Krawczyk test')

    # 5d. enclosures over X
    V6A, V1B = VAX[5].v, VBX[0].v
    dA, dB = detAX.v, detBX.v
    say('over X:  V_6(A) in %r' % V6A)
    say('         det(A) in %r,  det(B) in %r' % (dA, dB))
    say('         V_1(B) in %r' % V1B)
    if V6A.contains0() or V1B.contains0() or dA.lo <= 0 or dB.lo <= 0:
        fail('a nondegeneracy condition')
    cX = coeffs(X)
    names = ['p00', 'p10', 'p01', 'p20', 'p11', 'p02', 'q00', 'q10', 'q01', 'q20', 'q11', 'q02']
    say('certified system (coefficients enclosed; q02 = 1, p11..q11 = z*):')
    for nm, cc in zip(names, cX):
        cc = I._c(cc)
        say('   %s in [%s, %s]' % (nm, dec(cc.lo, 30), dec(cc.hi, 30)) if cc.lo != cc.hi else '   %s = %s' % (nm, cc.lo))

    # ------------------------------------------------------------------------------------------
    # 6. Independent cross-check (not part of the proof): return-map coefficients eta_k of the
    #    Poincare map r -> r + sum_k eta_k r^k at A and B, computed at ZHAT by Lyapunov's polar
    #    method in 60-digit decimals (no shared code with section 3).  Expected:
    #    eta_3..eta_12 ~ 0 and eta_{2k+1} = pi V_k w^{2k-1} (-1/b)^k at the first nonzero V_k.
    # ------------------------------------------------------------------------------------------
    eA = polar_etas(coeffs(ZHAT), XA, YA, 13)
    eB = polar_etas(coeffs(ZHAT), XB, YB, 3)
    small = max(abs(eA[k]) for k in range(2, 13))
    predA = math.pi * float(VA0[5]) * math.sqrt(float(detA0)) ** 11 * (1 / float(bA0)) ** 6
    predB = -math.pi * float(VB0[0]) * math.sqrt(float(detB0)) / float(bB0)
    say('cross-check A: max |eta_k|, k=2..12: %.2e;  eta_13 = %.12e;  pi V6 w^11/b^6 = %.12e'
        % (small, float(eA[13]), predA))
    say('cross-check B: eta_3 = %.12e;  -pi V1 w/b = %.12e' % (float(eB[3]), predB))
    if small > 1e-30 or abs(float(eA[13]) / predA - 1) > 1e-9 or abs(float(eB[3]) / predB - 1) > 1e-9:
        fail('independent cross-check disagrees')

    say('RESULT: weak focus of order 6 at A=(1,1) with independent V_1..V_5 (and trace), weak focus of')
    say('order 1 at B=(103/40,107/125); trace(A), trace(B) independent parameters => 6 + 1 = 7 cycles.')
    print('\n'.join(out))
    print(json.dumps({"interval": ["7", "7"]}))


# ----------------------------------------------------------------------------------------------
# 6'. Lyapunov's polar method (cross-check only).  X = u, Y = -(a11 u + a12 v)/w turns the linear
#     part into a rotation; with X = r cos t, Y = r sin t, dr/dt = sum_k R_k(t) r^k; we expand
#     r(t; r0) = sum_k u_k(t) r0^k and read eta_k = u_k(2 pi).  Trigonometric polynomials are dicts
#     {harmonic: complex}; secular terms are dropped, which is exact when the lower eta vanish.
# ----------------------------------------------------------------------------------------------
class Cx:
    __slots__ = ('re', 'im')

    def __init__(self, re, im):
        self.re, self.im = re, im

    def __add__(s, o):
        return Cx(s.re + o.re, s.im + o.im)

    def __mul__(s, o):
        return Cx(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)

    def sc(s, k):
        return Cx(s.re * k, s.im * k)


def t_mul(a, b):
    out = {}
    for n1, x in a.items():
        for n2, y in b.items():
            k = n1 + n2
            out[k] = out[k] + x * y if k in out else x * y
    return out


def t_add(a, b):
    out = dict(a)
    for n1, y in b.items():
        out[n1] = out[n1] + y if n1 in out else y
    return out


def t_sc(a, k):
    return {n1: x.sc(k) for n1, x in a.items()}


def polar_etas(cf, x0, y0, N):
    getcontext().prec = 60
    D = lambda x: Decimal(F(x).numerator) / Decimal(F(x).denominator)
    Z, one = Decimal(0), Decimal(1)
    p = {m: D(cf[i]) for i, m in enumerate(MON)}
    q = {m: D(cf[6 + i]) for i, m in enumerate(MON)}
    x0, y0 = D(x0), D(y0)
    F1, F2 = {}, {}
    for (P, Fo, sx, sy) in ((p, F1, 1, 0), (q, F2, 0, 1)):
        for (i, j), c in P.items():
            for a in range(i + 1):
                for b in range(j + 1):
                    t = c * math.comb(i, a) * math.comb(j, b) * x0 ** (i - a) * y0 ** (j - b)
                    base = x0 if sx else y0
                    Fo[(a, b)] = Fo.get((a, b), Z) + base * t
                    Fo[(a + sx, b + sy)] = Fo.get((a + sx, b + sy), Z) + t
    a11, a12, a21, a22 = F1.get((1, 0), Z), F1.get((0, 1), Z), F2.get((1, 0), Z), F2.get((0, 1), Z)
    w = (a11 * a22 - a12 * a21).sqrt()
    h = one / 2
    cos_, sin_ = {1: Cx(h, Z), -1: Cx(h, Z)}, {1: Cx(Z, -h), -1: Cx(Z, h)}
    U = cos_
    Vt = t_sc(t_add(t_sc(sin_, w), t_sc(cos_, a11)), -one / a12)

    def part(Fo, d):
        acc = {}
        for (i, j), c in Fo.items():
            if i + j != d or c == 0:
                continue
            term = {0: Cx(one, Z)}
            for _ in range(i):
                term = t_mul(term, U)
            for _ in range(j):
                term = t_mul(term, Vt)
            acc = t_add(acc, t_sc(term, c))
        return acc
    Rr, T = {}, {}
    for d in (2, 3):
        g1 = part(F1, d)
        g2 = t_sc(t_add(t_sc(g1, a11), t_sc(part(F2, d), a12)), -one / w)
        Rr[d] = t_sc(t_add(t_mul(cos_, g1), t_mul(sin_, g2)), one / w)
        T[d] = t_sc(t_add(t_mul(cos_, g2), t_sc(t_mul(sin_, g1), -one)), one / w)
    Wser = [{0: Cx(one, Z)}]
    for k in range(1, N):
        wk = t_mul(T[2], Wser[k - 1])
        if k >= 2:
            wk = t_add(wk, t_mul(T[3], Wser[k - 2]))
        Wser.append(t_sc(wk, -one))
    R = {}
    for j in range(2, N + 1):
        acc = t_mul(Rr[2], Wser[j - 2])
        if j >= 3:
            acc = t_add(acc, t_mul(Rr[3], Wser[j - 3]))
        R[j] = acc
    # pi to 60 digits (Machin)
    getcontext().prec = 70

    def atan_inv(m):
        x = one / m
        s, t, k = x, x, 1
        while True:
            t = t * x * x
            term = t / (2 * k + 1)
            if term < Decimal(10) ** -72:
                break
            s = s - term if k % 2 else s + term
            k += 1
        return s
    pi = 16 * atan_inv(5) - 4 * atan_inv(239)
    getcontext().prec = 60
    u = {1: {0: Cx(one, Z)}}
    Cj = {1: {1: u[1]}}
    eta = {}
    for k in range(2, N + 1):
        for j in range(2, k + 1):
            acc = {}
            for i in range(1, k - j + 2):
                if (k - i) in Cj[j - 1]:
                    acc = t_add(acc, t_mul(u[i], Cj[j - 1][k - i]))
            Cj.setdefault(j, {})[k] = acc
        du = {}
        for j in range(2, k + 1):
            du = t_add(du, t_mul(R[j], Cj[j][k]))
        eta[k] = du.get(0, Cx(Z, Z)).re * 2 * pi
        uk, tot = {}, Cx(Z, Z)
        for m, x in du.items():
            if m == 0:
                continue
            # x e^{imt} integrates to x/(im) (e^{imt} - 1)
            co = Cx(x.im / m, -x.re / m)
            uk[m] = co
            tot = tot + co
        uk[0] = Cx(-tot.re, -tot.im)
        u[k] = uk
        Cj[1][k] = uk
    return eta


if __name__ == '__main__':
    main()
