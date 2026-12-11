#!/usr/bin/env python3
"""Computer-assisted proof of a nondegenerate fold (saddle-node) of periodic orbits in the
space-clamped Hodgkin-Huxley equations (1952 rate functions, gNa=120, gK=36, gl=0.3, ENa=115,
EK=-12, C=1, El=10.613), and an enclosure of the current J_LPC at which it occurs.

Method (see README.md): validated C^1 Taylor/Lohner integration in rigorous ball arithmetic of
the HH system extended by J (J' = 0) and its first variational equation, eleven Poincare section
maps around the cycle, and a Krawczyk test on the multiple-shooting form of the fold-extended
(Moore-Spence) system  P(y, J) = y,  D_yP(y, J) w = w,  ell . w = 1.  Then bounds on the other two
Floquet multipliers (stability) and the sign of the quadratic normal-form coefficient.
Only Python 3, NumPy and mpmath.  The last line printed is {"interval": [lo, hi]} for J_LPC.
"""
import math
import sys
import time
import json
from fractions import Fraction
import numpy as np
import mpmath

# Overflow / NaN may occur in rejected trial enclosures; every acceptance test below is a strict
# comparison that is False for NaN, so they are harmless and the warnings are silenced.
np.seterr(all='ignore')

# =============================================================================================
# Part 1.  Ball arithmetic
# =============================================================================================
"""Ball (midpoint-radius) arithmetic on numpy float64 arrays with rigorous rounding-error bounds.

A ball (m, r) denotes the set {x : |x - m| <= r} elementwise.  Every operation returns a ball that
contains the exact result for all inputs in the operand balls.  Rounding model: IEEE 754 binary64,
round to nearest (numpy's default), unit roundoff u = 2^-53; every float operation +,-,*,/ has
relative error at most u except for underflow, which is covered by an absolute term ETA per
operation.  Radii are computed in floating point and then multiplied by a factor (1 + c u) that
dominates the accumulated relative rounding error of the radius computation itself, plus an
absolute ETA term, so they are upper bounds.  Sums of n terms (np.sum / matmul in any order, with
or without FMA) have error at most gamma_n * sum |terms|, gamma_n = n u / (1 - n u) (Higham, Thm 3.1).

Only exp is not an arithmetic operation; it is enclosed with mpmath's interval context at 80 bits
and rounded outward to binary64 with an extra ulp.
"""

U = 2.0 ** -53
ETA = 2.0 ** -1074 * 4
_IV = mpmath.iv
_IV.prec = 80


def _fac(n):
    """Upper bound for 1 + gamma-type factor for a radius made of n rounded operations."""
    return 1.0 + (2 * n + 16) * U


class Ball:
    __slots__ = ('m', 'r')

    def __init__(self, m, r=None):
        self.m = np.asarray(m, dtype=float)
        self.r = np.zeros_like(self.m) if r is None else np.asarray(r, dtype=float)

    # ---------------- construction -------------------------------------------------------
    @staticmethod
    def exact(x):
        return Ball(np.asarray(x, dtype=float), np.zeros(np.shape(x)))

    @staticmethod
    def from_interval(lo, hi):
        lo = np.asarray(lo, float); hi = np.asarray(hi, float)
        m = 0.5 * lo + 0.5 * hi
        r = np.maximum(m - lo, hi - m)
        r = r * _fac(3) + ETA + U * np.abs(m)
        return Ball(m, r)

    @staticmethod
    def rational(p, q):
        """Ball containing p/q (p, q integers)."""
        m = p / q
        return Ball(np.asarray(m), np.asarray(abs(m) * U + ETA))

    def copy(self):
        return Ball(self.m.copy(), self.r.copy())

    @property
    def shape(self):
        return self.m.shape

    def __getitem__(self, idx):
        return Ball(self.m[idx], self.r[idx])

    def __setitem__(self, idx, val):
        if isinstance(val, Ball):
            self.m[idx] = val.m; self.r[idx] = val.r
        else:
            self.m[idx] = val; self.r[idx] = 0.0

    def lo(self):
        return np.nextafter(self.m - self.r, -np.inf)

    def hi(self):
        return np.nextafter(self.m + self.r, np.inf)

    def __repr__(self):
        return 'Ball(%r, %r)' % (self.m, self.r)

    # ---------------- arithmetic -----------------------------------------------------------
    def __neg__(self):
        return Ball(-self.m, self.r)

    def __add__(self, o):
        o = _b(o)
        m = self.m + o.m
        r = (self.r + o.r + U * np.abs(m)) * _fac(3) + ETA
        return Ball(m, r)

    __radd__ = __add__

    def __sub__(self, o):
        o = _b(o)
        m = self.m - o.m
        r = (self.r + o.r + U * np.abs(m)) * _fac(3) + ETA
        return Ball(m, r)

    def __rsub__(self, o):
        return _b(o) - self

    def __mul__(self, o):
        o = _b(o)
        m = self.m * o.m
        r = (np.abs(self.m) * o.r + self.r * np.abs(o.m) + self.r * o.r + U * np.abs(m)) * _fac(6) + ETA
        return Ball(m, r)

    __rmul__ = __mul__

    def recip(self):
        a = np.abs(self.m)
        d = (a - self.r) * (1 - 4 * U) - ETA          # lower bound of |x| over the ball
        if not np.all(d > 0):          # also catches NaN
            raise ZeroDivisionError('reciprocal of a ball containing 0')
        m = 1.0 / self.m
        r = (self.r / (a * d) + U * np.abs(m)) * _fac(4) + ETA
        return Ball(m, r)

    def __truediv__(self, o):
        return self * _b(o).recip()

    def __rtruediv__(self, o):
        return _b(o) * self.recip()

    def abs_hi(self):
        return (np.abs(self.m) + self.r) * _fac(1) + ETA

    def contains_interior(self, o):
        """True if ball o lies in the interior of self (elementwise, all)."""
        o = _b(o)
        lhs = (np.abs(o.m - self.m) + o.r) * _fac(3) + ETA
        return bool(np.all(lhs < self.r * (1 - 4 * U)))

    def union(self, o):
        o = _b(o)
        lo = np.minimum(self.lo(), o.lo()); hi = np.maximum(self.hi(), o.hi())
        return Ball.from_interval(lo, hi)

    def inflate(self, rel, absol):
        return Ball(self.m, self.r * (1 + rel) + absol * np.maximum(1.0, np.abs(self.m)))

    def sum(self, axis=None):
        n = self.m.size if axis is None else self.m.shape[axis]
        m = np.sum(self.m, axis=axis)
        r = (np.sum(self.r, axis=axis) + (n + 2) * U * np.sum(np.abs(self.m), axis=axis)) * _fac(n + 2) + n * ETA
        return Ball(m, r)

    def mid_ball(self):
        return Ball(self.m, np.zeros_like(self.m))


def _b(x):
    if isinstance(x, Ball):
        return x
    x = np.asarray(x, dtype=float)
    return Ball(x, np.zeros_like(x))


def bmatmul(A, B):
    """Ball matrix (or matrix-vector) product."""
    A = _b(A); B = _b(B)
    n = A.m.shape[-1]
    m = A.m @ B.m
    Am = np.abs(A.m)
    r = Am @ B.r + A.r @ (np.abs(B.m) + B.r) + (n + 2) * U * (Am @ np.abs(B.m))
    r = r * _fac(2 * n + 4) + (n + 1) * ETA
    return Ball(m, r)


def bexp(x):
    """Rigorous exp of a ball (elementwise), via mpmath intervals."""
    x = _b(x)
    lo = x.lo().ravel(); hi = x.hi().ravel()
    out_lo = np.empty_like(lo); out_hi = np.empty_like(hi)
    for i in range(lo.size):
        e = _IV.exp(_IV.mpf([float(lo[i]), float(hi[i])]))
        a = float(e.a); b = float(e.b)
        out_lo[i] = np.nextafter(np.nextafter(a, -np.inf), -np.inf)
        out_hi[i] = np.nextafter(np.nextafter(b, np.inf), np.inf)
    return Ball.from_interval(out_lo.reshape(x.m.shape), out_hi.reshape(x.m.shape))


def bconst(p, q=1):
    return Ball.rational(p, q)


def binv_point(Bm):
    """Rigorous enclosure of the inverse of an exact float matrix Bm (numpy)."""
    R = np.linalg.inv(Bm)
    E = Ball.exact(np.eye(Bm.shape[0])) - bmatmul(Ball.exact(R), Ball.exact(Bm))
    delta = np.max(np.sum(E.abs_hi(), axis=1)) * _fac(Bm.shape[0])
    if not delta < 0.5:
        raise ArithmeticError('inverse enclosure failed')
    normR = np.max(np.sum(np.abs(R), axis=1)) * _fac(Bm.shape[0])
    rad = delta / (1 - delta) * normR * _fac(4) + ETA
    return Ball(R, np.full(R.shape, rad))

# =============================================================================================
# Part 2.  Taylor coefficients of the extended Hodgkin-Huxley system
# =============================================================================================
"""Rigorous time-Taylor coefficients (with gradients) for the extended Hodgkin-Huxley system.

State y = (u, m, n, h, J, xu, xm, xn, xh)  (d = 9):
    u' = J - gNa m^3 h (u - ENa) - gK n^4 (u - EK) - gl (u - El)
    m' = am(u) - sm(u) m,  n' = an(u) - sn(u) n,  h' = ah(u) - sh(u) h      (s* = a* + b*)
    J' = 0
    xi' = D_x f(x, J) xi                                         (first variational equation)
with the 1952 rate functions
    am = Psi((25-u)/10), bm = 4 e^{-u/18}, an = Psi((10-u)/10)/10, bn = e^{-u/80}/8,
    ah = 0.07 e^{-u/20}, bh = 1/(e^{(30-u)/10} + 1),   Psi(w) = w/(e^w - 1) = 1/E(w),
    E(w) = (e^w - 1)/w = int_0^1 e^{sw} ds  (entire, positive).
Every rate function is expanded around u0 = u(0) (a ball): r(u0 + D) = sum_j r_j(u0) D^j and
composed with D(t) = u(t) - u0 through a table of the powers of D(t).  The coefficients r_j are
rigorous enclosures over the whole ball u0:
  * exponentials: r_j = c e^{a u0} a^j / j!;
  * Psi: Taylor coefficients e_j(w) = (1/j!) int_0^1 s^j e^{sw} ds of E, computed by the backward
    recurrence I_{j-1} = (e^w - w I_j)/j for I_j = int_0^1 s^j e^{sw} ds started at a high index
    with the enclosure I_J in [min(1,e^w), max(1,e^w)]/(J+1); e_j is increasing in w, so on a ball
    it is enclosed by the hull of its values at the two endpoints; Psi's coefficients are the
    reciprocal series (E > 0 on the range, so no division by 0);
  * bh: reciprocal series of 1 + e^{(30-u0)/10} e^{-D/10}.
Gradients (forward-mode automatic differentiation) are taken with respect to y(0): each Taylor
coefficient is stored as (value, d value / d y(0)), so that the coefficient y_k comes with
A_k = D_{y(0)} y_k enclosed over the ball of initial conditions.  The gradient of r_j(u0) is
(j + 1) r_{j+1}(u0) e_u.
"""

D = 9
IU, IM, IN, IH, IJ, XU, XM, XN, XH = range(9)

GNA = 120.0; GK = 36.0; ENA = 115.0; EK = -12.0
GL = Ball.rational(3, 10)
EL = Ball.rational(10613, 1000)
GLEL = GL * EL


def gdot(am, ar, bm, br):
    """sum_i a_i b_i for grad-balls a, b of shape (n, G) (column 0 value, 1.. gradient)."""
    n = am.shape[0]
    if n == 0:
        G = am.shape[1]
        return np.zeros(G), np.zeros(G)
    a0 = am[:, 0:1]; b0 = bm[:, 0:1]; a0r = ar[:, 0:1]; b0r = br[:, 0:1]
    G = am.shape[1]
    vm = a0 * b0
    vr = np.abs(a0) * b0r + a0r * np.abs(b0) + a0r * b0r
    if G > 1:
        ag = am[:, 1:]; bg = bm[:, 1:]; agr = ar[:, 1:]; bgr = br[:, 1:]
        t1 = a0 * bg; t2 = ag * b0
        gm = t1 + t2
        gr = (np.abs(a0) * bgr + a0r * np.abs(bg) + a0r * bgr
              + np.abs(ag) * b0r + agr * np.abs(b0) + agr * b0r)
        absm = np.concatenate([np.abs(vm), np.abs(t1) + np.abs(t2)], axis=1)
        m = np.concatenate([vm, gm], axis=1)
        r = np.concatenate([vr, gr], axis=1)
    else:
        absm = np.abs(vm); m = vm; r = vr
    M = m.sum(axis=0)
    R = (r.sum(axis=0) + (2 * n + 4) * U * absm.sum(axis=0)) * _fac(2 * n + 8) + (2 * n + 2) * ETA
    return M, R


def scal(c, xm, xr):
    """Ball constant c (Ball scalar) times grad-ball arrays (xm, xr)."""
    m = c.m * xm
    r = (np.abs(c.m) * xr + c.r * np.abs(xm) + c.r * xr + U * np.abs(m)) * _fac(6) + ETA
    return m, r


def add(am, ar, bm, br, sign=1.0):
    m = am + sign * bm
    r = (ar + br + U * np.abs(m)) * _fac(3) + ETA
    return m, r


# ------------------------------------------------------------------ rate coefficients ------
_FACT = [math.factorial(j) for j in range(80)]


def _I_backward(w, jmax, jtop):
    """Balls I_j(w), j = 0..jmax, for a float w (thin), by backward recurrence from jtop."""
    ew = bexp(Ball.exact(np.array([w])))
    lo = min(1.0, float(ew.lo()[0])); hi = max(1.0, float(ew.hi()[0]))
    I = Ball.from_interval(np.array([lo]), np.array([hi])) * Ball.rational(1, jtop + 1)
    wb = Ball.exact(np.array([w]))
    out = [None] * (jmax + 1)
    for j in range(jtop, 0, -1):
        I = (ew - wb * I) * Ball.rational(1, j)
        if j - 1 <= jmax:
            out[j - 1] = I
    return out


def E_coeffs(w0, deg):
    """e_j(w0) = E^{(j)}(w0)/j! for j = 0..deg, enclosed over the ball w0 (Ball scalar)."""
    jtop = deg + 60
    pts = [float(w0.m)] if w0.r == 0 else [float(w0.lo()), float(w0.hi())]   # NaN -> endpoints -> NaN
    cols = []
    for w in pts:
        I = _I_backward(w, deg, jtop)
        cols.append([I[j] * Ball.rational(1, _FACT[j]) for j in range(deg + 1)])
    if len(cols) == 1:
        return cols[0]
    return [cols[0][j].union(cols[1][j]) for j in range(deg + 1)]


def recip_series(c):
    """Reciprocal of a power series of Ball scalars with c[0] not containing 0."""
    q0 = c[0].recip()
    q = [q0]
    for j in range(1, len(c)):
        s = c[1] * q[j - 1]
        for i in range(2, j + 1):
            s = s + c[i] * q[j - i]
        q.append(-(q0 * s))
    return q


def _cat(lst):
    return Ball(np.array([float(b.m) for b in lst]), np.array([float(b.r) for b in lst]))


def exp_coeffs(scale, a, u0, deg):
    """r(u) = scale e^{a u}: r_j(u0) = scale e^{a u0} a^j / j!, j = 0..deg."""
    e0 = scale * bexp(a * u0)
    out = [e0]
    p = e0
    for j in range(1, deg + 1):
        p = p * a * Ball.rational(1, j)
        out.append(p)
    return out


def psi_coeffs(w0, deg):
    """Psi(w0 + eps) coefficients in D where eps = -D/10."""
    e = E_coeffs(w0, deg)
    q = recip_series(e)
    out = []
    p = Ball.exact(np.array(1.0))
    tenth = Ball.rational(-1, 10)
    for j in range(deg + 1):
        out.append(q[j] * p)
        p = p * tenth
    return out


def rate_coeffs(u0, deg):
    """Coefficient lists (Ball scalars) in D = u - u0 for am, sm, an, sn, ah, sh."""
    t = Ball.rational(1, 10)
    am = psi_coeffs((25 - u0) * t, deg)
    an = [t * c for c in psi_coeffs((10 - u0) * t, deg)]
    bm = exp_coeffs(Ball.exact(np.array(4.0)), Ball.rational(-1, 18), u0, deg)
    bn = exp_coeffs(Ball.rational(1, 8), Ball.rational(-1, 80), u0, deg)
    ah = exp_coeffs(Ball.rational(7, 100), Ball.rational(-1, 20), u0, deg)
    e0 = bexp((30 - u0) * t)
    Dl = exp_coeffs(Ball.exact(np.array(1.0)), Ball.rational(-1, 10), Ball.exact(np.array(0.0)), deg)
    Dl = [e0 * d for d in Dl]
    Dl[0] = Dl[0] + 1.0
    bh = recip_series(Dl)
    sm = [a + b for a, b in zip(am, bm)]
    sn = [a + b for a, b in zip(an, bn)]
    sh = [a + b for a, b in zip(ah, bh)]
    return {'am': am, 'sm': sm, 'an': an, 'sn': sn, 'ah': ah, 'sh': sh}


# ------------------------------------------------------------------ series -----------------
class GS:
    """A time series of grad-balls: arrays m, r of shape (N+1, G)."""
    __slots__ = ('m', 'r')

    def __init__(self, N, G):
        self.m = np.zeros((N + 1, G)); self.r = np.zeros((N + 1, G))


def series(y0, N, grad=True):
    """Taylor coefficients y_0..y_N of the solution through every y0 in the Ball y0 (shape (9,)).

    Returns Ball of shape (N+1, 9, G), G = 10 if grad (value + gradient w.r.t. y(0)) else 1.
    """
    G = D + 1 if grad else 1
    u0 = y0[IU]
    deg = N + 2 if grad else N + 1
    R = rate_coeffs(u0, deg)
    # grad-ball coefficient arrays for rates and their derivatives: value r_j, gradient (j+1) r_{j+1} e_u
    def rate_arrays(lst, dmax):
        m = np.zeros((dmax + 1, G)); r = np.zeros((dmax + 1, G))
        for j in range(dmax + 1):
            m[j, 0] = np.reshape(lst[j].m, -1)[0]; r[j, 0] = np.reshape(lst[j].r, -1)[0]
            if grad:
                g = lst[j + 1] * Ball.rational(j + 1, 1)
                m[j, 1 + IU] = np.reshape(g.m, -1)[0]; r[j, 1 + IU] = np.reshape(g.r, -1)[0]
        return m, r
    dmax = N  # compositions needed up to index N
    RA = {}; DRA = {}
    for key, lst in R.items():
        RA[key] = rate_arrays(lst, dmax)
        dl = [lst[j + 1] * Ball.rational(j + 1, 1) for j in range(len(lst) - 1)]
        DRA[key] = rate_arrays(dl, dmax)
    S = {name: GS(N, G) for name in ('u', 'm', 'n', 'h', 'J', 'xu', 'xm', 'xn', 'xh')}
    order = ['u', 'm', 'n', 'h', 'J', 'xu', 'xm', 'xn', 'xh']
    for i, name in enumerate(order):
        S[name].m[0, 0] = y0.m[i]; S[name].r[0, 0] = y0.r[i]
        if grad:
            S[name].m[0, 1 + i] = 1.0
    T = {nm: GS(N, G) for nm in ('uNa', 'uK', 'm2', 'm3', 'm3h', 'INa', 'n2', 'n4', 'IK', 'm2h', 'A1',
                                  'A2', 'n3', 'A3', 'cm', 'cn', 'ch', 'am', 'sm', 'an', 'sn', 'ah',
                                  'sh', 'dam', 'dsm', 'dan', 'dsn', 'dah', 'dsh')}
    PWm = np.zeros((N + 1, N + 1, G)); PWr = np.zeros((N + 1, N + 1, G))   # PW[j, k] = [t^k] D^j
    out = Ball(np.zeros((N + 1, D, G)), np.zeros((N + 1, D, G)))
    for i, name in enumerate(order):
        out.m[0, i] = S[name].m[0]; out.r[0, i] = S[name].r[0]

    def prod(a, b, k):
        return gdot(a.m[:k + 1], a.r[:k + 1], b.m[k::-1], b.r[k::-1])

    def setk(s, k, mr):
        s.m[k] = mr[0]; s.r[k] = mr[1]

    def compose(key, k, deriv=False):
        Rm, Rr = (DRA if deriv else RA)[key]
        if k == 0:
            return Rm[0].copy(), Rr[0].copy()
        return gdot(Rm[1:k + 1], Rr[1:k + 1], PWm[1:k + 1, k], PWr[1:k + 1, k])

    for k in range(N):
        if k >= 1:
            PWm[1, k] = S['u'].m[k]; PWr[1, k] = S['u'].r[k]
            for j in range(2, k + 1):
                # [t^k] D^j = sum_{i=1}^{k-j+1} u_i [t^{k-i}] D^{j-1}
                mm, rr = gdot(S['u'].m[1:k - j + 2], S['u'].r[1:k - j + 2],
                              PWm[j - 1, k - 1:j - 2:-1] if j >= 2 else None, PWr[j - 1, k - 1:j - 2:-1])
                PWm[j, k] = mm; PWr[j, k] = rr
        for key in ('am', 'sm', 'an', 'sn', 'ah', 'sh'):
            setk(T[key], k, compose(key, k))
            setk(T['d' + key], k, compose(key, k, deriv=True))
        # shifted voltages
        for nm, E in (('uNa', ENA), ('uK', EK)):
            T[nm].m[k] = S['u'].m[k]; T[nm].r[k] = S['u'].r[k]
            if k == 0:
                mm, rr = add(S['u'].m[0, 0:1], S['u'].r[0, 0:1], np.array([E]), np.zeros(1), -1.0)
                T[nm].m[0, 0] = mm[0]; T[nm].r[0, 0] = rr[0]
        setk(T['m2'], k, prod(S['m'], S['m'], k))
        setk(T['m3'], k, prod(T['m2'], S['m'], k))
        setk(T['m3h'], k, prod(T['m3'], S['h'], k))
        setk(T['INa'], k, prod(T['m3h'], T['uNa'], k))
        setk(T['n2'], k, prod(S['n'], S['n'], k))
        setk(T['n4'], k, prod(T['n2'], T['n2'], k))
        setk(T['IK'], k, prod(T['n4'], T['uK'], k))
        # f_u
        fm_, fr_ = scal(Ball.exact(np.array(-GNA)), T['INa'].m[k], T['INa'].r[k])
        a2 = scal(Ball.exact(np.array(-GK)), T['IK'].m[k], T['IK'].r[k])
        fm_, fr_ = add(fm_, fr_, a2[0], a2[1])
        a3 = scal(-GL, S['u'].m[k], S['u'].r[k])
        fm_, fr_ = add(fm_, fr_, a3[0], a3[1])
        if k == 0:
            c = GLEL
            jm = S['J'].m[0]; jr = S['J'].r[0]
            fm_, fr_ = add(fm_, fr_, jm, jr)
            fm_[0] += float(c.m); fr_[0] = (fr_[0] + float(c.r) + U * abs(fm_[0])) * _fac(3) + ETA
        fu = (fm_, fr_)
        # gating
        def gate(a, s, x, k):
            pm, pr = prod(T[s], S[x], k)
            return add(T[a].m[k], T[a].r[k], pm, pr, -1.0)
        fmm = gate('am', 'sm', 'm', k)
        fnn = gate('an', 'sn', 'n', k)
        fhh = gate('ah', 'sh', 'h', k)
        # variational part
        setk(T['m2h'], k, prod(T['m2'], S['h'], k))
        setk(T['A1'], k, prod(T['m2h'], T['uNa'], k))
        setk(T['A2'], k, prod(T['m3'], T['uNa'], k))
        setk(T['n3'], k, prod(T['n2'], S['n'], k))
        setk(T['A3'], k, prod(T['n3'], T['uK'], k))
        t1 = prod(T['A1'], S['xm'], k); t1 = scal(Ball.exact(np.array(-3 * GNA)), *t1)
        t2 = prod(T['A2'], S['xh'], k); t2 = scal(Ball.exact(np.array(-GNA)), *t2)
        t3 = prod(T['m3h'], S['xu'], k); t3 = scal(Ball.exact(np.array(-GNA)), *t3)
        t4 = prod(T['A3'], S['xn'], k); t4 = scal(Ball.exact(np.array(-4 * GK)), *t4)
        t5 = prod(T['n4'], S['xu'], k); t5 = scal(Ball.exact(np.array(-GK)), *t5)
        t6 = scal(-GL, S['xu'].m[k], S['xu'].r[k])
        dxu = add(*t1, *t2); dxu = add(*dxu, *t3); dxu = add(*dxu, *t4); dxu = add(*dxu, *t5); dxu = add(*dxu, *t6)

        def vgate(a, s, x, xi, cname, k):
            pm, pr = prod(T['d' + s], S[x], k)
            setk(T[cname], k, add(T['d' + a].m[k], T['d' + a].r[k], pm, pr, -1.0))
            q1 = prod(T[cname], S['xu'], k)
            q2 = prod(T[s], S[xi], k)
            return add(*q1, *q2, -1.0)
        dxm = vgate('am', 'sm', 'm', 'xm', 'cm', k)
        dxn = vgate('an', 'sn', 'n', 'xn', 'cn', k)
        dxh = vgate('ah', 'sh', 'h', 'xh', 'ch', k)
        k1 = k + 1
        inv = Ball.rational(1, k1)
        for name, val in (('u', fu), ('m', fmm), ('n', fnn), ('h', fhh), ('xu', dxu), ('xm', dxm),
                          ('xn', dxn), ('xh', dxh)):
            mm, rr = scal(inv, val[0], val[1])
            S[name].m[k1] = mm; S[name].r[k1] = rr
        # J stays constant: coefficients >= 1 are zero
    for i, name in enumerate(order):
        out.m[:, i] = S[name].m; out.r[:, i] = S[name].r
    return out

# =============================================================================================
# Part 3.  C^0 / C^1 Lohner integrator and Poincare (section) maps
# =============================================================================================
"""C^0/C^1 Lohner-type Taylor integrator and Poincare map in numpy ball arithmetic.

Port (to ball.py arithmetic, numpy + mpmath only) of the algorithm of C. Hendrick's
code/hh_lohner.py (hh-dynamics, Apache License 2.0), which follows Zgliczynski's C^1 Lohner
algorithm (Found. Comput. Math. 2 (2002)):

  set:   x = xbar + C r0 + B r            (xbar exact, C and B exact float matrices)
  C^1:   V = Vbar + BV RV                 (encloses D phi_t(x0) for all x0 in the set)

One step of size h, Taylor order p:
  X = hull of the set; Taylor coefficients x_k(xbar) (thin) and x_k(X), A_k(X) = D x_k over X;
  a priori enclosure Y of phi([0,h], X): sum_{k<=p} x_k(X)[0,h]^k + [0,h^{p+1}] x_{p+1}(Y) in int Y;
  C^1 a priori enclosure YV of D phi_s, s in [0,h]: sum A_k(X)[0,h]^k + [0,h^{p+1}] A_{p+1}(Y) YV in int YV;
  phi_s(x0) in Phi(xbar, s) + x_{p+1}(Y) s^{p+1} + M(s)(x0 - xbar), M(s) = sum_k A_k(X) s^k;
  D phi_s(x0) in N(s) = M(s) + A_{p+1}(Y) YV s^{p+1};
  Lohner update with a column-pivoted QR frame (float QR only chooses the frame; its inverse is
  enclosed rigorously).
"""


class EnclosureFailure(RuntimeError):
    pass


class PoincareFailure(RuntimeError):
    pass


def zero_to(x):
    """Ball containing [0, x] for a nonnegative float/ball upper value x."""
    hi = float(np.nextafter(x, np.inf)) if not isinstance(x, Ball) else float(x.hi())
    return Ball.from_interval(np.array(0.0), np.array(hi))


def bpow(s, k):
    out = Ball.exact(np.array(1.0))
    for _ in range(k):
        out = out * s
    return out


def horner(coeffs, s):
    """sum_k coeffs[k] s^k for a list of Balls (vectors or matrices) and a Ball scalar s."""
    P = coeffs[-1]
    for k in range(len(coeffs) - 2, -1, -1):
        P = P * s + coeffs[k]
    return P


def bmid(b):
    return b.m.copy()


def qr_frame(Amid, widths):
    w = np.where(widths > 0, widths, 0.0)
    norms = np.linalg.norm(Amid, axis=0) * w
    perm = np.argsort(-norms, kind='stable')
    Q, _ = np.linalg.qr(Amid[:, perm])
    return Q


class LSet:
    def __init__(self, t, xbar, C, r0, B, r, Vbar=None, BV=None, RV=None):
        self.t, self.xbar, self.C, self.r0, self.B, self.r = t, xbar, C, r0, B, r
        self.Vbar, self.BV, self.RV = Vbar, BV, RV

    @property
    def d(self):
        return self.xbar.m.shape[0]

    def hull(self):
        return self.xbar + bmatmul(Ball.exact(self.C), self.r0) + bmatmul(Ball.exact(self.B), self.r)

    def Vhull(self):
        return self.Vbar + bmatmul(Ball.exact(self.BV), self.RV)

    @staticmethod
    def from_box(center, C, r0, C1=True):
        d = len(center)
        xbar = Ball.exact(np.array(center, float))
        B = np.eye(d)
        r = Ball.exact(np.zeros(d))
        if C1:
            return LSet(Ball.exact(np.array(0.0)), xbar, np.array(C, float), r0, B, r,
                        Ball.exact(np.eye(d)), np.eye(d), Ball.exact(np.zeros((d, d))))
        return LSet(Ball.exact(np.array(0.0)), xbar, np.array(C, float), r0, B, r)


def _vec_list(S):
    """Ball (N+1, d, G) -> list of value Balls (d,)."""
    return [Ball(S.m[k, :, 0], S.r[k, :, 0]) for k in range(S.m.shape[0])]


def _mat_list(S):
    return [Ball(S.m[k, :, 1:], S.r[k, :, 1:]) for k in range(S.m.shape[0])]


class StepData:
    def __init__(self, S, p, xs_bar, A_X, rem, Y, h, AY=None, YV=None, fY=None):
        self.S, self.p, self.xs_bar, self.A_X = S, p, xs_bar, A_X
        self.rem, self.Y, self.h, self.AY, self.YV, self.fY = rem, Y, h, AY, YV, fY

    def M(self, s):
        return horner(self.A_X, s)

    def affine(self, s):
        a = horner(self.xs_bar, s) + self.rem * bpow(s, self.p + 1)
        M = self.M(s)
        return a, bmatmul(M, Ball.exact(self.S.C)), bmatmul(M, Ball.exact(self.S.B)), M

    def enclose(self, s):
        a, G0, G1, _ = self.affine(s)
        return a + bmatmul(G0, self.S.r0) + bmatmul(G1, self.S.r)

    def N(self, s, M=None):
        if M is None:
            M = self.M(s)
        return M + bmatmul(self.AY, self.YV) * bpow(s, self.p + 1)


class Integrator:
    def __init__(self, order=20, tol=1e-16, hmax=0.5, C1=True, tol_rem=1e-13, scale=None, frame_scale=None):
        self.p, self.tol, self.hmax, self.C1, self.tol_rem = order, tol, hmax, C1, tol_rem
        self.scale = scale
        # coordinate scales used only to choose the Lohner frames (B = diag(fs) Q with Q orthogonal
        # for the scaled matrix); any invertible B is valid since B^{-1} is enclosed rigorously
        self.fs = None if frame_scale is None else np.asarray(frame_scale, float)
        self.h_last = None
        self.stats = {'steps': 0, 'retries': 0, 'shrinks': 0}

    def _scale(self, i, val):
        return self.scale[i] if self.scale is not None else max(1.0, abs(val))

    def prepare(self, S):
        X = S.hull()
        xs_bar = _vec_list(series(S.xbar, self.p, grad=False))
        SX = series(X, self.p, grad=True)
        return {'X': X, 'xs_bar': xs_bar, 'xs_X': _vec_list(SX), 'A_X': _mat_list(SX)}

    def suggest_h(self, prep):
        xs = prep['xs_bar']; p = self.p
        h = self.hmax
        for i in range(xs[0].m.shape[0]):
            sc = self._scale(i, float(xs[0].m[i]))
            for k in (p - 1, p):
                c = abs(float(xs[k].m[i])) + float(xs[k].r[i])
                if c > 0:
                    h = min(h, (self.tol * sc / c) ** (1.0 / k))
        if self.h_last is not None:
            h = min(h, 1.5 * self.h_last)
        return 0.9 * h

    def enclose(self, S, prep, h):
        p = self.p; d = S.d
        hb = Ball.exact(np.array(h))
        I = [Ball.exact(np.array(1.0))]
        hk = Ball.exact(np.array(1.0))
        for k in range(1, p + 2):
            hk = hk * hb
            I.append(zero_to(hk))
        xs_X = prep['xs_X']
        Yb = xs_X[0]
        for k in range(1, p + 1):
            Yb = Yb + xs_X[k] * I[k]
        Y = Yb.inflate(0.05, 1e-14)
        ok = False
        for attempt in range(4):
            try:
                SY = series(Y, p + 1, grad=self.C1)
            except ZeroDivisionError:
                raise EnclosureFailure('division by zero in series over Y')
            xY = _vec_list(SY)
            cand = Yb + xY[p + 1] * I[p + 1]
            if np.all(np.isfinite(cand.m)) and np.all(np.isfinite(cand.r)) and Y.contains_interior(cand):
                ok = True
                break
            self.stats['retries'] += 1
            Y = Y.union(cand).inflate(1.0, 1e-12)
        if not ok:
            raise EnclosureFailure('a priori enclosure not verified')
        rem = xY[p + 1]
        fY = xY[1]
        AY = YV = None
        if self.C1:
            AY = _mat_list(SY)[p + 1]
            A_X = prep['A_X']
            YVb = A_X[0]
            for k in range(1, p + 1):
                YVb = YVb + A_X[k] * I[k]
            YV = YVb.inflate(0.05, 1e-14)
            ok = False
            for attempt in range(6):
                cand = YVb + bmatmul(AY, YV) * I[p + 1]
                if np.all(np.isfinite(cand.r)) and YV.contains_interior(cand):
                    ok = True
                    break
                self.stats['retries'] += 1
                YV = YV.union(cand).inflate(1.0, 1e-12)
            if not ok:
                raise EnclosureFailure('a priori enclosure of D phi not verified')
        return StepData(S, p, prep['xs_bar'], prep['A_X'], rem, Y, h, AY, YV, fY)

    def rem_worst(self, sd, prep, h):
        hp = bpow(Ball.exact(np.array(h)), self.p + 1)
        R = sd.rem * hp
        X = prep['X']
        worst = 0.0
        for i in range(sd.S.d):
            rr = abs(float(R.m[i])) + float(R.r[i])
            tol_i = max(self.tol_rem * self._scale(i, float(X.m[i])), 1e-3 * float(X.r[i]))
            if tol_i > 0:
                worst = max(worst, rr / tol_i)
        return worst

    def enclose_controlled(self, S, prep, h):
        for tries in range(14):
            try:
                sd = self.enclose(S, prep, h)
            except EnclosureFailure:
                h *= 0.5
                continue
            worst = self.rem_worst(sd, prep, h)
            if worst <= 1.0:
                self.h_last = h
                return sd, h
            self.stats['shrinks'] += 1
            h *= min(0.9, 0.95 * (1.0 / worst) ** (1.0 / (self.p + 1)))
        raise EnclosureFailure('step size control failed')

    def advance(self, sd, s):
        S = sd.S
        a, G0, G1, M = sd.affine(s)
        Mbar = M.m.copy()
        H = bmatmul(Ball.exact(S.C), S.r0) + bmatmul(Ball.exact(S.B), S.r)
        MC = bmatmul(Ball.exact(Mbar), Ball.exact(S.C))
        Cn = MC.m.copy()
        A = bmatmul(Ball.exact(Mbar), Ball.exact(S.B))
        Z = a + bmatmul(M - Ball.exact(Mbar), H) + bmatmul(MC - Ball.exact(Cn), S.r0)
        xbar_n = Ball.exact(Z.m.copy())
        z = Z - xbar_n
        widths = 2 * S.r.r + np.abs(S.r.m)
        if self.fs is None:
            Q = qr_frame(A.m, widths)
        else:
            Q = self.fs[:, None] * qr_frame(A.m / self.fs[:, None], widths)
        Binv = binv_point(Q)
        rn = bmatmul(bmatmul(Binv, A), S.r) + bmatmul(Binv, z)
        Vbar_n = BVn = RVn = None
        if self.C1:
            Nm = sd.N(s, M)
            Nbar = Ball.exact(Nm.m.copy())
            Vh = S.Vhull()
            ZV = bmatmul(Nbar, S.Vbar) + bmatmul(Nm - Nbar, Vh)
            Vbar_n = Ball.exact(ZV.m.copy())
            zV = ZV - Vbar_n
            AV = bmatmul(Nbar, Ball.exact(S.BV))
            wr = np.max(2 * S.RV.r + np.abs(S.RV.m), axis=1)
            if self.fs is None:
                QV = qr_frame(AV.m, wr)
            else:
                QV = self.fs[:, None] * qr_frame(AV.m / self.fs[:, None], wr)
            BVinv = binv_point(QV)
            RVn = bmatmul(bmatmul(BVinv, AV), S.RV) + bmatmul(BVinv, zV)
            BVn = QV
        return LSet(S.t + s, xbar_n, Cn, S.r0, Q, rn, Vbar_n, BVn, RVn)


def vfield(Y):
    """Extended vector field (value) over a Ball (d,)."""
    S = series(Y, 1, grad=False)
    return Ball(S.m[1, :, 0], S.r[1, :, 0])


def vfield_jac(Y):
    """Value and Jacobian of the extended vector field over a Ball."""
    S = series(Y, 1, grad=True)
    return Ball(S.m[1, :, 0], S.r[1, :, 0]), Ball(S.m[1, :, 1:], S.r[1, :, 1:])


def _poly_root(coeffs, c, h):
    pc = np.array(coeffs[::-1], dtype=float)
    pc[-1] -= c
    g = lambda s: np.polyval(pc, s)
    ss = np.linspace(0.0, h, 129)
    vals = g(ss)
    for i in range(128):
        if vals[i] < 0 <= vals[i + 1]:
            lo, hi = ss[i], ss[i + 1]
            for _ in range(200):
                mid = 0.5 * (lo + hi)
                if g(mid) < 0:
                    lo = mid
                else:
                    hi = mid
                if hi - lo <= 1e-17 * max(1.0, hi):
                    break
            return 0.5 * (lo + hi)
    return None


def _g_at(sd, idx, c, s, sg):
    Xs = sd.enclose(Ball.exact(np.array(s)))
    return (Xs[idx] - c) * sg


def _pos(b):
    return bool(np.all(b.m - b.r > 0) and np.all((b.m - b.r) * (1 - 4 * U) - ETA > 0))


def _neg(b):
    return _pos(-b)


def _crossing_window(sd, idx, c, sm, h, sg):
    fi = sd.fY[idx] * sg
    fi_lo = float(fi.m - fi.r)
    gm = _g_at(sd, idx, c, sm, sg)
    spread = abs(float(gm.m)) + float(gm.r)
    delta = 1.2 * spread / fi_lo + 1e-15 * max(1.0, sm)
    for _ in range(40):
        slo, shi = max(sm - delta, 0.0), sm + delta
        if shi >= h:
            return None
        ok_lo = (slo == 0.0) or _neg(_g_at(sd, idx, c, slo, sg))
        if ok_lo and _pos(_g_at(sd, idx, c, shi, sg)):
            return slo, shi
        delta *= 2.0
    return None


def _crossing(integ, sd, idx, c, sm, slo, shi, sg):
    """Enclosure of the hit point, hitting time and (C1) derivative of the hitting map, for all
    initial conditions of the set, given a time window [slo, shi] in which g = sg (y_idx - c) is
    negative at slo, positive at shi and strictly increasing on the a priori enclosure."""
    S = sd.S; d = S.d
    T = Ball.from_interval(np.array(slo), np.array(shi))
    YT = sd.enclose(T)
    fYT = vfield(YT)
    fu = fYT[idx]
    if not _pos(fu * sg):
        return None
    a, G0, G1, M = sd.affine(Ball.exact(np.array(sm)))
    # phi_t(x0) = a + G0 r0 + G1 r + O on t = sm; the hit point P = phi_tau(x0) satisfies, by the
    # mean value theorem in t, P = phi_sm(x0) + f(Y_T)(tau - sm) with tau - sm = -(phi_sm(x0)_idx - c)/f_idx
    Q = fYT / fu
    av = a - Q * (a[idx] - c)
    QB = Ball(Q.m[:, None] * np.ones((1, G0.m.shape[1])), Q.r[:, None] * np.ones((1, G0.m.shape[1])))
    G0i = Ball(np.ones((d, 1)) * G0.m[idx][None, :], np.ones((d, 1)) * G0.r[idx][None, :])
    PG0 = G0 - QB * G0i
    QB1 = Ball(Q.m[:, None] * np.ones((1, d)), Q.r[:, None] * np.ones((1, d)))
    G1i = Ball(np.ones((d, 1)) * G1.m[idx][None, :], np.ones((d, 1)) * G1.r[idx][None, :])
    PG1 = G1 - QB1 * G1i
    P = av + bmatmul(PG0, S.r0) + bmatmul(PG1, S.r)
    lo = np.maximum(P.lo(), YT.lo()); hi = np.minimum(P.hi(), YT.hi())
    if not np.all(lo <= hi):
        return None
    P = Ball.from_interval(lo, hi)
    P.m[idx] = c; P.r[idx] = 0.0
    uvar = (a[idx] - c) + bmatmul(G0, S.r0)[idx] + bmatmul(G1, S.r)[idx]
    tau = S.t + Ball.exact(np.array(sm)) - uvar / fu
    tlo = max(float(tau.lo()), float((S.t + T).lo())); thi = min(float(tau.hi()), float((S.t + T).hi()))
    tau = Ball.from_interval(np.array(tlo), np.array(thi))
    fP, DfP = vfield_jac(P)
    out = {'P': P, 'tau': tau, 'fP': fP, 'DfP': DfP}
    if integ.C1:
        NT = sd.N(T)
        Dphi = bmatmul(NT, S.Vbar) + bmatmul(bmatmul(NT, Ball.exact(S.BV)), S.RV)
        fpi = fP[idx]
        if not _pos(fpi * sg):
            return None
        e = np.zeros(d); e[idx] = 1.0
        F = Ball(np.outer(fP.m, e), np.outer(fP.r, e))
        Proj = Ball.exact(np.eye(d)) - F / fpi
        out['Dphi'] = Dphi
        out['DP'] = bmatmul(Proj, Dphi)
    return out


def poincare(integ, S, idx, c, sg=1.0, start=None, tmax=60.0, log=None, watch=None):
    """First hit of the section {sg (y_idx - c) = 0} in the direction sg y_idx' > 0.

    start = (c0, sg0): the initial set lies exactly on {y_idx = c0} and moves with sg0 y_idx' > 0
    (default: on the target section itself).  If the start lies on the target section, the hit
    is the first one after the set has left it (phase 'departing', certified by g > 0).
    watch = list of (c_w, sg_w) sections that must NOT be hit (in their direction) before the
    target hit; the check is done on every step's a priori enclosure."""
    if start is None:
        start = (c, sg)
    c0, sg0 = start
    if not (S.xbar.m[idx] == c0 and S.xbar.r[idx] == 0 and np.all(S.C[idx] == 0)
            and np.all(S.r.m == 0) and np.all(S.r.r == 0)):
        raise PoincareFailure('initial set not on the start section')
    same = (c0 == c and sg0 == sg)
    phase = 'departing' if same else 'free'
    if not same:
        g0 = (S.xbar[idx] - c) * sg
        if not (_neg(g0) or _pos(g0)):
            raise PoincareFailure('start on the target hyperplane')
    nsteps = 0; passes = 0
    first = True
    while True:
        if float(S.t.m) > tmax:
            raise PoincareFailure('no hit before tmax')
        prep = integ.prepare(S)
        Xs = prep['X']
        h = integ.suggest_h(prep)
        committed = False
        for attempt in range(14):
            sd, h = integ.enclose_controlled(S, prep, h)
            gY = (sd.Y[idx] - c) * sg
            gd = sd.fY[idx] * sg
            meets = not (_pos(gY) or _neg(gY))
            if watch:
                for (cw, sw) in watch:
                    gw = (sd.Y[idx] - cw) * sw
                    if not (_pos(gw) or _neg(gw) or _neg(sd.fY[idx] * sw)):
                        # allowed only on the first step when the watched section is the start
                        # section and y_idx moves strictly away from it on the whole step
                        if not (first and cw == c0 and sw == sg0 and _pos(sd.fY[idx] * sw)):
                            raise PoincareFailure('watched section possibly hit')
            if phase == 'departing':
                if not _pos(gd):
                    raise PoincareFailure('departure not transversal')
                S_new = integ.advance(sd, Ball.exact(np.array(h)))
                if _pos((S_new.hull()[idx] - c) * sg):
                    phase = 'free'
                committed = True
                break
            gX = (Xs[idx] - c) * sg
            if (not meets) or _neg(gd) or (_pos(gd) and _pos(gX)):
                S_new = integ.advance(sd, Ball.exact(np.array(h)))
                if meets and _neg(gd):
                    passes += 1
                committed = True
                break
            if _pos(gd):
                if not _neg(gX):
                    raise PoincareFailure('set straddles the section at the start of the hitting step')
                coeffs = [sg * float(v.m[idx]) for v in sd.xs_bar]
                sm = _poly_root(coeffs, sg * c, h)
                if sm is None:
                    S_new = integ.advance(sd, Ball.exact(np.array(h)))
                    if _neg((S_new.hull()[idx] - c) * sg):
                        committed = True
                        break
                    h *= 0.5
                    continue
                win = _crossing_window(sd, idx, c, sm, h, sg)
                if win is None:
                    # stop short of the crossing: g is increasing on the whole step (gd > 0 on Y),
                    # so a step that ends strictly below the section has not crossed it
                    h_app = 0.6 * sm
                    sd2 = integ.enclose(S, prep, h_app)
                    if not _pos(sd2.fY[idx] * sg):
                        raise PoincareFailure('ambiguous approach')
                    S_try = integ.advance(sd2, Ball.exact(np.array(h_app)))
                    if _neg((S_try.hull()[idx] - c) * sg):
                        sd, S_new, h = sd2, S_try, h_app
                        committed = True
                        break
                    raise PoincareFailure('approach failed')
                res = _crossing(integ, sd, idx, c, sm, win[0], win[1], sg)
                if res is None:
                    raise PoincareFailure('crossing enclosure failed')
                res.update(passes=passes, steps=nsteps + 1)
                return res
            h *= 0.5
        if not committed:
            raise PoincareFailure('could not resolve the section in a step')
        S = S_new
        first = False
        nsteps += 1
        integ.stats['steps'] += 1
        if log is not None and nsteps % 50 == 0:
            log('    step %d t=%.6f h=%.3e' % (nsteps, float(S.t.m), h))

# =============================================================================================
# Data: the approximate solution z_hat (any point may be used; it was found by a
# non-rigorous Newton iteration) and the radii rho of the Krawczyk box Z = z_hat + [-rho, rho].
# Layout: z = (y_0, w_0, y_1, w_1, ..., y_10, w_10, J), y_i = (m, n, h), w_i = (xi_m, xi_n, xi_h).
# =============================================================================================
ZHAT_HEX = (
    '0x1.06e1fd15fe38cp-2', '0x1.c99831d66b5b9p-2', '0x1.673f71f1c7b0fp-2',
    '0x1.41b669ee5f17bp-2', '0x1.c2770aaba9da0p-2', '-0x1.aebe42dc720e8p-1',
    '0x1.0228469111a88p-1', '0x1.efb22123eb2f6p-2', '0x1.26aacabfa7ffbp-2',
    '0x1.12f986628af5ap-1', '0x1.dedc18942d120p-2', '-0x1.9f780a01aab15p-1',
    '0x1.f2658c8ec7bcep-1', '0x1.47e9fe2f35fd3p-1', '0x1.57cdcf3cc7e36p-3',
    '-0x1.618e7b4c204d1p-2', '-0x1.52e5fa911dd28p-2', '-0x1.221c490f467d8p-3',
    '0x1.d746be8393659p-1', '0x1.7cd91f00f002ap-1', '0x1.357ecdef01867p-4',
    '0x1.221d0498c7d4cp-15', '-0x1.540063edf8eebp-3', '-0x1.2f047060a5fadp-4',
    '0x1.7731240cc3dd0p-2', '0x1.72df819c247f5p-1', '0x1.3c796e9372893p-4',
    '-0x1.38f33bc431743p-4', '-0x1.205c18c15e474p-3', '-0x1.a9306861e7e28p-5',
    '0x1.187e24bb08010p-6', '0x1.2111bf84a8ab3p-1', '0x1.09bdc62bf5424p-2',
    '0x1.a5f048ae6d7f6p-18', '-0x1.df0d1b74ae099p-14', '-0x1.4ff77df955822p-3',
    '0x1.c791d05f13800p-6', '0x1.c0b5f36ff6b4ap-2', '0x1.a3e634b56b736p-2',
    '0x1.46519f7f903d8p-18', '-0x1.4fa5a7ba4383cp-12', '-0x1.e500249e1943ap-4',
    '0x1.0661a5dfc3d8ap-4', '0x1.784a167a4360ep-2', '0x1.fb46cf25a989ap-2',
    '0x1.a1b8126b06098p-13', '-0x1.30507d8ebb24bp-10', '-0x1.236cdec8b0a3ap-4',
    '0x1.cad3cc62e0b95p-4', '0x1.8850cb19d5584p-2', '0x1.dc4aedc04978ep-2',
    '0x1.120e2a58b4e30p-8', '0x1.14ec4331d77bep-7', '-0x1.de815c85a149dp-5',
    '0x1.34b5b9cef3c24p-3', '0x1.a5acc97220f7bp-2', '0x1.a75ea1d8c1e3cp-2',
    '0x1.3e7a21a096582p-4', '0x1.4d1cee64d1c54p-3', '-0x1.57bcb8200522ep-2',
    '0x1.7e8b547a3837dp-3', '0x1.b80c9762c3501p-2', '0x1.862e6ec8f4bbdp-2',
    '0x1.bdb54151dc403p-3', '0x1.84a58bc9b43b4p-2', '-0x1.7b6273d3122c8p-1',
    '0x1.90a91a901f54bp+2',
)
RHO_HEX = (
    '0x1.406d4d34cf37fp-37', '0x1.c79763d439f23p-37', '0x1.b2648a1291845p-36',
    '0x1.2c0da72f628d9p-34', '0x1.cd6ecf6e30b32p-34', '0x1.3f6b856483018p-34',
    '0x1.18f18fc923439p-36', '0x1.f18cd7361cd4dp-37', '0x1.a889b53c7fc5bp-36',
    '0x1.8b9810ed644d2p-34', '0x1.bc24ec69eb09ap-34', '0x1.0da6164ddd5aep-34',
    '0x1.91a760bc2a987p-37', '0x1.7bd3ac59376f5p-37', '0x1.7596568add1f0p-38',
    '0x1.2c299e126e90ap-32', '0x1.7d80eaf502239p-33', '0x1.1cd64e4298372p-33',
    '0x1.1e3750bd6f0b8p-41', '0x1.e010694cbc642p-38', '0x1.be1de62ecb510p-39',
    '0x1.9525bfb9d248fp-36', '0x1.7a6fa1a566d06p-34', '0x1.5a085daf9895fp-35',
    '0x1.6964bb3fbdf6dp-38', '0x1.bbd09ce924c83p-38', '0x1.7c2382c90718ap-39',
    '0x1.bcf34ec6ceaa9p-35', '0x1.4754ee84c5a54p-34', '0x1.f88b4de57de6dp-36',
    '0x1.e2169ab6a3ab3p-44', '0x1.4352f590c2a06p-39', '0x1.6d3d6a191dc33p-37',
    '0x1.c0aaafe4e4ac5p-43', '0x1.151f94f13c1ccp-41', '0x1.87b833ed7cd88p-34',
    '0x1.02c79902b32d2p-43', '0x1.1b6dab17d52b4p-39', '0x1.23538d37ec42dp-37',
    '0x1.f9d2cdc58fcdap-44', '0x1.676b41d5bbf9ap-42', '0x1.1d16bd80d0719p-34',
    '0x1.6b6e18139d518p-43', '0x1.ab3b507e17304p-40', '0x1.9ae36a2cba71ap-38',
    '0x1.4bd7da0328e36p-42', '0x1.bce70f27a0240p-41', '0x1.5b7435199afa2p-35',
    '0x1.7cb5781194324p-41', '0x1.23db47035615ap-40', '0x1.1d440882d678bp-38',
    '0x1.3466a1f405c46p-37', '0x1.42b36203a1da9p-37', '0x1.515dd5096420bp-35',
    '0x1.6bc5bbe410ec8p-39', '0x1.688c0f7d563b7p-38', '0x1.9890d0a31bb29p-37',
    '0x1.98bbb43bdbd7bp-33', '0x1.69721929304bep-33', '0x1.9be85386c2f8fp-32',
    '0x1.b3722af4ca6d2p-38', '0x1.8335b5bf64e27p-37', '0x1.7ea9d48022bacp-36',
    '0x1.933f6e4c58334p-34', '0x1.121cce1a46cf8p-33', '0x1.6343cc6efd097p-33',
    '0x1.7ea868f4f6b94p-33',
)

# =============================================================================================
# Part 4.  The multiple-shooting fold system and its Krawczyk test
# =============================================================================================
#
# Sections Sigma_i = {u = c_i} crossed with sign(u') = s_i, i = 0..10 (Sigma_11 = Sigma_0):
SECS = [(20.0, 1.0), (50.0, 1.0), (85.0, -1.0), (40.0, -1.0), (0.0, -1.0), (-9.0, 1.0),
        (-5.0, 1.0), (2.0, 1.0), (7.0, 1.0), (10.0, 1.0), (13.0, 1.0), (20.0, 1.0)]
NSEG = len(SECS) - 1
NZ = 6 * NSEG + 1
# Unknowns z = (y_0, w_0, y_1, w_1, ..., y_10, w_10, J): y_i = (m, n, h) on Sigma_i, w_i a tangent
# vector of Sigma_i (xi_u = 0).  Equations, i = 0..10 (indices mod 11):
#     P_i(y_i, J) - y_{i+1} = 0,      D_y P_i(y_i, J) w_i - w_{i+1} = 0,      ell . w_0 - 1 = 0,
# where P_i is the first-hit map from Sigma_i to Sigma_{i+1}.
ELL = [float.fromhex(s) for s in ('0x1.41b64e054690ep-2', '0x1.c276fb09203a3p-2', '-0x1.aebe37de939ebp-1')]
COLS = [1, 2, 3, 4, 6, 7, 8]   # section inputs (m, n, h, J, xi_m, xi_n, xi_h) in the extended state
FS = [128., 1, 1, 1, 1, 128., 1, 1, 1]


def make_integ(C1):
    return Integrator(order=20, tol=1e-16, C1=C1, tol_rem=1e-14, frame_scale=FS)


def eta_ball(P, fP):
    """eta = xi - f xi_u / f_u at the hit point: D_y P_i w (its u-component is 0)."""
    f = fP[0:4]; xi = P[5:9]
    return xi - f * (xi[0] / f[0])


def deta_ball(P, fP, DfP, DP):
    """Jacobian (4 x 7) of eta with respect to the section inputs COLS (chain rule through the
    hitting map: DP = (I - g e_u^T / g_u) D phi_tau is the derivative of the extended hit point)."""
    f = fP[0:4]; f0 = f[0]; xi = P[5:9]; xu = xi[0]
    Dfx = DfP[0:4, 0:4]
    inv0 = f0.recip()
    e0 = np.zeros(4); e0[0] = 1.0
    fo = f * inv0
    A_xi = Ball.exact(np.eye(4)) - Ball(np.outer(fo.m, e0), np.outer(fo.r, e0))   # I - f e_u^T / f_u
    fo2 = fo * inv0
    t2 = Ball(fo2.m[:, None], fo2.r[:, None]) * Ball(np.ones((4, 1)) * Dfx[0].m[None, :],
                                                     np.ones((4, 1)) * Dfx[0].r[None, :])
    A_x = (Dfx * inv0 - t2) * (-xu)                     # -xi_u (Df / f_u - f (Df)_u / f_u^2)
    A_J = (Ball(e0, np.zeros(4)) * inv0 - fo2) * (-xu)  # -xi_u (e_u / f_u - f / f_u^2), df/dJ = e_u
    D = DP[:, COLS]
    AJ = Ball(A_J.m[:, None], A_J.r[:, None]) * Ball(np.ones((4, 1)) * D[4].m[None, :],
                                                     np.ones((4, 1)) * D[4].r[None, :])
    return bmatmul(A_x, D[0:4]) + AJ + bmatmul(A_xi, D[5:9])


def seg_run(i, y_i, J, w_i, rad=None):
    """Segment map i at the point (y_i, J, w_i) (rad None) or over the box with radii rad (7,).
    Returns (out = (P_i, eta_i) Ball (6,), Jacobian Ball (6, 7) or None, hitting time Ball)."""
    c0, s0 = SECS[i]; c1, s1 = SECS[i + 1]
    y0 = np.array([c0, *y_i, J, 0.0, *w_i])
    C1 = rad is not None
    if C1:
        C = np.zeros((9, 7)); C[COLS, range(7)] = 1.0
        r0 = Ball.from_interval(-np.asarray(rad, float), np.asarray(rad, float))
    else:
        C = np.zeros((9, 1)); r0 = Ball.exact(np.zeros(1))
    integ = make_integ(C1)
    S = LSet.from_box(y0, C, r0, C1=C1)
    # segments 0..9 must not cross {u = 20, u' > 0}: the full loop is a first return to Sigma_0
    watch = [(20.0, 1.0)] if i < NSEG - 1 else None
    res = poincare(integ, S, 0, c1, s1, start=(c0, s0), watch=watch)
    P, fP = res['P'], res['fP']
    eta = eta_ball(P, fP)
    out = Ball(np.concatenate([P.m[1:4], eta.m[1:4]]), np.concatenate([P.r[1:4], eta.r[1:4]]))
    Jac = None
    if C1:
        DP = res['DP']
        De = deta_ball(P, fP, res['DfP'], DP)
        Jac = Ball(np.vstack([DP.m[1:4][:, COLS], De.m[1:4]]), np.vstack([DP.r[1:4][:, COLS], De.r[1:4]]))
    return out, Jac, res['tau'], integ.stats['steps']


def blocks(z, i):
    return z[6 * i:6 * i + 3], z[6 * i + 3:6 * i + 6]


def solve_interval_3(A, b):
    """Enclosure of the solution of A x = b for every matrix in the 3x3 Ball A (b exact):
    x = xh + A^{-1}(b - A xh), A^{-1} = (I - E)^{-1} R with E = I - R A, ||E|| < 1."""
    R = np.linalg.inv(A.m)
    xh = R @ b
    E = Ball.exact(np.eye(3)) - bmatmul(Ball.exact(R), A)
    dE = float(np.max(np.sum(E.abs_hi(), axis=1))) * _fac(3)
    if not dE < 0.5:
        raise ArithmeticError('interval 3x3 solve failed')
    res = Ball.exact(b) - bmatmul(A, Ball.exact(xh))
    Rr = bmatmul(Ball.exact(R), res)
    err = float(np.max(Rr.abs_hi())) / (1.0 - dE) * _fac(4) + ETA
    return Ball(xh, np.full(3, err))


def det3(M):
    return (M[0, 0] * (M[1, 1] * M[2, 2] - M[1, 2] * M[2, 1])
            - M[0, 1] * (M[1, 0] * M[2, 2] - M[1, 2] * M[2, 0])
            + M[0, 2] * (M[1, 0] * M[2, 1] - M[1, 1] * M[2, 0]))


def dec_floor(q, nd):
    """Largest multiple of 10^-nd that is <= the Fraction q, as a decimal string."""
    s = math.floor(q * 10 ** nd)
    return _dec(s, nd)


def dec_ceil(q, nd):
    s = math.ceil(q * 10 ** nd)
    return _dec(s, nd)


def _dec(s, nd):
    sign = '-' if s < 0 else ''
    s = abs(s)
    ip, fp = divmod(s, 10 ** nd)
    return '%s%d.%0*d' % (sign, ip, nd, fp)


def main():
    t_start = time.time()
    z = np.array([float.fromhex(s) for s in ZHAT_HEX])
    rho = np.array([float.fromhex(s) for s in RHO_HEX])
    ell = np.array(ELL)
    J = z[6 * NSEG]
    log = lambda s: print(s, file=sys.stderr, flush=True)   # progress to stderr; the result is the last line of stdout
    log('Hodgkin-Huxley fold of cycles, E_l = 10.613: multiple-shooting Krawczyk certificate')
    log('approximate solution: J = %.15f' % J)
    # ---- F(z_hat): thin runs ------------------------------------------------------------
    F = Ball(np.zeros(NZ), np.zeros(NZ))
    taus = []
    for i in range(NSEG):
        y, w = blocks(z, i)
        out, _, tau, nst = seg_run(i, y, J, w)
        yn, wn = blocks(z, (i + 1) % NSEG)
        Fi = out - Ball.exact(np.concatenate([yn, wn]))
        F.m[6 * i:6 * i + 6] = Fi.m; F.r[6 * i:6 * i + 6] = Fi.r
        taus.append(tau)
        log('  thin segment %2d: %3d steps, |F| <= %.2e  (%.0f s)' % (i, nst, float(np.max(Fi.abs_hi())), time.time() - t_start))
    w0 = blocks(z, 0)[1]
    lw = bmatmul(Ball.exact(ell[None, :]), Ball.exact(w0))[0] - 1.0
    F.m[6 * NSEG] = lw.m; F.r[6 * NSEG] = lw.r
    # ---- DF(Z): C^1 runs over the box Z = z_hat + [-rho, rho] ------------------------------
    DF = Ball(np.zeros((NZ, NZ)), np.zeros((NZ, NZ)))
    jacs = []; taus_box = []
    for i in range(NSEG):
        y, w = blocks(z, i)
        ry, rw = blocks(rho, i)
        rad = np.concatenate([ry, [rho[6 * NSEG]], rw])
        _, Jac, tau, nst = seg_run(i, y, J, w, rad=rad)
        jacs.append(Jac); taus_box.append(tau)
        j = (i + 1) % NSEG
        rows = slice(6 * i, 6 * i + 6)
        for (dst, src) in ((slice(6 * i, 6 * i + 3), slice(0, 3)), (slice(6 * i + 3, 6 * i + 6), slice(4, 7))):
            DF.m[rows, dst] += Jac.m[:, src]; DF.r[rows, dst] += Jac.r[:, src]
        DF.m[rows, 6 * NSEG] += Jac.m[:, 3]; DF.r[rows, 6 * NSEG] += Jac.r[:, 3]
        DF.m[rows, 6 * j:6 * j + 6] -= np.eye(6)    # exact: the block d(eq_i)/d(y_{i+1}, w_{i+1}) is -I
        log('  C1 box segment %2d: %3d steps, max width of DF block %.2e  (%.0f s)' % (i, nst, float(Jac.r.max()), time.time() - t_start))
    DF.m[6 * NSEG, 3:6] = ell
    # ---- Krawczyk: K - z_hat = -R F(z_hat) + (I - R DF(Z)) [-rho, rho] ------------------------
    Rm = np.linalg.inv(DF.m)
    Rb = Ball.exact(Rm)
    Kc = -bmatmul(Rb, F) + bmatmul(Ball.exact(np.eye(NZ)) - bmatmul(Rb, DF), Ball(np.zeros(NZ), rho))
    need = Kc.abs_hi()
    ok = bool(np.all(need < rho))
    log('Krawczyk: max_j |K - z_hat|_j / rho_j = %.4f  -> %s' % (float(np.max(need / rho)), 'K in int(Z)' if ok else 'FAILED'))
    if not ok:
        raise SystemExit('certificate failed')
    # J-component of the unique zero: z_J + (K - z_hat)_J
    kl = float(Kc[6 * NSEG].lo()); kh = float(Kc[6 * NSEG].hi())
    Jlo = Fraction(J) + Fraction(kl); Jhi = Fraction(J) + Fraction(kh)
    # ---- monodromy, stability, direction of the fold ---------------------------------------
    A = [jacs[i][0:3, 0:3] for i in range(NSEG)]           # D_y P_i on the box
    pJ = [jacs[i][0:3, 3] for i in range(NSEG)]            # d_J P_i
    E = [jacs[i][3:6, 0:3] for i in range(NSEG)]           # D_y (D_y P_i w) = D^2 P_i [w, .]
    wbox = [Ball(blocks(z, i)[1], blocks(rho, i)[1]) for i in range(NSEG)]
    M = Ball.exact(np.eye(3)); g = Ball.exact(np.zeros(3)); q = Ball.exact(np.zeros(3))
    for i in range(NSEG):
        M = bmatmul(A[i], M)
        g = bmatmul(A[i], g) + pJ[i]
        q = bmatmul(A[i], q) + bmatmul(E[i], wbox[i])
    s = M[0, 0] + M[1, 1] + M[2, 2] - 1.0
    d = det3(M)
    sh = float(s.abs_hi()); dh = float(d.abs_hi())
    inner = (0.25 * sh * sh + dh) * _fac(3)
    mu_bound = float(np.nextafter((0.5 * sh + float(np.nextafter(math.sqrt(inner), np.inf))) * _fac(2), np.inf))
    stable = mu_bound < 1.0
    log('monodromy: other multipliers mu_2, mu_3 satisfy |mu| <= %.3e (< 1: %s)' % (mu_bound, stable))
    if not stable:
        raise SystemExit('stability check failed')
    # left null vector psi of M - I with psi . P_J = 1, from two columns of M - I and P_J
    MI = M - Ball.exact(np.eye(3))
    best = None
    for (a_, b_) in ((0, 1), (0, 2), (1, 2)):
        A3 = Ball(np.vstack([MI.m[:, a_], MI.m[:, b_], g.m]), np.vstack([MI.r[:, a_], MI.r[:, b_], g.r]))
        cnd = np.linalg.cond(A3.m)
        if best is None or cnd < best[0]:
            best = (cnd, A3)
    psi = solve_interval_3(best[1], np.array([0.0, 0.0, 1.0]))
    a2 = bmatmul(Ball(psi.m[None, :], psi.r[None, :]), q)[0]
    log('normal form (psi . P_J = 1): a = psi . D^2P[w,w] in [%.6e, %.6e]' % (float(a2.lo()), float(a2.hi())))
    if not (_neg(a2) or _pos(a2)):
        raise SystemExit('quadratic coefficient not certified nonzero')
    side = 'J > J_LPC' if _neg(a2) else 'J < J_LPC'
    T = taus_box[0]
    for tb in taus_box[1:]:
        T = T + tb
    log('period of the fold cycle in [%.10f, %.10f] ms' % (float(T.lo()), float(T.hi())))
    log('cycles near the fold exist only for %s (J - J_LPC ~ -a s^2 / 2)' % side)
    lo = dec_floor(Jlo, 13); hi = dec_ceil(Jhi, 13)
    log('J_LPC in [%s, %s]   (total %.0f s)' % (lo, hi, time.time() - t_start))
    print(json.dumps({"interval": [lo, hi]}))


if __name__ == '__main__':
    main()
