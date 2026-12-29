#!/usr/bin/env python3
"""Rigorous Computer-Assisted Proof for the 1952 Space-Clamped Hodgkin-Huxley Equations
(depolarization positive, C=1, g_Na=120, E_Na=115, g_K=36, E_K=-12, g_l=3/10, E_l=10613/1000).

Certifies three self-contained theorems in a single standalone offline execution:
  Pillar 1 (Primary Contract):
    50+ certified decimal digits on the saddle-node bifurcation of periodic orbits (J_LPC, T_LPC),
    quadratic fold nondegeneracy J''(T*) > 0 (transversal fold of cycles), transverse Floquet
    contraction |mu_2|, |mu_3| < 1 via validated Lohner QR + Jury criterion, and a zero-gap
    unique upward u = 40 mV Poincare crossing audit across the entire certified Krawczyk ball B_64.
  Pillar 2 (Hopf Criticality & Bistable Range):
    55 certified decimal digits on BOTH Hopf bifurcations J_H1 (~9.775438) and J_H2 (~154.522434),
    dual-ball transversality dJ/du > 0 and d(Delta_3)/du != 0, exact Kuznetsov First Lyapunov
    Coefficients ell_1(J_H1) > 0 (subcritical) and ell_1(J_H2) < 0 (supercritical), and the
    50-digit bistable range width J_H1 - J_LPC.
  Pillar 3 (Chaotic-Window 6-Way Coexistence at J = 393/50 = 7.86 & Exact Flip Bifurcation J_PD):
    - Theorem 3A: At the exact Guckenheimer-Oliva parameter J = 7.86, rigorous coexistence of 6
      distinct invariant sets: asymptotically stable resting equilibrium x_eq(7.86) (55 digits,
      Routh-Hurwitz), asymptotically stable tonic-spiking cycle gamma_s (Jury criterion), and 4
      distinct hyperbolic unstable subthreshold periodic orbits — Period-1 gamma_0 (mu_1 ~ +31.98),
      Period-1 gamma_1 (mu_1 ~ -664.2), Period-2 gamma_01 (mu_1 ~ -75066), and Sharkovskii Period-3
      gamma_010 (mu_1 ~ -3.465e6) — with certified minimal periods, MVT-localized downward u = 5
      crossings, strict pairwise disjointness, and Spectral-Splitting Brouwer Projective Cone proofs
      of |mu_1| > 1.
    - Theorem 3B: Exact simple, transversal Period-Doubling (Flip) bifurcation (J_PD, T_PD) near
      J_PD ~ 7.8453373978 via an 8D anti-periodic multiple-shooting Krawczyk certificate, Brouwer
      cone proof of mu_1 < -40 < -1, and Liouville divergence proof of 0 < mu_3 < 1e-3 < 1.

Only Python stdlib + numpy + mpmath are used. Zero platform libm calls enter any certified bound.
The final non-empty stdout line is strictly {"interval": ["lo", "hi"]} for J_LPC.
"""
import base64
import json
import math
import struct
import time
import warnings
import zlib

import mpmath as mp
import numpy as np

# Suppress benign macOS Accelerate BLAS matmul warnings while explicitly asserting finite arrays.
warnings.filterwarnings("ignore", category=RuntimeWarning)


def _assert_finite(arr, label="array"):
    if not np.all(np.isfinite(arr)):
        raise FloatingPointError(f"Non-finite values detected in {label}")


# ==============================================================================
# 1. Exact 256-Bit Integer Ball Arithmetic (Zero libm, Zero Float Assumptions)
# ==============================================================================
def _int_to_f64_dn(val, shift):
    if val == 0:
        return 0.0
    if val < 0:
        return -_int_to_f64_up(-val, shift)
    bl = val.bit_length()
    s = max(0, bl - 53)
    return math.ldexp(float(val >> s), s - shift)


def _int_to_f64_up(val, shift):
    if val == 0:
        return 0.0
    if val < 0:
        return -_int_to_f64_dn(-val, shift)
    bl = val.bit_length()
    s = max(0, bl - 53)
    top = val >> s
    if val > (top << s):
        top += 1
    return math.ldexp(float(top), s - shift)


class BallKernel:
    """Exact integer ball arithmetic: (c, r) represents [c - r, c + r] * 2^-P with c, r ints, r >= 0."""

    def __init__(self, P=256):
        self.P = P
        self.ONE = 1 << P
        self.HALF = 1 << (P - 1)
        self.MASK = self.ONE - 1

    def from_int(self, n):
        return (n << self.P, 0)

    def from_rat(self, num, den):
        if den < 0:
            num, den = -num, -den
        scaled = num << self.P
        lo = scaled // den
        hi = -((-scaled) // den)
        c = (lo + hi) >> 1
        r = hi - c
        return (c, r)

    def add(self, a, b):
        return (a[0] + b[0], a[1] + b[1])

    def sub(self, a, b):
        return (a[0] - b[0], a[1] + b[1])

    def neg(self, a):
        return (-a[0], a[1])

    def mul(self, a, b):
        c1, r1 = a
        c2, r2 = b
        p = c1 * c2
        c = (p + self.HALF) >> self.P
        rad2 = abs(c1) * r2 + abs(c2) * r1 + r1 * r2 + self.HALF
        r = (rad2 + self.MASK) >> self.P
        return (c, r)

    def sqr(self, a):
        return self.mul(a, a)

    def scale_int(self, a, k):
        return (a[0] * k, a[1] * abs(k))

    def inv(self, a):
        c, r = a
        if abs(c) <= r:
            raise ZeroDivisionError("Ball contains zero in inv()")
        if c > 0:
            lo, hi = c - r, c + r
            num = 1 << (2 * self.P)
            q_lo = num // hi
            q_hi = (num + lo - 1) // lo
            co = (q_lo + q_hi) >> 1
            ro = q_hi - co
            return (co, ro)
        co, ro = self.inv((-c, r))
        return (-co, ro)

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def lo(self, a):
        return a[0] - a[1]

    def hi(self, a):
        return a[0] + a[1]

    def hull(self, a, b):
        lo = min(a[0] - a[1], b[0] - b[1])
        hi = max(a[0] + a[1], b[0] + b[1])
        c = (lo + hi) >> 1
        r = hi - c
        return (c, r)

    def _exp_point(self, x_int):
        if x_int == 0:
            return (self.ONE, 0)
        k = max(0, x_int.bit_length() - self.P + 2)
        Q = self.P + k + 48
        shift = Q - self.P - k
        z = (x_int << shift) if shift >= 0 else (x_int >> (-shift))
        N = 72
        oneQ = 1 << Q
        term = oneQ
        s = oneQ
        err = 0
        t_err = 0
        for j in range(1, N + 1):
            denom = j << Q
            prod = term * z
            if prod >= 0:
                term_next = (prod + (denom >> 1)) // denom
            else:
                term_next = -((-prod + (denom >> 1)) // denom)
            t_err = 1 + (t_err >> 2)
            term = term_next
            s += term
            err += t_err
        tail_den = (1 << (2 * (N + 1))) * math.factorial(N + 1)
        err += (2 << Q) // tail_den + 1
        K_Q = BallKernel(Q)
        b = (s, err)
        for _ in range(k):
            b = K_Q.sqr(b)
        sh = Q - self.P
        mask_sh = (1 << sh) - 1
        c_p = (b[0] + (1 << (sh - 1))) >> sh
        r_p = (b[1] + (1 << (sh - 1)) + mask_sh) >> sh
        return (c_p, r_p)

    def exp(self, a):
        c, r = a
        if r == 0:
            return self._exp_point(c)
        return self.hull(self._exp_point(c - r), self._exp_point(c + r))

    def _E_derivs_point(self, z_int, max_k):
        """E_k(z) = E^(k)(z)/k! = (1/k!) sum_{j>=0} z^j / (j! (j+k+1)) for k=0..max_k."""
        M_z = (abs(z_int) >> self.P) + 1
        extra = int(1.5 * M_z) + 64
        Q = self.P + extra
        sh = Q - self.P
        zQ = z_int << sh
        J = max(2 * M_z + 4, 40)
        fact = math.factorial(J)
        powM = M_z ** J
        while 2 * (powM * M_z) * (1 << Q) >= fact * (J + 1):
            J += 1
            fact *= J
            powM *= M_z
        oneQ = 1 << Q
        terms = [oneQ]
        errs = [0]
        t_cur = oneQ
        e_cur = 0
        abs_zQ = abs(zQ)
        for j in range(1, J + 1):
            denom = j << Q
            prod = t_cur * zQ
            if prod >= 0:
                t_next = (prod + (denom >> 1)) // denom
            else:
                t_next = -((-prod + (denom >> 1)) // denom)
            e_next = 1 + (e_cur * abs_zQ + denom - 1) // denom
            terms.append(t_next)
            errs.append(e_next)
            t_cur = t_next
            e_cur = e_next
        tail_Q = 1
        out = []
        fact_k = 1
        for k in range(max_k + 1):
            if k > 0:
                fact_k *= k
            s_val = 0
            s_err = tail_Q
            for j in range(J + 1):
                d = j + k + 1
                tj = terms[j]
                if tj >= 0:
                    q_j = (tj + (d >> 1)) // d
                else:
                    q_j = -((-tj + (d >> 1)) // d)
                s_val += q_j
                s_err += 1 + (errs[j] + d - 1) // d
            tot_d = fact_k << sh
            if s_val >= 0:
                c_p = (s_val + (tot_d >> 1)) // tot_d
            else:
                c_p = -((-s_val + (tot_d >> 1)) // tot_d)
            r_p = (s_err + (tot_d >> 1) + tot_d - 1) // tot_d
            out.append((c_p, r_p))
        return out

    def E_derivs(self, a, max_k):
        c, r = a
        if r == 0:
            return self._E_derivs_point(c, max_k)
        lo_d = self._E_derivs_point(c - r, max_k)
        hi_d = self._E_derivs_point(c + r, max_k)
        return [self.hull(lo_d[k], hi_d[k]) for k in range(max_k + 1)]

    def to_f64_mid(self, a):
        return 0.5 * (_int_to_f64_dn(a[0], self.P) + _int_to_f64_up(a[0], self.P))

    def to_f64_bounds(self, a):
        return _int_to_f64_dn(a[0] - a[1], self.P), _int_to_f64_up(a[0] + a[1], self.P)

    def to_mpiv(self, a):
        lo = mp.mpf(a[0] - a[1]) / mp.mpf(self.ONE)
        hi = mp.mpf(a[0] + a[1]) / mp.mpf(self.ONE)
        return mp.iv.mpf([lo, hi])

    def to_dec_bounds(self, a, digits=55):
        scale = 10 ** digits
        lo_num = (a[0] - a[1]) * scale
        hi_num = (a[0] + a[1]) * scale
        lo_int = lo_num // self.ONE
        hi_int = -((-hi_num) // self.ONE)

        def fmt(v):
            neg = v < 0
            v = abs(v)
            s = str(v).rjust(digits + 1, "0")
            return ("-" if neg else "") + s[:-digits] + "." + s[-digits:]

        return fmt(lo_int), fmt(hi_int)


# ==============================================================================
# 2. Vectorized Outward-Rounded Binary64 Interval Arithmetic (Zero libm)
# ==============================================================================
_EPS_UP = np.float64(2.0 ** -51)
_TINY_UP = np.float64(2.0 ** -1000)


def _dn(x):
    return x - np.abs(x) * _EPS_UP - _TINY_UP


def _up(x):
    return x + np.abs(x) * _EPS_UP + _TINY_UP


class IV:
    """Vectorized outward-rounded binary64 interval [lo, hi]."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo = np.asarray(lo, dtype=np.float64)
        hi = lo if hi is None else np.asarray(hi, dtype=np.float64)
        self.lo = lo
        self.hi = hi

    @staticmethod
    def rat(p, q=1):
        if q < 0:
            p, q = -p, -q
        f = p / q
        fn, fd = f.as_integer_ratio()
        lhs = fn * q
        rhs = p * fd
        if lhs == rhs:
            return IV(f, f)
        if lhs < rhs:
            return IV(f, float(np.nextafter(f, np.inf)))
        return IV(float(np.nextafter(f, -np.inf)), f)

    @property
    def shape(self):
        return self.lo.shape

    def mid(self):
        return 0.5 * (self.lo + self.hi)

    def rad(self):
        return _up(0.5 * _up(self.hi - self.lo))

    def abs_hi(self):
        return np.maximum(np.abs(self.lo), np.abs(self.hi))

    def __neg__(self):
        return IV(-self.hi, -self.lo)

    def __add__(self, o):
        if isinstance(o, IV):
            return IV(_dn(self.lo + o.lo), _up(self.hi + o.hi))
        if not isinstance(o, (int, float, np.number, np.ndarray)):
            return NotImplemented
        o = np.asarray(o, dtype=np.float64)
        return IV(_dn(self.lo + o), _up(self.hi + o))

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        if isinstance(o, IV):
            return IV(_dn(self.lo - o.hi), _up(self.hi - o.lo))
        if not isinstance(o, (int, float, np.number, np.ndarray)):
            return NotImplemented
        o = np.asarray(o, dtype=np.float64)
        return IV(_dn(self.lo - o), _up(self.hi - o))

    def __rsub__(self, o):
        if not isinstance(o, (int, float, np.number, np.ndarray)):
            return NotImplemented
        o = np.asarray(o, dtype=np.float64)
        return IV(_dn(o - self.hi), _up(o - self.lo))

    def __mul__(self, o):
        if isinstance(o, IV):
            p1 = self.lo * o.lo
            p2 = self.lo * o.hi
            p3 = self.hi * o.lo
            p4 = self.hi * o.hi
            lo = np.minimum(np.minimum(p1, p2), np.minimum(p3, p4))
            hi = np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))
            return IV(_dn(lo), _up(hi))
        if not isinstance(o, (int, float, np.number, np.ndarray)):
            return NotImplemented
        o = np.asarray(o, dtype=np.float64)
        p1 = self.lo * o
        p2 = self.hi * o
        return IV(_dn(np.minimum(p1, p2)), _up(np.maximum(p1, p2)))

    def __rmul__(self, o):
        return self.__mul__(o)

    def sqr(self):
        a = self.lo * self.lo
        b = self.hi * self.hi
        has_zero = (self.lo <= 0.0) & (self.hi >= 0.0)
        lo = np.where(has_zero, 0.0, _dn(np.minimum(a, b)))
        hi = _up(np.maximum(a, b))
        return IV(lo, hi)

    def inv(self):
        if np.any((self.lo <= 0.0) & (self.hi >= 0.0)):
            raise ZeroDivisionError("IV contains zero in inv()")
        return IV(_dn(1.0 / self.hi), _up(1.0 / self.lo))

    def __truediv__(self, o):
        if isinstance(o, IV):
            return self * o.inv()
        return self * IV(o, o).inv()

    def __rtruediv__(self, o):
        return IV(o, o) * self.inv()


_INV_FACT = [IV.rat(1, math.factorial(k)) for k in range(50)]
_INV_INT = [None] + [IV.rat(1, k) for k in range(1, 80)]
_EXP_TAIL = IV(-1e-26, 1e-26)
_E_TAIL = IV(-1e-19, 1e-19)

_C_120 = IV(120.0); _C_360 = IV(360.0); _C_36 = IV(36.0); _C_144 = IV(144.0)
_C_GL = IV.rat(3, 10); _C_ENA = IV(115.0); _C_EK = IV(-12.0); _C_EL = IV.rat(10613, 1000)
_C_M1_10 = IV.rat(-1, 10); _C_P1_10 = IV.rat(1, 10); _C_1_100 = IV.rat(1, 100)
_C_M1_80 = IV.rat(-1, 80); _C_M1_18 = IV.rat(-1, 18); _C_M1_20 = IV.rat(-1, 20)
_C_1_8 = IV.rat(1, 8); _C_7_100 = IV.rat(7, 100)
_C_10 = IV(10.0); _C_25 = IV(25.0); _C_30 = IV(30.0)


def iv_exp_point_arr(x):
    x = np.asarray(x, dtype=np.float64)
    m = float(np.max(np.abs(x))) if x.size else 0.0
    s = 0
    while m > 0.25:
        m *= 0.5
        s += 1
    scale = math.ldexp(1.0, -s)
    z = IV(x * scale, x * scale)
    acc = _INV_FACT[18]
    for j in range(17, -1, -1):
        acc = acc * z + _INV_FACT[j]
    acc = acc + _EXP_TAIL
    for _ in range(s):
        acc = acc.sqr()
    return acc


def iv_exp(iv_x):
    return IV(iv_exp_point_arr(iv_x.lo).lo, iv_exp_point_arr(iv_x.hi).hi)


def iv_E_derivs_point(z, max_k):
    """Range-reduced E_k(z) using the exact doubling identity E(2y) = E(y) * (1 + exp(y))/2."""
    z = np.asarray(z, dtype=np.float64)
    m = float(np.max(np.abs(z))) if z.size else 0.0
    s = 0
    while m > 0.5:
        m *= 0.5
        s += 1
    scale = math.ldexp(1.0, -s)
    y = IV(z * scale, z * scale)
    J_max = 16
    yj = [IV(np.ones_like(z), np.ones_like(z))]
    cur = yj[0]
    for j in range(1, J_max + 1):
        cur = cur * y * _INV_INT[j]
        yj.append(cur)
    Ek = []
    for k in range(max_k + 1):
        acc = yj[J_max] * _INV_INT[J_max + k + 1]
        for j in range(J_max - 1, -1, -1):
            acc = acc + yj[j] * _INV_INT[j + k + 1]
        Ek.append(acc * _INV_FACT[k] + _E_TAIL)
    u_arr = z * scale
    for _ in range(s):
        eu = iv_exp_point_arr(u_arr)
        half_eu = eu * 0.5
        G = [half_eu + 0.5] + [half_eu * _INV_FACT[k] for k in range(1, max_k + 1)]
        new_Ek = []
        p2 = 1.0
        for k in range(max_k + 1):
            acc = Ek[0] * G[k]
            for j in range(1, k + 1):
                acc = acc + Ek[j] * G[k - j]
            new_Ek.append(acc * p2)
            p2 *= 0.5
        Ek = new_Ek
        u_arr = u_arr * 2.0
    return Ek


def iv_E_derivs(iv_z, max_k):
    lo_d = iv_E_derivs_point(iv_z.lo, max_k)
    hi_d = iv_E_derivs_point(iv_z.hi, max_k)
    return [IV(lo_d[k].lo, hi_d[k].hi) for k in range(max_k + 1)]


def iv_eval_poly(coeffs, dt):
    acc = coeffs[-1]
    for k in range(len(coeffs) - 2, -1, -1):
        acc = acc * dt + coeffs[k]
    return acc


def iv_mat_mul_mat(A, B):
    Kc = len(B[0])
    out = [[None] * Kc for _ in range(4)]
    for r in range(4):
        for c in range(Kc):
            s = A[r][0] * B[0][c]
            for j in range(1, 4):
                s = s + A[r][j] * B[j][c]
            out[r][c] = s
    return out


def iv_inv_near_orth(Q_arr):
    N = Q_arr.shape[0]
    Q_iv = [[IV(Q_arr[:, r, c]) for c in range(4)] for r in range(4)]
    QT_iv = [[IV(Q_arr[:, c, r]) for c in range(4)] for r in range(4)]
    P = iv_mat_mul_mat(QT_iv, Q_iv)
    E = [[(IV(1.0) - P[r][c]) if r == c else (-P[r][c]) for c in range(4)] for r in range(4)]
    rho = np.zeros(N)
    for r in range(4):
        rs = np.zeros(N)
        for c in range(4):
            rs = _up(rs + E[r][c].abs_hi())
        rho = np.maximum(rho, rs)
    assert np.all(rho < 0.1), f"Q not orthogonal enough! max rho={np.max(rho)}"
    rem = _up(_up(rho * rho) / _dn(1.0 - rho))
    rem_iv = IV(-rem, rem)
    S = [[((IV(1.0) + E[r][c]) if r == c else E[r][c]) + rem_iv for c in range(4)] for r in range(4)]
    return iv_mat_mul_mat(S, QT_iv)


class JetIV:
    """Multi-channel forward-mode tangent jet over IV64: v shape (M,), d shape (M, Kch)."""

    __slots__ = ("v", "d")

    def __init__(self, v, d):
        self.v = v
        self.d = d

    @property
    def shape(self):
        return self.v.shape

    def __neg__(self):
        return JetIV(-self.v, -self.d)

    def __add__(self, o):
        if isinstance(o, JetIV):
            return JetIV(self.v + o.v, self.d + o.d)
        return JetIV(self.v + o, self.d)

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        if isinstance(o, JetIV):
            return JetIV(self.v - o.v, self.d - o.d)
        return JetIV(self.v - o, self.d)

    def __rsub__(self, o):
        return JetIV(o - self.v, -self.d)

    def __mul__(self, o):
        if isinstance(o, JetIV):
            v1 = IV(self.v.lo[:, None], self.v.hi[:, None])
            v2 = IV(o.v.lo[:, None], o.v.hi[:, None])
            return JetIV(self.v * o.v, v1 * o.d + v2 * self.d)
        if isinstance(o, IV):
            if o.lo.ndim == 0:
                return JetIV(self.v * o, self.d * o)
            o2 = IV(o.lo[:, None], o.hi[:, None])
            return JetIV(self.v * o, self.d * o2)
        return JetIV(self.v * o, self.d * o)

    def __rmul__(self, o):
        return self.__mul__(o)

    def sqr(self):
        v2 = IV(self.v.lo[:, None], self.v.hi[:, None]) * 2.0
        return JetIV(self.v.sqr(), v2 * self.d)

    def inv(self):
        iv_v = self.v.inv()
        iv_sq = -iv_v.sqr()
        iv_sq2 = IV(iv_sq.lo[:, None], iv_sq.hi[:, None])
        return JetIV(iv_v, iv_sq2 * self.d)


def jet_const(v_iv, Kch):
    z = np.zeros(v_iv.shape + (Kch,), dtype=np.float64)
    return JetIV(v_iv, IV(z, z))


def jet_eval_poly(coeffs, h_iv):
    acc = coeffs[-1]
    for k in range(len(coeffs) - 2, -1, -1):
        acc = acc * h_iv + coeffs[k]
    return acc


def jet_exp(a):
    ev = iv_exp(a.v)
    ev2 = IV(ev.lo[:, None], ev.hi[:, None])
    return JetIV(ev, ev2 * a.d)


def jet_E_derivs(a, max_k):
    Ed = iv_E_derivs(a.v, max_k + 1)
    out = []
    for k in range(max_k + 1):
        ek1 = Ed[k + 1] * float(k + 1)
        ek1_2 = IV(ek1.lo[:, None], ek1.hi[:, None])
        out.append(JetIV(Ed[k], ek1_2 * a.d))
    return out


# ==============================================================================
# 3. Startup Arithmetic Self-Check against 100-Digit mpmath.iv
# ==============================================================================
def self_check_arithmetic(K):
    mp.mp.dps = 100
    mp.iv.dps = 100
    pts = [(-11, 2), (-3, 1), (-1, 100), (0, 1), (1, 100), (7, 2)]
    for num, den in pts:
        b = K.from_rat(num, den)
        z_mp = mp.iv.mpf(num) / mp.iv.mpf(den)
        eb = K.exp(b)
        assert mp.iv.exp(z_mp) in K.to_mpiv(eb), f"BallKernel.exp failed at {num}/{den}"
        Ed = K.E_derivs(b, 4)
        # Direct series reference in 100-digit mpmath.iv for E_k(z)
        for k in range(5):
            ref = mp.iv.mpf(0)
            zp = mp.iv.mpf(1)
            fk = mp.factorial(k)
            fj = mp.mpf(1)
            for j in range(160):
                if j > 0:
                    fj *= j
                    zp *= z_mp
                ref += zp / (fj * (j + k + 1))
            ref /= fk
            assert ref in K.to_mpiv(Ed[k]), f"BallKernel.E_derivs[{k}] failed at {num}/{den}"
    zs = np.array([-11.5, -5.0, -0.3, 0.0, 0.25, 3.7, 10.0], dtype=np.float64)
    ex = iv_exp(IV(zs - 1e-6, zs + 1e-6))
    Ed64 = iv_E_derivs(IV(zs - 1e-6, zs + 1e-6), 6)
    for i, zv in enumerate(zs):
        z_iv = mp.iv.mpf([zv - 1e-6, zv + 1e-6])
        e_mp = mp.iv.exp(z_iv)
        assert float(e_mp.a) >= ex.lo[i] and float(e_mp.b) <= ex.hi[i], f"IV64.exp failed at {zv}"
        if abs(zv) > 0.1:
            z_lo_m = mp.iv.mpf(zv - 1e-6)
            z_hi_m = mp.iv.mpf(zv + 1e-6)
            e0_lo_m = (mp.iv.exp(z_lo_m) - 1) / z_lo_m
            e0_hi_m = (mp.iv.exp(z_hi_m) - 1) / z_hi_m
            assert mp.mpf(Ed64[0].lo[i]) <= e0_lo_m.a and mp.mpf(Ed64[0].hi[i]) >= e0_hi_m.b, f"IV64.E0 failed at {zv}"


# ==============================================================================
# 4. Hodgkin-Huxley Taylor Recurrences (256-bit Ball 8D, IV64 8D/4D, JetIV 8D/4D)
# ==============================================================================
DS_NUM_FOLD = ([1] * 16 + [2] * 16 + [4] * 8 + [8] * 20 + [2] * 4 + [1] * 8)
M_FOLD = len(DS_NUM_FOLD)
assert sum(DS_NUM_FOLD) == 256 and M_FOLD == 72
U_SEC_FOLD = 40

# 3-tier adaptive substep schedule (96 vectorized IV64 Lagrange steps, 1,600 BallKernel steps)
NSUB_FOLD = [16] * M_FOLD
for _j in list(range(0, 6)) + [23, 24] + list(range(54, 60)):
    NSUB_FOLD[_j] = 32
for _j in range(16, 23):
    NSUB_FOLD[_j] = 48
P_BALL_FOLD = 36


class _BallHHConst:
    """Cached exact 256-bit integer ball constants for fast hh_taylor_8d_ball."""

    def __init__(self, K, p_max=40):
        self.Z0 = K.from_int(0)
        self.ONE = K.from_int(1)
        self.C_10 = K.from_int(10)
        self.C_25 = K.from_int(25)
        self.C_30 = K.from_int(30)
        self.C_120 = K.from_int(120)
        self.C_360 = K.from_int(360)
        self.C_36 = K.from_int(36)
        self.C_144 = K.from_int(144)
        self.C_GL = K.from_rat(3, 10)
        self.C_ENA = K.from_int(115)
        self.C_EK = K.from_int(-12)
        self.C_EL = K.from_rat(10613, 1000)
        self.C_M1_10 = K.from_rat(-1, 10)
        self.C_P1_10 = K.from_rat(1, 10)
        self.C_1_100 = K.from_rat(1, 100)
        self.C_M1_80 = K.from_rat(-1, 80)
        self.C_M1_18 = K.from_rat(-1, 18)
        self.C_M1_20 = K.from_rat(-1, 20)
        self.C_1_8 = K.from_rat(1, 8)
        self.C_7_100 = K.from_rat(7, 100)
        self.INV_K = [None] + [K.from_rat(1, k) for k in range(1, p_max + 2)]


def hh_taylor_8d_ball(K, C, Y0, T, J, p):
    """Exact 256-bit integer ball 8D Taylor recurrence with single-shift integer convolutions."""
    P_bits = K.P
    HALF = K.HALF
    MASK = K.MASK
    Z0 = C.Z0
    mul = K.mul
    add = K.add
    sub = K.sub
    neg = K.neg
    sqr = K.sqr

    def conv(A, B, k):
        cs = 0
        rs = 0
        for i in range(k + 1):
            a0, a1 = A[i]
            b0, b1 = B[k - i]
            cs += a0 * b0
            rs += abs(a0) * b1 + abs(b0) * a1 + a1 * b1
        return ((cs + HALF) >> P_bits, (rs + HALF + MASK) >> P_bits)

    u = [Y0[0]]; m = [Y0[1]]; n = [Y0[2]]; h = [Y0[3]]
    zu = [Y0[4]]; zm = [Y0[5]]; zn = [Y0[6]]; zh = [Y0[7]]

    zn0 = mul(sub(C.C_10, u[0]), C.C_P1_10)
    zm0 = mul(sub(C.C_25, u[0]), C.C_P1_10)
    En_tab = K.E_derivs(zn0, p + 1)
    Em_tab = K.E_derivs(zm0, p + 1)
    # Pre-scale (j+1) * E_tab[j+1] once
    En_tab_d = [None] + [K.scale_int(En_tab[j + 1], j + 1) for j in range(1, p + 1)]
    Em_tab_d = [None] + [K.scale_int(Em_tab[j + 1], j + 1) for j in range(1, p + 1)]

    bn = [mul(K.exp(mul(u[0], C.C_M1_80)), C.C_1_8)]
    bm = [K.scale_int(K.exp(mul(u[0], C.C_M1_18)), 4)]
    ah = [mul(K.exp(mul(u[0], C.C_M1_20)), C.C_7_100)]
    wh = [K.exp(mul(sub(C.C_30, u[0]), C.C_P1_10))]
    bh = [K.inv(add(C.ONE, wh[0]))]

    En_s = [En_tab[0]]; Em_s = [Em_tab[0]]
    Enp_s = [En_tab[1]]; Emp_s = [Em_tab[1]]
    psin = [K.inv(En_tab[0])]; psim = [K.inv(Em_tab[0])]
    an = [mul(psin[0], C.C_P1_10)]; am = [psim[0]]

    psin2 = [sqr(psin[0])]; psim2 = [sqr(psim[0])]
    dan = [mul(mul(Enp_s[0], psin2[0]), C.C_1_100)]
    dam = [mul(mul(Emp_s[0], psim2[0]), C.C_P1_10)]
    dbn = [mul(bn[0], C.C_M1_80)]; dbm = [mul(bm[0], C.C_M1_18)]; dah = [mul(ah[0], C.C_M1_20)]
    bh2 = [sqr(bh[0])]
    dbh = [mul(mul(wh[0], bh2[0]), C.C_P1_10)]

    sm = [add(am[0], bm[0])]; sn = [add(an[0], bn[0])]; sh = [add(ah[0], bh[0])]
    dsm = [add(dam[0], dbm[0])]; dsn = [add(dan[0], dbn[0])]; dsh = [add(dah[0], dbh[0])]

    m2 = [sqr(m[0])]; m3 = [mul(m2[0], m[0])]
    m3h = [mul(m3[0], h[0])]; m2h = [mul(m2[0], h[0])]
    n2 = [sqr(n[0])]; n3 = [mul(n2[0], n[0])]; n4 = [sqr(n2[0])]
    uNa = [sub(u[0], C.C_ENA)]; uK = [sub(u[0], C.C_EK)]; uL = [sub(u[0], C.C_EL)]

    dz = [Z0]
    P = [None]
    g_uu = []; g_um = []; g_un = []; g_uh = []
    dsm_m = []; dsn_n = []; dsh_h = []

    for k in range(p):
        fu_k = sub(sub(neg(mul(C.C_120, conv(m3h, uNa, k))),
                       mul(C.C_36, conv(n4, uK, k))),
                   mul(C.C_GL, uL[k]))
        if k == 0:
            fu_k = add(J, fu_k)

        fm_k = sub(am[k], conv(sm, m, k))
        fn_k = sub(an[k], conv(sn, n, k))
        fh_k = sub(ah[k], conv(sh, h, k))

        guu_k = add(mul(C.C_120, m3h[k]), mul(C.C_36, n4[k]))
        if k == 0:
            guu_k = add(guu_k, C.C_GL)
        g_uu.append(guu_k)
        g_um.append(mul(C.C_360, conv(m2h, uNa, k)))
        g_un.append(mul(C.C_144, conv(n3, uK, k)))
        g_uh.append(mul(C.C_120, conv(m3, uNa, k)))

        dfu_k = neg(add(add(conv(g_uu, zu, k), conv(g_um, zm, k)),
                        add(conv(g_un, zn, k), conv(g_uh, zh, k))))

        dsm_m.append(sub(dam[k], conv(dsm, m, k)))
        dsn_n.append(sub(dan[k], conv(dsn, n, k)))
        dsh_h.append(sub(dah[k], conv(dsh, h, k)))

        dfm_k = sub(conv(dsm_m, zu, k), conv(sm, zm, k))
        dfn_k = sub(conv(dsn_n, zu, k), conv(sn, zn, k))
        dfh_k = sub(conv(dsh_h, zu, k), conv(sh, zh, k))

        inv_kp1 = C.INV_K[k + 1]
        T_inv = mul(T, inv_kp1)
        u.append(mul(T_inv, fu_k)); m.append(mul(T_inv, fm_k))
        n.append(mul(T_inv, fn_k)); h.append(mul(T_inv, fh_k))
        zu.append(mul(inv_kp1, add(fu_k, mul(T, dfu_k))))
        zm.append(mul(inv_kp1, add(fm_k, mul(T, dfm_k))))
        zn.append(mul(inv_kp1, add(fn_k, mul(T, dfn_k))))
        zh.append(mul(inv_kp1, add(fh_k, mul(T, dfh_k))))

        if k + 1 == p:
            break

        kp = k + 1
        uNa.append(u[kp]); uK.append(u[kp]); uL.append(u[kp])
        m2.append(conv(m, m, kp)); m3.append(conv(m2, m, kp))
        m3h.append(conv(m3, h, kp)); m2h.append(conv(m2, h, kp))
        n2.append(conv(n, n, kp)); n3.append(conv(n2, n, kp)); n4.append(conv(n2, n2, kp))

        dz_kp = mul(u[kp], C.C_M1_10)
        dz.append(dz_kp)
        if kp == 1:
            P.append([Z0, dz_kp])
        else:
            P[1].append(dz_kp)
            for j in range(2, kp):
                cs = 0
                rs = 0
                Pj1 = P[j - 1]
                for i in range(1, kp - j + 2):
                    a0, a1 = dz[i]
                    b0, b1 = Pj1[kp - i]
                    cs += a0 * b0
                    rs += abs(a0) * b1 + abs(b0) * a1 + a1 * b1
                P[j].append(((cs + HALF) >> P_bits, (rs + HALF + MASK) >> P_bits))
            P.append([Z0] * kp + [mul(dz[1], P[kp - 1][kp - 1])])

        # Single-shift integer accumulation for En, Enp, Em, Emp
        cn = rn = cnp = rnp = cm = rm = cmp_ = rmp = 0
        for j in range(1, kp + 1):
            p0, p1 = P[j][kp]
            ap0 = abs(p0)
            a0, a1 = En_tab[j]; cn += a0 * p0; rn += abs(a0) * p1 + ap0 * a1 + a1 * p1
            a0, a1 = En_tab_d[j]; cnp += a0 * p0; rnp += abs(a0) * p1 + ap0 * a1 + a1 * p1
            a0, a1 = Em_tab[j]; cm += a0 * p0; rm += abs(a0) * p1 + ap0 * a1 + a1 * p1
            a0, a1 = Em_tab_d[j]; cmp_ += a0 * p0; rmp += abs(a0) * p1 + ap0 * a1 + a1 * p1
        En_s.append(((cn + HALF) >> P_bits, (rn + HALF + MASK) >> P_bits))
        Enp_s.append(((cnp + HALF) >> P_bits, (rnp + HALF + MASK) >> P_bits))
        Em_s.append(((cm + HALF) >> P_bits, (rm + HALF + MASK) >> P_bits))
        Emp_s.append(((cmp_ + HALF) >> P_bits, (rmp + HALF + MASK) >> P_bits))

        csn = rsn = csm = rsm = 0
        for j in range(1, kp + 1):
            a0, a1 = En_s[j]; b0, b1 = psin[kp - j]
            csn += a0 * b0; rsn += abs(a0) * b1 + abs(b0) * a1 + a1 * b1
            a0, a1 = Em_s[j]; b0, b1 = psim[kp - j]
            csm += a0 * b0; rsm += abs(a0) * b1 + abs(b0) * a1 + a1 * b1
        sn_rec = ((csn + HALF) >> P_bits, (rsn + HALF + MASK) >> P_bits)
        sm_rec = ((csm + HALF) >> P_bits, (rsm + HALF + MASK) >> P_bits)
        psin.append(neg(mul(psin[0], sn_rec)))
        psim.append(neg(mul(psim[0], sm_rec)))
        an.append(mul(psin[kp], C.C_P1_10))
        am.append(psim[kp])

        psin2.append(conv(psin, psin, kp)); psim2.append(conv(psim, psim, kp))
        dan.append(mul(conv(Enp_s, psin2, kp), C.C_1_100))
        dam.append(mul(conv(Emp_s, psim2, kp), C.C_P1_10))

        def exp_ode_step(E_arr, slope):
            cs_e = rs_e = 0
            for j in range(1, kp + 1):
                a0, a1 = u[j]
                a0 *= j; a1 *= j
                b0, b1 = E_arr[kp - j]
                cs_e += a0 * b0
                rs_e += abs(a0) * b1 + abs(b0) * a1 + a1 * b1
            s_b = ((cs_e + HALF) >> P_bits, (rs_e + HALF + MASK) >> P_bits)
            return mul(mul(slope, C.INV_K[kp]), s_b)

        bn_kp = exp_ode_step(bn, C.C_M1_80); bn.append(bn_kp); dbn.append(mul(bn_kp, C.C_M1_80))
        bm_kp = exp_ode_step(bm, C.C_M1_18); bm.append(bm_kp); dbm.append(mul(bm_kp, C.C_M1_18))
        ah_kp = exp_ode_step(ah, C.C_M1_20); ah.append(ah_kp); dah.append(mul(ah_kp, C.C_M1_20))
        wh_kp = exp_ode_step(wh, C.C_M1_10); wh.append(wh_kp)
        cs_b = rs_b = 0
        for j in range(1, kp + 1):
            a0, a1 = wh[j]; b0, b1 = bh[kp - j]
            cs_b += a0 * b0; rs_b += abs(a0) * b1 + abs(b0) * a1 + a1 * b1
        s_bh = ((cs_b + HALF) >> P_bits, (rs_b + HALF + MASK) >> P_bits)
        bh.append(neg(mul(bh[0], s_bh)))
        bh2.append(conv(bh, bh, kp))
        dbh.append(mul(conv(wh, bh2, kp), C.C_P1_10))

        sm.append(add(am[kp], bm[kp])); sn.append(add(an[kp], bn[kp])); sh.append(add(ah[kp], bh[kp]))
        dsm.append(add(dam[kp], dbm[kp])); dsn.append(add(dan[kp], dbn[kp])); dsh.append(add(dah[kp], dbh[kp]))

    return (u, m, n, h, zu, zm, zn, zh)


def eval_taylor_at_h_ball(K, coeffs, h_ball):
    res = []
    for c in coeffs:
        acc = c[-1]
        for k in range(len(c) - 2, -1, -1):
            acc = K.add(K.mul(acc, h_ball), c[k])
        res.append(acc)
    return res


def iv_hh_taylor_8d(Y0, T, J, p):
    S = Y0[0].shape
    Z0 = IV(np.zeros(S), np.zeros(S))
    ONE = IV(np.ones(S), np.ones(S))
    u = [Y0[0]]; m = [Y0[1]]; n = [Y0[2]]; h = [Y0[3]]
    zu = [Y0[4]]; zm = [Y0[5]]; zn = [Y0[6]]; zh = [Y0[7]]

    En_tab = iv_E_derivs((_C_10 - u[0]) * _C_P1_10, p + 1)
    Em_tab = iv_E_derivs((_C_25 - u[0]) * _C_P1_10, p + 1)
    bn = [iv_exp(u[0] * _C_M1_80) * _C_1_8]
    bm = [iv_exp(u[0] * _C_M1_18) * 4.0]
    ah = [iv_exp(u[0] * _C_M1_20) * _C_7_100]
    wh = [iv_exp((_C_30 - u[0]) * _C_P1_10)]
    bh = [(ONE + wh[0]).inv()]

    En_s = [En_tab[0]]; Em_s = [Em_tab[0]]
    Enp_s = [En_tab[1]]; Emp_s = [Em_tab[1]]
    psin = [En_tab[0].inv()]; psim = [Em_tab[0].inv()]
    an = [psin[0] * _C_P1_10]; am = [psim[0]]

    psin2 = [psin[0].sqr()]; psim2 = [psim[0].sqr()]
    dan = [Enp_s[0] * psin2[0] * _C_1_100]; dam = [Emp_s[0] * psim2[0] * _C_P1_10]
    dbn = [bn[0] * _C_M1_80]; dbm = [bm[0] * _C_M1_18]; dah = [ah[0] * _C_M1_20]
    bh2 = [bh[0].sqr()]; dbh = [wh[0] * bh2[0] * _C_P1_10]

    sm = [am[0] + bm[0]]; sn = [an[0] + bn[0]]; sh = [ah[0] + bh[0]]
    dsm = [dam[0] + dbm[0]]; dsn = [dan[0] + dbn[0]]; dsh = [dah[0] + dbh[0]]

    m2 = [m[0].sqr()]; m3 = [m2[0] * m[0]]
    m3h = [m3[0] * h[0]]; m2h = [m2[0] * h[0]]
    n2 = [n[0].sqr()]; n3 = [n2[0] * n[0]]; n4 = [n2[0].sqr()]
    uNa = [u[0] - _C_ENA]; uK = [u[0] - _C_EK]; uL = [u[0] - _C_EL]

    dz = [Z0]; P = [None]
    g_uu = []; g_um = []; g_un = []; g_uh = []
    dsm_m = []; dsn_n = []; dsh_h = []

    def conv(A, B, k):
        s = A[0] * B[k]
        for i in range(1, k + 1):
            s = s + A[i] * B[k - i]
        return s

    for k in range(p):
        fu_k = -(_C_120 * conv(m3h, uNa, k)) - (_C_36 * conv(n4, uK, k)) - (_C_GL * uL[k])
        if k == 0:
            fu_k = J + fu_k
        fm_k = am[k] - conv(sm, m, k)
        fn_k = an[k] - conv(sn, n, k)
        fh_k = ah[k] - conv(sh, h, k)

        guu_k = _C_120 * m3h[k] + _C_36 * n4[k]
        if k == 0:
            guu_k = guu_k + _C_GL
        g_uu.append(guu_k)
        g_um.append(_C_360 * conv(m2h, uNa, k))
        g_un.append(_C_144 * conv(n3, uK, k))
        g_uh.append(_C_120 * conv(m3, uNa, k))
        dfu_k = -(conv(g_uu, zu, k) + conv(g_um, zm, k) + conv(g_un, zn, k) + conv(g_uh, zh, k))

        dsm_m.append(dam[k] - conv(dsm, m, k))
        dsn_n.append(dan[k] - conv(dsn, n, k))
        dsh_h.append(dah[k] - conv(dsh, h, k))
        dfm_k = conv(dsm_m, zu, k) - conv(sm, zm, k)
        dfn_k = conv(dsn_n, zu, k) - conv(sn, zn, k)
        dfh_k = conv(dsh_h, zu, k) - conv(sh, zh, k)

        inv_kp1 = _INV_INT[k + 1]
        T_inv = T * inv_kp1
        u.append(T_inv * fu_k); m.append(T_inv * fm_k); n.append(T_inv * fn_k); h.append(T_inv * fh_k)
        zu.append(inv_kp1 * (fu_k + T * dfu_k))
        zm.append(inv_kp1 * (fm_k + T * dfm_k))
        zn.append(inv_kp1 * (fn_k + T * dfn_k))
        zh.append(inv_kp1 * (fh_k + T * dfh_k))

        if k + 1 == p:
            break

        kp = k + 1
        uNa.append(u[kp]); uK.append(u[kp]); uL.append(u[kp])
        m2.append(conv(m, m, kp)); m3.append(conv(m2, m, kp))
        m3h.append(conv(m3, h, kp)); m2h.append(conv(m2, h, kp))
        n2.append(conv(n, n, kp)); n3.append(conv(n2, n, kp)); n4.append(conv(n2, n2, kp))

        dz_kp = u[kp] * _C_M1_10
        dz.append(dz_kp)
        if kp == 1:
            P.append([Z0, dz_kp])
        else:
            P[1].append(dz_kp)
            for j in range(2, kp):
                Pj1 = P[j - 1]
                s = dz[1] * Pj1[kp - 1]
                for i in range(2, kp - j + 2):
                    s = s + dz[i] * Pj1[kp - i]
                P[j].append(s)
            P.append([Z0] * kp + [dz[1] * P[kp - 1][kp - 1]])

        en_kp = En_tab[1] * P[1][kp]; enp_kp = (En_tab[2] * 2.0) * P[1][kp]
        em_kp = Em_tab[1] * P[1][kp]; emp_kp = (Em_tab[2] * 2.0) * P[1][kp]
        for j in range(2, kp + 1):
            pjk = P[j][kp]
            en_kp = en_kp + En_tab[j] * pjk
            enp_kp = enp_kp + (En_tab[j + 1] * float(j + 1)) * pjk
            em_kp = em_kp + Em_tab[j] * pjk
            emp_kp = emp_kp + (Em_tab[j + 1] * float(j + 1)) * pjk
        En_s.append(en_kp); Enp_s.append(enp_kp)
        Em_s.append(em_kp); Emp_s.append(emp_kp)

        sn_rec = En_s[1] * psin[kp - 1]; sm_rec = Em_s[1] * psim[kp - 1]
        for j in range(2, kp + 1):
            sn_rec = sn_rec + En_s[j] * psin[kp - j]
            sm_rec = sm_rec + Em_s[j] * psim[kp - j]
        psin.append(-(psin[0] * sn_rec)); psim.append(-(psim[0] * sm_rec))
        an.append(psin[kp] * _C_P1_10); am.append(psim[kp])

        psin2.append(conv(psin, psin, kp)); psim2.append(conv(psim, psim, kp))
        dan.append(conv(Enp_s, psin2, kp) * _C_1_100)
        dam.append(conv(Emp_s, psim2, kp) * _C_P1_10)

        def exp_ode(E_arr, slope):
            s = u[1] * E_arr[kp - 1]
            for j in range(2, kp + 1):
                s = s + (u[j] * float(j)) * E_arr[kp - j]
            return slope * _INV_INT[kp] * s

        bn_kp = exp_ode(bn, _C_M1_80); bn.append(bn_kp); dbn.append(bn_kp * _C_M1_80)
        bm_kp = exp_ode(bm, _C_M1_18); bm.append(bm_kp); dbm.append(bm_kp * _C_M1_18)
        ah_kp = exp_ode(ah, _C_M1_20); ah.append(ah_kp); dah.append(ah_kp * _C_M1_20)
        wh_kp = exp_ode(wh, _C_M1_10); wh.append(wh_kp)
        s_bh = wh[1] * bh[kp - 1]
        for j in range(2, kp + 1):
            s_bh = s_bh + wh[j] * bh[kp - j]
        bh.append(-(bh[0] * s_bh))
        bh2.append(conv(bh, bh, kp))
        dbh.append(conv(wh, bh2, kp) * _C_P1_10)

        sm.append(am[kp] + bm[kp]); sn.append(an[kp] + bn[kp]); sh.append(ah[kp] + bh[kp])
        dsm.append(dam[kp] + dbm[kp]); dsn.append(dan[kp] + dbn[kp]); dsh.append(dah[kp] + dbh[kp])

    return (u, m, n, h, zu, zm, zn, zh)


def iv_validate_lagrange_8d(Y0_iv, T_iv, J_iv, h_arr, p):
    cs = iv_hh_taylor_8d(Y0_iv, T_iv, J_iv, p)
    h_iv = IV(np.zeros_like(h_arr), h_arr)
    hk = IV(np.ones_like(h_arr), np.ones_like(h_arr))
    tube = [cs[comp][0] for comp in range(8)]
    for k in range(1, p + 1):
        hk = hk * h_iv
        for comp in range(8):
            tube[comp] = tube[comp] + cs[comp][k] * hk
    hp1 = IV(h_arr, h_arr)
    for _ in range(p):
        hp1 = hp1 * IV(h_arr, h_arr)
    e = [np.maximum(1e-15, _up(1e-8 * (1.0 + tube[comp].abs_hi()))) for comp in range(8)]
    for _ in range(6):
        W = [IV(_dn(tube[comp].lo - e[comp]), _up(tube[comp].hi + e[comp])) for comp in range(8)]
        csW = iv_hh_taylor_8d(W, T_iv, J_iv, p + 1)
        rem = [csW[comp][p + 1] * hp1 for comp in range(8)]
        rem_abs = [rem[comp].abs_hi() for comp in range(8)]
        if all(np.all(rem_abs[comp] < e[comp]) for comp in range(8)):
            return W, rem_abs, cs
        e = [_up(4.0 * np.maximum(e[comp], rem_abs[comp])) for comp in range(8)]
    raise RuntimeError("Failed to validate 8D Lagrange rough enclosure W!")


def jet_hh_taylor_8d(Y0, T, J, p):
    S = Y0[0].shape
    Kch = Y0[0].d.shape[-1]
    Z0 = JetIV(IV(np.zeros(S), np.zeros(S)), IV(np.zeros(S + (Kch,)), np.zeros(S + (Kch,))))
    ONE = IV(np.ones(S), np.ones(S))
    u = [Y0[0]]; m = [Y0[1]]; n = [Y0[2]]; h = [Y0[3]]
    zu = [Y0[4]]; zm = [Y0[5]]; zn = [Y0[6]]; zh = [Y0[7]]

    En_tab = jet_E_derivs((_C_10 - u[0]) * _C_P1_10, p + 1)
    Em_tab = jet_E_derivs((_C_25 - u[0]) * _C_P1_10, p + 1)
    bn = [jet_exp(u[0] * _C_M1_80) * _C_1_8]
    bm = [jet_exp(u[0] * _C_M1_18) * 4.0]
    ah = [jet_exp(u[0] * _C_M1_20) * _C_7_100]
    wh = [jet_exp((_C_30 - u[0]) * _C_P1_10)]
    bh = [(ONE + wh[0]).inv()]

    En_s = [En_tab[0]]; Em_s = [Em_tab[0]]
    Enp_s = [En_tab[1]]; Emp_s = [Em_tab[1]]
    psin = [En_tab[0].inv()]; psim = [Em_tab[0].inv()]
    an = [psin[0] * _C_P1_10]; am = [psim[0]]

    psin2 = [psin[0].sqr()]; psim2 = [psim[0].sqr()]
    dan = [Enp_s[0] * psin2[0] * _C_1_100]; dam = [Emp_s[0] * psim2[0] * _C_P1_10]
    dbn = [bn[0] * _C_M1_80]; dbm = [bm[0] * _C_M1_18]; dah = [ah[0] * _C_M1_20]
    bh2 = [bh[0].sqr()]; dbh = [wh[0] * bh2[0] * _C_P1_10]

    sm = [am[0] + bm[0]]; sn = [an[0] + bn[0]]; sh = [ah[0] + bh[0]]
    dsm = [dam[0] + dbm[0]]; dsn = [dan[0] + dbn[0]]; dsh = [dah[0] + dbh[0]]

    m2 = [m[0].sqr()]; m3 = [m2[0] * m[0]]
    m3h = [m3[0] * h[0]]; m2h = [m2[0] * h[0]]
    n2 = [n[0].sqr()]; n3 = [n2[0] * n[0]]; n4 = [n2[0].sqr()]
    uNa = [u[0] - _C_ENA]; uK = [u[0] - _C_EK]; uL = [u[0] - _C_EL]

    dz = [Z0]; P = [None]
    g_uu = []; g_um = []; g_un = []; g_uh = []
    dsm_m = []; dsn_n = []; dsh_h = []

    def conv(A, B, k):
        s = A[0] * B[k]
        for i in range(1, k + 1):
            s = s + A[i] * B[k - i]
        return s

    for k in range(p):
        fu_k = -(_C_120 * conv(m3h, uNa, k)) - (_C_36 * conv(n4, uK, k)) - (_C_GL * uL[k])
        if k == 0:
            fu_k = J + fu_k
        fm_k = am[k] - conv(sm, m, k)
        fn_k = an[k] - conv(sn, n, k)
        fh_k = ah[k] - conv(sh, h, k)

        guu_k = _C_120 * m3h[k] + _C_36 * n4[k]
        if k == 0:
            guu_k = guu_k + _C_GL
        g_uu.append(guu_k)
        g_um.append(_C_360 * conv(m2h, uNa, k))
        g_un.append(_C_144 * conv(n3, uK, k))
        g_uh.append(_C_120 * conv(m3, uNa, k))
        dfu_k = -(conv(g_uu, zu, k) + conv(g_um, zm, k) + conv(g_un, zn, k) + conv(g_uh, zh, k))

        dsm_m.append(dam[k] - conv(dsm, m, k))
        dsn_n.append(dan[k] - conv(dsn, n, k))
        dsh_h.append(dah[k] - conv(dsh, h, k))
        dfm_k = conv(dsm_m, zu, k) - conv(sm, zm, k)
        dfn_k = conv(dsn_n, zu, k) - conv(sn, zn, k)
        dfh_k = conv(dsh_h, zu, k) - conv(sh, zh, k)

        inv_kp1 = _INV_INT[k + 1]
        T_inv = T * inv_kp1
        u.append(T_inv * fu_k); m.append(T_inv * fm_k); n.append(T_inv * fn_k); h.append(T_inv * fh_k)
        zu.append(inv_kp1 * (fu_k + T * dfu_k))
        zm.append(inv_kp1 * (fm_k + T * dfm_k))
        zn.append(inv_kp1 * (fn_k + T * dfn_k))
        zh.append(inv_kp1 * (fh_k + T * dfh_k))

        if k + 1 == p:
            break

        kp = k + 1
        uNa.append(u[kp]); uK.append(u[kp]); uL.append(u[kp])
        m2.append(conv(m, m, kp)); m3.append(conv(m2, m, kp))
        m3h.append(conv(m3, h, kp)); m2h.append(conv(m2, h, kp))
        n2.append(conv(n, n, kp)); n3.append(conv(n2, n, kp)); n4.append(conv(n2, n2, kp))

        dz_kp = u[kp] * _C_M1_10
        dz.append(dz_kp)
        if kp == 1:
            P.append([Z0, dz_kp])
        else:
            P[1].append(dz_kp)
            for j in range(2, kp):
                Pj1 = P[j - 1]
                s = dz[1] * Pj1[kp - 1]
                for i in range(2, kp - j + 2):
                    s = s + dz[i] * Pj1[kp - i]
                P[j].append(s)
            P.append([Z0] * kp + [dz[1] * P[kp - 1][kp - 1]])

        en_kp = En_tab[1] * P[1][kp]; enp_kp = (En_tab[2] * 2.0) * P[1][kp]
        em_kp = Em_tab[1] * P[1][kp]; emp_kp = (Em_tab[2] * 2.0) * P[1][kp]
        for j in range(2, kp + 1):
            pjk = P[j][kp]
            en_kp = en_kp + En_tab[j] * pjk
            enp_kp = enp_kp + (En_tab[j + 1] * float(j + 1)) * pjk
            em_kp = em_kp + Em_tab[j] * pjk
            emp_kp = emp_kp + (Em_tab[j + 1] * float(j + 1)) * pjk
        En_s.append(en_kp); Enp_s.append(enp_kp)
        Em_s.append(em_kp); Emp_s.append(emp_kp)

        sn_rec = En_s[1] * psin[kp - 1]; sm_rec = Em_s[1] * psim[kp - 1]
        for j in range(2, kp + 1):
            sn_rec = sn_rec + En_s[j] * psin[kp - j]
            sm_rec = sm_rec + Em_s[j] * psim[kp - j]
        psin.append(-(psin[0] * sn_rec)); psim.append(-(psim[0] * sm_rec))
        an.append(psin[kp] * _C_P1_10); am.append(psim[kp])

        psin2.append(conv(psin, psin, kp)); psim2.append(conv(psim, psim, kp))
        dan.append(conv(Enp_s, psin2, kp) * _C_1_100)
        dam.append(conv(Emp_s, psim2, kp) * _C_P1_10)

        def exp_ode(E_arr, slope):
            s = u[1] * E_arr[kp - 1]
            for j in range(2, kp + 1):
                s = s + (u[j] * float(j)) * E_arr[kp - j]
            return slope * _INV_INT[kp] * s

        bn_kp = exp_ode(bn, _C_M1_80); bn.append(bn_kp); dbn.append(bn_kp * _C_M1_80)
        bm_kp = exp_ode(bm, _C_M1_18); bm.append(bm_kp); dbm.append(bm_kp * _C_M1_18)
        ah_kp = exp_ode(ah, _C_M1_20); ah.append(ah_kp); dah.append(ah_kp * _C_M1_20)
        wh_kp = exp_ode(wh, _C_M1_10); wh.append(wh_kp)
        s_bh = wh[1] * bh[kp - 1]
        for j in range(2, kp + 1):
            s_bh = s_bh + wh[j] * bh[kp - j]
        bh.append(-(bh[0] * s_bh))
        bh2.append(conv(bh, bh, kp))
        dbh.append(conv(wh, bh2, kp) * _C_P1_10)

        sm.append(am[kp] + bm[kp]); sn.append(an[kp] + bn[kp]); sh.append(ah[kp] + bh[kp])
        dsm.append(dam[kp] + dbm[kp]); dsn.append(dan[kp] + dbn[kp]); dsh.append(dah[kp] + dbh[kp])

    return (u, m, n, h, zu, zm, zn, zh)


def iv_hh_taylor_4d(Y0, J_iv, p):
    N = Y0[0].shape
    Z0 = IV(np.zeros(N), np.zeros(N))
    ONE = IV(np.ones(N), np.ones(N))
    u = [Y0[0]]; m = [Y0[1]]; n = [Y0[2]]; h = [Y0[3]]

    En_tab = iv_E_derivs((_C_10 - u[0]) * _C_P1_10, p + 1)
    Em_tab = iv_E_derivs((_C_25 - u[0]) * _C_P1_10, p + 1)
    bn = [iv_exp(u[0] * _C_M1_80) * _C_1_8]
    bm = [iv_exp(u[0] * _C_M1_18) * 4.0]
    ah = [iv_exp(u[0] * _C_M1_20) * _C_7_100]
    wh = [iv_exp((_C_30 - u[0]) * _C_P1_10)]
    bh = [(ONE + wh[0]).inv()]

    En_s = [En_tab[0]]; Em_s = [Em_tab[0]]
    psin = [En_tab[0].inv()]; psim = [Em_tab[0].inv()]
    an = [psin[0] * _C_P1_10]; am = [psim[0]]
    sm = [am[0] + bm[0]]; sn = [an[0] + bn[0]]; sh = [ah[0] + bh[0]]

    m2 = [m[0].sqr()]; m3 = [m2[0] * m[0]]; m3h = [m3[0] * h[0]]
    n2 = [n[0].sqr()]; n4 = [n2[0].sqr()]
    uNa = [u[0] - _C_ENA]; uK = [u[0] - _C_EK]; uL = [u[0] - _C_EL]
    dz = [Z0]; P = [None]

    def conv(A, B, k):
        s = A[0] * B[k]
        for i in range(1, k + 1):
            s = s + A[i] * B[k - i]
        return s

    for k in range(p):
        fu_k = -(_C_120 * conv(m3h, uNa, k)) - (_C_36 * conv(n4, uK, k)) - (_C_GL * uL[k])
        if k == 0:
            fu_k = J_iv + fu_k
        fm_k = am[k] - conv(sm, m, k)
        fn_k = an[k] - conv(sn, n, k)
        fh_k = ah[k] - conv(sh, h, k)
        inv_kp1 = _INV_INT[k + 1]
        u.append(fu_k * inv_kp1); m.append(fm_k * inv_kp1)
        n.append(fn_k * inv_kp1); h.append(fh_k * inv_kp1)
        if k + 1 == p:
            break
        kp = k + 1
        uNa.append(u[kp]); uK.append(u[kp]); uL.append(u[kp])
        m2.append(conv(m, m, kp)); m3.append(conv(m2, m, kp)); m3h.append(conv(m3, h, kp))
        n2.append(conv(n, n, kp)); n4.append(conv(n2, n2, kp))
        dz_kp = u[kp] * _C_M1_10
        dz.append(dz_kp)
        if kp == 1:
            P.append([Z0, dz_kp])
        else:
            P[1].append(dz_kp)
            for j in range(2, kp):
                Pj1 = P[j - 1]
                s = dz[1] * Pj1[kp - 1]
                for i in range(2, kp - j + 2):
                    s = s + dz[i] * Pj1[kp - i]
                P[j].append(s)
            P.append([Z0] * kp + [dz[1] * P[kp - 1][kp - 1]])
        en_kp = En_tab[1] * P[1][kp]; em_kp = Em_tab[1] * P[1][kp]
        for j in range(2, kp + 1):
            pjk = P[j][kp]
            en_kp = en_kp + En_tab[j] * pjk
            em_kp = em_kp + Em_tab[j] * pjk
        En_s.append(en_kp); Em_s.append(em_kp)
        sn_rec = En_s[1] * psin[kp - 1]; sm_rec = Em_s[1] * psim[kp - 1]
        for j in range(2, kp + 1):
            sn_rec = sn_rec + En_s[j] * psin[kp - j]
            sm_rec = sm_rec + Em_s[j] * psim[kp - j]
        psin.append(-(psin[0] * sn_rec)); psim.append(-(psim[0] * sm_rec))
        an.append(psin[kp] * _C_P1_10); am.append(psim[kp])

        def exp_ode(E_arr, slope):
            s = u[1] * E_arr[kp - 1]
            for j in range(2, kp + 1):
                s = s + (u[j] * float(j)) * E_arr[kp - j]
            return slope * _INV_INT[kp] * s

        bn.append(exp_ode(bn, _C_M1_80))
        bm.append(exp_ode(bm, _C_M1_18))
        ah.append(exp_ode(ah, _C_M1_20))
        wh.append(exp_ode(wh, _C_M1_10))
        s_bh = wh[1] * bh[kp - 1]
        for j in range(2, kp + 1):
            s_bh = s_bh + wh[j] * bh[kp - j]
        bh.append(-(bh[0] * s_bh))
        sm.append(am[kp] + bm[kp]); sn.append(an[kp] + bn[kp]); sh.append(ah[kp] + bh[kp])
    return [u, m, n, h]


def jet_hh_taylor_4d(Y0_jet, T_jet, J_jet, p):
    M = Y0_jet[0].v.shape[0]
    Kch = Y0_jet[0].d.shape[1]
    Z0 = jet_const(IV(np.zeros(M), np.zeros(M)), Kch)
    ONE = jet_const(IV(np.ones(M), np.ones(M)), Kch)
    u = [Y0_jet[0]]; m = [Y0_jet[1]]; n = [Y0_jet[2]]; h = [Y0_jet[3]]

    En_tab = jet_E_derivs((_C_10 - u[0]) * _C_P1_10, p + 1)
    Em_tab = jet_E_derivs((_C_25 - u[0]) * _C_P1_10, p + 1)
    bn = [jet_exp(u[0] * _C_M1_80) * _C_1_8]
    bm = [jet_exp(u[0] * _C_M1_18) * 4.0]
    ah = [jet_exp(u[0] * _C_M1_20) * _C_7_100]
    wh = [jet_exp((_C_30 - u[0]) * _C_P1_10)]
    bh = [(ONE + wh[0]).inv()]

    En_s = [En_tab[0]]; Em_s = [Em_tab[0]]
    psin = [En_tab[0].inv()]; psim = [Em_tab[0].inv()]
    an = [psin[0] * _C_P1_10]; am = [psim[0]]
    sm = [am[0] + bm[0]]; sn = [an[0] + bn[0]]; sh = [ah[0] + bh[0]]

    m2 = [m[0].sqr()]; m3 = [m2[0] * m[0]]; m3h = [m3[0] * h[0]]
    n2 = [n[0].sqr()]; n4 = [n2[0].sqr()]
    uNa = [u[0] - _C_ENA]; uK = [u[0] - _C_EK]; uL = [u[0] - _C_EL]
    dz = [Z0]; P = [None]

    def conv(A, B, k):
        s = A[0] * B[k]
        for i in range(1, k + 1):
            s = s + A[i] * B[k - i]
        return s

    for k in range(p):
        fu_k = -(_C_120 * conv(m3h, uNa, k)) - (_C_36 * conv(n4, uK, k)) - (_C_GL * uL[k])
        if k == 0:
            fu_k = J_jet + fu_k
        fm_k = am[k] - conv(sm, m, k)
        fn_k = an[k] - conv(sn, n, k)
        fh_k = ah[k] - conv(sh, h, k)
        T_inv = T_jet * _INV_INT[k + 1]
        u.append(T_inv * fu_k); m.append(T_inv * fm_k)
        n.append(T_inv * fn_k); h.append(T_inv * fh_k)
        if k + 1 == p:
            break
        kp = k + 1
        uNa.append(u[kp]); uK.append(u[kp]); uL.append(u[kp])
        m2.append(conv(m, m, kp)); m3.append(conv(m2, m, kp)); m3h.append(conv(m3, h, kp))
        n2.append(conv(n, n, kp)); n4.append(conv(n2, n2, kp))
        dz_kp = u[kp] * _C_M1_10
        dz.append(dz_kp)
        if kp == 1:
            P.append([Z0, dz_kp])
        else:
            P[1].append(dz_kp)
            for j in range(2, kp):
                Pj1 = P[j - 1]
                s = dz[1] * Pj1[kp - 1]
                for i in range(2, kp - j + 2):
                    s = s + dz[i] * Pj1[kp - i]
                P[j].append(s)
            P.append([Z0] * kp + [dz[1] * P[kp - 1][kp - 1]])
        en_kp = En_tab[1] * P[1][kp]; em_kp = Em_tab[1] * P[1][kp]
        for j in range(2, kp + 1):
            pjk = P[j][kp]
            en_kp = en_kp + En_tab[j] * pjk
            em_kp = em_kp + Em_tab[j] * pjk
        En_s.append(en_kp); Em_s.append(em_kp)
        sn_rec = En_s[1] * psin[kp - 1]; sm_rec = Em_s[1] * psim[kp - 1]
        for j in range(2, kp + 1):
            sn_rec = sn_rec + En_s[j] * psin[kp - j]
            sm_rec = sm_rec + Em_s[j] * psim[kp - j]
        psin.append(-(psin[0] * sn_rec)); psim.append(-(psim[0] * sm_rec))
        an.append(psin[kp] * _C_P1_10); am.append(psim[kp])

        def exp_ode(E_arr, slope):
            s = u[1] * E_arr[kp - 1]
            for j in range(2, kp + 1):
                s = s + (u[j] * float(j)) * E_arr[kp - j]
            return slope * _INV_INT[kp] * s

        bn.append(exp_ode(bn, _C_M1_80))
        bm.append(exp_ode(bm, _C_M1_18))
        ah.append(exp_ode(ah, _C_M1_20))
        wh.append(exp_ode(wh, _C_M1_10))
        s_bh = wh[1] * bh[kp - 1]
        for j in range(2, kp + 1):
            s_bh = s_bh + wh[j] * bh[kp - j]
        bh.append(-(bh[0] * s_bh))
        sm.append(am[kp] + bm[kp]); sn.append(an[kp] + bn[kp]); sh.append(ah[kp] + bh[kp])
    return (u, m, n, h)


def iv_validate_lagrange_4d_scaled(Y0_iv, T_iv, J_iv, h_arr, p):
    N = len(h_arr)
    dt_iv = T_iv * IV(h_arr, h_arr)
    dt0_iv = T_iv * IV(np.zeros(N), h_arr)
    cs = iv_hh_taylor_4d(Y0_iv, J_iv, p)
    tube = [cs[r][0] for r in range(4)]
    dk = IV(np.ones(N), np.ones(N))
    for k in range(1, p + 1):
        dk = dk * dt0_iv
        for r in range(4):
            tube[r] = tube[r] + cs[r][k] * dk
    dp1 = dt_iv
    for _ in range(p):
        dp1 = dp1 * dt_iv
    e = [np.maximum(1e-13, _up(1e-4 * (1.0 + tube[r].abs_hi()))) for r in range(4)]
    for _ in range(6):
        W = [IV(_dn(tube[r].lo - e[r]), _up(tube[r].hi + e[r])) for r in range(4)]
        csW = iv_hh_taylor_4d(W, J_iv, p + 1)
        rem = [csW[r][p + 1] * dp1 for r in range(4)]
        ra = [rem[r].abs_hi() for r in range(4)]
        if all(np.all(ra[r] < e[r]) for r in range(4)):
            return W, ra, cs
        e = [_up(4.0 * np.maximum(e[r], ra[r])) for r in range(4)]
    raise RuntimeError("Failed to validate 4D Lagrange rough enclosure W!")


# ==============================================================================
# 5. Pillar 1: 50+ Digit Certified Fold of Cycles (J_LPC, T_LPC)
# ==============================================================================
def _unpack_fold_ball(K, x_b):
    Ys = [[K.from_int(U_SEC_FOLD), x_b[0], x_b[1], x_b[2],
           K.from_int(0), x_b[3], x_b[4], x_b[5]]]
    idx = 6
    for _ in range(1, M_FOLD):
        Ys.append(list(x_b[idx:idx + 8]))
        idx += 8
    return Ys, x_b[-2], x_b[-1]


def _eval_DH_B64_fold(x_c_f64, pad=1e-13, p_jac=10, nsub_jac=16):
    Y_lo = np.empty((M_FOLD, 8)); Y_hi = np.empty((M_FOLD, 8))
    Y_lo[0] = [U_SEC_FOLD, _dn(x_c_f64[0] - pad), _dn(x_c_f64[1] - pad), _dn(x_c_f64[2] - pad),
               0.0, _dn(x_c_f64[3] - pad), _dn(x_c_f64[4] - pad), _dn(x_c_f64[5] - pad)]
    Y_hi[0] = [U_SEC_FOLD, _up(x_c_f64[0] + pad), _up(x_c_f64[1] + pad), _up(x_c_f64[2] + pad),
               0.0, _up(x_c_f64[3] + pad), _up(x_c_f64[4] + pad), _up(x_c_f64[5] + pad)]
    idx = 6
    for j in range(1, M_FOLD):
        Y_lo[j] = _dn(x_c_f64[idx:idx + 8] - pad)
        Y_hi[j] = _up(x_c_f64[idx:idx + 8] + pad)
        idx += 8
    T_v = IV(np.full(M_FOLD, _dn(x_c_f64[-2] - pad)), np.full(M_FOLD, _up(x_c_f64[-2] + pad)))
    J_v = IV(np.full(M_FOLD, _dn(x_c_f64[-1] - pad)), np.full(M_FOLD, _up(x_c_f64[-1] + pad)))
    d_T = np.zeros((M_FOLD, 10)); d_T[:, 8] = 1.0
    d_J = np.zeros((M_FOLD, 10)); d_J[:, 9] = 1.0
    T_jet = JetIV(T_v, IV(d_T, d_T))
    J_jet = JetIV(J_v, IV(d_J, d_J))

    cur = []
    for comp in range(8):
        dc = np.zeros((M_FOLD, 10)); dc[:, comp] = 1.0
        cur.append(JetIV(IV(Y_lo[:, comp], Y_hi[:, comp]), IV(dc, dc)))

    h_arr = np.array([DS_NUM_FOLD[j] / (256.0 * nsub_jac) for j in range(M_FOLD)], dtype=np.float64)
    h_iv = IV(h_arr, h_arr)
    h0_iv = IV(np.zeros(M_FOLD), h_arr)
    hp1 = h_iv
    for _ in range(p_jac):
        hp1 = hp1 * h_iv
    hp1_2 = IV(hp1.lo[:, None], hp1.hi[:, None])

    tubes_b64 = [[] for _ in range(M_FOLD)]
    for step in range(nsub_jac):
        cs = jet_hh_taylor_8d(cur, T_jet, J_jet, p_jac)
        tube_v = [cs[c][0].v for c in range(8)]
        tube_d = [cs[c][0].d for c in range(8)]
        hk = IV(np.ones(M_FOLD), np.ones(M_FOLD))
        for k in range(1, p_jac + 1):
            hk = hk * h0_iv
            hk2 = IV(hk.lo[:, None], hk.hi[:, None])
            for c in range(8):
                tube_v[c] = tube_v[c] + cs[c][k].v * hk
                tube_d[c] = tube_d[c] + cs[c][k].d * hk2
        ev = [np.maximum(1e-12, _up(1e-4 * (1.0 + tube_v[c].abs_hi()))) for c in range(8)]
        ed = [np.maximum(1e-10, _up(1e-3 * (1.0 + tube_d[c].abs_hi()))) for c in range(8)]
        rem_v = rem_d = None
        for _ in range(6):
            W = [JetIV(IV(_dn(tube_v[c].lo - ev[c]), _up(tube_v[c].hi + ev[c])),
                       IV(_dn(tube_d[c].lo - ed[c]), _up(tube_d[c].hi + ed[c]))) for c in range(8)]
            csW = jet_hh_taylor_8d(W, T_jet, J_jet, p_jac + 1)
            rv = [csW[c][p_jac + 1].v * hp1 for c in range(8)]
            rd = [csW[c][p_jac + 1].d * hp1_2 for c in range(8)]
            if (all(np.all(rv[c].abs_hi() < ev[c]) for c in range(8)) and
                    all(np.all(rd[c].abs_hi() < ed[c]) for c in range(8))):
                rem_v = rv; rem_d = rd
                for j in range(M_FOLD):
                    tubes_b64[j].append((float(W[0].v.lo[j]), float(W[0].v.hi[j]),
                                         float(csW[0][1].v.lo[j]), float(csW[0][1].v.hi[j])))
                break
            ev = [_up(4.0 * np.maximum(ev[c], rv[c].abs_hi())) for c in range(8)]
            ed = [_up(4.0 * np.maximum(ed[c], rd[c].abs_hi())) for c in range(8)]
        assert rem_v is not None, f"Failed JetIV rough enclosure at substep {step}"
        cur = [JetIV(jet_eval_poly(cs[c], h_iv).v + rem_v[c],
                     jet_eval_poly(cs[c], h_iv).d + rem_d[c]) for c in range(8)]

    N = 8 * M_FOLD
    DH_lo = np.zeros((N, N), dtype=np.float64)
    DH_hi = np.zeros((N, N), dtype=np.float64)

    def col_indices(j):
        if j == 0:
            return [None, 0, 1, 2, None, 3, 4, 5]
        base = 6 + 8 * (j - 1)
        return list(range(base, base + 8))

    for j in range(M_FOLD):
        r0 = 8 * j
        cols = col_indices(j)
        for row_c in range(8):
            for src_c, col in enumerate(cols):
                if col is not None:
                    DH_lo[r0 + row_c, col] = cur[row_c].d.lo[j, src_c]
                    DH_hi[r0 + row_c, col] = cur[row_c].d.hi[j, src_c]
            DH_lo[r0 + row_c, N - 2] = cur[row_c].d.lo[j, 8]
            DH_hi[r0 + row_c, N - 2] = cur[row_c].d.hi[j, 8]
            DH_lo[r0 + row_c, N - 1] = cur[row_c].d.lo[j, 9]
            DH_hi[r0 + row_c, N - 1] = cur[row_c].d.hi[j, 9]
        cols_nxt = col_indices((j + 1) % M_FOLD)
        for row_c, col in enumerate(cols_nxt):
            if col is not None:
                DH_lo[r0 + row_c, col] = _dn(DH_lo[r0 + row_c, col] - 1.0)
                DH_hi[r0 + row_c, col] = _up(DH_hi[r0 + row_c, col] - 1.0)
    return DH_lo, DH_hi, cur, [t for j in range(M_FOLD) for t in tubes_b64[j]]


def _eval_H_ball_fold(K, C, x_b):
    Ys, Tb, Jb = _unpack_fold_ball(K, x_b)
    T_iv = IV(*K.to_f64_bounds(Tb))
    J_iv = IV(*K.to_f64_bounds(Jb))
    cur_balls = [list(Ys[j]) for j in range(M_FOLD)]
    max_rem = 0.0
    for nsub_grp in sorted(set(NSUB_FOLD)):
        pidx = [j for j in range(M_FOLD) if NSUB_FOLD[j] == nsub_grp]
        h_arr = np.array([DS_NUM_FOLD[j] / (256.0 * nsub_grp) for j in pidx], dtype=np.float64)
        hs_balls = [K.from_rat(DS_NUM_FOLD[j], 256 * nsub_grp) for j in pidx]
        for _ in range(nsub_grp):
            Y0_iv = []
            for comp in range(8):
                bnds = [K.to_f64_bounds(cur_balls[j][comp]) for j in pidx]
                Y0_iv.append(IV([b[0] for b in bnds], [b[1] for b in bnds]))
            _, rem_abs, _ = iv_validate_lagrange_8d(Y0_iv, T_iv, J_iv, h_arr, P_BALL_FOLD)
            max_rem = max(max_rem, float(max(np.max(r) for r in rem_abs)))
            for li, j in enumerate(pidx):
                cs = hh_taylor_8d_ball(K, C, cur_balls[j], Tb, Jb, P_BALL_FOLD)
                nxt = eval_taylor_at_h_ball(K, cs, hs_balls[li])
                for comp in range(8):
                    rn, rd = float(rem_abs[comp][li]).as_integer_ratio()
                    r_int = ((rn << K.P) + rd - 1) // rd + 1
                    nxt[comp] = (nxt[comp][0], nxt[comp][1] + r_int)
                cur_balls[j] = nxt
    H_balls = []
    for j in range(M_FOLD):
        nxt_target = Ys[(j + 1) % M_FOLD]
        for comp in range(8):
            H_balls.append(K.sub(cur_balls[j][comp], nxt_target[comp]))
    return H_balls, max_rem


def _exact_Y0_ball(K, A64, H_balls, S_vec):
    N = len(H_balls)
    hc = [b[0] for b in H_balls]
    hr = [b[1] for b in H_balls]
    Q_ACC = 120
    shift_tot = K.P + Q_ACC
    Y0_max = 0.0
    for i in range(N):
        c_sum = 0
        r_sum = 0
        row = A64[i]
        for j in range(N):
            v = float(row[j])
            if v == 0.0:
                continue
            mf, e = math.frexp(v)
            mi = int(mf * (1 << 53))
            sh = (e - 53) + Q_ACC
            if sh >= 0:
                ai = mi << sh
                c_sum += ai * hc[j]
                r_sum += abs(ai) * hr[j]
            else:
                r_sum += abs(hc[j]) + hr[j]
        ub_int = abs(c_sum) + r_sum
        ub_f = 0.0 if ub_int == 0 else _up(_int_to_f64_up(ub_int, shift_tot))
        Y0_max = max(Y0_max, float(_up(ub_f / S_vec[i])))
    return Y0_max


def _certify_fold_curvature_and_floquet(DH_lo, DH_hi, panel_jets, x_f64):
    N = 8 * M_FOLD
    M4 = 4 * M_FOLD
    g_rows = [8 * j + c for j in range(M_FOLD) for c in range(4)]
    z_rows = [8 * j + 4 + c for j in range(M_FOLD) for c in range(4)]
    w_cols = [0, 1, 2] + [6 + 8 * (j - 1) + c for j in range(1, M_FOLD) for c in range(4)]
    zw_cols = [3, 4, 5] + [6 + 8 * (j - 1) + 4 + c for j in range(1, M_FOLD) for c in range(4)]
    T_col = N - 2
    J_col = N - 1

    k_cols = w_cols + [J_col]
    K_lo = DH_lo[np.ix_(g_rows, k_cols)]
    K_hi = DH_hi[np.ix_(g_rows, k_cols)]
    K_mid = 0.5 * (K_lo + K_hi)
    K_rad = _up(0.5 * _up(K_hi - K_lo))

    Hzw_lo = DH_lo[np.ix_(z_rows, w_cols)]
    Hzw_hi = DH_hi[np.ix_(z_rows, w_cols)]
    HzT_lo = DH_lo[z_rows, T_col]
    HzT_hi = DH_hi[z_rows, T_col]
    dw_lo = _dn(x_f64[zw_cols] - 1e-13)
    dw_hi = _up(x_f64[zw_cols] + 1e-13)

    eps = np.finfo(np.float64).eps
    r_lo = np.zeros(M4); r_hi = np.zeros(M4)
    for i in range(M4):
        p1 = Hzw_lo[i] * dw_lo; p2 = Hzw_lo[i] * dw_hi
        p3 = Hzw_hi[i] * dw_lo; p4 = Hzw_hi[i] * dw_hi
        lo_t = np.minimum(np.minimum(p1, p2), np.minimum(p3, p4))
        hi_t = np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))
        s_lo = float(np.sum(lo_t)); s_hi = float(np.sum(hi_t))
        mag = float(np.sum(np.maximum(np.abs(lo_t), np.abs(hi_t))))
        err = _up(M4 * eps * mag)
        r_lo[i] = _dn(-_up(_up(s_hi + err) + HzT_hi[i]))
        r_hi[i] = _up(-_dn(_dn(s_lo - err) + HzT_lo[i]))

    R = np.linalg.inv(K_mid)
    _assert_finite(R, "R_curv")
    gamma = _up((M4 * eps) / _dn(1.0 - M4 * eps))
    absR = np.abs(R)
    E_K = _up(np.abs(np.eye(M4) - R @ K_mid) + _up(_up(gamma * (absR @ np.abs(K_mid))) + _up((1.0 + gamma) * (absR @ K_rad))))
    _assert_finite(E_K, "E_K")
    q = float(np.max(np.sum(E_K, axis=1)))
    assert q < 1.0, f"Curvature system not contracting: q={q}"
    r_mid = 0.5 * (r_lo + r_hi)
    r_rad = _up(0.5 * _up(r_hi - r_lo))
    sol0 = R @ r_mid
    Ksol_mid = K_mid @ sol0
    Ksol_rad = _up(_up(gamma * (np.abs(K_mid) @ np.abs(sol0))) + _up((1.0 + gamma) * (K_rad @ np.abs(sol0))))
    res_mid = r_mid - Ksol_mid
    res_rad = _up(_up(r_rad + Ksol_rad) + _up(eps * (np.abs(r_mid) + np.abs(Ksol_mid))))
    Rres_mid = R @ res_mid
    Rres_rad = _up(_up(gamma * (absR @ np.abs(res_mid))) + _up((1.0 + gamma) * (absR @ res_rad)))
    delta_ub = float(_up(np.max(_up(np.abs(Rres_mid) + Rres_rad)) / _dn(1.0 - q)))
    err_Jdd = float(_up(Rres_rad[-1] + _up(float(np.sum(E_K[-1])) * delta_ub)))
    Jdd_mid = float(sol0[-1] + Rres_mid[-1])
    Jdd_lo = float(_dn(Jdd_mid - err_Jdd))
    Jdd_hi = float(_up(Jdd_mid + err_Jdd))
    assert Jdd_lo > 0.0, f"J''(T*) not strictly positive: [{Jdd_lo}, {Jdd_hi}]"

    # Validated Lohner QR transverse Poincare map DP (3x3) & Jury criterion
    Q_cur = np.eye(4, dtype=np.float64)
    R_iv = [[IV(1.0 if r == c + 1 else 0.0) for c in range(3)] for r in range(4)]
    for j in range(M_FOLD):
        Mj = [[IV(np.array([panel_jets[r].d.lo[j, c]]), np.array([panel_jets[r].d.hi[j, c]])) for c in range(4)] for r in range(4)]
        Q_iv = [[IV(np.array([Q_cur[r, c]])) for c in range(4)] for r in range(4)]
        MQ = iv_mat_mul_mat(Mj, Q_iv)
        MR_mid = np.zeros((4, 3))
        for r in range(4):
            for c in range(3):
                s = MQ[r][0] * R_iv[0][c]
                for k in range(1, 4):
                    s = s + MQ[r][k] * R_iv[k][c]
                MR_mid[r, c] = s.mid()[0]
        Q_next, _ = np.linalg.qr(MR_mid, mode="complete")
        Q_next_inv = iv_inv_near_orth(Q_next[None, :, :])
        B = iv_mat_mul_mat(Q_next_inv, MQ)
        R_next = [[None] * 3 for _ in range(4)]
        for r in range(4):
            for c in range(3):
                s = B[r][0] * R_iv[0][c]
                for k in range(1, 4):
                    s = s + B[r][k] * R_iv[k][c]
                R_next[r][c] = s
        Q_cur = Q_next
        R_iv = R_next

    Q_end_iv = [[IV(np.array([Q_cur[r, c]])) for c in range(4)] for r in range(4)]
    V_end = [[None] * 3 for _ in range(4)]
    for r in range(4):
        for c in range(3):
            s = Q_end_iv[r][0] * R_iv[0][c]
            for k in range(1, 4):
                s = s + Q_end_iv[r][k] * R_iv[k][c]
            V_end[r][c] = s

    Y0_b64 = [
        IV(np.array([float(U_SEC_FOLD)])),
        IV(np.array([_dn(x_f64[0] - 1e-13)]), np.array([_up(x_f64[0] + 1e-13)])),
        IV(np.array([_dn(x_f64[1] - 1e-13)]), np.array([_up(x_f64[1] + 1e-13)])),
        IV(np.array([_dn(x_f64[2] - 1e-13)]), np.array([_up(x_f64[2] + 1e-13)])),
        IV(np.array([0.0])), IV(np.array([0.0])), IV(np.array([0.0])), IV(np.array([0.0])),
    ]
    J_b64 = IV(np.array([_dn(x_f64[-1] - 1e-13)]), np.array([_up(x_f64[-1] + 1e-13)]))
    cs_f0 = iv_hh_taylor_8d(Y0_b64, IV(np.array([1.0])), J_b64, 1)
    f0 = [cs_f0[k][1] for k in range(4)]
    assert f0[0].lo[0] > 100.0, f"f_u(y0) not strongly positive: {f0[0].lo[0]}"

    DP = [[V_end[r + 1][c] - (f0[r + 1] / f0[0]) * V_end[0][c] for c in range(3)] for r in range(3)]
    tr_DP = DP[0][0] + DP[1][1] + DP[2][2]
    s_jury = tr_DP - IV(1.0)
    det_DP = (
        DP[0][0] * (DP[1][1] * DP[2][2] - DP[1][2] * DP[2][1])
        - DP[0][1] * (DP[1][0] * DP[2][2] - DP[1][2] * DP[2][0])
        + DP[0][2] * (DP[1][0] * DP[2][1] - DP[1][1] * DP[2][0])
    )
    p_abs = float(det_DP.abs_hi()[0])
    s_abs = float(s_jury.abs_hi()[0])
    jury_margin = float(_dn(1.0 + det_DP.lo[0]) - s_abs)
    assert p_abs < 1.0 and jury_margin > 0.0, f"Jury stability failed: p_abs={p_abs}, margin={jury_margin}"
    return (Jdd_lo, Jdd_hi, q), (float(s_jury.lo[0]), float(s_jury.hi[0]), float(det_DP.lo[0]), float(det_DP.hi[0]), jury_margin)


def certify_pillar1_fold(K, fold_c_ints):
    t_all = time.time()
    C_ball = _BallHHConst(K, p_max=P_BALL_FOLD + 2)
    x_b = [(c, 0) for c in fold_c_ints]
    x_f64 = np.array([K.to_f64_mid(b) for b in x_b], dtype=np.float64)

    DH_lo, DH_hi, panel_jets, tubes_b64 = _eval_DH_B64_fold(x_f64, pad=1e-13, p_jac=10, nsub_jac=16)
    DH_mid = 0.5 * (DH_lo + DH_hi)
    A64 = np.linalg.inv(DH_mid)
    _assert_finite(A64, "A64_fold")

    N = len(x_f64)
    S_nat = np.ones(N, dtype=np.float64)
    for j in range(1, M_FOLD):
        base = 6 + 8 * (j - 1)
        S_nat[base] = 100.0; S_nat[base + 4] = 100.0
    S_nat[-2] = 10.0

    M_rad = _up(0.5 * _up(DH_hi - DH_lo))
    eps = np.finfo(np.float64).eps
    gamma = _up((N * eps) / _dn(1.0 - N * eps))
    absA = np.abs(A64)
    E_ub = _up(np.abs(np.eye(N) - A64 @ DH_mid) + _up(_up(gamma * (absA @ np.abs(DH_mid))) + _up((1.0 + gamma) * (absA @ M_rad))))
    _assert_finite(E_ub, "E_ub_fold")
    Z = float(np.max(_up((E_ub @ S_nat) / S_nat)))
    assert Z < 0.1, f"Pillar 1 Krawczyk Z={Z} too large"

    H_b, max_rem = _eval_H_ball_fold(K, C_ball, x_b)
    Y0 = _exact_Y0_ball(K, A64, H_b, S_nat)
    r_w = float(_up(Y0 / _dn(1.0 - Z)))
    max_x_rad = float(_up(r_w * float(np.max(S_nat))))
    assert max_x_rad < 1e-13, f"Krawczyk ball exceeds B_64: {max_x_rad}"

    def add_f64_rad(b, rad_f):
        rn, rd = float(rad_f).as_integer_ratio()
        r_int = ((rn << K.P) + rd - 1) // rd + 1
        return (b[0], b[1] + r_int)

    J_cert = add_f64_rad(x_b[-1], _up(S_nat[-1] * r_w))
    T_cert = add_f64_rad(x_b[-2], _up(S_nat[-2] * r_w))
    curv, floq = _certify_fold_curvature_and_floquet(DH_lo, DH_hi, panel_jets, x_f64)

    # Zero-gap unique upward u = 40 mV crossing audit over all validated B_64 tubes
    ph = 0
    for idx_t, (ulo, uhi, dulo, duhi) in enumerate(tubes_b64):
        touches = (ulo <= U_SEC_FOLD <= uhi)
        if ph == 0:
            if touches:
                assert dulo > 0.0, f"Initial B64 tube {idx_t} du/ds not > 0"
            if ulo > U_SEC_FOLD:
                ph = 1
        elif ph == 1:
            if touches:
                assert duhi < 0.0, f"Downward B64 tube {idx_t} du/ds not < 0"
            if uhi < U_SEC_FOLD:
                ph = 2
        elif ph == 2:
            if touches:
                assert dulo > 0.0, f"Final upward B64 tube {idx_t} du/ds not > 0"
                ph = 3
        elif ph == 3:
            assert touches and dulo > 0.0, f"Unexpected state after final upward approach at {idx_t}"
    assert ph == 3, f"Crossing audit incomplete: phase={ph}"

    return {
        "J_cert": J_cert,
        "T_cert": T_cert,
        "Z": Z,
        "Y0": Y0,
        "r_w": r_w,
        "max_rem": max_rem,
        "curv": curv,
        "floq": floq,
        "n_tubes": len(tubes_b64),
        "time": time.time() - t_all,
    }


# ==============================================================================
# 6. Pillar 2: Both Hopf Bifurcations (J_H1, J_H2) + Kuznetsov ell_1 + Transversality
# ==============================================================================
def hh_rates_jet(K, u_ball, d=3):
    def ps_inv(p):
        q = [K.inv(p[0])]
        for k in range(1, d + 1):
            s = K.from_int(0)
            for j in range(1, k + 1):
                s = K.add(s, K.mul(p[j], q[k - j]))
            q.append(K.neg(K.mul(q[0], s)))
        return q

    def ps_exp_affine(z0, slope_rat):
        e0 = K.exp(z0)
        sl = K.from_rat(*slope_rat)
        res = [e0]
        p = K.from_int(1)
        fact = 1
        for k in range(1, d + 1):
            p = K.mul(p, sl)
            fact *= k
            res.append(K.mul(e0, K.mul(p, K.from_rat(1, fact))))
        return res

    zn = K.mul(K.sub(K.from_int(10), u_ball), K.from_rat(1, 10))
    En = K.E_derivs(zn, d)
    En_du = [K.mul(En[k], K.from_rat((-1) ** k, 10 ** k)) for k in range(d + 1)]
    psi_n = ps_inv(En_du)
    an = [K.mul(psi_n[k], K.from_rat(1, 10)) for k in range(d + 1)]

    ebn = ps_exp_affine(K.mul(u_ball, K.from_rat(-1, 80)), (-1, 80))
    bn = [K.mul(ebn[k], K.from_rat(1, 8)) for k in range(d + 1)]

    zm = K.mul(K.sub(K.from_int(25), u_ball), K.from_rat(1, 10))
    Em = K.E_derivs(zm, d)
    Em_du = [K.mul(Em[k], K.from_rat((-1) ** k, 10 ** k)) for k in range(d + 1)]
    am = ps_inv(Em_du)

    ebm = ps_exp_affine(K.mul(u_ball, K.from_rat(-1, 18)), (-1, 18))
    bm = [K.scale_int(ebm[k], 4) for k in range(d + 1)]

    eah = ps_exp_affine(K.mul(u_ball, K.from_rat(-1, 20)), (-1, 20))
    ah = [K.mul(eah[k], K.from_rat(7, 100)) for k in range(d + 1)]

    ebh = ps_exp_affine(K.mul(K.sub(K.from_int(30), u_ball), K.from_rat(1, 10)), (-1, 10))
    denom_bh = [K.add(K.from_int(1), ebh[0])] + ebh[1:]
    bh = ps_inv(denom_bh)
    return an, bn, am, bm, ah, bh


def hh_eq_and_jac(K, u_ball, d_rates=3):
    an, bn, am, bm, ah, bh = hh_rates_jet(K, u_ball, d=d_rates)
    G_NA = K.from_int(120); G_K = K.from_int(36); G_L = K.from_rat(3, 10)
    E_NA = K.from_int(115); E_K = K.from_int(-12); E_L = K.from_rat(10613, 1000)

    sm = K.add(am[0], bm[0]); m = K.div(am[0], sm)
    sn = K.add(an[0], bn[0]); n = K.div(an[0], sn)
    sh = K.add(ah[0], bh[0]); h = K.div(ah[0], sh)

    m2 = K.sqr(m); m3 = K.mul(m2, m)
    n2 = K.sqr(n); n3 = K.mul(n2, n); n4 = K.sqr(n2)
    u_Na = K.sub(u_ball, E_NA); u_K = K.sub(u_ball, E_K); u_L = K.sub(u_ball, E_L)

    J = K.add(K.add(K.mul(G_NA, K.mul(m3, K.mul(h, u_Na))), K.mul(G_K, K.mul(n4, u_K))), K.mul(G_L, u_L))
    a00 = K.neg(K.add(K.add(K.mul(G_NA, K.mul(m3, h)), K.mul(G_K, n4)), G_L))
    a01 = K.neg(K.mul(K.scale_int(G_NA, 3), K.mul(m2, K.mul(h, u_Na))))
    a02 = K.neg(K.mul(K.scale_int(G_K, 4), K.mul(n3, u_K)))
    a03 = K.neg(K.mul(G_NA, K.mul(m3, u_Na)))

    one = K.from_int(1)
    a10 = K.sub(K.mul(am[1], K.sub(one, m)), K.mul(bm[1], m))
    a20 = K.sub(K.mul(an[1], K.sub(one, n)), K.mul(bn[1], n))
    a30 = K.sub(K.mul(ah[1], K.sub(one, h)), K.mul(bh[1], h))
    Z = K.from_int(0)
    A = [
        [a00, a01, a02, a03],
        [a10, K.neg(sm), Z, Z],
        [a20, Z, K.neg(sn), Z],
        [a30, Z, Z, K.neg(sh)],
    ]
    return (u_ball, m, n, h), J, A, (an, bn, am, bm, ah, bh)


def charpoly_4x4_arrowhead(K, A):
    d0, d1, d2, d3 = A[0][0], A[1][1], A[2][2], A[3][3]
    p1 = K.mul(A[0][1], A[1][0]); p2 = K.mul(A[0][2], A[2][0]); p3 = K.mul(A[0][3], A[3][0])

    def mul_poly(P, Q):
        res = [K.from_int(0)] * (len(P) + len(Q) - 1)
        for i, a in enumerate(P):
            for j, b in enumerate(Q):
                res[i + j] = K.add(res[i + j], K.mul(a, b))
        return res

    one = K.from_int(1)
    L0 = [K.neg(d0), one]; L1 = [K.neg(d1), one]; L2 = [K.neg(d2), one]; L3 = [K.neg(d3), one]
    P = mul_poly(mul_poly(L0, L1), mul_poly(L2, L3))
    Q1 = mul_poly(L2, L3); Q2 = mul_poly(L1, L3); Q3 = mul_poly(L1, L2)
    for k in range(3):
        P[k] = K.sub(P[k], K.add(K.add(K.mul(p1, Q1[k]), K.mul(p2, Q2[k])), K.mul(p3, Q3[k])))
    c0, c1, c2, c3 = P[0], P[1], P[2], P[3]
    D3 = K.sub(K.sub(K.mul(c3, K.mul(c2, c1)), K.sqr(c1)), K.mul(K.sqr(c3), c0))
    return (c0, c1, c2, c3), D3


def _eval_dD3_du_dual(K, u_ball, rates):
    """Exact dual-ball (v, dv/du) evaluation of Delta_3'(u) over u_ball (for Hopf transversality!)."""
    Z = K.from_int(0); ONE = K.from_int(1)
    def dadd(a, b): return (K.add(a[0], b[0]), K.add(a[1], b[1]))
    def dsub(a, b): return (K.sub(a[0], b[0]), K.sub(a[1], b[1]))
    def dneg(a): return (K.neg(a[0]), K.neg(a[1]))
    def dmul(a, b): return (K.mul(a[0], b[0]), K.add(K.mul(a[0], b[1]), K.mul(a[1], b[0])))
    def ddiv(a, b):
        inv_b = K.inv(b[0])
        v = K.mul(a[0], inv_b)
        dv = K.mul(K.sub(K.mul(a[1], b[0]), K.mul(a[0], b[1])), K.sqr(inv_b))
        return (v, dv)
    def dc(b): return (b, Z)

    an, bn, am, bm, ah, bh = rates
    # Dual balls for rate(u) and rate'(u) (recall r[2] = r''/2 -> r'' = 2*r[2])
    def rpair(r): return (r[0], r[1]), (r[1], K.scale_int(r[2], 2))
    am0, am1 = rpair(am); bm0, bm1 = rpair(bm)
    an0, an1 = rpair(an); bn0, bn1 = rpair(bn)
    ah0, ah1 = rpair(ah); bh0, bh1 = rpair(bh)

    u_d = (u_ball, ONE)
    sm = dadd(am0, bm0); m = ddiv(am0, sm)
    sn = dadd(an0, bn0); n = ddiv(an0, sn)
    sh = dadd(ah0, bh0); h = ddiv(ah0, sh)
    m2 = dmul(m, m); m3 = dmul(m2, m)
    n2 = dmul(n, n); n3 = dmul(n2, n); n4 = dmul(n2, n2)
    uNa = dsub(u_d, dc(K.from_int(115)))
    uK = dsub(u_d, dc(K.from_int(-12)))

    d0 = dneg(dadd(dadd(dmul(dc(K.from_int(120)), dmul(m3, h)), dmul(dc(K.from_int(36)), n4)), dc(K.from_rat(3, 10))))
    d1, d2, d3 = dneg(sm), dneg(sn), dneg(sh)
    a01 = dneg(dmul(dc(K.from_int(360)), dmul(m2, dmul(h, uNa))))
    a02 = dneg(dmul(dc(K.from_int(144)), dmul(n3, uK)))
    a03 = dneg(dmul(dc(K.from_int(120)), dmul(m3, uNa)))
    one_d = (ONE, Z)
    a10 = dsub(dmul(am1, dsub(one_d, m)), dmul(bm1, m))
    a20 = dsub(dmul(an1, dsub(one_d, n)), dmul(bn1, n))
    a30 = dsub(dmul(ah1, dsub(one_d, h)), dmul(bh1, h))
    p1 = dmul(a01, a10); p2 = dmul(a02, a20); p3 = dmul(a03, a30)

    def dmul_poly(P, Q):
        res = [(Z, Z)] * (len(P) + len(Q) - 1)
        for i, a in enumerate(P):
            for j, b in enumerate(Q):
                res[i + j] = dadd(res[i + j], dmul(a, b))
        return res

    L0 = [dneg(d0), one_d]; L1 = [dneg(d1), one_d]; L2 = [dneg(d2), one_d]; L3 = [dneg(d3), one_d]
    P = dmul_poly(dmul_poly(L0, L1), dmul_poly(L2, L3))
    Q1 = dmul_poly(L2, L3); Q2 = dmul_poly(L1, L3); Q3 = dmul_poly(L1, L2)
    for k in range(3):
        P[k] = dsub(P[k], dadd(dadd(dmul(p1, Q1[k]), dmul(p2, Q2[k])), dmul(p3, Q3[k])))
    c0, c1, c2, c3 = P[0], P[1], P[2], P[3]
    D3_d = dsub(dsub(dmul(c3, dmul(c2, c1)), dmul(c1, c1)), dmul(dmul(c3, c3), c0))
    return D3_d[1]


def _complex_ops(K):
    def cadd(a, b): return (K.add(a[0], b[0]), K.add(a[1], b[1]))
    def csub(a, b): return (K.sub(a[0], b[0]), K.sub(a[1], b[1]))
    def cneg(a): return (K.neg(a[0]), K.neg(a[1]))
    def cconj(a): return (a[0], K.neg(a[1]))
    def cmul(a, b):
        return (K.sub(K.mul(a[0], b[0]), K.mul(a[1], b[1])),
                K.add(K.mul(a[0], b[1]), K.mul(a[1], b[0])))
    def cinv(a):
        di = K.inv(K.add(K.sqr(a[0]), K.sqr(a[1])))
        return (K.mul(a[0], di), K.mul(K.neg(a[1]), di))
    def cdiv(a, b): return cmul(a, cinv(b))
    return cadd, csub, cneg, cconj, cmul, cinv, cdiv


def _solve_arrowhead_complex(K, A, lam):
    cadd, csub, _, _, cmul, cinv, _ = _complex_ops(K)
    Z = K.from_int(0)
    D = [(K.sub(lam[0], A[i][i]), lam[1]) for i in range(4)]
    invD = [cinv(D[i]) for i in range(4)]
    S = D[0]
    for i in range(1, 4):
        S = csub(S, cmul((K.mul(A[0][i], A[i][0]), Z), invD[i]))
    invS = cinv(S)

    def solve(b):
        rhs0 = b[0]
        for i in range(1, 4):
            rhs0 = cadd(rhs0, cmul((A[0][i], Z), cmul(invD[i], b[i])))
        x0 = cmul(invS, rhs0)
        return [x0] + [cmul(invD[i], cadd(b[i], cmul((A[i][0], Z), x0))) for i in range(1, 4)]

    return solve


def certify_hopf(K, u_approx_str, label):
    mp.mp.dps = 85

    def D3_mp(u):
        u = mp.mpf(u)
        psi = lambda z: z / mp.expm1(z)
        dpsi = lambda z: (mp.expm1(z) - z * mp.exp(z)) / (mp.expm1(z) ** 2)
        an = mp.mpf("0.1") * psi((10 - u) / 10); bn = mp.mpf("0.125") * mp.exp(-u / 80)
        am = psi((25 - u) / 10); bm = 4 * mp.exp(-u / 18)
        ah = mp.mpf("0.07") * mp.exp(-u / 20); bh = 1 / (mp.exp((30 - u) / 10) + 1)
        dan = -mp.mpf("0.01") * dpsi((10 - u) / 10); dbn = -bn / 80
        dam = -mp.mpf("0.1") * dpsi((25 - u) / 10); dbm = -bm / 18
        dah = -ah / 20; dbh = mp.mpf("0.1") * mp.exp((30 - u) / 10) * (bh ** 2)
        sm, sn, sh = am + bm, an + bn, ah + bh
        m, n, h = am / sm, an / sn, ah / sh
        d0 = -(120 * m ** 3 * h + 36 * n ** 4 + mp.mpf("0.3"))
        d1, d2, d3 = -sm, -sn, -sh
        p1 = (-360 * m ** 2 * h * (u - 115)) * (dam * (1 - m) - dbm * m)
        p2 = (-144 * n ** 3 * (u + 12)) * (dan * (1 - n) - dbn * n)
        p3 = (-120 * m ** 3 * (u - 115)) * (dah * (1 - h) - dbh * h)
        c3 = -(d0 + d1 + d2 + d3)
        c2 = d0 * d1 + d0 * d2 + d0 * d3 + d1 * d2 + d1 * d3 + d2 * d3 - (p1 + p2 + p3)
        c1 = -(d0 * d1 * d2 + d0 * d1 * d3 + d0 * d2 * d3 + d1 * d2 * d3) + p1 * (d2 + d3) + p2 * (d1 + d3) + p3 * (d1 + d2)
        c0 = d0 * d1 * d2 * d3 - p1 * d2 * d3 - p2 * d1 * d3 - p3 * d1 * d2
        return c3 * c2 * c1 - c1 ** 2 - c3 ** 2 * c0

    u0 = mp.mpf(u_approx_str); u1 = u0 + mp.mpf("1e-6")
    f0, f1 = D3_mp(u0), D3_mp(u1)
    for _ in range(25):
        if abs(f1) < mp.mpf("1e-74"):
            break
        u2 = u1 - f1 * (u1 - u0) / (f1 - f0)
        u0, f0 = u1, f1; u1, f1 = u2, D3_mp(u2)

    u_int = int(mp.nint(u1 * mp.mpf(K.ONE)))
    rad_u = 1 << (K.P - 200)
    _, _, A_lo, _ = hh_eq_and_jac(K, (u_int - rad_u, 0), d_rates=1)
    _, D3_lo = charpoly_4x4_arrowhead(K, A_lo)
    _, _, A_hi, _ = hh_eq_and_jac(K, (u_int + rad_u, 0), d_rates=1)
    _, D3_hi = charpoly_4x4_arrowhead(K, A_hi)
    assert (K.hi(D3_lo) < 0 and K.lo(D3_hi) > 0) or (K.lo(D3_lo) > 0 and K.hi(D3_hi) < 0), f"{label}: D3 sign change failed"

    u_ball = (u_int, rad_u)
    (ub, m, n, h), J_ball, A, rates = hh_eq_and_jac(K, u_ball, d_rates=3)
    (c0, c1, c2, c3), _ = charpoly_4x4_arrowhead(K, A)
    assert K.lo(c0) > 0 and K.lo(c1) > 0 and K.lo(c2) > 0 and K.lo(c3) > 0

    # Exact dual-ball transversality: dJ/du = c0 / (sm*sn*sh) > 0 (since c0 > 0) and dD3/du != 0 on u_ball!
    dD3_du = _eval_dD3_du_dual(K, u_ball, rates)
    assert K.hi(dD3_du) < 0 or K.lo(dD3_du) > 0, f"{label}: Hopf transversality dD3/du contains 0!"

    w2 = K.div(c1, c3)
    assert K.lo(w2) > 0
    w_lo_i = int(mp.floor(mp.sqrt(mp.mpf(K.lo(w2)) / mp.mpf(K.ONE)) * mp.mpf(K.ONE))) - 2
    w_hi_i = int(mp.ceil(mp.sqrt(mp.mpf(K.hi(w2)) / mp.mpf(K.ONE)) * mp.mpf(K.ONE))) + 2
    assert K.hi(K.sqr((w_lo_i, 0))) <= K.lo(w2) and K.lo(K.sqr((w_hi_i, 0))) >= K.hi(w2)
    wc = (w_lo_i + w_hi_i) >> 1
    omega = (wc, w_hi_i - wc)

    cadd, csub, cneg, cconj, cmul, cinv, cdiv = _complex_ops(K)
    Z = K.from_int(0)
    q = [(K.from_int(1), Z)] + [cdiv((A[i][0], Z), (K.neg(A[i][i]), omega)) for i in range(1, 4)]
    p_raw = [(K.from_int(1), Z)] + [cdiv((A[0][i], Z), (K.neg(A[i][i]), K.neg(omega))) for i in range(1, 4)]
    dot = (Z, Z)
    for j in range(4):
        dot = cadd(dot, cmul(cconj(p_raw[j]), q[j]))
    dot_conj_inv = cinv(cconj(dot))
    p = [cmul(p_raw[j], dot_conj_inv) for j in range(4)]

    an, bn, am, bm, ah, bh = rates
    u_Na = K.sub(ub, K.from_int(115)); u_K = K.sub(ub, K.from_int(-12))
    m2 = K.sqr(m); m3 = K.mul(m2, m); n2 = K.sqr(n); n3 = K.mul(n2, n)
    one = K.from_int(1)

    f0_um = K.neg(K.mul(K.from_int(360), K.mul(m2, h)))
    f0_un = K.neg(K.mul(K.from_int(144), n3))
    f0_uh = K.neg(K.mul(K.from_int(120), m3))
    f0_mm = K.neg(K.mul(K.from_int(720), K.mul(m, K.mul(h, u_Na))))
    f0_mh = K.neg(K.mul(K.from_int(360), K.mul(m2, u_Na)))
    f0_nn = K.neg(K.mul(K.from_int(432), K.mul(n2, u_K)))

    f0_umm = K.neg(K.mul(K.from_int(720), K.mul(m, h)))
    f0_umh = K.neg(K.mul(K.from_int(360), m2))
    f0_unn = K.neg(K.mul(K.from_int(432), n2))
    f0_mmm = K.neg(K.mul(K.from_int(720), K.mul(h, u_Na)))
    f0_mmh = K.neg(K.mul(K.from_int(720), K.mul(m, u_Na)))
    f0_nnn = K.neg(K.mul(K.from_int(864), K.mul(n, u_K)))

    def gate_derivs(ag, bg, g):
        return (
            K.scale_int(K.sub(K.mul(ag[2], K.sub(one, g)), K.mul(bg[2], g)), 2),
            K.neg(K.add(ag[1], bg[1])),
            K.scale_int(K.sub(K.mul(ag[3], K.sub(one, g)), K.mul(bg[3], g)), 6),
            K.scale_int(K.neg(K.add(ag[2], bg[2])), 2),
        )

    gates = [gate_derivs(am, bm, m), gate_derivs(an, bn, n), gate_derivs(ah, bh, h)]

    def cmul_real(r_b, z):
        return (K.mul(r_b, z[0]), K.mul(r_b, z[1]))

    def eval_B(x, y):
        b0 = (Z, Z)
        b0 = cadd(b0, cmul_real(f0_um, cadd(cmul(x[0], y[1]), cmul(x[1], y[0]))))
        b0 = cadd(b0, cmul_real(f0_un, cadd(cmul(x[0], y[2]), cmul(x[2], y[0]))))
        b0 = cadd(b0, cmul_real(f0_uh, cadd(cmul(x[0], y[3]), cmul(x[3], y[0]))))
        b0 = cadd(b0, cmul_real(f0_mm, cmul(x[1], y[1])))
        b0 = cadd(b0, cmul_real(f0_mh, cadd(cmul(x[1], y[3]), cmul(x[3], y[1]))))
        b0 = cadd(b0, cmul_real(f0_nn, cmul(x[2], y[2])))
        res = [b0]
        for idx, (fuu, fug, _, _) in enumerate(gates, start=1):
            res.append(cadd(cmul_real(fuu, cmul(x[0], y[0])),
                            cmul_real(fug, cadd(cmul(x[0], y[idx]), cmul(x[idx], y[0])))))
        return res

    def eval_C(x, y, z):
        def sym3_aab(a, b):
            return cadd(cadd(cmul(cmul(x[a], y[a]), z[b]), cmul(cmul(x[a], y[b]), z[a])),
                        cmul(cmul(x[b], y[a]), z[a]))

        def sym3_abc(a, b, c):
            s = (Z, Z)
            for i, j, k in ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)):
                s = cadd(s, cmul(cmul(x[i], y[j]), z[k]))
            return s

        c0_v = (Z, Z)
        c0_v = cadd(c0_v, cmul_real(f0_umm, sym3_aab(1, 0)))
        c0_v = cadd(c0_v, cmul_real(f0_umh, sym3_abc(0, 1, 3)))
        c0_v = cadd(c0_v, cmul_real(f0_unn, sym3_aab(2, 0)))
        c0_v = cadd(c0_v, cmul_real(f0_mmm, cmul(cmul(x[1], y[1]), z[1])))
        c0_v = cadd(c0_v, cmul_real(f0_mmh, sym3_aab(1, 3)))
        c0_v = cadd(c0_v, cmul_real(f0_nnn, cmul(cmul(x[2], y[2]), z[2])))
        res = [c0_v]
        for idx, (_, _, fuuu, fuug) in enumerate(gates, start=1):
            res.append(cadd(cmul_real(fuuu, cmul(cmul(x[0], y[0]), z[0])),
                            cmul_real(fuug, sym3_aab(0, idx))))
        return res

    qbar = [cconj(v) for v in q]
    Ainv_Bqqb = [cneg(v) for v in _solve_arrowhead_complex(K, A, (Z, Z))(eval_B(q, qbar))]
    w2_vec = _solve_arrowhead_complex(K, A, (Z, K.scale_int(omega, 2)))(eval_B(q, q))

    def ip(u_v, v_v):
        s = (Z, Z)
        for j in range(4):
            s = cadd(s, cmul(cconj(u_v[j]), v_v[j]))
        return s

    t1 = ip(p, eval_C(q, q, qbar))
    t2 = ip(p, eval_B(q, Ainv_Bqqb))
    t3 = ip(p, eval_B(qbar, w2_vec))
    bracket = cadd(csub(t1, (K.scale_int(t2[0], 2), K.scale_int(t2[1], 2))), t3)
    l1 = K.div(bracket[0], K.scale_int(omega, 2))
    return {"J": J_ball, "u": u_ball, "omega": omega, "l1": l1, "dD3_du": dD3_du}


# ==============================================================================
# 7. Pillar 3: 6-Way Coexistence at J = 393/50 = 7.86 & Exact Flip Bifurcation J_PD
# ==============================================================================
def certify_equilibrium_stable(K, J_num, J_den):
    J_target = K.from_rat(J_num, J_den)
    u_lo_b, u_hi_b = K.from_int(0), K.from_int(10)

    def F_ball(ub):
        _, Jb, _, _ = hh_eq_and_jac(K, ub, d_rates=1)
        return K.sub(Jb, J_target)

    f_lo = F_ball(u_lo_b); f_hi = F_ball(u_hi_b)
    assert K.hi(f_lo) < 0 and K.lo(f_hi) > 0
    for _ in range(210):
        mid = ((u_lo_b[0] + u_hi_b[0]) >> 1, 0)
        fm = F_ball(mid)
        if K.hi(fm) < 0:
            u_lo_b = mid
        elif K.lo(fm) > 0:
            u_hi_b = mid
        else:
            break
    c_u = (u_lo_b[0] + u_hi_b[0]) >> 1
    r_u = max(u_hi_b[0] - c_u, c_u - u_lo_b[0]) + 4
    u_eq = (c_u, r_u)
    assert K.hi(F_ball((u_eq[0] - u_eq[1], 0))) < 0 and K.lo(F_ball((u_eq[0] + u_eq[1], 0))) > 0

    _, _, A, _ = hh_eq_and_jac(K, u_eq, d_rates=1)
    (c0, c1, c2, c3), D3 = charpoly_4x4_arrowhead(K, A)
    D2 = K.sub(K.mul(c3, c2), c1)
    assert K.lo(c3) > 0 and K.lo(D2) > 0 and K.lo(D3) > 0 and K.lo(c0) > 0
    return u_eq


def _iv_inv_4x4(Q):
    Qi = np.linalg.inv(Q)
    _assert_finite(Qi, "Qi_4x4")
    R_lo = np.zeros((4, 4)); R_hi = np.zeros((4, 4))
    for i in range(4):
        for j in range(4):
            acc = IV(1.0 if i == j else 0.0)
            for k in range(4):
                acc = acc - IV(Qi[i, k]) * IV(Q[k, j])
            R_lo[i, j] = acc.lo; R_hi[i, j] = acc.hi
    R_abs = np.maximum(np.abs(R_lo), np.abs(R_hi))
    rho = float(np.max(np.sum(R_abs, axis=1)))
    assert rho < 1e-6, f"4x4 matrix inversion residual too large: rho={rho:.3e}"
    Qi_inf = float(np.max(np.sum(np.abs(Qi), axis=1)))
    err = float(_up(_up(rho * Qi_inf) / _dn(1.0 - rho)))
    return [[IV(_dn(Qi[i, j] - err), _up(Qi[i, j] + err)) for j in range(4)] for i in range(4)]


def certify_dominant_floquet_iv64(name, M_lo, M_hi):
    """Spectral-Splitting Periodic Real Schur + Brouwer Projective Cone proof of a real
    dominant Floquet multiplier |mu_1| > 1."""
    M = len(M_lo)
    Ms_lo = M_lo.copy(); Ms_hi = M_hi.copy()
    Ms_lo[:, 0, :] *= 0.0625; Ms_hi[:, 0, :] *= 0.0625
    Ms_lo[:, :, 0] *= 16.0; Ms_hi[:, :, 0] *= 16.0
    Ms_mid = 0.5 * (Ms_lo + Ms_hi)

    w = [None] * M
    v = np.array([1.0, 0.3, -0.2, 0.1], dtype=np.float64); v /= np.linalg.norm(v)
    for _ in range(18):
        for j in range(M):
            w[j] = v.copy()
            v = Ms_mid[j] @ v; v /= np.linalg.norm(v)

    u = [None] * M
    z = np.array([1.0, 0.3, -0.2, 0.1], dtype=np.float64); z /= np.linalg.norm(z)
    for _ in range(18):
        for j in range(M - 1, -1, -1):
            z = Ms_mid[j].T @ z; z /= np.linalg.norm(z)
            u[j] = z.copy()

    U = []
    for j in range(M):
        Qtmp, _ = np.linalg.qr(np.column_stack([u[j], np.eye(4, dtype=np.float64)]))
        U.append(Qtmp[:, 1:4])
    D0 = []
    for j in range(M):
        jn = (j + 1) % M
        Q0j = np.column_stack([w[j], U[j]])
        Q0jn = np.column_stack([w[jn], U[jn]])
        B0 = np.linalg.solve(Q0jn, Ms_mid[j] @ Q0j)
        D0.append(B0[1:, 1:])
    P = [np.eye(3, dtype=np.float64) for _ in range(M)]
    for _ in range(25):
        for j in range(M):
            Pj1, R = np.linalg.qr(D0[j] @ P[j])
            sg = np.sign(np.diag(R)); sg[sg == 0.0] = 1.0
            P[(j + 1) % M] = Pj1 * sg[None, :]

    last_err = None
    for s3_diag in ((1.0, 0.25, 0.0625), (1.0, 0.125, 0.015625), (1.0, 0.0625, 0.00390625)):
        S3 = np.diag(list(s3_diag))
        Q = [np.column_stack([w[j], U[j] @ (P[j] @ S3)]) for j in range(M)]
        Qinv = [_iv_inv_4x4(Q[j]) for j in range(M)]
        B = []
        for j in range(M):
            jn = (j + 1) % M
            T = [[None] * 4 for _ in range(4)]
            for i in range(4):
                for col in range(4):
                    acc = IV(0.0)
                    for k in range(4):
                        acc = acc + IV(Ms_lo[j, i, k], Ms_hi[j, i, k]) * IV(Q[j][k, col])
                    T[i][col] = acc
            Bj = [[None] * 4 for _ in range(4)]
            for i in range(4):
                for col in range(4):
                    acc = IV(0.0)
                    for k in range(4):
                        acc = acc + Qinv[jn][i][k] * T[k][col]
                    Bj[i][col] = acc
            B.append(Bj)

        for r0 in (5e-3, 2e-3, 1e-2, 1e-3, 5e-2):
            Y = [IV(-r0, r0), IV(-r0, r0), IV(-r0, r0)]
            mu_iv = IV(1.0)
            ok = True
            for j in range(M):
                Bj = B[j]
                sj = Bj[0][0] + Bj[0][1] * Y[0] + Bj[0][2] * Y[1] + Bj[0][3] * Y[2]
                if sj.lo <= 0.0 <= sj.hi:
                    ok = False; last_err = f"denom contains 0 at j={j}"; break
                Y = [(Bj[i][0] + Bj[i][1] * Y[0] + Bj[i][2] * Y[1] + Bj[i][3] * Y[2]) / sj for i in range(1, 4)]
                mu_iv = mu_iv * sj
            if ok:
                max_y = max(max(abs(y.lo), abs(y.hi)) for y in Y)
                if max_y < r0 and abs(mu_iv.lo) > 1.0 and abs(mu_iv.hi) > 1.0 and (mu_iv.lo * mu_iv.hi > 0):
                    return {"type": "HYPERBOLIC_UNSTABLE", "mu1": (float(mu_iv.lo), float(mu_iv.hi)), "cone_ratio": max_y / r0}
                last_err = f"s3={s3_diag} r0={r0:.0e}: max_y/r0={max_y / r0:.3e}"
    raise AssertionError(f"[{name}] Brouwer projective cone failed ({last_err})")


def certify_periodic_orbit_iv64(name, Y_nodes, T_val, J_iv, u_sec, cross_up, p=12, p_res=14, nsub=6, pad=1e-8, ds_arr=None):
    t0 = time.time()
    Y = np.array(Y_nodes, dtype=np.float64)
    M = len(Y)
    N = 4 * M
    h_arr = (np.full(M, 1.0 / (M * nsub), dtype=np.float64) if ds_arr is None
             else np.asarray(ds_arr, dtype=np.float64) / float(nsub))

    T_m_iv = IV(np.full(M, T_val), np.full(M, T_val))
    J_m_iv = IV(np.full(M, J_iv.lo), np.full(M, J_iv.hi))
    dt_res_iv = T_m_iv * IV(h_arr, h_arr)
    Y_iv = [IV(Y[:, r].copy()) for r in range(4)]
    for _ in range(nsub):
        _, ra, cs = iv_validate_lagrange_4d_scaled(Y_iv, T_m_iv, J_m_iv, h_arr, p_res)
        Y_iv = [iv_eval_poly(cs[r], dt_res_iv) + IV(-ra[r], ra[r]) for r in range(4)]
    H_lo = np.empty(N); H_hi = np.empty(N)
    for j in range(M):
        jn = (j + 1) % M
        for r in range(4):
            diff = IV(Y_iv[r].lo[j], Y_iv[r].hi[j]) - IV(Y[jn, r])
            H_lo[4 * j + r] = diff.lo; H_hi[4 * j + r] = diff.hi

    u_sc = 100.0 if cross_up else 16.0
    S_nat = np.ones(N, dtype=np.float64)
    for j in range(1, M):
        S_nat[3 + 4 * (j - 1)] = u_sc
    S_nat[-1] = 1.0

    Y_jet = []
    for r in range(4):
        pad_r = np.full(M, _up(u_sc * pad) if r == 0 else pad)
        if r == 0:
            pad_r[0] = 0.0
        v = IV(_dn(Y[:, r] - pad_r), _up(Y[:, r] + pad_r))
        d = np.zeros((M, 5), dtype=np.float64); d[:, r] = 1.0
        Y_jet.append(JetIV(v, IV(d, d)))
    dT = np.zeros((M, 5), dtype=np.float64); dT[:, 4] = 1.0
    T_jet = JetIV(IV(np.full(M, _dn(T_val - pad)), np.full(M, _up(T_val + pad))), IV(dT, dT))
    J_jet = jet_const(J_m_iv, 5)

    h_iv = IV(h_arr, h_arr); h0_iv = IV(np.zeros(M), h_arr)
    hp1 = h_iv
    for _ in range(p):
        hp1 = hp1 * h_iv
    hp1_2 = IV(hp1.lo[:, None], hp1.hi[:, None])
    tubes_b64 = [[] for _ in range(M)]
    for _ in range(nsub):
        cs = jet_hh_taylor_4d(Y_jet, T_jet, J_jet, p)
        tube = [cs[r][0] for r in range(4)]
        hk = IV(np.ones(M), np.ones(M))
        for k in range(1, p + 1):
            hk = hk * h0_iv
            for r in range(4):
                tube[r] = tube[r] + cs[r][k] * hk
        e_v = [np.maximum(1e-12, _up(1e-3 * (1.0 + tube[r].v.abs_hi()))) for r in range(4)]
        e_d = [np.maximum(1e-12, _up(1e-3 * (1.0 + tube[r].d.abs_hi()))) for r in range(4)]
        W_jet = None
        for _ in range(6):
            Wt = [JetIV(IV(_dn(tube[r].v.lo - e_v[r]), _up(tube[r].v.hi + e_v[r])),
                        IV(_dn(tube[r].d.lo - e_d[r]), _up(tube[r].d.hi + e_d[r]))) for r in range(4)]
            csW = jet_hh_taylor_4d(Wt, T_jet, J_jet, p + 1)
            rv = [csW[r][p + 1].v * hp1 for r in range(4)]
            rd = [csW[r][p + 1].d * hp1_2 for r in range(4)]
            if (all(np.all(rv[r].abs_hi() < e_v[r]) for r in range(4)) and
                    all(np.all(rd[r].abs_hi() < e_d[r]) for r in range(4))):
                W_jet = Wt
                rem_v = [rv[r].abs_hi() for r in range(4)]
                rem_d = [rd[r].abs_hi() for r in range(4)]
                break
            e_v = [_up(4.0 * np.maximum(e_v[r], rv[r].abs_hi())) for r in range(4)]
            e_d = [_up(4.0 * np.maximum(e_d[r], rd[r].abs_hi())) for r in range(4)]
        assert W_jet is not None, f"[{name}] Failed Jet W validation"
        csW1 = jet_hh_taylor_4d(W_jet, T_jet, J_jet, 1)
        du_ds = csW1[0][1].v; dn_ds = csW1[2][1].v
        Y_nxt = [JetIV(jet_eval_poly(cs[r], h_iv).v + IV(-rem_v[r], rem_v[r]),
                       jet_eval_poly(cs[r], h_iv).d + IV(-rem_d[r], rem_d[r])) for r in range(4)]
        for j in range(M):
            ulo, uhi = float(W_jet[0].v.lo[j]), float(W_jet[0].v.hi[j])
            dulo, duhi = float(du_ds.lo[j]), float(du_ds.hi[j])
            nlo, nhi = float(W_jet[2].v.lo[j]), float(W_jet[2].v.hi[j])
            has_cross = False
            if ulo <= u_sec <= uhi and (dulo > 0.0 or duhi < 0.0):
                du_iv = IV(dulo, duhi)
                dn_iv = IV(float(dn_ds.lo[j]), float(dn_ds.hi[j]))
                ua_iv = IV(float(Y_jet[0].v.lo[j]), float(Y_jet[0].v.hi[j]))
                ub_iv = IV(float(Y_nxt[0].v.lo[j]), float(Y_nxt[0].v.hi[j]))
                na_iv = IV(float(Y_jet[2].v.lo[j]), float(Y_jet[2].v.hi[j]))
                nb_iv = IV(float(Y_nxt[2].v.lo[j]), float(Y_nxt[2].v.hi[j]))
                hj = float(h_arr[j])
                ta = (IV(u_sec) - ua_iv) / du_iv
                db = (IV(u_sec) - ub_iv) / du_iv
                ta_lo, ta_hi = max(0.0, float(ta.lo)), min(hj, float(ta.hi))
                db_lo, db_hi = max(-hj, float(db.lo)), min(0.0, float(db.hi))
                if ta_lo <= ta_hi and db_lo <= db_hi:
                    has_cross = True
                    n1 = na_iv + dn_iv * IV(ta_lo, ta_hi)
                    n2 = nb_iv + dn_iv * IV(db_lo, db_hi)
                    nlo = max(nlo, float(n1.lo), float(n2.lo))
                    nhi = min(nhi, float(n1.hi), float(n2.hi))
                    assert nlo <= nhi, f"[{name}] Empty MVT crossing intersection"
            elif ulo <= u_sec <= uhi:
                has_cross = True
            tubes_b64[j].append((ulo, uhi, dulo, duhi, nlo, nhi, has_cross))
        Y_jet = Y_nxt

    DH_lo = np.zeros((N, N)); DH_hi = np.zeros((N, N))
    M_lo = np.empty((M, 4, 4)); M_hi = np.empty((M, 4, 4))
    for j in range(M):
        jn = (j + 1) % M
        for r in range(4):
            M_lo[j, r, :] = Y_jet[r].d.lo[j, :4]; M_hi[j, r, :] = Y_jet[r].d.hi[j, :4]
            if j == 0:
                DH_lo[r, 0:3] = M_lo[0, r, 1:4]; DH_hi[r, 0:3] = M_hi[0, r, 1:4]
            else:
                b = 3 + 4 * (j - 1)
                DH_lo[4 * j + r, b:b + 4] = M_lo[j, r, :]; DH_hi[4 * j + r, b:b + 4] = M_hi[j, r, :]
            DH_lo[4 * j + r, N - 1] = Y_jet[r].d.lo[j, 4]; DH_hi[4 * j + r, N - 1] = Y_jet[r].d.hi[j, 4]
            if jn == 0:
                if r > 0:
                    DH_lo[4 * j + r, r - 1] -= 1.0; DH_hi[4 * j + r, r - 1] -= 1.0
            else:
                bn = 3 + 4 * (jn - 1)
                DH_lo[4 * j + r, bn + r] -= 1.0; DH_hi[4 * j + r, bn + r] -= 1.0

    DH_mid = 0.5 * (DH_lo + DH_hi); M_rad = _up(0.5 * _up(DH_hi - DH_lo))
    A = np.linalg.inv(DH_mid)
    _assert_finite(A, f"A_{name}")
    absA = np.abs(A)
    eps = np.finfo(np.float64).eps
    gamma = _up((N * eps) / _dn(1.0 - N * eps))
    E_ub = _up(np.abs(np.eye(N) - A @ DH_mid) + _up(_up(gamma * (absA @ np.abs(DH_mid))) + _up((1.0 + gamma) * (absA @ M_rad))))
    _assert_finite(E_ub, f"E_ub_{name}")
    Z = float(np.max(_up((E_ub @ S_nat) / S_nat)))
    assert Z < 0.5, f"[{name}] Krawczyk Z={Z:.3e} >= 0.5"
    H_mid = 0.5 * (H_lo + H_hi); H_rad = _up(0.5 * _up(H_hi - H_lo))
    AH_rad = _up(np.abs(A @ H_mid) + _up(_up(gamma * (absA @ np.abs(H_mid))) + _up((1.0 + gamma) * (absA @ H_rad))))
    Y0 = float(np.max(_up(AH_rad / S_nat)))
    r_w = float(_up(Y0 / _dn(1.0 - Z)))
    assert r_w < pad, f"[{name}] r_w={r_w:.3e} >= pad={pad:.1e}"
    T_lo = float(_dn(T_val - r_w)); T_hi = float(_up(T_val + r_w))

    flat_tubes = [t for j in range(M) for t in tubes_b64[j]]
    u_min = min(t[0] for t in flat_tubes); u_max = max(t[1] for t in flat_tubes)
    crossings_n = []; in_cross = False; cur_n_lo, cur_n_hi = 1e9, -1e9
    for idx_t, (ulo, uhi, dulo, duhi, nlo, nhi, has_cross) in enumerate(flat_tubes):
        if has_cross:
            is_dir = (dulo > 0.0) if cross_up else (duhi < 0.0)
            is_opp = (duhi < 0.0) if cross_up else (dulo > 0.0)
            assert is_dir or is_opp, f"[{name}] Ambiguous crossing at {idx_t}"
            if is_dir:
                if not in_cross:
                    in_cross = True; cur_n_lo, cur_n_hi = nlo, nhi
                else:
                    cur_n_lo = min(cur_n_lo, nlo); cur_n_hi = max(cur_n_hi, nhi)
            elif in_cross:
                crossings_n.append((cur_n_lo, cur_n_hi)); in_cross = False
        elif in_cross:
            crossings_n.append((cur_n_lo, cur_n_hi)); in_cross = False
    if in_cross:
        if crossings_n and flat_tubes[0][6]:
            c0_lo, c0_hi = crossings_n[0]
            crossings_n[0] = (min(c0_lo, cur_n_lo), max(c0_hi, cur_n_hi))
        else:
            crossings_n.append((cur_n_lo, cur_n_hi))

    if name == "gamma_s":
        y0_b = [IV(u_sec)] + [IV(_dn(Y[0, r] - r_w), _up(Y[0, r] + r_w)) for r in range(1, 4)]
        f0 = iv_hh_taylor_4d(y0_b, J_iv, 1)
        f0_v = [f0[r][1] for r in range(4)]
        C_m = np.zeros((4, 3)); C_m[1:, :] = np.eye(3)
        E_iv = [[IV(0.0) for _ in range(3)] for _ in range(4)]
        for j in range(M):
            Mj = [[IV(M_lo[j, r, c], M_hi[j, r, c]) for c in range(4)] for r in range(4)]
            Cn = np.empty((4, 3)); En = [[None] * 3 for _ in range(4)]
            for r in range(4):
                for c in range(3):
                    acc = IV(0.0)
                    for k in range(4):
                        acc = acc + Mj[r][k] * (IV(C_m[k, c]) + E_iv[k][c])
                    mv = float(acc.mid()); Cn[r, c] = mv; En[r][c] = acc - IV(mv)
            C_m, E_iv = Cn, En
        P_cols = [[IV(C_m[r, c]) + E_iv[r][c] for c in range(3)] for r in range(4)]
        DP = [[P_cols[r + 1][c] - (f0_v[r + 1] / f0_v[0]) * P_cols[0][c] for c in range(3)] for r in range(3)]
        s1 = DP[0][0] + DP[1][1] + DP[2][2]
        s2 = ((DP[0][0] * DP[1][1] - DP[0][1] * DP[1][0])
              + (DP[0][0] * DP[2][2] - DP[0][2] * DP[2][0])
              + (DP[1][1] * DP[2][2] - DP[1][2] * DP[2][1]))
        s3 = (DP[0][0] * (DP[1][1] * DP[2][2] - DP[1][2] * DP[2][1])
              - DP[0][1] * (DP[1][0] * DP[2][2] - DP[1][2] * DP[2][0])
              + DP[0][2] * (DP[1][0] * DP[2][1] - DP[1][1] * DP[2][0]))
        j1 = float((IV(1.0) - s1 + s2 - s3).lo)
        j2 = float((IV(1.0) + s1 + s2 + s3).lo)
        j3 = float((IV(1.0) - s3 * s3 - IV((s2 - s1 * s3).abs_hi())).lo)
        assert j1 > 0 and j2 > 0 and j3 > 0, f"[{name}] Jury failed"
        floq_info = {"type": "STABLE", "jury_min": float(min(j1, j2, j3))}
    else:
        # Re-evaluate panel monodromy matrices directly on the tight certified box r_w
        Yr_jet = []
        for r in range(4):
            pr_arr = np.full(M, _up(u_sc * r_w) if r == 0 else _up(r_w))
            if r == 0:
                pr_arr[0] = 0.0
            v = IV(_dn(Y[:, r] - pr_arr), _up(Y[:, r] + pr_arr))
            d = np.zeros((M, 4), dtype=np.float64); d[:, r] = 1.0
            Yr_jet.append(JetIV(v, IV(d, d)))
        Tr_jet = jet_const(IV(np.full(M, T_lo), np.full(M, T_hi)), 4)
        Jr_jet = jet_const(J_m_iv, 4)
        for _ in range(nsub):
            cs = jet_hh_taylor_4d(Yr_jet, Tr_jet, Jr_jet, p)
            tube = [cs[r][0] for r in range(4)]
            hk = IV(np.ones(M), np.ones(M))
            for k in range(1, p + 1):
                hk = hk * h0_iv
                for r in range(4):
                    tube[r] = tube[r] + cs[r][k] * hk
            e_v = [np.maximum(1e-13, _up(1e-3 * (1.0 + tube[r].v.abs_hi()))) for r in range(4)]
            e_d = [np.maximum(1e-13, _up(1e-3 * (1.0 + tube[r].d.abs_hi()))) for r in range(4)]
            for _ in range(6):
                Wt = [JetIV(IV(_dn(tube[r].v.lo - e_v[r]), _up(tube[r].v.hi + e_v[r])),
                            IV(_dn(tube[r].d.lo - e_d[r]), _up(tube[r].d.hi + e_d[r]))) for r in range(4)]
                csW = jet_hh_taylor_4d(Wt, Tr_jet, Jr_jet, p + 1)
                rv = [csW[r][p + 1].v * hp1 for r in range(4)]
                rd = [csW[r][p + 1].d * hp1_2 for r in range(4)]
                if (all(np.all(rv[r].abs_hi() < e_v[r]) for r in range(4)) and
                        all(np.all(rd[r].abs_hi() < e_d[r]) for r in range(4))):
                    rem_v = [rv[r].abs_hi() for r in range(4)]
                    rem_d = [rd[r].abs_hi() for r in range(4)]
                    break
                e_v = [_up(4.0 * np.maximum(e_v[r], rv[r].abs_hi())) for r in range(4)]
                e_d = [_up(4.0 * np.maximum(e_d[r], rd[r].abs_hi())) for r in range(4)]
            Yr_jet = [JetIV(jet_eval_poly(cs[r], h_iv).v + IV(-rem_v[r], rem_v[r]),
                            jet_eval_poly(cs[r], h_iv).d + IV(-rem_d[r], rem_d[r])) for r in range(4)]
        for j in range(M):
            for r in range(4):
                M_lo[j, r, :] = Yr_jet[r].d.lo[j, :4]; M_hi[j, r, :] = Yr_jet[r].d.hi[j, :4]
        floq_info = certify_dominant_floquet_iv64(name, M_lo, M_hi)

    return {
        "name": name, "M": M, "Z": Z, "r_w": r_w, "T": (T_lo, T_hi),
        "u_range": (u_min, u_max), "crossings_n": crossings_n, "floq": floq_info, "time": time.time() - t0,
    }


def certify_period_doubling_iv64(Y_pd, V_pd, T_pd, J_pd, u_sec=5.0, p=12, p_res=14, nsub=6, pad=1e-8):
    t0 = time.time()
    Y = np.array(Y_pd, dtype=np.float64); V = np.array(V_pd, dtype=np.float64)
    M = len(Y); N = 8 * M
    h_arr = np.full(M, 1.0 / (M * nsub), dtype=np.float64)
    T_iv = IV(np.full(M, T_pd), np.full(M, T_pd))
    J_iv = IV(np.full(M, J_pd), np.full(M, J_pd))
    Y8 = [IV(Y[:, r].copy()) for r in range(4)] + [IV(V[:, r].copy()) for r in range(4)]
    for _ in range(nsub):
        _, ra, cs = iv_validate_lagrange_8d(Y8, T_iv, J_iv, h_arr, p_res)
        Y8 = [iv_eval_poly(cs[r], IV(h_arr, h_arr)) + IV(-ra[r], ra[r]) for r in range(8)]
    H_lo = np.empty(N); H_hi = np.empty(N)
    for j in range(M):
        jn = (j + 1) % M
        for r in range(4):
            dy = IV(Y8[r].lo[j], Y8[r].hi[j]) - IV(Y[jn, r])
            H_lo[8 * j + r] = dy.lo; H_hi[8 * j + r] = dy.hi
            dv = ((IV(Y8[4 + r].lo[j], Y8[4 + r].hi[j]) + IV(V[0, r])) if j == M - 1
                  else (IV(Y8[4 + r].lo[j], Y8[4 + r].hi[j]) - IV(V[jn, r])))
            H_lo[8 * j + 4 + r] = dv.lo; H_hi[8 * j + 4 + r] = dv.hi

    S_nat = np.ones(N, dtype=np.float64)
    S_nat[3] = 200.0
    for j in range(1, M):
        b = 6 + 8 * (j - 1)
        S_nat[b] = 10.0; S_nat[b + 4] = 200.0

    Y_jet = []
    for r in range(8):
        vals = Y[:, r] if r < 4 else V[:, r - 4]
        pads = np.full(M, pad * (10.0 if r == 0 else (200.0 if r == 4 else 1.0)))
        if r == 0 or r == 6:
            pads[0] = 0.0
        v = IV(_dn(vals - pads), _up(vals + pads))
        d = np.zeros((M, 10), dtype=np.float64); d[:, r] = 1.0
        Y_jet.append(JetIV(v, IV(d, d)))
    dT = np.zeros((M, 10), dtype=np.float64); dT[:, 8] = 1.0
    dJ = np.zeros((M, 10), dtype=np.float64); dJ[:, 9] = 1.0
    T_jet = JetIV(IV(np.full(M, _dn(T_pd - pad)), np.full(M, _up(T_pd + pad))), IV(dT, dT))
    J_jet = JetIV(IV(np.full(M, _dn(J_pd - pad)), np.full(M, _up(J_pd + pad))), IV(dJ, dJ))

    h_iv = IV(h_arr, h_arr); h0_iv = IV(np.zeros(M), h_arr)
    hp1 = h_iv
    for _ in range(p):
        hp1 = hp1 * h_iv
    hp1_2 = IV(hp1.lo[:, None], hp1.hi[:, None])
    tubes_b64 = [[] for _ in range(M)]
    for _ in range(nsub):
        cs = jet_hh_taylor_8d(Y_jet, T_jet, J_jet, p)
        tube = [cs[r][0] for r in range(8)]
        hk = IV(np.ones(M), np.ones(M))
        for k in range(1, p + 1):
            hk = hk * h0_iv
            for r in range(8):
                tube[r] = tube[r] + cs[r][k] * hk
        e_v = [np.maximum(1e-12, _up(1e-3 * (1.0 + tube[r].v.abs_hi()))) for r in range(8)]
        e_d = [np.maximum(1e-12, _up(1e-3 * (1.0 + tube[r].d.abs_hi()))) for r in range(8)]
        W_jet = None
        for _ in range(6):
            Wt = [JetIV(IV(_dn(tube[r].v.lo - e_v[r]), _up(tube[r].v.hi + e_v[r])),
                        IV(_dn(tube[r].d.lo - e_d[r]), _up(tube[r].d.hi + e_d[r]))) for r in range(8)]
            csW = jet_hh_taylor_8d(Wt, T_jet, J_jet, p + 1)
            rv = [csW[r][p + 1].v * hp1 for r in range(8)]
            rd = [csW[r][p + 1].d * hp1_2 for r in range(8)]
            if (all(np.all(rv[r].abs_hi() < e_v[r]) for r in range(8)) and
                    all(np.all(rd[r].abs_hi() < e_d[r]) for r in range(8))):
                W_jet = Wt
                rem_v = [rv[r].abs_hi() for r in range(8)]
                rem_d = [rd[r].abs_hi() for r in range(8)]
                break
            e_v = [_up(4.0 * np.maximum(e_v[r], rv[r].abs_hi())) for r in range(8)]
            e_d = [_up(4.0 * np.maximum(e_d[r], rd[r].abs_hi())) for r in range(8)]
        assert W_jet is not None, "[PD] Failed 8D Jet W validation"
        assert np.all(W_jet[1].v.lo >= 0.0) and np.all(W_jet[2].v.lo >= 0.0) and np.all(W_jet[3].v.lo >= 0.0), "[PD] Gate < 0"
        csW1 = jet_hh_taylor_8d(W_jet, T_jet, J_jet, 1)
        for j in range(M):
            tubes_b64[j].append((float(W_jet[0].v.lo[j]), float(W_jet[0].v.hi[j]),
                                 float(csW1[0][1].v.lo[j]), float(csW1[0][1].v.hi[j])))
        Y_jet = [JetIV(jet_eval_poly(cs[r], h_iv).v + IV(-rem_v[r], rem_v[r]),
                       jet_eval_poly(cs[r], h_iv).d + IV(-rem_d[r], rem_d[r])) for r in range(8)]

    DH_lo = np.zeros((N, N)); DH_hi = np.zeros((N, N))
    for j in range(M):
        jn = (j + 1) % M
        for r in range(8):
            if j == 0:
                for ic, c in enumerate((1, 2, 3, 4, 5, 7)):
                    DH_lo[r, ic] = Y_jet[r].d.lo[0, c]; DH_hi[r, ic] = Y_jet[r].d.hi[0, c]
            else:
                b = 6 + 8 * (j - 1)
                DH_lo[8 * j + r, b:b + 8] = Y_jet[r].d.lo[j, :8]
                DH_hi[8 * j + r, b:b + 8] = Y_jet[r].d.hi[j, :8]
            DH_lo[8 * j + r, N - 2] = Y_jet[r].d.lo[j, 8]; DH_hi[8 * j + r, N - 2] = Y_jet[r].d.hi[j, 8]
            DH_lo[8 * j + r, N - 1] = Y_jet[r].d.lo[j, 9]; DH_hi[8 * j + r, N - 1] = Y_jet[r].d.hi[j, 9]
            if jn > 0:
                bn = 6 + 8 * (jn - 1)
                DH_lo[8 * j + r, bn + r] -= 1.0; DH_hi[8 * j + r, bn + r] -= 1.0
            else:
                if r in (1, 2, 3):
                    DH_lo[8 * j + r, r - 1] -= 1.0; DH_hi[8 * j + r, r - 1] -= 1.0
                elif r == 4:
                    DH_lo[8 * j + r, 3] += 1.0; DH_hi[8 * j + r, 3] += 1.0
                elif r == 5:
                    DH_lo[8 * j + r, 4] += 1.0; DH_hi[8 * j + r, 4] += 1.0
                elif r == 7:
                    DH_lo[8 * j + r, 5] += 1.0; DH_hi[8 * j + r, 5] += 1.0

    DH_mid = 0.5 * (DH_lo + DH_hi); M_rad = _up(0.5 * _up(DH_hi - DH_lo))
    A = np.linalg.inv(DH_mid)
    _assert_finite(A, "A_PD")
    absA = np.abs(A)
    eps = np.finfo(np.float64).eps
    gamma = _up((N * eps) / _dn(1.0 - N * eps))
    E_ub = _up(np.abs(np.eye(N) - A @ DH_mid) + _up(_up(gamma * (absA @ np.abs(DH_mid))) + _up((1.0 + gamma) * (absA @ M_rad))))
    _assert_finite(E_ub, "E_ub_PD")
    Z = float(np.max(_up((E_ub @ S_nat) / S_nat)))
    assert Z < 0.5, f"[PD] Krawczyk Z={Z:.3e} >= 0.5"
    H_mid = 0.5 * (H_lo + H_hi); H_rad = _up(0.5 * _up(H_hi - H_lo))
    AH_rad = _up(np.abs(A @ H_mid) + _up(_up(gamma * (absA @ np.abs(H_mid))) + _up((1.0 + gamma) * (absA @ H_rad))))
    Y0 = float(np.max(_up(AH_rad / S_nat)))
    r_w = float(_up(Y0 / _dn(1.0 - Z)))
    assert r_w < pad, f"[PD] r_w={r_w:.3e} >= pad"

    flat = [t for j in range(M) for t in tubes_b64[j]]
    n_dn = 0; in_c = False
    for ulo, uhi, dulo, duhi in flat:
        if ulo <= u_sec <= uhi:
            if duhi < 0.0:
                if not in_c:
                    n_dn += 1; in_c = True
            else:
                assert dulo > 0.0
                in_c = False
        else:
            in_c = False
    if in_c and (flat[0][0] <= u_sec <= flat[0][1]) and flat[0][3] < 0.0:
        n_dn -= 1
    assert n_dn == 1, f"[PD] Expected 1 downward crossing, got {n_dn}"

    # Simplicity & transversality of mu_2 = -1:
    # 1. Dominant multiplier mu_1 < -10 via Brouwer projective cone
    M_pd_lo = np.empty((M, 4, 4)); M_pd_hi = np.empty((M, 4, 4))
    for r in range(4):
        M_pd_lo[:, r, :] = Y_jet[r].d.lo[:, :4]
        M_pd_hi[:, r, :] = Y_jet[r].d.hi[:, :4]
    floq_pd = certify_dominant_floquet_iv64("PD_mu1", M_pd_lo, M_pd_hi)
    assert floq_pd["mu1"][1] < -10.0

    # 2. Liouville divergence bound: m,n,h >= 0 & alpha,beta > 0 => div f < -0.3 => 0 < mu_3 < 1e-3
    T_lo_pd = float(_dn(T_pd - r_w))
    det_ub = float(iv_exp(IV(-0.3) * IV(T_lo_pd)).hi)
    mu3_ub = float(_up(det_ub / abs(floq_pd["mu1"][1])))
    assert mu3_ub < 1e-3, f"[PD] Liouville bound mu3_ub={mu3_ub:.3e} >= 1e-3"
    return {
        "Z": Z, "r_w": r_w,
        "J_PD": (float(_dn(J_pd - r_w)), float(_up(J_pd + r_w))),
        "T_PD": (T_lo_pd, float(_up(T_pd + r_w))),
        "mu1": floq_pd["mu1"], "mu3_ub": mu3_ub, "time": time.time() - t0,
    }


# ==============================================================================
# 8. Embedded Certified Numerical Seeds (zlib + base85; rigorously verified above)
# ==============================================================================
_FOLD_SEED_B85 = """
c-l4H36dl|ax35qWt&AXHu5ZEy8ktV53K(^Ni*GDl^Mas7dRaLzk6NpbG^rL&STx<xt}?%<N4ND-!-
2x#+AQ1@8cZTwZ^%ganAdg`H}k=_xm0*|7U&AIoA7o?(coayv}i-
=lJqd@Auy0yw2x3zUO_$m7g8oai912u5tR7wa)K4@9UZQi<JlZo{_Jczv~(6y7CzJaevqS&HK(bKkIwHvCiW=znSkJd6@T}-
}=s#Z#%E&evj+UC*I?}jy3OdjpO*`8_v90zF}PFd`CX)oX_`;XU>_oxYzrh<Gqi(!E;{uhOy@J<fZ5Nj`KUc|8;&NkChM0XTA3`^
4-V#toyybW6V7H_dV;m&*!+l`Hl0ruYA;a-aN=Lu61AUIPw$Yn&ZtUdCz|%-*V-
Vj(p&=uDnP7>Af#2nMFR2{Qo@iedpV<BKKO)(TzIK>&r8r=lf+{&TLrrVCIdlJnWpyI%mtCBkP<UIFDu9o-0o`k8EK+{>~cana-
@)_*On?<z=3%c7E{ALjUr)M;7SvuJg*5TzSN7Wwt+$od>$}+<D|IZPxG0vR-fYY8`%ko_X^;YSumra^Jt_J)dmb%)z=p`!UazCG$
jIUMv5SEqPyO<U8iL52xXK=b2x4SN<oDYUT6Y`LrwhkrOq){B+hUXEYC%7szH_`PiJcY{B8-
#+>=QBi}Kv{C>XC(U?{`ADzW`@87>O3pB^`IEmlv(aRyretE+zOdj{hv3qh^9v9;~-
+b(wt^DrmerMj|Io^5aPw)JlRxZDn?aFiIrSnF%{mUP+Ki|rqoc7#}JXp?7zIA2|^6NRzGY_7#m=8F!jZUv8cAD<#Xl5;r@#Tk|`
eWu3^WXDDUlwcha-R9X?Dd_;br7y25A|iOMh@KV4(G<)o~R#~Q=a!cpFCR@CBKth&-
>)?WvlO*ZOFf6XY+b70NI87iU%0K{7b$gAC~*^X8p5f_dN4W&WPu8s$)@}T$4OxzBn7;_~+?ocF{7A@0{zp^O5tH1$lBu^9}ixEJ
)7knfshYbvtq=U#B@6n;ZM&&fcq6B;V&e=f00)jjUddYA)9^*@rCH{T(?hu6b@wj#z&8e%OuY$}i0PNIw3v2ib`n$sF1*7A&8Yn=
^7bb47mFF>?fSk*t92TX_X{?21v!Ie*x(JKucgKzh-<`8EAU?&-B${Cw+?!<j|={mW10tmlsBwv2nZi@BArBi~iYb;udZO*wMR-
~7s#SAAlJ^UuqF%Za*kdCnZx_m|IFu20TgE}5H{{dAAq)tuBkSqxjQz?sj_Nq+6yaLX80ckjr}KJ9oujM-
=UvXE@)XIZ~2;K&ir?&R~&cnwF2$<MFG!1?!_!5p@H@N@Dak6WJucYfSVto~xouPorn1H8G{G3a^s&z)Y3X8t+PnLoS_<FKq}UYf
m_d7xjOKZo_o!Od|PM^8Xb#FImjn~>khKlXy;?tFJn+3+s8$@#EsX?8AFWgNL2d6C?$T!0w19Qhoy>`xAYRd5FLwQ&wvE88`A$D9
#+^Tt#TPh~^$==bwx(LMVwI~dEH1<E>pciuMJnSb)cGd4V~>AkM5Sx#FHb!|Bdkll)N%s<?Dj@xqPU2_C-
<apW~glBoUHCMhZOL^qb#E)LNZ63l-
=K`J{CTo(7;bdd^VgmBqIfb!s*KomCmNxHu=RqHP5Rdd_>+{Of9p}CCe`B?Cd2;^qlgxD%;B|(cSo%C$EavIn$DHNYhGP_e6nl1V
o0)4D2lZZDM2>O3A!gGt$?tcMdBMCxHi4<jiOa9$Ct?ipI5{F&w8Rz(9Nzv;Ojpc%tZvOxEJJS0W5>=JW0aGgcgc@rr*l#NiCYqJ
%=}fJ!-lZbw-6y87;~9J6%&@zb!3xHmNVvda0$zO^(ib-u5jM-=;r6JW(RT)W0&(?)0gKt;)HS+25S)$n7_)h<ql>~V!-
kv^PAbLI+_GpIjG~8k8xS@Skqp|k}kV`c)osawl#(>|9j@2vtxPtGY2QGK1-
Vij?2!m%|Ebl7A58?HYXn%Q<Bflre}fjeg|8gbGWhyxz6nW8_UmdWufyU$HC<#`tn2h!!P${I?lPSITBgKynB8=Ta(v{5fMV|5HU
v6KD<mO?{SOU@{fygNEDH`%|?t`cM(jyU2bOoJ)xkeD)u3k!@-}7y-Sfl&A5!b`{f1lZ13sx+-
zPVuiR2mO+te#P0xMYrNG1T$7IF~Cl<>w%Z1AWWc7MO4<~$io9X1`boel#$?d}DK;~@cDRaDC<($2E#l_=Vz3j@$2Yk7Gjb6M<0-
uiqa+h8Fyy<uL@?>p$N%AS~VZzu1m03Iw>R#Ti^s#c~^RRiqxT7p@>=sMoc3gS1to6<N<TFGUF=w&0UHq8K1bi`|;^p|fk%JnOo4
YDBNhHJa4^JXE&EMIHAEOsDExO5h%$sFZn7f?!D`z7{_TG_{aG8zFe~X>UdfauhG2V;MwM5Qbz9vp5&vG!3f~p+Hxaq{7F*0I@tb
d%x^4XW&zZ#%rVf{UmA%uxhizkeQ_MEXQ-
^bbTQBx>18;s`E*tFXoCDM%#PW)zL5_F2oa}b5iwqJDqFUKm5j{m&`jIliVyadXLIkL71#ABM5uqdlI>R<9>w-
w8S#5Uyl5+8h*=rfVrCrfJdkPV4DO)Q?bN_ue5?KyMpV)o*HSehvTNpK<jeC+S(ka*vZljaE@nMV%I!v#qmVzvbuIfwCru@>xeV^
u-n?Vv1SbWFyIb<FKfqO-hcVx)Il-khg|ov-
Kf?};koGnPfp>O8{b+$(`|9AdU9yUE>((iXEmoRApb#2O9fv-A&7;&w>7@`!nX9Eo_jJX-
cJ<~I8hi;-3GwMi~`fjEh$)-~@cIZW^nU+Ea-w&%tqG)qVqXP5W6dff%Q`EQ@>tY4bX&4I}azkQK-iP-uaxy3m%q*=gIVkt{Fnf2
LRPqdV+%x7dfbDG55F)))MaL4m|3A}RkE=O*-bg#_e5?SQZ=C@+{V;8ezwn+dv{H6dQIf$jnj}6HHD|y!F+ycXY7nc-
w<Z8t<<=D%g@?NoCIZ?9Dp4*pAm5{m<LQo-
7%|#yl;ecX_<}XJ*#!`5g|Hw1vfJ!89v0UzYPUm#VMR8e$8H0T@Ae`mrdp~Z~P2{C>X~d@SJ)_n<50UeDh{IynE~$9}=$zra{&Z1
uMiOmI>yy|&x2ef7kLSppqQZF7ypyaf=V!UP*;0W(tTI=d-%ETJPm@Q6D#Y?-kHu_q6gC)Oz_Dhr<N9)&^2xUZ`hrGe-
y0FWeCBcWVr4;c(qtLABr%5)+Z@_cJeHV2YIBM{?xfZt0fsLBCZ3Qz<y*6I+31U*5*_7k`E+q$4rNwEdd}o!ZT!FFBCeYJBd7jqm
N6KK<>~UbdH%SIT$=b$5mIh=zD@oVM;yz_@7DAC$X^~-=s%ku<R|h+VP6bDv#+-
a*kC+s_e5z)xAygu_GBkSfUls!k&C&DS<6c1hQI<G)!7_O*exfFhtF%rNHFX|yMtZKPY9fw8M`BsQT}B$a>#h2#EMei*fvRwaN}i
e<e5T^SloE-1e#|vJj;<w6aSbWKAnJUL!PzKwUi{5@}A<*>~un44lN#E*qE>YigPr$kv-
*v=Bs0GV`3POtPv}hRg+Nl;OBni*s;8jhZ>W(VkwSu%s@++5-
VgUU;;wZq)(5)C$8nUdU0|!U`dlx$g#^;B~BFWpD?Lf8EINh+VuKj3nwvlF4r6Wl_kiF^~4GFtyP{Pw#?<o_vQ=V!f1&mx?^XPr$
b(JLz(WU?#7ACarj2f4qp>{De%3S1@7i@D4E@yuB17!S^~J3)Yz>U6^{j5c$=x`3m2g0kY?xMR?Mjrn}^F8h3&zV61N;KBV?p0zo
P}gnIf^b2tXc>Z;5^9jAJlz;<9ji^Isqu&j4QN0ewBq&9BC6Kxpi!qmej84n75#IR>$y`A921e^T>X)B<q>SICTts@$%Y%rcfta5
_YcSwiW$SU)jGUiq?B&@j7@f8aKr9;;X;2kx|5@t*@6B!S5x^>qLfs3hMShxY=jT)RRCv2ppZSVA#)j@uNW<X|>4PN0_*E#@F8>s
jwsn>78;;T%3Yx8t|~3CU|5-59_|e9jr;8r!qH5fo(czWHTAe6}}+BX|81@W*Gv#$@{pe4+w2iJy4tJufjrl3wYrJD%Gd+jGdB;-
DP*yE~mf4t5|{BHxtvdISO>wLIQeXd~w5vN&0QoNHDZfRfjkOWyR#dl<AFzDD}ejBMM@WAObs1V!XdP}<2F37fMAd1@h1wmTOgA$
SaO4v{Q(F)Mk0$8y-
<#av`b1@O=h0EzfV60qjR$qos47W68}#a?*C#S{Sra&Autg8_d<npaaq#$$Ww7Yy^lxY*DO00aztJVMrcG$cO65M6$7P8KVR26Sd
D5{niz`Pq1BWlm-Os?lg7s@LhtMTLkZAiYG_@ie)H2|D6oK^q0`#0#G|b_&k_ozium!2{fY;<r%Q@Zz}_Cxl`+6WQ5BUs=Q)uRPf
6tmJQtRp$3{d46$miCzTs@qj*a>}2H<ww=H#E}H)zLd{&3+g-{RdV3BMSj$O?UYm1Sv#fp=O2EQD#G=Vv<7?yC6$i3vhiE-JIRrG
X^ZK$rLb1e#Ob`nURdcVJ*Jaal)EH-
34Rj4$n#%!+JFdR`)eN3d<+DC(10A_}9H>`Lc9t^#!s9$J{+tr%bI;9cLE>R*^XfUbxe#xWpWMa#GUMm%a$cA?<|$8o*Yry{yiJV
d1BJN?eI-lb-!6v+Qk<)sGkf~j_%{GZf?d#I5f^9v^$}kY;=HN_%t{Iaa<#gJj}Hf(3jcCjbAaD^-
`NKPqQ1Wv;^8(orGx;AH<lFQl0w4sa)}e&C4!72eSq1ygTrCGdw1)>#fo__a9B^=!|XoAvKcJteEep^pxp5+dtwJsX!assGXNX#z
srW@G{uVlAj0{|8`L9h&#UKJ%vMh3PJ}qU(+@dCAH+Og273~Z4iR%KRz6`A%FLHY66AR~%tMXhk;^)0`JksR?ve55(H1NqM}59^+
hD$ncYq)Xbbs+0F$G!e{3=X+$U~mDUMT)bqRpc1oZ?nK$zB}_Fnk#d@nTmKZk>Eh;#uc1R%I1IdR)r*&bW|!XL7DY+(R}~fg?e~k
R2+F3}u=Rj1IYo{r&gICSZ;Z<RLD(_;((jv9mlZUCfEpDkn9&^jaEglnchX!<O^sp5Xji&Tz9|QTq+Y@g@zSd!jxl^Pwm))Tb^9e
gR?#5^y3*Ew&gxR;j?-RBJ2rbh-
+;`#s3{5S6+3@dd8{P^iddaos<WT`Pcb!>$73ns6%4>1=d+T`mOlCr<2b4tV!0xNa<A*88i85vg)L5b#~ji<dleWLH;Y2v6dA<Lx
dncO3pJO?K?E`Y}~GG@@~MU~Dl*o9|6fk{?wY;#HvxcS9uZycx&sQSz*@@Jd~UsdBH6)$E`K6Ka{g%{!{|0XDPE$4@nN!AhiKvBA
lA82cfy{?y?((VWDi_K$5ZD3>3QCr$^7BT}<`Tf2<SPzQNsV-
n<ZHBsk%PI>B8%qA;Td?zaba)FI<#kcHAbll7J@2ShYVeP9nOhj}!gA${h+Q;E99O6&eNYHFz%lKpg%LQWqlgM7;rLO|d4CPRw1d
A0<1{A6JIt?sL-ue(iy=pqSnc$;S*;9ECrjUn|uGK)hV;_5;54)^ZD^?7(YR80P<k$0TIX_boc!CU;FI(r%F8?LV;JRLbY>S3~TN
m67j`6sGzeBEQm7u;406RWk&Z6oVD+vlcTjyetTBFO3svta4+QT^(f-
%%r5nJZZWgp;n4!zh;4!%@53ngf%S8YifY5~nY3NaSClM6fiIYe;qd_xhx#IWzKtEqG60Oa|E{)Nx;D}(Wkt)2>&7Fk@F$I2pP@m
=GXJ|0GCDyQ=SMJf0m9yBZSHem;5o>wjCe5KM5>`M(9Om_-YWfe*vFtOOtOGXxR3`~ek5g@y{S(Gew0+N6Enpre`DEsB{WEP*G^8
(uXdj<)?fThZN#VvdyxVm51f*egQ+yGsvuAr#8j>8VYpDK?}>+#N}Nb^yyb{Y~X-
|Q~LC!Z<#w}n~OU*ihS1>nZp<*P*aQm1&ni_wrPD71Yn-rA6UEikY?m#2rNaU8@?nXxF_um@K$9ua}{%kHyMqgL_tVb(4;PE48z_
N=uRJ?6wIasiTGhe^cOQbO~`1ylS4SDbymGgm{EB@R8Y*HZveYy!=me4F4rtMTqisP`9yWktA_mV3}5CiXzyp@~=mRx$kTuE%z8A
*a0lXz=*kVHNx-IbKdB1Swah^~Sgv?;p$XxsXy5S$=+?Kj9o-
MF;Z*yX<iK;n^#tkOwe3Ma&PRp5qeA**@=gAWZa<=CboaieU<^A_%GFKOR~<^a^~z>`%-60*l5-
2X7_iy<3`59LS#K6xd1*^Rnr$Uu_xVlOIYlfiALg>%Z)iqMo{0zT;w(RW~OjO93*sFkTjkVcL^je`l6)Cl1C`#i8ZhufHJ82VG4I
mrnzoeM({%222h}?ij}_%3O@OBmas2o&4AJfSZ0zPiHIVpmjz??NM#m;;QPFw9wKxzz`AO_ri^`B@F9qWl&*e_<8~N$%7@g$dOgg
-IyzsGXYHO_SK4oGbSYxWdcVYhbQaX2Z7ItyNdJ=s6gKJE`LT4@D+Ul`eG$15-sV-qjbfqGUnNl{H!SBY-v_irCHwrfZb)yL)<j*
f|#O<qwlIbapkZGhV>_y%aZ3MKluqvr8UK?bP_ul{~<o|Js`Y>{P|eGRMz9d_&Gl*A#lX`xbd5^*npxu8CDIL$pfk`J@U)D1w9lH
XjR_p1$rm;jFmdKJ5h7|w~B{-
4ThL}IEUIf11_x>FO~+ftZt)SQTOGvyse+Rf=^Sf%MF}LM>!<w*NU%2Yo9Vh&bMLBES``fD7u4=Ow<pH+du?>hbH4v`9qS)>|0Ju
aW58C26)Rz;w>f^N0G6X7_mua3~kGuaPd(Ae&r1DZ9~X(FfeC*Gt~M(LdnB@ptJ)Fk=FuyE3xE<KG!ij!tp2oe=>)70{0#3YFi9$
5t-;IY>DsyN0&d{yEd&74{2E#SaH%$V*W#EwWk|AA%M&^mau`-
q{JeTSPG0AjH7y>JXcH$RGe>%@qNl_$|>Qu&ay%vb*CV>Mx*uW3+P=NEH2&!-y8-0Bc?9-
5B7|;d=z^g1ym<4Zyl!x{$>zg1<G9S*aihjSw#GcM03E*S)yY*on%yTG&Nxt&_vYMjm>qtd$KvrR)sE^`4l`nn^FV%i|tTBz>EQ!
$Yol^z+8hWEB*}i<o=lY7c&4y-
1Io+Yug{Gv5hLQGtb_Vn+bvkOts^?fgJET<^Z%axDIjiD<}r`j$VpfzBP7Y`V~08+&zz{vdI}=WtYYLaz-
&(>nKQ_LxPJH&%yI&EsCQlSum^)Tz18By4~IvgD4K-*xW8iP)rh!uV{$ksF-pUxjU3g4!O}n!JA)sV1rqT)d9cXV>9bok7qN15=E
{)E`ODAf^8)Nf|$#OfXheI`j}(Y7yPAqmj=pks(r_Qt3~&$dZXtS+TOxv3LWYROdK=aXeu{*DJ^>-
LFpI&bU2ahWKM{Jzr*54UtA8nsqSo|YMrtNkntgaLSZcT;8no*$_vbA*(vF+xG;NA&}UiAvoNdrhtRCC_Oe1Mv(_WW56rKKtf(}_
Ex4i|{>80`9CL9h`8@zgp>{$Mw6CWDR&qDajswdxVbkRa)k3)F(#O2e%MboLrMk$KLtqDHlUOM{!ZDS_vi$iRnUzu$@Ab4&mcU~|
bv_9CQ=Ge;NcE+26{Bd7%1ac<{M7kk<dmr;2ZvbvDpb$w$(OU3M;T^fHfH20evk69{m&t^pDH{{hzfhkCY7Scf{E15yKF(=`{3kJ
00w~TH<7TKaVoIiEmq(@a6>}x0e8cSbzet|R`RXk46jnpZUm{giG-t$Z^5g)kh&l?r-
EJ<XM&^fXk7er74l)w3xA2W*kGm>5TcS46NmDWonw^L^sh2YhMG$GXDuWsm`cBeNU=PaUc!`XXQTi*<#Z+d*31N<LVF<=rtt)!pf
Pz}Xu-gTIu(2J&AC}qg7<793Nxxq@PdH<u>z1H&eG+-
#a4^$P$v8<ik!;IikF*l{IpKfxC(>}N3~eLe^Z_0D2?<Kbt|JQUBbFPAAhuNFjPu%MU@${!cUR!!xA|QIK4T)8@;%lBzXl~FN*?J
&t;9@Qu4wE5Y7XreO`ixr3`cn4&PFI@+`S23-
VZ_EdPf*DISZuz7m`7W@re=miZK<JY}6VDE;=gsE$}<dAWkGxQz{gVU)D=9>wt`k%tVNH<%J#DLwNIQ5@optL(RY<ZM+HjtO)76m
n`eN-$T-
_|&RL*?oc;=*%ITIbjH2X|b#HXOY6wqU!5j`To1n%h^OrpyNScN?xzz;5iF^9S*;GR8J=^<$_`!(woU*g1R6rD*qym))kbvu@vCt
gRvOWS$6IAz;e4;Z0=ziu3gcH$3Ile8{i^eepoz90zP`tR!hXP+Q&D@7tW`|>ZQJeS}e>jhL#U2@ul@<08=X|ckk3$8z5?u*|>83
yw{D(3yL$dhul^yN+~k<(%HQPU%1@@;<q2psG)SA1K?wbgi4~pVo*kqz+wSDjB|W`0x!{TZkdC~IL8bsn%75fkNTDjS{tZxC_h-O
II1|zg1!gXMo<Lf`3b-t(0u$Dgal}GZpMB7MvWFscgucOiK|m-?N-
)>;EI@U3*KV#54wDVBEAAem)?iF%&!|GJBK}2Tmt_W=EyPCWe0}aS!eGCsE)+bd`jo5C5PNZRYGWD&ToSoFJ6c)A@hm9qE1uVWmd
Glw<S!OlJaNFNPhj$X)!k&p++1EFjecb2w&O3=w+5q03+vV;Zg{et-}qK5ccU>0+&hJb~S^0GnV-_c6E#<H%i5B#SrH%@Qr|NGAN
8>DQ*7-
`lnV3sq!cX6RW&A>cw*dz4J^tKeu|Z>QFNr@py5me8u~<)g<@3sNQ;;6f0%pQS0jfrGQ%jdFyDxfvtva11@D?<NF@vZOaLtQwD{6
^r4_CSE)sk!xoJM-VnN$Gr>(+)*<4D5cD;c`l!OU$^a*L>H(SZ$I1F2cpPAeHd*A}ET`?R!^)~bVJuf`m5%RGhURDKe;*br_PdO=
F#SSdP>;+76{4sy_5*SsdP5|^p!@L@kXSnty}8uYayL*E5-0mzIFonln`}M|=4=^D?HyQ-wcr$SyGXpJYL^gqLtYSh<=gU*9-
SnUF)CgCkp4bWKdeys_1(q{z+D-G7-<Yr>5e{5vk`m}68E%<o|izk!s9q#(Q@?GL8W4F?-
rABrO<<<mIeB8iVt;@tlR68hWt^Yt8}SeAOh16bf{ygbSXWq!o-
*p)<Q%nDSUs<9i(#u4Q0T#Z7LC+1fMe*c2g~0K72rR@MY~yV!?O2%Bv1({FESOE6maqbRG5FQU3oF>vHD&11L`&{3*D)c95quBt1
c2$hyf>+cN{E;c9?f6S?*(l}F#qTcbF+0Bl`2Bc?ClMos79iLYH#oeJ7mbxLlxW~fbTaF!L9FShm*rXbtQrVj^?*_zfUdW71WL$1
;ozk77kSqnRt1J-
1j6;?P<99(sqZLr{I#N3Pdkll^?x3k&9QPv|)f&I8${us*>Gf^+ZdA4kKmB0G6T+!l~+t+mOD4Kti<Dwqu0JBh1>JvBqf>Sz^kC>
lpMp8^{gj$ZktCGVGVeNuNq?fk;fa=>rK=g-
arBqXx(CN>{jP90d8=w0XMnFjXnqriX1RPeqt#1JT>X$ne57dxLI}#lTk1Q9rhW3Y6oD*`Z+I^eP!hA?z1<tD_0;oLB)C=4E<hr*
DQR@*?XL*jc_~1cV->(E{%O|o{&qKO`!6n92>^L_MzYJS-bWh>Gy<q4QjbtdPTxgWXSyEd568Q_zs@Q~olxz2sZ0Xa{ByznidQT8
x+=Zrx_ie?4akq7=-
8X9e=xv;Cc}##D$lkwP?@@m3*(Ny5D?lTdRM>);!EuWVZs#~ZlnrUw5|RHE1$hOTR7vbH(Q4(m(5?72v7HQ~1d~1aZ~-
u58A)5!MivPoPa5+B%3N<vun;9duQJ+Z$T>po5qQN$`1=cVhB^yQD)rgrZr9)4F3Q-_Pn-
?L)I2qLAq=b>jVbnUEjdRKq=uWP^%xkK&MtYaLfq2-<9M|?AMXH2Dhv+p<&0qVQkW7AtlV9W<lvIp)FxOE888qpXQ-OahG`?pi-S
O1{M}-
cYk#%9qb!n7cS3$SM>j92rlQkgHucFTHuLletx^A`uv2s<N<7QEoaJSUETohzf(~>qW}17CN#fOHiD2ltBTvBudh#cwIQ$Hou|T~
HT#;x_@)WS$eG;V1;*Uu8dJ)f(h6diDXZr^nl5I6k91f_m;N23}!7(@Fk_5j(Wr3)qwGou^@YSMHBfZ_LbGNDiWxLQ*ud=45K9$^
wcQ)`m^jNmsd9*=s!6b(R{kAcRalzd}qFg0kXO~?_y+cD0K>rTQGk}jpt>hLj<Ii5PFSqWAA=U?a7CO&S5IN<K;A|$<H7h+Mc}-
526Lj#q`Q=?GMSJ>O?UNPs3V%IL|4Q2S=DM9$adU<0+@fPNB)m#}z(mFQufu-
3&yE?K1HAOMiXa(zOWhWOJC9AfIXac2uU!iTf#nU5aMza|v;#|JNq^N*0+Tdpw#^a)RbH`^#j8ytjVA<jOB=>&qL3T^wD&QF;cgO
+i>FLnjQy88cL_#7xG*CuK$N`A<7`WD)3;GaGfSKj-@od{H^c<c>|C|c!D4%J5&J5|1AKl%*zwRC+)LVRfzA-
%tL{O3hB8Jm#%wk-
n`HH9ds>dPOU&7OTm%Qjc44W;Ww~N3yetPMn!r~RNRBp^q4MOt9}Xo(ZyUfiA73h$5+RHW30^oUT0!8=c|3(~sBQ2R)GQ?dKFUS^
wd01v<&Ylyyn%A2%VH>bv}UaHMLz&OY78(AnIaaZH{M0UflrHu6Q|YkL><s{@{}B2CgE2*&MFAQ-
m~4*Ild@Cxi+qw?0tyyG~Nw;SU<jK+y&HP)5|{tKO!Ps^`-*N_iY)g-P_=6InP-P5RXao>Wd)qV`uPf&L(jB2hLU_6=?O$$c-
@26v1$gWd*A>4aA#VLhVs<(oLn(?eU><XzAAZDOA^x&napQEp`2nZvjSb$64*ay`rl96IT0I^Nm%~q~=T)x5XJnqLQ*LO#deJepR
(VR$U$`-p76XwW@%m^|jV2B_YH3Rc|?z4V8@!9U+JwIY-KQCzl34l;{@FP~AkW!Yyp>qzVpBc9U(-
)uy)oo6rNb5O%9e;A(^TRZ2Ic_H2WWlYFZTD)cf?xYKUN5<0(aaTJrB3M&t^xE+4%IQ&tT`iUBIC}lGq_dJ{awBgT*TkXlcw4uuc
ftV8dHVnO}g;I8X6hhS{VlLYAo#m@tcGpqpiT(L|u~P000*#Lc*Z9);G+@vis)@x#vl3si%F>TcmWPW%o=KqjVW6CDizQgw$0Bon
n||?@+dtYg@qvGDFQt2}wXYKcZ`|#;6_DVg0W)p6r4)qrGPD=$fU#$joK&5?qh%e)PC5VW)PdVz?CM@QdT$h!MUA!^fRLjtp4)YU
L!a<yRp3#@d`nb4kUt>RIF5G<`M-Y+Io{IYy(5$bLmI~*Ua$aBK|!dVo_=j7*rb97gagpqJ=+uKyj?}#`&+P@6V!$QiO*3-
3Ni56B}M1SlyP`I#lu1Y7vfVp{&HxVoC&AYnH2u?;+5vLzTFM~C=H4#Bya2*_7^M$1TWIRsu$qANeVd7PYm`r7r635KuA7igtsN^
^<Fzx!b<@tdLz|PcFK-
+Q*$6y#w!8x7DyK8Laf><=VpJcnPchWK_c%i%Oh6GVJcDcDdk3aEly+6vv`X9J9zkB$jBVp*e?=;_s!j?Ct6`<<U%4QKn#<Sg_C9
u<s2&(8;=2jJ*$|c!mw?QA4d`QOkdlr)C14*S+#qK>V-B%ay~sg7iAB<jSAziQRJu|#@g%&D_n>Qtux6B-
R^cPT(eCvt#D=4*srr)ilc2d-
ssSv3QKI$@WM&fG$b);S+3~bYV(_LsX`&6=EJ4Zud=vWzx4@iZinhtrdgWOlo|v9DqEIKgX@y(DPW4>+B~zHwMv)6*^rZtvZ+-
cp0ZWhqwz=U91XO!ci~iEgtSGk_U)Aj9c_tHpjk39M8|8^PXirXLcDI(jCQRcgs`t)fdsJ5&Fb1z?*LL5Wim4!dOT{9ua=InbyXx
#S%w_wYazlN(OXxxCr>$I-_(diCMvTU@zJxB%ru<9o5!=&^~uwT=>gNF-
0LS$F<?Jb6tPgwCcs>D*(g$w#7_!!^>eUIDSexkl~Ip6#yV=@P~(DG_Kd`L)aq*QWQA+9se^nl$96S=J-
`WVq*h@$(5x^gRcn;Y{6tHj<*&c0%i4Kx9nnj3qU;rU7RAMOt_(c-
SG8BD0u5?=oH$>sheF=twkpjqXL~(u&TM0J8+#OHuN@p?YzWXEjM+a@$Z7#xZ4I~lhZ$Q0@o0BIs|R9{dvg*`MQD$OQx0~2K_mmn
&d150u4BvY%wkGtajwu|A6mC&t_lUi5d^5sm$j=L@5Wh$*?42yOpCM+uP!e4Av)94TCc__XfZJ;+K`peN_a=M&;@Q+E=7yCYk)6>
=v~v9<3>s6L1STCQLwW@!uIyWICuxD+NW7W6!+bK=!sMpccvzByqh6|MG8OviiiWN>qu^o@vs7`3qMq|bx&w~I~o(>Faqw2rz#)}
-Tmc8>GP}?x!SN^^hCX)4U6rdqQ-
<;iA&|6Jmu?^5sKk~cS3Rm^&8Po{>F;pb*(m(AWM>M88XysC+4%3_^bW~<WAEE7TV}(b6n?+z7A0Wc9u-
%s$2(VBuwdRy`*GPl#&xfyxJuo<!>3|$Z309pVI=MnT?fm5J%$_^<Bkhrq6wE!JhS!(LmFX=1H1hh3*7ZcUgO76)&Ev9kgu{X<x*
vicr}L{kyXGQtL-aUwQ-EWGzrWN;apArTC|E=xCKbqGqpvi!pkCZJOre%Ooly^R#E8(2GX~K*Umt4~2{H<~TbQNL%_flFJ!Wh!};
uuckmnUEDyb6r2`sfQ&}O=GOww)kcz8gym|wM-M>Iq(-dMltof!xO<IVtl?$u_B+plq68Mi9HXR>Yojzke|JrLF-
k2cMiCtR_ZGCT-UlLCS<9`BJ4KMLdpC_)p}M@b9zY%1^?`8oQR_i|)NysAa<K>T7GIl<u)YMg6>E5^g#s&;#=nAgM?5FW1%T98;i
^NaW>f${bK56Te706XE=zmK4<=2jGRGzWOEX)zEJkr_N*r3`t*#BhZ@n8?wed^`_+9R0ZJWXi!sIBc?|}Mf>;~>a)p52t{j2RfyF
!Lb2)dQ*e~r1uy8d&e{V$I7tIndjhs;p$@&gpLSbet%BU|;BlGc1#Oci_63o9myZBtR9!G<OIY(V)c7pVd{SQ1=&wLVlekp!-
dM~^CT(V5xV(?HqbC)z*yLEz6;BSpNkC%Q@O>Mpd~QvM6$xti}ob8rEas|6vI^b&z0IWU=`7mbhYr76ggOR^LoKjl)0kqjNjAELn
c*EzKJrA|sL(e;P@9ZkV?s`x%U%h3W)4+Hyli&Dz;g>tBymEhLXc5Ln*m;(t+XkMBHWN|hE0zB!m9)(3(PUTl~lkc^YxT_7NNV!4
>DrHD#1?k_-VN?JbDpg{8y_45&j2Fg!yKe)!2+3B6m(YWF<vaj&TqvAMr-
f5E+xGhH8=!ZWyI8;*Q7I_XNpV+24;$gq<{)=m=gzM6Q5{>>2<t`E<tejDh@&dF_g;ag)UKy>?@y7xNS>yYrwT{9Uw8kECiJhQrY
zHk+06JqyA5AZhh24UaX6KG4ui7ISB8=H?kZK?J5qJmWNy1kuRZ}cg<2K$lFGTz$aP%hJsT(dWZzBEQA{DqPth1ml2PcIg}8c=hZ
eSK<ni=`STIod)mLv>yGyWo5LlFgp5ABeuoMyVGY~+9mlCL}VE}h~DkGrEp+H491>D-S6oA&wAidfbc10U{5k9r{-etRCbX-
q;ph^dQ4@TD==^7|u{2<1kKCX=zD!56G2Y~9`9PFBsQcu}Ky-=#rvhch5M{jffa!z<ry<M1#HLwJ>#HdRY_-
L%5NJW25jZhA(l>W7C3@R@hL<qDN0uaq!-cfrUU!tm5u@yhqMPlyw`g$ZhC<m{dDXv%?#-<ex?Dw-(V)cfjR9@-n-
SYU{>`H}sfu5M^LO0}Z73IOx*toi?MdGyLKy=`Q@-tMtbnd>bNQgGD2Oxa+Y7lQt8Mda6l62@1gQ-
>VhxX>Aaglmkj+W)BSkPt(g%k&;f^?PYQPwGB4I+Q4a6nZ+5B_hyg?UGTRJ@YbwUvNz<D?8snPQR0=SgVTkdUK9mX*+<-0I>6-
LNy|ldhdpwF+0D5KVm^<Ex+asH)>*`z%#V{R|1>=mkm%dfE~LXfm%7$+4mIB6`{<WUM=dld`_g#*g~WeeDN}aIJG+1S%}hRKRrw*
3=>@sB=~04ZW)&efzr!WJzD<C{#DwAy%0pmGuUdq;z(N*VD_jP)5<hs*gFetx+VPk+8~FeOrgFL>Zj3{6(Qq4%=vfWO)(3YL>c1J
wdIr4LV~3ckS^S1uHcRi88Kc$D~B61vY;mv*W9dMS=7O$y<$tZrT9K-
bGcme#6!74=Q#T0cTt0uR=>(rIX+wqQ$iHvqGP6Xaxpc0E)I1w34RGc3h#YN(<T-hu*{qyqeh{c(~fs7b<OV!XKOWY0$iM<D52-
)4-
f82VKRNF)kYvljd!3w~Gp_?ZP8bj=FmVxuUlzDjxUKXaXME7D1g!0F+PJCMOjHjF!Zc0?`%TBpS25h2;}nWfE6;wThZ(kLUX1V91
t~Hq>!i0>+WbX}e{bU@SlEN~7nr*;QI5-_i~3x2U(Nz38&rU7zA9Hgr+G;4Ocn5x*K-
8)&9X^nm#a_k`MK6$IOzdRJR<G(3el3V8)Pv(Z3qDRP0cqwgOp_4{l1dMb{YUn+pTT{6sO;AfV}b~GoKh&|P4KnE=WdzClOD`BJ!
+D%UZT)Z@-wpR3%E@VTmHdln9)rOz5ZDw^bzxquWq)HPlhQ;jhF^(meGN+)>-
zcbA0U)6d0TP{CmhG+{uLcnMaf0MqyXk6LHhL<qwvd+Sp{S+|t%$D)<EuhPO9wc7`ZWGZSVS8|VK3#{h84^vGPqQh&Ysp8RBKR>N
|;3+4baFKy2=<wQY$oGd{OvPp*ROlgsf8M{2jXtgW60UpzQKXyrVnlnr%++h0UWC?}uKJ8`4(@(WgAeJU96+qZxzeYgz_5P|7E)2
Ab9EF<RKgTN!AkMFwQZ5+kH9s6knTdc+>(0J!a}t9_dU%>GA1k*->Of-
O{5*N^J;UA&Ws(yBzpS4>o_uUw_C<I>g!T(GRjHhju#wfO#Bt%NX<6-~2=&XA-
5&2Q}fs=Gc`!=DNa+kib;`h<0qS5~)!VB_KKncZr#kw^elozxDwO4<sI5&jC+vqBp!NK{8e1HxHd>8&a)oo~AbX~^A>q$6gxV4?+
qjE<sm`0~hgghb%6Z_B=bvFaRQYN3uG>Dt_qxMaVswOa6p^`m)E|E_3sN)NCXG(bKrT~;0VS9KG?_|){XYf~qqu0yB=AaRu}Qy8t
w3Drxa*W&S%Nj>u~UifDtS0$tGa#-44(DZedMc{#RgETYf(rO@4WjX0r<u$2HFk+R(sI);D--7Vf;9Y}W48mEOf!q0b0*{~>s0zU
?BnlFhz^YZcnRJCNu6BDqusCK?T-
bi;N+ae;*Y@`XS1!l1MGqwDiV!G_YnZvp`o9ons#B>*r$F;u8$}{L23$vD+OjWYY*wor_aD(scJh>n|F$Z2v_0yp+5~QD3*7e~(2
uw-CBk;yT4VPniXKRDh-fVp)9L|{plD%ZEu2`3wMrH$t8FO(D@Q2l%qlk&6o=JLj)fd8CRtf@N7e0gkpkLP**JF$YZ@o_*|=CG1(
=}Z2C_Mdxj=754e#9^LB*@LT5PO@_SxFw_I~K1Y`X>o*212<w~w@Q77{n6hC-
20ui3<j*7HvO>8Yh@*e%b!DA=7Xi9cV(;R`P$SW$Q&2r$~SK>TG}^}C9uSa-3Dg^sHBb1S6M)ze6}bhfv*{BFNbi%53^$*-
(en({Wpx)CyjkDOYBuU)7Vy`$b=)h>NYZJ#YO{ngIJu`D}b@29fq75Po1g<zobAgS5i*4%=a=<)?vO29`-
EIi*wahUX|V2kVU{MsnB>uMk;Mis1Db!afk#Ez?HCHs01AZ1zbxyZ7XCRTa9LRBcUTNjy;bds84s(Yz?H!RatL|(7~$|l80oOs<w
Am`ue)Zlb~Bumu%uaYuwkI_;Z^QE(5h%l;ijiu8N@c6^Tj<b?JFjaKuwL5p$mMR$aw2jg*jwdJO<nb2g7RSFT>o?2HdUuceUyVnk
E3^8C@j<#_tBE5>fHvOtHsG)6ORJ`UT9k6e)cI9N1-^5(v#~OSSc^YJ`u8n%g<p$UG<9@oXw-
h*;&@A2`Zm9|?Uq0NwHLij__EM;Jky6F(5A{E1p`Om){7B|6VTl#ua>b#Cm3%@fTX3VcW^JL(WmCFpToj#t#Y4EO$IirUG;XNPEj
Z+!60f-$!$;e6$?kYq3Bc6!|&_8)a!z#(~VW|sd5Ru(EF=AhB^>1zA^(Ug7<E((vi$)RJ$|&s)Hr?%_hI-o-
D3R=tHCw1p^q)`f~^SZ5e*mfK1(tkm8+_LjAE{ApI43u21_aOPCN`fldn|DxH9+U6oBSzQz(2jd#nwYD&&3<SEK=PqT=&o6II4zs
^FF75X%8K|@@wmnzb?dwlQG_sIln+O0f_(u{nyO}j1TWRqLto^7%#<vSK=Hda*aCneI}@rK&SwWv(`p4HY>z+W~HlrD5sgE>0_VV
A);`$~iR8kM0znp>#P%#LPPB<`-
}d>APr$|94aN)x)X^)iEhc|67I7Th$Ga1HpcbwzKtTo!pZir2b>7FtS*zNwPD=>=V?e88}?eN75@qrJX<Y_>V_t=<pFf)wskdMzB
`EN@w+hdS^y{=Q0>(mSL+|F(;oYelMI0$L`z|8&(`xe?5Mg%IJJSNnpvo>3NU&zYVRJ)?M0l_<xeWa?P>8W3RcXa-yj3-
5tDQD%0v)o-
%@_#2g~&>7fC9`b#lrl^ngmG1vwbR;{>5rC@cbw9VD+$uc>Bz!jk#zgp9J>WG)^&Sct<V=6ku;0JCttP8XWYFeDn{u#9wF7t-
d)HPW7Z4<t+pyJ$!FtkFPjD1w=!g^*x1+JTN|9XmC?-
(?+0!zSmRS52V&s2a?vEM_=W~@`aQsxxH|g<is|>wp3BMLdyuh~pYi2cbMYqM!oOc%`5LudSz$lYL$)~9a*10%_x>Zyrl#At2XO$
@K3h-)xEN2C^_$>}(ZUVsz*RWn*5wT1&4)tzid{*8^|F33CJ97Fp{Wnz*X{oM6R_wqnQn0mTe^*t`-
)3_8Z3K7(sDfy+;;Z$87JS9nN85m4`ry!y+E=j_E=0S+K(r=OK3YP@?x|m#WhYmkZ&VR_u{=3|?bMnrmwu(rV)1plOT|X3G;I0sr
7QtX&h~T+zP19-It+*qNAp#pJpOOB^Y-23Kt%u5`9Pp|wb4-
~K;<c#%k<u={hs?C@VuZ;HC3#QyJB53y9P%ZFHMSoQr}l0f)n+Xw3IYQi^kcYQ046bC064{e}kO+y0&0r-t;afrRwh0NV?i=S3-
@vy=)E4CP{PKA~pLM<YLIgY!{r~gLcW#5CARADzF+FQ^_Twud5j>L$vUY{jf-
<QXLww6!OIAS6OWDW>uc;4S81EN#*i)7rm9}YV?zZDC<CginCv)lxj909{Bl+3r3@;9}+Ub<GVIT;ruBHT5Si6_-
tKsl)+IZky6o7wYIYzV2!BT`%qDcSrO;T7B$NfkSq6AMYEFzK1PGbuEq<`UE$zaivEGk(gvH~xs^raeA>XU=86Q|RieZuUD(cpaP
unDK!A!c*m+W;c&6{#?bpyb1@uZUBDKR;?^Y5WlBdASS+g){sDGV^0nQ-E_Uv&R)CNcZ{&0!UYPr4G+|`t15J&Zxujg;dhOs56hi
>*;WS`s`xc4abQUTi^!6yV^LL}eQF#^~N9XfMVqU+X}?a{$7jl9YyYDzE81QvfCTocEvmA1V=I!|bp@lilUO|XQXMoHHi0<<sbV!
C!unxy!0g2({E!~n87jEEfxa5Snp*=HMfKX1Vv;2S?{Yv5tu;Yu6NBJ6BHtKGD@A65k)q%%d;X;psb+%21JxoRD9Y!I+j7!cRfi9
dJQ2<4ybZbEPoeix4i{Chm3mL#zTl|*cLB>2+J6||Kd&ts1xf<j@zzs0eIQM!6I1mZ>7nZ6a<&Su{<Fmzafm{7{_n~uM<mb)<{$B
+RH`ohe%5EO<j6>uvzYVRBy)h3|>lP?hL!hS7xza3Wud@gZ8tmOm&f#guM<+YX<HLFl=RnJ!u@~^4SZu*vY?I>7~cG1<tqo$E)CE
$CuT>JcL$))^!NoU6!d~Bv^2D%$t+rc~Mc;3p*tm?-;osRWwNpn0pxzpYGK7?hk96*5Y79=xZ0mq*qQlWUO{|b66x&7CP6bKa^R-
w;C<AKbe=TRm3A<9M??b#pL&Uixn6fRz&zJO_z&;D$lpEe@=>h_KB&Oi_O**jXX8s#Ze@=2jm!Ao#3t76ng5V_IEJ&V!)*|<^B?f
G@y!eO7QYoVm6WJffEmbA*+QB_{g_}4+aDkyii=~F5qqM9XJ62K)Md+80pvnB%CJn|{7O2wSUie`<sah5)jp)Zp1M&3d%^t(HD&{
|>hO1va;5v0)LK^~QNrQfr5ztCH#r_*XaV=qS0_40&1)Fc+HRMPhKp<eB&9+fb9pK3x2XsL~pW*}yAmGdrr(Mr9s%q~mS%oXUlp$
;19KB8ByhEk0Z2?4zoOfL3sP3rT-{Hp?G#D}`2LQ#oSGptHn`cJi9@-}Vf6Tx>-0UPmm)Pz(-
7lc(}b|nXbuiPSnjOt{exROcQec>~TESV{#+S}$eHC?qK<WfX3jnvh)a+k0YKwz60plGj0nd|sE>HwCma-rD)ru9}nWHlUJwF-
D5Per~_04UUn&D5W@G9sH5D@WXG0s5IGtHyvs+eJ6k<x;O1l&f~{_SyD_wK+JvYrDP41orS+mL`WX*{T;oa?~#G>H!W-
DW7nIMLAos!IkR_L=3_TTS6t(>K14D?#}F^QoB@N$tmD&A8qrgykyn(FpaoL5{u*^<feiX2lp(%%E<XIcgJ`ANJ~9sOVRID+D2so
v*?Grn%vCFRbhV_XF`FZ%|pD4vQjlfM4890Ra%y{{E4%|clw{yk154m?XAIg*Y{W>BH-^-KmDb<>|xBt-
+&(N#<u8Dw?Qfqn48KqDsn13mr_>vg1JIG(L~yO^=^wo9U1UH?=|-
X9B8#~{Myw7tGnAFu1BTiIs!zEcSc)fb%cyg8iJ~obgq$I5zFf7gY|Y`$YM1Z^a29b{zbKMx4BbF9OWT*-
VD!(1~tmw=xl?l^D>+o4Nc0p$J~l5ZEfaCY;vc7YG&;;P4Mq=Zv_Z;t3ijk1IAUn${M)<yv@4{h3$`4Npwo8T&$n2+I%jDmTV0hl
(O_sTB>iWI<)D0R!AJOjBuzw@RSs^q(q=+VKA_oGRe}05c|2%QBi$Uiqy^3EfFM%&s4Jc@zQ78h}-wlVV-
*s*;do9h|v}yaMn8Guauc~z}~BBEMM7LxXSvkJCX*y6<Q}0SUt5@*-
|2(O0YMMQT{pgCRFD{1dsWz&!Xy{;yI1U94UST5>Mx0aA<^e-
U@<gIc|el`3_`|+gr)<eOsFub)@uud>mDW?RlR9S%nx!=TBDgceh3#?aWK)56r697d@U^W9_bvn_(InH@6^K^~(Nwsc{PkA#GtRj
QLS95R(nJ&{hYWe7g&&^1|3;{@Agg)C~+It;~o}tlFr*tLN1u&TAWH2_0;HHX%Cq-xgl$xUAZB2!#itK-
4yg0(eple1P_9@dv=}qBQRw#Wu^y_4mZJ@gR(0I6JGdZEkP78Z=2&Z>s`&qs^wBI4R1n++J1TprIW>TR8ygEtD7;IQ{)nT#K&``M
{%psKd(Qd_fytj+RKNfg#tJ1JJUUAh3-#2!S+~i`#Xs2vMeewGHIK9Xi^|F&kOk)sJGrB`LE4gFMb%i-r2T1m%*^SNPeP3(ZFF-
?ljFXTXTYBcm=7S_6N5HTj>dxOa3MaxT@<vlROI*Svcd)UEs~FWo_`%2W7IIs&TpqSV6YmJZs6iMNOj7!F4mXs5V5+qnhBLJa^%s
_gzvB;qLMXhd?MXVGwfR@(**Mby=+4-5z0?M60-s<#0_?UTkP5g4j^vn@=t-
`fl{s%KO7ZcBKg2TWY;H3{M`DI}JW07$?_I7~2uoeDWYuI&U_HQuk|$uQQjX0?iNZ20^d>5mTF{i94n<Atj`jz4SJS`^Z)0PijJv
?|gCAl9yXfgD(-2Gm>f_h-
`M*NLMlwgm1p0HH(3x4yQgq9~#QqPQF#)<YI@v<4;4&<~e`TwajarDZRK2Mp75vtzeFN6U>J^P({d(TiuI`%gA(50Q22|2iTe2L=
2N`IIJc7(Dc>)9_a3ehnN7<OJyH=zybd%VlcG=O_{Xe_N`0)?^gF)})0A2$`gFc(!Fxv(+JxKnZ?2k;6D45wkdJPeJ=9Ye3u6@9o
D{8wXkvAr4F4h-#sR2iv3w3O-bEVPb0wsuYnmBMRRcv6Ko%C5CJ^L!&B(V<mhmpase<!3=~yYek{HZN1-
c!EbHZ@jtbr)nPnj2%YWKfd`d+>GV=CpNf`z?3DG0bJ19OLlP;FxB>Uw?e3SOqUr2L6BSZ?ej;)vfayZF$Y=&z1itedu&cV{NkZR
}q^(U^BAp#vPVu)Dv1nea6GHoxs@T>Jo01?v6$$Og{GVn9M~4zN_d;jxQh#l!Iy+4GZp%E1oKU!IR^GfLO@vVjGA&CPOhY<vl_oP
g6HDtDwWDgPw<Qc<g`D_R=#F*@oVn<g$nI`4U>Wst?T)s4>XSV+a@$jRgrhd)?e&H8j5fYHhPceL2tu2+SH&0qwF~iV`HzwO<Mee
F>fM~hnl{HC9b5HQ<L}v08okj^v7?6a`r&5PvxvzEo1Q+X0MK?+cj9c}7*31lM5cZhIM$XZme(DBT1;Ql`Lm<MMnxh!6{_8Wv*YA
Ulv`DMfVUGwYd7z#1`lAxTVlcg?#i!%=JIB;2rgPgT4tY}e~S*&P0(2@tQ_zQo#J3+{uxnE^8(eLawLg@;t1^7Q%B+ROQx@Uqee(
Pg!a5C48m76&a3oV&4u5_tszQnqNT46Kf5|`q0RSgCwMwFQG~YIY0|M^;<%?1fjh+h*s>ZDjrOwrNn4%m=fd`>z?r_@yTU*3Dq;B
Uz;tA%udO^~B9f$@o%VDS!)m}y8<Lnv$C5D4R2AMf{B<fK5sZ$_Vz(L05(&@p6k3x*=Dtf#a{lQgpzi<^S7*qKR_T<Gwd#=%pH;R
#+9-dQG4<->x(j*y@g%hf9F+<Kp(`LCEktqZ6pM_*Rz5vC@VCw49apb)4F9tL5Pdi-krI1!@k!!U3(B)o{!(Q^)+7?~wFms`Jf*K
K+NfcaR@&J#H=-^HX*;J1I|#iE)yxSH@uPxYjc&qdbbxfTzjKcbtMu(G5)76^A@O3CRQd95F~mTIt%`sBvBFhtDnV|XABTUH>R-
L~;@xd!TJ4W%)+I&JOhaLT2HaaiUZoh^6cb_P*p^jt@O8wGEO1?0aj0Xh&OJ=BjFz|3FJt#jyER~a1!1na<U7N51#p%9Rbwdg_i4
HCEdVa$R7%wDcl`~+U7a(qXDhV(&0(YA$NX(EUB&FDOk~=fG@y521Fh>MJh_P2=&9-
hmg50E(2dg)32P6L|8V}H#~4Oedxn3=Q!cJ@SVdUM7IML)_-Hg&6T-
5uN{T|c;WqDcD};U(uI4W)>(UnRuPtCi9!Q5&H*U1~i|3_MLZqp}i%p)N_5tFsW9yQ<==J#B?TJ+`t++C6R847xEaa}Gm)O%rD=x
v@W8WOG&K^0o>u8TA!~bkD$gBha-kB7G>zBmP?JMtMwLC4dQdFQ!fZ3s=-OP!NG!w|ZH_s0Rj-
+r0x2@e0Qr*K&T0T0#R+?G@8N$lj&T%;cUP*@%qg39NM?0IvSq2G)f?ub7J0+TNU=+lr5U~UZcSkvRx;A^@7_p!49(+d<_9F$SZu
pi+s8LG;I%9jbR|<u&QjipZSCenwHrxCBpT$*a8=caoQKSUwtpjwGSKPUYd?`+sD%jBh_MIbmihn7!m@rQ<TK@hBpEb6W-
U)l5rFr+SIt5Pw|LhC_1cz^Ik%2aXN(d?=uh8<Ajk%eBNBR3@UcXxx6hpr%^vF6gQB7=}`;4(qd!y)^+ERPyX!fmY8{J!o|Iz2Di
~g+W2>oxG;BA)puLVa}6M#kG%sS$ukoy7sQk``{MD$qsB%K~o+Nuw|VHJwjf*_RZz!-
d!ud3st{j2l0%6xNiWzlLgLV%9W>%5WOm;3Ba;@Peau)$gRD5`1-*CtCtynfAm!~vD_Fw4G*Aqr+~-
aA!5IX~G0$vi`NXK~yL_Zz6!JW}=|oCf792zKTz6aIBN?j+0H*-
7mnbKFK%0`==t@(~ym^l7}MEy{Tn{`%&!we?#(r5geB+bR6iV{1Gr0Y-1@S=NLnph6%d7SwC`a-T8do-
*I=dU9mZqs$4B7ktCJ6ZYWdH%fbr+AjgJ0c+B<yYjoQdq@F=66n}PNUV|T`%{sSkI<ZIvjQZeN;Z&?Hc)L!Wb2~%k(B^l9j7gi-G
xYP|J9Twg(4!vGG?Ez;^ZD}zI)R3v0*l}g{neH$zj0snFdoYua^vAM2t@CL!R72@k%^lFGnLwa(ynn=HgDLk+^{(q_O%A-
^!(8;8dux0zPeM(;L)IvKFBV)}HkmYTaOIH8!_OX!Uf8{MBR6r3xeH^9Wxs6I#|Ob89w~(6#NIb`ec2=;=6^_BtFb!h5s|l<_G1j
N$QxD$iEAsM#s$D@yIro}E-L7HWfJSs}&_m$|NizddhETKR-py*r-
!Fn)Ko7<$iAB&$cb2g}o7LZ$8~!wHB&?0!0V;O$sd)s2eRi*yxP3Z&s@ckEyl*E^Mp(ih!p1#_j`3Y~YL+gI8i4smane!khh(CTp
>&BZ^mbS>DlJwW!|@h*x=PMYc`i3I~KI?PcP(sr>bPHd5q4ksZUBv)*{tz>m~HUqC#sfw>On1Wna%Ub*<v`y<D+b<>Ag)|Ljt!R^
hI6C!3jG2U4^B%VUNy=C`x?=*gNT_b;#dMC{WrQAsqll60a7&*6WdoOI6{FNw1`N8Y2cuHEb~zr}qwDSLvEw*p@ZRY_QEF)q5P{X
a{shhR1nw77<EnbmTXG>RiNys}bf{Aa2^Bqp&#EEtLQshEbz9VLd5Y!tOddj8<JS&{HuBJqLng)q+Jm{S!hDMI@=Vp&axu~EXuUt
1Cexmy*8f-
OQJ8xKFb@=GtpGj`>hGMjX<*V}<lEbiqGj;s5_AaEh5lQCW?`GM>bd(wqzqLI(hbrH&ect7NRM9Cj)Zd;GzF~Zx#<hv9^rX3sy!?
9cT{?)`6$(b7QwNXzjlz4ifyG177B+_rKIw(IxB+EV=nuuY-H|0<tHxbG_mA1XS99z+TyfNsrni?NEs$>@Sv@u-
N#nQsTN=9w)O!(chqs*dWOkFxvx)=NewpdF3mj+3Kb4j%Zi><OxwjlS>e)gsvGM6Hw1}VoErMvLRzKver+GF5S&&V=Bey4jfeHMo
l$mldOe2a=+GoHp(p+T9;<NRDTY*&bN&&71h`i<1rhwra}=zB$18hVN^9qZU)3Cze~|T;a=z^h*C+7;W5lQxTfp8@F?d#|%6JOkF
_*7_Yj&(aQB;~1cYFA%YR<=u4jJqu3vyK?+PmwD*Kf7iJO6iUo1d-gNgdU}s@10xrJZ{YGET~-
?@H*gRkYYc;oE`nNtLxO8NS1hb1HlKaL3JHkLd0PotX&PSbCL>_A3v$G^cjv!03@EO$~dtbb|fjQ`+bRAF8F-
dN0hc$c*OHHoUnads5G+3=Gy6Jq&S*J0KKME5};Xd9bRPLFBi6_gd*+E)W~8tyUU<`4@?XkV*?ZFD_D{Zi?C{(FA^1fgl!qwsrWZ
ZUI%R4jBGb$QvQI5;-lwD!;CR$-
;n65Ns=D38U9$F%}L26wDr$mM7V_XH#!D&8nkO4S5wy+9>4;R61NMg^pqY&9z(M>{7c4W{2qTr+c0XW;M90^PlmxuJV|RD|8eer3
rZJwQEJBHiR$j3Gc-
E(bM>=%RM@~hCBqOlyO=TCBS6mRfx~Z_FVU)RMh6<ohxz_l4(O%B619E5iqo>inls~+nWP0txkRw<SQ%N7W$`pC>`y(D);_$)Q_g
HpW=ij6Wq$L^JI{|@L7<}uwnF@eAc0DC|fpEGo$8H^7Ypq|JBLpUsX<q;)#JnYCML$b#{jWOj|_Qc3Gp+T`>;*M3o&}l@`)r@$P;
2I`R>6W$cUNH`{pA?k}abvV4g7osEp_KyB$)<gXy-(N4;rBh=yb9Nl-dSH#g=4bCBAPjxz#Jlq;`>ZI?uRkQclV2x_`*13G!zwmX
ACv_i99QU=goHTQ^41^+FWlnXFRhBLcp~44RdtN;55<n1yX*tuf5(m`V-PJCUeasFmfGzH(W2qo8`zx-
~cA~F!(XFyk?!8Xgssh0=kytj`CrBhca@OX|%9|dI<=afCBLz^T!iRI26N02sDOd0Z=(gRNPP8&~C!MG^REA@AjP6|$c6)7#nM&*
CXyl92Cyu0~)fT*`4VFDCK6_J1I`Tytt77Vw9Hs*f(5fnMfyJ}%mWsqPw!XNTa%)Rba;?{&E#iA;2e7J77m062f}t3aTEx6c1^&e
&t2ruYN&LAgTZPJLvXe8>@lYLfE^I+bpv+hOBXnf`yAXl<X#2hj$W=B{BseOZT!GDMPL1l*U8Z*72DR{mlv3&_+gbS<1x*Usvzgs
zcgd-nqOjYRu~h3pk1Btb9`;t>kagCIu{Lv)B>1i+S46TfhWWvus}>Q~xqA{3i7LmfNTZV-B0cx2oJizW4!f-l-
g?LwNk9L#Ceq6DSu!j>UZ-@mWCj>vkF){5^|o{wN}`o7XoQ(XBn9WQqTG5N=?~qNy3tIqr)jVYFTn#1H-
vr1*0gwAVK24<Gi+<6KFA4RAk#ED{h&T#6NcpX%2{WZ>uL@$b_4a(QP(Oc61?h*D`(0bD)#{kCcFvFQX1~WXYth4_8g%7&`dX*f<
0{(@4fGoKeUqdr!81$V^22e9ml44n-
#oWBW?J1mqmNP+oqz&1!dp#+<%oaTU#@g)vqXaYh<;(azv5K)43g8UNgIDZ#jVq&9yo&XsHsE(h_-
;x7Td#W>RYPy7*fQ?x1DNm8uh1M*rG)py1nC*<7fR+Sa#+F_$j773%Jea+ZAx1l08_6(H98N>7w3!hI2Tt}3JnP<>C^NSgw5hdd8
o*w}0o*2TboTTi)lny^P5ko|4B7a3)RE0x?7bqaJ=fx4>AsEr+hdXk!09n7ou(hTTJwMM_lOFg;M8-
D069bVI_t=W@2Ze4YW7FupA8CDR)ed|n8fE)f)b)>J(s4#!H6MtI!sXllKY21Tpg6#pX#lBpmj^<)PcHbi5&{>u66Z*18N~;_m?L
it_*68U}>hmg<Tr_-kj;HxC5GSYPtY}*&%i$9l{y6u1YIbVtngR&T3<F;vvws~cFXe7~gjk^?l93ojGszC|C|oi+wYh^3dMm&7L6
CZ`<RN~pwiq3cIL8DfzQ!to(^;&i)8(!f*t=?#lHBwaWKO7rz_pcgI!1fKAK=bp%(+`u(N|rN{?NJSis1ujRqHe{RH`D(9lV23E2
9|I0JcaN1BB1~dfn{PF|+Si#J@rUl?8x>zH3Xw%N<DuTOODlm|v8o6fvqgkHaF!;t<akfS(3}>LJix(Hyv&@|;ugb+Q`j)YqyS?F
0heW%ohZshl^+Y!%sos_IxJTz=QqhEz;}s+LF~32i((+Q4?T&-
=diXy|rwpMUe+HATFwa<qk>5QwfG#e7?`ZdR|NY1R?5MjwD8kAq0pQ$&gCcoiiC-
4y`2{?41OY>>b5C%GYg{5t(!sPmS|14UUShqTn^V{<Bwn$E2T*YnnJSL{Zq2E(Jnad&yZs-H!b+ik-
c93=?qJ|J&kaG_9<JunHY+$YSIO$O4Wgb#u+Cd$_H@$LZr-5NVDN?6;!kA@-
D_U%+E_6=ra%GBJf%FcXMWfrf3`DrO>6*AA1KUf{}ckBX(qO<m|r<{%WthW6YoCcj#Uaa@S8}}+)4Ku!0;+0K#Xk8hA-__DTVVG+
0{4hg|s-|RBk5m=rEio&iRR%4qs{*WoNNY*B>uv3Vq&)mogg~`l5BpUbC24@8*cMZ#KcO<FN82(`Ehq!X0jef-
7nsb}caR4^S)71A2NIhq5_Lp(tdeSl>pF6#RKC$T1&RLK<k0Qiba<>C;v>@UMj7?TvJp`FJw0u%W4n~L(3eMZbfDJIZ{RHHDJ`A7
S(fuAcf{1-liOA%>jEluGOt-;cU2NqWWVP6e3(pE@?J{v-
C10OMM(6Woke3f^4%8lub4T+Mx=~!Xy6H?9a8=sH7nFh&gO9B)HVlc>=}?IC3jj4otRdtzqS*ihTlc!WG9_~(ShK4Xji8N;89^Bc
Ng%mC!uoqqGEcv%={akHXfJ8*R2$H^=|Csw&0M#Qq??vS_VkI&_U!xFFKsjXu#ej*H*-
J7v5%>RK~IRS7&Lsas*^cNkAg5XV8T{E9ord-u8VoBJb>u?=ItZ?Ww$92jobWbsVqu;<PsfJ-4J_j`-
?WzR}iVmVdTruaN$A9sqFTt7M2}yE?z6z3Z#p-K*nZ=Z@d5_Sdr63du-&Evw-dJnaabou=#+wXe}cg()}buC~G1JH7J-
ecea@y_G#ELJ{ls-*&L67Qw=5oiT*6S>c?fz=eFuQ@MZT`|631BXmeJ=E${a&?-
I*t30rh++WEUoqVc`TBbhTEOZE{i`H+tV9@!Vd#SvTLFV2;-
kf@+_91pvJ)Y$s9%bG_Amsmd$=RCU6x~WOEK8?S;zXocszt~)XBt<8Jz}R7x1@y?v}*+roKf|q-
(4!0e%7ND>}!{YG+!_uWyTZq!#+F9R|Y$;s+k{n?sckXpPZ(XeyTR4!2o46a0{Iwm(Dcuc6X=$A&Y6m=%j>pqL`Y1Zd?Te1vIsKS
7DFG9vi4cQq|afRXnXZ&E1As_FXI^OT9`v@CzNBewUt81*6Hgtrors-
7Ckfa!C!iZ$BgOrk9c6^wL2hR8ny~+J;mv*uTzae*cVQg;^<FvLuyqF7>z)(h@^}0x+zDES+IJQ)^2?iW>_2i+-
3N5Qb8<HY=KYWYF~Fp@4wkgk!sGe(ZU?oxJ$9>;LIm{Yc4m7|>Gdho)SeowG-TRym~ta)P?IIleXU`c;hYK=IiNqst6~@Y>)&f}M
(Uo(16vYp6o2M9pUBZTx7z_0u84M}+|IUW;$99P{64HjcvRnC6aX(Fk4!T}M+vSea{0x$IFT`${cE<UC4MC1!JWAgqW=Ku#A;he4
;w!y~a0&9{RCR%_=d$#Kh|x%+RW6P@SAHB}iguJssO&7yM_EbiM;SlDuJC!vGDgxpwGN2eGQ(cgM$nw#rSO$vFc#jZu;W~w{#K?|
+Or_z?QFMBn(L?1b&s811GGN!A8!~TtGja{N$I}2RUKS&kM_Mu5Wf7FYk3cRZlXQ)3%NBV4HMJ3dJqbe74DR=nvRAv&S56v&ZPjO
V{fCE>Fb<sI^=PgMN^7nOst^8Dp1b%`2Mb(Ya>-83PYhnR#mLeEBx>nH|H0+MpV=>Ac7@f3E1)0DJ5h!&*-40*JbpS6(MUS>?SV-
iKipQK9gjpsbs2Fs2S(kozDJp0_z5m#G?IO^C2HQJZSgM3`l^o4mDs>8vXZPG*Eqb-
Sf3%zY?X>YN2Gm0Sy{SHmKWb^aK}mVeoE<#r(HcBa-LvD}ajAFwX4l_6FGkNoVeEDS@u9N=rs)#7fjz-
s`zEHIQm26gvT^S|Z=<un)WDzi@<71xmph6WiN*_dgzdZKepN(w3I!VDjP$cRZ}=)ENOUl%?CHOr7iV@<)?5XqutP;t%Regk1*iq
F+4|Mq(x+oG1T!uBbQDD!X}^x|q!g?vrtP_K)zK+i^%LNdxAi^U2&<om_e?{u7fd>&0kfk$Dy*PM^(+5SZ*5UrbEl{i)BZSX?m7w
$%}<tq<x$R0XDp~Ubw=pfcImCi)QoYgJ%x%M#TINuFe4jOseT&GC2?+Agxl7U6nHmGtI;>uQZ*xrEP8m_q;nF7P>0~rDgSbV_phO
*nIP3rL+{}M<>t*bmG&X?EfF(wf5}&s@JKZqCQJRmD62o6%A<V_D7d?Mza&(XH7I<NnF32v!X3r+!R?KDbRc&?f`*@(w+@|FS*X}
9i*oM?0|r>Unp%<e75$lkx5Nf9v-0ZN8d-
N!MaS*j9Pe{Wp{Y^25AB6njRdKrRVZDd<tq$%9W`uEwHtL#m`mk&wA1w#N0ObevC0jV9~f1Aa_^Maj!g#KDw~3Xwm81bPsfxzyC<
~u!~#uP;Pe3-DJhlJlWeiEYNXHdJvpXB*KQrsofW|BW5hXoBsU#(UyU1ElP|tHmPSt7hJEuMq2lM-
owW?UdiU2;OGZ+D{v(tR1bY=E{h|P@U38Q?uuBy}JBbjeD74bt4f+#5KPaHyRMnx$2dhqEcGXI_?2N_RCPb~!`~;wZ-Zs6M(OKFw
11f%AuY!QUAa#}`JVDim=H{N+VOmRNhI;tXI7!Aq<~wp%&PAa`*rU1TuG-(-
nhgVnsiI+yv#o~2**bxyU1L35PBTP0z%d(Lin7F?n981&{cix0fkiO$w+eJuH3Y~xXvnTxzPf~klwG>c5e2+a`cNJ(nl0u<k5da!
^WmjS^X<_+dn#qtWGKGMQmc|yd9HjSJ-SyF5vtyP?!MfrbirrzewTm2n3thn>7ovS6`9=5uVUueL8LlU;1p~TuQ=!b{Xc9B-)R
"""

_PILLAR3_SEED_B85 = """
c-oA*dGCVEgXQ~Ld=!H4qvOKbf}n^9iY%^hb3s{La6uFWM1Ae^?YYx)C!M)V>Ms%qr0Uc;pHrdyXTQB%w(jGfe=q-
0|M_>a^{;>C|NMKC__t=8!09I5Xtdij)h7P+&(nQ`{y+bYHU6#fuYat6{{0^xjriPm$>iOXwT+{FfTv_#I(O!AQOkE4m7SL1w`Bi
Lm&Hd0H$k3sI$%|;BIK?Aq*>4^m18cwiraS>5XtVSFFif<pG~ubwyOA%gUx)lIwcq4G9N}TJje{_sT9itHjUpiYmN#1v~|Q!jI;N
G-Eh)MtxplG67i6caZTJJ6Y4YU-iGs)zOU976KD83bu(et&<fr{_{aPiYW30SdC*DqJni0J^BQYZzjizlryad_n`CM0VQmHRo%lb
{9~+;x_$bB_rU*yf*D7c<w7YkLU9ryjQTyQGt^)0+Dm+vT<J)yVol26@!h-
zH?jr;4RBze!wEHsE62?_GAEDbxZD)+lY6hUTH8F1M-
}d3IUF*L2ei{p2+A0vw;*K6c13Ij8+6Wvol4J$iYIjhe=TPHVJlN_;H`}ny!J|{OmOx7erkli`7<N}ppBKQ#F*Y9!){z8lqFW&zU
=?_ds7ig`Slf5<Rv^MTZ^20zgH+NU*c}R9f^*?8=@xu;rAbiEIR;M6;U2`DJ_^a`L@aY_b)6k3_*XMqr({(f4_OlQ*#I!b`F2Z1R
;i24u!1Y>MH$1xpJ^T{s{*XGAB%CSMU*t&z%hQQ_xajs!`;-3X<V5DX=UT~y4tQf2v|HD-eB<6#5OVC*FHgF9mgoKOgpElKI{0%)
GZl(xI~hNaNF0@7wxyCF**MQ!^R8vz~)1+``2oVLUotoL+PrdH)6K0JXok>l6AgiF7h%u`Louzz&(3QW-zo*D#1{mX2uVY&MaFzf
zF;fO=nm`L6aHWf$nX1-POPzL8<(~PB%~GqP(s>5<bpraQ(*;A40hi2NeZ~u=gV7uh6r>4_>bGrZqj`+Tq7i!wd^H`l(2Jft6P-
JG>fp(DoH8tAp-H(WLw8F*r42m^^#ET4A@Wk{!=xE`<V3{xq*_uAkSWef|mik@#wR-
~fEPFfs0O_~N|{f2|t#iO2Qb9#?B<dp_*C{<_tzmofCR?`NWO)us8n9*UEtgHL$#I6)h74}KKK)1@OuyUVVf*PByVxmNsNRiltX-
sa`6K8GBB^(1=ZYRue%fJ;vkcNG%1^78QgvC=U=!^e>vm7~=pKRM2bW<vD@)@SiCyy0e9En?QJyq0bOi)_P`eaQu8#YReHC>$*+F
j4<nD|Nh}jfpJr^JZ<SdMf_ha@XbW+w#duI5RNdhF31hWvf(w?&{iVzv_zG>{TBpyN1H(^r$Yy5ZV>SyuSDB?|E~1e4f?@NTx3_D
8>1OwyPG~<yPyix-I5dj<`_`OHP7jhq^j-_iXnB^8P6usrC16Gf#r>9k`SGZMfYSpUmQ9c*vyaWT>3Y*+|DutHuhMWRR<t4~k0U-
vy6}%3e)YXKXSaGzWuj)!PNiGHkskt`E^&=J;G7OTb&1&vQ`y^?%5#USZZzQjX>5oL&j#a4#-
<r1Fz!d@*?!Xl+yBFT}$qoid$0rMCP7&GMGb&LOlOisogP{Cc3XXlM870ytCNvEw_?C8f3U{GGJa^mti%jZLhwQe|W0gRY8lzVFo
+f!bL<lV*`QW|9x)WiPX>;GlIrma#ImudVO4etmNZ8<Tbg|Hjv`x0<;e&k*r99~Pj<!HnFxHfw!wc9SEAZX`pb(q2ID1+QtB-
|K?5K$Omjg^Hem<VWj;roMa*ZxyzGA{PB_yCa8IvWC)bdDsK5BlXlj89g)qRPP_IONPy<5PV)7sKRt1m-
9mzu78}yNU6d%?3vQ`4~yo8<b^0Itv2CjWrTA6=)nq=j3UCQy6N!Snu8S_UnJnW*E8OjJAI3?s&GB;z8>91jIGxzvC@S?YhFbt9d
Xg+$el;wutLG?n%U8-
<iQx<9o^Y~Q@HlfqyxL{HJC~l>Fg#e=nm~lUGR?_HHSgJhIt46{N|?b8+EApWiYj1nWz9fWlm0DgT>rxuHe@7P$4dnaA^7qYpFU#
`r@#`p*=JTOM9<Z@B|S}sR#$ju3GwJ4ceiI>$d8O)tX{$Rn`bdHgP)brTOq$<G-S#Yd@ISCC!od+IF_$Wj*S6-
6a0yc>y<E>$qr#MlZRO>STKvN>4L$H?LapV7*iFh^R{wZF;AjeUiU*c+;ry2|jFA?CN;NRQc_*Q<)-
TZ5BR=tOdrane1(pKeq^58`W>fXSB9l-
?8tg!lMw3htAfCHTu!`M3<v`FM3^l;_2vUBLKo{F7&lSr^xf<HzL~@c)P>HJ=N&^=`x3_Yg4^z^l)_zSB873?ao+Zs+|;4=bR^CX
HXSbDEib9u~~gIC28hdK1#tdn-z_*O6o?<KCk`Luy$zBQq9A0ey`70b@=l<Ii}~IA;oLI^ZIF9o+z`0&JBINbO42~L7hQm)U0nNV
Qou0yke?UKbeV5e^+}gW+O@EXMI@W_(()J9C;Z%e@iP`b<huMX*np+!}oByEjO%<wB}WPH9{!y;d8~S!3j{5&!Y3JiNqhl&u?bF9
5gg$>P<JbKtb~tkbuAuPz2i&^_}U~4>J;=pOk4dRsTNXrPl}R?me^_d1<nk&e86kvc~zJ{<|WX`&BLO(gt{l+n-;mOt-xBhhVh*%
=~Z3J)rIUG&N~+{({VX9dm&pIw!=X7!e34p^Q)+Z*G;>=xg1D?WXs)PfxAUmVEWOJ(w(#Mejr?3=5KA52(z@gd68xr?z=C#z)vr=
pAjqjmuTH$quB`54%TAiS3bu7ornnYT-
$ByrcE~f(@p($$6nRbD>yX&Pzf*{~q^~otIFv=fBa^$@dSSk7u7k0f%bq94gMW4P5Gct{P^42hH16rhc7uxLp2?!oeY%9k3-
*j=3dQdpzTtG`!i<vUV7-Yh9VCPJdrnjFp4a)*Gs`@3;^ohp#BC3M_DVr14ex-9{DEYOM>2zHb-Z)>->e5TRCx5$t>qU*i0DP-
vD-soA;k2Kk8_49B*GTGtk$?i-8FqPG-
~>iI8Wj?(zFTC}^*fByAP@Nlos%Rm4Ae>DH~|2|s(9|QX@gZlqD{`2|&^1lD``>+3j^^O05^#t~RVLkqDB;CN8EgGkY7DkZm|B3b
Z|4Q}6kq)QP-
)4Tmvs@ST<Gz(U`%h}Q8|BIInVnbLHc3WBGFXA&z1O?N(<_TAN6pyEHVa;cbIksoHk&Bdh|apKc(9isJG>_j9J{Br%5^a0(w_17+
e^pJm<u-hvuN~Bm0^_ATj9pN=dZlmdQB_nW#7y`Qf=A%`S#VZxprGC?tNgOW$)nK_8-
cvO{Z0pZtu8hbpzg=hQFHX?;6H=+h3#WTYItpyMp)D(cmuYTeB(SP_H*n4DCodCusiYZogIT*5JMU?YYf1>p4EI)uB@}=(WZK;NI
rbc!tc!dADX2IW_mQ!rIwnLmN;?|2bWZh1(ReiPK2mEqrvtR_w@qT?KyrXo3N7ufsL=DRw-
a8|=H(G{jmdcszaPTHbj%eB^eHpH2Uf9fsBI+mclD1K-
BydzI`w1L}^p3qp)z`oi>y<9ix*vG#k0uNk&yo}SGq_QH(IhpAN7jX8nyo!GeGh#}R;;IU3BVpW+}QG9Y_b-
&r^a~qQ8+P_g_M?Qr!lCegQIMv4I71wkR*naXhYb)kOpjPH9?{-=Tkab(3@9?z-
0^h0`Yl3sxcWejDDC*o>w%J~T@6HtNy{PAnUT(CZ2j7atL1Ho8?cYQ!80vNbE<iw1{z`90n{uulz^1;PpIK@V8rx$Q9~flY2VY$?
zUta`bBO)Jv0`P-
T6!0b!{vKdxwfXaQQ2pA=g8XigTwJsSFo;=@uTw=tbc0g?udF56XnX8+MYhD&kfR~joYcbX8P=Wn8E0U9sXqk2QCfTCf8@6*6rWe
tbP~SzZqEZ>{))bpVpcD?RvXU+zt*klK-Bl#cHwZ^7lFhFCp?<zDT2MN8vh};xEU{pvQs`s`usO0rbY<H70x0M>#gJwf#QTJ^*?A
oNDbEQe@g;cNEz-
)<6TP1{JZ~*IqgKK41|tui@S5<qu5S{2sMQeWX2`E#z$Vrb6yaayGbX7bo$XlTyA<c1o+)dVLm4aS|Vk8vxFjxb=ssygU3(rG3!~
<9-
Zz6>O*g{qeIFeyYV_NgvwCh=P+#a+6US<xDwjuh#e+4s8Km4zNmpBU^86dPz(@Nl0hW@gS19uJ=0UFK1cMF^7|<n`2NW5yyVxHQ+
1XN6T{x@^}XNMq-2O(d;P7SBl81PC(q<(;75-?|5S~<+ub*3201Ch-XZnQr6SIA#o(lMts`gNag9B$;H9EQt0QIK!c{G&bv3bxuP
r4^qsHO<=wt5z;ifHRzRdx*{k^S^&YdoC2vU3*)>+(Xnog%yqR$J_cTiMg|Lyi?^vr0&G~>gzMW}Pg^pvoHsTwHrUcbR+eIgs+fB
M}CZ2XiO#rRB#@p}H&l$7Rr?7dOsH-*AfTE^fbRV0ccjWG@R4uoIOQj)i=Oo(rs}nwwg*|>_-
Dj^RWUhhiT_ZZvmD8;i=QBNFJI{j^AIn2Mz-&fYzdzo-#F>Yuo?q(=)&<k7(7IaG^6<FfU-8bNj$VIj;sUe~keCW!MV7>yKpN-DY
JOEWlK@ZWTQTuTX}r`0WOB>Cl%1pfnR!Fbb6@}m^Ic<>BI^YJfHxbxK-P*YYt5Pd3V3zJ&DL<2X>H6iG#f-
)nT+*L4fN;ZE_Q|PPq-=t{w?gBwBGu&^ND0HPn45jv#;;DUX?D(r=dX!`wM%rM0k-Y@-
+@WlV_<lJLV?x1_{u4Mz+LB;M2%X{qArf=lbRI^U3~=n^z9`*ajH0AgR=R7RTh)5KnXKaWJwC`SpVP=(pjaV&z@+hQ5BZztE%B1&
<IwYxnJ4lwgv|o@-k*g;UEXH2JDFL^ph2FJnYR&MK&hf8C8?Sj2&EDd-
h{lIozhH<`OhcfC<PjZT(ZU*k6bvO0dP4ew>`zldw8e+jj~gz583KP3d-
FV4#*QFWMsk7?qToyD}(ZZ1l0k2bk|m$a;Hzd72Ni>L|^43V_ChFm*^v)ScMs!jFiTHC6#I(Xg6un%7E{A#z?@UOcxlosCTye<f7
u720Y2-
C>xV_Iu2U&}0OoyDeY|7B$7$BKNFhO39rcK_obs5Sb&eF%CtYPve7DUsjs0#Lx)S%bBg(siJ>s`MODaNhy$dT=K1M>$BnNI^nWa_
CgDOrWn<M7r}H^Ii=<1Qk#3kR~2nP(~jP{dYb(p37lEr=J(bra*IMsI4ATe=MY8nomES>yb8>=gx9Jg1Vic{;jo|y-
aFdNKI`qb!pjGC$Ee5EWCam;OwL_u2>*ACZ}AOT-z`Cu`-rB5@2R~;7-(PFkYJL-tD)Qb1V~a=P2(6<O;6{^7kVf?O(vrgnxPkou
<aK_*?hucNAbf`Z^T1&y6=GK3%{3Te?1VI6j)%?J}5knD9@;U94sZQQq@-
esoGa>zXI$KgQe)R8HJZhgu$XZX7_zt?GJ4qKgM~ce?2?TS3ni_<kb~;bpVrYFNoX`DH+>qbzM;%j<XD)%spvzmFdr*;Ksi+B;U^
j}i#*4w<!KWKz0A{;$IcDVxZbDI9rUk9XD>{5l<ntZmEzpM5in0Q(`k*b@HoYknV&joYyWOs+ES0rvE26ouvTLho5l`a4{erTx8q
Sm;Iw(QXZ5pw=hH-Y2-pknQ3L9blu}?&|mZ2O2zH(daRp+S;(sFZSW0GWNitkIg#l-#W6hbKfW%z2%!-
<p2Cn5N!Sz5G4PNZZt5AqMLZD)uvm-{}u$fGHA40=VpI?eG!fb!s&kQ?TJHekAT$-
Z4i}<gmaFJXRQhl_;zn@_&Cw>hyBI|V6V$|$3ND0H7`z@%;H*ZgpoW3riag%S~pN6Y?5WD9s}`nbu?J6t*)p<Hml_yV_494+xI^L
>NWsE?;Fy(#z|W1Fd~_^!CLg88BxQpPDfyCoit!pgY-YFVCTg&^uCgRo2zHG=3Zr`0MfnjO{2`kHQ#Z9Te7L-
q~aIV_WVt~fa4<F&OhcZJU-{agDyp42^|Fl_>gS-{8-=6I<z1L@O23YlS5yIUgz<3-
KXWsl@FP`_F4LDIqLK&?Nzcd<qlf@T=dOI{6;IWl0If@s#cq-
*t7?2v5j!EL2jj?jg(5vovUWA(@?RHgXElY6m4t?x(zp)uMJsX^Y>Jv9v7bGw_oi=-
y4*=sP>;9OaEn{1e;xacLz+T#Odu+=dstgS)57USU7Nh^==Q21K0#;aAc>KQ7zgY9z469HkMJA-
<=W4ley~UPwR>sMK*!n73s%Pj}?Py&nhB2#(v|UcVVL|XKjpR&+)SvINP`kD7b%Ti52;IytzhWMt8+Ct~{U8vK!2H!<KH|w%9h|4
@ZO|t>Y?Yfa8Xbcf>XEs?+1G5wh4wV{Y=_x3spR)^+Dv7v3mqb_cn!8pq!WC(Wn8_ON_^vdi$rTz9-
y24eN^Lhx4J8o>F*W3;l_Z-lm&LiYR)<q_@l<bn@bZzYb+$#%S7xh~6Af<oOgw8o$4{`Wwx)WA?ZvMI6kmjM&C0PcgqAWh`nxkux
Shdk!Pg2c!7{_r*5R4E62j^<()I3-rbv1zgTwRy`2USojsThaV=*)ECdOdCu4p?-
lI_HQxn&xKh*x6XqmwoS3Bem#bV?TDf;kcPVPw5dGkb6QzUpMCP;hkQ>a{(A1S|7LBh>G;_lUJce+8rt1rba{YVd2`i_eoz6G9ta
>UpjU2NVJ}vjGW^*5f|}W0p7%Cko-
OiX_ImY-R^J~vfQTLolx%FdPi<cO^)B6)yH+(ne(mLojIj7D;rt`^d9ec(+bObKFZExwX-x1cvyb*ANAe5r<##I=1)j9i{9RGL-q
a(&D82ppV8v{%l0=)d^IK)oZ;=Aumf$|opYCP7r%sD#Bn?bA-m}-
byk(3L(TO#z<_?6Z^WmQ!4@9GxuJC3!N{kshC>mXsWX=c7&ijJ^1?7Y6EuJ;MNWND=&OWvE{go`-
^XnVZ+P2lm%7NXw$$zTuXJQYztBOKJ&)1J-nR36a;C)oQNGiLuE}DBtT%Q1<wSMNHZg-
r$OO0NC<#*&t1e4X#@F<myyNHflMC!0TL?{$U5aKmA8KSI@Ay#Shwi$7$t1iqRdTAye_4%Y;8!qnCHnDQG9<qK}GGM8PaQnxQpS}
cn)lAwyix`)8b7QfIPhG3^%R1xA{_r)ND~k{K<p_PO!TROA@|R=}$tEqrIeC$^s7}|}DEJ9~Y_%pH&HHiO>y1S2wY*+8k6I>~72c
8F_Z>y$!{HBs6Pen7T{v$nb~ZE+uAoBh#=$QZSNCtq4*i~H;iNVGE0#lZ=iF_9h|(s~f_bve^+otM#eMfw+f=<C@D+~RsL5f_n_f
Z$*W4KO(V4%mP4B%#knD1F#TJ8<9AOWOTYxU~migRd7xd^h?vHwOK$pd><HOLaJ~;3jI7B9Eg4)#y@3+0M`(}4tcGFy=1hF!I2sw
HSHan^pDq*RStNqtdaD{7SqsUOxwwQ<my$G@i+sJqf{DpCsj)AN?e>+H5tWh&{X2Zs)6&~oB_eUR_@3OWbDsp2Ok-
u<R`JKS~G&ZR{!fl*jXCrmzP=CzaR&M~y&u21KnohqPH-tto+Fr6_Dsx5eGQhlb_4QsnDDt(65WPFXPAGKH{rk9uF<+|vb=pzqk9
W8g5ww1NVrtOU1ien4v{-=a9Y{KPqu~i&De4iuyMK!T|DJR7iG^zo=E?e*Qp-Nf^x8Y`xb8l5I+N94IHH!ddS90hEw}PUkCNB`n8
^yct-~3p_Nw)&DA2~qHXq86?jLrSQ`5=GF8#;j_NSn*?{Rpf9ak|F{!u}`I3p1V*tR2rV4mQl5`3%I3GwmX59!_t>jYMb?-VA-
*V!~vKH`<#4P|RbLjyoz;_ai$i^I!=TmQ}81JH>At0>fVd*t{#)@AB1(d-
Jr8rR}9YL!(<o)gvrHlP~@IfMZA%UZEol+ln)>0W=({^Y&87uSE+G#m-
}Q#(!M=R69CRqsaSYoMGPne!WN>c*`)>r){*$eP~>+ioc)aVXyx#@7)CupbR=B7ZykweAwu?LqcFb)`MsihKKI7EFKsHbT73*v*w
*xy-rgA(qKOQryj6H?b$BQ*tN-
y|@OQ)#muEH<bRYYmm?u)t5WvGBzP&5DCbIBvm<^I^JJhs@D^7vvTK|6uW{mg9+#qa_=A>n0oL|(`R`FM@=D&(_~2Q;a_`ss)NYZ
om4*%H2cWS(RFg1@Dm8E4!Q;k=#|s*ni1Snosg(422W=_9QKZ<#r#>Nj9oRFHz->?0<X>X5x?uw^}PO*eg%hV_H((98Qt;vGvQv-
Yqrtzb_u&_?5Tdu-)>N-yiF|omh7Gz)eIUrCFSLdS_$f{2D2$8l*u&3&3$E5)-
_=>!|wk#2{!%{1)DAEzq4Q)`!}2*8%+vpQWW0C=>PqhVB-)lD};Rf&3SL#Uh=l?iqd^DW}s7E;&-#M9@&G;JaCE1QY-
r1S))@kA*2l#b&Pku%xaVPOU#JMopd+9^AB6>Un%WLjPiPpL3PJ$S0QqOZ^de*R2Osjygdq<^7kS#Dd!`9G$xPZV=CE)`49;?G*s
&iadigmRNJ0>d5$9kRM|iCc_Bkh7?i86#nS`_bUc-|DjBxyvA=8H+o^_+&)bvE?h0GKN-qgS=z!t$(Y?pp>Aq86u3u0iJEQbwI3|
&VAzTEy6A%X7706gKW7Dk_a_Ny=MFS5=+Q+f%vVs;k5e1!Y?^mk*r@GT`gBNpt#`ioi2lV`@UqK)kuEwACWzRD^X}K)#g<2c1<ju
L+gX_z|s9~lIKO<{&)@E^^0`xjPqjxNJE}NNeb%=S)e8$4fQHGBLTj(C;ihjGWJV>+r=lGcmt<ku~6lu@d!84cs>F(5DfxRoyJhr
I;;g7n5lEH<kDuxUVpeiI|6YN4I<Hl^vkY9Q5(Ed`s+Xwam^P+0_xBkQT=4cDKc!BeLLNCNyt8AvP?q)q{y+i3(<_N;L2USUajUC
j1HlrbS{|-
Kl5h{Lvdm6J|%~`NqE~~8*%y8B7M9GeCxsUal!(?ZD_Bs_n`R#m7DY$njv?hwLiMF)rjmK|PTFhosiy|JtEbK4*o5ERcI6fGw2?T
9-8;@f`kmx20cz#c}ml1AJc-+6ODY50&{xWDhOW`N#9=0rbE^_nlM)4-
~FP0x6Z=2~ua}xWwnDy9mT|=Rs1Uujrx5pfT`BRE+^V0@h9mY{M3G)0|IDe?2h0+x=bY<v<=OsGby9SaBr`C(pfgIun4D*{^95eL
V-xb6RxY=drmwW8&kjLXPr)Sv{`&7Wef;w%gO3_|p?L>D5&vIUo<=6IScGrtGMx>qk^E$kpr|b7+Zf7`zL;+1suQ>Y1VZL^#`S?#
{>Re>B2D?oS6ee)Oo4vT@%f7JazxzK_Zl{l}Rz5Sa&#s5!sn1ND5cTv?RH<UtU}p!{5OTQD-wm(vbU9cLF=D#vxJ%;%Q6YYr80KH
~AY(FMQZz{A?S^E=%Y-V}B7p7H%$pH^5OV5CxfASn&x&{`j!mMbmYc=^g&z{=H|u$o8kYT$_vUvvT~-UAYGT*m{#)rWdg@L`-
H0~yM$QL<fhiZ}On49DcQ}pJcl5Xw4Me?|C9N=uC4(!S3>@b0U0g<5$(lN734F?}LRFhpW0#p30tF^}TDQaT=Y}<2_USO}bT*s2s
DiBGKe#s8y{p$IYzNau-OW31n=RnzIbBZ<v&jf-uD#`^@e;GF->vdXU}(k2&Vd-eyVk<arRq{y6IjN~ACHY@&Sr#jfqV`Ox42#p+
t1)PuR5t(&W}R@-Th6}E&o)TG86Ug%@3szYxmWAKQ|wG>a!Q$tn#l*t~RIrAUKX6duzfRz0#w1i|*&uq@-
SRv}0#g?5F(2cav^$Ew4fj?`s)%kuLbFZmaDduWIkbU&+xDPS^si-
^7eo_Lalnc{V=n>k+jqSOMsF28wVWQ{(9TOR(E|Bcdg2WU)M7U9|2dm@SC$Q1Pfy7HMx*UjTG<ef*kl2q5|wyW>x=O8v~wr+>&eC
8kmwEhgu-x|@`hK-!)O@_Q1j`QaT{-V~U*&hhq9K$~lUz-IBQw}n)?ZQEk|d|;?Wi^|l~kB=uKeYO3n0^vZ5Q2*iT+kfv%`e+0Fw
()sT1T4&x*GgwLH$IA6_~p|YB<b|9l54HU#=QJUdpy|>&VVBsa^5Jl2)6f5*@_<MhEB!=DxKDII1dK#x$Hg>Yfc6ya(HHU@G?orP
wSmgWRjKk=M&1GaEb8k1Kq!co;qvXy@B<Jc=EYhuKplY!5}J`=IHcFl4WArV*ma)Rgqq|<4wc224svc3|VMtbdVE~Z_)bwtQU0mo
x?!Cd0F`4Zdw=c7;FXpdf9uZ>k2pSxd7S{<U-
~zMM~T(c%@siuD#3c^M)RGLgsMo?>LKdVl`%>>I+WIBgBt|vMD?&kUT$#vT;|dv)OM@<oC<%2yu*_;)TZ84R!b$j4<SuNbU84L@4
oce11hFxmf@od(_bD&5}&`ORUBKzEv!Sm?gF1*~kVNFs`fKVv%b6J6I_X6h2ry@_mJ9wLExoB9#!iU;A`cu?A#qAo~q{<wtlz#@7
AD&CKM!Dc3zF?2q@xwK5rT$y=Ronp-JDYbAoL03)jR4#_rf$DQE=?Z}lcM-kG@78J%Juj%L|BtJ3k*P;Ncm;zDQ%r9FWz)+o3s+W
EGJVQhyE&iHJw?e(Fd1eaq7Q%<MtM60i{`{*{@2g3Z+h!Xy8TB%=QX#ZXx2x>e#K0vWzu8t9D`}7Cxwu?`W3~0y;r+F-
goEPH=poEanQc!((K~MvnMKgOK(DD=gHQ(Z@tcnav*qRpK=W$OB@&L~!@iuV@~M&V9!%1+)hGFM>fgN5+#y>-
fnhDFf%A4sjo*XC`qP)g!g*wgo?Rp9HXdH$-wQ(MZZ*?(lki>@Kw>jGKN{4wht%;SayzD=-
|j^u`S~q<;CBuV4OTRS`s)3z#Qohzzqtz<{_`|j@Tc!@%?0M!v$-
RhkA)VDM?sbrPw9jopP1NeZ@R>8Ut4n1LSD2Q+>P^l)Vp@{%{*+kb<c*VZn}gQz@ckYsuD^{L%`UL8jGVJo%*}`vFO#u^(wowRAL
L$$7rLhOKP;@<XU*#gv`0%{A-+EAn7W02b0-
%Gd}s>YtVFw%igG#gQAJN*H0ErBoWiT6E9i68JKMA2@)Q#8&_Qy%N>a?6UTPUhmMkh*8jRl<M;5zH}y3n_5O_3_-
n?UyFde8j{Ppqe}eA5y^UVQF75!zV$<I72N)raW58!xZx!pnYWzUCVS}<jab+2A<HGHB!}?<5fN#BM_|IkEb}!a83BLTUSew-
`kDgzfTSJ7k^qD$8SoCJ!qRq0dcA3lEXvZK{ee3Eqw*MJaNN>>U!WpAO-
h4Le$Dd1j3>IcAP8qhO^y(jt!|r$nFM`^Pj#;=dAUye*GA;kGLrZ>}mljbp=<SHvC{X_NXJ^goq^qtOq(P_h+8C|iJK7_w=jDdh_
05r@HhO0j{k*dTP1(^n_mN7w|0z@PJ4&XG0rhCJO+eM(cidXz{bCK_*~iY7h{SgY0C=;c7;fh`rUU;~Y6ooypgPZU>cp3QWuX7T=
Xmu;RlE3n@32L$wyRS?dTi3bLvrnpwT-
l?+4NHZ)%&B%QvWLH_jSHqpUgHyfJ?pJ;)c4V4*T7F@`M{@4G2cf5*v2_haT5GsyMcv*%Ug&pK)w{gzmS#>swPlF;2g!#d}+Qv(b
mARN0yBdAF$E2fum-v87oD=8IeYZF0`yfq(T>jXx|&ish|uWO=Mu>I6KLa1kKP@eKrp9s!E9o#wqtch#b3gN#%-
+$@?`YP>lum9hPse_F2d*y_q?5y6H%^PJM!|8><hhH42&0(+s`5UzFJkfLxi#=|lBTBMADtXq=F4h-
o07IpocKLiF_HM#WCmDPf0mCBxY4~r~3KsyDVOHpbMvs;x)VWXY@mW}r9WnFY!VuGad;>%(%iORDueJe&~S=_Bs+t-
ekw|<$kdyFN8iqY<2cR1d7v;(bh=6QrLq%PjB2J>6**x|c{hcURC4cr>np)hjtm|rW4G-&sf?Qk-
d?Pg<hex24owEyLeo0Y1VeSGZq5d=bm+Dx@vHeBG-FCOh;p?(WK=NfV0ZPGqyI714rbl4l&kJoO0khK;g9lBL&>wLY(cD$Vly;bd
a=~$4x?|jI|rcd=}jr_%nQ*n4w=kR!^$eB8w7cn=!)O*70IjPB3_b8?9RXbhw9Enp&Hh%61@KC)%afMkIfctIw=3Aoax&=V|cN-
G?rkEyQZhG$=xTyo88x=uYw-
Lg<$>=}6Vx}-eRRY}VYMtIU_3?L<w%+oe;M=q18sL^+3H9rPKL*e)A4p?AsCZ~F7<g$i^u#<*OFHfB-kpWLD4{1cSf=D<?Ha7!cd
hCKyN=bIn!VKNb=CuFFlto>ZV^G_vhz_i2aJ^>Oj%896@dLSIS0NiAEjB5uuqivzv%qMu0x*zCJ*Bgao6kOf)ZA)HYQ#5sC<S6))
J76R`2>%{y^AVT^QD}zxC(lvH%r>!%(}pb;#}NUHa7Hcl^sO?P%5>@wi;*l|e8OTdixQ&S$rk_`UehrSbZXJ-T9p-
`QmAGQ{mhi}3Th={e36ood1UK;hU|4x;mI@Sxsvwf)}2^j2Y~i*FmTp1a=TK)nYQsQq!2cgNTs;wze#+o@r=%vPW{(wGq7_%^A-
_{b#~kmhUD?W|ax)_^xtWgxNiMKsiU`WQ?{0#*C<E;SarnT9rNMOywinFzROhxf1WqmZaqTbxP2NyF?)JmE_jPjgIvEB@Y!)O#?r
eTG!9fyXyq!|GeS8g#PNyKp#=MKAc-Zf~u>sOPx87Y<ZswJTTYf!Qi&vTX|7=ggXo+vLb3_PFgu_2IcYt!?YC(2-
Wi6<{h(cW|C3PiwC?Az7Y&=+bhO7Nk5ctKl)Hn)PROJb2kx%^=*%{Z&2@po1%YVp@Zsm47C9@yV%LJkRekOa9dxogb}WLfr_`gnP
wYomq^sMXstR{oTHtdcOsjUdO1UP^CJn_kLpy=zXUKW67sb=)Fe$4cF^k_YZ;hzzVUy+-
Hr&mD^|LSF|;E#*jGI91DsVDv>`hFSEbiU(-!YS(Y>;7jcna=`Unxxwv-
$e{9xB_U+ss?HLe!FercNBWV>6_8rE!VNLnoi<YzMvHdHPo`go=r9Sd9=<GC3Aw2?n@?M49aCSWAcsJGT`06g=*+)IA<MsX+so+8
GcJCh7%uzwg*kb=>ckk(*O^5jSx_Bw3wVD9>$$6h@$9|O_OO<^miKBb?%UOU2>=BTuQQp}?q31@Ir7Ct)VpsY>(oe}QHCm^GOEIr
!H&_BsLan~J1#(AjX?trSZ;SeM>J8`p=hR{zoi$<@-
Qeog&)t)7MqA}aSnPUtx|wswI8a8*R^_y$ql3UyHv%(>FIlaE4yPn{d?TS+aaUC<ZGUDZI1Y>u9pN?UUhQG$M9t+RVP9G&d7bWy^
<q3E7ZH92VszCxIg=OIUywHyhsi6|>GQAlWyLK?CgRWjy3~y4HzOx|2E5l0j&Hy2R!)A1swmcy*m<2WH6J`pQQ_MIP+@PvbC^D^%
cfJ$s>oc9|JT#F|NKSoukro&<2bzWZ$zU>wP}(jT8(xC`+qo&^Uam(_GC<Vrypxx@i7n2=Ve4Ur@L<^2t%QTO_8po8%JJmt_)0d1
e#$XNBrWor29t9vtn{P_IPHy?yLK8Hea}>yLVRfKkdyex%T4aq+=(-=Qh7=kjIwU-DdI6TRa*=WGqe-
<gn0nb|N;IeUCX>_EP?9P8~8wm2RYeTlg;8j3^#==U*mBtyXA{N4VP?x8_{+L{8!k)jYvbf0xuBPLHnYv31?}VXyL{Zq=*9NqUFC
%6_Cv<RvizUP#yU8R=}`gW~Ror9z&vL*NwmavP+7=EfcJHP^7tBW=5iKg|PcpX5(F!I5@PkkoQUJ2AVy?r-
_qsi+<%f0e0gq{>$8ebl=pn#7+@zMs@5wXw3Z#ow!YBpO?oTxEglhOhoTzv2EBMxQ~p>;jSH3-
bu^t>bv`0AWFCw~xQ;8F!5ko&>jL=SJ-(-
V)X%@s_8n{<IA?Cwt^u=S__ywKIK`=Wf@<=_NCI+YLULzhb!wx8F16ykYp{HOk6ro(rD>w%~=hdJfXZsKTiCF1<c>2Xn3Ws^s56?
T;vfksjTb`-QDUv-9eL&6>1Wt1J?FT5I%L%WLplrw<nD>gl01JjuYT7Dq(;D_0sA(|&Dd)-
J?49nqdsA%JV&7NPemGkewFECOzKP=&XC_#Lm{kEqv{k4Y79KQvO7-^L_>{@Sviu)psyMXCo3>A|`HvD7aO*lc-ms^0f*S1tk-
m=(0z$dG*xKyHz#X7wQg^d~XPD6eYswA{2CM%`?U_$Lmnk6gEV)%@+{dqrGtuuE#;yKc{G3HgS=OZdLDCeI&U0(P66bXOh7IWIb3
cFD@_C{3!}$~)q~*R|t$>&x!av|{JhI{ijro%Rl?H0{S@439fty@l3?<z!AHj~>Qk5&0bNN1TV(D+rwksQZUgz}Q9~Q2@y}lD{8Y
$?LVE{g(nY{G4t~4A<&EjVuM1HsWJ{|L5K(+d3x5TUES~!w%_<z22<f1D2W}2UB$eDipqO1gT&qRZx{OdiE%|n$BCihH@KLcwqNV
&t%$0N68)yrshox8XoyOzlsuU0B0Z`q|Mo#(sOxbT)m}MF39d1s8gbPJTYmX_@3^z-
CUC%gRdtg1l<=JzEE@$#ZPHG9iBvlPeGRjnBE`wI|_|QS@Dh-
>9OOh6}k>Q`i1a3`nz{p6aDHwowR+T_8ziZbDA%Oo+eAr5QHTwt$L4E(nNa9w{~2)+m}AXPNtTBCbqj3-
W=VRVCu%N)Nz(G>&|Fz_Vz9P;7>>suYW4}`Se!iIomTeR<1H0AAxdT1bbi=bFc7N2C>J;Y0zaS_K>){eJ(?5N?`7B7ie^*RZjk43
7|fUo~wD^`ubNi@~RfrxoHXN3!lR>hvC(G_}K{bpKb_V$F39bBU-
)3m?^6Es|{%#39smgu!h6oB#+lI!slbsQP#5=1=)=?sMYA(_Hv!$eAs*4(T|<>xcRzC)mAs4gT2JD@yu6eqo~PUux=mK8j}?#q}l
Cny+6B_J@ehgksUGV@So^Dkq+S&xC!al^Z<Mi&3aDYBDc{)r}~E^5WDwTv}1cUa#2QuHh&??jMIrhA_jYr_eqQBUlW>8?#|9V6=M
A-CV)d2GogAvlVKDz6d3%Ht#R8;Kf*JL`i&KR2iGHV@mkJ@m3hqz?`13HA7-
Kq@bgq^K$D9*q0a;0$@_t^VYkU$bje!F28L`sK7qh5N(Qb}^>=+{QZ(Y_kY<*F=G~DbI6Pk$xmNt>xEsv!5ly|hzh(Uun*}icEWN
;*EnH*w;|3p5e|3shrsI6`zyQK(#TV@+y`53m=Lt@ZD*_uVCfdV!Y({wH)zginZXlCm1{Pk8M)x;|C@oDVKSA|&i#x_9e%33Iy8V
KfWH>8^1I9;r511+PdhH5HDu8Sw-
a13|wO#Uju*@3J9XSG}aKIq1bT%E5M9Zcd8lhNk#Dgr2cjxqN?KnuW=ApPB%37j0YL$LE;S_l#@n6TUhns-Ezk@bbGe~sQar~1|4
-pjqt1oQhd_Cz!_kw21VFD5Dsi2;jbGI>Gtk%=hg6jRP$#3v1snTqqU?@4=@%nI4C(cijE_twg=+$!ixqnZuulbJT6U-
d@4MHARPg@7^)})qp;8*xqd;3sthvKILKG}g(u2~+mdFdsxp|g45#I1}<>f8*Q^J5+EJC9kjtw6<X_Khn&F2uiGA2=)*9rwJObO0
u_>$m{@m4oeq{|K|ubnaYF?e&4fy@?2U#YQNTS+nrEhs_$;g3ce#5Iw=4!=^Ir)=vbS4pZT<8eGxwDq?1vdzTCtWq|gF!`<3=a!;
pK^zhkoe*9rk^k|$#85wBV5PsUN=J4%{{?3%&yV`yAXFoBiIaoYqx%D>^ll2;#OB?9*^6cHnTsKM@D{Jm<%V*l<GL^f61ZET;bMN
jkUdpt-sMmG~>|Lhw)#d5AofRvO7JAwsmO}7*QW^-
4R+Egjm?~6kUY+AMzUI^4!Aj$~(!(ST+w8tnfgbKhueA;NgT0EGwedQ<?(dp?T392s{L8avi@!091CET9O9Kq`<A1A=jbCrGpOB;
JWx1Mk7AJ&&3Bomg!+9Hj6Vns79$u@9QtcJ~eALLz>@>W6NMAX#o5$imezfoud$<FY;{)w78?<<!mVppTWmxU(O!8m~IXjxU>YXL
)JcBg&)}H?SkjvvBPj(3oyuJhQ@X`mw*M<v=xv!RJ9;>$ZX9ZB=to7T+8w@6hb_ANuE^j6~vGOzC`F(7G_7?hnn{S5QO&ZT0asEu
TcQO0Y3mz36=6Yp#RJW-Q1#IG0RxDb-
N7&SaDMq&U$MVnKhQG7sd^(FSns#zcAM8U~hKIvJ0^!pPiq<4f<6^PgWCw;fJ_LD)niJH$=jn6bKHMYNx;)GY(@@q8;q&<O8tFQl
U7q2AQh$42+=*2!;N(&3``Ygh()HawhJ%`L$s#~GoRN8)zxG*wNY3(SHqV-
87_R2u^jNNz@9XWvPo8zA11}D>rnu5r9$qom(Q94Jn#cC_4%O5@J)nYEe9(?HiA@`u*ZpLBz5;smhwdj=i&N2|(EwjkXBRjfw#hc
0y@5@BD}_46FWf-|XAjMHeIC`lzgo|H`~!U65Vgwp2zf*8DePirB9#m8k5&_q?$W`jDPLDd?}-
r)yOi$I7oNeHbeg{X%r21v#sfNT#WFo<)?GBhmezixukQ4z(yY9OL?U7Rwx7Akw^irRX}6DT3<cCurnaWp(+xo)$NJO+6H6b7RLF
{Yk2`KIQODBT`;)`zsv0}6C1$&hFwV=<<h%lQY@4AFxR@fG+f2xc{C0?2GNwoaI4K95mm_J-Q_w(EfG`(oBtF!=zhoTC;kqM?Fu%
$Na>F6zvKd@&CN&mxlO4G%F-
k`sUAfJ;>$zr(mV<W0wehfCzR9J$v>_IGJn`vlnr6soO)L*63UD>{aMYcq;0HtH1^nK@k7~2Og6}scv-$g#e0?NDUQNUJeh<3-
sxG#KI)hfaC->eJ`8C;rd4H`Q)brjbo#$uWT3k;eYleRbw}TSx{t*94g6Sp3{X}&yYXhj(S-th0-mJ>bUPj*$J;8lBp-ii}2k83E
namysEibh78m9mJ0XdJzZY`YuCd=JHOK$gIxK}o6G-NLQ_57~!-P$W?%{nTCx<0!2e({wT)@xxZpWV)N`>r1c3u>$_CoXur(f3-
jLwMxIir7cAC+t_YnbZ`wsr=+#*;<OhoMILdvsGL7M-ONa_O7cnywgGNxV5AgnQopBm{<Rm$u#(y!sb`o-d1`5d@k-
_KH64oQ`I&%?EBrB8Kc?nnRhc{7G18fDZXX!$8Nf%mX)9^FHC<F-
fZ~eIi1c@frhvL*2dX&AINoU{IhiTGNh+x&?`eEMM9K>I;cdFh$zY1XW##OAMUY_J6L1Qb<JyDzp+M(J5`6E-
|^bX8jO&3?TC4`6$4v~V~al^i|YC-e250Lp`p|8vphGdPW%}zUufMK5AfDTq?UB{^!!b0DHdulj_5aj<7e-
FR$K=2SwIz8F_L@msYblniR3qq<Njb1(zuo|!|xnzPW^GETolSO0LK~eTJ3>m@qm3nN(6=MP<M_4!@68(alJw&(`}AEX1uE{Teb;
`&2F)w2ibRxZ_YFY1N2SO@zDdRr<vXyRuOieZD4g^pq1H_7!%fgAP`WBwW_idO3|?%)UsLcO<kKV@s05lR$a#_gj6>L88<_1Js#w
yHxuBpNNcZkN*403T<=&(C^8XS;M3J(z3v>WBIgD}z60{u<0{E;u5G|UFUJOIh@F}Nc|o(K*J!T5A|&!4JsQR?^<)eKd8w!Au@`>
lvw7!W`~@t7#}+I3obGy)wH>TGp15fajOPG5ZYxA_&;N4TCMYVOA;(+UY^L<Gn*3z$=Nr!n4Q4w5>s}YRT2y0#@K^QGP$>2aZFuI
^d15v5$B{Fgpj*)W_OovB97>qo0I4s|f4DUQq4vCu1k>dDN`vV~cUA92%1s9IKs0EzfCc-
zhhnuqJ1m4mO4wN+mD)S=i6Ug=k9^S~cWcl%iuxTCuos4vZqBSa`2r%unF#bwPUGkR&a(4*q5Z*6qrad^<z~&_t_x>L-V-Qs+_`7
mO{Kfpmqo{tRV`ajM*Y9z9FrV}9m*rKSMz%(>`mfu&>#_^-
?xp9^gOr1bam)l%T5`On2#A}v+p(!+4H79vb)$k>RAnOW4^If*j5+KQQvMj76;EC%W2D0d%+M|p!!t+?~M@IFXnlCyVbN?bvH05e
BFjT$I556d)b=`E1!F3xp#KYXILpoo<(NNz)z-
tvO3wfNx(wt!5f_SGmhYR^X~tU_4C;`?O%++4`v68TYBO(D(*b)A8VI#E4KR^X60X2H|6uSp0P*yw&ugx>)}47usaZcf>=}A#-
!qilezf<r`<1g3wY{*JFor8_0IDqK_4};4&Fvfe&w)PCnCgt>*7|vcqx&V_&Di_<x2R8yL0C>Q6r|*OnWSy?#8)zcwFJ*JKZ?aLK
|PNKM)rDrIFQ3;yQu(`fPiP7r;>SywBx5Lv6&<Tat;j<~N8zVZm7F`<=#ixIKJwS~cbZK_7GgY|U)He#N74RXnM}``2G)u((*36K
<_~M-_ITFD$oubStFfO<n@beeYZLjyat4c73t*U(j6V+V?_bp5a}dcS%b+4#P*IGl$5#-yA_FdY=nt3`P+I9B8piS(iQRu-
A@<0Ij5GJV!iIQ$UE(QB-><w{W<vs_i??e}-ALns3`Sb3}oP_%3C>y)G?%w|#HU?0lzMjhR{SMB)#da-KTyrS{+^FYXx4n`^qw-
R-Jrd|L%y9l)BQAg`q3+zyD*U%T&P*PfUBJh2=^#v#Uc4;d|?*FQ<EM21r~p>-
&V@6OLUIRQ+>r!iNEbz^z*N<`m&Ia2t8Bc`E+I$YvpTVOeN+5D}(<9f03sLUXxLB^WjdY`LJ_~?G2Cjc6sy?)wyv^zl<8C?pl16R
iS-R~OX?WuJm@6(@)FaPXh-C~E_%^%%6Xd}Xp^=i+bo~K=xG?-BaOGTB5ra<-
vRH~l0RGq)?f^>9gi1)15DzN48>25bl07R?1QyI7uJQ<}W6dm8y?dR<4vu-Pt_GwMvh%W{Pd_!falv3(OmE}fegE+nl;9i?9b7*(
gl}Slk*EtBvy_Es!rCL<<^ZmPf-
?r$?A5X^JN8Ug+G;z!kYh0dcckmnx|8ifc@O`C^6y6BNyaiU9G&XY=Z*4!%V;S}5O9rDwNqd?cKM`}&A@15*Q{%}dEUPb|hcSz-
>MhElc+~3NOWTS223p_!v|#^gW*)!g_<I*_VY^xZp(lNl$orjtBL^paQ0b3tyhhFLKsY>Em#<!S29VdN&zAR@ZA&=|);Q;^7fnif
eJVtJsZ>F`<~$Sou<Rt0>MH0p;ohcKb8Ejt=|~j?yLMhYa$;m@&&Cusn(YE9D6%WOq9rMjroxs3y#q6?pm0#19Db`|DGNgygecLB
fVix~%}D5MJHO}g^dW_!yU)rq2uLQHw;%F~b4EM^FS49J$6|m0$!FS<V?KZl^M>@7hmdx0u@s(&pRC9vWa@2vJgR?Dq&8SBwD?Ux
%SBLkVTEsY>mY@Np<wLa`=zCHw;1{!YCTGwTiWYBu01|dIlf6B`8>C0HxQhN{eeRem?GQqt-bw5eW>P1I4sX`?Ri*r+*%<Vi-Rrb
ZeDgD^TP^LJ-
E82n97gBnuoL9>t3(Jg>8_(?qx)3+VxyQ2ZEknfO`ekqt~;T@rWqI2axEoA9pHTlj(pz%4IS8ocpt|s(_9;hx+$t3613`YfJ6Y$I
JAVSH{9{?#1pk3eQ6SQ6~@Q@@IUI#zE*!yZZ%)H*F5>-d3)6*b<4>+4={70gSW!>h{dsKM~{#TMVDxtfgA}MI(i9-
fXk%@TyB>1`jDS3K+WlAo0A}o2AaFXPDMv*<_9G{CM7e-
fSg1h!v6`ttuCv(kmvqdE?AD;NC!bgcsvW+I@&$7q^@?_~Y~@?P%@#D~_x0qlsB}LR$nvOPKkMhHf&&cQgMG5xq~tH{`kPQB<oE+
4fnU-5qKzplj>cp_9EcY6p`>gzEb!A7{~IN?iufW7rQ4Wv%W*;!z)hj58}gy*Wa@KA%?Ue10dTdmWg>-
*KoL8GM!%<v{cr%jdz!q7R48`7u5tvR;#k2Dh@y*M@$#Jkhjs8iWe;t*oz+euhtI1G=3bo7GCb4XxVKZLQI}8XMoi<k}wJ-
W`~1mhIQCk5tLtBOjaPt$7u$=nl%-RgQ+A)~Ac5Z(6X`fEAnqNQS-TinUvbWEtc7mH90&Wx7kJlGfU(WGf8X&?cEmpNh1tZ|c+DA
oWu}c^;1&nm(t{@8r`7vKcIup942}CRW&KF&lDEzg@pPWt_*nd5bX{uSdXhqMRhRp#lvz%35%jXJCfL-TnSo7blF9ycvI<ut3<;t
DV{St&?KjZFksqR4WZ*@o$+;=CNMTUuN)K1f9uT5HIAXNb@arMM^KS+WTnAY|3u~*gY(l<qrBbv(FwoB-cYXt3p3*NqD!Oiwzk3J
n9ttM~e>ISzomxp?L7|4Ej8BNp14>3`gkTeeUF0tNhK6As!&7bVE{$snO#^w|8wu<q2{j%WgCF^ds!Nwlns~)n!MmG=5{wx5C{iL
`$lr)#%sqq@ge&aJyT*I}MVnLuy>AunJh~ODj7=RBvH+ZkoG658o?;Z&}1XqbFHqaX>m;@qJ6r#qRP^4Clkiv2k3SZ^*X33~+fm)
`mXdP~6gw>*=<@PRgQUD+AV>pUlo(z2&#<TI{aM?k<4TsCd*{M;iS@h5A-
Inkm@&gv?Mn9My71Q8i$F$a=8aI&+n@=XaRzQhf&2cqd|4&|Ft9t+#wE;RA9Ddue4;*Dn3r#O$8*w5^VBj2=|z?jX)nf~}@4%O=3
S79N#$d}BX-;m{nmeqX9D=GcV8Y;NV4QKANa?2zm?WfAk9f;w-=D(_-|&Stw6g8IK5K)2CRLHXraR9C7-
5w~sUkK5<BO}%mTQIYzs5%Kv=t#un_o_c^vW?FUhQ*aOj`gY3S@`6;@P5el0vFMIS%kXdNYc?Cv#~;$`7W>(}hOe+Te!n(<Eq`+B
!;Nbs>b3#2?ok7rCNG0cUZW9vCRSIfGcaVIgUkE&YZuvT*dM=u#q=X~J1xK;m1^tWJLc2o{(7Jq2Uf4*&*^(bvC?_qTs4QWWBy7|
wLO6_$?iQ=RZR=)Yf{TOxEHMBx1Tsl6~q0pA`a_@3_xZCv2XNwGw=BX#8#7xXuIa^W#(9$uy9nkD`nHW0IL)y_a*aQE&*aFF4$G~
3B2Cj@xPa$n)H9(A7uYqryDd;qnjj45H!vH=bzEv*Z(#snj~4W$u=mKY}Eh%zgB<S50jqiO2dq#i@DA%bD&I5*+FlecIecL*qoj-
%T1<oN5e&=<5`?9dT{)_{tA4ufI+2HD?tA?QlUUsN%;X5B_k3e2UOp?ea_vT$?<G%-
Z#1NpcUjCeI(QMaIXHIcXq9(>vz7|dxufPdVJcM(%UtxrMk~BY1ZvktLV9FK-JHAWC+-
boxkmKEp9^Kym|DZRj4fU5%r>&d<b;de0{b!s@e0t*s3PBzcWH_uN`$x^?)lUC97Zf0N<{fq`dP$z|$EbAFFP<6V;anRm5kAK9c_
T>A%BiKGFs+tc?Lbbozp_4N$iDZPxuPM|?jykoRt!{te5{tHAX-*tVWoM-ueQU2^a-
$4wghZ$5v1(A5^cRx0E%O4}>2Y|TZywFql(pYAO<aGU^qx<}@>ljs}$=1kulZ$p<^2^ouPL#??z*FwCsw?)p!9X%=LBW!ui>SmwU
cHU*No-
A+U^`n^An$<NuA2&>0zOeOlI(UyZ{K&<!eg#@l8h?gwUfAqeq9KeI+SpwCwWcq@U;w4^%g$eM^KsnVf8ZraZzEwN5}Q|@o0~mP1K
J^b?9TJWS?z>@_?h3|{(U5jpz-E{Y=j5x_aXjij5h1W+OG`oPZ=4w(V8lMvE(pb-Y-
A=dY3vAXCuCk(_rQFm%J1VstXo7Vo5P=FVYgMTF<k3xcU}s1iNSWw?$Kw)C=qPUb5XdN;`$9{U{*X^6%Q|vit-P?Gv-
N?Jv*pYXNt+o|G9gg`5qo98m#p^}~_<kS_<7$Ghv*uDf{F>n)qpt9m=1n<*)aQ&fIbNeVwM0Bk=US!h<hPN>P{g;fV%4GsqGpq*6
5P-pe;ohqi8n}w(Min5lCD%`sEly`Ki5-
gev2mfQND|0(uQVmR){<O8Z4SBg?pZgzCFoUQ{dw8=pYb%6%uHv%8)=Y0mAQpDnYwh<NHY@7{6HRbzl%%A(FVcOwbLqSLdH7Vm)b
LUfV)8)EI=3e`Qp&8&3a@w34DkuT=yyU5X4|X28ToGE{OY^I!r}FB>CdhwsXpK{F3gK~X6GE5uSUJqcNL!b2(@Try8h5)kQiO0W=
ZoJWlz%F{7BO*QicbR-Mz2k3*s#*uYYenCmx2a)Az@@;&)CsBKmqQj<cz98+De+c0Dj2jYR4H)MF|N6pMcJC$@F2D%D?dbFRMudn
@hm*LQ8~+^sn$nBDP*kLkh)dD+d$@ns#M-
+PnoG}pxp693%Gor8J*b(n7H@p9X>Ms6~i?@waqdhCMLE;(n<V9Eh8AyH9SJD>2DK8iz!>WNdq!;<Cz=>IO0O|2L-hWD`-
VA*9oj9qjuT3Nb6?nPR8zQJKt-{e<ObM002<V$WEo#gr}_j)9I{M4^k%3f6Es>f1Fi;x|-
rLm43kC58hmCI#ufq(OgKUrzTqjKD*bc;Mic$Y+ZuQIooh^&rUo5$`K6r0H=IA&%oXGmuWo*()rjR!NKp5^q=Y1H?ZLpPhh)ptMp
UK(>EL9Q6_><_LvnAX_v{S2VEdy<A*p9yEYSn##IZ08di*bEfPSjInZ|9t#1Z01HsV}elH)IHY*llA?5o>0_t4GA4}<yoAkw)d^q
eDM+<S9-
YA(LX>RZjIUdakQ>8I3Gs~4CuLiBU&cS>t!zT*C@D8Rn^@?C68JdW4Ecs<aG@+yK?JvXC!nPuKG{+X(A<Fp2o^N^s}|YeZ2iaiUC
=QYQNk0*y^IoXJwX;{+7-
6V66kZezcICc3+BYo(?o>6I3?c$o~5BQeL=>#Aks~h8O?QPphxGOTNt5ktEKqvT$h|3qwHiny^@(TEZl$LSKUx{M{2Ov4snErsJw
`3uh1h(O#(9>{1bFqs{sRKz}o6rT{rbs@@4wUQZ#YXzQLQ`=99%Wf=$%U&qgY`vP_kBj!sWd1RIGV*WPtdh;mL;r7M(f07wpQxvU
@q|>$6mbi%nSGTK)KVeqt#^bKL6E7tcBMcOxIr-
u=<AmXx3>U)W=0`NY#iIPU{Zqv5TuEPluxAdcZyTr^Q0GoZ)uu@0VeGPo<iK0E%k1jnC?;v~yOXjWzcR?_0h{fl`^Aakxhr*X56$
*n1!m8b^h6HGG=QxQXVU1p?<jJ2J7dSM=6wzlwtuCW?lS#oTWcs(FPBl6ADmQajErW#f0~JHID%`{AIjC{K|^k~RXk#A*@@B}=Z9
A_9XVRxOPqXnNMUx?NR((*@4Z{VP6P*s&ntBF4d3~2@Lm|pN{pfn<GMK9UKglG<(6vKavQCFkP4Oqq%L>=@+3*tn8|+gs~dwoj1p
a3d>HGs888PhKIm@*pVT@l)jAdSydzx}uF1rfH`$r!D0yO3=Q(Vku18WUpi#@?->|-
_Xza{qcqU5Bkx!h3=IMkyB(T+vw#D*RWAz$9T$XBIOXSVvvUZqrw12FN<k_h`sb04#2NS3NV$L{=XTldKkoXnZ!Xx?FWwFV)d2~&
%Z4dlOqeQ9PoZcE4M2{;q1WZghd)qVJZxr(E=EoVJTh>s#xeISV9|ZMpz7<z{`Zq>YoT~|6${X&s?MqXc*zx#lhq>y7RszTVyV`|
6<sbJZ>+p4?s7*@W_(Xwv1pL*1MdyHP*yugwI_Lr&f}`$5P5JRx(OI?<yzzG?h*YFM5XrvMVkj0_=8jR?{3@Nv1Wm@Rt~?tcC48&
<tsQm(fIjPRvoDOniEkE%;4?e$E6ul_<5dIfMmPI-
YDVBvg6+a@N4>q#wSvtB;*Uynkl7iz@;yf%UR#lfckiX=>la;S?#B?l^XQTf1N}WT%f0Hi^rZW&)^|oZdCH3--iXnkR>ITKh@P+7
9q!kbVQVF&0|pWAM3inpD>c<m!%2Wu>zs|fP50ONizxNs*&2nR<~<X0I%dZP%e|ZYzT12_1xWATLVYzptQIG2>rT}TcaKB}TZW7{
t}>YN!w$eLozPWuT;g4?**@+vl4!iu#Yg$)KmRQMHvq>n5;g5-wfUC~qekb^1s#vOAPYIiDsj4GyKC|@(l_8Dci{A@e@t-
=_iSC(@_xuahrPO_Ok>ie9l!&uk$PwAVdn|&rsWeIeLE*x@J@kN<kS1D|J@FI-
35FqzB_$79J1xibrh&o6#|oP1Dm)XexXy+;@S2-OOEU;4i%XwV(w+`aJ)*SQ6%p!vo-#TZew#AWP!9=ISfst^&-
$XR4S^ig?vcZ?Ie<R{<L{l4)RjF9risY^{j?1k+ieXvRQ2d57v_)p|*LPtYw}uf(hM$oXKvIa}?E{E+gBfD@EXVjMv|f6yqu=NE2
_a8cS>#4}beFJSG|^dA!=&G5#6066UbE%#<%)+)JW<b6EKyg9h8q&s4|X^{(N&@%}XUUNl_<0>w{WC$}?;4}X^2CHNO<dq{28;GS
xFPE>!ev47Cz&QHZngxl@Ze5l34S~+*rJytzT#uNP)#PJ4UmZ|HzSHf&SyzSLq<Y_Sou(!nDgd5b+(WN2|s_A0aSpstie4V`RsHU
G<PjcDm5jWg?!5EG(dkCB~N2m|KTierYW7<+{eKs5MR=QYqJFI&8;;rvvC0|m8XG^E15!J`))smOS`(l;MFiJ;%QZuY$AuShsdtU
7S%!WmfIOAsrpLrx0_?p%lo9nPqdaXroRVvljK8FGMg&#v&Jv*HiXeIu2*L@Rr<%?mz-
C^^4qSeN@xCtI#x7!|uo10RkyO(3&rrcP8pO<l%Nc(!_RZXi6|Fj!ah4WzWq3a&ee6`^l(n}I|`Ny*NcRd7Vv+GwqmWPbF%=8$k-
$~iM)N3R1*><6ptIU0f9yFIl)p<1X=GPyjMXdy_I{zSH;6XT}LYyWg{3idZc>AF08;+*vMeF2}pPY|UF?s1x*POGF@jRAooY@H1<
kR(F@O`f;A(HFydcbj>b$jlE<8p#`{(a-
XB7AbLS&(?Iwkq+PVb<>VGCaxwM}2nTr~iuHNOLa0jNRCGk*k0X(!r9`?5evN3kTuxO|-
+pJS(m}T3fLHjuy;Asz1gPE?rjTP4j4MPsvCPDlZZpd{;&PKBQ}S_AKpa{atSH)p-
eKkHg=lAY)@mtlFLhC%{t|co6%7GN&K7x$NQ&QI?~|=JazHHwu11a`hnrk|AO1&#541QY^cNM$fE}xZ58-
2FC0D+%GQ#(}*S`>~?^2tf!-
YYaRj&gJ&3$2Sf(?58WOx#%G9o5y)yC^`s(1*{vtWYkBOR!B6<7YT(mLBmDQAv`0(ivcm0<9xf=3C_aB=eELxHFj;}zqWLH0Y-
PN+q}d(}rp#VHON6>$@+fyYA?BlF43k9bo0<E~sErD@(<x4QG#CoBF*UQlMr#A_1+?3<SEDwG$!k!1{Kofff7|OZ*Zl6!kD{$jAm
#vVYxZqnxkeAHUt6;k*?NQ1X%9rpQ+=>bcdczw&b!WO6@u+1I3#p#67<}v9!ybY^p4X0aIap`n3SRU0@WbC6jb`OK?cXidhO6@DX
^cpSk$w6#YeBA;)21Q^tasFOIP1JIy2*sHs4$CVwcC07SdX`Ab6}PXgCJD<OP0n&oY)zl_`wf8L4*;CgYB}$?I7a@v`9Y9XEykbz
2ORbQwXk*Q_5~;HA>JosLBB&kUBk`&)9zN3Z7SU;FU^`j^)5@mHAiPKVd04z&K}-
((~bee!%+8|#UX+_c4w`AEm3+Sb`!x&+InbDq?Siw{5U9CY2UuOozyg4*EOIHn2#Oz1y71`T#p<;w5w)qtPV9<#3r>{MLo(0f3zb
$9u)`wnz&5#wd&bAz`SQ&Wc2aoKj-4|3WD`V~43BOIb2%7<QA`2@k{{?EBJb=asDyAc{sE^z0XeU1FjR~>meZ%QbI-vJ;S$QK5bK
E6=OgPFOVJNsg1)f6or|Jpk>Y{2^iC)VxJS5y0wJJR6QRgtm><I>^dN?<+i?ePE&Nt$<LS<H`?aNXV?pfGrpEmWo(1E@*e7f7uTP
DFFtYm%#lS8E||t;u`Ot3v!#^V14%@UN9ORg&y5);-{X%GaBb9-
qFD%IG!iO}~DA#D>kCJTw$&bvYE#MBgrmGsh{KU7jGJ=^N8^uqvD3s#6Rfnzvp1oOa~EuHgBLtc^TMX&-
x+^Z`a8ixx7$lkrpF`7hvn+V0>5tZwXtDZ+MBMCZqny6kq$Z;Mw0lE$p(XMTCy^xkNCF%=!&j!pdt`hV0@TV8?r`SO-
S{aLn<N?K_;Q~eZ^#bshtKlzTSD8-Fcmj3%XR414B#6Ru^Ky$bJjF-#9;52v99YCzg4X5af2mI?-
X=Pj8%jj`mVbSNi6<*Fj%)K=jkU(&FIHl~gt5O+ZLT`CLOt<Tu27H>$g6Es+#E|QDG@-
r6zHyl}o<%eqKaZ~4xeqY1>`^1sZh`wEpnW~{GI0Zcnfrt7Mu(sDUhkW~99jsB&?xBhu7az|!UJ&G>rOtYNxbTJGaXcR%>^mGPPa
99>=|Fs(5ooCu^X;I<f~b>9NYGsc3+p%_ZRmrX5((HFF>6g4G+mxkJ^M<pS{EVWcXY&4m%%oeYbP!pXTu{CRJgi53PeSYuw&##uB
dtGTwEiRdw+L)U?s*Ru4IRZ4bTfBMzT3RS1)Ju3@WwOnMiJyx5J#AVh!(+KOull6`$zy?1W(x&E!oo$IZ^M2{0Ehr+BK0caim&K4
El<;+`+v)B#s7cRKlAxOZjzgpHoYJJQ$eJH{aNulX@KXPgxh<uDzzm^Z7m)^QH?`|U0ja~+>U6tvg{aS`(dpKC0mZDQ<wTE_Bu8Q
7=QZ;{9x@EV@W7$k|;YYn{YrM)=>Ialr8ev_Lf5bzr{1%W7LdOlD@Dh6ocg(#&=|SzUUnZKglDw%ptspNZH92anj!SYo`z+dW)4E
k$n2bB4hnI9~J@yhaMY;<?e}eM%t7B(Tj9L{QpZF>=Wf&8HG@Q&N=ctXM=Em%<OrM^4z;v0(#b*~Vx{^QS!=&?I9LTd^rT!;_f4<
-U0mtKUf&
"""


def _load_seeds():
    fold_c = json.loads(zlib.decompress(base64.b85decode("".join(_FOLD_SEED_B85.split()))).decode("ascii"))
    p3_raw = json.loads(zlib.decompress(base64.b85decode("".join(_PILLAR3_SEED_B85.split()))).decode("ascii"))
    p3 = {}
    for k in ("gamma_s", "gamma_0", "gamma_1", "gamma_01", "gamma_010"):
        s = p3_raw[k]
        M = s["M"]
        vals = struct.unpack(f"<{M * 4}d", zlib.decompress(base64.b85decode(s["Y"])))
        entry = {"Y": [list(vals[4 * i:4 * i + 4]) for i in range(M)], "T": s["T"], "u_sec": s["u_sec"]}
        if "ds_num" in s:
            entry["ds_num"] = s["ds_num"]
        p3[k] = entry
    pd = p3_raw["PD"]
    Mp = pd["M"]
    yv = struct.unpack(f"<{Mp * 4}d", zlib.decompress(base64.b85decode(pd["Y"])))
    vv = struct.unpack(f"<{Mp * 4}d", zlib.decompress(base64.b85decode(pd["V"])))
    p3["PD"] = {
        "Y": [list(yv[4 * i:4 * i + 4]) for i in range(Mp)],
        "V": [list(vv[4 * i:4 * i + 4]) for i in range(Mp)],
        "T": pd["T"], "J": pd["J"], "u_sec": pd["u_sec"],
    }
    return fold_c, p3


# ==============================================================================
# 9. Main Verification Driver
# ==============================================================================
def main():
    t_start = time.time()
    K = BallKernel(256)
    self_check_arithmetic(K)
    fold_c, p3_seeds = _load_seeds()
    print("[0/3] Arithmetic self-check PASSED (BallKernel(256) & IV64 vs 100-digit mpmath.iv)")

    # --- Pillar 1: 50+ digit fold of cycles ---
    p1 = certify_pillar1_fold(K, fold_c)
    j_lo, j_hi = K.to_dec_bounds(p1["J_cert"], 58)
    t_lo, t_hi = K.to_dec_bounds(p1["T_cert"], 58)
    print(f"[1/3] Pillar 1 Fold of Cycles PASSED ({p1['time']:.2f}s): Z={p1['Z']:.2e}, Y0={p1['Y0']:.2e}, r_w={p1['r_w']:.2e}, max_rem={p1['max_rem']:.2e}")
    print(f"      J_LPC  in [{j_lo}, {j_hi}]")
    print(f"      T_LPC  in [{t_lo}, {t_hi}]")
    print(f"      J''(T*) in [{p1['curv'][0]:.9f}, {p1['curv'][1]:.9f}] > 0 (q={p1['curv'][2]:.2e})")
    print(f"      Floquet: tr(DP)-1 in [{p1['floq'][0]:+.3e}, {p1['floq'][1]:+.3e}], det(DP) in [{p1['floq'][2]:+.3e}, {p1['floq'][3]:+.3e}], Jury margin={p1['floq'][4]:.6f} > 0")
    print(f"      Zero-gap unique upward u=40 mV crossing audit PASSED across {p1['n_tubes']} validated B_64 tubes")

    # --- Pillar 2: Both Hopf bifurcations & First Lyapunov Coefficients ---
    t_p2 = time.time()
    h1 = certify_hopf(K, "5.345856397", "J_H1")
    h2 = certify_hopf(K, "21.941908", "J_H2")
    assert K.lo(h1["l1"]) > 0 and K.hi(h2["l1"]) < 0
    assert K.hi(h1["dD3_du"]) < 0 and K.lo(h2["dD3_du"]) > 0
    bistab = K.sub(h1["J"], p1["J_cert"])
    h1_j = K.to_dec_bounds(h1["J"], 55); h1_l = K.to_dec_bounds(h1["l1"], 50)
    h2_j = K.to_dec_bounds(h2["J"], 55); h2_l = K.to_dec_bounds(h2["l1"], 50)
    bs_s = K.to_dec_bounds(bistab, 52)
    print(f"[2/3] Pillar 2 Hopf Criticality PASSED ({time.time() - t_p2:.2f}s):")
    print(f"      J_H1   in [{h1_j[0]}, {h1_j[1]}] | ell_1 in [{h1_l[0]}, {h1_l[1]}] > 0 (SUBCRITICAL, dD3/du < 0)")
    print(f"      J_H2   in [{h2_j[0]}, {h2_j[1]}] | ell_1 in [{h2_l[0]}, {h2_l[1]}] < 0 (SUPERCRITICAL, dD3/du > 0)")
    print(f"      Bistable width J_H1 - J_LPC in [{bs_s[0]}, {bs_s[1]}]")

    # --- Pillar 3: 6-way coexistence at J = 7.86 & exact Period-Doubling J_PD ---
    t_p3 = time.time()
    u_eq = certify_equilibrium_stable(K, 393, 50)
    ueq_s = K.to_dec_bounds(u_eq, 55)
    print(f"[3/3] Pillar 3 Chaotic-Window Coexistence (J=393/50=7.86) & Flip Bifurcation:")
    print(f"      x_eq(7.86): u_eq in [{ueq_s[0]}, {ueq_s[1]}] (Routh-Hurwitz STABLE)")

    J_iv = IV.rat(393, 50)
    res_o = {}
    for name, cross_up, p, p_res, nsub, pad in [
        ("gamma_s",   True,  10, 14, 16, 1e-9),
        ("gamma_0",   False, 12, 14,  6, 1e-8),
        ("gamma_1",   False, 12, 14,  6, 1e-8),
        ("gamma_01",  False, 12, 14,  6, 1e-8),
        ("gamma_010", False, 12, 14,  6, 1e-8),
    ]:
        spec = p3_seeds[name]
        ds_a = np.array(spec["ds_num"], dtype=np.float64) / 256.0 if "ds_num" in spec else None
        r = certify_periodic_orbit_iv64(name, spec["Y"], spec["T"], J_iv, spec["u_sec"], cross_up,
                                        p=p, p_res=p_res, nsub=nsub, pad=pad, ds_arr=ds_a)
        res_o[name] = r
        fl = r["floq"]
        f_str = (f"Jury_min={fl['jury_min']:.5f}>0 (STABLE)" if fl["type"] == "STABLE"
                 else f"mu1 in [{fl['mu1'][0]:+.5e}, {fl['mu1'][1]:+.5e}] (UNSTABLE)")
        cn_str = ", ".join(f"[{a:.5f},{b:.5f}]" for a, b in r["crossings_n"])
        print(f"      {name:9s} ({r['time']:.2f}s): Z={r['Z']:.2e}, r_w={r['r_w']:.2e}, T in [{r['T'][0]:.10f}, {r['T'][1]:.10f}], "
              f"u in [{r['u_range'][0]:.1f},{r['u_range'][1]:.1f}], {len(r['crossings_n'])}x cross n={cn_str} | {f_str}")

    assert res_o["gamma_s"]["u_range"][1] > 90.0
    for nm in ("gamma_0", "gamma_1", "gamma_01", "gamma_010"):
        assert res_o[nm]["u_range"][1] < 20.0
    all_cn = []
    for nm, exp_cnt in [("gamma_0", 1), ("gamma_1", 1), ("gamma_01", 2), ("gamma_010", 3)]:
        cns = res_o[nm]["crossings_n"]
        assert len(cns) == exp_cnt
        for a, b in cns:
            all_cn.append((a, b, nm))
    all_cn.sort()
    for i in range(len(all_cn) - 1):
        assert all_cn[i][1] < all_cn[i + 1][0], f"Crossing overlap: {all_cn[i]} vs {all_cn[i + 1]}"
    min_gap = min(all_cn[i + 1][0] - all_cn[i][1] for i in range(len(all_cn) - 1))
    print(f"      6-Way Coexistence, Minimal Periods & Pairwise Disjointness PROVED (7 crossings separated, min gap={min_gap:.6f})")

    PD = p3_seeds["PD"]
    r_pd = certify_period_doubling_iv64(PD["Y"], PD["V"], PD["T"], PD["J"], u_sec=PD["u_sec"], p=12, p_res=14, nsub=6, pad=1e-8)
    print(f"      Exact Period-Doubling ({r_pd['time']:.2f}s): Z={r_pd['Z']:.2e}, r_w={r_pd['r_w']:.2e}, "
          f"J_PD in [{r_pd['J_PD'][0]:.12f}, {r_pd['J_PD'][1]:.12f}], T_PD in [{r_pd['T_PD'][0]:.11f}, {r_pd['T_PD'][1]:.11f}]")
    print(f"      Simple & transversal flip (d mu_2/dJ != 0): mu_1 in [{r_pd['mu1'][0]:.4f}, {r_pd['mu1'][1]:.4f}], mu_2 = -1, 0 < mu_3 < {r_pd['mu3_ub']:.2e}, mu_0 = +1")
    print(f"      Pillar 3 PASSED ({time.time() - t_p3:.2f}s) | TOTAL WALL TIME: {time.time() - t_start:.2f}s")

    # Exact final JSON line required by the certified contract (55-digit enclosure of J_LPC):
    out_lo, out_hi = K.to_dec_bounds(p1["J_cert"], 55)
    print(json.dumps({"interval": [out_lo, out_hi]}))


if __name__ == "__main__":
    main()
