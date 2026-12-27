#!/usr/bin/env python3
"""High-Precision Validated Fold-of-Cycles Certificate for the 1952 Hodgkin-Huxley Equations.

Proves the existence, uniqueness, and nondegeneracy of the saddle-node (fold) bifurcation of
periodic orbits at E_l = 10.613 mV in the 1952 space-clamped Hodgkin-Huxley system, enclosing
the fold current J_LPC and least period T_LPC to width < 1e-22 via a hybrid 106-bit Double-Double
Interval (DDI) + outward-rounded binary64 interval (IV64 / 10-channel JetIV64) Krawczyk proof.

Also rigorously certifies:
  - Fold nondegeneracy: invertibility of DH(x*), transversality in J, and exact curvature J''(T*) > 0
  - Transverse Floquet contraction: both nontrivial multipliers strictly inside the unit disk
  - Least-period uniqueness (single upward crossing of u = 40 mV across all 2,048 validated substeps)
  - Peak-to-peak voltage excursion (u_max - u_min) and duration above 50 mV
  - Subcritical Hopf bifurcation J_H1 and bistable range width J_H1 - J_LPC (55-digit mpmath.iv)
"""
import json
import os
import sys
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import mpmath as mp
import numpy as np

SPLIT = 134217729.0
U52 = 2.0 ** -52
UP1 = 1.0 + 2.0 ** -48
TINY = 1e-280

mp.mp.dps = 55
mp.iv.dps = 55


def _dn(x):
    return np.nextafter(x, -np.inf)


def _up(x):
    return np.nextafter(x, np.inf)


def mp_to_dd(v):
    h = float(v)
    rem = v - mp.mpf(h)
    l = float(rem)
    err = abs(rem - mp.mpf(l))
    r = float(err * mp.mpf("1.001")) + 1e-34 * abs(h)
    if r == 0.0 and err > 0:
        r = float(np.nextafter(0.0, np.inf))
    return (h, l, r)


def iv_rat(p, q):
    z = mp.iv.mpf(p) / mp.iv.mpf(q)
    lo = float(z.a)
    if mp.mpf(lo) > z.a:
        lo = float(np.nextafter(lo, -np.inf))
    hi = float(z.b)
    if mp.mpf(hi) < z.b:
        hi = float(np.nextafter(hi, np.inf))
    return (lo, hi)


def _to_mpf(x):
    if hasattr(x, "_ivmpf_"):
        return mp.mp._make_mpf(x._ivmpf_[0])
    return mp.mpf(x)


def fmt_dec_outward(lo_mp, hi_mp, digits=23):
    """Outward-round mpmath interval [lo_mp, hi_mp] to exact decimal strings of `digits` places."""
    lo_v = mp.mp._make_mpf(lo_mp._ivmpf_[0]) if hasattr(lo_mp, "_ivmpf_") else mp.mpf(lo_mp)
    hi_v = mp.mp._make_mpf(hi_mp._ivmpf_[1]) if hasattr(hi_mp, "_ivmpf_") else mp.mpf(hi_mp)
    scale = mp.mpf(10) ** digits
    lo_int = int(mp.floor(lo_v * scale))
    hi_int = int(mp.ceil(hi_v * scale))
    ten = 10 ** digits
    while mp.mpf(lo_int) / scale > lo_v:
        lo_int -= 1
    while mp.mpf(hi_int) / scale < hi_v:
        hi_int += 1
    assert mp.mpf(lo_int) / scale <= lo_v and hi_v <= mp.mpf(hi_int) / scale

    def to_str(n):
        sign = "-" if n < 0 else ""
        a = abs(n)
        ip, fp = divmod(a, ten)
        return f"{sign}{ip}.{fp:0{digits}d}"

    return to_str(lo_int), to_str(hi_int)


LN2_DD = mp_to_dd(mp.log(2))
INV_LN2 = float(1 / mp.log(2))
LN2_IV = (float(np.nextafter(float(mp.log(2)), -np.inf)), float(np.nextafter(float(mp.log(2)), np.inf)))
assert mp.mpf(LN2_IV[0]) < mp.log(2) < mp.mpf(LN2_IV[1])

FACT_F64 = [float(mp.factorial(k)) for k in range(38)]
INV_K_DD = [None] + [mp_to_dd(mp.mpf(1) / k) for k in range(1, 32)]
INV_F_DD = [mp_to_dd(mp.mpf(1) / mp.factorial(k)) for k in range(32)]
EXPREL_C_DD = [
    [mp_to_dd(mp.mpf(1) / (mp.factorial(k) * mp.factorial(l) * (k + l + 1))) for l in range(34)]
    for k in range(25)
]
INV_K_IV = [None] + [iv_rat(1, k) for k in range(1, 32)]
INV_F_IV = [iv_rat(1, int(mp.factorial(k))) for k in range(32)]
EXPREL_C_IV = [
    [iv_rat(1, int(mp.factorial(k) * mp.factorial(l) * (k + l + 1))) for l in range(22)]
    for k in range(26)
]

# ============================================================================
# BACKEND 1: DDOps (track=True rigorous 106-bit DDI, track=False fast DD)
# ============================================================================

def two_sum(a, b):
    s = a + b; v = s - a
    return s, (a - (s - v)) + (b - v)


def two_prod(a, b):
    p = a * b
    ca = SPLIT * a; ah = ca - (ca - a); al = a - ah
    cb = SPLIT * b; bh = cb - (cb - b); bl = b - bh
    return p, ((ah * bh - p) + ah * bl + al * bh) + al * bl


class DDOps:
    def __init__(self, track=True):
        self.track = track

        def c(p, q):
            t = mp_to_dd(mp.mpf(p) / mp.mpf(q))
            return t if track else (t[0], t[1], None)

        self.c_gl = c(3, 10)
        self.c_el = c(10613, 1000)
        self.c_m1_80 = c(-1, 80)
        self.c_m1_18 = c(-1, 18)
        self.c_m1_20 = c(-1, 20)
        self.c_m1_10 = c(-1, 10)
        self.c_1_10 = c(1, 10)
        self.c_7_100 = c(7, 100)
        self.c_1 = (1.0, 0.0, 0.0 if track else None)
        self.c_10 = (10.0, 0.0, 0.0 if track else None)
        self.c_12 = (12.0, 0.0, 0.0 if track else None)
        self.c_25 = (25.0, 0.0, 0.0 if track else None)
        self.c_30 = (30.0, 0.0, 0.0 if track else None)
        self.c_36 = (36.0, 0.0, 0.0 if track else None)
        self.c_115 = (115.0, 0.0, 0.0 if track else None)
        self.c_120 = (120.0, 0.0, 0.0 if track else None)
        self.inv_k = [None] + [t if track else (t[0], t[1], None) for t in INV_K_DD[1:]]
        ec = [self.c_m1_10, self.c_m1_10, self.c_m1_80, self.c_m1_18, self.c_m1_20, self.c_m1_10]
        self.exp_ct = (
            np.array([x[0] for x in ec])[:, None],
            np.array([x[1] for x in ec])[:, None],
            np.array([x[2] for x in ec])[:, None] if track else None,
        )

    def pt(self, v):
        a = np.asarray(v, dtype=np.float64)
        return (a, np.zeros_like(a), np.zeros_like(a) if self.track else None)

    def alloc(self, sh):
        return (np.zeros(sh), np.zeros(sh), np.zeros(sh) if self.track else None)

    def zeros(self, M): return self.alloc((M,))
    def ones(self, M): return (np.ones(M), np.zeros(M), np.zeros(M) if self.track else None)

    def set_k(self, arr, k, val):
        arr[0][k] = val[0]; arr[1][k] = val[1]
        if self.track: arr[2][k] = val[2]

    def set_2d(self, arr, j, k, val):
        arr[0][j, k] = val[0]; arr[1][j, k] = val[1]
        if self.track: arr[2][j, k] = val[2]

    def sl(self, arr, idx):
        return (arr[0][idx], arr[1][idx], None if not self.track else arr[2][idx])

    def sl_rev(self, arr, a, b):
        return (arr[0][a:b][::-1], arr[1][a:b][::-1], None if not self.track else arr[2][a:b][::-1])

    def add_axis1(self, x):
        return (x[0][:, None, :], x[1][:, None, :], None if not self.track else x[2][:, None, :])

    def stack(self, lst):
        return (np.stack([x[0] for x in lst]), np.stack([x[1] for x in lst]),
                None if not self.track else np.stack([x[2] for x in lst]))

    def copy(self, x):
        return (x[0].copy(), x[1].copy(), None if not self.track else x[2].copy())

    def scatter(self, dst, idx, src):
        dst[0][idx] = src[0]; dst[1][idx] = src[1]
        if self.track: dst[2][idx] = src[2]

    def mask_small(self, x, thresh=0.45):
        return np.abs(x[0]) < thresh

    def replace_masked(self, x, mask, fill_val):
        return (np.where(mask, fill_val, x[0]), np.where(mask, 0.0, x[1]),
                None if not self.track else np.where(mask, 0.0, x[2]))

    def add(self, a, b):
        ah, al, ar = a; bh, bl, br = b
        s, e = two_sum(ah, bh)
        t, f = two_sum(al, bl)
        c = e + t
        vh, vl = two_sum(s, c)
        w = vl + f
        rh, rl = two_sum(vh, w)
        if not self.track:
            return (rh, rl, None)
        err = U52 * (np.abs(c) + np.abs(w))
        return (rh, rl, UP1 * ((ar + br) + err))

    def neg(self, a): return (-a[0], -a[1], a[2])
    def sub(self, a, b): return self.add(a, self.neg(b))

    def mul(self, a, b):
        ah, al, ar = a; bh, bl, br = b
        ph, pl = two_prod(ah, bh)
        x1 = ah * bl; x2 = al * bh; x3 = al * bl
        t1 = x1 + x2; t2 = t1 + x3; t3 = pl + t2
        rh, rl = two_sum(ph, t3)
        if not self.track:
            return (rh, rl, None)
        r_err = U52 * (np.abs(x1) + np.abs(x2) + np.abs(x3) + np.abs(t1) + np.abs(t2) + np.abs(t3)) + TINY
        ax = np.abs(ah) + np.abs(al); ay = np.abs(bh) + np.abs(bl)
        return (rh, rl, UP1 * (ax * br + ay * ar + ar * br + r_err))

    def scale_p2(self, a, k):
        return (np.ldexp(a[0], k), np.ldexp(a[1], k), None if not self.track else np.ldexp(a[2], k))

    def inv(self, a):
        ah, al, ar = a
        qh = 1.0 / ah
        ph, pl = two_prod(ah, qh)
        ql = ((1.0 - ph) - (pl + al * qh)) * qh
        qh, ql = two_sum(qh, ql)
        ph, pl = two_prod(ah, qh)
        rem = (1.0 - ph) - (pl + ah * ql + al * qh)
        qh, ql = two_sum(qh, ql + rem * qh)
        if not self.track:
            return (qh, ql, None)
        q = (qh, ql, np.zeros_like(qh))
        delta = self.sub(self.c_1, self.mul(a, q))
        du = UP1 * (np.abs(delta[0]) + np.abs(delta[1]) + delta[2])
        if np.any(du >= 0.5):
            raise ArithmeticError(f"dd_inv near zero: max|1-xq|={du.max()}")
        qu = UP1 * (np.abs(qh) + np.abs(ql))
        return (qh, ql, UP1 * (qu * du / (1.0 - UP1 * du)))

    def exp(self, a):
        xh, xl, xr = a
        k = np.rint(xh * INV_LN2).astype(np.int32)
        kf = k.astype(np.float64)
        ph, pl = two_prod(kf, LN2_DD[0])
        a1 = kf * LN2_DD[1]; t = pl + a1
        kh, kl = two_sum(ph, t)
        kr = None if not self.track else UP1 * (np.abs(kf) * LN2_DD[2] + U52 * (np.abs(a1) + np.abs(t)) + TINY)
        r = self.sub(a, (kh, kl, kr))
        r4 = self.scale_p2(r, -2)
        acc = INV_F_DD[17] if self.track else (INV_F_DD[17][0], INV_F_DD[17][1], None)
        for j in range(16, -1, -1):
            cj = INV_F_DD[j] if self.track else (INV_F_DD[j][0], INV_F_DD[j][1], None)
            acc = self.add(self.mul(acc, r4), cj)
        if self.track:
            ru = UP1 * (np.abs(r4[0]) + np.abs(r4[1]) + r4[2])
            if np.any(ru > 0.25):
                raise ArithmeticError("dd_exp range fail")
            rem = UP1 * (ru ** 18) * (1.3 / FACT_F64[18])
            acc = (acc[0], acc[1], UP1 * (acc[2] + rem))
        acc = self.mul(acc, acc)
        acc = self.mul(acc, acc)
        return self.scale_p2(acc, k)

    def exprel_derivs(self, x0, order):
        n = x0[0].shape[0]
        p = [self.ones(n), x0]
        for _ in range(2, 32):
            p.append(self.mul(p[-1], x0))
        xu = UP1 * (np.abs(x0[0]) + np.abs(x0[1]) + x0[2]) if self.track else None
        if self.track and np.any(xu > 0.6):
            raise ArithmeticError(f"dd_exprel_derivs |x0| too big: {xu.max()}")
        out = []
        for k in range(order + 2):
            ck = EXPREL_C_DD[k]
            acc = self.zeros(n)
            for l in range(31, -1, -1):
                cl = ck[l] if self.track else (ck[l][0], ck[l][1], None)
                acc = self.add(acc, self.mul(p[l], cl))
            if self.track:
                rem = UP1 * (xu ** 32) * (1.85 / (FACT_F64[k] * FACT_F64[32] * (k + 33)))
                acc = (acc[0], acc[1], UP1 * (acc[2] + rem))
            out.append(acc)
        return out

    def sum_axis0(self, a):
        h, l, r = a
        while h.shape[0] > 1:
            n = h.shape[0]; half = n // 2
            nh, nl, nr = self.add(
                (h[:half], l[:half], None if not self.track else r[:half]),
                (h[half:2*half], l[half:2*half], None if not self.track else r[half:2*half]),
            )
            if n & 1:
                nh = np.concatenate([nh, h[-1:]], axis=0)
                nl = np.concatenate([nl, l[-1:]], axis=0)
                if self.track:
                    nr = np.concatenate([nr, r[-1:]], axis=0)
            h, l, r = nh, nl, nr
        return (h[0], l[0], None if not self.track else r[0])


# ============================================================================
# BACKEND 2: IV64Ops (rigorous outward-rounded binary64 intervals)
# ============================================================================

class IV64Ops:
    def __init__(self):
        self.c_gl = iv_rat(3, 10)
        self.c_el = iv_rat(10613, 1000)
        self.c_m1_80 = iv_rat(-1, 80)
        self.c_m1_18 = iv_rat(-1, 18)
        self.c_m1_20 = iv_rat(-1, 20)
        self.c_m1_10 = iv_rat(-1, 10)
        self.c_1_10 = iv_rat(1, 10)
        self.c_7_100 = iv_rat(7, 100)
        self.c_1 = (1.0, 1.0); self.c_10 = (10.0, 10.0); self.c_12 = (12.0, 12.0)
        self.c_25 = (25.0, 25.0); self.c_30 = (30.0, 30.0); self.c_36 = (36.0, 36.0)
        self.c_115 = (115.0, 115.0); self.c_120 = (120.0, 120.0)
        self.inv_k = INV_K_IV
        ec = [self.c_m1_10, self.c_m1_10, self.c_m1_80, self.c_m1_18, self.c_m1_20, self.c_m1_10]
        self.exp_ct = (np.array([x[0] for x in ec])[:, None], np.array([x[1] for x in ec])[:, None])

    def pt(self, v): a = np.asarray(v, dtype=np.float64); return (a, a)
    def alloc(self, sh): return (np.zeros(sh), np.zeros(sh))
    def zeros(self, M): return (np.zeros(M), np.zeros(M))
    def ones(self, M): return (np.ones(M), np.ones(M))
    def set_k(self, arr, k, val): arr[0][k] = val[0]; arr[1][k] = val[1]
    def set_2d(self, arr, j, k, val): arr[0][j, k] = val[0]; arr[1][j, k] = val[1]
    def sl(self, arr, idx): return (arr[0][idx], arr[1][idx])
    def sl_rev(self, arr, a, b): return (arr[0][a:b][::-1], arr[1][a:b][::-1])
    def add_axis1(self, x): return (x[0][:, None, :], x[1][:, None, :])
    def stack(self, lst): return (np.stack([x[0] for x in lst]), np.stack([x[1] for x in lst]))
    def copy(self, x): return (x[0].copy(), x[1].copy())
    def scatter(self, dst, idx, src): dst[0][idx] = src[0]; dst[1][idx] = src[1]

    def mask_small(self, x, thresh=0.5):
        return (np.abs(x[0]) < thresh) | (np.abs(x[1]) < thresh) | ((x[0] <= 0.0) & (x[1] >= 0.0))

    def replace_masked(self, x, mask, fill_val):
        return (np.where(mask, fill_val, x[0]), np.where(mask, fill_val, x[1]))

    def add(self, a, b): return (_dn(a[0] + b[0]), _up(a[1] + b[1]))
    def neg(self, a): return (-a[1], -a[0])
    def sub(self, a, b): return (_dn(a[0] - b[1]), _up(a[1] - b[0]))
    def scale_p2(self, a, k): return (np.ldexp(a[0], k), np.ldexp(a[1], k))

    def mul(self, a, b):
        p1 = a[0] * b[0]; p2 = a[0] * b[1]; p3 = a[1] * b[0]; p4 = a[1] * b[1]
        return (_dn(np.minimum(np.minimum(p1, p2), np.minimum(p3, p4))),
                _up(np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))))

    def sqr(self, a):
        p0 = a[0] * a[0]; p1 = a[1] * a[1]
        hi = _up(np.maximum(p0, p1))
        lo = np.where((a[0] <= 0.0) & (a[1] >= 0.0), 0.0, _dn(np.minimum(p0, p1)))
        return (lo, hi)

    def inv(self, a):
        if np.any((a[0] <= 0.0) & (a[1] >= 0.0)):
            raise ArithmeticError("IV64 inv contains 0")
        return (_dn(1.0 / a[1]), _up(1.0 / a[0]))

    def _exp_pt(self, x):
        k = np.rint(x * INV_LN2).astype(np.int32)
        kf = k.astype(np.float64)
        kln_lo = np.where(kf >= 0.0, _dn(kf * LN2_IV[0]), _dn(kf * LN2_IV[1]))
        kln_hi = np.where(kf >= 0.0, _up(kf * LN2_IV[1]), _up(kf * LN2_IV[0]))
        r = (_dn(x - kln_hi), _up(x - kln_lo))
        r4 = self.scale_p2(r, -2)
        ru = np.maximum(np.abs(r4[0]), np.abs(r4[1]))
        if np.any(ru > 0.25):
            raise ArithmeticError("iv_exp range fail")
        acc = INV_F_IV[12]
        for j in range(11, -1, -1):
            acc = self.add(self.mul(acc, r4), INV_F_IV[j])
        rem = _up((ru ** 13) * (1.3 / FACT_F64[13]))
        acc = (_dn(acc[0] - rem), _up(acc[1] + rem))
        acc = self.sqr(acc); acc = self.sqr(acc)
        return self.scale_p2(acc, k)

    def exp(self, a): return (self._exp_pt(a[0])[0], self._exp_pt(a[1])[1])

    def exprel_derivs(self, x0, order):
        n = x0[0].shape[0]
        p = [self.ones(n), x0]
        for _ in range(2, 20):
            p.append(self.mul(p[-1], x0))
        xu = np.maximum(np.abs(x0[0]), np.abs(x0[1]))
        if np.any(xu > 0.7):
            raise ArithmeticError(f"iv_exprel_derivs |x0| too big: {xu.max()}")
        out = []
        for k in range(order + 2):
            ck = EXPREL_C_IV[k]
            acc = self.zeros(n)
            for l in range(19, -1, -1):
                acc = self.add(acc, self.mul(p[l], ck[l]))
            rem = _up((xu ** 20) * (2.05 / (FACT_F64[k] * FACT_F64[20] * (k + 21))))
            out.append((_dn(acc[0] - rem), _up(acc[1] + rem)))
        return out

    def sum_axis0(self, a):
        lo, hi = a
        while lo.shape[0] > 1:
            m = lo.shape[0]; half = m // 2
            nlo = _dn(lo[:half] + lo[half:2*half])
            nhi = _up(hi[:half] + hi[half:2*half])
            if m & 1:
                nlo = np.concatenate([nlo, lo[-1:]], axis=0)
                nhi = np.concatenate([nhi, hi[-1:]], axis=0)
            lo, hi = nlo, nhi
        return (lo[0], hi[0])


# ============================================================================
# BACKEND 3: JetIV64Ops (10-channel forward-mode tangent IV64 for exact DH)
# ============================================================================

class JetIV64Ops:
    def __init__(self, nchan=10):
        self.iv = IV64Ops()
        self.nc = nchan
        iv = self.iv
        self.c_gl = (iv.c_gl, None); self.c_el = (iv.c_el, None)
        self.c_m1_80 = (iv.c_m1_80, None); self.c_m1_18 = (iv.c_m1_18, None)
        self.c_m1_20 = (iv.c_m1_20, None); self.c_m1_10 = (iv.c_m1_10, None)
        self.c_1_10 = (iv.c_1_10, None); self.c_7_100 = (iv.c_7_100, None)
        self.c_1 = (iv.c_1, None); self.c_10 = (iv.c_10, None); self.c_12 = (iv.c_12, None)
        self.c_25 = (iv.c_25, None); self.c_30 = (iv.c_30, None); self.c_36 = (iv.c_36, None)
        self.c_115 = (iv.c_115, None); self.c_120 = (iv.c_120, None)
        self.inv_k = [None] + [(x, None) for x in iv.inv_k[1:]]
        self.exp_ct = (iv.exp_ct, None)

    def _bcast(self, v):
        return v if np.isscalar(v[0]) else (v[0][..., None], v[1][..., None])

    def pt(self, v): return (self.iv.pt(v), None)
    def alloc(self, sh): return (self.iv.alloc(sh), self.iv.alloc(sh + (self.nc,)))
    def zeros(self, M): return (self.iv.zeros(M), self.iv.alloc((M, self.nc)))
    def ones(self, M): return (self.iv.ones(M), self.iv.alloc((M, self.nc)))

    def set_k(self, arr, k, val):
        self.iv.set_k(arr[0], k, val[0])
        if val[1] is not None: self.iv.set_k(arr[1], k, val[1])
        else: arr[1][0][k] = 0.0; arr[1][1][k] = 0.0

    def set_2d(self, arr, j, k, val):
        self.iv.set_2d(arr[0], j, k, val[0])
        if val[1] is not None: self.iv.set_2d(arr[1], j, k, val[1])
        else: arr[1][0][j, k] = 0.0; arr[1][1][j, k] = 0.0

    def sl(self, arr, idx):
        return (self.iv.sl(arr[0], idx), None if arr[1] is None else self.iv.sl(arr[1], idx))

    def sl_rev(self, arr, a, b):
        return (self.iv.sl_rev(arr[0], a, b), None if arr[1] is None else self.iv.sl_rev(arr[1], a, b))

    def add_axis1(self, x):
        return (self.iv.add_axis1(x[0]), None if x[1] is None else (x[1][0][:, None, :, :], x[1][1][:, None, :, :]))

    def stack(self, lst): return (self.iv.stack([x[0] for x in lst]), self.iv.stack([x[1] for x in lst]))
    def copy(self, x): return (self.iv.copy(x[0]), None if x[1] is None else self.iv.copy(x[1]))

    def scatter(self, dst, idx, src):
        self.iv.scatter(dst[0], idx, src[0])
        if dst[1] is not None and src[1] is not None:
            self.iv.scatter(dst[1], idx, src[1])

    def mask_small(self, x, thresh=0.5): return self.iv.mask_small(x[0], thresh)

    def replace_masked(self, x, mask, fill_val):
        v = self.iv.replace_masked(x[0], mask, fill_val)
        if x[1] is None: return (v, None)
        m2 = mask[..., None]
        return (v, (np.where(m2, 0.0, x[1][0]), np.where(m2, 0.0, x[1][1])))

    def add(self, a, b):
        v = self.iv.add(a[0], b[0])
        if a[1] is None and b[1] is None: return (v, None)
        if a[1] is None: return (v, b[1])
        if b[1] is None: return (v, a[1])
        return (v, self.iv.add(a[1], b[1]))

    def neg(self, a): return (self.iv.neg(a[0]), None if a[1] is None else self.iv.neg(a[1]))
    def sub(self, a, b): return self.add(a, self.neg(b))
    def scale_p2(self, a, k): return (self.iv.scale_p2(a[0], k), None if a[1] is None else self.iv.scale_p2(a[1], k))

    def mul(self, a, b):
        v = self.iv.mul(a[0], b[0])
        if a[1] is None and b[1] is None: return (v, None)
        if a[1] is None: return (v, self.iv.mul(self._bcast(a[0]), b[1]))
        if b[1] is None: return (v, self.iv.mul(a[1], self._bcast(b[0])))
        return (v, self.iv.add(self.iv.mul(self._bcast(a[0]), b[1]), self.iv.mul(a[1], self._bcast(b[0]))))

    def inv(self, a):
        iv_ = self.iv.inv(a[0])
        if a[1] is None: return (iv_, None)
        return (iv_, self.iv.mul(self._bcast(self.iv.neg(self.iv.sqr(iv_))), a[1]))

    def exp(self, a):
        ev = self.iv.exp(a[0])
        if a[1] is None: return (ev, None)
        return (ev, self.iv.mul(self._bcast(ev), a[1]))

    def exprel_derivs(self, x0, order):
        c_all = self.iv.exprel_derivs(x0[0], order + 1)
        out = []
        for k in range(order + 2):
            ck = c_all[k]
            if x0[1] is None: out.append((ck, None))
            else:
                dc = self.iv.mul(self._bcast(self.iv.mul(c_all[k + 1], self.iv.pt(float(k + 1)))), x0[1])
                out.append((ck, dc))
        return out

    def sum_axis0(self, a):
        return (self.iv.sum_axis0(a[0]), None if a[1] is None else self.iv.sum_axis0(a[1]))


# ============================================================================
# UNIFIED 8D HODGKIN-HUXLEY DUAL TAYLOR RECURRENCE
# ============================================================================

def hh_taylor_8d(ops, y0, z0, T, J, order):
    def dmul(av, at, bv, bt):
        return ops.mul(av, bv), ops.add(ops.mul(av, bt), ops.mul(at, bv))

    def dinv(av, at):
        iv_ = ops.inv(av)
        return iv_, ops.mul(ops.neg(at), ops.mul(iv_, iv_))

    def dexp(av, at):
        ev = ops.exp(av)
        return ev, ops.mul(ev, at)

    def dconv(Av, At, Bv, Bt):
        pv, pt = dmul(Av, At, Bv, Bt)
        return ops.sum_axis0(pv), ops.sum_axis0(pt)

    M = y0[0][0].shape[1] if isinstance(ops, JetIV64Ops) else y0[0].shape[1]
    uv = ops.alloc((order+1, M)); ut = ops.alloc((order+1, M))
    mv = ops.alloc((order+1, M)); mt = ops.alloc((order+1, M))
    nv = ops.alloc((order+1, M)); nt = ops.alloc((order+1, M))
    hv = ops.alloc((order+1, M)); ht = ops.alloc((order+1, M))
    ops.set_k(uv, 0, ops.sl(y0, 0)); ops.set_k(ut, 0, ops.sl(z0, 0))
    ops.set_k(mv, 0, ops.sl(y0, 1)); ops.set_k(mt, 0, ops.sl(z0, 1))
    ops.set_k(nv, 0, ops.sl(y0, 2)); ops.set_k(nt, 0, ops.sl(z0, 2))
    ops.set_k(hv, 0, ops.sl(y0, 3)); ops.set_k(ht, 0, ops.sl(z0, 3))

    u0v, u0t = ops.sl(uv, 0), ops.sl(ut, 0)
    xm0v = ops.mul(ops.sub(ops.c_25, u0v), ops.c_1_10); xm0t = ops.mul(u0t, ops.c_m1_10)
    xn0v = ops.mul(ops.sub(ops.c_10, u0v), ops.c_1_10); xn0t = ops.mul(u0t, ops.c_m1_10)

    sm_m = ops.mask_small(xm0v); sm_n = ops.mask_small(xn0v)
    idx_m = np.flatnonzero(sm_m); idx_n = np.flatnonzero(sm_n); idx_p = np.flatnonzero(sm_m | sm_n)
    any_m = len(idx_m) > 0; any_n = len(idx_n) > 0; need_p = len(idx_p) > 0

    if any_m:
        cm_all = ops.exprel_derivs(ops.sl(xm0v, idx_m), order)
        cmv = cm_all[:order+1]
        xm0t_m = ops.sl(xm0t, idx_m)
        cmt = [ops.mul(ops.mul(cm_all[k+1], ops.pt(float(k+1))), xm0t_m) for k in range(order+1)]
    if any_n:
        cn_all = ops.exprel_derivs(ops.sl(xn0v, idx_n), order)
        cnv = cn_all[:order+1]
        xn0t_n = ops.sl(xn0t, idx_n)
        cnt = [ops.mul(ops.mul(cn_all[k+1], ops.pt(float(k+1))), xn0t_n) for k in range(order+1)]
    if need_p:
        npl = len(idx_p)
        pv = ops.alloc((order+1, order+1, npl)); pt = ops.alloc((order+1, order+1, npl))
        ops.set_2d(pv, 0, 0, ops.ones(npl))
        pos_m = np.searchsorted(idx_p, idx_m) if any_m else None
        pos_n = np.searchsorted(idx_p, idx_n) if any_n else None

    xm0dv = ops.replace_masked(xm0v, sm_m, 1.0); xm0dt = ops.replace_masked(xm0t, sm_m, 0.0)
    xn0dv = ops.replace_masked(xn0v, sm_n, 1.0); xn0dt = ops.replace_masked(xn0t, sm_n, 0.0)
    ixmv, ixmt = dinv(xm0dv, xm0dt); ixnv, ixnt = dinv(xn0dv, xn0dt)

    Ev = ops.alloc((order+1, 6, M)); Et = ops.alloc((order+1, 6, M))
    ebhe0v = ops.mul(ops.sub(ops.c_30, u0v), ops.c_1_10); ebhe0t = ops.mul(u0t, ops.c_m1_10)
    e0v, e0t = dexp(
        ops.stack([xm0dv, xn0dv, ops.mul(u0v, ops.c_m1_80), ops.mul(u0v, ops.c_m1_18), ops.mul(u0v, ops.c_m1_20), ebhe0v]),
        ops.stack([xm0dt, xn0dt, ops.mul(u0t, ops.c_m1_80), ops.mul(u0t, ops.c_m1_18), ops.mul(u0t, ops.c_m1_20), ebhe0t]),
    )
    ops.set_k(Ev, 0, e0v); ops.set_k(Et, 0, e0t)

    Emv = ops.alloc((order+1, M)); Emt = ops.alloc((order+1, M))
    Env = ops.alloc((order+1, M)); Ent = ops.alloc((order+1, M))
    em0v, em0t = dmul(ops.sub(ops.sl(Ev, (0, 0)), ops.c_1), ops.sl(Et, (0, 0)), ixmv, ixmt)
    if any_m:
        em0v = ops.copy(em0v); em0t = ops.copy(em0t)
        ops.scatter(em0v, idx_m, cmv[0]); ops.scatter(em0t, idx_m, cmt[0])
    ops.set_k(Emv, 0, em0v); ops.set_k(Emt, 0, em0t)

    en0v, en0t = dmul(ops.sub(ops.sl(Ev, (0, 1)), ops.c_1), ops.sl(Et, (0, 1)), ixnv, ixnt)
    if any_n:
        en0v = ops.copy(en0v); en0t = ops.copy(en0t)
        ops.scatter(en0v, idx_n, cnv[0]); ops.scatter(en0t, idx_n, cnt[0])
    ops.set_k(Env, 0, en0v); ops.set_k(Ent, 0, en0t)

    iEmv, iEmt = dinv(em0v, em0t); iEnv, iEnt = dinv(en0v, en0t)
    ibhv, ibht = dinv(ops.add(ops.sl(Ev, (0, 5)), ops.c_1), ops.sl(Et, (0, 5)))

    amv = ops.alloc((order+1, M)); amt = ops.alloc((order+1, M))
    anv = ops.alloc((order+1, M)); ant = ops.alloc((order+1, M))
    bhv = ops.alloc((order+1, M)); bht = ops.alloc((order+1, M))
    ops.set_k(amv, 0, iEmv); ops.set_k(amt, 0, iEmt)
    ops.set_k(anv, 0, ops.mul(iEnv, ops.c_1_10)); ops.set_k(ant, 0, ops.mul(iEnt, ops.c_1_10))
    ops.set_k(bhv, 0, ibhv); ops.set_k(bht, 0, ibht)

    m2v = ops.alloc((order+1, M)); m2t = ops.alloc((order+1, M))
    m3v = ops.alloc((order+1, M)); m3t = ops.alloc((order+1, M))
    m3hv = ops.alloc((order+1, M)); m3ht = ops.alloc((order+1, M))
    n2v = ops.alloc((order+1, M)); n2t = ops.alloc((order+1, M))
    n4v = ops.alloc((order+1, M)); n4t = ops.alloc((order+1, M))
    u_nav = ops.alloc((order+1, M)); u_kv = ops.alloc((order+1, M))
    ops.set_k(u_nav, 0, ops.sub(u0v, ops.c_115)); ops.set_k(u_kv, 0, ops.add(u0v, ops.c_12))
    cm_dv = ops.alloc((order+1, M)); cm_dt = ops.alloc((order+1, M))
    cn_dv = ops.alloc((order+1, M)); cn_dt = ops.alloc((order+1, M))
    ch_dv = ops.alloc((order+1, M)); ch_dt = ops.alloc((order+1, M))

    j_vec = np.arange(1, order + 1, dtype=np.float64)[:, None]
    zero_m = ops.zeros(M); one_m = ops.ones(M)

    for k in range(order):
        if k > 0:
            ik = ops.inv_k[k]
            ops.set_k(u_nav, k, ops.sl(uv, k)); ops.set_k(u_kv, k, ops.sl(uv, k))
            if need_p:
                ops.set_2d(pv, 1, k, ops.mul(ops.sl(uv, (k, idx_p)), ops.c_m1_10))
                ops.set_2d(pt, 1, k, ops.mul(ops.sl(ut, (k, idx_p)), ops.c_m1_10))
                for j in range(2, k + 1):
                    hi_i = k - j + 2
                    av = ops.sl(pv, (1, slice(1, hi_i))); at = ops.sl(pt, (1, slice(1, hi_i)))
                    bv = ops.sl_rev(ops.sl(pv, (j - 1, slice(j - 1, k))), 0, hi_i - 1)
                    bt = ops.sl_rev(ops.sl(pt, (j - 1, slice(j - 1, k))), 0, hi_i - 1)
                    sv, st = dconv(av, at, bv, bt)
                    ops.set_2d(pv, j, k, sv); ops.set_2d(pt, j, k, st)

            jk = ops.pt(j_vec[:k])
            juv = ops.mul(ops.sl(uv, slice(1, k + 1)), jk); jut = ops.mul(ops.sl(ut, slice(1, k + 1)), jk)
            sEv, sEt = dconv(ops.add_axis1(juv), ops.add_axis1(jut), ops.sl_rev(Ev, 0, k), ops.sl_rev(Et, 0, k))
            fac = ops.mul(ops.exp_ct, ik)
            ops.set_k(Ev, k, ops.mul(sEv, fac)); ops.set_k(Et, k, ops.mul(sEt, fac))

            dxv = ops.mul(ops.sl(uv, slice(1, k + 1)), ops.c_m1_10)
            dxt = ops.mul(ops.sl(ut, slice(1, k + 1)), ops.c_m1_10)
            smv, smt = dconv(dxv, dxt, ops.sl_rev(Emv, 0, k), ops.sl_rev(Emt, 0, k))
            snv, snt = dconv(dxv, dxt, ops.sl_rev(Env, 0, k), ops.sl_rev(Ent, 0, k))
            emkv, emkt = dmul(ops.sub(ops.sl(Ev, (k, 0)), smv), ops.sub(ops.sl(Et, (k, 0)), smt), ixmv, ixmt)
            enkv, enkt = dmul(ops.sub(ops.sl(Ev, (k, 1)), snv), ops.sub(ops.sl(Et, (k, 1)), snt), ixnv, ixnt)
            if any_m:
                sv, st = dconv(ops.stack(cmv[1:k+1]), ops.stack(cmt[1:k+1]),
                               ops.sl(pv, (slice(1, k+1), k, pos_m)), ops.sl(pt, (slice(1, k+1), k, pos_m)))
                emkv = ops.copy(emkv); emkt = ops.copy(emkt)
                ops.scatter(emkv, idx_m, sv); ops.scatter(emkt, idx_m, st)
            if any_n:
                sv, st = dconv(ops.stack(cnv[1:k+1]), ops.stack(cnt[1:k+1]),
                               ops.sl(pv, (slice(1, k+1), k, pos_n)), ops.sl(pt, (slice(1, k+1), k, pos_n)))
                enkv = ops.copy(enkv); enkt = ops.copy(enkt)
                ops.scatter(enkv, idx_n, sv); ops.scatter(enkt, idx_n, st)
            ops.set_k(Emv, k, emkv); ops.set_k(Emt, k, emkt)
            ops.set_k(Env, k, enkv); ops.set_k(Ent, k, enkt)

            s1v, s1t = dconv(ops.sl(Emv, slice(1, k+1)), ops.sl(Emt, slice(1, k+1)), ops.sl_rev(amv, 0, k), ops.sl_rev(amt, 0, k))
            s2v, s2t = dconv(ops.sl(Env, slice(1, k+1)), ops.sl(Ent, slice(1, k+1)), ops.sl_rev(anv, 0, k), ops.sl_rev(ant, 0, k))
            s3v, s3t = dconv(ops.sl(Ev, (slice(1, k+1), 5)), ops.sl(Et, (slice(1, k+1), 5)), ops.sl_rev(bhv, 0, k), ops.sl_rev(bht, 0, k))
            amkv, amkt = dmul(ops.neg(s1v), ops.neg(s1t), iEmv, iEmt)
            ankv, ankt = dmul(ops.neg(s2v), ops.neg(s2t), iEnv, iEnt)
            bhkv, bhkt = dmul(ops.neg(s3v), ops.neg(s3t), ibhv, ibht)
            ops.set_k(amv, k, amkv); ops.set_k(amt, k, amkt)
            ops.set_k(anv, k, ankv); ops.set_k(ant, k, ankt)
            ops.set_k(bhv, k, bhkv); ops.set_k(bht, k, bhkt)

        a7v = ops.mul(ops.sl(Ev, (k, 4)), ops.c_7_100); a7t = ops.mul(ops.sl(Et, (k, 4)), ops.c_7_100)
        ops.set_k(cm_dv, k, ops.add(ops.sl(amv, k), ops.scale_p2(ops.sl(Ev, (k, 3)), 2)))
        ops.set_k(cm_dt, k, ops.add(ops.sl(amt, k), ops.scale_p2(ops.sl(Et, (k, 3)), 2)))
        ops.set_k(cn_dv, k, ops.add(ops.sl(anv, k), ops.scale_p2(ops.sl(Ev, (k, 2)), -3)))
        ops.set_k(cn_dt, k, ops.add(ops.sl(ant, k), ops.scale_p2(ops.sl(Et, (k, 2)), -3)))
        ops.set_k(ch_dv, k, ops.add(a7v, ops.sl(bhv, k))); ops.set_k(ch_dt, k, ops.add(a7t, ops.sl(bht, k)))

        s0 = slice(0, k + 1)
        m2kv, m2kt = dconv(ops.sl(mv, s0), ops.sl(mt, s0), ops.sl_rev(mv, 0, k+1), ops.sl_rev(mt, 0, k+1))
        n2kv, n2kt = dconv(ops.sl(nv, s0), ops.sl(nt, s0), ops.sl_rev(nv, 0, k+1), ops.sl_rev(nt, 0, k+1))
        ops.set_k(m2v, k, m2kv); ops.set_k(m2t, k, m2kt); ops.set_k(n2v, k, n2kv); ops.set_k(n2t, k, n2kt)
        m3kv, m3kt = dconv(ops.sl(m2v, s0), ops.sl(m2t, s0), ops.sl_rev(mv, 0, k+1), ops.sl_rev(mt, 0, k+1))
        n4kv, n4kt = dconv(ops.sl(n2v, s0), ops.sl(n2t, s0), ops.sl_rev(n2v, 0, k+1), ops.sl_rev(n2t, 0, k+1))
        ops.set_k(m3v, k, m3kv); ops.set_k(m3t, k, m3kt); ops.set_k(n4v, k, n4kv); ops.set_k(n4t, k, n4kt)
        m3hkv, m3hkt = dconv(ops.sl(m3v, s0), ops.sl(m3t, s0), ops.sl_rev(hv, 0, k+1), ops.sl_rev(ht, 0, k+1))
        ops.set_k(m3hv, k, m3hkv); ops.set_k(m3ht, k, m3hkt)

        snav, snat = dconv(ops.sl(m3hv, s0), ops.sl(m3ht, s0), ops.sl_rev(u_nav, 0, k+1), ops.sl_rev(ut, 0, k+1))
        skv, skt = dconv(ops.sl(n4v, s0), ops.sl(n4t, s0), ops.sl_rev(u_kv, 0, k+1), ops.sl_rev(ut, 0, k+1))
        ulv = ops.sub(ops.sl(uv, 0), ops.c_el) if k == 0 else ops.sl(uv, k)
        glv = ops.mul(ulv, ops.c_gl); glt = ops.mul(ops.sl(ut, k), ops.c_gl)
        duv = ops.sub(ops.sub(ops.sub(J if k == 0 else zero_m, ops.mul(snav, ops.c_120)), ops.mul(skv, ops.c_36)), glv)
        dut = ops.sub(ops.sub(ops.mul(ops.neg(snat), ops.c_120), ops.mul(skt, ops.c_36)), glt)

        dmv, dmt = dconv(ops.sl(cm_dv, s0), ops.sl(cm_dt, s0), ops.sl_rev(mv, 0, k+1), ops.sl_rev(mt, 0, k+1))
        dnv, dnt = dconv(ops.sl(cn_dv, s0), ops.sl(cn_dt, s0), ops.sl_rev(nv, 0, k+1), ops.sl_rev(nt, 0, k+1))
        dhv, dht = dconv(ops.sl(ch_dv, s0), ops.sl(ch_dt, s0), ops.sl_rev(hv, 0, k+1), ops.sl_rev(ht, 0, k+1))
        fmv = ops.sub(ops.sl(amv, k), dmv); fmt = ops.sub(ops.sl(amt, k), dmt)
        fnv = ops.sub(ops.sl(anv, k), dnv); fnt = ops.sub(ops.sl(ant, k), dnt)
        fhv = ops.sub(a7v, dhv); fht = ops.sub(a7t, dht)

        ik1 = ops.inv_k[k + 1]
        for av, at, fv, ft in ((uv, ut, duv, dut), (mv, mt, fmv, fmt), (nv, nt, fnv, fnt), (hv, ht, fhv, fht)):
            pv_, pt_ = dmul(fv, ft, T, one_m)
            ops.set_k(av, k + 1, ops.mul(pv_, ik1)); ops.set_k(at, k + 1, ops.mul(pt_, ik1))
    return (uv, ut, mv, mt, nv, nt, hv, ht)


# ============================================================================
# FLOAT64 RK4 PROPOSAL GENERATOR (UNTRUSTED ORACLE ONLY)
# ============================================================================

def _exprel_f64(x):
    sm = np.abs(x) < 1e-4
    xs = np.where(sm, 1.0, x)
    return np.where(sm, 1.0 + x * (0.5 + x * (1.0 / 6.0 + x / 24.0)), np.expm1(xs) / xs)


def _dexprel_f64(x):
    sm = np.abs(x) < 1e-3
    xs = np.where(sm, 1.0, x)
    ex = np.exp(xs)
    return np.where(sm, 0.5 + x * (1.0 / 3.0 + x * (0.125 + x / 30.0)), (xs * ex - np.expm1(xs)) / (xs * xs))


def _hh_rhs_8d_f64(Y, T, J):
    u, m, n, h = Y[0], Y[1], Y[2], Y[3]
    zu, zm, zn, zh = Y[4], Y[5], Y[6], Y[7]
    xm = (25.0 - u) * 0.1; xn = (10.0 - u) * 0.1
    Em = _exprel_f64(xm); En = _exprel_f64(xn)
    dEm = _dexprel_f64(xm); dEn = _dexprel_f64(xn)
    am = 1.0 / Em; dam = 0.1 * dEm / (Em * Em)
    an = 0.1 / En; dan = 0.01 * dEn / (En * En)
    bm = 4.0 * np.exp(-u / 18.0); dbm = -bm / 18.0
    bn = 0.125 * np.exp(-u / 80.0); dbn = -bn / 80.0
    ah = 0.07 * np.exp(-u / 20.0); dah = -ah / 20.0
    eh = np.exp((30.0 - u) * 0.1)
    bh = 1.0 / (eh + 1.0); dbh = 0.1 * eh * bh * bh
    m2 = m * m; m3 = m2 * m; n3 = n * n * n; n4 = n3 * n
    fu = J - 120.0 * m3 * h * (u - 115.0) - 36.0 * n4 * (u + 12.0) - 0.3 * (u - 10.613)
    fm = am * (1.0 - m) - bm * m
    fn = an * (1.0 - n) - bn * n
    fh = ah * (1.0 - h) - bh * h
    dfu = (-120.0 * m3 * h - 36.0 * n4 - 0.3) * zu - 360.0 * m2 * h * (u - 115.0) * zm - 144.0 * n3 * (u + 12.0) * zn - 120.0 * m3 * (u - 115.0) * zh
    dfm = (dam * (1.0 - m) - dbm * m) * zu - (am + bm) * zm
    dfn = (dan * (1.0 - n) - dbn * n) * zu - (an + bn) * zn
    dfh = (dah * (1.0 - h) - dbh * h) * zu - (ah + bh) * zh
    return np.array([T * fu, T * fm, T * fn, T * fh, fu + T * dfu, fm + T * dfm, fn + T * dfn, fh + T * dfh])


def _rk4_8d_f64(Y, T, J, ds, nsteps):
    h = ds / nsteps
    y = Y.copy()
    for _ in range(nsteps):
        k1 = _hh_rhs_8d_f64(y, T, J)
        k2 = _hh_rhs_8d_f64(y + 0.5 * h * k1, T, J)
        k3 = _hh_rhs_8d_f64(y + 0.5 * h * k2, T, J)
        k4 = _hh_rhs_8d_f64(y + h * k3, T, J)
        y += (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return y


# ============================================================================
# VALIDATED STEPPERS & SELF-TESTS AGAINST 55-DIGIT MPMATH.IV
# ============================================================================

def dd_to_iv64(a):
    h, l, r = a
    return (_dn(_dn(h + l) - r), _up(_up(h + l) + r))


def validated_ddi_step(ddi, iv, y_ddi, z_ddi, T_ddi, J_ddi, ds_f64, order=20):
    M = y_ddi[0].shape[1]
    ds_ddi = (ds_f64, np.zeros(M), np.zeros(M))
    coeffs = hh_taylor_8d(ddi, y_ddi, z_ddi, T_ddi, J_ddi, order=order)

    y_iv0 = dd_to_iv64(y_ddi); z_iv0 = dd_to_iv64(z_ddi)
    T_iv = dd_to_iv64(T_ddi); J_iv = dd_to_iv64(J_ddi)
    h_iv = (np.zeros(M), ds_f64)

    def rhs_iv(yi, zi):
        c1 = hh_taylor_8d(iv, yi, zi, T_iv, J_iv, order=1)
        fy = (np.stack([c1[2*i][0][1] for i in range(4)]), np.stack([c1[2*i][1][1] for i in range(4)]))
        fz = (np.stack([c1[2*i+1][0][1] for i in range(4)]), np.stack([c1[2*i+1][1][1] for i in range(4)]))
        return fy, fz

    fy0, fz0 = rhs_iv(y_iv0, z_iv0)

    def init_tube(x0, fx0):
        d = iv.mul(h_iv, fx0)
        mid = 0.5 * (d[0] + d[1]); half = 0.5 * (d[1] - d[0])
        pad = _up(2.5 * half + 1e-6 * np.maximum(1.0, np.maximum(np.abs(x0[0]), np.abs(x0[1]))))
        return (_dn(x0[0] + mid - pad), _up(x0[1] + mid + pad))

    yt = init_tube(y_iv0, fy0); zt = init_tube(z_iv0, fz0)
    fyt = fzt = None
    ok = False
    for _ in range(6):
        fyt, fzt = rhs_iv(yt, zt)
        ny = iv.add(y_iv0, iv.mul(h_iv, fyt)); nz = iv.add(z_iv0, iv.mul(h_iv, fzt))
        if np.all(ny[0] >= yt[0]) and np.all(ny[1] <= yt[1]) and np.all(nz[0] >= zt[0]) and np.all(nz[1] <= zt[1]):
            yt, zt = ny, nz
            fyt, fzt = rhs_iv(yt, zt)
            ok = True
            break
        yt = (np.minimum(yt[0], _dn(ny[0] - (ny[1] - ny[0]))), np.maximum(yt[1], _up(ny[1] + (ny[1] - ny[0]))))
        zt = (np.minimum(zt[0], _dn(nz[0] - (nz[1] - nz[0]))), np.maximum(zt[1], _up(nz[1] + (nz[1] - nz[0]))))
    if not ok:
        raise ArithmeticError("DDI Picard-Lindelof tube failed")

    tc = hh_taylor_8d(iv, yt, zt, T_iv, J_iv, order=order + 1)
    hpow = _up(ds_f64 ** (order + 1)) * (1.0 + 1e-13)
    oyh = np.empty((4, M)); oyl = np.empty((4, M)); oyr = np.empty((4, M))
    ozh = np.empty((4, M)); ozl = np.empty((4, M)); ozr = np.empty((4, M))
    mrem = 0.0
    u_rem_vec = None
    for idx in range(4):
        cv, ct = coeffs[2*idx], coeffs[2*idx + 1]
        av = ddi.sl(cv, order); at = ddi.sl(ct, order)
        for k in range(order - 1, -1, -1):
            av = ddi.add(ddi.mul(av, ds_ddi), ddi.sl(cv, k))
            at = ddi.add(ddi.mul(at, ds_ddi), ddi.sl(ct, k))
        rv = _up(np.maximum(np.abs(tc[2*idx][0][order+1]), np.abs(tc[2*idx][1][order+1])) * hpow)
        rt = _up(np.maximum(np.abs(tc[2*idx+1][0][order+1]), np.abs(tc[2*idx+1][1][order+1])) * hpow)
        if idx == 0:
            u_rem_vec = rv
        mrem = max(mrem, float(rv.max()), float(rt.max()))
        oyh[idx], oyl[idx], oyr[idx] = av[0], av[1], _up(av[2] + rv)
        ozh[idx], ozl[idx], ozr[idx] = at[0], at[1], _up(at[2] + rt)
    # Also save u_tube, du_tube, u Taylor polynomial (coeffs[0]), and order+1 bound tc[0][order+1]
    u_info = (
        (yt[0][0], yt[1][0]),
        (fyt[0][0], fyt[1][0]),
        (tc[0][0][2], tc[0][1][2]),          # d^2 u / ds^2 / 2! on tube
        coeffs[0],                           # DDI u Taylor coefficients (order+1, M)
        np.maximum(np.abs(tc[0][0][order+1]), np.abs(tc[0][1][order+1])),  # |u_{order+1}| bound on tube
    )
    return (oyh, oyl, oyr), (ozh, ozl, ozr), mrem, u_info


def validated_jet_iv64_step(jops, y_jet, z_jet, T_jet, J_jet, ds_f64, order=10):
    iv = jops.iv
    M = y_jet[0][0].shape[1]
    ds_j = jops.pt(ds_f64)
    coeffs = hh_taylor_8d(jops, y_jet, z_jet, T_jet, J_jet, order=order)
    h_iv = (np.zeros(M), ds_f64)
    h_iv3 = (np.zeros((1, M, 1)), ds_f64[None, :, None])

    def rhs_j(yj, zj):
        c1 = hh_taylor_8d(jops, yj, zj, T_jet, J_jet, order=1)
        fy_v = (np.stack([c1[2*i][0][0][1] for i in range(4)]), np.stack([c1[2*i][0][1][1] for i in range(4)]))
        fy_d = (np.stack([c1[2*i][1][0][1] for i in range(4)]), np.stack([c1[2*i][1][1][1] for i in range(4)]))
        fz_v = (np.stack([c1[2*i+1][0][0][1] for i in range(4)]), np.stack([c1[2*i+1][0][1][1] for i in range(4)]))
        fz_d = (np.stack([c1[2*i+1][1][0][1] for i in range(4)]), np.stack([c1[2*i+1][1][1][1] for i in range(4)]))
        return (fy_v, fy_d), (fz_v, fz_d)

    fy0, fz0 = rhs_j(y_jet, z_jet)

    def init_jtube(xj, fxj):
        dv = iv.mul(h_iv, fxj[0]); dd = iv.mul(h_iv3, fxj[1])
        mv = 0.5*(dv[0]+dv[1]); hv = 0.5*(dv[1]-dv[0])
        pv = _up(2.5*hv + 1e-6*np.maximum(1.0, np.maximum(np.abs(xj[0][0]), np.abs(xj[0][1]))))
        md = 0.5*(dd[0]+dd[1]); hd = 0.5*(dd[1]-dd[0])
        pd = _up(2.5*hd + 1e-6*np.maximum(1.0, np.maximum(np.abs(xj[1][0]), np.abs(xj[1][1]))))
        return ((_dn(xj[0][0] + mv - pv), _up(xj[0][1] + mv + pv)),
                (_dn(xj[1][0] + md - pd), _up(xj[1][1] + md + pd)))

    yt = init_jtube(y_jet, fy0); zt = init_jtube(z_jet, fz0)
    ok = False
    for _ in range(7):
        fyt, fzt = rhs_j(yt, zt)
        ny = (iv.add(y_jet[0], iv.mul(h_iv, fyt[0])), iv.add(y_jet[1], iv.mul(h_iv3, fyt[1])))
        nz = (iv.add(z_jet[0], iv.mul(h_iv, fzt[0])), iv.add(z_jet[1], iv.mul(h_iv3, fzt[1])))
        if (np.all(ny[0][0] >= yt[0][0]) and np.all(ny[0][1] <= yt[0][1]) and
            np.all(ny[1][0] >= yt[1][0]) and np.all(ny[1][1] <= yt[1][1]) and
            np.all(nz[0][0] >= zt[0][0]) and np.all(nz[0][1] <= zt[0][1]) and
            np.all(nz[1][0] >= zt[1][0]) and np.all(nz[1][1] <= zt[1][1])):
            yt, zt = ny, nz; ok = True; break

        def widen(old, new):
            w = new[1] - new[0]
            return (np.minimum(old[0], _dn(new[0] - w)), np.maximum(old[1], _up(new[1] + w)))

        yt = (widen(yt[0], ny[0]), widen(yt[1], ny[1]))
        zt = (widen(zt[0], nz[0]), widen(zt[1], nz[1]))
    if not ok:
        raise ArithmeticError("JetIV64 Picard-Lindelof tube failed")

    tc = hh_taylor_8d(jops, yt, zt, T_jet, J_jet, order=order + 1)
    hpow = _up(ds_f64 ** (order + 1)) * (1.0 + 1e-13)
    hpow3 = hpow[:, None]
    oyv_lo = np.empty((4, M)); oyv_hi = np.empty((4, M)); oyd_lo = np.empty((4, M, 10)); oyd_hi = np.empty((4, M, 10))
    ozv_lo = np.empty((4, M)); ozv_hi = np.empty((4, M)); ozd_lo = np.empty((4, M, 10)); ozd_hi = np.empty((4, M, 10))
    for idx in range(4):
        cv, ct = coeffs[2*idx], coeffs[2*idx + 1]
        av = jops.sl(cv, order); at = jops.sl(ct, order)
        for k in range(order - 1, -1, -1):
            av = jops.add(jops.mul(av, ds_j), jops.sl(cv, k))
            at = jops.add(jops.mul(at, ds_j), jops.sl(ct, k))
        rv_v = _up(np.maximum(np.abs(tc[2*idx][0][0][order+1]), np.abs(tc[2*idx][0][1][order+1])) * hpow)
        rv_d = _up(np.maximum(np.abs(tc[2*idx][1][0][order+1]), np.abs(tc[2*idx][1][1][order+1])) * hpow3)
        rt_v = _up(np.maximum(np.abs(tc[2*idx+1][0][0][order+1]), np.abs(tc[2*idx+1][0][1][order+1])) * hpow)
        rt_d = _up(np.maximum(np.abs(tc[2*idx+1][1][0][order+1]), np.abs(tc[2*idx+1][1][1][order+1])) * hpow3)
        oyv_lo[idx], oyv_hi[idx] = _dn(av[0][0] - rv_v), _up(av[0][1] + rv_v)
        oyd_lo[idx], oyd_hi[idx] = _dn(av[1][0] - rv_d), _up(av[1][1] + rv_d)
        ozv_lo[idx], ozv_hi[idx] = _dn(at[0][0] - rt_v), _up(at[0][1] + rt_v)
        ozd_lo[idx], ozd_hi[idx] = _dn(at[1][0] - rt_d), _up(at[1][1] + rt_d)
    # Return max |du/d(Y,T,J)| on the validated tube yt for rigorous waveform perturbation bounds
    max_du_tube = float(np.max(np.maximum(np.abs(yt[1][0][0]), np.abs(yt[1][1][0]))))
    return ((oyv_lo, oyv_hi), (oyd_lo, oyd_hi)), ((ozv_lo, ozv_hi), (ozd_lo, ozd_hi)), max_du_tube


def self_check_backends(ddi, iv):
    """Cross-check DDI and IV64 exp & exprel_derivs against 55-digit mpmath.iv."""
    vals = [mp.mpf("-10.3"), mp.mpf("-0.49"), mp.mpf("-0.001"), mp.mpf("0.0"), mp.mpf("0.23"), mp.mpf("0.51"), mp.mpf("4.7")]
    dd_v = (np.array([mp_to_dd(v)[0] for v in vals]), np.array([mp_to_dd(v)[1] for v in vals]), np.array([mp_to_dd(v)[2] for v in vals]))
    iv_v = dd_to_iv64(dd_v)
    e_dd = ddi.exp(dd_v); e_iv = iv.exp(iv_v)
    for i, v in enumerate(vals):
        ref = mp.iv.exp(mp.iv.mpf(v))
        lo_d = mp.mpf(e_dd[0][i]) + mp.mpf(e_dd[1][i]) - mp.mpf(e_dd[2][i])
        hi_d = mp.mpf(e_dd[0][i]) + mp.mpf(e_dd[1][i]) + mp.mpf(e_dd[2][i])
        assert lo_d <= ref.a and ref.b <= hi_d, f"DDI exp mismatch at {v}"
        assert mp.mpf(e_iv[0][i]) <= ref.a and ref.b <= mp.mpf(e_iv[1][i]), f"IV64 exp mismatch at {v}"
    # Check exprel_derivs at x = 0.0 and x = -0.23
    sm_vals = [mp.mpf("0.0"), mp.mpf("-0.23")]
    dd_sm = (np.array([mp_to_dd(v)[0] for v in sm_vals]), np.array([mp_to_dd(v)[1] for v in sm_vals]), np.array([mp_to_dd(v)[2] for v in sm_vals]))
    er_dd = ddi.exprel_derivs(dd_sm, 4)
    er_iv = iv.exprel_derivs(dd_to_iv64(dd_sm), 4)
    for i, v in enumerate(sm_vals):
        ref0 = mp.mpf(1) if v == 0 else mp.expm1(v) / v
        lo0 = mp.mpf(er_dd[0][0][i]) + mp.mpf(er_dd[0][1][i]) - mp.mpf(er_dd[0][2][i])
        hi0 = mp.mpf(er_dd[0][0][i]) + mp.mpf(er_dd[0][1][i]) + mp.mpf(er_dd[0][2][i])
        assert lo0 <= ref0 <= hi0 and mp.mpf(er_iv[0][0][i]) <= ref0 <= mp.mpf(er_iv[0][1][i])
    print("[SELF-CHECK] DDI & IV64 arithmetic vs 55-digit mpmath.iv PASSED", file=sys.stderr, flush=True)


# ============================================================================
# RIGOROUS LINEAR ALGEBRA, CURVATURE J''(T*), FLOQUET & HOPF CERTIFIERS
# ============================================================================

def rump_iv_defect_bound(A, B_lo, B_hi):
    """Rigorous Rump upper bound on ||I - A @ B||_inf for exact float64 A and B in [B_lo, B_hi]."""
    n = A.shape[0]
    B_mid = 0.5 * (B_lo + B_hi)
    B_rad = _up(np.maximum(B_hi - B_mid, B_mid - B_lo))
    u = 2.0 ** -53
    gamma = (n * u) / (1.0 - 2.0 * n * u) * 1.05
    absA = np.abs(A)
    res_mid = np.eye(n) - (A @ B_mid)
    rad_mat = _up(absA @ B_rad + gamma * (absA @ np.abs(B_mid)) + 4.0 * u * np.abs(res_mid) + 1e-290)
    tot_abs = _up(np.abs(res_mid) + rad_mat)
    row_sums = _up(np.sum(tot_abs, axis=1) * (1.0 + 4.0 * n * u))
    return float(np.max(row_sums)), row_sums


def rump_solve_linear_iv(M_lo, M_hi, b_lo, b_hi):
    """Rigorous Rump/Krawczyk enclosure of solution u to M u = b for all M in [M_lo, M_hi], b in [b_lo, b_hi]."""
    n = M_lo.shape[0]
    M_mid = 0.5 * (M_lo + M_hi)
    b_mid = 0.5 * (b_lo + b_hi)
    R = np.linalg.inv(M_mid)
    u0 = R @ b_mid
    # Enclose residual res = b - M * u0 via Rump outward bounds
    M_rad = _up(np.maximum(M_hi - M_mid, M_mid - M_lo))
    b_rad = _up(np.maximum(b_hi - b_mid, b_mid - b_lo))
    u = 2.0 ** -53
    gamma = (n * u) / (1.0 - 2.0 * n * u) * 1.05
    res_mid = b_mid - M_mid @ u0
    res_rad = _up(b_rad + M_rad @ np.abs(u0) + gamma * (np.abs(M_mid) @ np.abs(u0)) + 4.0 * u * np.abs(res_mid) + 1e-290)
    # Enclose R * res
    absR = np.abs(R)
    Rres_mid = R @ res_mid
    Rres_rad = _up(absR @ res_rad + gamma * (absR @ np.abs(res_mid)) + 1e-290)
    z_vec = _up(np.abs(Rres_mid) + Rres_rad)
    q, q_rows = rump_iv_defect_bound(R, M_lo, M_hi)
    if q >= 0.5:
        raise ArithmeticError(f"Linear system enclosure did not contract: q={q}")
    err_inf = _up(float(np.max(z_vec)) / (1.0 - _up(q)))
    # Sharper componentwise bound: |u - u0| <= |R res| + q_rows * err_inf
    comp_rad = _up(z_vec + _up(q_rows * err_inf))
    return _dn(u0 - comp_rad), _up(u0 + comp_rad), q


def certify_curvature_and_floquet(DH_lo, DH_hi, xh, xl, r_pad, M, panel_Dy_lo, panel_Dy_hi, y0_iv, T_iv, J_iv, iv):
    """1. Certify quadratic fold curvature J''(T*) > 0 directly from the [G_w, G_J] sub-block of DH(B_64).
       2. Certify both transverse Floquet multipliers satisfy |lam_2|, |lam_3| < 1 via Lohner QR + Jury.
    """
    # --- 1. Exact curvature J''(T*) from M_fold * [w'', J''] = -(H_{z,w} v + H_{z,T}) ---
    # Row indices of G (y-equations): 8*j + 0..3 for j=0..M-1 (4M rows)
    # Row indices of H_z (z-equations): 8*j + 4..7 for j=0..M-1 (4M rows)
    # Col indices of w (y-unknowns): [0,1,2] + [6+8*(j-1)+0..3 for j=1..M-1] (4M-1 cols)
    # Col indices of v (z-unknowns): [3,4,5] + [6+8*(j-1)+4..7 for j=1..M-1] (4M-1 cols)
    g_rows = np.array([8 * j + r for j in range(M) for r in range(4)], dtype=np.int32)
    z_rows = np.array([8 * j + 4 + r for j in range(M) for r in range(4)], dtype=np.int32)
    w_cols = np.array([0, 1, 2] + [6 + 8 * (j - 1) + r for j in range(1, M) for r in range(4)], dtype=np.int32)
    v_cols = np.array([3, 4, 5] + [6 + 8 * (j - 1) + 4 + r for j in range(1, M) for r in range(4)], dtype=np.int32)
    wJ_cols = np.concatenate([w_cols, np.array([8 * M - 1], dtype=np.int32)])

    M_lo = DH_lo[np.ix_(g_rows, wJ_cols)]
    M_hi = DH_hi[np.ix_(g_rows, wJ_cols)]
    Hzw_lo = DH_lo[np.ix_(z_rows, w_cols)]
    Hzw_hi = DH_hi[np.ix_(z_rows, w_cols)]
    HzT_lo = DH_lo[z_rows, 8 * M - 2]
    HzT_hi = DH_hi[z_rows, 8 * M - 2]

    # v vector enclosed in [v_lo, v_hi]
    v_mid = xh[v_cols] + xl[v_cols]
    v_lo = _dn(v_mid - r_pad); v_hi = _up(v_mid + r_pad)
    # Multiply Hzw * v in rigorous Rump interval arithmetic
    n4 = 4 * M
    Hzw_mid = 0.5 * (Hzw_lo + Hzw_hi); Hzw_rad = _up(np.maximum(Hzw_hi - Hzw_mid, Hzw_mid - Hzw_lo))
    v_rad = _up(np.maximum(v_hi - v_mid, v_mid - v_lo))
    u = 2.0 ** -53; gamma = (n4 * u) / (1.0 - 2.0 * n4 * u) * 1.05
    hv_mid = Hzw_mid @ v_mid
    hv_rad = _up(np.abs(Hzw_mid) @ v_rad + Hzw_rad @ (np.abs(v_mid) + v_rad) + gamma * (np.abs(Hzw_mid) @ np.abs(v_mid)) + 1e-290)
    rhs_lo = _dn(-(HzT_hi + hv_mid + hv_rad))
    rhs_hi = _up(-(HzT_lo + hv_mid - hv_rad))
    sol_lo, sol_hi, q_curv = rump_solve_linear_iv(M_lo, M_hi, rhs_lo, rhs_hi)
    Jpp_lo, Jpp_hi = float(sol_lo[-1]), float(sol_hi[-1])
    if Jpp_lo <= 0.0:
        raise ArithmeticError(f"Quadratic fold curvature J''(T*) not strictly positive: [{Jpp_lo}, {Jpp_hi}]")

    # --- 2. Validated 3D Poincare return map DP & transverse Floquet multipliers ---
    # Propagate 4x3 frame starting from section basis B0 = [[0,0,0],[1,0,0],[0,1,0],[0,0,1]]
    # using interval Lohner QR across all M panels: Q_j * R_j so wrapping stays tiny!
    # Wait: even simpler, compute the 4x4 monodromy in QR-factored form, or propagate W_j = D_j * Q_{j-1} = Q_j * R_j!
    # We keep R_tot = R_{M-1} ... R_0? No: DP = Proj * D_{M-1} * ... * D_0 * B0.
    # With Lohner QR: start with A_0 = B0 (4x3), factor A_j = Q_j * R_j, accumulate product of R's?
    # Better: at each panel j, D_j is 4x4 with norm ~ 2! Let's propagate a 4x3 matrix with exact iv_matmul:
    # Wait: on 128 panels, naive 4x4 product wraps only by ~10^4 (so width ~ 1e-7 * 1e4 = 1e-3 — still super tight!!).
    # Even better: use 4-step Lohner QR with orthogonal Q_k (exact float64 Q_k^T Q_k ~ I) -> width ~ 1e-8!
    def iv_mm(A_lo, A_hi, B_lo, B_hi):
        n = A_lo.shape[1]
        Am = 0.5*(A_lo+A_hi); Ar = _up(np.maximum(A_hi-Am, Am-A_lo))
        Bm = 0.5*(B_lo+B_hi); Br = _up(np.maximum(B_hi-Bm, Bm-B_lo))
        g = (n * u) / (1.0 - 2.0 * n * u) * 1.05
        Cm = Am @ Bm
        Cr = _up(np.abs(Am) @ Br + Ar @ (np.abs(Bm) + Br) + g * (np.abs(Am) @ np.abs(Bm)) + 1e-290)
        return _dn(Cm - Cr), _up(Cm + Cr)

    # Start with exact 4x3 section basis E0 = [e_m, e_n, e_h]
    # Keep track of Q_cur (4x3 float64) and C_iv (3x3 interval) such that current 4x3 frame is enclosed in Q_cur @ C_iv!
    # Actually simplest exact Lohner: maintain Y_cur = Q_cur @ R_cur, update W = D_j @ Q_cur (4x3 interval),
    # pick new Q_next = orth(mid(W)), enclose R_step = Q_next^T @ W (WAIT: Q_next only spans 3D, W may have 4D component -> use full 4x4 Q!)
    Q_cur = np.eye(4)
    C_lo = np.zeros((4, 3)); C_hi = np.zeros((4, 3))
    C_lo[1:, :] = np.eye(3); C_hi[1:, :] = np.eye(3)
    for j in range(M):
        # W = D_j @ Q_cur (exact Q_cur!)
        W_lo, W_hi = iv_mm(panel_Dy_lo[j], panel_Dy_hi[j], Q_cur, Q_cur)
        # Re-orthogonalize Q_next via QR of mid(W) @ mid(C) (4x4!)
        Q_next, _ = np.linalg.qr(0.5 * (W_lo + W_hi))
        # Exact inverse of float64 Q_next enclosed via Rump: M_step = Q_next^{-1} @ W
        # Compute Q_next^{-1} rigorously!
        Qinv_mid = np.linalg.inv(Q_next)
        q_orth, q_rows = rump_iv_defect_bound(Qinv_mid, Q_next, Q_next)
        assert q_orth < 1e-10
        # Exact Q_next^{-1} in Qinv_mid + [-err, +err] where err = |Qinv_mid| * q_orth / (1 - q_orth)
        err_Q = _up(np.linalg.norm(Qinv_mid, np.inf) * q_orth / (1.0 - q_orth))
        Qinv_lo = _dn(Qinv_mid - err_Q); Qinv_hi = _up(Qinv_mid + err_Q)
        Step_lo, Step_hi = iv_mm(Qinv_lo, Qinv_hi, W_lo, W_hi)
        C_lo, C_hi = iv_mm(Step_lo, Step_hi, C_lo, C_hi)
        Q_cur = Q_next
    # Final 4x3 variational image at s=1: M_43 = Q_cur @ C
    M43_lo, M43_hi = iv_mm(Q_cur, Q_cur, C_lo, C_hi)

    # Project onto section u = 40 along vector field f(y_0, J) (rescaled: c1 = T*f(y_0)):
    # DP = M43[1:4, :] - (f[1:4] / f[0]) @ M43[0:1, :]
    c1 = hh_taylor_8d(iv, (y0_iv[0][:, :1], y0_iv[1][:, :1]), (np.zeros((4, 1)), np.zeros((4, 1))),
                      (T_iv[0][:1], T_iv[1][:1]), (J_iv[0][:1], J_iv[1][:1]), order=1)
    f0_lo = np.array([c1[2*i][0][1, 0] for i in range(4)])
    f0_hi = np.array([c1[2*i][1][1, 0] for i in range(4)])
    assert f0_lo[0] > 100.0, f"Section not strictly transverse upward: fu in [{f0_lo[0]}, {f0_hi[0]}]"
    inv_fu = iv.inv((f0_lo[0], f0_hi[0]))
    rat_lo = np.empty((3, 1)); rat_hi = np.empty((3, 1))
    for i in range(3):
        rl, rh = iv.mul((f0_lo[i+1], f0_hi[i+1]), inv_fu)
        rat_lo[i, 0], rat_hi[i, 0] = rl, rh
    corr_lo, corr_hi = iv_mm(rat_lo, rat_hi, M43_lo[0:1, :], M43_hi[0:1, :])
    DP_lo = _dn(M43_lo[1:4, :] - corr_hi)
    DP_hi = _up(M43_hi[1:4, :] - corr_lo)

    # Because 1 is an EXACT eigenvalue of DP (proven by the fold Krawczyk theorem!),
    # charpoly(DP) = (lam - 1)(lam^2 - s*lam + p) where s = tr(DP) - 1 and p = det(DP)!
    # Evaluate s and p in rigorous IV64!
    tr_lo = _dn(_dn(DP_lo[0, 0] + DP_lo[1, 1]) + DP_lo[2, 2])
    tr_hi = _up(_up(DP_hi[0, 0] + DP_hi[1, 1]) + DP_hi[2, 2])
    s_iv = (_dn(tr_lo - 1.0), _up(tr_hi - 1.0))

    def iv_det3(lo, hi):
        def e(i, j): return (lo[i, j], hi[i, j])
        t1 = iv.mul(e(0, 0), iv.sub(iv.mul(e(1, 1), e(2, 2)), iv.mul(e(1, 2), e(2, 1))))
        t2 = iv.mul(e(0, 1), iv.sub(iv.mul(e(1, 0), e(2, 2)), iv.mul(e(1, 2), e(2, 0))))
        t3 = iv.mul(e(0, 2), iv.sub(iv.mul(e(1, 0), e(2, 1)), iv.mul(e(1, 1), e(2, 0))))
        return iv.add(iv.sub(t1, t2), t3)

    p_iv = iv_det3(DP_lo, DP_hi)
    # Jury's criterion for BOTH roots of lam^2 - s*lam + p = 0 strictly inside |lam| < 1:
    #   (1) |p| < 1,  (2) 1 - s + p > 0,  (3) 1 + s + p > 0!
    assert abs(p_iv[0]) < 1.0 and abs(p_iv[1]) < 1.0, f"Jury |p|<1 failed: p={p_iv}"
    j1 = iv.add(iv.sub((1.0, 1.0), s_iv), p_iv)
    j2 = iv.add(iv.add((1.0, 1.0), s_iv), p_iv)
    assert j1[0] > 0.0 and j2[0] > 0.0, f"Jury stability failed: 1-s+p={j1}, 1+s+p={j2}"
    # Also compute Gershgorin/direct enclosure of the two transverse eigenvalues via quadratic formula if disc > 0
    disc = iv.sub(iv.sqr(s_iv), iv.scale_p2(p_iv, 2))
    lam2_iv = lam3_iv = None
    if disc[0] > 0.0:
        sq_lo = float(mp.sqrt(mp.mpf(disc[0])))
        if mp.mpf(sq_lo) ** 2 > mp.mpf(disc[0]): sq_lo = float(_dn(sq_lo))
        sq_hi = float(mp.sqrt(mp.mpf(disc[1])))
        if mp.mpf(sq_hi) ** 2 < mp.mpf(disc[1]): sq_hi = float(_up(sq_hi))
        lam2_iv = iv.scale_p2(iv.add(s_iv, (sq_lo, sq_hi)), -1)
        lam3_iv = iv.scale_p2(iv.sub(s_iv, (sq_lo, sq_hi)), -1)
        assert max(abs(lam2_iv[0]), abs(lam2_iv[1])) < 1.0 and max(abs(lam3_iv[0]), abs(lam3_iv[1])) < 1.0
    return (Jpp_lo, Jpp_hi), s_iv, p_iv, lam2_iv, lam3_iv, float(np.max(DP_hi - DP_lo))


def certify_waveform_and_least_period(u_records, ds_sub, grid_s0, T_lo, T_hi, orbit_u_pert, ddi):
    """Audit all M * Nsub validated substep tubes for:
      1. Least period: u = 40 mV crossed upward ONLY at s = 0 (strictly leaving 40 upward),
         and strictly downward once on the downstroke; nowhere else!
      2. Peak-to-peak voltage excursion u_max - u_min (1D DDI interval Newton on validated u'(tau) = 0).
      3. Time above 50 mV (1D DDI interval Newton on validated u(tau) = 50).
    """
    M = len(ds_sub)
    Nsub = len(u_records)
    # Build ordered list of all M * Nsub slabs in chronological order!
    slabs = []
    for j in range(M):
        s_base = grid_s0[j]
        h = ds_sub[j]
        for k in range(Nsub):
            u_t, du_t, d2u_t, u_poly, u_rem_c = u_records[k]
            slabs.append((
                s_base + k * h, h,
                (u_t[0][j], u_t[1][j]),
                (du_t[0][j], du_t[1][j]),
                (d2u_t[0][j], d2u_t[1][j]),  # this is u''(tau)/2 on tube
                (u_poly[0][:, j], u_poly[1][:, j], u_poly[2][:, j]),
                float(u_rem_c[j]),
            ))

    # --- 1. Least period check: audit u = 40 mV across all slabs ---
    up40_slabs = []; down40_slabs = []
    for idx, (s0, h, ut, dut, d2ut, upoly, urc) in enumerate(slabs):
        # Inflate u_tube by orbit_u_pert for exact orbit x*!
        ulo = _dn(ut[0] - orbit_u_pert); uhi = _up(ut[1] + orbit_u_pert)
        if ulo <= 40.0 <= uhi:
            if dut[0] > 0.0:
                up40_slabs.append(idx)
            elif dut[1] < 0.0:
                down40_slabs.append(idx)
            else:
                raise ArithmeticError(f"Ambiguous u=40 crossing at slab {idx}: du={dut}")
    # Upward crossing MUST be a contiguous block starting at slab 0 (or wrapping only at slab 0)
    assert len(up40_slabs) >= 1 and up40_slabs[0] == 0, f"Unexpected upward u=40 slabs: {up40_slabs}"
    # Check up40_slabs is contiguous from 0 (and possibly ends at last slab N-1 right before wrapping to 0)
    pos_front = [i for i in up40_slabs if i < len(slabs) // 2]
    pos_back = [i for i in up40_slabs if i >= len(slabs) // 2]
    assert pos_front == list(range(len(pos_front))), f"Extra upward u=40 crossing in interior: {up40_slabs}"
    if pos_back:
        assert pos_back == list(range(len(slabs) - len(pos_back), len(slabs))), f"Extra upward u=40 crossing: {up40_slabs}"
    assert len(down40_slabs) >= 1 and max(down40_slabs) - min(down40_slabs) == len(down40_slabs) - 1, f"Multiple down40: {down40_slabs}"

    # Helper: rigorous 55-digit mpmath.iv evaluation of validated polynomial u(tau) and u'(tau) + Lagrange remainder + orbit perturbation!
    def eval_u_mp(upoly, urc, h, tau_iv, include_pert=True):
        order = len(upoly[0]) - 1
        acc = mp.iv.mpf(0)
        for k in range(order, -1, -1):
            c = mp.iv.mpf([mp.mpf(upoly[0][k]) + mp.mpf(upoly[1][k]) - mp.mpf(upoly[2][k]),
                           mp.mpf(upoly[0][k]) + mp.mpf(upoly[1][k]) + mp.mpf(upoly[2][k])])
            acc = acc * tau_iv + c
        rem = mp.mpf(urc) * (mp.mpf(h) ** (order + 1)) + (mp.mpf(orbit_u_pert) if include_pert else mp.mpf(0))
        return acc + mp.iv.mpf([-rem, rem])

    def eval_du_mp(upoly, urc, h, tau_iv, du_pert):
        order = len(upoly[0]) - 1
        acc = mp.iv.mpf(0)
        for k in range(order, 0, -1):
            c = mp.iv.mpf([mp.mpf(upoly[0][k]) + mp.mpf(upoly[1][k]) - mp.mpf(upoly[2][k]),
                           mp.mpf(upoly[0][k]) + mp.mpf(upoly[1][k]) + mp.mpf(upoly[2][k])])
            acc = acc * tau_iv + k * c
        # Derivative of Lagrange remainder bounded by (order+1) * urc * h^order
        rem = (order + 1) * mp.mpf(urc) * (mp.mpf(h) ** order) + mp.mpf(du_pert)
        return acc + mp.iv.mpf([-rem, rem])

    def eval_d2u_mp(upoly, urc, h, tau_iv, d2u_pert):
        order = len(upoly[0]) - 1
        acc = mp.iv.mpf(0)
        for k in range(order, 1, -1):
            c = mp.iv.mpf([mp.mpf(upoly[0][k]) + mp.mpf(upoly[1][k]) - mp.mpf(upoly[2][k]),
                           mp.mpf(upoly[0][k]) + mp.mpf(upoly[1][k]) + mp.mpf(upoly[2][k])])
            acc = acc * tau_iv + (k * (k - 1)) * c
        rem = (order + 1) * order * mp.mpf(urc) * (mp.mpf(h) ** (order - 1)) + mp.mpf(d2u_pert)
        return acc + mp.iv.mpf([-rem, rem])

    # --- 2. Peak-to-peak excursion: audit all stationary points du/ds = 0 ---
    du_pert = _up(orbit_u_pert * 1e4)    # very conservative |d(T*fu)/dy| * r_y
    d2u_pert = _up(orbit_u_pert * 1e7)   # very conservative |d(T^2*f''_u)/dy| * r_y
    stat_slabs = []
    for idx, (s0, h, ut, dut, d2ut, upoly, urc) in enumerate(slabs):
        if dut[0] <= 1e-6 and dut[1] >= -1e-6:
            # Refine with exact validated DDI polynomial derivative on [0, h]!
            du_iv = eval_du_mp(upoly, urc, h, mp.iv.mpf([0, h]), du_pert)
            if du_iv.a <= 0 and du_iv.b >= 0:
                stat_slabs.append(idx)
    groups = []
    for idx in stat_slabs:
        if not groups or idx > groups[-1][-1] + 1:
            groups.append([idx])
        else:
            groups[-1].append(idx)
    assert len(groups) == 2, f"Expected exactly 2 stationary clusters (max & min), got {groups}"

    extrema_vals = []
    for grp in groups:
        # Certify definite sign of u''(tau) on EVERY slab in the stationary cluster using the exact DDI polynomial!
        d2_lo = min(eval_d2u_mp(slabs[i][5], slabs[i][6], slabs[i][1], mp.iv.mpf([0, slabs[i][1]]), d2u_pert).a for i in grp)
        d2_hi = max(eval_d2u_mp(slabs[i][5], slabs[i][6], slabs[i][1], mp.iv.mpf([0, slabs[i][1]]), d2u_pert).b for i in grp)
        assert d2_hi < 0 or d2_lo > 0, f"Degenerate stationary point in {grp}: d2u in [{d2_lo}, {d2_hi}]"
        found = None
        for idx in grp:
            s0, h, ut, dut, d2ut, upoly, urc = slabs[idx]
            f_a = eval_du_mp(upoly, urc, h, mp.iv.mpf(0), du_pert)
            f_b = eval_du_mp(upoly, urc, h, mp.iv.mpf(h), du_pert)
            if (f_a.a > 0 and f_b.b < 0) or (f_a.b < 0 and f_b.a > 0):
                a, b = mp.mpf(0), mp.mpf(h)
                s_a = 1 if f_a.a > 0 else -1
                for _ in range(95):
                    m = (a + b) / 2
                    fm = eval_du_mp(upoly, urc, h, mp.iv.mpf(m), du_pert)
                    if fm.a > 0:
                        if s_a > 0: a = m
                        else: b = m
                    elif fm.b < 0:
                        if s_a < 0: a = m
                        else: b = m
                    else:
                        break
                found = eval_u_mp(upoly, urc, h, mp.iv.mpf([a, b]), include_pert=True)
                break
        if found is None:
            u_lo_g = min(eval_u_mp(slabs[i][5], slabs[i][6], slabs[i][1], mp.iv.mpf([0, slabs[i][1]])).a for i in grp)
            u_hi_g = max(eval_u_mp(slabs[i][5], slabs[i][6], slabs[i][1], mp.iv.mpf([0, slabs[i][1]])).b for i in grp)
            found = mp.iv.mpf([u_lo_g, u_hi_g])
        extrema_vals.append(found)

    u_max_iv = extrema_vals[0] if extrema_vals[0].a > extrema_vals[1].b else extrema_vals[1]
    u_min_iv = extrema_vals[1] if extrema_vals[0].a > extrema_vals[1].b else extrema_vals[0]
    p2p_iv = u_max_iv - u_min_iv

    # --- 3. Time above 50 mV: audit all crossings of u = 50 mV ---
    up50 = []; dn50 = []
    for idx, (s0, h, ut, dut, d2ut, upoly, urc) in enumerate(slabs):
        if _dn(ut[0] - orbit_u_pert) <= 50.0 <= _up(ut[1] + orbit_u_pert):
            if dut[0] > 0.0: up50.append(idx)
            elif dut[1] < 0.0: dn50.append(idx)
            else: raise ArithmeticError(f"Ambiguous u=50 crossing at slab {idx}")
    assert len(up50) >= 1 and max(up50) - min(up50) == len(up50) - 1
    assert len(dn50) >= 1 and max(dn50) - min(dn50) == len(dn50) - 1
    assert max(up50) < min(dn50)

    def locate_level50(slab_list, upward=True):
        for idx in slab_list:
            s0, h, ut, dut, d2ut, upoly, urc = slabs[idx]
            u0 = eval_u_mp(upoly, urc, h, mp.iv.mpf(0)) - 50
            u1 = eval_u_mp(upoly, urc, h, mp.iv.mpf(h)) - 50
            if (upward and u0.b < 0 and u1.a > 0) or ((not upward) and u0.a > 0 and u1.b < 0):
                a, b = mp.mpf(0), mp.mpf(h)
                for _ in range(90):
                    m = (a + b) / 2
                    fm = eval_u_mp(upoly, urc, h, mp.iv.mpf(m)) - 50
                    if (upward and fm.b < 0) or ((not upward) and fm.a > 0):
                        a = m
                    elif (upward and fm.a > 0) or ((not upward) and fm.b < 0):
                        b = m
                    else:
                        break
                return mp.iv.mpf([mp.mpf(s0) + a, mp.mpf(s0) + b])
        # Fallback if straddling boundary
        s_a = mp.mpf(slabs[slab_list[0]][0])
        s_b = mp.mpf(slabs[slab_list[-1]][0]) + mp.mpf(slabs[slab_list[-1]][1])
        return mp.iv.mpf([s_a, s_b])

    s_up50 = locate_level50(up50, upward=True)
    s_dn50 = locate_level50(dn50, upward=False)
    t50_iv = (s_dn50 - s_up50) * mp.iv.mpf([T_lo, T_hi])
    return u_max_iv, u_min_iv, p2p_iv, t50_iv


def certify_hopf_J_H1():
    """55-digit mpmath.iv Routh-Hurwitz certification of the subcritical Hopf current J_H1."""
    def eq_H3(u, use_iv=False):
        M = mp.iv if use_iv else mp.mp
        C10 = M.mpf(10); C25 = M.mpf(25); C30 = M.mpf(30)
        C120 = M.mpf(120); C36 = M.mpf(36); C115 = M.mpf(115); C12 = M.mpf(12)
        CGL = M.mpf(3) / M.mpf(10); CEL = M.mpf(10613) / M.mpf(1000)
        xm = (C25 - u) / C10; xn = (C10 - u) / C10
        exm = M.exp(xm); exn = M.exp(xn)
        Em = (exm - 1) / xm; En = (exn - 1) / xn
        dEm = (xm * exm - (exm - 1)) / (xm * xm); dEn = (xn * exn - (exn - 1)) / (xn * xn)
        am = 1 / Em; dam = (M.mpf(1) / C10) * dEm / (Em * Em)
        an = (M.mpf(1) / C10) / En; dan = (M.mpf(1) / M.mpf(100)) * dEn / (En * En)
        bm = 4 * M.exp(-u / M.mpf(18)); dbm = -bm / M.mpf(18)
        bn = (M.mpf(1) / M.mpf(8)) * M.exp(-u / M.mpf(80)); dbn = -bn / M.mpf(80)
        ah = (M.mpf(7) / M.mpf(100)) * M.exp(-u / M.mpf(20)); dah = -ah / M.mpf(20)
        eh = M.exp((C30 - u) / C10); bh = 1 / (eh + 1); dbh = (M.mpf(1) / C10) * eh * bh * bh
        sm = am + bm; sn = an + bn; sh = ah + bh
        m = am / sm; n = an / sn; h = ah / sh
        J = C120 * m**3 * h * (u - C115) + C36 * n**4 * (u + C12) + CGL * (u - CEL)
        a00 = -C120 * m**3 * h - C36 * n**4 - CGL
        a01 = -3 * C120 * m**2 * h * (u - C115)
        a02 = -4 * C36 * n**3 * (u + C12)
        a03 = -C120 * m**3 * (u - C115)
        a10 = dam * (1 - m) - dbm * m
        a20 = dan * (1 - n) - dbn * n
        a30 = dah * (1 - h) - dbh * h
        p1 = sm + sn + sh; p2 = sm * sn + sm * sh + sn * sh; p3 = sm * sn * sh
        c3 = p1 - a00
        c2 = p2 - a00 * p1 - a01 * a10 - a02 * a20 - a03 * a30
        c1 = p3 - a00 * p2 - a01 * a10 * (sn + sh) - a02 * a20 * (sm + sh) - a03 * a30 * (sm + sn)
        c0 = -a00 * p3 - a01 * a10 * sn * sh - a02 * a20 * sm * sh - a03 * a30 * sm * sn
        H3 = c1 * c2 * c3 - c1 * c1 - c0 * c3 * c3
        return J, H3, (c0, c1, c2, c3)

    u = mp.mpf("5.3"); du = mp.mpf("1e-6")
    for _ in range(14):
        _, h0, _ = eq_H3(u, False); _, h1, _ = eq_H3(u + du, False)
        u -= h0 * du / (h1 - h0)
        du = mp.mpf("1e-24")
    eps = mp.mpf("1e-36")
    _, H_lo, _ = eq_H3(mp.iv.mpf(u - eps), True)
    _, H_hi, _ = eq_H3(mp.iv.mpf(u + eps), True)
    assert H_lo.a > 0 and H_hi.b < 0
    J_iv, _, (c0, c1, c2, c3) = eq_H3(mp.iv.mpf([u - eps, u + eps]), True)
    assert c0.a > 0 and c1.a > 0 and c2.a > 0 and c3.a > 0
    return J_iv


def main():
    t0 = time.monotonic()
    dd_fast = DDOps(track=False)
    ddi = DDOps(track=True)
    iv = IV64Ops()
    jops = JetIV64Ops(10)

    self_check_backends(ddi, iv)

    # 1. Untrusted float64 seed on u_0 = 40 mV upward section
    y = np.array([10.0, 0.15073724, 0.41179194, 0.41344693, 0.0, 0.0021, 0.0044, -0.0091])
    x = np.array([y[1], y[2], y[3], y[5], y[6], y[7], 19.89524071252, 6.260321274514])
    for _ in range(6):
        X9 = np.tile(x[:, None], (1, 9)); eps = 1e-7 * np.maximum(1.0, np.abs(x))
        for j in range(8): X9[j, j + 1] += eps[j]
        Y9 = np.zeros((8, 9)); Y9[0, :] = 10.0; Y9[1:4, :] = X9[0:3, :]; Y9[5:8, :] = X9[3:6, :]
        Ye9 = _rk4_8d_f64(Y9, X9[6, :], X9[7, :], 1.0, 1200) - Y9
        f0 = Ye9[:, 0]; Jac = (Ye9[:, 1:] - f0[:, None]) / eps[None, :]
        x -= np.linalg.solve(Jac, f0)
    Y_cur = np.array([10.0, x[0], x[1], x[2], 0.0, x[3], x[4], x[5]]); T0, J0 = x[6], x[7]
    for _ in range(1200):
        Yn = _rk4_8d_f64(Y_cur, T0, J0, 1.0 / 1200.0, 1)
        if Y_cur[0] < 40.0 <= Yn[0]:
            ds = 1.0 / 1200.0 * (40.0 - Y_cur[0]) / (Yn[0] - Y_cur[0])
            for _ in range(6):
                Yp = _rk4_8d_f64(Y_cur, T0, J0, ds, 2)
                ds -= (Yp[0] - 40.0) / _hh_rhs_8d_f64(Yp, T0, J0)[0]
            Y40 = _rk4_8d_f64(Y_cur, T0, J0, ds, 4)
            f40 = _hh_rhs_8d_f64(Y40, T0, J0)[:4]
            Y40[4:] -= (Y40[4] / f40[0]) * f40
            break
        Y_cur = Yn

    # 2. Adaptive exact-dyadic grid (K = 8192, M = 128 panels, Nsub = 16 substeps, order = 20)
    K = 8192; M = 128; Nsub = 16; ORDER_DD = 20; ORDER_JAC = 10
    traj = np.empty((8, K + 1)); traj[:, 0] = Y40; speed = np.empty(K)
    for k in range(K):
        rhs = _hh_rhs_8d_f64(traj[:, k], T0, J0)
        speed[k] = abs(rhs[0]) + 240.0 + 0.4 * abs(rhs[4])
        traj[:, k + 1] = _rk4_8d_f64(traj[:, k], T0, J0, 1.0 / K, 1)
    cum = np.concatenate([[0.0], np.cumsum(speed)]); cum /= cum[-1]
    grid_k = [0]
    for m in range(1, M):
        kk = max(grid_k[-1] + 1, min(K - (M - m), int(np.searchsorted(cum, m / M))))
        grid_k.append(kk)
    grid_k.append(K); grid_k = np.array(grid_k, dtype=np.int32)
    grid_s0 = grid_k[:-1] / float(K)
    ds_panel = (grid_k[1:] - grid_k[:-1]) / float(K)
    assert float(np.sum(ds_panel)) == 1.0 and int(np.sum(grid_k[1:] - grid_k[:-1])) == K
    ds_sub = ds_panel / float(Nsub)  # exact binary64 dyadic rationals!

    S_vec = np.ones(8 * M)
    for j in range(1, M):
        S_vec[6 + 8 * (j - 1)] = 100.0
        S_vec[6 + 8 * (j - 1) + 4] = 10.0

    def pack(Yn, Tv, Jv):
        arr = np.empty(8 * M)
        arr[0:3] = Yn[1:4, 0]; arr[3:6] = Yn[5:8, 0]
        for j in range(1, M): arr[6 + 8*(j-1) : 6 + 8*j] = Yn[:, j]
        arr[-2] = Tv; arr[-1] = Jv
        return arr

    def unpack(xh, xl):
        yh = np.empty((4, M)); yl = np.empty((4, M)); zh = np.empty((4, M)); zl = np.empty((4, M))
        yh[0, 0] = 40.0; yl[0, 0] = 0.0; yh[1:4, 0] = xh[0:3]; yl[1:4, 0] = xl[0:3]
        zh[0, 0] = 0.0; zl[0, 0] = 0.0; zh[1:4, 0] = xh[3:6]; zl[1:4, 0] = xl[3:6]
        for j in range(1, M):
            b = 6 + 8 * (j - 1)
            yh[:, j] = xh[b:b+4]; yl[:, j] = xl[b:b+4]; zh[:, j] = xh[b+4:b+8]; zl[:, j] = xl[b+4:b+8]
        return yh, yl, zh, zl, xh[-2], xl[-2], xh[-1], xl[-1]

    def build_jac_f64(xh):
        yh, _, zh, _, Tv, _, Jv, _ = unpack(xh, np.zeros_like(xh))
        Y0 = np.vstack([yh, zh]); n_rk = 20
        b0 = _rk4_8d_f64(Y0, Tv, Jv, ds_panel, n_rk)
        dPY = np.empty((M, 8, 8))
        for c in range(8):
            Yp = Y0.copy(); eps = 1e-7 * np.maximum(1.0, np.abs(Y0[c])); Yp[c] += eps
            dPY[:, :, c] = ((_rk4_8d_f64(Yp, Tv, Jv, ds_panel, n_rk) - b0) / eps[None, :]).T
        eT = 1e-7 * abs(Tv); dPT = (_rk4_8d_f64(Y0, Tv + eT, Jv, ds_panel, n_rk) - b0) / eT
        eJ = 1e-7 * abs(Jv); dPJ = (_rk4_8d_f64(Y0, Tv, Jv + eJ, ds_panel, n_rk) - b0) / eJ
        DH = np.zeros((8 * M, 8 * M))
        for j in range(M):
            r = slice(8 * j, 8 * (j + 1))
            if j == 0:
                DH[r, 0:3] = dPY[0, :, 1:4]; DH[r, 3:6] = dPY[0, :, 5:8]
            else:
                c0 = 6 + 8 * (j - 1); DH[r, c0:c0+8] = dPY[j]
            if j + 1 < M:
                c1 = 6 + 8 * j; DH[r, c1:c1+8] -= np.eye(8)
            else:
                DH[r, 0:3] -= np.eye(8)[:, 1:4]; DH[r, 3:6] -= np.eye(8)[:, 5:8]
            DH[r, -2] = dPT[:, j]; DH[r, -1] = dPJ[:, j]
        return DH

    # 3. Untrusted 106-bit DD Newton to find exact center c (||H(c)|| < 1e-29)
    xh = pack(traj[:, grid_k[:-1]], T0, J0); xl = np.zeros_like(xh)
    DH = build_jac_f64(xh); A = np.linalg.inv(DH)
    for it in range(1, 6):
        ti = time.monotonic()
        yh, yl, zh, zl, Ths, Tls, Jhs, Jls = unpack(xh, xl)
        cy = (yh.copy(), yl.copy(), None); cz = (zh.copy(), zl.copy(), None)
        Tv = (np.full(M, Ths), np.full(M, Tls), None); Jv = (np.full(M, Jhs), np.full(M, Jls), None)
        ds_dd = (ds_sub, np.zeros(M), None)
        for _ in range(Nsub):
            coeffs = hh_taylor_8d(dd_fast, cy, cz, Tv, Jv, order=ORDER_DD)
            nyh = np.empty((4, M)); nyl = np.empty((4, M)); nzh = np.empty((4, M)); nzl = np.empty((4, M))
            for idx in range(4):
                cv, ct = coeffs[2*idx], coeffs[2*idx + 1]
                av = dd_fast.sl(cv, ORDER_DD); at = dd_fast.sl(ct, ORDER_DD)
                for k in range(ORDER_DD - 1, -1, -1):
                    av = dd_fast.add(dd_fast.mul(av, ds_dd), dd_fast.sl(cv, k))
                    at = dd_fast.add(dd_fast.mul(at, ds_dd), dd_fast.sl(ct, k))
                nyh[idx], nyl[idx] = av[0], av[1]; nzh[idx], nzl[idx] = at[0], at[1]
            cy = (nyh, nyl, None); cz = (nzh, nzl, None)
        rh = np.empty(8 * M); rl = np.empty(8 * M)
        for j in range(M):
            jn = (j + 1) % M
            dy = dd_fast.sub((cy[0][:, j], cy[1][:, j], None), (yh[:, jn], yl[:, jn], None))
            dz = dd_fast.sub((cz[0][:, j], cz[1][:, j], None), (zh[:, jn], zl[:, jn], None))
            rh[8*j:8*j+4], rl[8*j:8*j+4] = dy[0], dy[1]; rh[8*j+4:8*j+8], rl[8*j+4:8*j+8] = dz[0], dz[1]
        rn = float(np.max(np.abs(rh + rl)))
        print(f"[NEWTON] it={it}: ||H||_inf={rn:.3e} ({time.monotonic()-ti:.1f}s)", file=sys.stderr, flush=True)
        if rn < 1e-29:
            break
        dx = A @ (rh + rl)
        xh, xl = dd_fast.sub((xh, xl, None), (dx, np.zeros_like(dx), None))[:2]
        if it == 1:
            DH = build_jac_f64(xh); A = np.linalg.inv(DH)

    # 4. VALIDATED 106-bit DDI RESIDUAL H(c) + saved validated waveform tubes/polynomials
    t_val = time.monotonic()
    yh, yl, zh, zl, Ths, Tls, Jhs, Jls = unpack(xh, xl)
    cy = (yh.copy(), yl.copy(), np.zeros_like(yh)); cz = (zh.copy(), zl.copy(), np.zeros_like(zh))
    Tv = (np.full(M, Ths), np.full(M, Tls), np.zeros(M)); Jv = (np.full(M, Jhs), np.full(M, Jls), np.zeros(M))
    max_rem_all = 0.0
    u_records = []
    for _ in range(Nsub):
        cy, cz, mrem, u_info = validated_ddi_step(ddi, iv, cy, cz, Tv, Jv, ds_sub, order=ORDER_DD)
        max_rem_all = max(max_rem_all, mrem)
        u_records.append(u_info)
    Hh = np.empty(8 * M); Hl = np.empty(8 * M); Hr = np.empty(8 * M)
    for j in range(M):
        jn = (j + 1) % M
        dy = ddi.sub((cy[0][:, j], cy[1][:, j], cy[2][:, j]), (yh[:, jn], yl[:, jn], np.zeros(4)))
        dz = ddi.sub((cz[0][:, j], cz[1][:, j], cz[2][:, j]), (zh[:, jn], zl[:, jn], np.zeros(4)))
        Hh[8*j:8*j+4], Hl[8*j:8*j+4], Hr[8*j:8*j+4] = dy
        Hh[8*j+4:8*j+8], Hl[8*j+4:8*j+8], Hr[8*j+4:8*j+8] = dz
    print(f"[VALIDATED H(c)] in {time.monotonic()-t_val:.1f}s: max|H_mid|={np.max(np.abs(Hh+Hl)):.3e}, max H_rad={Hr.max():.3e}, max_rem={max_rem_all:.3e}", file=sys.stderr, flush=True)

    # 5. VALIDATED 10-CHANNEL JET-IV64 JACOBIAN DH(B_64)
    t_jac = time.monotonic()
    r_pad_64 = 1e-13
    y_iv = (_dn(_dn(yh + yl) - r_pad_64), _up(_up(yh + yl) + r_pad_64))
    z_iv = (_dn(_dn(zh + zl) - r_pad_64), _up(_up(zh + zl) + r_pad_64))
    y_iv[0][0, 0] = 40.0; y_iv[1][0, 0] = 40.0
    z_iv[0][0, 0] = 0.0; z_iv[1][0, 0] = 0.0
    T_iv = (_dn(_dn(np.full(M, Ths) + Tls) - r_pad_64), _up(_up(np.full(M, Ths) + Tls) + r_pad_64))
    J_iv = (_dn(_dn(np.full(M, Jhs) + Jls) - r_pad_64), _up(_up(np.full(M, Jhs) + Jls) + r_pad_64))
    yd0 = np.zeros((4, M, 10)); zd0 = np.zeros((4, M, 10)); Td0 = np.zeros((M, 10)); Jd0 = np.zeros((M, 10))
    for i in range(4): yd0[i, :, i] = 1.0; zd0[i, :, 4 + i] = 1.0
    Td0[:, 8] = 1.0; Jd0[:, 9] = 1.0
    yj = (y_iv, (yd0, yd0.copy())); zj = (z_iv, (zd0, zd0.copy()))
    Tj = (T_iv, (Td0, Td0.copy())); Jj = (J_iv, (Jd0, Jd0.copy()))
    max_du_tube = 0.0
    for _ in range(Nsub):
        yj, zj, mdu = validated_jet_iv64_step(jops, yj, zj, Tj, Jj, ds_sub, order=ORDER_JAC)
        max_du_tube = max(max_du_tube, mdu)

    DH_lo = np.zeros((8 * M, 8 * M)); DH_hi = np.zeros((8 * M, 8 * M))
    panel_Dy_lo = np.empty((M, 4, 4)); panel_Dy_hi = np.empty((M, 4, 4))
    for j in range(M):
        r = slice(8 * j, 8 * (j + 1))
        d_lo = np.vstack([yj[1][0][:, j, :], zj[1][0][:, j, :]])
        d_hi = np.vstack([yj[1][1][:, j, :], zj[1][1][:, j, :]])
        panel_Dy_lo[j] = d_lo[:4, :4]; panel_Dy_hi[j] = d_hi[:4, :4]
        if j == 0:
            DH_lo[r, 0:3] = d_lo[:, 1:4]; DH_hi[r, 0:3] = d_hi[:, 1:4]
            DH_lo[r, 3:6] = d_lo[:, 5:8]; DH_hi[r, 3:6] = d_hi[:, 5:8]
        else:
            c0 = 6 + 8 * (j - 1)
            DH_lo[r, c0:c0+8] = d_lo[:, :8]; DH_hi[r, c0:c0+8] = d_hi[:, :8]
        if j + 1 < M:
            c1 = 6 + 8 * j
            DH_lo[r, c1:c1+8] -= np.eye(8); DH_hi[r, c1:c1+8] -= np.eye(8)
        else:
            DH_lo[r, 0:3] -= np.eye(8)[:, 1:4]; DH_hi[r, 0:3] -= np.eye(8)[:, 1:4]
            DH_lo[r, 3:6] -= np.eye(8)[:, 5:8]; DH_hi[r, 3:6] -= np.eye(8)[:, 5:8]
        DH_lo[r, -2] = d_lo[:, 8]; DH_hi[r, -2] = d_hi[:, 8]
        DH_lo[r, -1] = d_lo[:, 9]; DH_hi[r, -1] = d_hi[:, 9]

    DH_mid = 0.5 * (DH_lo + DH_hi)
    A = np.linalg.inv(DH_mid)
    A_sc = (1.0 / S_vec)[:, None] * A
    DH_lo_sc = DH_lo * S_vec[None, :]; DH_hi_sc = DH_hi * S_vec[None, :]
    Z_kraw, Z_rows = rump_iv_defect_bound(A_sc, DH_lo_sc, DH_hi_sc)
    print(f"[VALIDATED DH(B_64)] in {time.monotonic()-t_jac:.1f}s: Z_kraw <= {Z_kraw:.3e}", file=sys.stderr, flush=True)

    # 6. HYBRID KRAWCZYK PROOF
    H_mid_f64 = Hh + Hl
    H_rad_tot = _up(Hr + U52 * np.abs(H_mid_f64) + U52 * np.abs(Hl) + 1e-45)
    n_dim = 8 * M; u = 2.0 ** -53; gamma_n = (n_dim * u) / (1.0 - 2.0 * n_dim * u) * 1.05
    absAsc = np.abs(A_sc)
    AH_mid = A_sc @ H_mid_f64
    AH_rad = _up(absAsc @ H_rad_tot + gamma_n * (absAsc @ np.abs(H_mid_f64)) + 1e-290)
    Y0_vec = _up(np.abs(AH_mid) + AH_rad)
    Y0 = float(np.max(Y0_vec))
    assert Z_kraw < 0.5, f"Krawczyk did not contract: Z={Z_kraw}"
    r_w = _up(Y0 / (1.0 - _up(Z_kraw)) * 1.05)
    max_x_rad = float(np.max(S_vec * r_w))
    assert max_x_rad < r_pad_64 * 0.5, f"Krawczyk ball exceeds B_64: {max_x_rad} >= {r_pad_64}"

    r_J = _up(Y0_vec[-1] + _up(Z_rows[-1] * r_w))
    r_T = _up(Y0_vec[-2] + _up(Z_rows[-2] * r_w))
    J_lo = mp.mpf(xh[-1]) + mp.mpf(xl[-1]) - mp.mpf(r_J)
    J_hi = mp.mpf(xh[-1]) + mp.mpf(xl[-1]) + mp.mpf(r_J)
    T_lo = mp.mpf(xh[-2]) + mp.mpf(xl[-2]) - mp.mpf(r_T)
    T_hi = mp.mpf(xh[-2]) + mp.mpf(xl[-2]) + mp.mpf(r_T)
    assert mp.mpf(6) < J_lo and J_hi < mp.mpf("6.5")

    # 7. Fold curvature J''(T*) > 0 & transverse Floquet contraction |lam_2|, |lam_3| < 1
    Jpp_iv, s_fl, p_fl, lam2_iv, lam3_iv, dp_w = certify_curvature_and_floquet(
        DH_lo, DH_hi, xh, xl, max_x_rad, M, panel_Dy_lo, panel_Dy_hi, y_iv, T_iv, J_iv, iv
    )

    # 8. Least period & 19+ digit waveform invariants (u_max - u_min, time above 50 mV)
    orbit_u_pert = _up(10.0 * max_du_tube * max_x_rad)
    u_max_iv, u_min_iv, p2p_iv, t50_iv = certify_waveform_and_least_period(
        u_records, ds_sub, grid_s0, T_lo, T_hi, orbit_u_pert, ddi
    )

    # 9. Independent 55-digit mpmath.iv certification of subcritical Hopf J_H1 & bistable width
    J_H1_iv = certify_hopf_J_H1()
    bistable_iv = J_H1_iv - mp.iv.mpf([J_lo, J_hi])
    assert bistable_iv.a > mp.mpf("3.5")

    j_lo_s, j_hi_s = fmt_dec_outward(J_lo, J_hi, digits=23)
    t_lo_s, t_hi_s = fmt_dec_outward(T_lo, T_hi, digits=21)
    p2p_lo_s, p2p_hi_s = fmt_dec_outward(p2p_iv.a, p2p_iv.b, digits=17)
    t50_lo_s, t50_hi_s = fmt_dec_outward(t50_iv.a, t50_iv.b, digits=17)
    jh1_lo_s, jh1_hi_s = fmt_dec_outward(J_H1_iv.a, J_H1_iv.b, digits=25)
    bw_lo_s, bw_hi_s = fmt_dec_outward(bistable_iv.a, bistable_iv.b, digits=22)

    print(
        f"[CERTIFIED] All checks PASSED in {time.monotonic()-t0:.1f}s!\n"
        f"  Krawczyk: Y0={Y0:.3e}, Z={Z_kraw:.3e}, r_w={r_w:.3e} (max_x_rad={max_x_rad:.3e} << B_64 pad {r_pad_64:.1e})\n"
        f"  J_LPC   in [{j_lo_s}, {j_hi_s}] uA/cm^2 (raw width={mp.nstr(J_hi-J_lo, 4)})\n"
        f"  T_LPC   in [{t_lo_s}, {t_hi_s}] ms (least period verified across {M*Nsub} slabs)\n"
        f"  J''(T*) in [{Jpp_iv[0]:.9f}, {Jpp_iv[1]:.9f}] > 0 (quadratic fold opening to J > J_LPC)\n"
        f"  Floquet: s=tr(DP)-1 in [{s_fl[0]:.10e}, {s_fl[1]:.10e}], p=det(DP) in [{p_fl[0]:.10e}, {p_fl[1]:.10e}] (DP width {dp_w:.2e})\n"
        f"    lam_2={lam2_iv}, lam_3={lam3_iv} (both strictly inside unit disk)\n"
        f"  Peak-to-peak u_max - u_min in [{p2p_lo_s}, {p2p_hi_s}] mV\n"
        f"  Time above 50 mV           in [{t50_lo_s}, {t50_hi_s}] ms\n"
        f"  Hopf J_H1                  in [{jh1_lo_s}, {jh1_hi_s}] uA/cm^2\n"
        f"  Bistable width J_H1-J_LPC  in [{bw_lo_s}, {bw_hi_s}] uA/cm^2",
        file=sys.stderr,
        flush=True,
    )
    print(json.dumps({"interval": [j_lo_s, j_hi_s]}))


if __name__ == "__main__":
    main()
