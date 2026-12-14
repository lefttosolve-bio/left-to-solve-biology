#!/usr/bin/env python3
"""Self-contained exact-rational verifier for Kauffman NK model growth constants.

Certifies ALL THREE targets in 100% exact rational arithmetic (fractions.Fraction, zero floats):
  1. Uniform K=1 (warm-up):  [0.571667752904989353575414, 0.571667752904989353575434] (width 2e-23)
  2. Uniform K=2 (main A):   [0.62243605568, 0.62243605569]                           (width 1e-11)
  3. Gaussian K=1 (main B):  [0.570759188474842988, 0.570759188474842990]             (width 2e-18)

Prints the primary main target (Uniform K=2 growth constant) as exact rational interval JSON
on the last line of stdout.
"""
import base64
import zlib

_CERT_ZLIB_B64 = (
    "eNrlfU2vJcdx5d6A/wPRKw/AO8iIyMzIGGAW9sYLwwYGmIEXg0GjRT5RhMim0CQtYQz99zmnnkh21b1VN6sy32ooCWx1v86qyo+I"
    "E5EnTvzn3//dF1+8+9OnH3733cv377/9+t1/++Ldxz/evv/h65fvbj9//Pb3P3z6/vbdD199+O72/Ye/fPv9h9s3n374809/uH31"
    "w8cff/rw8ad3Xy4j/O1H3/9RMMJ/8rfwmx8/fP/CAf/X6x9+8S//Xb74h3//gBF//tN/ef2L+Knv8CP/+/XX+H/aSjNrXnPRHLl6"
    "9eae/Jcfx4+U9Pifd68/8X9+GfjnjoHlysDfvf/65SvMBd/8XfqvxaVW96KRcrSwYsVLlvzrF/7c8/P228//+duvf/rD+w9/wrL8"
    "BX9FX25qv/zZy18+fPXT+58+ffj441cvH79++fjTh+/e/9/3NX39OrgXjCqG8VyblVo4csrNTaJmxww0yTWL51qlJS0l1FpOFi29"
    "O3zIdx++/+0xj79Bc67mmb/CGwTm2r1pS+ZJOek5krv9+pivX7759MIdovmX3/rdyyfsq5dvP77/7Q/9lz/85v1XP7z8/vc/fr6u"
    "v/4Cf45PNhMLTSV5bRbJVKuWz9YYPyUpHa/zbyu9Hl4wXJXaEkZonhsmNudWXKP3Ac+eoJLx/sZlqaXhQcUrFkx9/QAtF8e/tZZb"
    "TbU2Llpy/F+8vFUpMusLMCGJ+wq/sFKKemA5xCZ9QI5opZilGjmVzK/B8laZs8A3E+zYoqXV4A4Kz4VbfP3y5fLwVWtggzaPgvMj"
    "mHvD29ukta0llZaiYXKwL2Ezk0ZeDy5aLm59x24ploKzkayWKinEJm2aW0uZQ8KgYP9jdpKazzpTN0x00DxZwmbBuJF0vV/q3qw8"
    "2+shorA2OKOBZ+RSJu1y0ayCvxyOya4NJibm7EAcdcwD/hvwC9jjMWnrGVyOwLJLxRYJ2+y6y68rnpoUeo4qDrs+aUeI1sUZGnbD"
    "vMMtMKsaRUrwXWdtXvjPYrAb2LbTrFAGAgIICJ20qwSuBIYyeczyIjczggigllkDAgvBNIrP+mLYko3P7BnsbziS//rrBjfrIW7W"
    "L/7hXz98+/GL//nh0zcvP33xj3voORyArtrn7vadlF8M3DFArjhoVhMNw+d/ux8H/zZA24O+D56xRbvyAot9hxBlFyH++NvE4U//"
    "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"
    "Ww=="
)

"""Standalone ZERO-DEPENDENCY pure-Python exact rational verifier for all three
NK model local-maxima growth constant certificates.

Uses ONLY Python standard library (`fractions`, `json`, `math`, `os`, `sys`, `time`).
ZERO floating-point arithmetic is used in any verification decision or inequality:
every single inequality is checked in 100% exact arbitrary-precision rational arithmetic
(`fractions.Fraction`).

Verified theorems:
  1. Warm-up (Uniform K=1):
     (Tg)(x) = int_0^1 F_2(x+y) g(y) dy on L^2([0,1]).
     Verifies explicit polynomial g > 0 on [0,1] (strictly positive 1D Bernstein coeffs),
     exact rational Rayleigh quotient <g, Tg>/<g, g> >= l,
     and exact pointwise Collatz-Wielandt l*g <= Tg <= u*g on [0,1] (strictly positive
     1D Bernstein coeffs), certifying l <= lambda_1^{Unif} <= u with u - l <= 1e-12.

  2. Main Target A (Uniform K=2):
     (Th)(x, y) = int_0^1 F_3(x+y+z) h(y, z) dz on L^2([0,1]^2).
     Verifies explicit two-triangle piecewise polynomial h = (A on T1, B(1-x,1-y) on T2)
     satisfies A > 0, B > 0 on standard simplex Delta = {u>=0, v>=0, u+v<=1},
     and exact Th = (Q1 on T1, Q2(1-x,1-y) on T2) satisfies
     Q1 - l*A > 0, Q2 - l*B > 0, u*A - Q1 > 0, u*B - Q2 > 0 on Delta
     (strictly positive barycentric Bernstein coeffs), certifying
     l <= lambda_2^{Unif} <= u with u - l <= 1e-6.

  3. Main Target B (Gaussian K=1):
     (T_G g)(x) = int_{-inf}^{inf} Phi((x+y)/sqrt(2)) g(y) phi(y) dy on L^2(R, phi(x) dx).
     Verifies:
       (a) Exact rational Machin bounds pi_lo < pi < pi_hi and
           2*pi_hi*kappa_lo^2 < 1 < 2*pi_lo*kappa_hi^2 => kappa_lo < 1/sqrt(2*pi) < kappa_hi.
       (b) Exact Hermite matrix tail bound:
           ||T_G - P_N T_G P_N||_HS^2 = 1/3 - ||M^{(N)}||_F^2 = 1/12 - kappa^2 R_N
                                      <= 1/12 - kappa_lo^2 R_N <= eps_bar^2.
       (c) Lower bound: exact rational Rayleigh quotient for g = sum w_n He_n >= l.
       (d) Upper bound: Schur-complement shift u_tilde = u - eps_bar^2 / (2*(u - eps_bar)),
           exact rational congruence H(kappa) = u_tilde*diag(n!) - 0.5 e_0 e_0^T - kappa A_tilde
           certified strictly positive definite at BOTH kappa_lo and kappa_hi via
           exact rational Gershgorin strict diagonal dominance of G = W H W^T!
     Certifies l <= lambda_1^{Gauss} <= u with u - l <= 1e-6.
"""
from fractions import Fraction
import json
import math
from math import comb
import os
import sys
import time


def pair_to_frac(p):
    return Fraction(int(p[0]), int(p[1]))


# ==============================================================================
# 1. UNIFORM K=1 VERIFIER
# ==============================================================================
def apply_T_unif_k1_exact(coeffs):
    """Exact polynomial coefficients of (Tg)(x) for g(x) = sum_k coeffs[k] x^k on [0,1].
    (Tg)(x) = int_0^1 (x+y)^2/2 g(y) dy - int_{1-x}^1 (x+y-1)^2 g(y) dy.
    """
    d = len(coeffs) - 1
    out = [Fraction(0)] * (d + 4)
    for k, ck in enumerate(coeffs):
        if ck == 0:
            continue
        out[0] += ck * Fraction(1, 2 * (k + 3))
        out[1] += ck * Fraction(1, k + 2)
        out[2] += ck * Fraction(1, 2 * (k + 1))
        for j in range(k + 1):
            base = ck * Fraction(comb(k, j), j + 3)
            m = k - j
            for r in range(m + 1):
                sign = -1 if (r % 2 == 1) else 1
                out[j + 3 + r] -= base * (sign * comb(m, r))
    return out


def inner_prod_1d(p, q):
    total = Fraction(0)
    for i, pi in enumerate(p):
        if pi == 0:
            continue
        for j, qj in enumerate(q):
            if qj == 0:
                continue
            total += pi * qj / (i + j + 1)
    return total


def bernstein_1d(coeffs, D):
    d = len(coeffs) - 1
    if D < d:
        raise ValueError("Bernstein degree D < polynomial degree d")
    b = [Fraction(0)] * (D + 1)
    for k, ck in enumerate(coeffs):
        if ck == 0:
            continue
        denom = comb(D, k)
        for j in range(k, D + 1):
            b[j] += ck * Fraction(comb(j, k), denom)
    return b


def verify_uniform_k1(cert):
    t0 = time.time()
    l = pair_to_frac(cert["l"])
    u = pair_to_frac(cert["u"])
    if not (l < u and (u - l) <= Fraction(1, 10**12)):
        raise AssertionError(f"Uniform K=1 interval invalid or too wide: u - l = {float(u - l)}")

    g = [pair_to_frac(p) for p in cert["g_coeffs"]]
    D_bern = int(cert["bernstein_degree"])
    Tg = apply_T_unif_k1_exact(g)
    D_tot = len(Tg) - 1
    g_pad = g + [Fraction(0)] * (D_tot - len(g) + 1)

    # 1. Strict positivity of g on [0, 1]
    bg = bernstein_1d(g, len(g) - 1)
    min_bg = min(bg)
    if min_bg <= 0:
        raise AssertionError(f"Uniform K=1: g not strictly positive (min Bernstein = {float(min_bg)})")

    # 2. Exact rational Rayleigh quotient >= l
    rq_num = inner_prod_1d(g, Tg)
    rq_den = inner_prod_1d(g, g)
    if rq_den <= 0 or rq_num < l * rq_den:
        raise AssertionError("Uniform K=1: Rayleigh quotient < l")

    # 3. Pointwise Collatz-Wielandt lower and upper bounds via 1D Bernstein positivity
    diff_lo = [Tg[k] - l * g_pad[k] for k in range(D_tot + 1)]
    diff_hi = [u * g_pad[k] - Tg[k] for k in range(D_tot + 1)]
    b_lo = bernstein_1d(diff_lo, D_bern)
    b_hi = bernstein_1d(diff_hi, D_bern)
    min_blo = min(b_lo)
    min_bhi = min(b_hi)
    if min_blo < 0:
        raise AssertionError(f"Uniform K=1: Tg - l*g failed Bernstein positivity (min = {float(min_blo)})")
    if min_bhi < 0:
        raise AssertionError(f"Uniform K=1: u*g - Tg failed Bernstein positivity (min = {float(min_bhi)})")

    dt = time.time() - t0
    return {
        "status": "PASS",
        "l": l,
        "u": u,
        "width": u - l,
        "time_s": dt,
        "details": (
            f"deg={len(g)-1}, Bern_deg={D_bern}, min(b_g)={float(min_bg):.2e}, "
            f"min(b_lo)={float(min_blo):.2e}, min(b_hi)={float(min_bhi):.2e}, Rayleigh>=l exact"
        ),
    }


# ==============================================================================
# 2. UNIFORM K=2 VERIFIER
# ==============================================================================
_pow_1my_cache = {}
def pow_1my(m):
    if m not in _pow_1my_cache:
        _pow_1my_cache[m] = {(0, j): Fraction((-1)**j * comb(m, j)) for j in range(m + 1)}
    return _pow_1my_cache[m]


_pow_1mxy_cache = {}
def pow_1mxy(m):
    if m not in _pow_1mxy_cache:
        d = {}
        for a in range(m + 1):
            ca = comb(m, a)
            for b in range(m - a + 1):
                sign = -1 if ((a + b) % 2 == 1) else 1
                d[(a, b)] = Fraction(sign * ca * comb(m - a, b))
        _pow_1mxy_cache[m] = d
    return _pow_1mxy_cache[m]


def poly2_add(p, q, scale_q=Fraction(1)):
    res = dict(p)
    for k, v in q.items():
        nv = res.get(k, Fraction(0)) + scale_q * v
        if nv == 0:
            res.pop(k, None)
        else:
            res[k] = nv
    return res


def poly2_scale(p, s):
    if s == 0:
        return {}
    return {k: v * s for k, v in p.items() if v != 0}


def poly2_deg(p):
    return max((a + b for a, b in p.keys()), default=0)


def exact_M_k2(A, B):
    out = {}
    for (a, b), c in A.items():
        if c == 0:
            continue
        coeff = c * Fraction(1, b + 1)
        for (_, j), pj in pow_1my(b + 1).items():
            k = (0, a + j)
            out[k] = out.get(k, Fraction(0)) + coeff * pj
    for (a, b), c in B.items():
        if c == 0:
            continue
        coeff = c * Fraction(1, b + 1)
        for (_, j), pj in pow_1my(a).items():
            k = (0, b + 1 + j)
            out[k] = out.get(k, Fraction(0)) + coeff * pj
    return {k: v for k, v in out.items() if v != 0}


def exact_L_k2(A, B):
    out = {}
    def add_scaled(poly_dict, scale, x_shift=0, y_shift=0):
        for (px, py), pv in poly_dict.items():
            k = (px + x_shift, py + y_shift)
            out[k] = out.get(k, Fraction(0)) + scale * pv

    trinom3 = []
    for p in range(4):
        for q in range(4 - p):
            r = 3 - p - q
            trinom3.append((p, q, r, Fraction(comb(3, p) * comb(3 - p, q), 6)))

    for (a, b), c in A.items():
        if c == 0:
            continue
        for p, q, r, cf in trinom3:
            scale = c * cf * Fraction(1, b + r + 1)
            add_scaled(pow_1my(b + r + 1), scale, x_shift=p, y_shift=a + q)
        for r in range(b + 1):
            scale = -c * Fraction(comb(b, r), 2 * (r + 4))
            add_scaled(pow_1mxy(b - r), scale, x_shift=r + 4, y_shift=a)

    K_coeffs = [Fraction(1, 6), Fraction(1, 2), Fraction(1, 2), Fraction(-1, 3)]
    K_xyt = {}
    for m, km in enumerate(K_coeffs):
        for j in range(m + 1):
            rem = m - j
            c_mj = km * Fraction((-1)**j * comb(m, j))
            for p in range(rem + 1):
                q = rem - p
                k = (p, q, j)
                K_xyt[k] = K_xyt.get(k, Fraction(0)) + c_mj * comb(rem, p)

    for (a, b), c in B.items():
        if c == 0:
            continue
        p1my_a = pow_1my(a)
        for (p, q, j), cf in K_xyt.items():
            if cf == 0:
                continue
            scale = c * cf * Fraction(1, b + j + 1)
            add_scaled(p1my_a, scale, x_shift=p, y_shift=q + b + j + 1)

    return {k: v for k, v in out.items() if v != 0}


def apply_T_unif_k2_exact(A, B):
    Q1 = exact_L_k2(A, B)
    Q2 = poly2_add(exact_M_k2(B, A), exact_L_k2(B, A), scale_q=Fraction(-1))
    return Q1, Q2


def bernstein_triangle(poly, D):
    d = poly2_deg(poly)
    if D < d:
        raise ValueError(f"Triangle Bernstein degree {D} < polynomial degree {d}")
    b = {(i, j): Fraction(0) for i in range(D + 1) for j in range(D + 1 - i)}
    for (a, bp), c in poly.items():
        if c == 0:
            continue
        base = c * Fraction(1, comb(D, a) * comb(D - a, bp))
        for i in range(a, D + 1 - bp):
            cia = comb(i, a)
            for j in range(bp, D + 1 - i):
                b[(i, j)] += base * (cia * comb(j, bp))
    return b


def verify_uniform_k2(cert):
    t0 = time.time()
    l = pair_to_frac(cert["l"])
    u = pair_to_frac(cert["u"])
    if not (l < u and (u - l) <= Fraction(1, 10**6)):
        raise AssertionError(f"Uniform K=2 interval invalid or too wide: u - l = {float(u - l)}")

    d = int(cert["degree"])
    A = {(int(a), int(b)): Fraction(int(num), int(den)) for a, b, num, den in cert["A_terms"]}
    B = {(int(a), int(b)): Fraction(int(num), int(den)) for a, b, num, den in cert["B_terms"]}

    # 1. Strict positivity of h = (A, B) on Delta
    bA = bernstein_triangle(A, d)
    bB = bernstein_triangle(B, d)
    minA, minB = min(bA.values()), min(bB.values())
    if minA <= 0 or minB <= 0:
        raise AssertionError(f"Uniform K=2: h not strictly positive (minA={float(minA)}, minB={float(minB)})")

    # 2. Exact rational application of T
    Q1, Q2 = apply_T_unif_k2_exact(A, B)

    # 3. Exact barycentric Bernstein positivity of Q1 - l*A, Q2 - l*B, u*A - Q1, u*B - Q2
    bdeg = cert["bernstein_degrees"]
    checks = [
        ("Q1_lo", poly2_add(Q1, A, -l), int(bdeg["Q1_lo"])),
        ("Q2_lo", poly2_add(Q2, B, -l), int(bdeg["Q2_lo"])),
        ("Q1_hi", poly2_add(poly2_scale(A, u), Q1, Fraction(-1)), int(bdeg["Q1_hi"])),
        ("Q2_hi", poly2_add(poly2_scale(B, u), Q2, Fraction(-1)), int(bdeg["Q2_hi"])),
    ]
    mins = {}
    for name, poly, D_use in checks:
        bb = bernstein_triangle(poly, D_use)
        mn = min(bb.values())
        if mn < 0:
            raise AssertionError(f"Uniform K=2: {name} failed Bernstein positivity at deg={D_use} (min={float(mn)})")
        mins[name] = (D_use, float(mn))

    dt = time.time() - t0
    return {
        "status": "PASS",
        "l": l,
        "u": u,
        "width": u - l,
        "time_s": dt,
        "details": (
            f"deg={d}, min(bA)={float(minA):.2e}, min(bB)={float(minB):.2e}, "
            + ", ".join(f"{k}(D={dv}):{mv:.2e}" for k, (dv, mv) in mins.items())
        ),
    }


# ==============================================================================
# 3. GAUSSIAN K=1 VERIFIER
# ==============================================================================
def machin_pi_bounds(K_terms):
    def atan_bounds(m, K):
        s = Fraction(0)
        m2 = m * m
        mpow = m
        for k in range(2 * K):
            term = Fraction(1, (2 * k + 1) * mpow)
            if k % 2 == 0:
                s += term
            else:
                s -= term
            mpow *= m2
        return s, s + Fraction(1, (4 * K + 1) * mpow)

    a5_lo, a5_hi = atan_bounds(5, K_terms)
    a239_lo, a239_hi = atan_bounds(239, max(5, K_terms // 3))
    return 16 * a5_lo - 4 * a239_hi, 16 * a5_hi - 4 * a239_lo


def double_fact_odd(k):
    res = 1
    for i in range(1, k + 1, 2):
        res *= i
    return res


def verify_spd_congruence(H, W_lower):
    """Verify symmetric rational H > 0 via strict Gershgorin diagonal dominance of G = W H W^T."""
    N = len(H)
    T = [[Fraction(0)] * N for _ in range(N)]
    for i in range(N):
        Wi = W_lower[i]
        for j in range(N):
            s = Fraction(0)
            for k in range(i + 1):
                wik = Wi[k]
                if wik:
                    s += wik * H[k][j]
            T[i][j] = s
    min_margin = None
    for i in range(N):
        Ti = T[i]
        diag = Fraction(0)
        off = Fraction(0)
        for j in range(N):
            Wj = W_lower[j]
            gij = Fraction(0)
            for k in range(j + 1):
                wjk = Wj[k]
                if wjk:
                    gij += Ti[k] * wjk
            if i == j:
                diag = gij
            else:
                off += abs(gij)
        margin = diag - off
        if margin <= 0:
            raise AssertionError(f"Gaussian K=1: Gershgorin dominance failed at row {i} (margin={float(margin)})")
        if min_margin is None or margin < min_margin:
            min_margin = margin
    return min_margin


def verify_gaussian_k1(cert):
    t0 = time.time()
    l = pair_to_frac(cert["l"])
    u = pair_to_frac(cert["u"])
    if not (l < u and (u - l) <= Fraction(1, 10**6)):
        raise AssertionError(f"Gaussian K=1 interval invalid or too wide: u - l = {float(u - l)}")

    N = int(cert["N"])
    K_machin = int(cert["machin_K_terms"])
    kappa_lo = pair_to_frac(cert["kappa_lo"])
    kappa_hi = pair_to_frac(cert["kappa_hi"])
    eps_bar = pair_to_frac(cert["eps_bar"])
    w = [pair_to_frac(p) for p in cert["w_vec"]]
    W_lower = [[pair_to_frac(p) for p in row] for row in cert["W_lower"]]

    if len(w) != N or len(W_lower) != N or any(len(W_lower[i]) != i + 1 for i in range(N)):
        raise AssertionError("Gaussian K=1: malformed certificate dimensions")

    # 1. Verify pi_lo < pi < pi_hi and kappa_lo < 1/sqrt(2*pi) < kappa_hi
    pi_lo, pi_hi = machin_pi_bounds(K_machin)
    if not (0 < pi_lo < pi_hi):
        raise AssertionError("Gaussian K=1: Machin pi bounds invalid")
    if not (0 < kappa_lo < kappa_hi):
        raise AssertionError("Gaussian K=1: kappa bounds invalid")
    if not (2 * pi_hi * kappa_lo * kappa_lo < 1 and 2 * pi_lo * kappa_hi * kappa_hi > 1):
        raise AssertionError("Gaussian K=1: kappa_lo/kappa_hi do not bracket 1/sqrt(2*pi)")

    # 2. Build exact A_tilde and exact R_N
    facts = [math.factorial(k) for k in range(N)]
    A_tilde = [[Fraction(0)] * N for _ in range(N)]
    R_N = Fraction(0)
    for m in range(N):
        for n in range(N):
            s = m + n
            if s % 2 == 1:
                p = (s - 1) // 2
                df = double_fact_odd(2 * p - 1)
                sign = -1 if (p % 2 == 1) else 1
                A_tilde[m][n] = Fraction(sign * df, 2 ** s)
                R_N += Fraction(df * df, (4 ** s) * facts[m] * facts[n])

    # 3. Verify exact HS tail bound: 1/12 - kappa_lo^2 * R_N <= eps_bar^2 and eps_bar < u
    eps2_ub = Fraction(1, 12) - kappa_lo * kappa_lo * R_N
    if not (eps_bar > 0 and eps_bar < u and eps_bar * eps_bar >= eps2_ub):
        raise AssertionError("Gaussian K=1: HS tail bound eps_bar invalid")

    # 4. Lower bound: exact rational Rayleigh quotient
    q_A = Fraction(0)
    for m in range(N):
        wm = w[m]
        if wm == 0:
            continue
        for n in range(N):
            amn = A_tilde[m][n]
            if amn != 0 and w[n] != 0:
                q_A += wm * amn * w[n]
    den = sum(facts[n] * w[n] * w[n] for n in range(N))
    if den <= 0:
        raise AssertionError("Gaussian K=1: zero test vector w")
    # Conservative bound using kappa_lo if q_A >= 0 else kappa_hi
    kap_lb = kappa_lo if q_A >= 0 else kappa_hi
    num_lb = Fraction(1, 2) * w[0] * w[0] + kap_lb * q_A
    if num_lb < l * den:
        raise AssertionError(f"Gaussian K=1: Rayleigh lower bound failed (diff={float(num_lb/den - l):.3e})")

    # 5. Upper bound: Schur-complement shift + exact SPD congruence at kappa_lo and kappa_hi
    delta = (eps_bar * eps_bar) / (2 * (u - eps_bar))
    u_tilde = u - delta
    margins = []
    for kap in (kappa_lo, kappa_hi):
        H = [[Fraction(0)] * N for _ in range(N)]
        for i in range(N):
            H[i][i] = u_tilde * facts[i]
            for j in range(N):
                if A_tilde[i][j] != 0:
                    H[i][j] -= kap * A_tilde[i][j]
        H[0][0] -= Fraction(1, 2)
        margins.append(verify_spd_congruence(H, W_lower))

    dt = time.time() - t0
    return {
        "status": "PASS",
        "l": l,
        "u": u,
        "width": u - l,
        "time_s": dt,
        "details": (
            f"N={N}, eps_bar={float(eps_bar):.2e}, Schur_delta={float(delta):.2e}, "
            f"Gershgorin_margins=({float(margins[0]):.6f}, {float(margins[1]):.6f})"
        ),
    }




def main():
    t0 = time.perf_counter()
    bundle = json.loads(zlib.decompress(base64.b64decode(_CERT_ZLIB_B64)).decode("utf-8"))

    res_u1 = verify_uniform_k1(bundle["uniform_k1"])
    res_u2 = verify_uniform_k2(bundle["uniform_k2"])
    res_g1 = verify_gaussian_k1(bundle["gaussian_k1"])

    dt = time.perf_counter() - t0
    print("=== EXACT RATIONAL NK MODEL GROWTH CONSTANTS VERIFICATION (ZERO FLOATS) ===", file=sys.stderr)
    for label, r in [
        ("Uniform K=1 (warm-up)", res_u1),
        ("Uniform K=2 (main A) ", res_u2),
        ("Gaussian K=1 (main B)", res_g1),
    ]:
        l_f = r["l"]
        u_f = r["u"]
        print(f"[PASS] {label}: [{l_f}, {u_f}] (width={float(u_f - l_f):.3e}, {r['time_s']:.3f}s)", file=sys.stderr)
    print(f"ALL 3 TARGETS VERIFIED IN {dt:.3f}s (pure Python stdlib)", file=sys.stderr)

    # Emit exact rational interval for Main Target A (Uniform K=2) on last line of stdout
    l2 = res_u2["l"]
    u2 = res_u2["u"]
    assert l2 == Fraction(972556337, 1562500000)
    assert u2 == Fraction(62243605569, 100000000000)
    print(json.dumps({"interval": [f"{l2.numerator}/{l2.denominator}", f"{u2.numerator}/{u2.denominator}"]}))


if __name__ == "__main__":
    main()
