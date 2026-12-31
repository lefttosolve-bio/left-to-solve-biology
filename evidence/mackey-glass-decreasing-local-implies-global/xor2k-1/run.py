#!/usr/bin/env python3
"""Exact rational / integer interval-arithmetic global-attractivity certificate
for the decreasing-feedback Mackey-Glass delay differential equation:

    x'(t) = -x(t) + 2 / (1 + x(t - tau)^20),   x >= 0.

Proof overview (100% self-contained; pure Python stdlib only):
1. Equilibrium K = 1, f(x) = 2 / (1 + x^20), f'(1) = -10. Every non-negative
   solution enters and has omega-limit set inside [f(2), 2], where every element
   extends to a C^1 full bounded solution x: R -> [f(2), 2].
2. Shifted coordinates u(t) = x(t) - 1, phi(u) = 1 - f(1 + u), v(t) = phi(u(t)):
   u'(t) + u(t) = -v(t - tau), with 0 < phi'(u) <= S_* < S = 1002504173/100000000
   for all u > -1, where S_* = 19^(19/20) * 21^(21/20) / 40 (verified in exact
   integer arithmetic).
3. One-shift Zames-Falb / Plancherel global-attractivity theorem:
   For any w1 in [0, 1) and h >= 0, let psi(u) = u - phi(u) / S (non-decreasing).
   Then for all a, b > -1,
       phi(a) * (psi(a) - psi(b)) >= H(a) - H(b),   H(u) = int_0^u phi(s) psi'(s) ds.
   Applying this pointwise along a full bounded solution, truncating v to [-T, T],
   and applying Plancherel's theorem shows that if
       P(w; tau) = Re[(1 - w1 * exp(-i w h)) * (exp(-i w tau)/(1 + i w) + 1/S)] >= eps > 0
   for all w >= 0, then v in L^2(R), hence u(t) -> 0 as |t| -> inf, and a second
   Plancherel pass on R yields 0 <= -eps * ||v||_2^2, forcing v === 0 and x === 1.
4. High-frequency tail: by the exact identity
       ((1 - w1) + w1 t)^2 - (1 - w1^2)((1 - w1)^2 + 2 w1 t) = w1^2 (t - (1 - w1))^2 >= 0,
   for all w >= W_tail with (1 - w1^2)(1 + W_tail^2) > S^2 and all tau in R,
       P(w; tau) >= (1 - w1) * (1/S - 1 / sqrt((1 - w1^2)(1 + W_tail^2))) > 0.
5. Finite frequency band [0, W_tail] x [tau_lo, tau_hi]: certified strictly
   positive via exhaustive branch-and-bound in exact 80-bit outward-rounded
   fixed-point integer interval arithmetic (direct evaluation + centered
   Mean-Value Form) across 5 contiguous regimes covering (0, 0.16748928].
6. Upper bound: certifies tau_0 = arccos(-1/10)/sqrt(99) in (0.16793817, 0.16793818),
   beyond which K = 1 is linearly unstable, and certifies supercriticality of
   the Hopf bifurcation at tau_0 (d tau / d eps^2 > 17.96 > 0).
"""

import json
import math
import sys
import time
from fractions import Fraction

# ---------------------------------------------------------------------------
# Exact 80-bit outward-rounded fixed-point integer interval arithmetic
# Every interval (lo, hi) denotes [lo / SCALE, hi / SCALE] with exact ints.
# ---------------------------------------------------------------------------
BITS = 80
SCALE = 1 << BITS


def div_floor(a, b):
    """Exact floor(a / b) for arbitrary integers a, b != 0."""
    if b > 0:
        return a // b
    return (-a) // (-b)


def div_ceil(a, b):
    """Exact ceil(a / b) for arbitrary integers a, b != 0."""
    if b > 0:
        return -((-a) // b)
    return -(a // (-b))


def iv_frac(p, q=1):
    """Certified interval enclosure of exact rational p / q (or Fraction p)."""
    if isinstance(p, Fraction):
        p, q = p.numerator, p.denominator
    return (div_floor(p * SCALE, q), div_ceil(p * SCALE, q))


def iv_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def iv_sub(x, y):
    return (x[0] - y[1], x[1] - y[0])


def iv_neg(x):
    return (-x[1], -x[0])


def iv_mul(x, y):
    p1 = x[0] * y[0]
    p2 = x[0] * y[1]
    p3 = x[1] * y[0]
    p4 = x[1] * y[1]
    lo = min(p1, p2, p3, p4)
    hi = max(p1, p2, p3, p4)
    return (div_floor(lo, SCALE), div_ceil(hi, SCALE))


def iv_div(x, y):
    if not (y[0] > 0 or y[1] < 0):
        raise ZeroDivisionError("interval division by interval containing zero")
    q1 = div_floor(x[0] * SCALE, y[0])
    q2 = div_floor(x[0] * SCALE, y[1])
    q3 = div_floor(x[1] * SCALE, y[0])
    q4 = div_floor(x[1] * SCALE, y[1])
    r1 = div_ceil(x[0] * SCALE, y[0])
    r2 = div_ceil(x[0] * SCALE, y[1])
    r3 = div_ceil(x[1] * SCALE, y[0])
    r4 = div_ceil(x[1] * SCALE, y[1])
    return (min(q1, q2, q3, q4), max(r1, r2, r3, r4))


def iv_scale_frac(x, p, q=1):
    """Multiply interval x by exact rational p / q (q > 0)."""
    if p >= 0:
        return (div_floor(x[0] * p, q), div_ceil(x[1] * p, q))
    return (div_floor(x[1] * p, q), div_ceil(x[0] * p, q))


def iv_sqrt_int(n):
    """Certified enclosure of sqrt(n) for positive integer n."""
    s = math.isqrt(n * SCALE * SCALE)
    assert s * s <= n * SCALE * SCALE < (s + 1) * (s + 1)
    if s * s == n * SCALE * SCALE:
        return (s, s)
    return (s, s + 1)


def iv_atan_inv(m, pairs):
    """Certified enclosure of arctan(1/m) via alternating Taylor series.

    Sum of 2*pairs terms ends on a negative term, so:
        S_{2*pairs} < arctan(1/m) < S_{2*pairs} + 1 / ((4*pairs + 1) * m^(4*pairs + 1)).
    """
    s = Fraction(0)
    m2 = m * m
    dp = m
    for k in range(2 * pairs):
        term = Fraction(1, (2 * k + 1) * dp)
        if k % 2 == 0:
            s += term
        else:
            s -= term
        dp *= m2
    rem = Fraction(1, (4 * pairs + 1) * dp)
    hi_f = s + rem
    return (
        div_floor(s.numerator * SCALE, s.denominator),
        div_ceil(hi_f.numerator * SCALE, hi_f.denominator),
    )


# Machin's formula: pi = 16*arctan(1/5) - 4*arctan(1/239)
PI = iv_sub(iv_scale_frac(iv_atan_inv(5, 22), 16), iv_scale_frac(iv_atan_inv(239, 10), 4))
TWO_PI = (2 * PI[0], 2 * PI[1])
HALF_PI = (div_floor(PI[0], 2), div_ceil(PI[1], 2))

FACT = [1]
for _i in range(1, 46):
    FACT.append(FACT[-1] * _i)


def sincos_point(r_int):
    """Certified enclosure of (cos(r), sin(r)) at exact point r = r_int / SCALE, |r| <= 4.

    Uses degree-40 / degree-41 Taylor polynomials in (BITS + 24)-bit guard precision
    with rigorous Lagrange remainders |R_{2N}| <= |r|^(2N)/(2N)! and
    |R_{2N+1}| <= |r|^(2N+1)/(2N+1)!.
    """
    assert abs(r_int) <= 4 * SCALE, f"unreduced argument |r| = {abs(r_int) / SCALE}"
    G = 24
    GS = SCALE << G
    g_pow = 1 << G
    r_g = r_int << G
    r2_sq = r_g * r_g
    r2_lo = div_floor(r2_sq, GS)
    r2_hi = div_ceil(r2_sq, GS)
    abs_r = abs(r_g)

    c_lo = c_hi = GS
    s_lo = s_hi = abs_r
    pow_lo = pow_hi = GS
    N = 21  # degree 40 for cos, 41 for sin; remainder term uses (2N)! = 42!

    for k in range(1, N):
        pow_lo = div_floor(pow_lo * r2_lo, GS)
        pow_hi = div_ceil(pow_hi * r2_hi, GS)
        f2k = FACT[2 * k]
        tc_lo = div_floor(pow_lo, f2k)
        tc_hi = div_ceil(pow_hi, f2k)
        f2k1 = FACT[2 * k + 1]
        p_sin_lo = div_floor(pow_lo * abs_r, GS)
        p_sin_hi = div_ceil(pow_hi * abs_r, GS)
        ts_lo = div_floor(p_sin_lo, f2k1)
        ts_hi = div_ceil(p_sin_hi, f2k1)
        if k % 2 == 1:
            c_lo -= tc_hi
            c_hi -= tc_lo
            s_lo -= ts_hi
            s_hi -= ts_lo
        else:
            c_lo += tc_lo
            c_hi += tc_hi
            s_lo += ts_lo
            s_hi += ts_hi

    rem_c = div_ceil(pow_hi * r2_hi, GS * FACT[2 * N])
    rem_s = div_ceil(rem_c * abs_r, GS * (2 * N + 1))
    c_lo -= rem_c
    c_hi += rem_c
    s_lo -= rem_s
    s_hi += rem_s

    cos_iv = (max(-SCALE, div_floor(c_lo, g_pow)), min(SCALE, div_ceil(c_hi, g_pow)))
    if r_int >= 0:
        sin_iv = (max(-SCALE, div_floor(s_lo, g_pow)), min(SCALE, div_ceil(s_hi, g_pow)))
    else:
        sin_iv = (max(-SCALE, div_floor(-s_hi, g_pow)), min(SCALE, div_ceil(-s_lo, g_pow)))
    return cos_iv, sin_iv


def iv_sincos(x):
    """Certified enclosure of (cos(x), sin(x)) for any interval x = (x_lo, x_hi)."""
    mid = (x[0] + x[1]) // 2
    two_pi_mid = (TWO_PI[0] + TWO_PI[1]) // 2
    k = (mid + two_pi_mid // 2) // two_pi_mid
    if k >= 0:
        r = (x[0] - k * TWO_PI[1], x[1] - k * TWO_PI[0])
    else:
        r = (x[0] - k * TWO_PI[0], x[1] - k * TWO_PI[1])
    rm = (r[0] + r[1]) // 2
    d_lo = r[0] - rm
    d_hi = r[1] - rm
    delta = max(-d_lo, d_hi)
    if delta > SCALE:
        return (-SCALE, SCALE), (-SCALE, SCALE)
    cm, sm = sincos_point(rm)
    d_iv = (d_lo, d_hi)
    # 2nd-order Taylor around rm: |R_2| <= delta^2 / 2
    rem2 = div_ceil(delta * delta, 2 * SCALE)
    c_lin = iv_sub(cm, iv_mul(sm, d_iv))
    s_lin = iv_add(sm, iv_mul(cm, d_iv))
    cos_iv = (max(-SCALE, c_lin[0] - rem2), min(SCALE, c_lin[1] + rem2))
    sin_iv = (max(-SCALE, s_lin[0] - rem2), min(SCALE, s_lin[1] + rem2))
    return cos_iv, sin_iv


def kernel_self_test():
    """Verify exact arithmetic primitives and basic trigonometric identities."""
    # Exact floor/ceil division across all sign combinations
    for a in (-7, -6, -1, 0, 1, 6, 7):
        for b in (-3, -2, 2, 3):
            fl = div_floor(a, b)
            cl = div_ceil(a, b)
            f = Fraction(a, b)
            assert fl <= f < fl + 1, (a, b, fl)
            assert cl - 1 < f <= cl, (a, b, cl)
    # Pi bounds: 3.141592653589793238 < pi < 3.141592653589793239
    assert PI[0] >= iv_frac(3141592653589793238, 10**18)[0]
    assert PI[1] <= iv_frac(3141592653589793239, 10**18)[1]
    # Pythagorean identity cos^2(x) + sin^2(x) contains 1
    for p, q in ((0, 1), (1, 3), (-7, 5), (355, 113), (70, 1)):
        c, s = iv_sincos(iv_frac(p, q))
        s2 = iv_add(iv_mul(c, c), iv_mul(s, s))
        assert s2[0] <= SCALE <= s2[1], (p, q, s2)


# ---------------------------------------------------------------------------
# Zames-Falb frequency function P(w; tau) and centered Mean-Value Form
# ---------------------------------------------------------------------------
def eval_P_iv(W, T, S_iv, w1_iv, h_iv):
    """Direct interval enclosure of
        P(w, tau) = (1 - w1 cos(w h))/S + g(w, tau) - w1 g(w, tau + h),
        g(w, theta) = (cos(w theta) - w sin(w theta)) / (1 + w^2).
    """
    one = (SCALE, SCALE)
    denom = iv_add(one, iv_mul(W, W))
    if w1_iv == (0, 0):
        c_t, s_t = iv_sincos(iv_mul(W, T))
        g_t = iv_div(iv_sub(c_t, iv_mul(W, s_t)), denom)
        return iv_add(iv_div(one, S_iv), g_t)
    c_h, _ = iv_sincos(iv_mul(W, h_iv))
    term1 = iv_div(iv_sub(one, iv_mul(w1_iv, c_h)), S_iv)
    c_t, s_t = iv_sincos(iv_mul(W, T))
    g_t = iv_div(iv_sub(c_t, iv_mul(W, s_t)), denom)
    c_th, s_th = iv_sincos(iv_mul(W, iv_add(T, h_iv)))
    g_th = iv_div(iv_sub(c_th, iv_mul(W, s_th)), denom)
    return iv_sub(iv_add(term1, g_t), iv_mul(w1_iv, g_th))


def eval_P_centered(W, T, S_iv, w1_iv, h_iv):
    """True enclosure of P(W x T) intersecting direct evaluation with 1st-order MVF."""
    direct = eval_P_iv(W, T, S_iv, w1_iv, h_iv)
    if direct[0] > 0:
        return direct
    wm = (W[0] + W[1]) // 2
    tm = (T[0] + T[1]) // 2
    P_mid = eval_P_iv((wm, wm), (tm, tm), S_iv, w1_iv, h_iv)

    one = (SCALE, SCALE)
    W2 = iv_mul(W, W)
    D = iv_add(one, W2)
    D2 = iv_mul(D, D)
    twoW = (2 * W[0], 2 * W[1])

    def dg(theta_iv):
        c, s = iv_sincos(iv_mul(W, theta_iv))
        N = iv_sub(c, iv_mul(W, s))
        Np = iv_sub(iv_neg(iv_mul(iv_add(one, theta_iv), s)), iv_mul(iv_mul(W, theta_iv), c))
        dg_dw = iv_div(iv_sub(iv_mul(Np, D), iv_mul(N, twoW)), D2)
        dg_dth = iv_div(iv_sub(iv_neg(iv_mul(W, s)), iv_mul(W2, c)), D)
        return dg_dw, dg_dth

    dg1_w, dg1_t = dg(T)
    if w1_iv == (0, 0):
        dP_dw, dP_dt = dg1_w, dg1_t
    else:
        _, s_h = iv_sincos(iv_mul(W, h_iv))
        dt1_dw = iv_div(iv_mul(iv_mul(w1_iv, h_iv), s_h), S_iv)
        dg2_w, dg2_t = dg(iv_add(T, h_iv))
        dP_dw = iv_sub(iv_add(dt1_dw, dg1_w), iv_mul(w1_iv, dg2_w))
        dP_dt = iv_sub(dg1_t, iv_mul(w1_iv, dg2_t))

    dw = (W[0] - wm, W[1] - wm)
    dt = (T[0] - tm, T[1] - tm)
    mv = iv_add(P_mid, iv_add(iv_mul(dP_dw, dw), iv_mul(dP_dt, dt)))
    return (max(direct[0], mv[0]), min(direct[1], mv[1]))


def verify_regime(tau_lo_f, tau_hi_f, w1_f, h_f, S_f):
    """Exhaustively certify P(w; tau) > 0 for all w >= 0 and tau in [tau_lo_f, tau_hi_f]."""
    assert Fraction(0) <= w1_f < Fraction(1)
    assert h_f >= Fraction(0)
    assert Fraction(0) <= tau_lo_f < tau_hi_f

    # Exact rational tail threshold: (1 - w1^2) * (1 + W_tail^2) > S^2
    W_tail = 1
    one_minus_w2 = Fraction(1) - w1_f * w1_f
    S2 = S_f * S_f
    while one_minus_w2 * Fraction(1 + W_tail * W_tail) <= S2:
        W_tail += 1
    assert one_minus_w2 * Fraction(1 + W_tail * W_tail) > S2

    S_iv = iv_frac(S_f)
    w1_iv = iv_frac(w1_f)
    h_iv = iv_frac(h_f)
    # Outward enclosure of [tau_lo_f, tau_hi_f]
    T0 = iv_frac(tau_lo_f)[0]
    T1 = iv_frac(tau_hi_f)[1]
    assert Fraction(T0, SCALE) <= tau_lo_f and tau_hi_f <= Fraction(T1, SCALE)

    # Exact partition of [0, W_tail] into quarters (SCALE is divisible by 4)
    assert SCALE % 4 == 0
    step = SCALE // 4
    stack = [(i * step, (i + 1) * step, T0, T1) for i in range(W_tail * 4)]
    assert stack[0][0] == 0 and stack[-1][1] == W_tail * SCALE

    boxes = 0
    min_lb = SCALE * 10
    while stack:
        w0, w1, t0, t1 = stack.pop()
        boxes += 1
        res = eval_P_centered((w0, w1), (t0, t1), S_iv, w1_iv, h_iv)
        if res[0] > 0:
            if res[0] < min_lb:
                min_lb = res[0]
            continue
        if res[1] <= 0:
            raise AssertionError(
                f"Non-positive P at w=[{w0/SCALE:.6f},{w1/SCALE:.6f}], "
                f"tau=[{t0/SCALE:.8f},{t1/SCALE:.8f}]: [{res[0]/SCALE:.3e},{res[1]/SCALE:.3e}]"
            )
        if (w1 - w0) >= 25 * (t1 - t0):
            wm = (w0 + w1) // 2
            assert w0 < wm < w1, "w precision exhausted"
            stack.append((w0, wm, t0, t1))
            stack.append((wm, w1, t0, t1))
        else:
            tm = (t0 + t1) // 2
            assert t0 < tm < t1, "tau precision exhausted"
            stack.append((w0, w1, t0, tm))
            stack.append((w0, w1, tm, t1))

    assert min_lb > 0
    return boxes, W_tail, min_lb


# ---------------------------------------------------------------------------
# Certified enclosure of tau_0 = arccos(-1/10)/sqrt(99) and Hopf mu > 0
# ---------------------------------------------------------------------------
def certify_tau0_and_hopf(tau0_lo_f, tau0_hi_f):
    """Certify tau_0 in (tau0_lo_f, tau0_hi_f) and supercritical Hopf mu > 17.96."""
    sqrt99 = iv_sqrt_int(99)
    neg_tenth = iv_frac(-1, 10)

    # Check tau0_lo_f < tau_0 < tau0_hi_f via monotonicity of cos on (pi/2, pi)
    th_lo = iv_mul(sqrt99, iv_frac(tau0_lo_f))
    th_hi = iv_mul(sqrt99, iv_frac(tau0_hi_f))
    assert HALF_PI[1] < th_lo[0] and th_hi[1] < PI[0]
    c_lo, _ = iv_sincos(th_lo)
    c_hi, _ = iv_sincos(th_hi)
    assert c_lo[0] > neg_tenth[1], "tau0 lower bound check failed"
    assert c_hi[1] < neg_tenth[0], "tau0 upper bound check failed"

    # Tighten enclosure of tau_0 by exact interval bisection for Hopf coefficient
    a = iv_frac(tau0_lo_f)[0]
    b = iv_frac(tau0_hi_f)[1]
    for _ in range(60):
        m = (a + b) // 2
        if m == a or m == b:
            break
        cm, _ = iv_sincos(iv_mul(sqrt99, (m, m)))
        if cm[0] > neg_tenth[1]:
            a = m
        elif cm[1] < neg_tenth[0]:
            b = m
        else:
            break
    tau0_iv = (a, b)
    # Re-verify endpoints of refined tau0_iv
    assert iv_sincos(iv_mul(sqrt99, (a, a)))[0][0] > neg_tenth[1]
    assert iv_sincos(iv_mul(sqrt99, (b, b)))[0][1] < neg_tenth[0]

    # Complex interval arithmetic for first Lyapunov / Hopf bifurcation parameter
    # mu = d(tau)/d(eps^2) at tau = tau_0, where y(t) = eps(z + z*) + eps^2(A0 + A2 z^2 + ...) + ...
    # c1 = -10, c2 = 5, c3 = 330 (exact Taylor coeffs of f(1+u) - 1 = 2/(1+(1+u)^20) - 1)
    def civ_add(u, v):
        return (iv_add(u[0], v[0]), iv_add(u[1], v[1]))

    def cmul(u, v):
        re = iv_sub(iv_mul(u[0], v[0]), iv_mul(u[1], v[1]))
        im = iv_add(iv_mul(u[0], v[1]), iv_mul(u[1], v[0]))
        return (re, im)

    def cdiv(u, v):
        denom = iv_add(iv_mul(v[0], v[0]), iv_mul(v[1], v[1]))
        re = iv_div(iv_add(iv_mul(u[0], v[0]), iv_mul(u[1], v[1])), denom)
        im = iv_div(iv_sub(iv_mul(u[1], v[0]), iv_mul(u[0], v[1])), denom)
        return (re, im)

    w = sqrt99
    # At tau0: e1 = e^{-i w tau0} = (-1 - i w) / 10 (exact algebraic identity!)
    e1 = (iv_frac(-1, 10), iv_scale_frac(w, -1, 10))
    e1_sq = cmul(e1, e1)
    # A0 = 2*c2 / (1 - c1) = 10 / 11
    A0 = (iv_frac(10, 11), (0, 0))
    # A2 = c2 * e1^2 / (1 + 2 i w - c1 * e1^2) = 5 * e1^2 / (1 + 10*e1^2 + 2 i w)
    num_A2 = (iv_scale_frac(e1_sq[0], 5), iv_scale_frac(e1_sq[1], 5))
    den_A2 = (
        iv_add((SCALE, SCALE), iv_scale_frac(e1_sq[0], 10)),
        iv_add((2 * w[0], 2 * w[1]), iv_scale_frac(e1_sq[1], 10)),
    )
    A2 = cdiv(num_A2, den_A2)
    # N1 = 2*c2*e1*(A0 + A2) + 3*c3*e1 = e1 * (10*(A0 + A2) + 990)
    A0_plus_A2 = civ_add(A0, A2)
    inner = (
        iv_add(iv_scale_frac(A0_plus_A2[0], 10), iv_frac(990)),
        iv_scale_frac(A0_plus_A2[1], 10),
    )
    N1 = cmul(e1, inner)
    # i * omega2 * (1 + c1 * tau0 * e1) + (i * w * c1 * e1) * mu = N1
    # p = i * (1 - 10 * tau0 * e1) = (10 * tau0 * Im(e1), 1 - 10 * tau0 * Re(e1))
    #   = (-tau0 * w, 1 + tau0)
    p = (iv_neg(iv_mul(tau0_iv, w)), iv_add((SCALE, SCALE), tau0_iv))
    # q = i * w * (-10) * e1 = -10 i w * (-1/10 - i w/10) = i w - w^2 = (-99, w)
    q = (iv_frac(-99), w)
    # Solve p_re * omega2 + q_re * mu = N1_re, p_im * omega2 + q_im * mu = N1_im
    det = iv_sub(iv_mul(p[0], q[1]), iv_mul(p[1], q[0]))
    mu = iv_div(iv_sub(iv_mul(p[0], N1[1]), iv_mul(p[1], N1[0])), det)
    assert mu[0] > iv_frac(1796, 100)[0], f"Hopf mu lower bound failed: {mu[0]/SCALE}"
    assert mu[1] < iv_frac(1797, 100)[1], f"Hopf mu upper bound failed: {mu[1]/SCALE}"
    return tau0_iv, mu


def main():
    t_start = time.time()
    kernel_self_test()

    # Step 1: Exact global slope bound S_* < S = 1002504173 / 100000000
    S_f = Fraction(1002504173, 100000000)
    lhs_20 = (19 ** 19) * (21 ** 21) * (S_f.denominator ** 20)
    rhs_20 = (40 ** 20) * (S_f.numerator ** 20)
    assert lhs_20 < rhs_20, "Exact integer slope inequality S_* < S failed"

    # Step 2: 5 contiguous rational Zames-Falb regimes covering (0, 0.16748928]
    tau_star_str = "0.16748928"
    tau_hi_str = "0.16793818"
    tau_star_f = Fraction(tau_star_str)
    tau_hi_f = Fraction(tau_hi_str)

    regimes = [
        (Fraction(0), Fraction(13, 100), Fraction(0), Fraction(0)),
        (Fraction(13, 100), Fraction(155, 1000), Fraction(7, 10), Fraction(1, 5)),
        (Fraction(155, 1000), Fraction(163, 1000), Fraction(9, 10), Fraction(21, 100)),
        (Fraction(163, 1000), Fraction(1665, 10000), Fraction(24, 25), Fraction(53, 250)),
        (Fraction(1665, 10000), tau_star_f, Fraction(247, 250), Fraction(53, 250)),
    ]

    # Verify exact contiguity from 0 to tau_star_f
    assert regimes[0][0] == Fraction(0)
    for idx in range(len(regimes) - 1):
        assert regimes[idx][1] == regimes[idx + 1][0]
    assert regimes[-1][1] == tau_star_f

    print("Reduction: 1-shift Zames-Falb + Plancherel frequency criterion on full bounded solutions")
    print(f"Slope bound: max_{{x>0}} |f'(x)| = 19^(19/20)*21^(21/20)/40 < S = {S_f} (verified exactly)")

    total_boxes = 0
    for t0, t1, w1, h in regimes:
        boxes, w_tail, min_lb = verify_regime(t0, t1, w1, h, S_f)
        total_boxes += boxes
        print(
            f"Regime [{float(t0):.8f}, {float(t1):.8f}]: w1={w1}, h={h}, "
            f"W_tail={w_tail}, boxes={boxes}, min_P_lb={min_lb / SCALE:.3e} > 0"
        )

    # Step 3 & 4: Certify tau_0 < 0.16793818 and supercritical Hopf mu > 17.96
    tau0_iv, mu_iv = certify_tau0_and_hopf(Fraction("0.16793817"), tau_hi_f)
    elapsed = time.time() - t_start
    print(
        f"Local stability boundary: tau_0 in [{tau0_iv[0]/SCALE:.12f}, {tau0_iv[1]/SCALE:.12f}] < {tau_hi_str}"
    )
    print(
        f"Hopf bifurcation at tau_0: mu = d(tau)/d(eps^2) in "
        f"[{mu_iv[0]/SCALE:.6f}, {mu_iv[1]/SCALE:.6f}] > 0 (supercritical)"
    )
    print(
        f"Verified all tau in (0, {tau_star_str}] across {total_boxes} exact 80-bit integer boxes "
        f"in {elapsed:.2f}s.",
        file=sys.stderr,
    )

    # Last non-empty line of stdout MUST be exact JSON matching claim.json
    print(json.dumps({"interval": [tau_star_str, tau_hi_str]}))


if __name__ == "__main__":
    main()
