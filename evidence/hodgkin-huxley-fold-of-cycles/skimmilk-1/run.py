#!/usr/bin/env python3
"""Self-contained computer-assisted proof of the nondegenerate fold (saddle-node)
of periodic orbits in the 1952 space-clamped Hodgkin-Huxley equations at E_l = 10.613 mV.

Certifies an exact rational interval [J_lo, J_hi] subset (6.0, 6.5) containing J_LPC ~= 6.260321274514
such that at J = J_LPC the space-clamped Hodgkin-Huxley ODE
    u' = J - 120 m^3 h (u - 115) - 36 n^4 (u + 12) - 0.3 (u - 10.613),
    m' = alpha_m(u)(1 - m) - beta_m(u) m,
    h' = alpha_h(u)(1 - h) - beta_h(u) h,
    n' = alpha_n(u)(1 - n) - beta_n(u) n
possesses a minimal-period periodic orbit gamma* (period T* ~= 19.895240712522 ms) undergoing a
nondegenerate fold (limit point of cycles):
  (i)   Poincare first-return map P(m, h, n; J) on the transverse section Sigma = {u = 20 mV, u' > 0}
        has a unique fold solution z* = (m*, h*, n*, J*, v_0*, v_2*) of F(z) = 0 inside the
        Krawczyk box B (and inside K(z_0, B) subset int(B)), where F(z) = (P(x, J) - x, (DP(x, J) - I_3) v)
        with v = (v_0, 1, v_2)^T != 0 and J_LPC = J* in [J_lo, J_hi];
  (ii)  Floquet multiplier lambda_1 = 1 is strictly simple and the remaining two multipliers satisfy
        |lambda_2|, |lambda_3| <= rho_max < 1 (in fact rho_max << 10^-2), proving transverse stability;
  (iii) Transversality in J: b = w*^T (dP/dJ)(x*, J*) > 0 (where w*^T DP = w*^T, w*^T v* = 1);
  (iv)  Nonzero quadratic normal-form coefficient: a = (1/2) w*^T D^2P(x*, J*)[v*, v*] < 0.
By the Lyapunov-Schmidt / saddle-node bifurcation theorem for C^2 maps, since b > 0, a < 0, and
|lambda_2|, |lambda_3| < 1, locally (near gamma* and for J sufficiently close to J_LPC) there are no
periodic orbits for J < J_LPC, and for J > J_LPC there exist exactly two branches of periodic orbits,
one asymptotically stable and one unstable (saddle).

Proof architecture:
1. Exact linear rescaling U = u / 100 (exact conjugacy; section u = 20 becomes U = 1/5) balances
   the Jacobian norm by ~80x without altering the Poincare map P(m, h, n; J), period T, or multipliers.
2. Analytic treatment of removable singularities in alpha_m(u) = psi((25 - u)/10) and
   alpha_n(u) = 0.1 psi((10 - u)/10), where psi(z) = z / (exp(z) - 1) = 1 / g(z) with entire
   g(z) = sum_{m>=0} z^m / (m+1)! > 0. For |z| <= 0.65, g^{(r)}(z_0)/r! is evaluated by truncated
   series with explicit rigorous tail bound; for |z| > 0.65, z / (exp(z) - 1) is used directly.
3. Center C^1 evaluation F(z_0): exact rational z_0 in Q^6 (20 decimal digits); BOTH the state
   trajectory (order 18) and the exact point variational flow V_pt(h) (order 14) are advanced in
   30-digit outward-rounded mpmath.iv arithmetic, while the state-variation defect |V_true(h) - V_pt(h)|
   and Lagrange remainders are bounded via direct forward M-matrix Picard checks in a 4x4 QR-Lohner
   frame, with crossing time refined by 1D interval Newton on U(T_- + s) = 1/5.
4. Box C^2 evaluation DF(B): center trajectory (y_hat, J_0) advanced in 30-digit mpmath.iv (order 14)
   with linear J-forcing bJ_h * J_r, paired with Zgliczynski C^2 4x4 QR-Lohner propagation (order 8) of
   y, M, w_J, H_k = D^2_x Phi[e_k, vhat], H_J = d_J D_x Phi[vhat] across the entire Krawczyk box B,
   certifying minimal-period topology continuously on [0, T_-] and rigorous crossing-window hulls on [T_-, T_+].
5. Krawczyk existence/uniqueness theorem K(z_0, B) subset int(B) + simple multiplier 1 + transverse
   stability + left eigenvector w* + transversality b > 0 + quadratic coefficient a < 0, all verified
   in 30-digit outward-rounded mpmath.iv.

Rounding model & trust assumption:
- High-precision trajectory centers, point variational flow V_pt, crossing-time Newton refinement,
  Krawczyk inclusion/contraction, and all nondegeneracy assertions use 30-digit outward-rounded
  mpmath.iv arithmetic.
- Local Taylor remainder bounds, rough Picard enclosures, and QR-Lohner matrix/vector radii use
  midpoint-radius binary64 arithmetic WITHOUT hardware directed rounding, inflating every primitive
  operation by relative cushion U_EPS = 1e-14 (~90x IEEE-754 unit roundoff u = 2^-53 ~= 1.11e-16)
  plus absolute cushion U_ABS = 1e-300 (and 4*U_EPS for 4x4 matrix products/sums). This layer is
  sound under the explicit assumption that IEEE-754 binary64 arithmetic, Python's math.exp, and
  NumPy's 4x4 matrix products and sums incur relative error strictly below U_EPS (which holds by
  ~2 orders of magnitude on standard glibc, macOS, and musl libm / IEEE-754 platforms).
"""

from fractions import Fraction
import json
import math
import sys
import time
import mpmath as mp
from mpmath import iv
import numpy as np

mp.mp.dps = 30
iv.dps = 30

# Conservative binary64 midpoint-radius interval cushion (IEEE-754 u ~= 1.11e-16 << U_EPS = 1e-14, ~90x margin)
U_EPS = 1e-14
U1 = 1.0 + U_EPS
U_ABS = 1e-300

# Exact rational scaled HH 1952 constants in mpmath.iv (u = 100 * U)
E_NA_IV = iv.mpf(115) / iv.mpf(100)
E_K_IV = iv.mpf(-12) / iv.mpf(100)
G_L_IV = iv.mpf(3) / iv.mpf(10)
E_L_IV = iv.mpf(10613) / iv.mpf(100000)
C_1_18_IV = iv.mpf(-50) / iv.mpf(9)
C_1_20_IV = iv.mpf(-5)
C_1_80_IV = iv.mpf(-5) / iv.mpf(4)
C_AH_IV = iv.mpf(7) / iv.mpf(100)
C_BN_IV = iv.mpf(1) / iv.mpf(8)
C_01_IV = iv.mpf(1) / iv.mpf(10)
C_001_IV = iv.mpf(1) / iv.mpf(100)
U_SEC_IV = iv.mpf(1) / iv.mpf(5)

# Matching conservative binary64 midpoint-radius constants
E_NA_MR = (1.15, 1e-15)
E_K_MR = (-0.12, 1e-15)
G_L_MR = (0.3, 1e-15)
E_L_MR = (0.10613, 1e-15)
C_1_18_MR = (-50.0 / 9.0, 1e-14)
C_1_20_MR = (-5.0, 0.0)
C_1_80_MR = (-1.25, 0.0)
C_AH_MR = (0.07, 1e-15)
C_BN_MR = (0.125, 0.0)
C_01_MR = (0.1, 1e-15)
C_001_MR = (0.01, 1e-15)
U_SEC_MR = (0.2, 1e-15)


def verify_exact_hh_constants():
    """Verify exact rational scaling equivalence between raw 1952 HH constants and scaled U = u/100."""
    assert Fraction(10613, 1000) / 100 == Fraction(10613, 100000)
    assert Fraction(115, 100) == Fraction(23, 20)
    assert Fraction(-12, 100) == Fraction(-3, 25)
    assert Fraction(-100, 18) == Fraction(-50, 9)
    assert Fraction(-100, 20) == Fraction(-5, 1)
    assert Fraction(-100, 80) == Fraction(-5, 4)
    assert Fraction(20, 100) == Fraction(1, 5)
    for mr, frac in [
        (E_NA_MR, Fraction(115, 100)),
        (E_K_MR, Fraction(-12, 100)),
        (G_L_MR, Fraction(3, 10)),
        (E_L_MR, Fraction(10613, 100000)),
        (C_1_18_MR, Fraction(-50, 9)),
        (C_AH_MR, Fraction(7, 100)),
        (C_01_MR, Fraction(1, 10)),
        (C_001_MR, Fraction(1, 100)),
        (U_SEC_MR, Fraction(1, 5)),
    ]:
        assert Fraction(mr[0]) - Fraction(mr[1]) <= frac <= Fraction(mr[0]) + Fraction(mr[1])


# ---------- Conservative binary64 midpoint-radius primitives ----------
def m_add(a, b):
    m = a[0] + b[0]
    return m, U1 * (a[1] + b[1]) + U_EPS * abs(m) + U_ABS


def m_sub(a, b):
    m = a[0] - b[0]
    return m, U1 * (a[1] + b[1]) + U_EPS * abs(m) + U_ABS


def m_scale(a, c):
    m = a[0] * c
    return m, U1 * (a[1] * abs(c)) + U_EPS * abs(m) + U_ABS


def m_mul(a, b):
    m1, r1 = a
    m2, r2 = b
    m = m1 * m2
    return m, U1 * (abs(m1) * r2 + abs(m2) * r1 + r1 * r2) + U_EPS * abs(m) + U_ABS


def m_inv(a):
    m, r = a
    lo = m - r
    hi = m + r
    if lo <= 0.0 <= hi:
        raise AssertionError(f"Division by interval containing zero: [{lo}, {hi}]")
    if lo > 0.0:
        inv_lo = (1.0 / hi) * (1.0 - U_EPS)
        inv_hi = (1.0 / lo) * (1.0 + U_EPS)
    else:
        inv_lo = (1.0 / hi) * (1.0 + U_EPS)
        inv_hi = (1.0 / lo) * (1.0 - U_EPS)
    im = 0.5 * (inv_lo + inv_hi)
    ir = 0.5 * (inv_hi - inv_lo) + U_EPS * abs(im) + U_ABS
    return im, ir


def m_exp(a):
    m, r = a
    lo = m - r
    hi = m + r
    elo = math.exp(lo) * (1.0 - U_EPS)
    ehi = math.exp(hi) * (1.0 + U_EPS)
    em = 0.5 * (elo + ehi)
    er = 0.5 * (ehi - elo) + U_EPS * abs(em) + U_ABS
    return em, er


def tp_mul_k(a, b, k):
    s0 = 0.0
    sr = 0.0
    for j in range(k + 1):
        m1, r1 = a[j]
        m2, r2 = b[k - j]
        pm = m1 * m2
        pr = U1 * (abs(m1) * r2 + abs(m2) * r1 + r1 * r2) + U_EPS * abs(pm) + U_ABS
        s0 += pm
        sr = U1 * (sr + pr) + U_EPS * abs(s0) + U_ABS
    return s0, sr


def tp_mul(a, b):
    n = len(a)
    return [tp_mul_k(a, b, k) for k in range(n)]


def tp_add(a, b):
    return [m_add(x, y) for x, y in zip(a, b)]


def tp_sub(a, b):
    return [m_sub(x, y) for x, y in zip(a, b)]


def tp_scale(a, c):
    return [m_scale(x, c) for x in a]


def tp_div(num, den):
    n = len(num)
    inv0 = m_inv(den[0])
    out = [(0.0, 0.0)] * n
    out[0] = m_mul(num[0], inv0)
    for k in range(1, n):
        s = num[k]
        for j in range(1, k + 1):
            s = m_sub(s, m_mul(den[j], out[k - j]))
        out[k] = m_mul(s, inv0)
    return out


def mat_mr_mul(am, ar, bm, br):
    k = am.shape[1]
    m = am @ bm
    r = U1 * (np.abs(am) @ br + ar @ np.abs(bm) + ar @ br) + float(k) * U_EPS * (np.abs(am) @ np.abs(bm)) + U_ABS
    return m, r


def vec_mr_mat(am, ar, vm, vr):
    k = am.shape[1]
    m = am @ vm
    r = U1 * (np.abs(am) @ vr + ar @ np.abs(vm) + ar @ vr) + float(k) * U_EPS * (np.abs(am) @ np.abs(vm)) + U_ABS
    return m, r


def vec_mr_add(am, ar, bm, br):
    m = am + bm
    r = U1 * (ar + br) + U_EPS * np.abs(m) + U_ABS
    return m, r


def vec_mr_sub(am, ar, bm, br):
    m = am - bm
    r = U1 * (ar + br) + U_EPS * np.abs(m) + U_ABS
    return m, r


def vec_mr_scale_scalar(vm, vr, s_mr):
    sm, sr = s_mr
    m = vm * sm
    r = U1 * (np.abs(vm) * sr + vr * abs(sm) + vr * sr) + U_EPS * np.abs(m) + U_ABS
    return m, r


# ---------- 30-digit outward-rounded mpmath.iv center C0/C1 Taylor series ----------
def precomp_g_derivs_iv(z0_iv, ord_max, n_terms=30):
    z_abs = float(max(abs(z0_iv.a), abs(z0_iv.b)))
    assert z_abs <= 0.75
    zpow = [iv.mpf(1)]
    for j in range(1, n_terms + 1):
        zpow.append(zpow[-1] * z0_iv / iv.mpf(j))
    fact_np1 = math.factorial(n_terms + 1)
    base_tail = (z_abs ** (n_terms + 1)) / fact_np1 / (1.0 - z_abs / (n_terms + 2))
    cs = []
    fact_r = iv.mpf(1)
    for r in range(ord_max + 1):
        if r > 0:
            fact_r *= iv.mpf(r)
        s = iv.mpf(0)
        for j in range(n_terms + 1):
            s += zpow[j] / iv.mpf(r + j + 1)
        tail_r = base_tail / (r + n_terms + 2) * (1.0 + 1e-12)
        cs.append((s + iv.mpf([-tail_r, tail_r])) / fact_r)
    return cs


def hh_taylor_center_iv(y0_mp, J_iv, order_y, order_j=-1):
    """Exact 30-digit outward-rounded mpmath.iv Taylor series of scaled HH 1952 at point y0_mp.
    If order_j >= 0, also returns the 4x4 Jacobian Taylor series J_ser[0..order_j]."""
    z = iv.mpf(0)
    U = [z] * (order_y + 1)
    M = [z] * (order_y + 1)
    H = [z] * (order_y + 1)
    N = [z] * (order_y + 1)
    U[0] = iv.mpf(y0_mp[0])
    M[0] = iv.mpf(y0_mp[1])
    H[0] = iv.mpf(y0_mp[2])
    N[0] = iv.mpf(y0_mp[3])

    z1_0 = iv.mpf(5) / iv.mpf(2) - 10 * U[0]
    z3_0 = iv.mpf(1) - 10 * U[0]
    use_g1 = float(max(abs(z1_0.a), abs(z1_0.b))) <= 0.65
    use_g3 = float(max(abs(z3_0.a), abs(z3_0.b))) <= 0.65

    extra = 1 if order_j >= 0 else 0
    g1_c = precomp_g_derivs_iv(z1_0, order_y + extra) if use_g1 else None
    g3_c = precomp_g_derivs_iv(z3_0, order_y + extra) if use_g3 else None
    w1_pow = [[z] * (order_y + 1) for _ in range(order_y + 1)] if use_g1 else None
    w3_pow = [[z] * (order_y + 1) for _ in range(order_y + 1)] if use_g3 else None
    if use_g1:
        w1_pow[0][0] = iv.mpf(1)
    if use_g3:
        w3_pow[0][0] = iv.mpf(1)

    e_bm = [z] * (order_y + 1); e_bm[0] = 4 * iv.exp(C_1_18_IV * U[0])
    e_ah = [z] * (order_y + 1); e_ah[0] = C_AH_IV * iv.exp(C_1_20_IV * U[0])
    e_bn = [z] * (order_y + 1); e_bn[0] = C_BN_IV * iv.exp(C_1_80_IV * U[0])
    e_bh = [z] * (order_y + 1); e_bh[0] = iv.exp(3 - 10 * U[0])
    bh = [z] * (order_y + 1); inv_1_ebh0 = 1 / (1 + e_bh[0]); bh[0] = inv_1_ebh0

    e_am = [z] * (order_y + 1); e_an = [z] * (order_y + 1)
    g1 = [z] * (order_y + 1); g3 = [z] * (order_y + 1)
    am = [z] * (order_y + 1); an = [z] * (order_y + 1)

    if use_g1:
        g1[0] = g1_c[0]; inv_g1_0 = 1 / g1[0]; am[0] = inv_g1_0
    else:
        e_am[0] = iv.exp(z1_0); inv_d1_0 = 1 / (e_am[0] - 1); am[0] = z1_0 * inv_d1_0

    if use_g3:
        g3[0] = g3_c[0]; inv_g3_0 = 1 / g3[0]; an[0] = C_01_IV * inv_g3_0
    else:
        e_an[0] = iv.exp(z3_0); inv_d3_0 = 1 / (e_an[0] - 1); an[0] = C_01_IV * z3_0 * inv_d3_0

    m2 = [z] * (order_y + 1); m3 = [z] * (order_y + 1); m3h = [z] * (order_y + 1)
    n2 = [z] * (order_y + 1); n4 = [z] * (order_y + 1)
    J100 = C_001_IV * J_iv
    U_ENa_0 = U[0] - E_NA_IV
    U_EK_0 = U[0] - E_K_IV
    U_EL_0 = U[0] - E_L_IV

    def tmul(a, b, k):
        s = z
        for j in range(k + 1):
            s += a[j] * b[k - j]
        return s

    for k in range(order_y):
        if k > 0:
            s_bm = s_ah = s_bn = s_bh = s_am = s_an = z
            for j in range(1, k + 1):
                ju = j * U[j]
                s_bm += ju * e_bm[k - j]; s_ah += ju * e_ah[k - j]
                s_bn += ju * e_bn[k - j]; s_bh += ju * e_bh[k - j]
                if not use_g1: s_am += ju * e_am[k - j]
                if not use_g3: s_an += ju * e_an[k - j]
            inv_k = iv.mpf(1) / iv.mpf(k)
            e_bm[k] = C_1_18_IV * s_bm * inv_k
            e_ah[k] = C_1_20_IV * s_ah * inv_k
            e_bn[k] = C_1_80_IV * s_bn * inv_k
            e_bh[k] = -10 * s_bh * inv_k

            s = z
            for j in range(1, k + 1): s -= e_bh[j] * bh[k - j]
            bh[k] = s * inv_1_ebh0

            if not use_g1:
                e_am[k] = -10 * s_am * inv_k
                s = -10 * U[k]
                for j in range(1, k + 1): s -= e_am[j] * am[k - j]
                am[k] = s * inv_d1_0
            else:
                w1_pow[1][k] = -10 * U[k]
                for r in range(2, k + 1):
                    s = z
                    for j in range(1, k - r + 2): s += w1_pow[1][j] * w1_pow[r - 1][k - j]
                    w1_pow[r][k] = s
                gk = z
                for r in range(1, k + 1): gk += g1_c[r] * w1_pow[r][k]
                g1[k] = gk
                s = z
                for j in range(1, k + 1): s -= g1[j] * am[k - j]
                am[k] = s * inv_g1_0

            if not use_g3:
                e_an[k] = -10 * s_an * inv_k
                s = -U[k]
                for j in range(1, k + 1): s -= e_an[j] * an[k - j]
                an[k] = s * inv_d3_0
            else:
                w3_pow[1][k] = -10 * U[k]
                for r in range(2, k + 1):
                    s = z
                    for j in range(1, k - r + 2): s += w3_pow[1][j] * w3_pow[r - 1][k - j]
                    w3_pow[r][k] = s
                gk = z
                for r in range(1, k + 1): gk += g3_c[r] * w3_pow[r][k]
                g3[k] = gk
                s = z
                for j in range(1, k + 1): s -= g3[j] * an[k - j]
                an[k] = s * inv_g3_0

        m2[k] = tmul(M, M, k); m3[k] = tmul(m2, M, k); m3h[k] = tmul(m3, H, k)
        n2[k] = tmul(N, N, k); n4[k] = tmul(n2, n2, k)

        t_na = m3h[k] * U_ENa_0; t_k = n4[k] * U_EK_0
        for j in range(1, k + 1):
            t_na += m3h[k - j] * U[j]; t_k += n4[k - j] * U[j]
        t_l = G_L_IV * (U_EL_0 if k == 0 else U[k])
        rhs_u = (J100 if k == 0 else z) - 120 * t_na - 36 * t_k - t_l
        rhs_m = am[k] - tmul(am, M, k) - tmul(e_bm, M, k)
        rhs_h = e_ah[k] - tmul(e_ah, H, k) - tmul(bh, H, k)
        rhs_n = an[k] - tmul(an, N, k) - tmul(e_bn, N, k)

        inv_kp1 = iv.mpf(1) / iv.mpf(k + 1)
        U[k + 1] = rhs_u * inv_kp1; M[k + 1] = rhs_m * inv_kp1
        H[k + 1] = rhs_h * inv_kp1; N[k + 1] = rhs_n * inv_kp1

    if order_j < 0:
        return (U, M, H, N)

    L = order_j + 1
    def tmul_all(a, b):
        return [tmul(a, b, k) for k in range(L)]

    def tdiv_all(num, den):
        inv0 = 1 / den[0]
        out = [z] * L; out[0] = num[0] * inv0
        for k in range(1, L):
            s = num[k]
            for j in range(1, k + 1): s -= den[j] * out[k - j]
            out[k] = s * inv0
        return out

    def psi_d1(p_ser, use_g, e_ser, g_c, w_pow, sf):
        psi_s = [x / sf for x in p_ser[:L]] if sf != 1 else p_ser[:L]
        if not use_g:
            es = e_ser[:L]; ds = es[:]; ds[0] = ds[0] - 1
            num = [-x for x in tmul_all(es, psi_s)]; num[0] = num[0] + 1
            psi1 = tdiv_all(num, ds)
            return [-10 * sf * x for x in psi1]
        else:
            gp = [z] * L; gp[0] = g_c[1]
            for k in range(1, L):
                s = z
                for r in range(1, k + 1): s += (r + 1) * g_c[r + 1] * w_pow[r][k]
                gp[k] = s
            psi1 = [-x for x in tmul_all(tmul_all(psi_s, psi_s), gp)]
            return [-10 * sf * x for x in psi1]

    dam = psi_d1(am, use_g1, e_am, g1_c, w1_pow, iv.mpf(1))
    dan = psi_d1(an, use_g3, e_an, g3_c, w3_pow, C_01_IV)
    dbm = [C_1_18_IV * x for x in e_bm[:L]]
    dah = [C_1_20_IV * x for x in e_ah[:L]]
    dbn = [C_1_80_IV * x for x in e_bn[:L]]
    one_m_bh = [-x for x in bh[:L]]; one_m_bh[0] = one_m_bh[0] + 1
    dbh = [10 * x for x in tmul_all(bh[:L], one_m_bh)]

    one_m_M = [-x for x in M[:L]]; one_m_M[0] = one_m_M[0] + 1
    one_m_H = [-x for x in H[:L]]; one_m_H[0] = one_m_H[0] + 1
    one_m_N = [-x for x in N[:L]]; one_m_N[0] = one_m_N[0] + 1
    U_ENa = U[:L]; U_ENa[0] = U_ENa_0
    U_EK = U[:L]; U_EK[0] = U_EK_0
    m2h = tmul_all(m2[:L], H[:L]); n3p = tmul_all(n2[:L], N[:L])

    J_ser = [[[z] * 4 for _ in range(4)] for _ in range(L)]
    j00 = [-(120 * m3h[k] + 36 * n4[k]) for k in range(L)]; j00[0] = j00[0] - G_L_IV
    j01 = [-360 * x for x in tmul_all(m2h, U_ENa)]
    j02 = [-120 * x for x in tmul_all(m3[:L], U_ENa)]
    j03 = [-144 * x for x in tmul_all(n3p, U_EK)]
    j10 = [a - b for a, b in zip(tmul_all(dam, one_m_M), tmul_all(dbm, M[:L]))]
    j11 = [-(am[k] + e_bm[k]) for k in range(L)]
    j20 = [a - b for a, b in zip(tmul_all(dah, one_m_H), tmul_all(dbh, H[:L]))]
    j22 = [-(e_ah[k] + bh[k]) for k in range(L)]
    j30 = [a - b for a, b in zip(tmul_all(dan, one_m_N), tmul_all(dbn, N[:L]))]
    j33 = [-(an[k] + e_bn[k]) for k in range(L)]
    for k in range(L):
        J_ser[k][0][0] = j00[k]; J_ser[k][0][1] = j01[k]; J_ser[k][0][2] = j02[k]; J_ser[k][0][3] = j03[k]
        J_ser[k][1][0] = j10[k]; J_ser[k][1][1] = j11[k]
        J_ser[k][2][0] = j20[k]; J_ser[k][2][2] = j22[k]
        J_ser[k][3][0] = j30[k]; J_ser[k][3][3] = j33[k]
    return (U, M, H, N), J_ser


def eval_V_pt_iv(J_ser, h_iv, q):
    """Compute degree-q variational Taylor polynomial V_pt_iv(h_iv) in 30-digit mpmath.iv
    using sparsity of HH Jacobian (rows 1,2,3 have only 2 nonzero entries each)."""
    z = iv.mpf(0)
    V = [[[z] * 4 for _ in range(4)] for _ in range(q + 1)]
    for i in range(4):
        V[0][i][i] = iv.mpf(1)
    for n in range(q):
        inv_np1 = iv.mpf(1) / iv.mpf(n + 1)
        for c in range(4):
            s0 = s1 = s2 = s3 = z
            for k in range(n + 1):
                Jk = J_ser[k]
                Vn = V[n - k]
                v0 = Vn[0][c]
                s0 += Jk[0][0] * v0 + Jk[0][1] * Vn[1][c] + Jk[0][2] * Vn[2][c] + Jk[0][3] * Vn[3][c]
                s1 += Jk[1][0] * v0 + Jk[1][1] * Vn[1][c]
                s2 += Jk[2][0] * v0 + Jk[2][2] * Vn[2][c]
                s3 += Jk[3][0] * v0 + Jk[3][3] * Vn[3][c]
            V[n + 1][0][c] = s0 * inv_np1
            V[n + 1][1][c] = s1 * inv_np1
            V[n + 1][2][c] = s2 * inv_np1
            V[n + 1][3][c] = s3 * inv_np1
    # Horner evaluate at h_iv
    out = [[V[q][i][j] for j in range(4)] for i in range(4)]
    for k in range(q - 1, -1, -1):
        Vk = V[k]
        for i in range(4):
            for j in range(4):
                out[i][j] = out[i][j] * h_iv + Vk[i][j]
    return out, V


# ---------- Conservative binary64 midpoint-radius C0/C1/C2 Taylor series ----------
def precomp_g_derivs_mr(z0_mr, ord_max, n_terms=22):
    z_abs = abs(z0_mr[0]) + z0_mr[1]
    assert z_abs <= 0.75
    zpow = [(1.0, 0.0)]
    for j in range(1, n_terms + 1):
        zpow.append(m_scale(m_mul(zpow[-1], z0_mr), 1.0 / j))
    fact_np1 = math.factorial(n_terms + 1)
    base_tail = (z_abs ** (n_terms + 1)) / fact_np1 / (1.0 - z_abs / (n_terms + 2))
    cs = []
    fact_r = 1.0
    for r in range(ord_max + 1):
        if r > 0:
            fact_r *= r
        s = (0.0, 0.0)
        for j in range(n_terms + 1):
            s = m_add(s, m_scale(zpow[j], 1.0 / (r + j + 1)))
        tail_r = base_tail / (r + n_terms + 2) * (1.0 + 1e-12)
        cs.append(m_scale((s[0], s[1] + tail_r), 1.0 / fact_r))
    return cs


def hh_taylor_series_mr(ym, yr, J_mr, order_y, need_derivs=0):
    z = (0.0, 0.0)
    U = [z] * (order_y + 1); M = [z] * (order_y + 1); H = [z] * (order_y + 1); N = [z] * (order_y + 1)
    U[0] = (ym[0], yr[0]); M[0] = (ym[1], yr[1]); H[0] = (ym[2], yr[2]); N[0] = (ym[3], yr[3])

    z1_0 = m_sub((2.5, 0.0), m_scale(U[0], 10.0))
    z3_0 = m_sub((1.0, 0.0), m_scale(U[0], 10.0))
    use_g1 = (abs(z1_0[0]) + z1_0[1]) <= 0.65
    use_g3 = (abs(z3_0[0]) + z3_0[1]) <= 0.65

    extra = 2 if need_derivs >= 2 else (1 if need_derivs >= 1 else 0)
    g1_c = precomp_g_derivs_mr(z1_0, order_y + extra) if use_g1 else None
    g3_c = precomp_g_derivs_mr(z3_0, order_y + extra) if use_g3 else None
    w1_pow = [[z] * (order_y + 1) for _ in range(order_y + 1)] if use_g1 else None
    w3_pow = [[z] * (order_y + 1) for _ in range(order_y + 1)] if use_g3 else None
    if use_g1: w1_pow[0][0] = (1.0, 0.0)
    if use_g3: w3_pow[0][0] = (1.0, 0.0)

    e_bm = [z] * (order_y + 1); e_bm[0] = m_scale(m_exp(m_mul(C_1_18_MR, U[0])), 4.0)
    e_ah = [z] * (order_y + 1); e_ah[0] = m_mul(C_AH_MR, m_exp(m_mul(C_1_20_MR, U[0])))
    e_bn = [z] * (order_y + 1); e_bn[0] = m_mul(C_BN_MR, m_exp(m_mul(C_1_80_MR, U[0])))
    e_bh = [z] * (order_y + 1); e_bh[0] = m_exp(m_sub((3.0, 0.0), m_scale(U[0], 10.0)))
    bh = [z] * (order_y + 1); inv_1_ebh0 = m_inv(m_add((1.0, 0.0), e_bh[0])); bh[0] = inv_1_ebh0

    e_am = [z] * (order_y + 1); e_an = [z] * (order_y + 1)
    g1 = [z] * (order_y + 1); g3 = [z] * (order_y + 1)
    am = [z] * (order_y + 1); an = [z] * (order_y + 1)

    if use_g1:
        g1[0] = g1_c[0]; inv_g1_0 = m_inv(g1[0]); am[0] = inv_g1_0
    else:
        e_am[0] = m_exp(z1_0); inv_d1_0 = m_inv(m_sub(e_am[0], (1.0, 0.0))); am[0] = m_mul(z1_0, inv_d1_0)

    if use_g3:
        g3[0] = g3_c[0]; inv_g3_0 = m_inv(g3[0]); an[0] = m_mul(C_01_MR, inv_g3_0)
    else:
        e_an[0] = m_exp(z3_0); inv_d3_0 = m_inv(m_sub(e_an[0], (1.0, 0.0))); an[0] = m_mul(C_01_MR, m_mul(z3_0, inv_d3_0))

    m2 = [z] * (order_y + 1); m3 = [z] * (order_y + 1); m3h = [z] * (order_y + 1)
    n2 = [z] * (order_y + 1); n4 = [z] * (order_y + 1)

    J100 = m_mul(C_001_MR, J_mr)
    U_minus_ENa_0 = m_sub(U[0], E_NA_MR)
    U_minus_EK_0 = m_sub(U[0], E_K_MR)
    U_minus_EL_0 = m_sub(U[0], E_L_MR)

    for k in range(order_y):
        if k > 0:
            s_bm = s_ah = s_bn = s_bh = s_am = s_an = z
            for j in range(1, k + 1):
                ju = m_scale(U[j], float(j))
                s_bm = m_add(s_bm, m_mul(ju, e_bm[k - j]))
                s_ah = m_add(s_ah, m_mul(ju, e_ah[k - j]))
                s_bn = m_add(s_bn, m_mul(ju, e_bn[k - j]))
                s_bh = m_add(s_bh, m_mul(ju, e_bh[k - j]))
                if not use_g1: s_am = m_add(s_am, m_mul(ju, e_am[k - j]))
                if not use_g3: s_an = m_add(s_an, m_mul(ju, e_an[k - j]))
            inv_k = 1.0 / k
            e_bm[k] = m_scale(m_mul(C_1_18_MR, s_bm), inv_k)
            e_ah[k] = m_scale(m_mul(C_1_20_MR, s_ah), inv_k)
            e_bn[k] = m_scale(m_mul(C_1_80_MR, s_bn), inv_k)
            e_bh[k] = m_scale(s_bh, -10.0 * inv_k)
            s = z
            for j in range(1, k + 1): s = m_sub(s, m_mul(e_bh[j], bh[k - j]))
            bh[k] = m_mul(s, inv_1_ebh0)
            if not use_g1:
                e_am[k] = m_scale(s_am, -10.0 * inv_k)
                s = m_scale(U[k], -10.0)
                for j in range(1, k + 1): s = m_sub(s, m_mul(e_am[j], am[k - j]))
                am[k] = m_mul(s, inv_d1_0)
            else:
                w1_pow[1][k] = m_scale(U[k], -10.0)
                for r in range(2, k + 1):
                    s = z
                    for j in range(1, k - r + 2): s = m_add(s, m_mul(w1_pow[1][j], w1_pow[r - 1][k - j]))
                    w1_pow[r][k] = s
                gk = z
                for r in range(1, k + 1): gk = m_add(gk, m_mul(g1_c[r], w1_pow[r][k]))
                g1[k] = gk
                s = z
                for j in range(1, k + 1): s = m_sub(s, m_mul(g1[j], am[k - j]))
                am[k] = m_mul(s, inv_g1_0)
            if not use_g3:
                e_an[k] = m_scale(s_an, -10.0 * inv_k)
                s = m_scale(U[k], -1.0)
                for j in range(1, k + 1): s = m_sub(s, m_mul(e_an[j], an[k - j]))
                an[k] = m_mul(s, inv_d3_0)
            else:
                w3_pow[1][k] = m_scale(U[k], -10.0)
                for r in range(2, k + 1):
                    s = z
                    for j in range(1, k - r + 2): s = m_add(s, m_mul(w3_pow[1][j], w3_pow[r - 1][k - j]))
                    w3_pow[r][k] = s
                gk = z
                for r in range(1, k + 1): gk = m_add(gk, m_mul(g3_c[r], w3_pow[r][k]))
                g3[k] = gk
                s = z
                for j in range(1, k + 1): s = m_sub(s, m_mul(g3[j], an[k - j]))
                an[k] = m_mul(s, inv_g3_0)

        m2[k] = tp_mul_k(M, M, k); m3[k] = tp_mul_k(m2, M, k); m3h[k] = tp_mul_k(m3, H, k)
        n2[k] = tp_mul_k(N, N, k); n4[k] = tp_mul_k(n2, n2, k)

        t_na = m_mul(m3h[k], U_minus_ENa_0); t_k = m_mul(n4[k], U_minus_EK_0)
        for j in range(1, k + 1):
            t_na = m_add(t_na, m_mul(m3h[k - j], U[j]))
            t_k = m_add(t_k, m_mul(n4[k - j], U[j]))
        t_l = m_mul(G_L_MR, U_minus_EL_0 if k == 0 else U[k])
        rhs_u = m_sub(m_sub(m_sub(J100 if k == 0 else z, m_scale(t_na, 120.0)), m_scale(t_k, 36.0)), t_l)
        rhs_m = m_sub(m_sub(am[k], tp_mul_k(am, M, k)), tp_mul_k(e_bm, M, k))
        rhs_h = m_sub(m_sub(e_ah[k], tp_mul_k(e_ah, H, k)), tp_mul_k(bh, H, k))
        rhs_n = m_sub(m_sub(an[k], tp_mul_k(an, N, k)), tp_mul_k(e_bn, N, k))

        inv_kp1 = 1.0 / (k + 1)
        U[k + 1] = m_scale(rhs_u, inv_kp1); M[k + 1] = m_scale(rhs_m, inv_kp1)
        H[k + 1] = m_scale(rhs_h, inv_kp1); N[k + 1] = m_scale(rhs_n, inv_kp1)

    c = (U, M, H, N)
    if need_derivs == 0:
        return c, None, None

    L = order_y
    Up, Mp, Hp, Np = U[:L], M[:L], H[:L], N[:L]
    m2p, m3p, m3hp, n2p, n4p = m2[:L], m3[:L], m3h[:L], n2[:L], n4[:L]
    amp, anp = am[:L], an[:L]
    ebmp, eahp, ebnp, bhp = e_bm[:L], e_ah[:L], e_bn[:L], bh[:L]

    def psi_derivs(p_ser, use_g, e_ser, g_c, w_pow, scale_factor):
        psi_s = tp_scale(p_ser, 1.0 / scale_factor) if scale_factor != 1.0 else p_ser
        if not use_g:
            es = e_ser[:L]; ds = es[:]; ds[0] = m_sub(ds[0], (1.0, 0.0))
            one_minus_ep = tp_scale(tp_mul(es, psi_s), -1.0)
            one_minus_ep[0] = m_add((1.0, 0.0), one_minus_ep[0])
            psi1 = tp_div(one_minus_ep, ds)
            d1 = tp_scale(psi1, -10.0 * scale_factor)
            if need_derivs < 2:
                return d1, None
            psi2 = tp_div(tp_scale(tp_mul(es, tp_add(psi_s, tp_scale(psi1, 2.0))), -1.0), ds)
            d2 = tp_scale(psi2, 100.0 * scale_factor)
            return d1, d2
        else:
            gp = [z] * L; gp[0] = g_c[1]
            for k in range(1, L):
                s = z
                for r in range(1, k + 1): s = m_add(s, m_mul(m_scale(g_c[r + 1], float(r + 1)), w_pow[r][k]))
                gp[k] = s
            psi_sq = tp_mul(psi_s, psi_s)
            psi1 = tp_scale(tp_mul(psi_sq, gp), -1.0)
            d1 = tp_scale(psi1, -10.0 * scale_factor)
            if need_derivs < 2:
                return d1, None
            gpp = [z] * L; gpp[0] = m_scale(g_c[2], 2.0)
            for k in range(1, L):
                s = z
                for r in range(1, k + 1): s = m_add(s, m_mul(m_scale(g_c[r + 2], float((r + 2) * (r + 1))), w_pow[r][k]))
                gpp[k] = s
            psi2 = tp_sub(tp_scale(tp_mul(tp_mul(psi_sq, psi_s), tp_mul(gp, gp)), 2.0), tp_mul(psi_sq, gpp))
            d2 = tp_scale(psi2, 100.0 * scale_factor)
            return d1, d2

    dam, d2am = psi_derivs(amp, use_g1, e_am, g1_c, w1_pow, 1.0)
    dan, d2an = psi_derivs(anp, use_g3, e_an, g3_c, w3_pow, 0.1)

    dbm = [m_mul(C_1_18_MR, x) for x in ebmp]
    dah = [m_mul(C_1_20_MR, x) for x in eahp]
    dbn = [m_mul(C_1_80_MR, x) for x in ebnp]
    one_m_bh = tp_scale(bhp, -1.0); one_m_bh[0] = m_add((1.0, 0.0), one_m_bh[0])
    dbh = tp_scale(tp_mul(bhp, one_m_bh), 10.0)

    one_m_M = tp_scale(Mp, -1.0); one_m_M[0] = m_add((1.0, 0.0), one_m_M[0])
    one_m_H = tp_scale(Hp, -1.0); one_m_H[0] = m_add((1.0, 0.0), one_m_H[0])
    one_m_N = tp_scale(Np, -1.0); one_m_N[0] = m_add((1.0, 0.0), one_m_N[0])

    U_ENa = Up[:]; U_ENa[0] = U_minus_ENa_0
    U_EK = Up[:]; U_EK[0] = U_minus_EK_0
    m2h = tp_mul(m2p, Hp); n3p = tp_mul(n2p, Np)

    jm = np.zeros((L, 4, 4)); jr = np.zeros((L, 4, 4))
    def put_j(ri, ci, ser):
        for k in range(L):
            jm[k, ri, ci] = ser[k][0]; jr[k, ri, ci] = ser[k][1]

    j00 = tp_scale(tp_add(tp_scale(m3hp, 120.0), tp_scale(n4p, 36.0)), -1.0)
    j00[0] = m_sub(j00[0], G_L_MR)
    put_j(0, 0, j00)
    put_j(0, 1, tp_scale(tp_mul(m2h, U_ENa), -360.0))
    put_j(0, 2, tp_scale(tp_mul(m3p, U_ENa), -120.0))
    put_j(0, 3, tp_scale(tp_mul(n3p, U_EK), -144.0))
    put_j(1, 0, tp_sub(tp_mul(dam, one_m_M), tp_mul(dbm, Mp)))
    put_j(1, 1, tp_scale(tp_add(amp, ebmp), -1.0))
    put_j(2, 0, tp_sub(tp_mul(dah, one_m_H), tp_mul(dbh, Hp)))
    put_j(2, 2, tp_scale(tp_add(eahp, bhp), -1.0))
    put_j(3, 0, tp_sub(tp_mul(dan, one_m_N), tp_mul(dbn, Np)))
    put_j(3, 3, tp_scale(tp_add(anp, ebnp), -1.0))

    if need_derivs < 2:
        return c, (jm, jr), None

    d2bm = [m_mul(C_1_18_MR, x) for x in dbm]
    d2ah = [m_mul(C_1_20_MR, x) for x in dah]
    d2bn = [m_mul(C_1_80_MR, x) for x in dbn]
    one_m_2bh = tp_scale(bhp, -2.0); one_m_2bh[0] = m_add((1.0, 0.0), one_m_2bh[0])
    d2bh = tp_scale(tp_mul(dbh, one_m_2bh), 10.0)

    d2s = (
        tp_scale(m2h, -360.0),
        tp_scale(m3p, -120.0),
        tp_scale(n3p, -144.0),
        tp_scale(tp_mul(tp_mul(Mp, Hp), U_ENa), -720.0),
        tp_scale(tp_mul(m2p, U_ENa), -360.0),
        tp_scale(tp_mul(n2p, U_EK), -432.0),
        tp_sub(tp_mul(d2am, one_m_M), tp_mul(d2bm, Mp)),
        tp_scale(tp_add(dam, dbm), -1.0),
        tp_sub(tp_mul(d2ah, one_m_H), tp_mul(d2bh, Hp)),
        tp_scale(tp_add(dah, dbh), -1.0),
        tp_sub(tp_mul(d2an, one_m_N), tp_mul(d2bn, Np)),
        tp_scale(tp_add(dan, dbn), -1.0),
    )
    return c, (jm, jr), d2s


def eval_d2f_taylor_O2(d2s, al_m, al_r, bet_m, bet_r, length):
    al = [[(al_m[k][c], al_r[k][c]) for k in range(length)] for c in range(4)]
    be = [[(bet_m[k][c], bet_r[k][c]) for k in range(length)] for c in range(4)]

    p00 = tp_mul(al[0], be[0])
    p01 = tp_add(tp_mul(al[0], be[1]), tp_mul(al[1], be[0]))
    p02 = tp_add(tp_mul(al[0], be[2]), tp_mul(al[2], be[0]))
    p03 = tp_add(tp_mul(al[0], be[3]), tp_mul(al[3], be[0]))
    p11 = tp_mul(al[1], be[1])
    p12 = tp_add(tp_mul(al[1], be[2]), tp_mul(al[2], be[1]))
    p33 = tp_mul(al[3], be[3])

    h0_01, h0_02, h0_03, h0_11, h0_12, h0_33, h1_00, h1_01, h2_00, h2_02, h3_00, h3_03 = d2s

    g0 = tp_add(
        tp_add(tp_mul(h0_01[:length], p01), tp_mul(h0_02[:length], p02)),
        tp_add(
            tp_add(tp_mul(h0_03[:length], p03), tp_mul(h0_11[:length], p11)),
            tp_add(tp_mul(h0_12[:length], p12), tp_mul(h0_33[:length], p33)),
        ),
    )
    g1 = tp_add(tp_mul(h1_00[:length], p00), tp_mul(h1_01[:length], p01))
    g2 = tp_add(tp_mul(h2_00[:length], p00), tp_mul(h2_02[:length], p02))
    g3 = tp_add(tp_mul(h3_00[:length], p00), tp_mul(h3_03[:length], p03))

    gm = [np.array([g0[k][0], g1[k][0], g2[k][0], g3[k][0]]) for k in range(length)]
    gr = [np.array([g0[k][1], g1[k][1], g2[k][1], g3[k][1]]) for k in range(length)]
    return gm, gr


def dDf_bound_from_d2s0(d2s0, w_step):
    """Rigorous upper bound on |Df(y) - Df(yhat)|_{ij} <= sum_l sup_{B} |d^2 f_i / (dy_j dy_l)| w_step[l]."""
    vals = [abs(x[0]) + x[1] for x in d2s0]
    h0_01, h0_02, h0_03, h0_11, h0_12, h0_33, h1_00, h1_01, h2_00, h2_02, h3_00, h3_03 = vals
    dJ = np.zeros((4, 4))
    w0, w1, w2, w3 = w_step
    # comp 0 symmetric nonzero (j,l): (0,1),(0,2),(0,3),(1,1),(1,2),(3,3)
    dJ[0, 0] = h0_01 * w1 + h0_02 * w2 + h0_03 * w3
    dJ[0, 1] = h0_01 * w0 + h0_11 * w1 + h0_12 * w2
    dJ[0, 2] = h0_02 * w0 + h0_12 * w1
    dJ[0, 3] = h0_03 * w0 + h0_33 * w3
    # comp 1: (0,0),(0,1)
    dJ[1, 0] = h1_00 * w0 + h1_01 * w1
    dJ[1, 1] = h1_01 * w0
    # comp 2: (0,0),(0,2)
    dJ[2, 0] = h2_00 * w0 + h2_02 * w2
    dJ[2, 2] = h2_02 * w0
    # comp 3: (0,0),(0,3)
    dJ[3, 0] = h3_00 * w0 + h3_03 * w3
    dJ[3, 3] = h3_03 * w0
    return dJ * (1.0 + 1e-12)


def solve_local_c1(ym, yr, bm, br, J_mr, h, q=9, compute_y_series=True):
    """Compute local step variational matrix A_h = D_y Phi_h(Y) and J-forcing bJ_h = d_J Phi_h(Y)
    with zero-trust direct forward Picard inclusion verification."""
    _, (jm_b, jr_b), _ = hh_taylor_series_mr(bm, br, J_mr, q + 2, need_derivs=1)

    j0_abs = (np.abs(jm_b[0]) + jr_b[0]) * (1.0 + 1e-12)
    mat = np.eye(4) - h * j0_abs
    if np.linalg.det(mat) <= 0.0:
        raise AssertionError("Non-M-matrix in variational Picard")
    inv_mat = np.linalg.inv(mat)
    if np.min(inv_mat) < -1e-12 or float(np.max(np.sum(np.abs(inv_mat), axis=1))) > 20.0:
        raise AssertionError("Picard step too large")
    inv_mat = np.maximum(inv_mat, 0.0)

    # Add strict positive slack (1e-8) on all 16 entries so sparse zeros of j0_abs have positive margin!
    v_rough_r = (inv_mat @ (h * j0_abs + 1e-8)) * 1.02 + 1e-14
    pic_v_rhs = (h * (j0_abs @ (np.eye(4) + v_rough_r))) * (1.0 + 1e-11) + 1e-290
    if not np.all(pic_v_rhs <= v_rough_r):
        raise AssertionError("Direct variational Picard inclusion failed")

    bvm = [np.zeros((4, 4)) for _ in range(q + 2)]
    bvr = [np.zeros((4, 4)) for _ in range(q + 2)]
    bvm[0] = np.eye(4); bvr[0] = v_rough_r
    for n in range(q + 1):
        sm = np.zeros((4, 4)); sr = np.zeros((4, 4))
        for k in range(n + 1):
            pm, pr = mat_mr_mul(jm_b[k], jr_b[k], bvm[n - k], bvr[n - k])
            sm = sm + pm
            sr = U1 * (sr + pr) + U_EPS * np.abs(sm) + U_ABS
        sc = 1.0 / (n + 1)
        bvm[n + 1] = sm * sc
        bvr[n + 1] = U1 * (sr * sc) + U_EPS * np.abs(bvm[n + 1]) + U_ABS

    rem_A = (np.abs(bvm[q + 1]) + bvr[q + 1]) * (h ** (q + 1)) * 1.01

    if not compute_y_series:
        return None, None, rem_A, (jm_b, jr_b, bvm, bvr, inv_mat, j0_abs, v_rough_r)

    _, (jm_y, jr_y), _ = hh_taylor_series_mr(ym, yr, J_mr, q + 1, need_derivs=1)
    eJ = np.array([0.01, 0.0, 0.0, 0.0])
    eJ_hi = np.array([0.01 * (1.0 + 1e-12), 0.0, 0.0, 0.0])
    xi_rough_r = (inv_mat @ (h * eJ_hi + 1e-9)) * 1.02 + 1e-14
    pic_xi_rhs = (h * (j0_abs @ xi_rough_r + eJ_hi)) * (1.0 + 1e-11) + 1e-290
    if not np.all(pic_xi_rhs <= xi_rough_r):
        raise AssertionError("Direct J-forcing Picard inclusion failed")

    vm = [np.zeros((4, 4)) for _ in range(q + 1)]
    vr = [np.zeros((4, 4)) for _ in range(q + 1)]
    vm[0] = np.eye(4)
    for n in range(q):
        sm = np.zeros((4, 4)); sr = np.zeros((4, 4))
        for k in range(n + 1):
            pm, pr = mat_mr_mul(jm_y[k], jr_y[k], vm[n - k], vr[n - k])
            sm = sm + pm
            sr = U1 * (sr + pr) + U_EPS * np.abs(sm) + U_ABS
        sc = 1.0 / (n + 1)
        vm[n + 1] = sm * sc
        vr[n + 1] = U1 * (sr * sc) + U_EPS * np.abs(vm[n + 1]) + U_ABS

    Am = vm[q].copy(); Ar = vr[q].copy()
    for k in range(q - 1, -1, -1):
        Am = Am * h + vm[k]
        Ar = U1 * (Ar * h + vr[k]) + U_EPS * np.abs(Am) + U_ABS
    Ar = U1 * (Ar + rem_A) + U_ABS

    xm = [np.zeros(4) for _ in range(q + 1)]
    xr = [np.zeros(4) for _ in range(q + 1)]
    xm[1] = eJ.copy(); xr[1] = np.array([1e-14, 0.0, 0.0, 0.0])
    for n in range(1, q):
        sm = np.zeros(4); sr = np.zeros(4)
        for k in range(n + 1):
            pm, pr = vec_mr_mat(jm_y[k], jr_y[k], xm[n - k], xr[n - k])
            sm = sm + pm
            sr = U1 * (sr + pr) + U_EPS * np.abs(sm) + U_ABS
        sc = 1.0 / (n + 1)
        xm[n + 1] = sm * sc
        xr[n + 1] = U1 * (sr * sc) + U_EPS * np.abs(xm[n + 1]) + U_ABS

    bxm = [np.zeros(4) for _ in range(q + 2)]
    bxr = [np.zeros(4) for _ in range(q + 2)]
    bxr[0] = xi_rough_r
    for n in range(q + 1):
        sm = eJ.copy() if n == 0 else np.zeros(4)
        sr = np.array([1e-14, 0.0, 0.0, 0.0]) if n == 0 else np.zeros(4)
        for k in range(n + 1):
            pm, pr = vec_mr_mat(jm_b[k], jr_b[k], bxm[n - k], bxr[n - k])
            sm = sm + pm
            sr = U1 * (sr + pr) + U_EPS * np.abs(sm) + U_ABS
        sc = 1.0 / (n + 1)
        bxm[n + 1] = sm * sc
        bxr[n + 1] = U1 * (sr * sc) + U_EPS * np.abs(bxm[n + 1]) + U_ABS

    bJm = xm[q].copy(); bJr = xr[q].copy()
    for k in range(q - 1, -1, -1):
        bJm = bJm * h + xm[k]
        bJr = U1 * (bJr * h + xr[k]) + U_EPS * np.abs(bJm) + U_ABS
    rem_bJ = (np.abs(bxm[q + 1]) + bxr[q + 1]) * (h ** (q + 1)) * 1.01
    bJr = U1 * (bJr + rem_bJ) + U_ABS

    cache = (jm_y, jr_y, jm_b, jr_b, vm, vr, bvm, bvr, xm, xr, bxm, bxr, inv_mat, j0_abs, v_rough_r, xi_rough_r)
    return (Am, Ar), (bJm, bJr), rem_A, cache


def solve_local_c2_zetas(cache, d2_y, d2_b, h, M_in, wJ_in, eta_in, q=8):
    """Compute local C^2 inhomogeneous forcings zeta_n on [0, h] for Zgliczynski's C^2-Lohner step.

    For two C^1 trajectory variations alpha(t) = V(t) alpha_0 (+ xi(t) for J-variation) and
    beta(t) = V(t) eta_0 along y(t), the local second-order defect zeta(t) satisfies
        zeta'(t) = Df(y(t)) zeta(t) + D^2 f(y(t))[alpha(t), beta(t)],   zeta(0) = 0.
    This function computes:
      1. Taylor coefficients (zm[0..q], zr[0..q]) at t = 0 using the initial state/variation jets
         and sparse O(q^2) bilinear convolution eval_d2f_taylor_O2;
      2. A verified uniform rough enclosure |zeta(t)| <= z_rough_r on [0, h] via the direct forward
         Picard check h * (j0_abs @ z_rough_r + g0_abs) <= z_rough_r (where j0_abs >= sup |Df| on B
         and g0_abs >= sup |D^2 f[alpha, beta]| on [0, h] using rough enclosures bvm, bxm, d2_b);
      3. Rough-enclosure Taylor coefficients (bzm[0..q+1], bzr[0..q+1]) yielding the Lagrange
         remainder |zeta(h) - sum_{k=0}^q zm[k] h^k| <= (|bzm[q+1]| + bzr[q+1]) * h^(q+1) * 1.01.
    Returns [(zeta_m, zeta_r, z_rough_r)] for the 3 spatial columns M[:, k] and for w_J (add_xi=True).
    """
    jm_y, jr_y, jm_b, jr_b, vm, vr, bvm, bvr, xm, xr, bxm, bxr, inv_mat, j0_abs, _, _ = cache
    Mm, Mr = M_in
    wm, wr = wJ_in
    em, er = eta_in

    # Beta(t) = V(t) eta_in: point Taylor jet bet[0..q-1] and rough-enclosure jet bbet[0..q]
    bet_m = []; bet_r = []
    bbet_m = []; bbet_r = []
    for n in range(q):
        pm, pr = vec_mr_mat(vm[n], vr[n], em, er)
        bet_m.append(pm); bet_r.append(pr)
    for n in range(q + 1):
        pm, pr = vec_mr_mat(bvm[n], bvr[n], em, er)
        bbet_m.append(pm); bbet_r.append(pr)

    def one_zeta(al0_m, al0_r, add_xi=False):
        # Alpha(t) = V(t) al0 (+ xi(t) when differentiating w.r.t. J, since d_J Phi(t) = V(t) w_J + xi(t))
        al_m = []; al_r = []
        bal_m = []; bal_r = []
        for n in range(q):
            pm, pr = vec_mr_mat(vm[n], vr[n], al0_m, al0_r)
            if add_xi:
                pm, pr = vec_mr_add(pm, pr, xm[n], xr[n])
            al_m.append(pm); al_r.append(pr)
        for n in range(q + 1):
            pm, pr = vec_mr_mat(bvm[n], bvr[n], al0_m, al0_r)
            if add_xi:
                pm, pr = vec_mr_add(pm, pr, bxm[n], bxr[n])
            bal_m.append(pm); bal_r.append(pr)

        # Point Taylor jet of g(t) = D^2 f(y(t))[alpha(t), beta(t)] and zeta(t) up to order q
        gm, gr = eval_d2f_taylor_O2(d2_y, al_m, al_r, bet_m, bet_r, q)
        zm = [np.zeros(4) for _ in range(q + 1)]
        zr = [np.zeros(4) for _ in range(q + 1)]
        for n in range(q):
            sm = gm[n].copy(); sr = gr[n].copy()
            for k in range(n + 1):
                pm, pr = vec_mr_mat(jm_y[k], jr_y[k], zm[n - k], zr[n - k])
                sm = sm + pm
                sr = U1 * (sr + pr) + U_EPS * np.abs(sm) + U_ABS
            sc = 1.0 / (n + 1)
            zm[n + 1] = sm * sc
            zr[n + 1] = U1 * (sr * sc) + U_EPS * np.abs(zm[n + 1]) + U_ABS

        # Rough-enclosure jet of g on [0, h] and zero-trust direct forward Picard bound |zeta(t)| <= z_rough_r
        bgm, bgr = eval_d2f_taylor_O2(d2_b, bal_m, bal_r, bbet_m, bbet_r, q + 1)
        g0_abs = (np.abs(bgm[0]) + bgr[0]) * (1.0 + 1e-12)
        z_rough_r = (inv_mat @ (h * g0_abs + 1e-9)) * 1.02 + 1e-14
        pic_z_rhs = (h * (j0_abs @ z_rough_r + g0_abs)) * (1.0 + 1e-11) + 1e-290
        assert np.all(pic_z_rhs <= z_rough_r), "Direct C2 Picard inclusion failed"

        # Rough-enclosure Taylor coefficients of zeta(t) up to degree q+1 for the Lagrange remainder
        bzm = [np.zeros(4) for _ in range(q + 2)]
        bzr = [np.zeros(4) for _ in range(q + 2)]
        bzr[0] = z_rough_r
        for n in range(q + 1):
            sm = bgm[n].copy(); sr = bgr[n].copy()
            for k in range(n + 1):
                pm, pr = vec_mr_mat(jm_b[k], jr_b[k], bzm[n - k], bzr[n - k])
                sm = sm + pm
                sr = U1 * (sr + pr) + U_EPS * np.abs(sm) + U_ABS
            sc = 1.0 / (n + 1)
            bzm[n + 1] = sm * sc
            bzr[n + 1] = U1 * (sr * sc) + U_EPS * np.abs(bzm[n + 1]) + U_ABS

        out_m = zm[q].copy(); out_r = zr[q].copy()
        for k in range(q - 1, -1, -1):
            out_m = out_m * h + zm[k]
            out_r = U1 * (out_r * h + zr[k]) + U_EPS * np.abs(out_m) + U_ABS
        rem_z = (np.abs(bzm[q + 1]) + bzr[q + 1]) * (h ** (q + 1)) * 1.01
        out_r = U1 * (out_r + rem_z) + U_ABS
        return out_m, out_r, z_rough_r

    zetas = [one_zeta(Mm[:, k], Mr[:, k], add_xi=False) for k in range(3)]
    zetas.append(one_zeta(wm, wr, add_xi=True))
    return zetas


def qr_lohner_frame(Am, Ar, q_mat, r_y):
    """Build a new column-pivoted 4x4 QR-Lohner frame Q_next and rigorously bound |Q_next^{-1}| and |Q_next^{-1} A Q_old|.

    Proof of soundness (treating Q_old = q_mat and Q_next as exact binary64 matrices):
      1. Let Q^T = Q_next^T and G = I_4 - Q^T Q_next. Including 4x4 matmul and subtraction rounding,
         ||G||_inf <= eta_q < 10^-10 < 1, so Q^T Q_next = I_4 - G is nonsingular and
             Q_next^{-1} = (I_4 - G)^{-1} Q^T = Q^T + Delta,
         with ||Delta||_inf <= (eta_q / (1 - eta_q)) ||Q^T||_inf <= qinv_rad.
         Hence entrywise |Delta_{ik}| <= qinv_rad, giving |Q_next^{-1}| <= |Q^T| + qinv_rad (qinv_abs),
         and for any 4x4 matrix M, |(Delta M)_{ij}| <= ||Delta||_inf max_k |M_{kj}| <= qinv_rad sum_k |M_{kj}|.
      2. For any A in [Am - Ar, Am + Ar], let mq_mid = fl(Am @ Q_old). Then
             |A Q_old - mq_mid| <= Ar |Q_old| + 4 U_EPS |Am| |Q_old| <= mq_rad,
         and |A Q_old| <= |mq_mid| + mq_rad <= mq_abs.
      3. Writing Q_next^{-1} (A Q_old) = Q^T mq_mid + Q^T (A Q_old - mq_mid) + Delta (A Q_old) with
         r_mid = fl(Q^T @ mq_mid) yields
             |Q_next^{-1} A Q_old - r_mid| <= 4 U_EPS |Q^T| |mq_mid| + |Q^T| mq_rad + qinv_rad * 1 (1^T mq_abs)
         bounded outward by r_rad, so |Q_next^{-1} A Q_old| <= |r_mid| + r_rad <= r_mat_abs.
    """
    mq_mid = Am @ q_mat
    col_scores = np.linalg.norm(mq_mid, axis=0) * (r_y + 1e-30)
    perm = np.argsort(-col_scores)
    q_next, _ = np.linalg.qr(mq_mid[:, perm])

    qt = q_next.T
    qt_abs = np.abs(qt)
    qn_abs = np.abs(q_next)
    g_err = np.eye(4) - qt @ q_next
    g_abs = np.abs(g_err) + 4.0 * U_EPS * (qt_abs @ qn_abs)
    eta_q = U1 * float(np.max(np.sum(g_abs, axis=1))) + 8.0 * U_EPS + U_ABS
    assert eta_q < 1e-10, f"QR-Lohner orthogonality defect too large: eta_q = {eta_q}"

    qt_norm = U1 * float(np.max(np.sum(qt_abs, axis=1))) + 4.0 * U_EPS + U_ABS
    qinv_rad = U1 * ((eta_q / (1.0 - eta_q)) * qt_norm) + U_ABS
    qinv_abs = U1 * (qt_abs + qinv_rad) + U_ABS

    q_old_abs = np.abs(q_mat)
    mq_rad = U1 * (Ar @ q_old_abs + 4.0 * U_EPS * (np.abs(Am) @ q_old_abs)) + U_ABS
    r_mid = qt @ mq_mid
    mq_abs = U1 * (np.abs(mq_mid) + mq_rad) + U_ABS
    r_rad = U1 * (
        4.0 * U_EPS * (qt_abs @ np.abs(mq_mid))
        + qt_abs @ mq_rad
        + qinv_rad * np.sum(mq_abs, axis=0, keepdims=True)
    ) + U_ABS
    r_mat_abs = U1 * (np.abs(r_mid) + r_rad) + U_ABS
    return q_next, qinv_abs, r_mat_abs


def lohner_step_vec(Am, Ar, qinv_abs, r_mat_abs, vm_hat, r_v, fm=None, fr=None):
    v_hat_next = Am @ vm_hat
    err = Ar @ np.abs(vm_hat) + 4.0 * U_EPS * (np.abs(Am) @ np.abs(vm_hat)) + U_ABS
    if fm is not None:
        v_hat_next = v_hat_next + fm
        err = U1 * (err + fr) + U_EPS * np.abs(v_hat_next) + U_ABS
    r_v_next = (r_mat_abs @ r_v + qinv_abs @ err) * (1.0 + 1e-12) + U_ABS
    return v_hat_next, r_v_next


def eval_poincare_center_c1(z0_fracs, T_minus_num, T_plus_num, h_den=(1 << 24), order=18, q_var=14):
    """Ultra-high-precision C1 center evaluation at exact rational z0 in Q^6:
    BOTH state y_hat and variational columns M_hat are propagated in 30-digit outward-rounded
    mpmath.iv arithmetic (zero binary64 floor!), with MVT + direct Picard bounds on |V_true - V_pt|."""
    x0_iv = [iv.mpf(f.numerator) / iv.mpf(f.denominator) for f in z0_fracs[:3]]
    J0_iv = iv.mpf(z0_fracs[3].numerator) / iv.mpf(z0_fracs[3].denominator)
    v0_iv = [
        iv.mpf(z0_fracs[4].numerator) / iv.mpf(z0_fracs[4].denominator),
        iv.mpf(1),
        iv.mpf(z0_fracs[5].numerator) / iv.mpf(z0_fracs[5].denominator),
    ]
    J_m = float(J0_iv.mid)
    J_r = float(abs(J0_iv.mid - mp.mpf(J_m))) * 1.1 + float(J0_iv.delta.b) * 0.5 + 1e-26
    J_mr = (J_m, J_r)

    y_hat = [U_SEC_IV.mid, x0_iv[0].mid, x0_iv[1].mid, x0_iv[2].mid]
    q_mat = np.eye(4, dtype=np.float64)
    r_y = np.array([
        float(U_SEC_IV.delta.b) * 0.5 + 1e-27,
        float(x0_iv[0].delta.b) * 0.5 + 1e-27,
        float(x0_iv[1].delta.b) * 0.5 + 1e-27,
        float(x0_iv[2].delta.b) * 0.5 + 1e-27,
    ], dtype=np.float64)

    # M_hat stored in 30-digit mp.mpf (4x3); remainder r_M in QR-Lohner frame q_mat!
    M_hat = [[mp.mpf(1 if i == k + 1 else 0) for k in range(3)] for i in range(4)]
    r_M = np.zeros((4, 3), dtype=np.float64)

    phase = 0
    t_num = 0
    h_prev = 0.04
    steps = 0

    while t_num < T_minus_num:
        rem_num = T_minus_num - t_num
        c_iv, J_ser_iv = hh_taylor_center_iv(y_hat, J0_iv, order_y=order, order_j=q_var - 1)
        w0 = np.abs(q_mat) @ r_y * (1.0 + 1e-12) + 1e-27
        ym = [float(y_hat[i]) for i in range(4)]
        yr = [float(w0[i]) + float(abs(y_hat[i] - mp.mpf(ym[i]))) * 1.1 + 1e-26 for i in range(4)]

        c0_mr, _, _ = hh_taylor_series_mr(ym, yr, J_mr, 1, need_derivs=0)
        f0 = [c0_mr[i][1] for i in range(4)]
        last_mag = max(float(abs(c_iv[i][order]).b) for i in range(4))
        h_raw = (1e-16 / (last_mag + 1e-80)) ** (1.0 / (order + 1))
        h_try = min(rem_num / float(h_den), h_raw, 1.5 * h_prev, 0.08)
        h_num = min(rem_num, max(1, int(h_try * h_den)))

        ok = False
        for _ in range(24):
            h = h_num / float(h_den)
            bm = [0.0] * 4; br = [0.0] * 4
            for i in range(4):
                fm, fr = f0[i]
                lo = ym[i] - yr[i] + min(0.0, h * (fm - fr))
                hi = ym[i] + yr[i] + max(0.0, h * (fm + fr))
                pad = 0.15 * (hi - lo) + 1e-4 * h
                bm[i] = 0.5 * (lo + hi); br[i] = 0.5 * (hi - lo) + pad
            ok_pic = False
            f0_box = None
            for _ in range(10):
                try:
                    cb1, _, _ = hh_taylor_series_mr(bm, br, J_mr, 1, need_derivs=0)
                except AssertionError:
                    break
                inside = True
                nbm = [0.0] * 4; nbr = [0.0] * 4
                for i in range(4):
                    fm, fr = cb1[i][1]
                    plo = ym[i] - yr[i] + min(0.0, h * (fm - fr)) - 1e-12 * (abs(ym[i]) + 1.0)
                    phi = ym[i] + yr[i] + max(0.0, h * (fm + fr)) + 1e-12 * (abs(ym[i]) + 1.0)
                    if plo < bm[i] - br[i] or phi > bm[i] + br[i]:
                        inside = False
                    lo2 = min(bm[i] - br[i], plo); hi2 = max(bm[i] + br[i], phi)
                    pad = 0.15 * (hi2 - lo2) + 1e-5 * h
                    nbm[i] = 0.5 * (lo2 + hi2); nbr[i] = 0.5 * (hi2 - lo2) + pad
                if inside:
                    ok_pic = True; f0_box = cb1[0][1]; break
                bm, br = nbm, nbr
            if not ok_pic:
                h_num = max(1, h_num // 2); continue

            try:
                _, _, rem_A, bcache = solve_local_c1(ym, yr, bm, br, J_mr, h, q=q_var, compute_y_series=False)
                if float(np.max(rem_A)) > 1e-18:
                    h_num = max(1, h_num // 2); continue
                cb_full, _, _ = hh_taylor_series_mr(bm, br, J_mr, order + 1, need_derivs=0)
            except AssertionError:
                h_num = max(1, h_num // 2); continue

            h_pow = (h ** (order + 1)) * (1.0 + 1e-12)
            e_trunc = np.array([h_pow * (abs(cb_full[i][order + 1][0]) + cb_full[i][order + 1][1]) for i in range(4)])
            if float(np.max(e_trunc)) <= 1e-18:
                ok = True; break
            h_num = max(1, h_num // 2)

        assert ok, f"Center step failed at t={t_num / h_den:.6f}"
        h = h_num / float(h_den)
        h_prev = h
        t_num += h_num
        steps += 1
        h_iv = iv.mpf(h_num) / iv.mpf(h_den)

        need_monotone_end_check = False
        u_lo_b = bm[0] - br[0]; u_hi_b = bm[0] + br[0]
        f0_lo_b = f0_box[0] - f0_box[1]; f0_hi_b = f0_box[0] + f0_box[1]
        if phase == 0:
            assert f0_lo_b > 0.0
        elif phase == 1:
            if u_lo_b <= 0.2 <= u_hi_b:
                assert f0_hi_b < 0.0
            elif u_hi_b < 0.2:
                phase = 2
        elif phase == 2:
            if u_hi_b >= 0.2:
                assert f0_lo_b > 0.0
                need_monotone_end_check = True

        # Exact 30-digit mpmath.iv center state & point variational matrix V_pt_iv(h)
        y_next_iv = []
        for i in range(4):
            acc = c_iv[i][order]
            for k in range(order - 1, -1, -1):
                acc = acc * h_iv + c_iv[i][k]
            y_next_iv.append(acc)
        y_hat_next = [v.mid for v in y_next_iv]
        e_round = np.array([float(v.delta.b) * 0.5 + 1e-26 for v in y_next_iv], dtype=np.float64)
        e_tot = e_trunc + e_round

        V_pt_iv, _ = eval_V_pt_iv(J_ser_iv, h_iv, q_var)

        # Bound |V_true(h) - V_pt(h)| <= D_V via MVT on Df over B_n + direct Picard check!
        _, _, _, _, inv_mat, j0_abs, v_rough_r = bcache
        w_step = ((np.eye(4) + v_rough_r) @ w0) * (1.0 + 1e-12) + 1e-27
        _, _, d2_b0 = hh_taylor_series_mr(bm, br, J_mr, 1, need_derivs=2)
        dJ_mat = dDf_bound_from_d2s0([s[0] for s in d2_b0], w_step)
        rhs_dV = dJ_mat @ (np.eye(4) + v_rough_r)
        D_V = (inv_mat @ (h * rhs_dV + 1e-24)) * 1.02 + 1e-27
        assert np.all((h * (j0_abs @ D_V + rhs_dV)) * (1.0 + 1e-11) + 1e-290 <= D_V)

        # Total variational matrix uncertainty relative to V_pt_iv(h): rem_A + D_V!
        dA_err = rem_A + D_V
        Am = np.array([[float(V_pt_iv[i][j].mid) for j in range(4)] for i in range(4)], dtype=np.float64)
        Ar = np.array([
            [float(V_pt_iv[i][j].delta.b) * 0.5 + float(abs(V_pt_iv[i][j].mid - mp.mpf(Am[i, j]))) * 1.1 + dA_err[i, j]
             for j in range(4)]
            for i in range(4)
        ], dtype=np.float64)

        # Column-pivoted 4x4 QR-Lohner update
        q_next, qinv_abs, r_mat_abs = qr_lohner_frame(Am, Ar, q_mat, r_y)

        r_y = (r_mat_abs @ r_y + qinv_abs @ e_tot) * (1.0 + 1e-12) + 1e-28
        y_hat = y_hat_next

        y_r_now = np.abs(q_next) @ r_y * (1.0 + 1e-12) + 1e-26
        if phase == 0 and float(y_hat[0]) - y_r_now[0] > 0.2:
            phase = 1
        elif phase == 2 and need_monotone_end_check:
            assert float(y_hat[0]) + y_r_now[0] < 0.2

        # Propagate M_hat in 30-digit mpmath.iv: M_next = V_pt_iv @ M_hat + (V_true - V_pt_iv) @ M_hat + A Q r_M!
        M_hat_abs = np.array([[float(abs(M_hat[i][k])) for k in range(3)] for i in range(4)], dtype=np.float64)
        M_hat_next = [[None] * 3 for _ in range(4)]
        e_M_round = np.zeros((4, 3), dtype=np.float64)
        for i in range(4):
            for k in range(3):
                acc = iv.mpf(0)
                for j in range(4):
                    acc += V_pt_iv[i][j] * iv.mpf(M_hat[j][k])
                M_hat_next[i][k] = acc.mid
                e_M_round[i, k] = float(acc.delta.b) * 0.5 + 1e-26
        e_M_tot = dA_err @ M_hat_abs * (1.0 + 1e-12) + e_M_round
        for k in range(3):
            r_M[:, k] = (r_mat_abs @ r_M[:, k] + qinv_abs @ e_M_tot[:, k]) * (1.0 + 1e-12) + 1e-28
        M_hat = M_hat_next
        q_mat = q_next

    assert phase == 2

    # Crossing window [T_minus, T_plus] in 30-digit mpmath.iv!
    q_abs = np.abs(q_mat)
    w_end = q_abs @ r_y * (1.0 + 1e-12) + 1e-26
    y_tm_iv = [iv.mpf(y_hat[i]) + iv.mpf([-w_end[i], w_end[i]]) for i in range(4)]
    assert y_tm_iv[0].b < U_SEC_IV.a

    ym = [float(y_hat[i]) for i in range(4)]
    yr = [float(w_end[i]) + float(abs(y_hat[i] - mp.mpf(ym[i]))) * 1.1 + 1e-26 for i in range(4)]
    M_tm_rad = q_abs @ r_M * (1.0 + 1e-12) + 1e-26
    M_tm_iv = [[iv.mpf(M_hat[i][k]) + iv.mpf([-M_tm_rad[i, k], M_tm_rad[i, k]]) for k in range(3)] for i in range(4)]

    dt_num = T_plus_num - T_minus_num
    dt_cross = dt_num / float(h_den)
    dt_iv = iv.mpf(dt_num) / iv.mpf(h_den)

    c_cr_iv, J_cr_iv = hh_taylor_center_iv(y_hat, J0_iv, order_y=order, order_j=q_var - 1)
    c_cr0, _, _ = hh_taylor_series_mr(ym, yr, J_mr, 1, need_derivs=0)
    f_cr0 = [c_cr0[i][1] for i in range(4)]
    bm = [0.0] * 4; br = [0.0] * 4
    for i in range(4):
        fm, fr = f_cr0[i]
        lo = ym[i] - yr[i] + min(0.0, dt_cross * (fm - fr))
        hi = ym[i] + yr[i] + max(0.0, dt_cross * (fm + fr))
        pad = 0.2 * (hi - lo) + 1e-6 * dt_cross
        bm[i] = 0.5 * (lo + hi); br[i] = 0.5 * (hi - lo) + pad
    ok_pic = False
    for _ in range(12):
        cb1, _, _ = hh_taylor_series_mr(bm, br, J_mr, 1, need_derivs=0)
        inside = True
        nbm = [0.0] * 4; nbr = [0.0] * 4
        for i in range(4):
            fm, fr = cb1[i][1]
            plo = ym[i] - yr[i] + min(0.0, dt_cross * (fm - fr)) - 1e-12 * (abs(ym[i]) + 1.0)
            phi = ym[i] + yr[i] + max(0.0, dt_cross * (fm + fr)) + 1e-12 * (abs(ym[i]) + 1.0)
            if plo < bm[i] - br[i] or phi > bm[i] + br[i]: inside = False
            lo2 = min(bm[i] - br[i], plo); hi2 = max(bm[i] + br[i], phi)
            pad = 0.2 * (hi2 - lo2) + 1e-6 * dt_cross
            nbm[i] = 0.5 * (lo2 + hi2); nbr[i] = 0.5 * (hi2 - lo2) + pad
        if inside: ok_pic = True; break
        bm, br = nbm, nbr
    assert ok_pic

    cb_cr, _, _ = hh_taylor_series_mr(bm, br, J_mr, order + 1, need_derivs=0)
    f0_box_iv = iv.mpf(float(cb_cr[0][1][0])) + iv.mpf([-float(cb_cr[0][1][1]), float(cb_cr[0][1][1])])
    assert f0_box_iv.a > 0
    h_pow = (dt_cross ** (order + 1)) * (1.0 + 1e-12)
    e_tr_cr = [h_pow * (abs(cb_cr[i][order + 1][0]) + cb_cr[i][order + 1][1]) for i in range(4)]

    _, _, rem_A_cr, bcache_cr = solve_local_c1(ym, yr, bm, br, J_mr, dt_cross, q=q_var, compute_y_series=False)
    _, _, _, _, inv_mat_cr, j0_abs_cr, v_rough_cr = bcache_cr
    dy_prop = ((np.eye(4) + v_rough_cr) @ w_end) * (1.0 + 1e-12)
    e_state_cr = [float(dy_prop[i]) + e_tr_cr[i] for i in range(4)]

    acc_u = c_cr_iv[0][order]
    for k in range(order - 1, -1, -1):
        acc_u = acc_u * dt_iv + c_cr_iv[0][k]
    acc_u = acc_u + iv.mpf([-e_state_cr[0], e_state_cr[0]])
    assert acc_u.a > U_SEC_IV.b

    # 1D interval Newton in 30-digit mpmath.iv for s in [0, dt_iv]
    s_iv = iv.mpf([0, dt_iv.b])
    for _ in range(10):
        s_mid = iv.mpf(s_iv.mid)
        u_mid = c_cr_iv[0][order]
        for k in range(order - 1, -1, -1):
            u_mid = u_mid * s_mid + c_cr_iv[0][k]
        u_mid = u_mid + iv.mpf([-e_state_cr[0], e_state_cr[0]]) - U_SEC_IV
        s_new = s_mid - u_mid / f0_box_iv
        lo = max(s_iv.a, s_new.a); hi = min(s_iv.b, s_new.b)
        assert lo <= hi
        s_iv = iv.mpf([lo, hi])

    yc_iv = []
    for i in range(4):
        acc = c_cr_iv[i][order]
        for k in range(order - 1, -1, -1):
            acc = acc * s_iv + c_cr_iv[i][k]
        yc_iv.append(acc + iv.mpf([-e_state_cr[i], e_state_cr[i]]))

    c_end_iv = hh_taylor_center_iv(yc_iv, J0_iv, order_y=1)
    f_end_iv = [c_end_iv[i][1] for i in range(4)]
    assert f_end_iv[0].a > 0

    # Evaluate V_pt_iv(s_iv) in 30-digit mpmath.iv + MVT/Picard defect on [0, dt_cross]
    V_s_iv, _ = eval_V_pt_iv(J_cr_iv, s_iv, q_var)
    _, _, d2_cr0 = hh_taylor_series_mr(bm, br, J_mr, 1, need_derivs=2)
    dJ_cr = dDf_bound_from_d2s0([s[0] for s in d2_cr0], dy_prop + 1e-27)
    rhs_dV_cr = dJ_cr @ (np.eye(4) + v_rough_cr)
    D_V_cr = (inv_mat_cr @ (dt_cross * rhs_dV_cr + 1e-24)) * 1.02 + 1e-27
    assert np.all((dt_cross * (j0_abs_cr @ D_V_cr + rhs_dV_cr)) * (1.0 + 1e-11) + 1e-290 <= D_V_cr)
    dA_cr = rem_A_cr + D_V_cr

    Ms_iv = [[iv.mpf(0)] * 3 for _ in range(4)]
    for i in range(4):
        for k in range(3):
            acc = iv.mpf(0)
            for j in range(4):
                v_ij = V_s_iv[i][j] + iv.mpf([-dA_cr[i, j], dA_cr[i, j]])
                acc += v_ij * M_tm_iv[j][k]
            Ms_iv[i][k] = acc

    inv_f0_iv = 1 / f_end_iv[0]
    DP_iv = [[None] * 3 for _ in range(3)]
    for k in range(3):
        tau_k = -Ms_iv[0][k] * inv_f0_iv
        for i in range(3):
            DP_iv[i][k] = Ms_iv[i + 1][k] + f_end_iv[i + 1] * tau_k

    F0_iv = [yc_iv[1] - x0_iv[0], yc_iv[2] - x0_iv[1], yc_iv[3] - x0_iv[2]]
    for i in range(3):
        acc = iv.mpf(0)
        for k in range(3):
            entry = DP_iv[i][k] - (iv.mpf(1) if i == k else iv.mpf(0))
            acc += entry * v0_iv[k]
        F0_iv.append(acc)

    tau_iv = iv.mpf(T_minus_num) / iv.mpf(h_den) + s_iv
    return steps, F0_iv, DP_iv, tau_iv


def eval_poincare_box_c2(z0_fracs, r_B, T_minus_num, T_plus_num, h_den=(1 << 24), order=14, q_var=8):
    """Rigorous C2 box evaluation of DF(B), DP(B), dP/dJ(B), D^2P(B)[., v], d(DP)/dJ(B) v
    using 30-digit mpmath.iv for the box center trajectory (y_hat, J_0) + linear J-variation bJ_h * J_r,
    together with continuous minimal-period verification over ALL z in B."""
    x0_iv = [iv.mpf(f.numerator) / iv.mpf(f.denominator) for f in z0_fracs[:3]]
    J0_iv = iv.mpf(z0_fracs[3].numerator) / iv.mpf(z0_fracs[3].denominator)

    def cover_rat_box(frac, r):
        m = float(frac)
        err_conv = abs(float(frac - Fraction(m)))
        return m, r + err_conv * 1.1 + 1e-16

    J_m, J_r_box = cover_rat_box(z0_fracs[3], r_B[3])
    v0_m, v0_r = cover_rat_box(z0_fracs[4], r_B[4])
    v2_m, v2_r = cover_rat_box(z0_fracs[5], r_B[5])
    v3_m = np.array([v0_m, 1.0, v2_m])
    v3_r = np.array([v0_r, 0.0, v2_r])
    J_mr = (J_m, J_r_box)

    y_hat = [U_SEC_IV.mid, x0_iv[0].mid, x0_iv[1].mid, x0_iv[2].mid]
    q_mat = np.eye(4, dtype=np.float64)
    r_y = np.array([
        float(U_SEC_IV.delta.b) * 0.5 + 1e-26,
        r_B[0] + float(x0_iv[0].delta.b) * 0.5 + 1e-26,
        r_B[1] + float(x0_iv[1].delta.b) * 0.5 + 1e-26,
        r_B[2] + float(x0_iv[2].delta.b) * 0.5 + 1e-26,
    ], dtype=np.float64)

    M_hat = np.zeros((4, 3)); M_hat[1, 0] = M_hat[2, 1] = M_hat[3, 2] = 1.0
    r_M = np.zeros((4, 3))
    wJ_hat = np.zeros(4); r_wJ = np.zeros(4)
    H_hat = np.zeros((4, 3)); r_H = np.zeros((4, 3))
    HJ_hat = np.zeros(4); r_HJ = np.zeros(4)

    phase = 0
    t_num = 0
    h_prev = 0.04
    steps = 0

    while t_num < T_minus_num:
        rem_num = T_minus_num - t_num
        c_iv = hh_taylor_center_iv(y_hat, J0_iv, order_y=order)
        w0 = np.abs(q_mat) @ r_y * (1.0 + 1e-12) + 1e-27
        ym = [float(y_hat[i]) for i in range(4)]
        yr = [float(w0[i]) + float(abs(y_hat[i] - mp.mpf(ym[i]))) * 1.1 + 1e-26 for i in range(4)]

        c0_mr, _, _ = hh_taylor_series_mr(ym, yr, J_mr, 1, need_derivs=0)
        f0 = [c0_mr[i][1] for i in range(4)]
        last_mag = max(float(abs(c_iv[i][order]).b) for i in range(4))
        h_raw = (1e-15 / (last_mag + 1e-80)) ** (1.0 / (order + 1))
        h_try = min(rem_num / float(h_den), h_raw, 1.5 * h_prev, 0.08)
        h_num = min(rem_num, max(1, int(h_try * h_den)))

        ok = False
        for _ in range(22):
            h = h_num / float(h_den)
            bm = [0.0] * 4; br = [0.0] * 4
            for i in range(4):
                fm, fr = f0[i]
                lo = ym[i] - yr[i] + min(0.0, h * (fm - fr))
                hi = ym[i] + yr[i] + max(0.0, h * (fm + fr))
                pad = 0.15 * (hi - lo) + 1e-4 * h
                bm[i] = 0.5 * (lo + hi); br[i] = 0.5 * (hi - lo) + pad
            ok_pic = False
            f0_box = None
            for _ in range(10):
                try:
                    cb1, _, _ = hh_taylor_series_mr(bm, br, J_mr, 1, need_derivs=0)
                except AssertionError:
                    break
                inside = True
                nbm = [0.0] * 4; nbr = [0.0] * 4
                for i in range(4):
                    fm, fr = cb1[i][1]
                    plo = ym[i] - yr[i] + min(0.0, h * (fm - fr)) - 1e-12 * (abs(ym[i]) + 1.0)
                    phi = ym[i] + yr[i] + max(0.0, h * (fm + fr)) + 1e-12 * (abs(ym[i]) + 1.0)
                    if plo < bm[i] - br[i] or phi > bm[i] + br[i]: inside = False
                    lo2 = min(bm[i] - br[i], plo); hi2 = max(bm[i] + br[i], phi)
                    pad = 0.15 * (hi2 - lo2) + 1e-5 * h
                    nbm[i] = 0.5 * (lo2 + hi2); nbr[i] = 0.5 * (hi2 - lo2) + pad
                if inside:
                    ok_pic = True; f0_box = cb1[0][1]; break
                bm, br = nbm, nbr
            if not ok_pic:
                h_num = max(1, h_num // 2); continue

            try:
                (Am, Ar), (bJm, bJr), rem_A, cache = solve_local_c1(ym, yr, bm, br, J_mr, h, q=q_var)
                if float(np.max(rem_A)) > 1e-10:
                    h_num = max(1, h_num // 2); continue
                cb_full, _, _ = hh_taylor_series_mr(bm, br, J_mr, order + 1, need_derivs=0)
            except AssertionError:
                h_num = max(1, h_num // 2); continue

            h_pow = (h ** (order + 1)) * (1.0 + 1e-12)
            e_trunc = np.array([h_pow * (abs(cb_full[i][order + 1][0]) + cb_full[i][order + 1][1]) for i in range(4)])
            if float(np.max(e_trunc)) <= 1e-13:
                ok = True; break
            h_num = max(1, h_num // 2)

        assert ok, f"Box step failed at t={t_num / h_den:.6f}"
        h = h_num / float(h_den); h_prev = h; t_num += h_num; steps += 1
        h_iv = iv.mpf(h_num) / iv.mpf(h_den)

        need_monotone_end_check = False
        u_lo_b = bm[0] - br[0]; u_hi_b = bm[0] + br[0]
        f0_lo_b = f0_box[0] - f0_box[1]; f0_hi_b = f0_box[0] + f0_box[1]
        if phase == 0:
            assert f0_lo_b > 0.0
        elif phase == 1:
            if u_lo_b <= 0.2 <= u_hi_b:
                assert f0_hi_b < 0.0
            elif u_hi_b < 0.2:
                phase = 2
        elif phase == 2:
            if u_hi_b >= 0.2:
                assert f0_lo_b > 0.0
                need_monotone_end_check = True

        _, _, d2_y = hh_taylor_series_mr(ym, yr, J_mr, q_var + 1, need_derivs=2)
        _, _, d2_b = hh_taylor_series_mr(bm, br, J_mr, q_var + 2, need_derivs=2)
        q_abs = np.abs(q_mat)
        Mr_box = q_abs @ r_M * (1.0 + 1e-12) + U_ABS
        wJr_box = q_abs @ r_wJ * (1.0 + 1e-12) + U_ABS
        em = M_hat @ v3_m
        er = U1 * (np.abs(M_hat) @ v3_r + Mr_box @ np.abs(v3_m) + Mr_box @ v3_r) + 4.0 * U_EPS * (np.abs(M_hat) @ np.abs(v3_m)) + U_ABS
        zetas = solve_local_c2_zetas(cache, d2_y, d2_b, h, (M_hat, Mr_box), (wJ_hat, wJr_box), (em, er), q=q_var)

        # 30-digit mpmath.iv center advance at (y_hat, J_0) + linear J-variation bJ_h * J_r_box
        y_next_iv = []
        for i in range(4):
            acc = c_iv[i][order]
            for k in range(order - 1, -1, -1):
                acc = acc * h_iv + c_iv[i][k]
            y_next_iv.append(acc)
        y_hat_next = [v.mid for v in y_next_iv]
        e_round = np.array([float(v.delta.b) * 0.5 + 1e-26 for v in y_next_iv], dtype=np.float64)
        e_J = (np.abs(bJm) + bJr) * J_r_box * (1.0 + 1e-12)
        e_tot = e_trunc + e_round + e_J

        q_next, qinv_abs, r_mat_abs = qr_lohner_frame(Am, Ar, q_mat, r_y)

        r_y = (r_mat_abs @ r_y + qinv_abs @ e_tot) * (1.0 + 1e-12) + 1e-28
        y_hat = y_hat_next

        y_r_now = np.abs(q_next) @ r_y * (1.0 + 1e-12) + 1e-26
        if phase == 0 and float(y_hat[0]) - y_r_now[0] > 0.2:
            phase = 1
        elif phase == 2 and need_monotone_end_check:
            assert float(y_hat[0]) + y_r_now[0] < 0.2

        for k in range(3):
            M_hat[:, k], r_M[:, k] = lohner_step_vec(Am, Ar, qinv_abs, r_mat_abs, M_hat[:, k], r_M[:, k])
        wJ_hat, r_wJ = lohner_step_vec(Am, Ar, qinv_abs, r_mat_abs, wJ_hat, r_wJ, bJm, bJr)
        for k in range(3):
            H_hat[:, k], r_H[:, k] = lohner_step_vec(Am, Ar, qinv_abs, r_mat_abs, H_hat[:, k], r_H[:, k], zetas[k][0], zetas[k][1])
        HJ_hat, r_HJ = lohner_step_vec(Am, Ar, qinv_abs, r_mat_abs, HJ_hat, r_HJ, zetas[3][0], zetas[3][1])
        q_mat = q_next

    assert phase == 2

    # Crossing window [T_minus, T_plus] for ALL z in B
    q_abs = np.abs(q_mat)
    w_end = q_abs @ r_y * (1.0 + 1e-12) + 1e-26
    y_tm_iv = [iv.mpf(y_hat[i]) + iv.mpf([-w_end[i], w_end[i]]) for i in range(4)]
    assert y_tm_iv[0].b < U_SEC_IV.a, f"Box U(T_minus) hi = {float(y_tm_iv[0].b):.12f} not < 0.2"

    ym = [float(y_hat[i]) for i in range(4)]
    yr = [float(w_end[i]) + float(abs(y_hat[i] - mp.mpf(ym[i]))) * 1.1 + 1e-26 for i in range(4)]
    Mm = M_hat.copy(); Mr = q_abs @ r_M * (1.0 + 1e-12) + 1e-26
    wm = wJ_hat.copy(); wr = q_abs @ r_wJ * (1.0 + 1e-12) + 1e-26
    Hm = H_hat.copy(); Hr = q_abs @ r_H * (1.0 + 1e-12) + 1e-26
    HJm = HJ_hat.copy(); HJr = q_abs @ r_HJ * (1.0 + 1e-12) + 1e-26

    dt_num = T_plus_num - T_minus_num
    dt_cross = dt_num / float(h_den)
    dt_iv = iv.mpf(dt_num) / iv.mpf(h_den)

    c_cr_iv = hh_taylor_center_iv(y_hat, J0_iv, order_y=order)
    c_cr0, _, _ = hh_taylor_series_mr(ym, yr, J_mr, 1, need_derivs=0)
    f_cr0 = [c_cr0[i][1] for i in range(4)]
    bm = [0.0] * 4; br = [0.0] * 4
    for i in range(4):
        fm, fr = f_cr0[i]
        lo = ym[i] - yr[i] + min(0.0, dt_cross * (fm - fr))
        hi = ym[i] + yr[i] + max(0.0, dt_cross * (fm + fr))
        pad = 0.2 * (hi - lo) + 1e-6 * dt_cross
        bm[i] = 0.5 * (lo + hi); br[i] = 0.5 * (hi - lo) + pad
    ok_pic = False
    for _ in range(12):
        cb1, _, _ = hh_taylor_series_mr(bm, br, J_mr, 1, need_derivs=0)
        inside = True
        nbm = [0.0] * 4; nbr = [0.0] * 4
        for i in range(4):
            fm, fr = cb1[i][1]
            plo = ym[i] - yr[i] + min(0.0, dt_cross * (fm - fr)) - 1e-12 * (abs(ym[i]) + 1.0)
            phi = ym[i] + yr[i] + max(0.0, dt_cross * (fm + fr)) + 1e-12 * (abs(ym[i]) + 1.0)
            if plo < bm[i] - br[i] or phi > bm[i] + br[i]: inside = False
            lo2 = min(bm[i] - br[i], plo); hi2 = max(bm[i] + br[i], phi)
            pad = 0.2 * (hi2 - lo2) + 1e-6 * dt_cross
            nbm[i] = 0.5 * (lo2 + hi2); nbr[i] = 0.5 * (hi2 - lo2) + pad
        if inside: ok_pic = True; break
        bm, br = nbm, nbr
    assert ok_pic

    cb_cr, (j_cr_m, j_cr_r), _ = hh_taylor_series_mr(bm, br, J_mr, order + 1, need_derivs=1)
    f_box_m = np.array([cb_cr[i][1][0] for i in range(4)])
    f_box_r = np.array([cb_cr[i][1][1] for i in range(4)])
    assert f_box_m[0] - f_box_r[0] > 0.0

    # Rigorous hulls of M, wJ, H, HJ over ALL s in [0, dt_cross]
    _, (bJm_cr, bJr_cr), _, cache_cr = solve_local_c1(ym, yr, bm, br, J_mr, dt_cross, q=q_var)
    _, _, d2_y_cr = hh_taylor_series_mr(ym, yr, J_mr, q_var + 1, need_derivs=2)
    _, _, d2_b_cr = hh_taylor_series_mr(bm, br, J_mr, q_var + 2, need_derivs=2)
    v_rough_r = cache_cr[14]
    xi_rough_r = cache_cr[15]

    h_pow = (dt_cross ** (order + 1)) * (1.0 + 1e-12)
    e_tr_cr = h_pow * (abs(cb_cr[0][order + 1][0]) + cb_cr[0][order + 1][1])
    dy_cr_0 = float(((np.eye(4) + v_rough_r) @ w_end)[0]) * (1.0 + 1e-12) + float((abs(bJm_cr[0]) + bJr_cr[0]) * J_r_box) * (1.0 + 1e-12) + e_tr_cr
    acc_u = c_cr_iv[0][order]
    for k in range(order - 1, -1, -1):
        acc_u = acc_u * dt_iv + c_cr_iv[0][k]
    acc_u = acc_u + iv.mpf([-dy_cr_0, dy_cr_0])
    assert acc_u.a > U_SEC_IV.b, f"Box U(T_plus) lo = {float(acc_u.a):.12f} not > 0.2"

    Vh_m = np.eye(4); Vh_r = v_rough_r
    Mh_m, Mh_r = mat_mr_mul(Vh_m, Vh_r, Mm, Mr)
    wJh_m, wJh_r = vec_mr_mat(Vh_m, Vh_r, wm, wr)
    wJh_r = U1 * (wJh_r + xi_rough_r) + U_EPS * np.abs(wJh_m) + U_ABS

    em = Mm @ v3_m
    er = U1 * (np.abs(Mm) @ v3_r + Mr @ np.abs(v3_m) + Mr @ v3_r) + 4.0 * U_EPS * (np.abs(Mm) @ np.abs(v3_m)) + U_ABS
    zetas_cr = solve_local_c2_zetas(cache_cr, d2_y_cr, d2_b_cr, dt_cross, (Mm, Mr), (wm, wr), (em, er), q=q_var)
    Hh_m, Hh_r = mat_mr_mul(Vh_m, Vh_r, Hm, Hr)
    for k in range(3):
        Hh_r[:, k] = U1 * (Hh_r[:, k] + zetas_cr[k][2]) + U_EPS * np.abs(Hh_m[:, k]) + U_ABS
    HJh_m, HJh_r = vec_mr_mat(Vh_m, Vh_r, HJm, HJr)
    HJh_r = U1 * (HJh_r + zetas_cr[3][2]) + U_EPS * np.abs(HJh_m) + U_ABS

    # Exact implicit-differentiation formulas on B_cross
    f_m, f_r = f_box_m, f_box_r
    Df_m, Df_r = j_cr_m[0], j_cr_r[0]
    inv_f0 = m_inv((f_m[0], f_r[0]))
    eJ = np.array([0.01, 0.0, 0.0, 0.0]); eJ_r = np.array([1e-14, 0.0, 0.0, 0.0])

    tau_x = [m_scale(m_mul((Mh_m[0, k], Mh_r[0, k]), inv_f0), -1.0) for k in range(3)]
    tau_J = m_scale(m_mul((wJh_m[0], wJh_r[0]), inv_f0), -1.0)

    Psi_xm = np.zeros((4, 3)); Psi_xr = np.zeros((4, 3))
    for k in range(3):
        fm_s, fr_s = vec_mr_scale_scalar(f_m, f_r, tau_x[k])
        Psi_xm[:, k], Psi_xr[:, k] = vec_mr_add(Mh_m[:, k], Mh_r[:, k], fm_s, fr_s)
    fm_s, fr_s = vec_mr_scale_scalar(f_m, f_r, tau_J)
    Psi_Jm, Psi_Jr = vec_mr_add(wJh_m, wJh_r, fm_s, fr_s)

    DP_m, DP_r = Psi_xm[1:4, :], Psi_xr[1:4, :]
    dPJ_m, dPJ_r = Psi_Jm[1:4], Psi_Jr[1:4]

    tau_v = (0.0, 0.0)
    for k in range(3):
        tau_v = m_add(tau_v, m_mul(tau_x[k], (float(v3_m[k]), float(v3_r[k]))))
    eta_m, eta_r = vec_mr_mat(Mh_m, Mh_r, v3_m, v3_r)
    Df_eta_m, Df_eta_r = vec_mr_mat(Df_m, Df_r, eta_m, eta_r)

    D2P_vm = np.zeros((3, 3)); D2P_vr = np.zeros((3, 3))
    for k in range(3):
        t1m, t1r = vec_mr_mat(Df_m, Df_r, Psi_xm[:, k], Psi_xr[:, k])
        t1m, t1r = vec_mr_scale_scalar(t1m, t1r, tau_v)
        t2m, t2r = vec_mr_scale_scalar(Df_eta_m, Df_eta_r, tau_x[k])
        uk_m, uk_r = vec_mr_add(Hh_m[:, k], Hh_r[:, k], *vec_mr_add(t1m, t1r, t2m, t2r))
        c_proj = m_mul((uk_m[0], uk_r[0]), inv_f0)
        pm, pr = vec_mr_scale_scalar(f_m, f_r, c_proj)
        pkv_m, pkv_r = vec_mr_sub(uk_m, uk_r, pm, pr)
        D2P_vm[:, k] = pkv_m[1:4]; D2P_vr[:, k] = pkv_r[1:4]

    t1m, t1r = vec_mr_mat(Df_m, Df_r, Psi_Jm, Psi_Jr)
    t1m, t1r = vec_mr_add(t1m, t1r, eJ, eJ_r)
    t1m, t1r = vec_mr_scale_scalar(t1m, t1r, tau_v)
    t2m, t2r = vec_mr_scale_scalar(Df_eta_m, Df_eta_r, tau_J)
    uj_m, uj_r = vec_mr_add(HJh_m, HJh_r, *vec_mr_add(t1m, t1r, t2m, t2r))
    c_proj = m_mul((uj_m[0], uj_r[0]), inv_f0)
    pm, pr = vec_mr_scale_scalar(f_m, f_r, c_proj)
    pJv_m, pJv_r = vec_mr_sub(uj_m, uj_r, pm, pr)
    dDP_Jvm, dDP_Jvr = pJv_m[1:4], pJv_r[1:4]

    return steps, (DP_m, DP_r), (dPJ_m, dPJ_r), (D2P_vm, D2P_vr), (dDP_Jvm, dDP_Jvr)


def certify_hh_fold():
    t0 = time.time()
    verify_exact_hh_constants()

    # Exact rational center z_0 = (m_0, h_0, n_0, J_0, v_0, v_2) on section u = 20 mV (U = 1/5)
    z0_fracs = [
        Fraction("0.25672145315871193733"),
        Fraction("0.35082796133239977964"),
        Fraction("0.44686963912212308134"),
        Fraction("6.26032127451372257217"),
        Fraction("-0.37343891687118427790"),
        Fraction("-0.52289275663171077015"),
    ]
    h_den = 1 << 24
    T_est = 19.895240712521587

    # Step 1: 30-digit mpmath.iv C1 center evaluation F(z_0)
    Tm0 = int((T_est - 2e-6) * h_den)
    Tp0 = int((T_est + 2e-6) * h_den)
    st_c, F0_iv, _, tau0_iv = eval_poincare_center_c1(z0_fracs, Tm0, Tp0, h_den=h_den, order=18, q_var=14)
    t_c1 = time.time() - t0
    max_F0 = max(float(abs(v).b) for v in F0_iv)
    print(f"[1/4] Center C1 ({st_c} steps, {t_c1:.1f}s): max |F(z_0)| <= {max_F0:.3e}, T(z_0) in [{mp.nstr(mp.mpf(tau0_iv.a.a), 18)}, {mp.nstr(mp.mpf(tau0_iv.b.b), 18)}]", file=sys.stderr, flush=True)

    # Step 2: Rigorous C2 box evaluation DF(B) + continuous minimal-period proof
    r_B_fracs = [
        Fraction(2, 10**12),
        Fraction(2, 10**12),
        Fraction(2, 10**12),
        Fraction(2, 10**12),
        Fraction(2, 10**11),
        Fraction(2, 10**11),
    ]
    r_B = np.array([float(r) for r in r_B_fracs])
    TmB = int((T_est - 5e-8) * h_den)
    TpB = int((T_est + 5e-8) * h_den)
    t_b0 = time.time()
    st_b, (DPb_m, DPb_r), (dPJ_m, dPJ_r), (D2P_m, D2P_r), (dDPJ_m, dDPJ_r) = eval_poincare_box_c2(
        z0_fracs, r_B, TmB, TpB, h_den=h_den, order=14, q_var=8
    )
    t_c2 = time.time() - t_b0
    print(f"[2/4] Box C2 ({st_b} steps, {t_c2:.1f}s): minimal period certified on [0, {TmB/h_den:.7f}], crossing in [{TmB/h_den:.7f}, {TpB/h_den:.7f}]", file=sys.stderr, flush=True)

    # Step 3: Exact 30-digit mpmath.iv Krawczyk verification K(z_0, B) subset int(B)
    DP_iv = [[iv.mpf(float(DPb_m[i, j])) + iv.mpf([-float(DPb_r[i, j]), float(DPb_r[i, j])]) for j in range(3)] for i in range(3)]
    dPJ_iv = [iv.mpf(float(dPJ_m[i])) + iv.mpf([-float(dPJ_r[i]), float(dPJ_r[i])]) for i in range(3)]
    D2P_iv = [[iv.mpf(float(D2P_m[i, j])) + iv.mpf([-float(D2P_r[i, j]), float(D2P_r[i, j])]) for j in range(3)] for i in range(3)]
    dDPJ_iv = [iv.mpf(float(dDPJ_m[i])) + iv.mpf([-float(dDPJ_r[i]), float(dDPJ_r[i])]) for i in range(3)]

    DF_iv = [[iv.mpf(0) for _ in range(6)] for _ in range(6)]
    for i in range(3):
        for j in range(3):
            DF_iv[i][j] = DP_iv[i][j] - (iv.mpf(1) if i == j else iv.mpf(0))
        DF_iv[i][3] = dPJ_iv[i]
        for j in range(3):
            DF_iv[3 + i][j] = D2P_iv[i][j]
        DF_iv[3 + i][3] = dDPJ_iv[i]
        DF_iv[3 + i][4] = DP_iv[i][0] - (iv.mpf(1) if i == 0 else iv.mpf(0))
        DF_iv[3 + i][5] = DP_iv[i][2] - (iv.mpf(1) if i == 2 else iv.mpf(0))

    DFm = np.array([[float(DF_iv[i][j].mid) for j in range(6)] for i in range(6)], dtype=np.float64)
    C_f = np.linalg.inv(DFm)
    C_iv = [[iv.mpf(float(C_f[i, j])) for j in range(6)] for i in range(6)]
    r_B_iv = [iv.mpf(r.numerator) / iv.mpf(r.denominator) for r in r_B_fracs]
    B_off_iv = [iv.mpf([-r.b, r.b]) for r in r_B_iv]

    CF0_iv = [sum(C_iv[i][j] * F0_iv[j] for j in range(6)) for i in range(6)]
    ImCDF_iv = [
        [(iv.mpf(1) if i == j else iv.mpf(0)) - sum(C_iv[i][k] * DF_iv[k][j] for k in range(6)) for j in range(6)]
        for i in range(6)
    ]
    row_sums = [sum(abs(ImCDF_iv[i][j]).b for j in range(6)).b for i in range(6)]
    kappa_iv = max(row_sums)
    kappa = float(kappa_iv.b)
    K_off_iv = [-CF0_iv[i] + sum(ImCDF_iv[i][j] * B_off_iv[j] for j in range(6)) for i in range(6)]
    ratios = [float((abs(K_off_iv[i]).b / r_B_iv[i].a).b) for i in range(6)]
    print(f"[3/4] Krawczyk check: kappa = {kappa:.4e}, max(|C*F0|) = {max(float(abs(v).b) for v in CF0_iv):.3e}, ratios = {[round(x, 4) for x in ratios]}", file=sys.stderr, flush=True)
    assert kappa_iv.b < 1, f"Krawczyk contraction failed: kappa = {kappa}"
    for i in range(6):
        max_k = abs(K_off_iv[i]).b
        assert max_k < r_B_iv[i].a, f"Krawczyk inclusion failed at coord {i}: {max_k} >= {r_B_iv[i].a}"

    J0_iv = iv.mpf(z0_fracs[3].numerator) / iv.mpf(z0_fracs[3].denominator)
    J_star_iv = J0_iv + K_off_iv[3]
    assert J_star_iv.a > 6 and J_star_iv.b < iv.mpf(65) / iv.mpf(10)
    print(f"[3/4] Krawczyk PASSED: kappa = {kappa:.4e} < 1, max(|K-z0|/r_B) = {max(ratios):.4e} < 1", file=sys.stderr, flush=True)
    print(f"      J_LPC in [{mp.nstr(mp.mpf(J_star_iv.a.a), 16)}, {mp.nstr(mp.mpf(J_star_iv.b.b), 16)}] (width = {float(J_star_iv.delta.b):.3e})", file=sys.stderr, flush=True)

    # Step 4: Nondegeneracy & stability verification in 30-digit mpmath.iv on B
    V_iv = [
        iv.mpf(z0_fracs[4].numerator) / iv.mpf(z0_fracs[4].denominator) + K_off_iv[4],
        iv.mpf(1),
        iv.mpf(z0_fracs[5].numerator) / iv.mpf(z0_fracs[5].denominator) + K_off_iv[5],
    ]

    # (a) Simple Floquet multiplier lambda_1 = 1 and transverse stability |lambda_2|, |lambda_3| < 1
    s_iv = DP_iv[0][0] + DP_iv[1][1] + DP_iv[2][2] - iv.mpf(1)
    det_iv = (
        DP_iv[0][0] * (DP_iv[1][1] * DP_iv[2][2] - DP_iv[1][2] * DP_iv[2][1])
        - DP_iv[0][1] * (DP_iv[1][0] * DP_iv[2][2] - DP_iv[1][2] * DP_iv[2][0])
        + DP_iv[0][2] * (DP_iv[1][0] * DP_iv[2][1] - DP_iv[1][1] * DP_iv[2][0])
    )
    s_ub = abs(s_iv).b
    p_ub = abs(det_iv).b
    rho_max_iv = (iv.mpf(s_ub) + iv.sqrt(iv.mpf(s_ub) ** 2 + 4 * iv.mpf(p_ub))) / 2
    assert rho_max_iv.b < 1, f"Transverse stability failed: rho_max={rho_max_iv.b}"

    # (b) Left eigenvector w*: solve L w = [0, 1, 0]^T via 3x3 Neumann bound in mpmath.iv
    L_iv = [
        [DP_iv[0][0] - 1, DP_iv[1][0], DP_iv[2][0]],
        [V_iv[0], V_iv[1], V_iv[2]],
        [DP_iv[0][2], DP_iv[1][2], DP_iv[2][2] - 1],
    ]
    Lm_f = np.array([[float(L_iv[i][j].mid) for j in range(3)] for i in range(3)])
    Linv_f = np.linalg.inv(Lm_f)
    Linv_iv = [[iv.mpf(float(Linv_f[i, j])) for j in range(3)] for i in range(3)]
    e1_iv = [iv.mpf(0), iv.mpf(1), iv.mpf(0)]
    w0_iv = [Linv_iv[i][1] for i in range(3)]
    res_L = [e1_iv[i] - sum(L_iv[i][j] * w0_iv[j] for j in range(3)) for i in range(3)]
    Lres = [sum(Linv_iv[i][j] * res_L[j] for j in range(3)) for i in range(3)]
    ImLL = [
        [(iv.mpf(1) if i == j else iv.mpf(0)) - sum(Linv_iv[i][k] * L_iv[k][j] for k in range(3)) for j in range(3)]
        for i in range(3)
    ]
    eta_L = max(sum(abs(ImLL[i][j]).b for j in range(3)).b for i in range(3)).b
    assert eta_L < iv.mpf("0.5")
    w_err = (max(abs(Lres[i]).b for i in range(3)) / (iv.mpf(1) - eta_L)).b
    W_iv = [w0_iv[i] + iv.mpf([-w_err, w_err]) for i in range(3)]

    # (c) Transversality in J: b = w*^T (dP/dJ)(x*, J*) > 0
    b_iv = sum(W_iv[i] * dPJ_iv[i] for i in range(3))
    assert b_iv.a > 0, f"Transversality failed: b in [{b_iv.a}, {b_iv.b}]"

    # (d) Nonzero quadratic normal-form coefficient: a = (1/2) w*^T D^2P(x*, J*)[v*, v*] < 0
    d2vv_iv = [sum(D2P_iv[i][j] * V_iv[j] for j in range(3)) for i in range(3)]
    a_iv = sum(W_iv[i] * d2vv_iv[i] for i in range(3)) / 2
    assert a_iv.b < 0, f"Quadratic nondegeneracy failed: a in [{a_iv.a}, {a_iv.b}]"

    print(
        f"[4/4] Nondegeneracy PASSED: |lam2|,|lam3| <= {float(rho_max_iv.b):.3e} < 1, "
        f"b in [{float(b_iv.a):.6f}, {float(b_iv.b):.6f}] > 0, "
        f"a in [{float(a_iv.a):.6f}, {float(a_iv.b):.6f}] < 0 (total {time.time() - t0:.1f}s)",
        file=sys.stderr,
        flush=True,
    )

    # Convert [J_star_iv.a, J_star_iv.b] to clean outward-rounded exact decimal strings (10^-12 grid)
    scale = 10**12
    lo_int = int(mp.floor(mp.mpf((J_star_iv.a * scale).a)))
    hi_int = int(mp.ceil(mp.mpf((J_star_iv.b * scale).b)))
    assert iv.mpf(lo_int) / scale <= J_star_iv.a and J_star_iv.b <= iv.mpf(hi_int) / scale
    lo_str = f"{lo_int // scale}.{lo_int % scale:012d}"
    hi_str = f"{hi_int // scale}.{hi_int % scale:012d}"
    assert Fraction(6) < Fraction(lo_str) < Fraction(hi_str) < Fraction(65, 10)
    return lo_str, hi_str


def main():
    lo_str, hi_str = certify_hh_fold()
    print(json.dumps({"interval": [lo_str, hi_str]}))


if __name__ == "__main__":
    main()
