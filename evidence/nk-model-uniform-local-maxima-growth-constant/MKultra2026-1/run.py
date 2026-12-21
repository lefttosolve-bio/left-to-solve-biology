"""Certified enclosure for the Gaussian K=1 NK local-maxima growth constant
(https://lefttosolve.com).

Prints ONE JSON line last: {"interval": ["lo", "hi"]} with exact rational endpoints.
Uses mpmath arbitrary-precision interval arithmetic (mpmath.iv) with explicit outward
padding, composite 6-point Gauss-Legendre quadrature with Cauchy-disk remainder bounds,
Weyl spectral perturbation via the iterated Nystrom Gram operator on [-M, M], and a
Hilbert-Schmidt tail truncation bound on R \\ [-M, M].
"""
import json
from fractions import Fraction
import mpmath as mp
from mpmath import iv
import numpy as np

mp.mp.dps = 60
iv.dps = 60
PAD = mp.mpf("1e-52")


def lo_mp(x):
    return mp.mpf(x.a) if isinstance(x, iv.mpf) else mp.mpf(x)


def hi_mp(x):
    return mp.mpf(x.b) if isinstance(x, iv.mpf) else mp.mpf(x)


def safe_erf_iv(x_iv):
    """Rigorous interval enclosure of erf(x) using strict monotonicity on R."""
    return iv.mpf([mp.erf(lo_mp(x_iv)) - PAD, mp.erf(hi_mp(x_iv)) + PAD])


def safe_exp_iv(x_iv):
    """Rigorous interval enclosure of exp(x) using strict monotonicity on R."""
    lo = mp.exp(lo_mp(x_iv)) - PAD
    if lo < 0:
        lo = mp.mpf("0")
    return iv.mpf([lo, mp.exp(hi_mp(x_iv)) + PAD])


def gauss_legendre_6_iv():
    """Exact 6-point Gauss-Legendre nodes and weights on [-1, 1] enclosed in iv."""
    roots_u = sorted(
        r.real for r in mp.polyroots([mp.mpf(231), mp.mpf(-315), mp.mpf(105), mp.mpf(-5)])
    )
    nodes = []
    weights = []
    for sgn, idx in [(-1, 2), (-1, 1), (-1, 0), (1, 0), (1, 1), (1, 2)]:
        x = sgn * mp.sqrt(roots_u[idx])
        dp = (1386 * x**5 - 1260 * x**3 + 210 * x) / 16
        w = 2 / ((1 - x**2) * dp**2)
        nodes.append(iv.mpf([x - PAD, x + PAD]))
        weights.append(iv.mpf([w - PAD, w + PAD]))
    return nodes, weights


def enclosure():
    """Compute rigorous rational lower and upper bounds on lambda_1^{Gaussian} (K=1)."""
    M = 11
    K_panels = 50
    M_iv = iv.mpf(M)
    H = 2 * M_iv / K_panels
    gl_x, gl_w = gauss_legendre_6_iv()
    N = K_panels * 6

    xs = []
    sqrt_ws = []
    exp_part = []
    inv_sqrt_2pi = 1 / iv.sqrt(2 * iv.pi)
    for k in range(K_panels):
        mid = -M_iv + (k + iv.mpf("0.5")) * H
        half_H = H / 2
        for q in range(6):
            x = mid + half_H * gl_x[q]
            w = half_H * gl_w[q]
            xs.append(x)
            sqrt_ws.append(iv.sqrt(w))
            exp_part.append(safe_exp_iv(-(x * x) / 4))

    # Symmetric Hilbert-Schmidt kernel p_bar(x, y) = (2*pi)^(-1/2) exp(-(x^2+y^2)/4) Phi((x+y)/sqrt(2))
    # Note Phi((x+y)/sqrt(2)) = 0.5 * (1 + erf((x+y)/2)).
    half = iv.mpf("0.5")
    A_iv = [[None] * N for _ in range(N)]
    A_flt = np.zeros((N, N), dtype=np.float64)
    for i in range(N):
        ci = sqrt_ws[i] * inv_sqrt_2pi * exp_part[i]
        for j in range(i, N):
            cj = sqrt_ws[j] * exp_part[j]
            val = ci * cj * half * (1 + safe_erf_iv((xs[i] + xs[j]) / 2))
            A_iv[i][j] = val
            A_iv[j][i] = val
            aval = float(val.mid)
            A_flt[i, j] = aval
            A_flt[j, i] = aval

    # Approximate positive Perron vector v of A_flt (used strictly as positive test weights)
    v = np.ones(N, dtype=np.float64)
    for _ in range(80):
        v = A_flt @ v
        v /= np.max(v)
    assert np.all(v > 0)
    v_iv = [iv.mpf(str(float(x))) for x in v]

    # Discrete Collatz-Wielandt enclosure for the symmetric positive matrix A:
    # min_i (A v)_i / v_i <= lambda_max(A) <= max_i (A v)_i / v_i
    mu_lo = iv.mpf("1e9")
    mu_hi = iv.mpf("0")
    for i in range(N):
        s = iv.mpf("0")
        for j in range(N):
            s += A_iv[i][j] * v_iv[j]
        ratio = s / v_iv[i]
        if lo_mp(ratio) < lo_mp(mu_lo):
            mu_lo = ratio
        if hi_mp(ratio) > hi_mp(mu_hi):
            mu_hi = ratio
    assert lo_mp(mu_lo) > 0

    # Explicit 1D 6-point Gauss-Legendre remainder bound for z -> p_bar(x, z) * p_bar(z, y):
    # On |zeta - z| <= 1 in C (z in R), Re(-zeta^2/2) <= 1/2 and |Phi((zeta+x)/2)| <= 1/2 + e^{1/4}/2 < 1.2,
    # so |d^12/dz^12 [p_bar(x,z) p_bar(z,y)]| <= 12! * (e^{1/2}/(2*pi)) * 1.44 < 0.38 * 12!.
    # Peano constant for 6-pt GL on [-1, 1] is 2 * (6!)^4 / ((12!)^3 * 13); 12! cancels cleanly:
    f6 = mp.factorial(6)
    f12 = mp.factorial(12)
    H_up = hi_mp(H)
    eps2 = (2 * mp.mpf(M)) * ((H_up / 2) ** 12) * (mp.mpf("0.76") * (f6**4)) / ((f12**2) * 13)

    # By Weyl's perturbation theorem on the iterated operator T_bar_M^2 and Gram matrix B_{kl} = sqrt(w_k w_l) p_bar^{(2)}(x_k, x_l):
    #   |<u, T_bar_M^2 u> - <u, K_N u>| <= 2*M * eps2 * ||u||_2^2
    #   ||B - A^2||_2 <= ||B - A^2||_F <= (sum_k w_k) * eps2 = 2*M * eps2
    # Hence |lambda_1(T_bar_M)^2 - lambda_max(A)^2| <= 4*M * eps2.
    err_sq = 4 * mp.mpf(M) * eps2
    lam_M_lo_sq = lo_mp(mu_lo * mu_lo) - err_sq
    lam_M_hi_sq = hi_mp(mu_hi * mu_hi) + err_sq
    assert lam_M_lo_sq > 0
    lam_M_lo = mp.sqrt(lam_M_lo_sq)
    lam_M_hi = mp.sqrt(lam_M_hi_sq)

    # Hilbert-Schmidt tail truncation bound on R \ [-M, M]:
    # ||T_bar - T_bar_M||_HS <= sqrt(2 * erfc(M / sqrt(2))), with erfc(z) <= exp(-z^2) / (z * sqrt(pi)).
    inv_sqrt2 = 1 / iv.sqrt(2)
    z_tail = M_iv * inv_sqrt2
    erfc_hi = safe_exp_iv(-(z_tail * z_tail)) / (z_tail * iv.sqrt(iv.pi))
    err_tail = hi_mp(iv.sqrt(2 * erfc_hi))

    total_lo = lam_M_lo
    total_hi = lam_M_hi + err_tail

    # Round outward to exact decimal fractions with denominator 10^12
    D = 10**12
    lo_frac = Fraction(int(mp.floor(total_lo * D)), D)
    hi_frac = Fraction(int(mp.ceil(total_hi * D)), D)
    assert lo_frac < hi_frac
    assert hi_frac - lo_frac <= Fraction(1, 10**6)
    return lo_frac, hi_frac


if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [str(lo), str(hi)]}))
