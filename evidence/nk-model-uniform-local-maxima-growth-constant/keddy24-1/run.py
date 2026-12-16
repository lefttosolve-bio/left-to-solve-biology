#!/usr/bin/env python3
"""Certified bounds for Kauffman's NK model local-maxima growth constants (K=1):
1. Main target (claimed in stdout): Gaussian K=1 growth constant lambda_2^AN
   certified to width < 1e-6 via Temple's inequality, Hilbert-Schmidt tail
   truncation on [-7.7, 7.7], and composite Simpson quadrature in mpmath.iv.
2. Warm-up (reported to stderr): Uniform K=1 growth constant lambda_1
   certified to width 1e-20 via exact rational Collatz-Wielandt + Bernstein
   positivity in fractions.Fraction.
"""
import json
import math
import sys
from fractions import Fraction
from math import comb
import numpy as np
import mpmath as mp


def certify_uniform_k1():
    """Certify uniform K=1 growth constant lambda_1 in exact rational arithmetic."""
    mp.mp.dps = 40

    def poly_T_mp(c):
        deg = len(c) - 1
        out = [mp.mpf(0)] * (deg + 4)

        def add_1mx(coef, x_pow, m):
            for j in range(m + 1):
                out[x_pow + j] += coef * comb(m, j) * ((-1) ** j)

        for k, ck in enumerate(c):
            if ck == 0:
                continue
            add_1mx(ck / (2 * (k + 1)), 2, k + 1)
            add_1mx(ck / (k + 2), 1, k + 2)
            add_1mx(ck / (2 * (k + 3)), 0, k + 3)
            out[0] += ck * mp.mpf(-1) / (k + 1)
            out[1] += ck * mp.mpf(2) / (k + 1)
            out[2] += ck * mp.mpf(-1) / (2 * (k + 1))
            add_1mx(ck / (k + 1), 0, k + 1)
            add_1mx(-2 * ck / (k + 1), 1, k + 1)
            add_1mx(ck / (2 * (k + 1)), 2, k + 1)
            out[0] += ck * mp.mpf(2) / (k + 2)
            out[1] += ck * mp.mpf(-1) / (k + 2)
            add_1mx(-2 * ck / (k + 2), 0, k + 2)
            add_1mx(ck / (k + 2), 1, k + 2)
            out[0] += ck * mp.mpf(-1) / (2 * (k + 3))
            add_1mx(ck / (2 * (k + 3)), 0, k + 3)
        return out

    def poly_T_frac(c):
        deg = len(c) - 1
        out = [Fraction(0)] * (deg + 4)

        def add_1mx(coef, x_pow, m):
            for j in range(m + 1):
                out[x_pow + j] += coef * comb(m, j) * ((-1) ** j)

        for k, ck in enumerate(c):
            if ck == 0:
                continue
            add_1mx(ck * Fraction(1, 2 * (k + 1)), 2, k + 1)
            add_1mx(ck * Fraction(1, k + 2), 1, k + 2)
            add_1mx(ck * Fraction(1, 2 * (k + 3)), 0, k + 3)
            out[0] += ck * Fraction(-1, k + 1)
            out[1] += ck * Fraction(2, k + 1)
            out[2] += ck * Fraction(-1, 2 * (k + 1))
            add_1mx(ck * Fraction(1, k + 1), 0, k + 1)
            add_1mx(ck * Fraction(-2, k + 1), 1, k + 1)
            add_1mx(ck * Fraction(1, 2 * (k + 1)), 2, k + 1)
            out[0] += ck * Fraction(2, k + 2)
            out[1] += ck * Fraction(-1, k + 2)
            add_1mx(ck * Fraction(-2, k + 2), 0, k + 2)
            add_1mx(ck * Fraction(1, k + 2), 1, k + 2)
            out[0] += ck * Fraction(-1, 2 * (k + 3))
            add_1mx(ck * Fraction(1, 2 * (k + 3)), 0, k + 3)
        return out

    def bernstein_coeffs(a):
        D = len(a) - 1
        b = []
        for j in range(D + 1):
            s = Fraction(0)
            for k in range(min(j, D) + 1):
                if a[k] != 0:
                    s += a[k] * Fraction(comb(j, k), comb(D, k))
            b.append(s)
        return b

    d = 20
    M = d + 1
    nodes = [mp.mpf("0.5") * (1 - mp.cos(mp.pi * (j + mp.mpf("0.5")) / M)) for j in range(M)]
    V = mp.matrix(M, M)
    for i in range(M):
        for j in range(M):
            V[i, j] = nodes[i] ** j
    G = mp.matrix(M, M)
    for k in range(M):
        ek = [mp.mpf(1) if i == k else mp.mpf(0) for i in range(M)]
        Tek = poly_T_mp(ek)
        vals = mp.matrix([sum(Tek[j] * (x ** j) for j in range(len(Tek))) for x in nodes])
        col = mp.lu_solve(V, vals)
        for i in range(M):
            G[i, k] = col[i]

    v = mp.matrix([mp.mpf(1)] + [mp.mpf(0)] * (M - 1))
    for _ in range(30):
        v = G * v
        v = v / v[0]

    c_rat = [Fraction(mp.nstr(v[i], 28)).limit_denominator(10 ** 25) for i in range(M)]
    Th_rat = poly_T_frac(c_rat)
    assert min(bernstein_coeffs(c_rat)) > 0

    lam_est = Th_rat[0] / c_rat[0]
    # Round to 21 decimal places for compact exact endpoints
    scale = 10 ** 20
    lo_int = (lam_est.numerator * scale) // lam_est.denominator
    lo = Fraction(lo_int, scale)
    hi = Fraction(lo_int + 1, scale)

    p_lo = [Th_rat[k] - (lo * c_rat[k] if k < M else 0) for k in range(len(Th_rat))]
    p_hi = [(hi * c_rat[k] if k < M else 0) - Th_rat[k] for k in range(len(Th_rat))]
    assert min(bernstein_coeffs(p_lo)) > 0
    assert min(bernstein_coeffs(p_hi)) > 0
    return f"0.{lo_int:020d}", f"0.{lo_int + 1:020d}"


def leibniz_4(b1, b2, b3):
    """Exact upper bound on |(f1*f2*f3)^(4)| given |f_i^(k)| <= b_i[k] for k=0..4."""
    total = 0.0
    for a in range(5):
        for b in range(5 - a):
            c = 4 - a - b
            coeff = 24 // (math.factorial(a) * math.factorial(b) * math.factorial(c))
            total += coeff * b1[a] * b2[b] * b3[c]
    return total


def certify_gaussian_k1():
    """Certify Gaussian K=1 growth constant lambda_2^AN to width < 1e-6."""
    mp.mp.dps = 25
    iv = mp.iv
    iv.dps = 25

    def erf_iv(z):
        with mp.workdps(30):
            lo = mp.erf(z.a) - mp.mpf("1e-22")
            hi = mp.erf(z.b) + mp.mpf("1e-22")
        return iv.mpf([lo, hi])

    L = 7.7
    M_g = 28
    nd, wt = np.polynomial.legendre.leggauss(M_g)
    xs_g = L * nd
    ws_g = L * wt * np.exp(-0.5 * xs_g ** 2) / np.sqrt(2 * np.pi)
    erf_vec = np.vectorize(math.erf)
    K_g = 0.5 * (1.0 + erf_vec((xs_g[:, None] + xs_g[None, :]) / 2.0))
    S_g = np.sqrt(ws_g)[:, None] * K_g * np.sqrt(ws_g)[None, :]
    _, evecs = np.linalg.eigh(S_g)
    g_nodes = evecs[:, -1] / np.sqrt(ws_g)
    if g_nodes[-1] < 0:
        g_nodes = -g_nodes
    g_nodes /= g_nodes.max()
    c_g_f = g_nodes * ws_g

    xs_iv = [iv.mpf(f"{float(x):.16g}") for x in xs_g]
    cg_iv = [iv.mpf(f"{max(1e-30, float(c)):.16g}") for c in c_g_f]

    N_q = 1200
    L_iv = iv.mpf("7.7")
    h_q = (2 * L_iv) / N_q
    yq_iv = [-L_iv + i * h_q for i in range(N_q + 1)]
    sqrt2 = iv.sqrt(2)
    sqrt2pi = iv.sqrt(2 * iv.pi)

    def phi_iv(z):
        return iv.exp(-z * z / 2) / sqrt2pi

    def Phi_iv(z):
        return (1 + erf_iv(z / sqrt2)) / 2

    def h_eval(x):
        s = iv.mpf(0)
        for xj, cj in zip(xs_iv, cg_iv):
            s += cj * Phi_iv((x + xj) / sqrt2)
        return s

    hy_iv = [h_eval(y) for y in yq_iv]
    phiy_iv = [phi_iv(y) for y in yq_iv]
    sw_iv = [
        iv.mpf(1 if (i == 0 or i == N_q) else (4 if i % 2 == 1 else 2)) * (h_q / 3)
        for i in range(N_q + 1)
    ]
    wy_iv = [sw_iv[i] * phiy_iv[i] * hy_iv[i] for i in range(N_q + 1)]

    # Rigorous derivative bounds for K(x, y) = Phi((x+y)/sqrt(2)) and phi(y):
    # |Phi^(k)(z)| <= [1, 0.399, 0.242, 0.399, 0.550], scaled by (1/sqrt(2))^k
    sum_cg = sum(float(c.b) for c in cg_iv)
    b_K = [1.0, 0.2825, 0.1215, 0.1415, 0.138]
    b_h = [sum_cg * v for v in b_K]
    b_phi = [0.399, 0.242, 0.399, 0.550, 1.197]

    M4_K = leibniz_4(b_K, b_h, b_phi)
    err_TL = (2 * L_iv) * (h_q ** 4) / 180 * iv.mpf(f"{M4_K:.16g}")
    err_TL_iv = iv.mpf([-float(err_TL.b), float(err_TL.b)])

    Thy_iv = [err_TL_iv] * (N_q + 1)
    for i in range(N_q + 1):
        yi = yq_iv[i]
        wyi = wy_iv[i]
        Thy_iv[i] += wyi * Phi_iv((yi + yi) / sqrt2)
        acc_i = iv.mpf(0)
        for j in range(i + 1, N_q + 1):
            Kij = Phi_iv((yi + yq_iv[j]) / sqrt2)
            acc_i += wy_iv[j] * Kij
            Thy_iv[j] += wyi * Kij
        Thy_iv[i] += acc_i

    # Bounds on h(y)^2 * phi(y), h(y) * (T_L h)(y) * phi(y), and (T_L h - mu h)^2 * phi(y)
    # Since |T_L h^(k)| <= sum_cg * b_K[k] = b_h[k], same bounds hold for T_L h!
    M4_hh = leibniz_4(b_h, b_h, b_phi)
    err_hh = (2 * L_iv) * (h_q ** 4) / 180 * iv.mpf(f"{M4_hh:.16g}")
    err_hh_iv = iv.mpf([-float(err_hh.b), float(err_hh.b)])

    norm_h2 = err_hh_iv
    dot_hTh = err_hh_iv
    for i in range(N_q + 1):
        w_phi = sw_iv[i] * phiy_iv[i]
        norm_h2 += w_phi * hy_iv[i] * hy_iv[i]
        dot_hTh += w_phi * hy_iv[i] * Thy_iv[i]

    mu = dot_hTh / norm_h2
    mu_hi = float(mu.b)
    b_g = [(1.0 + mu_hi) * v for v in b_h]
    M4_gg = leibniz_4(b_g, b_g, b_phi)
    err_gg = (2 * L_iv) * (h_q ** 4) / 180 * iv.mpf(f"{M4_gg:.16g}")
    err_gg_iv = iv.mpf([-float(err_gg.b), float(err_gg.b)])

    res2 = err_gg_iv
    for i in range(N_q + 1):
        diff = Thy_iv[i] - mu * hy_iv[i]
        res2 += sw_iv[i] * phiy_iv[i] * diff * diff

    r2 = iv.mpf([max(mp.mpf(0), res2.a), res2.b]) / norm_h2
    # ||T_L||_HS^2 <= ||T||_HS^2 = E[Phi((X+Y)/sqrt(2))^2] = 1/3 => lambda_2(T_L) <= sqrt(1/3 - mu^2)
    lam2_max = iv.sqrt(iv.mpf(1) / 3 - mu * mu)
    assert float(mu.a) > float(lam2_max.b)
    temple_err = r2 / (mu - lam2_max)
    tail_hs = mp.sqrt(2 * mp.erfc(mp.mpf("7.7") / mp.sqrt(2)))

    lo = mu.a
    hi = (mu + temple_err).b + tail_hs
    lo_val = lo.a if hasattr(lo, "a") else lo
    hi_val = hi.b if hasattr(hi, "b") else hi
    lo_dec = f"{float(lo_val):.12f}"
    if mp.mpf(lo_dec) > lo_val:
        lo_dec = f"{float(lo_val) - 1e-12:.12f}"
    hi_dec = f"{float(hi_val):.12f}"
    if mp.mpf(hi_dec) < hi_val:
        hi_dec = f"{float(hi_val) + 1e-12:.12f}"
    return lo_dec, hi_dec


def main():
    u_lo, u_hi = certify_uniform_k1()
    print(f"Warm-up (Uniform K=1): [{u_lo}, {u_hi}]", file=sys.stderr)
    g_lo, g_hi = certify_gaussian_k1()
    print(f"Main (Gaussian K=1): [{g_lo}, {g_hi}]", file=sys.stderr)
    print(json.dumps({"interval": [g_lo, g_hi]}))


if __name__ == "__main__":
    main()
