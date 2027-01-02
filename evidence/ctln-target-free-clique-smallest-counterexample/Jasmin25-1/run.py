#!/usr/bin/env python3
"""Exact uniform 2D open-square certification of the minimal CTLN non-clique
counterexample size around the standard parameters (eps, delta) = (1/4, 1/2).

Theorem certified by this script:
  Let s = 1/eps - 1 and t = 1 + delta/eps, so (eps, delta) = (1/4, 1/2) is
  (s, t) = (3, 3), and let B_rho = [3 - rho, 3 + rho]^2 with rho = 173/20000
  (matching PR #253's existence square; 3.875x wider radius / 15.0x larger area
  than PR #1570's 1/448, and 141.7x wider radius / 20,085x larger area than
  PR #266's 1/16384).
  Every (s, t) in B_rho lies strictly inside the legal CTLN parameter range
  delta > 0, 0 < eps < delta/(1 + delta).
  1. Positive control (n = 9): The 9-neuron non-clique digraph with missing-arc
     row masks (160, 24, 290, 128, 320, 130, 10, 272, 10) has a strictly positive,
     Hurwitz-stable full-support fixed point at EVERY (s, t) in B_rho (certified
     via exact rational Bernstein polynomials).
  2. Uniform exclusion (2 <= n <= 8): NO loopless non-clique digraph on
     2 <= n <= 8 vertices has a strictly positive, Hurwitz-stable full-support
     fixed point at ANY (s, t) in B_rho.
  Consequently, n_min(eps, delta) = 9 uniformly everywhere on the 2D closed
  square |s - 3| <= 173/20000, |t - 3| <= 173/20000 (and in particular at (1/4, 1/2)).

Soundness:
  - Every pruning step is mathematically sound. Floating-point arithmetic is used
    ONLY for outward-widened pre-filters (with explicit rounding guards) or as an
    untrusted witness proposer (proposing approximate inverses Y, Perron vectors v,
    and Rouche disk centers z0).
  - Every exclusion is certified in exact integer / int64 (with strict overflow
    guards) or exact Python Fraction arithmetic:
      * Exact integer Krawczyk/Rump nonsingularity + Bareiss det < 0 on Hurwitz minors;
      * Exact Fraction Rump + exact Fraction Rouche disk certificates for cost 19..21;
      * Exact Fraction 1D Bernstein equilibrium-positivity and Hurwitz certificates
        (with recursive box subdivision) for all remaining boundary survivors and
        for the n = 9 positive control.

Compatible with Python 3.9-3.13 and numpy.
"""
import json
import math
import os
import sys
import time
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np

RHO = F(173, 20000)
WITNESS_RHO = F(173, 20000)
RUMP_SCALE = 1024
POP8 = [bin(i).count("1") for i in range(256)]
POP8_ARR = np.array(POP8, dtype=np.uint8)
HAS_BITWISE_COUNT = hasattr(np, "bitwise_count")


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def popcnt_u8(arr):
    if HAS_BITWISE_COUNT:
        return np.bitwise_count(arr)
    return POP8_ARR[arr]


def popcnt_u64(arr):
    if HAS_BITWISE_COUNT:
        return np.bitwise_count(arr)
    b = arr.view(np.uint8).reshape(-1, 8)
    return POP8_ARR[b].sum(axis=1, dtype=np.uint16)


# ============================================================================
# Exact integer & Fraction linear algebra, interpolation, and 1D Bernstein
# ============================================================================
def bareiss_det_int(matrix):
    """Exact fraction-free Bareiss determinant over Python integers."""
    a = [list(row) for row in matrix]
    n = len(a)
    prev = 1
    sign = 1
    for i in range(n - 1):
        if a[i][i] == 0:
            piv = next((k for k in range(i + 1, n) if a[k][i] != 0), None)
            if piv is None:
                return 0
            a[i], a[piv] = a[piv], a[i]
            sign = -sign
        pv = a[i][i]
        ai = a[i]
        for k in range(i + 1, n):
            ak = a[k]
            aki = ak[i]
            for j in range(i + 1, n):
                num = pv * ak[j] - aki * ai[j]
                ak[j], rem = divmod(num, prev)
                assert rem == 0
        prev = pv
    return sign * a[-1][-1]


def det_frac(matrix):
    """Exact determinant over Fraction via Gaussian elimination with pivoting."""
    a = [[F(x) for x in row] for row in matrix]
    n = len(a)
    sign = 1
    prod = F(1)
    for i in range(n):
        piv = next((r for r in range(i, n) if a[r][i] != 0), None)
        if piv is None:
            return F(0)
        if piv != i:
            a[i], a[piv] = a[piv], a[i]
            sign = -sign
        pv = a[i][i]
        prod *= pv
        for r in range(i + 1, n):
            if a[r][i] != 0:
                q = a[r][i] / pv
                for c in range(i + 1, n):
                    a[r][c] -= q * a[i][c]
    return prod * sign


def inv_frac(matrix):
    """Exact inverse of an invertible Fraction matrix, or None if singular."""
    n = len(matrix)
    aug = [
        [F(matrix[i][j]) for j in range(n)] + [F(1 if i == j else 0) for j in range(n)]
        for i in range(n)
    ]
    for i in range(n):
        piv = next((r for r in range(i, n) if aug[r][i] != 0), None)
        if piv is None:
            return None
        if piv != i:
            aug[i], aug[piv] = aug[piv], aug[i]
        pv = aug[i][i]
        for c in range(i, 2 * n):
            aug[i][c] /= pv
        for r in range(n):
            if r != i and aug[r][i] != 0:
                q = aug[r][i]
                for c in range(i, 2 * n):
                    aug[r][c] -= q * aug[i][c]
    return [row[n:] for row in aug]


def poly_eval(p, x):
    acc = F(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_mul(p, q):
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if b:
                    out[i + j] += a * b
    return poly_trim(out)


def interpolate_newton_01(vals):
    """Exact polynomial p(x) in Fraction[x] interpolating p(j) = vals[j] for j = 0..d."""
    d = len(vals) - 1
    diffs = [F(v) for v in vals]
    newton = []
    for _ in range(d + 1):
        newton.append(diffs[0])
        diffs = [diffs[i + 1] - diffs[i] for i in range(len(diffs) - 1)]
    poly = [F(0)] * (d + 1)
    basis = [F(1)]
    fact = 1
    for k in range(d + 1):
        if k > 0:
            fact *= k
            nb = [F(0)] * (len(basis) + 1)
            for i, c in enumerate(basis):
                nb[i] -= c * (k - 1)
                nb[i + 1] += c
            basis = nb
        fac = newton[k] / fact
        for i, c in enumerate(basis):
            poly[i] += fac * c
    return poly_trim(poly)


@lru_cache(maxsize=256)
def monomial_to_bernstein(deg, a, b):
    """Exact transformation matrix from monomial basis on [a, b] to Bernstein basis."""
    den = [comb(deg, j) for j in range(deg + 1)]
    return tuple(
        tuple(
            sum(
                F(comb(k, j) * comb(i, j), den[j]) * (a ** (i - j)) * ((b - a) ** j)
                for j in range(min(k, i) + 1)
            )
            for i in range(deg + 1)
        )
        for k in range(deg + 1)
    )


def bernstein_coeffs(p, a, b):
    p = poly_trim(p)
    deg = len(p) - 1
    mat = monomial_to_bernstein(deg, a, b)
    return [sum(m * c for m, c in zip(row, p)) for row in mat]


def poly_strictly_positive_on(p, a, b, depth=0):
    """Certify p(x) > 0 for ALL x in [a, b] via exact rational Bernstein subdivision."""
    p = poly_trim(p)
    if poly_eval(p, a) <= 0 or poly_eval(p, b) <= 0:
        return False
    bc = bernstein_coeffs(p, a, b)
    if min(bc) > 0:
        return True
    if depth >= 14:
        return False
    mid = (a + b) / 2
    return poly_strictly_positive_on(p, a, mid, depth + 1) and poly_strictly_positive_on(
        p, mid, b, depth + 1
    )


def poly_nonpositive_on(p, a, b, depth=0):
    """Certify p(x) <= 0 for ALL x in [a, b] via exact rational Bernstein subdivision."""
    p = poly_trim(p)
    if poly_eval(p, a) > 0 or poly_eval(p, b) > 0:
        return False
    bc = bernstein_coeffs(p, a, b)
    if max(bc) <= 0:
        return True
    if depth >= 14:
        return False
    mid = (a + b) / 2
    return poly_nonpositive_on(p, a, mid, depth + 1) and poly_nonpositive_on(
        p, mid, b, depth + 1
    )


# ============================================================================
# Batched exact-int64 Krawczyk/Rump + Bareiss certification of det(A + D) < 0
# ============================================================================
def batch_certify_hurwitz_neg_int(c_int, c_rad_num, n, S=RUMP_SCALE):
    """Given exact integer characteristic coefficients c_int (shape (B, n+1)) at (3, 3)
    and exact integer radius numerators c_rad_num (shape (B, n+1)) such that
      |c_k(s', t_min) - c_int[k]| <= c_rad_num[k] / S  for ALL s' in [s_lo, s_hi],
    returns boolean array `certified` of length B.

    Whenever certified[b] is True, it is 100% EXACTLY PROVED (using exact int64 arithmetic
    with strict overflow guards and exact Bareiss integer determinants) that for some
    Hurwitz minor h in 2..n-1, det(H_h(s', t_min)) < 0 for EVERY s' in [s_lo, s_hi].
    """
    B = c_int.shape[0]
    certified = np.zeros(B, dtype=bool)
    if B == 0:
        return certified
    remaining = np.arange(B, dtype=np.int64)

    for h in range(2, n):
        if len(remaining) == 0:
            break
        C_sub = c_int[remaining]
        R_sub = c_rad_num[remaining]
        m_cnt = len(remaining)
        A_int = np.zeros((m_cnt, h, h), dtype=np.int64)
        R_num = np.zeros((m_cnt, h, h), dtype=np.int64)
        for i in range(h):
            for j in range(h):
                idx = 2 * j + 1 - i
                if 0 <= idx <= n:
                    A_int[:, i, j] = C_sub[:, idx]
                    R_num[:, i, j] = R_sub[:, idx]

        A_f = A_int.astype(np.float64)
        dets_f = np.linalg.det(A_f)
        neg_loc = np.nonzero(dets_f < 0.0)[0]
        if len(neg_loc) == 0:
            continue

        Ac_f = A_f[neg_loc]
        Ac_int = A_int[neg_loc]
        Rc = R_num[neg_loc]
        try:
            Yf = np.linalg.inv(Ac_f)
        except np.linalg.LinAlgError:
            ok_idx = []
            Y_list = []
            for ii in range(len(neg_loc)):
                try:
                    Y_list.append(np.linalg.inv(Ac_f[ii]))
                    ok_idx.append(ii)
                except np.linalg.LinAlgError:
                    pass
            if not ok_idx:
                continue
            ok_idx = np.array(ok_idx, dtype=np.int64)
            neg_loc = neg_loc[ok_idx]
            Ac_int = Ac_int[ok_idx]
            Rc = Rc[ok_idx]
            Yf = np.stack(Y_list, axis=0)

        # Untrusted float proposal of positive Perron scaling vector v
        Mf = np.abs(Yf) @ (Rc.astype(np.float64) / float(S))
        vf = np.ones((len(neg_loc), h), dtype=np.float64)
        for _ in range(12):
            vf = np.einsum("bij,bj->bi", Mf, vf) + 1e-12
            vf /= np.max(vf, axis=1, keepdims=True)
        ratio = np.einsum("bij,bj->bi", Mf, vf) / vf
        good = np.max(ratio, axis=1) < 0.99
        if not good.any():
            continue

        neg_loc = neg_loc[good]
        Ac_int = Ac_int[good]
        Rc = Rc[good]
        Yf = Yf[good]
        v_int = np.maximum(1, np.rint(vf[good] * 256.0).astype(np.int64))

        # Exact int64 overflow-guarded Krawczyk/Rump verification:
        # Choose per-row power-of-2 integer scale M_i <= 2^28 so |Y_int| <= 2^18.
        max_A = np.max(np.abs(Ac_int), axis=(1, 2))
        max_R = np.max(Rc, axis=(1, 2))
        row_max_Y = np.max(np.abs(Yf), axis=2)
        with np.errstate(divide="ignore"):
            shifts = np.floor(16.0 - np.log2(np.maximum(row_max_Y, 1e-30))).astype(np.int64)
        shifts = np.clip(shifts, 0, 28)
        M_arr = (1 << shifts).astype(np.int64)
        Y_int = np.rint(Yf * M_arr[:, :, None].astype(np.float64)).astype(np.int64)

        safe = (
            (max_A < (1 << 24))
            & (max_R < (1 << 24))
            & (np.max(np.abs(Y_int), axis=(1, 2)) <= (1 << 18))
            & (np.max(v_int, axis=1) <= 256)
        )
        if not safe.any():
            continue
        neg_loc = neg_loc[safe]
        Ac_int = Ac_int[safe]
        Rc = Rc[safe]
        M_arr = M_arr[safe]
        Y_int = Y_int[safe]
        v_int = v_int[safe]

        # Guaranteed no int64 overflow: |Y_int @ Ac_int| <= h * 2^18 * 2^24 < 2^45 << 2^63
        YA = np.einsum("bik,bkj->bij", Y_int, Ac_int)
        eye = np.eye(h, dtype=np.int64)[None, :, :]
        E_int = np.abs(M_arr[:, :, None] * eye - YA)
        YR = np.einsum("bik,bkj->bij", np.abs(Y_int), Rc)
        # Filter BEFORE multiplying by S=1024 and v_int<=256 so lhs < h * 256 * (2^46 + 2^46) < 2^58 << 2^63!
        ok_e = (np.max(E_int, axis=(1, 2)) < (1 << 36)) & (np.max(YR, axis=(1, 2)) < (1 << 46))
        if not ok_e.any():
            continue
        neg_loc = neg_loc[ok_e]
        Ac_int = Ac_int[ok_e]
        M_arr = M_arr[ok_e]
        E_int = E_int[ok_e]
        YR = YR[ok_e]
        v_int = v_int[ok_e]

        lhs = np.einsum("bij,bj->bi", S * E_int + YR, v_int)
        rhs = S * M_arr * v_int
        ok_rump = np.all(lhs < rhs, axis=1)
        if not ok_rump.any():
            continue

        # Exact Bareiss integer det(Ac_int) < 0 confirmation for every Krawczyk/Rump-certified matrix
        newly_cert = []
        for pos in np.nonzero(ok_rump)[0].tolist():
            if bareiss_det_int(Ac_int[pos].tolist()) < 0:
                certified[remaining[neg_loc[pos]]] = True
                newly_cert.append(neg_loc[pos])
        if newly_cert:
            keep = np.ones(len(remaining), dtype=bool)
            keep[newly_cert] = False
            remaining = remaining[keep]
    return certified


def _eq_nonpos_interval(N_int, t_lo, t_hi, n, depth=0, max_depth=3):
    """Exact int64 Krawczyk proof that min_i ((I + t*N)^{-1} 1)_i < 0 for ALL t in [t_lo, t_hi].

    Exact algebra (zero floating-point in bounds, strict overflow guards):
      Write t_mid = p_m / q_t, t_rad = p_r / q_t with common integer denominator q_t.
      Set A_m = q_t * I + p_m * N, so q_t * (I + t*N) = A_m + delta * N with |delta| <= p_r.
      Given integer matrix Y (|Y| <= 2^18) and scalar integer Mg (1 <= Mg <= 2^20):
        qM = q_t * Mg,  E = |qM * I - Y @ A_m|,  P = |Y| @ N,  H = E + p_r * P.
      Then |I - (1/Mg) * Y * (I + t*N)| <= H / qM entrywise for all t in [t_lo, t_hi].
      If alpha = max_i sum_j H_ij < qM, then I + t*N is nonsingular everywhere on [t_lo, t_hi]
      and Mg * ||y(t) - y0||_inf <= max_r (H @ |y0_M|)_r / (qM - alpha), where y0_M = Y @ 1.
      Thus min_i y0_M[i] < 0 and (qM - alpha) * (-min_i y0_M[i]) > max_r (H @ |y0_M|)_r
      certifies y(t) has a strictly negative coordinate for ALL t in [t_lo, t_hi].
    """
    B = len(N_int)
    cert = np.zeros(B, dtype=bool)
    if B == 0:
        return cert
    t_mid = (t_lo + t_hi) / 2
    t_rad = (t_hi - t_lo) / 2
    q_t = math.lcm(t_mid.denominator, t_rad.denominator)
    p_m = int(t_mid * q_t)
    p_r = int(t_rad * q_t)
    if q_t < (1 << 20) and p_m < (1 << 22) and p_r < (1 << 16):
        eye = np.eye(n, dtype=np.int64)
        A_f = eye[None, :, :] + float(t_mid) * N_int
        try:
            Yf = np.linalg.inv(A_f)
            cand = np.arange(B, dtype=np.int64)
        except np.linalg.LinAlgError:
            cl = []
            Yl = []
            for ii in range(B):
                try:
                    Yl.append(np.linalg.inv(A_f[ii]))
                    cl.append(ii)
                except np.linalg.LinAlgError:
                    pass
            if not cl:
                return cert
            cand = np.array(cl, np.int64)
            Yf = np.stack(Yl, axis=0)
        y0_f = np.sum(Yf, axis=2)
        neg = np.min(y0_f, axis=1) < -1e-7
        if neg.any():
            c1 = cand[neg]
            Yf1 = Yf[neg]
            N1 = N_int[c1]
            rmax = np.max(np.abs(Yf1), axis=(1, 2))
            with np.errstate(divide="ignore"):
                shifts = np.clip(
                    np.floor(17.0 - np.log2(np.maximum(rmax, 1e-30))).astype(np.int64), 0, 20
                )
            Mg = (1 << shifts).astype(np.int64)
            Y2 = np.rint(Yf1 * Mg[:, None, None].astype(np.float64)).astype(np.int64)
            okY = (np.max(np.abs(Y2), axis=(1, 2)) <= (1 << 18)) & (Mg <= (1 << 20))
            if okY.any():
                c3 = c1[okY]
                Y3 = Y2[okY]
                Mg3 = Mg[okY]
                N3 = N1[okY]
                # Entries of Am3 <= q_t + p_m < 2^23, |Y3| <= 2^18 => |YA3| <= 8*2^41 = 2^44 << 2^63
                Am3 = q_t * eye[None, :, :] + p_m * N3
                YA3 = np.einsum("bik,bkj->bij", Y3, Am3)
                qM3 = q_t * Mg3  # <= 2^40
                E3 = np.abs(qM3[:, None, None] * eye[None, :, :] - YA3)
                P3 = np.einsum("bik,bkj->bij", np.abs(Y3), N3)  # <= 8*2^18 = 2^21
                ok_h = (np.max(E3, axis=(1, 2)) < (1 << 34)) & (np.max(P3, axis=(1, 2)) < (1 << 22))
                if ok_h.any():
                    c4 = c3[ok_h]
                    Y4 = Y3[ok_h]
                    qM4 = qM3[ok_h]
                    E4 = E3[ok_h]
                    P4 = P3[ok_h]
                    # p_r < 2^16, P4 < 2^22 => p_r * P4 < 2^38; guard H4 < 2^36
                    H4 = E4 + p_r * P4
                    ok_e = np.max(H4, axis=(1, 2)) < (1 << 36)
                    if ok_e.any():
                        c5 = c4[ok_e]
                        Y5 = Y4[ok_e]
                        qM5 = qM4[ok_e]
                        H5 = H4[ok_e]
                        alpha = np.max(np.sum(H5, axis=2), axis=1)  # < 2^39
                        y0_M = np.sum(Y5, axis=2)  # |y0_M| <= 2^21
                        min_y0 = np.min(y0_M, axis=1)
                        # H5 < 2^36, |y0_M| <= 2^21, n <= 8 => err_num < 2^60 << 2^63
                        # (qM5 - alpha) * (-min_y0) < 2^40 * 2^21 = 2^61 << 2^63
                        err_num = np.max(np.einsum("bij,bj->bi", H5, np.abs(y0_M)), axis=1)
                        ok5 = (alpha < qM5) & (min_y0 < 0) & ((qM5 - alpha) * (-min_y0) > err_num)
                        cert[c5[ok5]] = True
    if depth < max_depth and (~cert).any():
        rem_pos = np.nonzero(~cert)[0]
        if depth == 0:
            eye = np.eye(n, dtype=np.int64)
            N_r = N_int[rem_pos]
            maybe = np.zeros(len(rem_pos), dtype=bool)
            for tv in (float(t_lo), float(t_hi), float(t_mid)):
                try:
                    ys = np.sum(np.linalg.inv(eye[None, :, :] + tv * N_r), axis=2)
                    maybe |= np.min(ys, axis=1) < -1e-6
                except np.linalg.LinAlgError:
                    maybe[:] = True
                    break
            rem_pos = rem_pos[maybe]
        if len(rem_pos) > 0:
            ok_l = _eq_nonpos_interval(N_int[rem_pos], t_lo, t_mid, n, depth + 1, max_depth)
            if ok_l.any():
                lp = np.nonzero(ok_l)[0]
                ok_r = _eq_nonpos_interval(N_int[rem_pos[lp]], t_mid, t_hi, n, depth + 1, max_depth)
                cert[rem_pos[lp[ok_r]]] = True
    return cert


def batch_certify_eq_nonpos_int(packed, n, rho, max_depth=3):
    B = len(packed)
    if B == 0:
        return np.zeros(0, dtype=bool)
    raw = packed.view(np.uint8).reshape(-1, 8)[:, :n]
    N_int = ((raw[:, :, None] >> np.arange(n)) & 1).astype(np.int64)
    return _eq_nonpos_interval(N_int, F(3) - rho, F(3) + rho, n, 0, max_depth)


# ============================================================================
# Exact binary-matrix polynomial invariants (u, v) and equilibrium polynomials
# ============================================================================
def faddeev_N_exact(masks, n):
    rows = [[j for j in range(n) if (masks[i] >> j) & 1] for i in range(n)]
    B = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    u = [1]
    v = [n]
    p_cols = [[1] * n]
    for j in range(1, n + 1):
        NB = [[sum(B[m][c] for m in rows[r]) for c in range(n)] for r in range(n)]
        tr = sum(NB[i][i] for i in range(n))
        uj, rem = divmod(tr, j)
        assert rem == 0
        u.append(uj)
        B = [[(uj if r == c else 0) - NB[r][c] for c in range(n)] for r in range(n)]
        if j < n:
            row_sums = [sum(B[r]) for r in range(n)]
            v.append(sum(row_sums))
            p_cols.append(row_sums)
    assert all(B[r][c] == 0 for r in range(n) for c in range(n))
    eq_p = [[F(p_cols[j][i]) for j in range(n)] for i in range(n)]
    eq_d = [F(x) for x in u]
    # Exact identity cross-check at t = 3
    t_chk = F(3)
    d3 = poly_eval(eq_d, t_chk)
    p3 = [poly_eval(eq_p[i], t_chk) for i in range(n)]
    for i in range(n):
        assert p3[i] + t_chk * sum(p3[j] for j in rows[i]) == d3
    return u, v, eq_d, eq_p


def charpoly_affine_in_s(u, v, t_val):
    n = len(u) - 1
    t_pows = [F(1)]
    for _ in range(n):
        t_pows.append(t_pows[-1] * t_val)
    alpha = []
    beta = []
    for k in range(n + 1):
        ak = sum(comb(n - j, k - j) * t_pows[j] * u[j] for j in range(k + 1))
        bk = (
            sum(comb(n - 1 - j, k - 1 - j) * t_pows[j] * v[j] for j in range(k))
            if k >= 1
            else F(0)
        )
        alpha.append(ak)
        beta.append(bk)
    return alpha, beta


def hurwitz_poly_in_s(alpha, beta, h):
    n = len(alpha) - 1
    vals = []
    for s_int in range(h + 2):
        c = [alpha[k] + s_int * beta[k] for k in range(n + 1)]
        H = [[c[2 * j + 1 - i] if 0 <= 2 * j + 1 - i <= n else F(0) for j in range(h)] for i in range(h)]
        vals.append(det_frac(H))
    poly = interpolate_newton_01(vals[: h + 1])
    assert poly_eval(poly, F(h + 1)) == vals[h + 1], "Hurwitz degree mismatch"
    return poly


# ============================================================================
# Part 1: Legal parameter box & 9-neuron positive control
# ============================================================================
def verify_legal_box(rho):
    s_lo = F(3) - rho
    t_lo = F(3) - rho
    assert s_lo > 0 and t_lo > 2 and s_lo * (t_lo - 2) - 1 > 0
    log(f"[legal] Box |s-3|<={rho}, |t-3|<={rho} strictly inside legal CTLN range")


def verify_nine_witness_on_square(rho):
    masks = (160, 24, 290, 128, 320, 130, 10, 272, 10)
    n = 9
    assert any(masks) and all(not ((r >> i) & 1) for i, r in enumerate(masks))
    u, v, eq_d, eq_p = faddeev_N_exact(masks, n)

    a3, b3 = charpoly_affine_in_s(u, v, F(3))
    c33 = [int(a3[k] + 3 * b3[k]) for k in range(n + 1)]
    assert c33 == [1, 36, 90, 678, 1314, 2988, 4593, 4113, 3546, 1729]

    t_lo, t_hi = F(3) - rho, F(3) + rho
    sgn = 1 if poly_eval(eq_d, F(3)) > 0 else -1
    assert poly_strictly_positive_on([sgn * c for c in eq_d], t_lo, t_hi)
    for i in range(n):
        assert poly_strictly_positive_on([sgn * c for c in eq_p[i]], t_lo, t_hi)

    t_max = F(3) + rho
    s_prime_lo = F(3) - rho
    s_prime_hi = (F(3) + rho) ** 2 / (F(3) - rho)
    alpha, beta = charpoly_affine_in_s(u, v, t_max)
    for k in range(1, n + 1):
        assert poly_strictly_positive_on([alpha[k], beta[k]], s_prime_lo, s_prime_hi)
    for h in range(1, n):
        Hh = hurwitz_poly_in_s(alpha, beta, h)
        assert poly_strictly_positive_on(Hh, s_prime_lo, s_prime_hi)
    log(
        f"[witness n=9] Certified strictly positive & Hurwitz-stable everywhere on |s-3|,|t-3|<={rho}"
    )


# ============================================================================
# Part 2: Exact rational exclusion for n = 8, cost >= 19 across ALL of B_rho
# ============================================================================
def exact_cauchy_U(n, cost):
    """Exact integer upper bounds U[m] >= |u_m| = |e_m(N)| for any n x n loopless
    binary matrix N with arcs + rp <= cost (tr(N) = 0, ||N||_F^2 <= cost).
    """
    U = [1, 0, cost // 3]
    for m in range(3, n):
        rhs_sq = F((cost**m) * (n ** (n - m)), (m**m) * ((n - m) ** (n - m)))
        cand = math.isqrt(rhs_sq.numerator // rhs_sq.denominator)
        while F(cand * cand) < rhs_sq:
            cand += 1
        if F(cand * cand) > rhs_sq:
            cand -= 1
        assert F((cand + 1) ** 2) > rhs_sq
        U.append(cand)
    rhs_n_sq = F(cost**n, n**n)
    un = math.isqrt(rhs_n_sq.numerator // rhs_n_sq.denominator)
    while F(un * un) < rhs_n_sq:
        un += 1
    if F(un * un) > rhs_n_sq:
        un -= 1
    assert F((un + 1) ** 2) > rhs_n_sq
    U.append(un)
    return U


def exact_rump_certify_negative(Hm_frac, Hr_frac):
    """100% exact Fraction verification of Rump's theorem."""
    h = len(Hm_frac)
    if det_frac(Hm_frac) >= 0:
        return False
    A_f = np.array([[float(x) for x in row] for row in Hm_frac], dtype=np.float64)
    R_f = np.array([[float(x) for x in row] for row in Hr_frac], dtype=np.float64)
    try:
        invA_f = np.linalg.inv(A_f)
    except np.linalg.LinAlgError:
        return False
    M_f = np.abs(invA_f) @ R_f
    v_f = np.ones(h, dtype=np.float64)
    for _ in range(25):
        v_f = M_f @ v_f + 1e-12
        v_f /= np.max(v_f)
    if float(np.max((M_f @ v_f) / v_f)) >= 0.995:
        return False
    v_int = [max(1, int(round(x * 10000))) for x in v_f]
    invH = inv_frac(Hm_frac)
    if invH is None:
        return False
    for i in range(h):
        lhs = F(0)
        for k in range(h):
            m_ik = sum(abs(invH[i][j]) * Hr_frac[j][k] for j in range(h))
            lhs += m_ik * v_int[k]
        if lhs >= v_int[i]:
            return False
    return True


def exact_sqrt_bounds(q):
    if q == 0:
        return F(0), F(0)
    S = 1 << 32
    scaled = q * (S * S)
    k = math.isqrt(scaled.numerator // scaled.denominator)
    lo = F(k, S)
    hi = F(k + 1, S)
    assert lo * lo <= q <= hi * hi
    return lo, hi


def exact_rouche_certify_unstable(cm_frac, cr_frac):
    """100% exact Fraction verification of Rouche's theorem on D(z0, r) subset {Re > 0}."""
    n = len(cm_frac) - 1
    cm_f = [float(x) for x in cm_frac]
    roots = np.roots(cm_f)
    unstable = [z for z in roots if z.real > 1e-8 and z.imag >= -1e-9]
    if not unstable:
        return False
    unstable.sort(key=lambda z: -z.real)
    for z_f in unstable:
        D = 65536
        u0 = F(max(1, int(round(z_f.real * D))), D)
        v0 = F(int(round(z_f.imag * D)), D)
        zp_re = [F(1)]
        zp_im = [F(0)]
        for _ in range(n):
            zp_re.append(zp_re[-1] * u0 - zp_im[-1] * v0)
            zp_im.append(zp_re[-2] * v0 + zp_im[-1] * u0)
        a_lo = []
        a_hi = []
        for m in range(n + 1):
            re_m = F(0)
            im_m = F(0)
            for k in range(n + 1 - m):
                c_km = cm_frac[k] * comb(n - k, m)
                p = n - k - m
                re_m += c_km * zp_re[p]
                im_m += c_km * zp_im[p]
            lo_m, hi_m = exact_sqrt_bounds(re_m * re_m + im_m * im_m)
            a_lo.append(lo_m)
            a_hi.append(hi_m)
        _, z0_abs_hi = exact_sqrt_bounds(u0 * u0 + v0 * v0)
        for num, den in ((95, 100), (75, 100), (50, 100), (30, 100), (15, 100), (6, 100), (2, 100)):
            r = u0 * F(num, den)
            assert 0 < r < u0
            zr_hi = z0_abs_hi + r
            err = sum(cr_frac[k] * (zr_hi ** (n - k)) for k in range(1, n + 1))
            for m in (1, 2):
                dom = a_lo[m] * (r**m)
                other = sum(a_hi[j] * (r**j) for j in range(n + 1) if j != m)
                if dom > other + err:
                    return True
    return False


# Part 3: Exact rational fallback exclusion for any boundary surviving graph
# ============================================================================
def exact_exclude_graph_on_box(masks, n, t_lo, t_hi, s_lo_box, s_hi_box, depth=0):
    """100% exact Fraction proof that digraph `masks` (size n) has NO strictly positive,
    Hurwitz-stable full-support fixed point at ANY (s, t) in [s_lo_box, s_hi_box] x [t_lo, t_hi].
    """
    u, v, eq_d, eq_p = faddeev_N_exact(masks, n)
    t_mid = (t_lo + t_hi) / 2
    s_p_lo = t_lo * s_lo_box / t_hi
    s_p_hi = s_hi_box
    s_mid = (s_p_lo + s_p_hi) / 2
    s_rad = (s_p_hi - s_p_lo) / 2

    # 1. Equilibrium non-positivity (tiny integer polynomials in t!)
    d_mid = poly_eval(eq_d, t_mid)
    bad_eq = [i for i in range(n) if d_mid * poly_eval(eq_p[i], t_mid) <= 0]
    for i in bad_eq:
        if poly_nonpositive_on(poly_mul(eq_d, eq_p[i]), t_lo, t_hi):
            return True

    # 2. Exact affine charpoly at fixed t = t_lo, s' in [s_p_lo, s_p_hi]
    alpha, beta = charpoly_affine_in_s(u, v, t_lo)
    for k in range(1, n + 1):
        if alpha[k] + s_p_lo * beta[k] <= 0 and alpha[k] + s_p_hi * beta[k] <= 0:
            return True

    # 3. Try fast exact Fraction Rump / Rouche first, then exact Bernstein on H_h(s')
    cm = [alpha[k] + s_mid * beta[k] for k in range(n + 1)]
    cr = [s_rad * abs(beta[k]) for k in range(n + 1)]
    if exact_rouche_certify_unstable(cm, cr):
        return True
    for h in range(2, n):
        Hm = [[cm[2 * j + 1 - i] if 0 <= 2 * j + 1 - i <= n else F(0) for j in range(h)] for i in range(h)]
        Hr = [[cr[2 * j + 1 - i] if 0 <= 2 * j + 1 - i <= n else F(0) for j in range(h)] for i in range(h)]
        if exact_rump_certify_negative(Hm, Hr):
            return True
    for h in range(2, n):
        if poly_nonpositive_on(hurwitz_poly_in_s(alpha, beta, h), s_p_lo, s_p_hi):
            return True
    for i in range(n):
        if i not in bad_eq:
            if poly_nonpositive_on(poly_mul(eq_d, eq_p[i]), t_lo, t_hi):
                return True

    if depth < 12:
        return exact_exclude_graph_on_box(
            masks, n, t_lo, t_mid, s_lo_box, s_hi_box, depth + 1
        ) and exact_exclude_graph_on_box(
            masks, n, t_mid, t_hi, s_lo_box, s_hi_box, depth + 1
        )
    raise ArithmeticError(f"Could not exclude n={n} graph {masks} on box")


# ============================================================================
# Part 4: Exhaustive certification for 2 <= n <= 6 (12,321 graphs, < 0.2s)
# ============================================================================
def _tables_small(k):
    masks = range(1 << k)
    degree_set = [
        [sum(1 << r for r in masks if POP8[r] == d and not ((r >> i) & 1)) for d in range(k)]
        for i in range(k)
    ]
    ordered = {}
    compatible, canonical = {}, {}
    for i in range(k):
        for j in range(i + 1, k):
            ordered[i, j] = sum(1 << r for r in masks if ((r >> i) & 1) or not ((r >> j) & 1))
            for r in masks:
                if (r >> i) & 1:
                    continue
                allowed = allowed_canon = 0
                for s in masks:
                    if (s >> j) & 1:
                        continue
                    other = ~((1 << i) | (1 << j))
                    u_b, v_b = (r >> j) & 1, (s >> i) & 1
                    if (u_b and not v_b and not (s & other & ~r)) or (
                        v_b and not u_b and not (r & other & ~s)
                    ):
                        continue
                    allowed |= 1 << s
                    swapped = s ^ ((((s >> i) ^ (s >> j)) & 1) * ((1 << i) | (1 << j)))
                    if r <= swapped:
                        allowed_canon |= 1 << s
                compatible[i, j, r] = allowed
                canonical[i, j, r] = allowed_canon
    return degree_set, ordered, compatible, canonical


def make_int_radius_constants(n, max_cost, rho, S=RUMP_SCALE):
    """Exact integer ceilings D_m_int >= S * max|s'*t_min^{m-1} - 3^m| and
    E_m_int >= S * max|t_min - s'| * t_min^{m-1} * U_m(n, max_cost) so that for
    every graph with exact integer classes b_m = e_m(J + N) and cost <= max_cost:
      |c_k(s', t_min) - c_k(3, 3)| <= (1/S) * sum_{m=1}^k comb(n-m,k-m) * (D_m_int*|b_m| + E_m_int).
    """
    t_min = F(3) - rho
    s_lo = (F(3) - rho) ** 2 / (F(3) + rho)
    s_hi = F(3) + rho
    ds_t = max(abs(t_min - s_lo), abs(s_hi - t_min))
    U = exact_cauchy_U(n, max_cost)
    D_int = [0]
    E_int = [0]
    for m in range(1, n + 1):
        dm = max(abs(s_lo * (t_min ** (m - 1)) - F(3**m)), abs(s_hi * (t_min ** (m - 1)) - F(3**m)))
        em = ds_t * (t_min ** (m - 1)) * U[m]
        D_int.append(math.ceil(S * dm))
        E_int.append(math.ceil(S * em))
        assert F(D_int[-1], S) >= dm and F(E_int[-1], S) >= em
    return D_int, E_int


def _batch_small_n(masks, n, rho, exact_checked):
    if not masks:
        return
    rows = np.asarray(masks, dtype=np.int64)
    N_mat = ((rows[:, :, None] >> np.arange(n)) & 1).astype(np.int64)
    eye = np.eye(n, dtype=np.int64)
    B = np.broadcast_to(eye, N_mat.shape).copy()
    u_arr = [np.ones(len(masks), dtype=np.int64)]
    v_arr = [np.full(len(masks), n, dtype=np.int64)]
    for j in range(1, n + 1):
        NB = N_mat @ B
        tr = np.trace(NB, axis1=1, axis2=2)
        assert np.all(tr % j == 0)
        uj = tr // j
        u_arr.append(uj)
        B = uj[:, None, None] * eye - NB
        if j < n:
            v_arr.append(np.sum(B, axis=(1, 2)))

    t_min = F(3) - rho
    s_lo = (F(3) - rho) ** 2 / (F(3) + rho)
    s_hi = F(3) + rho
    # Exact integer c_k(3, 3) and exact integer radius bound R_num[k] / S from exact (u_j, v_j)!
    # c_k(s', t_min) - c_k(3, 3) = sum_{j=1}^k comb(n-j, k-j)*(t_min^j - 3^j)*u_j
    #                            + sum_{j=0}^{k-1} comb(n-1-j, k-1-j)*(s'*t_min^j - 3^{j+1})*v_j
    du_int = [0] + [math.ceil(RUMP_SCALE * abs((t_min**j) - F(3**j))) for j in range(1, n + 1)]
    dv_int = [
        math.ceil(RUMP_SCALE * max(abs(s_lo * (t_min**j) - F(3 ** (j + 1))), abs(s_hi * (t_min**j) - F(3 ** (j + 1)))))
        for j in range(n)
    ]

    c_int = np.zeros((len(masks), n + 1), dtype=np.int64)
    r_num = np.zeros((len(masks), n + 1), dtype=np.int64)
    c_int[:, 0] = 1
    for k in range(1, n + 1):
        ck = np.full(len(masks), comb(n, k), dtype=np.int64)
        rk = np.zeros(len(masks), dtype=np.int64)
        for j in range(1, k + 1):
            w = comb(n - j, k - j)
            ck += w * (3**j) * u_arr[j]
            rk += w * du_int[j] * np.abs(u_arr[j])
        for j in range(k):
            w = comb(n - 1 - j, k - 1 - j)
            ck += w * (3 ** (j + 1)) * v_arr[j]
            rk += w * dv_int[j] * np.abs(v_arr[j])
        c_int[:, k] = ck
        r_num[:, k] = rk

    # Exact integer positivity filter: c_k(s', t_min) <= c_int[k] + r_num[k]/S <= 0 => impossible!
    alive = np.all(RUMP_SCALE * c_int[:, 1:] + r_num[:, 1:] > 0, axis=1)
    if not alive.any():
        return
    idx_alive = np.nonzero(alive)[0]
    cert = batch_certify_hurwitz_neg_int(c_int[idx_alive], r_num[idx_alive], n, RUMP_SCALE)
    rem = idx_alive[~cert]
    t_lo, t_hi = F(3) - rho, F(3) + rho
    for pos in rem.tolist():
        exact_checked[0] += 1
        exact_exclude_graph_on_box(masks[pos], n, t_lo, t_hi, t_lo, t_hi)


def exclude_through_six(rho):
    t0 = time.perf_counter()
    t_min = F(3) - rho
    s_lo = (F(3) - rho) ** 2 / (F(3) + rho)
    s_hi = F(3) + rho
    max_cost = {}
    for n in range(2, 7):
        rhs = comb(n, 2) * (1 + 2 * s_hi)
        denom = t_min * s_lo
        lim = math.floor(rhs / denom)
        while rhs - denom * (lim + 1) >= 0:
            lim += 1
        assert rhs - denom * (lim + 1) < 0
        max_cost[n] = lim

    batches = {n: [] for n in range(2, 7)}
    counts = {n: 0 for n in range(2, 7)}
    exact_checked = [0]

    def deliver(rows, cost):
        for n in range(len(rows), 7):
            if cost > max_cost[n]:
                continue
            batches[n].append(rows + (0,) * (n - len(rows)))
            counts[n] += 1
            if len(batches[n]) == 1024:
                _batch_small_n(batches[n], n, rho, exact_checked)
                batches[n].clear()

    limit_6 = max_cost[6]
    for k in range(2, 7):
        degree_set, ordered, compatible, canonical = _tables_small(k)
        row = [0] * k
        for degrees in combinations_with_replacement(range(1, k), k):
            dsum = sum(degrees)
            budget = limit_6 - dsum
            if budget < 0:
                continue
            options = [degree_set[i][d] for i, d in enumerate(degrees)]

            def visit(i, history, opts, left):
                choices = opts[i]
                latest = {}
                for j in range(i + 1, k):
                    key = (degrees[j], history[j])
                    if key in latest:
                        choices &= ordered[latest[key], j]
                    latest[key] = j
                while choices:
                    bit = choices & -choices
                    choices -= bit
                    r = bit.bit_length() - 1
                    extra = POP8[r & history[i]]
                    if extra > left:
                        continue
                    row[i] = r
                    if i == k - 1:
                        deliver(tuple(row), dsum + budget - left + extra)
                        continue
                    new_opts = opts.copy()
                    new_history = history.copy()
                    for j in range(i + 1, k):
                        tbl = canonical if degrees[i] == degrees[j] and history[i] == history[j] else compatible
                        new_opts[j] &= tbl[i, j, r]
                        if not new_opts[j]:
                            break
                        if (r >> j) & 1:
                            new_history[j] |= 1 << i
                    else:
                        visit(i + 1, new_history, new_opts, left - extra)

            visit(0, [0] * k, options, budget)

    for n, batch in batches.items():
        _batch_small_n(batch, n, rho, exact_checked)
    log(
        f"[n=2..6] Certified EMPTY on B_rho: counts={counts}, exact_fallback={exact_checked[0]} "
        f"({time.perf_counter() - t0:.2f}s)"
    )


# ============================================================================
# Part 5: Fast vectorized enumeration & exact certification for n = 7 and n = 8
# ============================================================================
PATTERNS_N = {
    7: (1 + ((np.arange(128, dtype=np.uint16)[:, None] >> np.arange(7)) & 1)).astype(np.float32),
    8: (1 + ((np.arange(256, dtype=np.uint16)[:, None] >> np.arange(8)) & 1)).astype(np.float32),
}
PATTERNS_F32 = {n_: arr.astype(np.float32) for n_, arr in PATTERNS_N.items()}
PATTERNS_N01_F32 = {n_: (arr - 1.0).astype(np.float32) for n_, arr in PATTERNS_N.items()}


@lru_cache(None)
def row_choices_v(k, i, d):
    return [a for a in range(1 << k) if not ((a >> i) & 1) and POP8[a] == d]


@lru_cache(None)
def pair_table_v(k, j, dj, i, di):
    pair = np.zeros((2, 256), dtype=np.uint64)
    for a in row_choices_v(k, j, dj):
        for idx, b in enumerate(row_choices_v(k, i, di)):
            v, w = (a >> i) & 1, (b >> j) & 1
            outside = ~((1 << j) | (1 << i))
            if (v and not w and not (b & outside & ~a)) or (w and not v and not (a & outside & ~b)):
                continue
            swapped = b ^ ((((b >> i) ^ (b >> j)) & 1) * ((1 << i) | (1 << j)))
            pair[0, a] |= 1 << idx
            if a <= swapped:
                pair[1, a] |= 1 << idx
    return pair


@lru_cache(None)
def budget_table_v(k, i, d):
    choices = row_choices_v(k, i, d)
    return np.array(
        [[sum(1 << u for u, r in enumerate(choices) if POP8[r & hist] <= left) for hist in range(256)] for left in range(12)],
        dtype=np.uint64,
    )


CENTER_CACHE = {}
AB_CACHE = {}
CENTER_SCALE = 64
MID_SCALE = 256


def _get_centered_constants(n, max_L, max_rp, rho, S=CENTER_SCALE):
    key = (n, max_L, max_rp, rho, S)
    cached = CENTER_CACHE.get(key)
    if cached is not None:
        return cached
    t_min = F(3) - rho
    s_lo = (F(3) - rho) ** 2 / (F(3) + rho)
    s_hi = F(3) + rho
    s_mid = (s_lo + s_hi) / 2
    s_rad = (s_hi - s_lo) / 2
    ds_t = max(abs(t_min - s_lo), abs(s_hi - t_min))
    # Schur bound depends only on ||N||_F^2 = L <= max_L, and |u_2| = rp <= max_rp.
    U = exact_cauchy_U(n, max_L)
    U[2] = min(U[2], max_rp)
    C_int = [S]
    D_int = [0]
    E_int = [0]
    for m in range(1, n + 1):
        tm = t_min ** (m - 1)
        cm = s_mid * tm
        cs = cm * S
        ci = round(cs)
        dm_s = s_rad * tm * S + abs(cs - ci)
        em_s = ds_t * tm * U[m] * S
        C_int.append(int(ci))
        D_int.append(math.ceil(dm_s))
        E_int.append(math.ceil(em_s))
        assert F(D_int[-1], S) >= s_rad * tm + abs(cm - F(ci, S))
        assert F(E_int[-1], S) >= ds_t * tm * U[m]
    val = (C_int, D_int, E_int)
    CENTER_CACHE[key] = val
    return val


def _make_ab_tables(n, rho, s_lo_f, s_hi_f, S):
    key = (n, rho, s_lo_f, s_hi_f, S)
    cached = AB_CACHE.get(key)
    if cached is not None:
        return cached
    t_min = F(3) - rho
    s_mid = (s_lo_f + s_hi_f) / 2
    s_rad = (s_hi_f - s_lo_f) / 2
    tp = [F(1)]
    for _ in range(n):
        tp.append(tp[-1] * t_min)
    Wa = np.zeros((n + 1, n + 1), dtype=np.int64)
    Ea = np.zeros((n + 1, n + 1), dtype=np.int64)
    Wb = np.zeros((n + 1, n), dtype=np.int64)
    Eb = np.zeros((n + 1, n), dtype=np.int64)
    for k in range(n + 1):
        for j in range(k + 1):
            ws = comb(n - j, k - j) * tp[j] * S
            wi = round(ws)
            err = abs(ws - wi)
            Wa[k, j] = int(wi)
            Ea[k, j] = int(-(-err.numerator // err.denominator)) if err else 0
        for j in range(k):
            wb_raw = comb(n - 1 - j, k - 1 - j) * tp[j]
            ws = s_mid * wb_raw * S
            wi = round(ws)
            err = abs(ws - wi) + s_rad * abs(wb_raw) * S
            Wb[k, j] = int(wi)
            Eb[k, j] = int(-(-err.numerator // err.denominator)) if err else 0
    assert (
        max(
            int(np.max(np.abs(Wa))),
            int(np.max(Ea)),
            int(np.max(np.abs(Wb))),
            int(np.max(Eb)),
        )
        < (1 << 28)
    )
    val = (Wa, Ea, Wb, Eb)
    AB_CACHE[key] = val
    return val


def _batch_uv_newton_f32(packed, b_mat, n):
    """Exact U[0..n], V[0..n-1] for loopless binary N (n <= 8) via float32 Newton identities
    and v_{m-1} = b_m - u_m. Since max row sum of loopless N is <= 7, every partial sum in
    N^2..N^4 and tr(N^k) (k <= 8) is a non-negative integer <= 8 * 7^7 = 6,588,344 < 2^23,
    hence bit-for-bit exact in IEEE-754 float32 (24-bit mantissa)."""
    assert n <= 8
    B = len(packed)
    N = PATTERNS_N01_F32[n][packed.view(np.uint8).reshape(-1, 8)[:, :n]]
    U = np.zeros((B, n + 1), dtype=np.int64)
    U[:, 0] = 1
    S = N @ N
    tr2 = np.einsum("bii->b", S).astype(np.int64)
    assert np.all(tr2 % 2 == 0)
    U[:, 2] = -(tr2 // 2)
    C = S @ N
    tr3 = np.einsum("bii->b", C).astype(np.int64)
    assert np.all(tr3 % 3 == 0)
    powers = [None, np.zeros(B, np.int64), tr2, tr3]
    U[:, 3] = tr3 // 3
    Ft = None
    for k in range(4, n + 1):
        if k == 4:
            pk = np.einsum("bij,bji->b", S, S).astype(np.int64)
        elif k == 5:
            pk = np.einsum("bij,bji->b", C, S).astype(np.int64)
        elif k == 6:
            pk = np.einsum("bij,bji->b", C, C).astype(np.int64)
        elif k == 7:
            Ft = S @ S
            pk = np.einsum("bij,bji->b", Ft, C).astype(np.int64)
        else:
            pk = np.einsum("bij,bji->b", Ft, Ft).astype(np.int64)
        assert np.all((pk >= 0) & (pk < (1 << 23)))
        powers.append(pk)
        num = np.zeros(B, dtype=np.int64)
        for j in range(1, k + 1):
            num += (1 if (j & 1) else -1) * U[:, k - j] * powers[j]
        assert np.all(num % k == 0)
        U[:, k] = num // k
    V = b_mat[:, 1 : n + 1] - U[:, 1 : n + 1]
    safe = (np.max(np.abs(U), axis=1) < (1 << 30)) & (np.max(np.abs(V), axis=1) < (1 << 30))
    return U, V, safe


def _certify_c_mat_int(c_mid, c_rad, n, check_neg_c=True):
    """Exact int64 positivity-fail + Krawczyk/Rump + Bareiss certification for |S*c_k - c_mid| <= c_rad."""
    B = len(c_mid)
    certified = np.zeros(B, dtype=bool)
    if B == 0:
        return certified
    if check_neg_c:
        certified |= np.any((c_mid[:, 1:] + c_rad[:, 1:]) <= 0, axis=1)
    c_ok = (np.max(np.abs(c_mid), axis=1) < (1 << 32)) & (np.max(c_rad, axis=1) < (1 << 32))
    remaining = np.nonzero((~certified) & c_ok)[0]
    h_order = (n - 1, n - 2, 4, 5, 3, 2) if n == 8 else tuple(range(2, n))
    for h in h_order:
        if h < 2 or h >= n or len(remaining) == 0:
            continue
        Cs = c_mid[remaining]
        Rs = c_rad[remaining]
        m = len(remaining)
        A_int = np.zeros((m, h, h), dtype=np.int64)
        R_int = np.zeros((m, h, h), dtype=np.int64)
        for i in range(h):
            for j in range(h):
                idx = 2 * j + 1 - i
                if 0 <= idx <= n:
                    A_int[:, i, j] = Cs[:, idx]
                    R_int[:, i, j] = Rs[:, idx]
        A_f = A_int.astype(np.float64)
        dets = np.linalg.det(A_f)
        neg = np.nonzero(dets < 0.0)[0]
        if len(neg) == 0:
            continue
        Ac_f = A_f[neg]
        Ac = A_int[neg]
        Rc = R_int[neg]
        try:
            Yf = np.linalg.inv(Ac_f)
        except np.linalg.LinAlgError:
            ok_i = []
            Yl = []
            for ii in range(len(neg)):
                try:
                    Yl.append(np.linalg.inv(Ac_f[ii]))
                    ok_i.append(ii)
                except np.linalg.LinAlgError:
                    pass
            if not ok_i:
                continue
            ok_i = np.array(ok_i, dtype=np.int64)
            neg = neg[ok_i]
            Ac = Ac[ok_i]
            Rc = Rc[ok_i]
            Yf = np.stack(Yl, axis=0)
        Mf = np.abs(Yf) @ Rc.astype(np.float64)
        inf_norm = np.max(np.sum(Mf, axis=2), axis=1)
        good = inf_norm < 0.99
        vf = np.ones((len(neg), h), dtype=np.float64)
        need_pi = np.nonzero(~good)[0]
        if len(need_pi) > 0:
            Mf_p = Mf[need_pi]
            vp = np.ones((len(need_pi), h), dtype=np.float64)
            for _ in range(8):
                vp = np.einsum("bij,bj->bi", Mf_p, vp) + 1e-12
                vp /= np.max(vp, axis=1, keepdims=True)
            good[need_pi] = np.max(np.einsum("bij,bj->bi", Mf_p, vp) / vp, axis=1) < 0.99
            vf[need_pi] = vp
        if not good.any():
            continue
        neg = neg[good]
        Ac = Ac[good]
        Rc = Rc[good]
        Yf = Yf[good]
        v_int = np.maximum(1, np.rint(vf[good] * 256.0).astype(np.int64))
        row_max_Y = np.max(np.abs(Yf), axis=2)
        with np.errstate(divide="ignore"):
            shifts = np.clip(
                np.floor(17.0 - np.log2(np.maximum(row_max_Y, 1e-30))).astype(np.int64), 0, 42
            )
        M_arr = (1 << shifts).astype(np.int64)
        Y_int = np.rint(Yf * M_arr[:, :, None].astype(np.float64)).astype(np.int64)
        safe = (np.max(np.abs(Y_int), axis=(1, 2)) <= (1 << 18)) & (
            np.max(M_arr, axis=1) < (1 << 44)
        )
        if not safe.any():
            continue
        neg = neg[safe]
        Ac = Ac[safe]
        Rc = Rc[safe]
        M_arr = M_arr[safe]
        Y_int = Y_int[safe]
        v_int = v_int[safe]
        # |Y_int| <= 2^18, |Ac| < 2^32, h <= 7 => |YA| < 7*2^50 < 2^53 << 2^63
        YA = np.einsum("bik,bkj->bij", Y_int, Ac)
        eye = np.eye(h, dtype=np.int64)[None, :, :]
        E_int = np.abs(M_arr[:, :, None] * eye - YA)
        YR = np.einsum("bik,bkj->bij", np.abs(Y_int), Rc)
        ok_e = (np.max(E_int, axis=(1, 2)) < (1 << 49)) & (np.max(YR, axis=(1, 2)) < (1 << 49))
        if not ok_e.any():
            continue
        neg = neg[ok_e]
        Ac = Ac[ok_e]
        M_arr = M_arr[ok_e]
        E_int = E_int[ok_e]
        YR = YR[ok_e]
        v_int = v_int[ok_e]
        # E_int + YR < 2^50, v_int <= 256, h <= 7 => lhs < 2^61 << 2^63; rhs < 2^52
        lhs = np.einsum("bij,bj->bi", E_int + YR, v_int)
        rhs = M_arr * v_int
        ok_rump = np.all(lhs < rhs, axis=1)
        if not ok_rump.any():
            continue
        newly = []
        for pos in np.nonzero(ok_rump)[0].tolist():
            if bareiss_det_int(Ac[pos].tolist()) < 0:
                certified[remaining[neg[pos]]] = True
                newly.append(neg[pos])
        if newly:
            kp = np.ones(len(remaining), dtype=bool)
            kp[newly] = False
            remaining = remaining[kp]
    return certified


def exact_rouche_int(cm_row, cr_row, n, d_list=(256,)):
    """100% exact arbitrary-precision integer verification of Rouche's theorem on
    D(z0, r) strictly inside {Re(z) > 0}, given |S*c_k - cm_row[k]| <= cr_row[k]
    with S = cm_row[0] > 0 and cr_row[0] == 0. Pure Python int (zero Fraction/gcd)."""
    S = int(cm_row[0])
    assert S > 0 and int(cr_row[0]) == 0
    cm_i = [int(x) for x in cm_row]
    cr_i = [int(x) for x in cr_row]
    roots = np.roots([float(x) for x in cm_i])
    unstable = [z for z in roots if z.real > 1e-8 and z.imag >= -1e-9]
    if not unstable:
        return False
    unstable.sort(key=lambda z: -z.real)
    for D in d_list:
        Dk = [1]
        for _ in range(n):
            Dk.append(Dk[-1] * D)
        for z_f in unstable[:3]:
            u = max(1, int(round(z_f.real * D)))
            v = int(round(z_f.imag * D))
            zp_re = [1]
            zp_im = [0]
            for _ in range(n):
                zp_re.append(zp_re[-1] * u - zp_im[-1] * v)
                zp_im.append(zp_re[-2] * v + zp_im[-1] * u)
            a_lo = []
            a_hi = []
            for m in range(n + 1):
                re_m = 0
                im_m = 0
                for k in range(n + 1 - m):
                    c_km = cm_i[k] * Dk[k] * comb(n - k, m)
                    p = n - k - m
                    re_m += c_km * zp_re[p]
                    im_m += c_km * zp_im[p]
                sq = re_m * re_m + im_m * im_m
                lo_m = math.isqrt(sq)
                hi_m = lo_m if lo_m * lo_m == sq else lo_m + 1
                a_lo.append(lo_m)
                a_hi.append(hi_m)
            zsq = u * u + v * v
            z0_lo = math.isqrt(zsq)
            z0_hi = z0_lo if z0_lo * z0_lo == zsq else z0_lo + 1
            for num in (95, 75, 50, 30, 15, 6, 2):
                r_num = u * num
                assert 0 < r_num < 100 * u
                Z_num = 100 * z0_hi + r_num
                rp = [1]
                hp = [1]
                zp_abs = [1]
                for _ in range(n):
                    rp.append(rp[-1] * r_num)
                    hp.append(hp[-1] * 100)
                    zp_abs.append(zp_abs[-1] * Z_num)
                err = 0
                for k in range(1, n + 1):
                    if cr_i[k]:
                        err += cr_i[k] * Dk[k] * zp_abs[n - k] * hp[k]
                terms_hi = [a_hi[j] * rp[j] * hp[n - j] for j in range(n + 1)]
                tot_hi = sum(terms_hi)
                for m in (1, 2):
                    dom = a_lo[m] * rp[m] * hp[n - m]
                    if dom > (tot_hi - terms_hi[m]) + err:
                        return True
    return False


def _batch_certify_mid_plus_rouche(packed, b_mat, n, rho, S=MID_SCALE, max_depth=4):
    B = len(packed)
    cert = np.zeros(B, dtype=bool)
    if B == 0:
        return cert
    U, V, safe = _batch_uv_newton_f32(packed, b_mat, n)
    s_idx = np.nonzero(safe)[0]
    if len(s_idx) == 0:
        return cert
    t_min = F(3) - rho
    s_lo = t_min ** 2 / (F(3) + rho)
    s_hi = F(3) + rho

    # Step 1: depth-0 exact int64 Hurwitz Rump at (s_mid, t_min)
    Wa, Ea, Wb, Eb = _make_ab_tables(n, rho, s_lo, s_hi, S)
    cm = U[s_idx] @ Wa.T + V[s_idx] @ Wb.T
    cr = np.abs(U[s_idx]) @ Ea.T + np.abs(V[s_idx]) @ Eb.T
    ok0 = _certify_c_mat_int(cm, cr, n, check_neg_c=True)
    cert[s_idx[ok0]] = True
    rem_pos = np.nonzero(~ok0)[0]
    if len(rem_pos) == 0:
        return cert

    # Step 2: exact pure-int Rouche (D=256) directly on depth-0 (cm, cr)
    still = []
    for rp in rem_pos.tolist():
        if exact_rouche_int(cm[rp], cr[rp], n, d_list=(256,)):
            cert[s_idx[rp]] = True
        else:
            still.append(rp)
    if not still:
        return cert

    # Step 3: recursive exact int64 Hurwitz Rump (depths 1..max_depth)
    still_arr = np.array(still, dtype=np.int64)
    still_idx = s_idx[still_arr]

    def _sub(idxs, a, b, depth):
        if len(idxs) == 0:
            return np.zeros(0, dtype=bool)
        Wa_, Ea_, Wb_, Eb_ = _make_ab_tables(n, rho, a, b, S)
        ok = _certify_c_mat_int(
            U[idxs] @ Wa_.T + V[idxs] @ Wb_.T,
            np.abs(U[idxs]) @ Ea_.T + np.abs(V[idxs]) @ Eb_.T,
            n,
            check_neg_c=True,
        )
        if depth < max_depth and (~ok).any():
            m = (a + b) / 2
            rp_ = np.nonzero(~ok)[0]
            ri_ = idxs[rp_]
            ok_l = _sub(ri_, a, m, depth + 1)
            if ok_l.any():
                lp = np.nonzero(ok_l)[0]
                ok_r = _sub(ri_[lp], m, b, depth + 1)
                ok[rp_[lp[ok_r]]] = True
        return ok

    m_s = (s_lo + s_hi) / 2
    ok_l = _sub(still_idx, s_lo, m_s, 1)
    if ok_l.any():
        lp = np.nonzero(ok_l)[0]
        ok_r = _sub(still_idx[lp], m_s, s_hi, 1)
        win = lp[ok_r]
        cert[still_idx[win]] = True

    # Step 4: finer pure-int Rouche (D=4096, 65536) on any remaining depth-0 survivors
    final_pos = np.nonzero(~cert[s_idx])[0]
    for rp in final_pos.tolist():
        if exact_rouche_int(cm[rp], cr[rp], n, d_list=(4096, 65536)):
            cert[s_idx[rp]] = True
    return cert


def check_vec_batch(packed, weight, reciprocal, walks_cycles, n, D_int, E_int, rho, survivors):
    """Exact vectorized filter + centered (s_mid, t_min) exact-int64 Krawczyk/Rump Hurwitz +
    adaptive bisection equilibrium non-positivity + Newton float32 mid-box Hurwitz + pure-int
    Rouche certification for n in {7, 8} across B_rho.
    Returns surviving packed digraphs that still require `exact_exclude_graph_on_box`.
    """
    S = CENTER_SCALE
    max_L = int(np.max(weight - reciprocal)) if len(weight) else 0
    max_rp = int(np.max(reciprocal)) if len(reciprocal) else 0
    C_int, D_c, E_c = _get_centered_constants(n, max_L, max_rp, rho, S)
    # Exact float32 M = J + N for k = 4..6 when n <= 8 and max_L <= 21:
    # ||M||_F^2 = n^2 + 3*L <= 64 + 63 = 127 => tr(M^6) <= 127^3 = 2,048,383 < 2^24 (bit-exact in float32).
    use_f32 = n <= 8 and max_L <= 21
    mats = (PATTERNS_F32 if use_f32 else PATTERNS_N)[n][
        packed.view(np.uint8).reshape(-1, 8)[:, :n]
    ]
    square = mats @ mats
    m3 = walks_cycles.astype(np.int64) - n * reciprocal
    weight_i = weight.astype(np.int64)
    m2p = n * n + 2 * weight_i
    m3p = n * m2p + n * weight_i + 3 * m3
    classes = [
        np.ones(len(mats), np.int64),
        np.full(len(mats), n, np.int64),
        -weight_i,
        m3,
    ]
    powers = [None, classes[1], m2p, m3p]

    c_int_list = []
    r_num_list = []
    for k in range(4):
        ck = np.full(len(mats), comb(n, k) * S, dtype=np.int64)
        rk = np.zeros(len(mats), dtype=np.int64)
        for m in range(1, k + 1):
            w = comb(n - m, k - m)
            bm = classes[m]
            ck += w * C_int[m] * bm
            rk += w * (D_c[m] * np.abs(bm) + E_c[m])
        c_int_list.append(ck)
        r_num_list.append(rk)

    cube = fourth = None
    even_deg = n // 2
    odd_deg = (n - 1) // 2
    invS = 1.0 / float(S)
    for k in range(4, n + 1):
        if k == 4:
            power = np.einsum("bij,bji->b", square, square).astype(np.int64)
        elif k == 5:
            cube = square @ mats
            power = np.einsum("bij,bji->b", cube, square).astype(np.int64)
        elif k == 6:
            power = np.einsum("bij,bji->b", cube, cube).astype(np.int64)
        elif k == 7:
            if use_f32:
                square = square.astype(np.float64)
                cube = cube.astype(np.float64)
            fourth = square @ square
            power = np.einsum("bij,bji->b", fourth, cube).astype(np.int64)
        else:
            power = np.einsum("bij,bji->b", fourth, fourth).astype(np.int64)
        powers.append(power)
        num = sum((1 if j % 2 else -1) * classes[k - j] * powers[j] for j in range(1, k + 1))
        assert np.all(num % k == 0)
        classes.append(num // k)

        ck = np.full(len(mats), comb(n, k) * S, dtype=np.int64)
        rk = np.zeros(len(mats), dtype=np.int64)
        for m in range(1, k + 1):
            w = comb(n - m, k - m)
            bm = classes[m]
            ck += w * C_int[m] * bm
            rk += w * (D_c[m] * np.abs(bm) + E_c[m])
        c_int_list.append(ck)
        r_num_list.append(rk)

        good = (ck + rk) > 0
        c_lo_f = (ck - rk) * invS * (1.0 - 1e-12) - 1e-6
        c1_lo_f = np.maximum(1.0, (c_int_list[1] - r_num_list[1]) * invS - 1e-6)
        c1_hi_f = (c_int_list[1] + r_num_list[1]) * invS + 1e-6
        c2_hi_f = (c_int_list[2] + r_num_list[2]) * invS + 1e-6
        c3_hi_f = (c_int_list[3] + r_num_list[3]) * invS + 1e-6
        if k % 2 == 0:
            j = k // 2
            hi_b = comb(even_deg, j) * ((c2_hi_f / float(even_deg)) ** j) * (1.0 + 1e-9)
            good &= c_lo_f <= hi_b
        else:
            j = (k - 1) // 2
            hi_b = c1_hi_f * comb(odd_deg, j) * ((c3_hi_f / (float(odd_deg) * c1_lo_f)) ** j) * (1.0 + 1e-9)
            good &= c_lo_f <= hi_b

        if k == 5:
            c3_lo_p = np.maximum(0.0, (c_int_list[3] - r_num_list[3]) * invS - 1e-6)
            c4_lo_p = np.maximum(0.0, (c_int_list[4] - r_num_list[4]) * invS - 1e-6)
            c5_hi_f = (ck + rk) * invS + 1e-6
            h3_hi = c3_hi_f * c1_hi_f * c2_hi_f - c3_lo_p * c3_lo_p - (c1_lo_f * c1_lo_f) * c4_lo_p + c1_hi_f * c5_hi_f
            good &= h3_hi > 0.0

        survivors[k] += int(np.count_nonzero(good))
        if not good.any():
            return None
        packed = packed[good]
        mats = mats[good]
        square = square[good]
        if cube is not None:
            cube = cube[good]
        if fourth is not None:
            fourth = fourth[good]
        classes = [val[good] for val in classes]
        powers = [None] + [val[good] for val in powers[1:]]
        c_int_list = [val[good] for val in c_int_list]
        r_num_list = [val[good] for val in r_num_list]

    c_mat = np.stack(c_int_list, axis=1)
    r_mat = np.stack(r_num_list, axis=1)
    cert = _certify_c_mat_int(c_mat, r_mat, n, check_neg_c=False)
    rem_mask = ~cert
    rem = packed[rem_mask]
    if len(rem) == 0:
        return None
    b_mat = np.stack(classes, axis=1)[rem_mask]
    cert_eq = batch_certify_eq_nonpos_int(rem, n, rho)
    keep = ~cert_eq
    rem = rem[keep]
    b_mat = b_mat[keep]
    if len(rem) == 0:
        return None
    cert_mid = _batch_certify_mid_plus_rouche(rem, b_mat, n, rho, S=MID_SCALE, max_depth=4)
    rem = rem[~cert_mid]
    return rem if len(rem) > 0 else None


def exclude_order_vectorized(n, cap, rho, progress=True):
    assert np.little_endian
    D_int, E_int = make_int_radius_constants(n, cap, rho, RUMP_SCALE)

    # Positive control: the n-clique (all-zero N) MUST survive check_vec_batch!
    surv_ctrl = [0] * (n + 1)
    cc = check_vec_batch(
        np.array([0], np.uint64),
        np.array([0], np.int64),
        np.array([0], np.int64),
        np.array([0], np.int64),
        n,
        D_int,
        E_int,
        rho,
        surv_ctrl,
    )
    assert cc is not None and len(cc) == 1

    S = RUMP_SCALE
    t_lo, t_hi = F(3) - rho, F(3) + rho
    # Precompute exact integer c_1, c_2, c_3 constants at leaves:
    # c_1(3,3) = n + 3*n = 4n; r_1 = D_int[1]*n + E_int[1]
    c1_int = 4 * n
    r1_int = D_int[1] * n + E_int[1]
    c1_hi_f = c1_int + r1_int / float(S) + 1e-6
    c2_base = comb(n, 2) + (n - 1) * 3 * n
    r2_base = (n - 1) * r1_int + E_int[2]
    c3_base = comb(n, 3) + comb(n - 1, 2) * 3 * n
    r3_base = comb(n - 1, 2) * r1_int + (n - 2) * E_int[2] + E_int[3]

    totals = [0] * (n - 1)
    exact_checked = [0]
    t0 = time.perf_counter()

    for L in range(2, cap + 1):
        by_L = [0] * (n - 1)
        for k in range(2, n + 1):
            if k > L or k * (k - 1) < L:
                continue
            for degrees in combinations_with_replacement(range(1, k), k):
                if sum(degrees) != L:
                    continue
                row_opts = [row_choices_v(k, i, d) for i, d in enumerate(degrees)]
                pairs, ordered, budgets = {}, {}, []
                for i, choices in enumerate(row_opts):
                    for j in range(i):
                        pairs[j, i] = pair_table_v(k, j, degrees[j], i, degrees[i])
                    for j in range(i + 1, k):
                        for h in range(j + 1, k):
                            if degrees[j] != degrees[h]:
                                continue
                            ordered[i, j, h] = np.uint64(
                                sum(1 << u for u, r in enumerate(choices) if ((r >> j) & 1) or not ((r >> h) & 1))
                            )
                    budgets.append(budget_table_v(k, i, degrees[i]))
                transpose = np.array(
                    [sum(1 << (8 * j) for j in range(k) if (r >> j) & 1) for r in range(256)],
                    dtype=np.uint64,
                )
                select = transpose * np.uint64(255)
                ones = np.uint64(0x0101010101010101)
                dsum = np.array(
                    [sum(degrees[j] for j in range(k) if (r >> j) & 1) for r in range(256)],
                    dtype=np.uint16,
                )
                masks = [np.array(q, dtype=np.uint8) for q in row_opts]
                target = cap - L
                leaves = passed = 0
                survivors = [0] * (n + 1)

                def visit(i, packed, columns, rp, sc):
                    nonlocal leaves, passed
                    for start in range(0, len(packed), 16384):
                        p, t, v, s = (a[start : start + 16384] for a in (packed, columns, rp, sc))
                        history = [(t >> (8 * j)).astype(np.uint8) for j in range(k)]
                        opts = budgets[i][np.minimum(target - v, 11), history[i]]
                        for j in range(i):
                            row = (p >> (8 * j)).astype(np.uint8)
                            if degrees[i] == degrees[j]:
                                same = ((history[i] ^ history[j]) & ((1 << j) - 1)) == 0
                                opts &= pairs[j, i][same.view(np.uint8), row]
                            else:
                                opts &= pairs[j, i][0, row]
                        for j in range(i + 1, k):
                            for h in range(j + 1, k):
                                if degrees[j] == degrees[h]:
                                    opts &= np.where(
                                        history[j] == history[h], ordered[i, j, h], np.uint64(2**64 - 1)
                                    )
                        bits = np.unpackbits(opts.view(np.uint8).reshape(-1, 8), axis=1, bitorder="little")
                        parent, child = np.nonzero(bits[:, : len(masks[i])])
                        if not len(parent):
                            continue
                        r = masks[i][child]
                        hi = history[i][parent]
                        pc = p[parent]
                        new_rp = v[parent] + popcnt_u8(r & hi)
                        tri = popcnt_u64(pc & (hi.astype(np.uint64) * ones) & select[r])
                        new_sc = s[parent] + dsum[r] + tri
                        if i + 1 == k:
                            cost = L + new_rp.astype(np.int64)
                            m3 = new_sc.astype(np.int64) - n * new_rp.astype(np.int64)
                            c2 = c2_base - 9 * cost
                            r2 = r2_base + D_int[2] * cost
                            c3 = c3_base - (n - 2) * 9 * cost + 27 * m3
                            r3 = r3_base + (n - 2) * D_int[2] * cost + D_int[3] * np.abs(m3)
                            leaves += len(r)
                            # Exact outward sound check: c2_hi > 0, c3_hi > 0, c3_lo < c1_hi * c2_hi
                            c2_hi = c2 + r2 / float(S) + 1e-6
                            c3_lo = c3 - r3 / float(S) - 1e-6
                            viable = (S * c2 + r2 > 0) & (S * c3 + r3 > 0) & (c3_lo < c1_hi_f * c2_hi)
                            passed += int(np.count_nonzero(viable))
                            if viable.any():
                                codes = (pc | (r.astype(np.uint64) << (8 * i)))[viable]
                                costs = cost[viable]
                                reciprocals = new_rp[viable].astype(np.int64)
                                scs = new_sc[viable]
                                for begin in range(0, len(codes), 16384):
                                    sec = slice(begin, begin + 16384)
                                    tail = check_vec_batch(
                                        codes[sec], costs[sec], reciprocals[sec], scs[sec],
                                        n, D_int, E_int, rho, survivors
                                    )
                                    if tail is not None:
                                        for code in tail.tolist():
                                            rows_g = tuple((code >> (8 * j)) & 255 for j in range(n))
                                            exact_checked[0] += 1
                                            exact_exclude_graph_on_box(rows_g, n, t_lo, t_hi, t_lo, t_hi)
                        else:
                            visit(
                                i + 1,
                                pc | (r.astype(np.uint64) << (8 * i)),
                                t[parent] | (transpose[r] << i),
                                new_rp,
                                new_sc,
                            )

                visit(
                    0,
                    np.zeros(1, np.uint64),
                    np.zeros(1, np.uint64),
                    np.zeros(1, np.uint8),
                    np.zeros(1, np.uint16),
                )
                for j, val in enumerate([leaves, passed, *survivors[4:]]):
                    by_L[j] += val
        totals = [a + b for a, b in zip(totals, by_L)]
        if progress and (n == 8 or L in (2, 10, 14, cap)):
            log(
                f"[n={n} L={L:2d}] leaves={by_L[0]:9d} c3={by_L[1]:8d} kn={by_L[-1]:6d} "
                f"fallback={exact_checked[0]:5d} dt={time.perf_counter() - t0:6.2f}s"
            )
    log(
        f"[n={n} cost<={cap}] Certified EMPTY on B_rho: totals={totals}, "
        f"exact_fallback={exact_checked[0]} ({time.perf_counter() - t0:.2f}s)"
    )


def exclude_n8_high_L(max_cost, rho):
    """Exact certification of all n = 8 reduced digraphs with L in [19, max_cost]
    and cost = L + rp <= max_cost across ALL of B_rho, using exact c_3 < c_1 * c_2
    derived b_3 = sum(d_out * d_in) + tr(N^3)/3 - 8 * rp upper bounds, exact
    row-dominance degree cap (d_out = 7 forces rp >= 7), and exact non-reciprocal
    slot capacity lower bounds on sum(d_out * d_in).
    """
    n = k = 8
    t_lo, t_hi = F(3) - rho, F(3) + rho
    t_min = t_lo
    s_lo = (F(3) - rho) ** 2 / (F(3) + rho)
    s_hi = F(3) + rho
    ds_t = max(abs(t_min - s_lo), abs(s_hi - t_min))
    c1_max = 8 + 8 * s_hi

    # Exact upper bound on b_3 = e_3(J + N) for each cost in [19, max_cost]
    # Proof of |u_3| <= floor(cost^(3/2)/3): for eigenvalues lam_i of N,
    # Schur gives sum |lam_i|^2 <= ||N||_F^2 = L <= cost, hence
    # 0 <= 3*u_3 = tr(N^3) = sum lam_i^3 <= sum |lam_i|^3 <= (sum |lam_i|^2)^(3/2) <= cost^(3/2).
    b3_by_cost = {}
    def _max_quad_on(a2, a1, a0, lo, hi):
        vals = [a2 * lo * lo + a1 * lo + a0, a2 * hi * hi + a1 * hi + a0]
        if a2 < 0:
            x = -a1 / (2 * a2)
            if lo < x < hi:
                vals.append(a2 * x * x + a1 * x + a0)
        return max(vals)

    for cost in range(19, max_cost + 1):
        # Exact piecewise-quadratic upper bound on c_1(s')*c_2(s') - c_3(s') over [s_lo, s_hi]
        # using u_2 = -rp with 0 <= rp <= min(cost - 19, cost // 3) and 0 <= u_3 <= floor(cost^(3/2)/3).
        max_rp = min(cost - 19, cost // 3)
        u3_max = math.isqrt(cost**3) // 3
        assert (u3_max + 1) ** 2 * 9 > cost**3

        def _f_max(cand_b3):
            a2 = 8 * (56 - t_min * cost)
            a1 = 8 * 28 + 8 * (56 - t_min * cost) - (168 - 6 * t_min * cost + (t_min**2) * cand_b3)
            a0 = 8 * 28 - 56
            # On [s_lo, t_min]: t_min - s' >= 0, so rp=0 and u_3=0 maximize c_1*c_2 - c_3.
            m1 = _max_quad_on(a2, a1, a0, s_lo, t_min)
            # On [t_min, s_hi]: s' - t_min >= 0, so rp=max_rp and u_3=u3_max maximize c_1*c_2 - c_3.
            b2 = a2 + 8 * t_min * max_rp
            b1 = a1 + (2 - 8 * t_min) * t_min * max_rp + (t_min**2) * u3_max
            b0 = a0 - 2 * (t_min**2) * max_rp - (t_min**3) * u3_max
            m2 = _max_quad_on(b2, b1, b0, t_min, s_hi)
            return max(m1, m2)

        b3_max = 60
        while b3_max >= 0 and _f_max(b3_max) <= 0:
            b3_max -= 1
        assert _f_max(b3_max + 1) <= 0
        b3_by_cost[cost] = b3_max
    log(f"[n=8 L=19..{max_cost}] Exact b_3 upper bounds: {b3_by_cost}")

    D_int, E_int = make_int_radius_constants(n, max_cost, rho, RUMP_SCALE)
    S = RUMP_SCALE
    c1_int = 4 * n
    r1_int = D_int[1] * n + E_int[1]
    c1_hi_f = c1_int + r1_int / float(S) + 1e-6
    c2_base = comb(n, 2) + (n - 1) * 3 * n
    r2_base = (n - 1) * r1_int + E_int[2]
    c3_base = comb(n, 3) + comb(n - 1, 2) * 3 * n
    r3_base = comb(n - 1, 2) * r1_int + (n - 2) * E_int[2] + E_int[3]

    # Positive control: verify exactness of the live c_3 bound formula
    # c3 = 56 + 168*s' - 6*s'*t_min*cost + 6*(t_min-s')*t_min*u2 + s'*t_min^2*b3 + (t_min-s')*t_min^2*u3
    # matches charpoly_affine_in_s on a sample non-trivial graph.
    _sample = (1, 2, 4, 8, 16, 32, 64, 128)
    _sample = (2, 4, 8, 16, 32, 64, 128, 1)
    _u, _v, _, _ = faddeev_N_exact(_sample, 8)
    _a, _b = charpoly_affine_in_s(_u, _v, t_min)
    _c3_exact = _a[3] + s_lo * _b[3]
    _b3_ex = sum(comb(3, j) * (_u[j] if j == 3 else 0) for j in range(4))
    _u2_ex = _u[2]
    _u3_ex = _u[3]
    _L_ex = sum(POP8[r] for r in _sample)
    _rp_ex = -_u2_ex
    _cost_ex = _L_ex + _rp_ex
    _d_out = [POP8[r] for r in _sample]
    _d_in = [sum((r >> j) & 1 for r in _sample) for j in range(8)]
    _sc_ex = sum(_d_out[j] * _d_in[j] for j in range(8)) + _u3_ex
    _b3_sample = _sc_ex - 8 * _rp_ex
    _c3_form = (
        56 + 168 * s_lo - 6 * s_lo * t_min * _cost_ex
        + 6 * (t_min - s_lo) * t_min * _u2_ex
        + s_lo * (t_min**2) * _b3_sample
        + (t_min - s_lo) * (t_min**2) * _u3_ex
    )
    assert _c3_exact == _c3_form, f"c3 identity mismatch: {_c3_exact} vs {_c3_form}"

    # Verify max_R safe headroom check in check_vec_batch
    assert sum(E_int[m] for m in range(1, n + 1)) < (1 << 24)

    for L in range(19, max_cost + 1):
        t0 = time.perf_counter()
        max_rp_global = max_cost - L
        sc_cap_global = max(b3_by_cost[L + rp] + 8 * rp for rp in range(max_rp_global + 1))
        leaves = passed = fb = surv_seqs = 0
        survivors = [0] * (n + 1)

        for degrees in combinations_with_replacement(range(1, k), k):
            if sum(degrees) != L:
                continue
            # Row-dominance forces every vertex with d_out = k-1 to participate in k-1 reciprocal pairs
            if degrees[-1] >= k - 1 and max_rp_global < k - 1:
                continue
            # Exact non-reciprocal slot capacity lower bound on sum(d_out * d_in)
            # (valid uniformly for every 0 <= rp <= max_rp_global because d_0 <= d_1 <= ... <= d_{k-1}):
            rem = L - 2 * max_rp_global
            min_sc = 0
            for d in degrees:
                take = min(k - 1 - d, max(0, rem))
                min_sc += d * take
                rem -= take
            if rem > 0:
                continue
            min_sc += 2 * max_rp_global * degrees[0]
            if min_sc > sc_cap_global:
                continue

            surv_seqs += 1
            row_opts = [row_choices_v(k, i, d) for i, d in enumerate(degrees)]
            pairs, ordered, budgets = {}, {}, []
            for i, choices in enumerate(row_opts):
                for j in range(i):
                    pairs[j, i] = pair_table_v(k, j, degrees[j], i, degrees[i])
                for j in range(i + 1, k):
                    for h in range(j + 1, k):
                        if degrees[j] != degrees[h]:
                            continue
                        ordered[i, j, h] = np.uint64(
                            sum(1 << u for u, r in enumerate(choices) if ((r >> j) & 1) or not ((r >> h) & 1))
                        )
                budgets.append(budget_table_v(k, i, degrees[i]))
            transpose = np.array(
                [sum(1 << (8 * j) for j in range(k) if (r >> j) & 1) for r in range(256)],
                dtype=np.uint64,
            )
            select = transpose * np.uint64(255)
            ones = np.uint64(0x0101010101010101)
            dsum = np.array(
                [sum(degrees[j] for j in range(k) if (r >> j) & 1) for r in range(256)],
                dtype=np.uint16,
            )
            masks = [np.array(q, dtype=np.uint8) for q in row_opts]
            rem_min_sc = [sum(degrees[i + 1 :]) * degrees[0] for i in range(k)]

            def visit(i, packed, columns, rp, sc):
                nonlocal leaves, passed, fb
                for start in range(0, len(packed), 16384):
                    p, t, v, s = (a[start : start + 16384] for a in (packed, columns, rp, sc))
                    history = [(t >> (8 * j)).astype(np.uint8) for j in range(k)]
                    opts = budgets[i][np.minimum(max_rp_global - v, 11), history[i]]
                    for j in range(i):
                        row = (p >> (8 * j)).astype(np.uint8)
                        if degrees[i] == degrees[j]:
                            same = ((history[i] ^ history[j]) & ((1 << j) - 1)) == 0
                            opts &= pairs[j, i][same.view(np.uint8), row]
                        else:
                            opts &= pairs[j, i][0, row]
                    for j in range(i + 1, k):
                        for h in range(j + 1, k):
                            if degrees[j] == degrees[h]:
                                opts &= np.where(
                                    history[j] == history[h], ordered[i, j, h], np.uint64(2**64 - 1)
                                )
                    bits = np.unpackbits(opts.view(np.uint8).reshape(-1, 8), axis=1, bitorder="little")
                    parent, child = np.nonzero(bits[:, : len(masks[i])])
                    if not len(parent):
                        continue
                    r = masks[i][child]
                    hi = history[i][parent]
                    pc = p[parent]
                    new_rp = v[parent] + popcnt_u8(r & hi)
                    tri = popcnt_u64(pc & (hi.astype(np.uint64) * ones) & select[r])
                    new_sc = s[parent] + dsum[r] + tri
                    keep = (new_sc + rem_min_sc[i]) <= sc_cap_global
                    if not keep.any():
                        continue
                    if i + 1 == k:
                        nrp = new_rp[keep].astype(np.int64)
                        nsc = new_sc[keep].astype(np.int64)
                        cost = L + nrp
                        m3 = nsc - n * nrp
                        c2 = c2_base - 9 * cost
                        r2 = r2_base + D_int[2] * cost
                        c3 = c3_base - (n - 2) * 9 * cost + 27 * m3
                        r3 = r3_base + (n - 2) * D_int[2] * cost + D_int[3] * np.abs(m3)
                        c2_hi = c2 + r2 / float(S) + 1e-6
                        c3_lo = c3 - r3 / float(S) - 1e-6
                        viable = (S * c2 + r2 > 0) & (S * c3 + r3 > 0) & (c3_lo < c1_hi_f * c2_hi)
                        leaves += int(len(nrp))
                        passed += int(np.count_nonzero(viable))
                        if viable.any():
                            codes = (pc[keep] | (r[keep].astype(np.uint64) << (8 * i)))[viable]
                            costs = cost[viable]
                            recs = nrp[viable]
                            scs = nsc[viable]
                            for begin in range(0, len(codes), 16384):
                                sec = slice(begin, begin + 16384)
                                tail = check_vec_batch(
                                    codes[sec], costs[sec], recs[sec], scs[sec],
                                    n, D_int, E_int, rho, survivors
                                )
                                if tail is not None:
                                    for code in tail.tolist():
                                        rows_g = tuple((code >> (8 * j)) & 255 for j in range(n))
                                        fb += 1
                                        exact_exclude_graph_on_box(rows_g, n, t_lo, t_hi, t_lo, t_hi)
                    else:
                        visit(
                            i + 1,
                            (pc | (r.astype(np.uint64) << (8 * i)))[keep],
                            (t[parent] | (transpose[r] << i))[keep],
                            new_rp[keep],
                            new_sc[keep],
                        )

            visit(
                0,
                np.zeros(1, np.uint64),
                np.zeros(1, np.uint64),
                np.zeros(1, np.uint8),
                np.zeros(1, np.uint16),
            )
        log(
            f"[n=8 L={L:2d} high] seqs={surv_seqs:2d} leaves={leaves:10d} c3={passed:10d} "
            f"kn={survivors[-1]:6d} fallback={fb:5d} dt={time.perf_counter() - t0:6.2f}s"
        )


def main():
    if not __debug__:
        raise RuntimeError("This certificate requires assertions; omit -O.")
    t_all = time.perf_counter()
    verify_legal_box(WITNESS_RHO)
    verify_nine_witness_on_square(WITNESS_RHO)
    exclude_through_six(RHO)
    # Exact c_2 upper bound for n = 7 on B_rho: 21*(1 + 2*s_hi) - t_min*s_lo*17 < 0 => cost <= 16
    t_min = F(3) - RHO
    s_lo = (F(3) - RHO) ** 2 / (F(3) + RHO)
    s_hi = F(3) + RHO
    assert 21 * (1 + 2 * s_hi) - t_min * s_lo * 17 < 0
    # Exact affine-in-s' c_2 upper bound for n = 8 on B_rho:
    #   c_2(s', t_min) = 28 + (56 - t_min*cost)*s' - (t_min - s')*t_min*rp,  0 <= rp <= cost // 3.
    # Verify c_2 < 0 at both endpoints for cost = 22 and strictly decreasing slope in cost for all cost >= 22.
    assert 28 + (56 - t_min * 22) * s_lo < 0
    assert 28 + (56 - t_min * 22) * s_hi + (s_hi - t_min) * t_min * (22 // 3) < 0
    assert -t_min * s_lo < 0 and -t_min * s_hi + (s_hi - t_min) * t_min / 3 < 0
    log("[n=8 cost>=22] Certified c_2(s', t_min) < 0 everywhere on B_rho")
    # Runtime exactness cross-check of _batch_uv_newton_f32 on K_8 and an 8-cycle against faddeev_N_exact
    _chk_graphs = [
        tuple(255 ^ (1 << i) for i in range(8)),
        tuple(1 << ((i + 1) % 8) for i in range(8)),
    ]
    _chk_pk = np.array([sum(ms[i] << (8 * i) for i in range(8)) for ms in _chk_graphs], dtype=np.uint64)
    _chk_b = []
    for _ms in _chk_graphs:
        _ue, _ve, _, _ = faddeev_N_exact(_ms, 8)
        _chk_b.append([1] + [_ue[m] + _ve[m - 1] for m in range(1, 9)])
    _ut, _vt, _okt = _batch_uv_newton_f32(_chk_pk, np.array(_chk_b, dtype=np.int64), 8)
    assert bool(_okt.all())
    for _i, _ms in enumerate(_chk_graphs):
        _ue, _ve, _, _ = faddeev_N_exact(_ms, 8)
        assert _ut[_i].tolist() == _ue and _vt[_i].tolist() == _ve
    exclude_order_vectorized(7, 16, RHO)
    exclude_order_vectorized(8, 18, RHO)
    exclude_n8_high_L(21, RHO)
    log(
        f"[DONE] Uniform 2D minimality n_min(eps, delta) = 9 certified on |s-3|,|t-3|<={RHO} "
        f"(with n=9 positive control certified on |s-3|,|t-3|<={WITNESS_RHO}) "
        f"in {time.perf_counter() - t_all:.2f}s"
    )
    print(json.dumps({"interval": ["9", "9"]}))


if __name__ == "__main__":
    main()
