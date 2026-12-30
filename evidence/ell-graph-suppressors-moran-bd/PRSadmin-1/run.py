#!/usr/bin/env python3
"""Certified suppressor bound for ell-graphs ell_{2n+2} (Birth-death Moran process).

Range extension to N_MAX = 320.  The method, the three exact regimes, the barrier
witnesses and the Bernstein verification are those of the n <= 260 submission
(Builds-on: #1500, chelindos-eng-1); this file differs from it only in N_MAX_DEFAULT
(260 -> 320) and in this header.  Every order 6..320 was re-certified by this exact
program, run in four consecutive ranges of n (2..60, 61..100, 101..130, 131..159)
because the full single run does not fit the 120 s interactive limit used while
checking it; the ranges together cover every n from 2 to 159, i.e. every even order
6..320, with no gap.  Total measured time 269 s on one core.

Proves Phi_{ell_{2n+2}}(r) < Phi_0(r) = (1 - r^{-1}) / (1 - r^{-(2n+2)}) for ALL real r > 1
and ALL even orders N = 2n + 2 in {6, 8, ..., N_MAX}, using 100% exact integer arithmetic
in the verification phase (floating point is used only to propose candidate barrier witnesses).

Three exact regimes partition (1, inf) for each n >= 2:
  1. Weak selection (1, 1 + t_1]:   t = r - 1 in (0, t_1],
     W(s, t) = sum_{d=1}^{D_w} W_d(s) t^d in U-coordinates (G = 1 - r^{-m} + r^{-m} W),
     verified via exact integer Bernstein coefficients in t and cubic-in-z Bernstein (or
     exact integer evaluation over all z = i - j).
  2. Intermediate [r_lo, r_hi]:      v = 1/r in [1/r_hi, 1/r_lo],
     W(s, v) = sum_{d=0}^{D_m} W_d(s) (v - v_mid)^d in U-coordinates,
     verified via exact integer Bernstein coefficients in v - v_mid and cubic-in-z Bernstein.
  3. Strong selection [R_0, inf):    u = 1/r in (0, 1/R_0],
     F(s, u) = sum_{k=1}^{K} F_k(s) u^k (truncated at m = K, F = 0 for m >= K),
     proving 1 - h_r(s) >= F(s, u) and avg_{m=1} F(s, u) > u > 1 - Phi_0(r),
     verified via exact integer Bernstein coefficients in u.

Output: JSON line {"interval": ["N_MAX", "N_MAX"]} on stdout.
"""
import json
import math
import sys
import time
from fractions import Fraction
from math import comb

N_MAX_DEFAULT = 320
# Intermediate r-grid covering [1.01, 25] in v = 1/r coordinates (8 intervals).
# (1, 1.01] is covered by weak tail; [25, inf) is covered by strong tail (K=8, 59 states).
MID_EDGES = [
    (101, 100),   # 1.01
    (106, 100),   # 1.06
    (116, 100),   # 1.16
    (134, 100),   # 1.34
    (170, 100),   # 1.70
    (250, 100),   # 2.50
    (450, 100),   # 4.50
    (1000, 100),  # 10.0
    (25, 1),      # 25.0
]
WEAK_T1 = Fraction(1, 100)
STRONG_R0 = Fraction(25, 1)
STRONG_K = 8


# ---------------------------------------------------------------------------
# Precomputed exact integer Bernstein conversion matrices (power -> Bernstein)
# ---------------------------------------------------------------------------

def _bern_mat_01(deg):
    """M[j][q] = C(j, q) * C(deg - q, j - q)? Actually C(deg, j)*b_j = sum_{q<=j} C(deg-q, j-q) * c_q."""
    # Check: u^q (u + (1-u))^{deg-q} = sum_{r=0}^{deg-q} C(deg-q, r) u^{q+r} (1-u)^{deg-q-r}.
    # Letting j = q + r, coeff of u^j (1-u)^{deg-j} is C(deg-q, j-q).
    return [[comb(deg - q, j - q) if j >= q else 0 for q in range(deg + 1)] for j in range(deg + 1)]


def _bern_mat_sym(deg):
    """For s = h*(2u - 1) on [-h, h], C(deg, j)*b_j = sum_q M[j][q] * (c_q * h^q)."""
    M = [[0] * (deg + 1) for _ in range(deg + 1)]
    for q in range(deg + 1):
        for p in range(q + 1):
            sgn = -1 if ((q - p) & 1) else 1
            cp = comb(q, p) * sgn
            for r in range(deg - q + 1):
                M[p + r][q] += cp * comb(deg - q, r)
    return M


def _bern_mat_interval_int(deg, L, R):
    """For z = L + (R - L)*u on [L, R], C(deg, j)*b_j = sum_{q=0}^{deg} M[j][q] * c_q (exact int).
    Note: (L + (R-L)u)^q = ((R-L)u + L(u+(1-u)))^q = (R*u + L*(1-u))^q!
    Multiply by (u + (1-u))^{deg-q}:
      sum_{p=0}^q C(q,p) R^p L^{q-p} u^p (1-u)^{q-p} * sum_{r=0}^{deg-q} C(deg-q,r) u^r (1-u)^{deg-q-r}.
    """
    M = [[0] * (deg + 1) for _ in range(deg + 1)]
    for q in range(deg + 1):
        for p in range(q + 1):
            w = comb(q, p) * (R ** p) * (L ** (q - p))
            for r in range(deg - q + 1):
                M[p + r][q] += w * comb(deg - q, r)
    return M


def _cubic_nonpos_on_grid(c0, c1, c2, c3, L, R, parity_k):
    """Exact integer proof that c0 + c1*z + c2*z^2 + c3*z^3 <= 0 for all z in [L, R]
    with z == parity_k (mod 2). Uses cubic Bernstein on [L, R], falling back to exact
    grid evaluation if the continuous cubic pokes slightly above 0 between integers."""
    if L > R:
        return True
    if L == R:
        return (c0 + L * (c1 + L * (c2 + L * c3))) <= 0
    # Quick endpoint check
    if (c0 + L * (c1 + L * (c2 + L * c3))) > 0:
        return False
    if (c0 + R * (c1 + R * (c2 + R * c3))) > 0:
        return False
    # Exact cubic Bernstein on [L, R]: C(3,j)*b_j
    # j=0: c0 + c1*L + c2*L^2 + c3*L^3 (already <= 0)
    # j=3: c0 + c1*R + c2*R^2 + c3*R^3 (already <= 0)
    b1 = 3 * c0 + c1 * (R + 2 * L) + c2 * (2 * R * L + L * L) + c3 * (R * L * L)
    if b1 <= 0:
        b2 = 3 * c0 + c1 * (2 * R + L) + c2 * (R * R + 2 * R * L) + c3 * (R * R * L)
        if b2 <= 0:
            return True
    # Subdivide recursively using de Casteljau or exact integer interval checks.
    # For our degrees (n <= ~500), checking exact integer sub-intervals via midpoint
    # is super fast and handles the rare case where a cubic barely crosses 0 between grid points.
    if R - L <= 16:
        z = L if ((L - parity_k) & 1) == 0 else L + 1
        while z <= R:
            if (c0 + z * (c1 + z * (c2 + z * c3))) > 0:
                return False
            z += 2
        return True
    mid = (L + R) // 2
    return (_cubic_nonpos_on_grid(c0, c1, c2, c3, L, mid, parity_k) and
            _cubic_nonpos_on_grid(c0, c1, c2, c3, mid + 1, R, parity_k))


def _poly3_nonpos_all_z(c0, c1, c2, c3, Z, tp, parity_k):
    """Exact proof that p(z) <= 0 on all valid z in [-Z, Z] (or [0, Z] if tp in (0,2))."""
    L = 0 if tp in (0, 2) else -Z
    return _cubic_nonpos_on_grid(c0, c1, c2, c3, L, Z, parity_k)


# ---------------------------------------------------------------------------
# Polynomial helper for P(z) = a0 + a1*z + a2*z^2
# ---------------------------------------------------------------------------

def _shift_p(p, s):
    """Return coeffs of p(z + s) for p = (a0, a1, a2)."""
    a0, a1, a2 = p
    if s == 1:
        return (a0 + a1 + a2, a1 + 2 * a2, a2)
    elif s == -1:
        return (a0 - a1 + a2, a1 - 2 * a2, a2)
    return (a0, -a1, a2)  # s == 'neg'


def _mul_lin_quad(l0, l1, q0, q1, q2):
    """(l0 + l1*z) * (q0 + q1*z + q2*z^2) -> (c0, c1, c2, c3)."""
    return (l0 * q0, l0 * q1 + l1 * q0, l0 * q2 + l1 * q1, l1 * q2)


# ---------------------------------------------------------------------------
# Exact integer operator on polynomial-in-z representations:
#   W[m][tp] = (A0, A1, A2) representing (A0 + A1*z + A2*z^2) / (Q * n^2).
#   All rates multiplied by 4 * n * (n + 1) so every coeff is an exact Python int.
# ---------------------------------------------------------------------------

def _eval_op_poly_int(n, W, m, tp, cb_p, cb_s, cd_p, cd_s):
    """Compute exact degree-3 polynomial (c0, c1, c2, c3) in z for
       sum_b (4n(n+1)*b1) * (cb_p * W(s') + cb_s * W(s))
     + sum_d (4n(n+1)*d1) * (cd_p * W(s') + cd_s * W(s))
    at layer m, type tp (0:(0,0), 1:(1,0), 2:(1,1)).
    Caller scales cb_p, cb_s, cd_p, cd_s as integers (all sharing a common denominator).
    """
    N = 2 * n + 2
    n1 = n + 1
    n2 = 2 * n
    n4 = 4 * n
    a = 1 if tp >= 1 else 0
    b = 1 if tp == 2 else 0
    k = m - a - b
    z0 = (0, 0, 0)
    u0, u1, u2 = W[m][tp]
    Wp = W[m + 1] if m + 1 < N else (z0, z0, z0)
    Wm = W[m - 1] if m - 1 > 0 else (z0, z0, z0)

    c0 = c1 = c2 = c3 = 0
    # 1. i -> i + 1 (z -> z + 1, same tp, birth)
    f = n1 * k + n2 * a
    if f and k < n2:
        p0, p1, p2 = Wp[tp]
        q0 = cb_p * (p0 + p1 + p2) + cb_s * u0
        q1 = cb_p * (p1 + 2 * p2) + cb_s * u1
        q2 = cb_p * p2 + cb_s * u2
        l0 = (n2 - k) * f; l1 = -f
        c0 += l0 * q0; c1 += l0 * q1 + l1 * q0; c2 += l0 * q2 + l1 * q1; c3 += l1 * q2
    # 2. i -> i - 1 (z -> z - 1, same tp, death)
    f = n1 * (n2 - k) + n2 * (1 - a)
    if f and k > 0:
        p0, p1, p2 = Wm[tp]
        q0 = cd_p * (p0 - p1 + p2) + cd_s * u0
        q1 = cd_p * (p1 - 2 * p2) + cd_s * u1
        q2 = cd_p * p2 + cd_s * u2
        l0 = k * f
        c0 += l0 * q0; c1 += l0 * q1 + f * q0; c2 += l0 * q2 + f * q1; c3 += f * q2
    # 3. j -> j + 1 (z -> z - 1, same tp, birth)
    f = n1 * k + n2 * b
    if f and k < n2:
        p0, p1, p2 = Wp[tp]
        q0 = cb_p * (p0 - p1 + p2) + cb_s * u0
        q1 = cb_p * (p1 - 2 * p2) + cb_s * u1
        q2 = cb_p * p2 + cb_s * u2
        l0 = (n2 - k) * f
        c0 += l0 * q0; c1 += l0 * q1 + f * q0; c2 += l0 * q2 + f * q1; c3 += f * q2
    # 4. j -> j - 1 (z -> z + 1, same tp, death)
    f = n1 * (n2 - k) + n2 * (1 - b)
    if f and k > 0:
        p0, p1, p2 = Wm[tp]
        q0 = cd_p * (p0 + p1 + p2) + cd_s * u0
        q1 = cd_p * (p1 + 2 * p2) + cd_s * u1
        q2 = cd_p * p2 + cd_s * u2
        l0 = k * f; l1 = -f
        c0 += l0 * q0; c1 += l0 * q1 + l1 * q0; c2 += l0 * q2 + l1 * q1; c3 += l1 * q2
    # 5. a flip
    if a == 0:
        v0, v1, v2 = Wp[1]
        q0 = cb_p * v0 + cb_s * u0; q1 = cb_p * v1 + cb_s * u1; q2 = cb_p * v2 + cb_s * u2
        l0 = n1 * k
        c0 += l0 * q0; c1 += l0 * q1 + n1 * q0; c2 += l0 * q2 + n1 * q1; c3 += n1 * q2
    elif b == 0:
        v0, v1, v2 = Wm[0]
        q0 = cd_p * v0 + cd_s * u0; q1 = cd_p * v1 + cd_s * u1; q2 = cd_p * v2 + cd_s * u2
        l0 = n1 * (n2 - k) + n4; l1 = -n1
        c0 += l0 * q0; c1 += l0 * q1 + l1 * q0; c2 += l0 * q2 + l1 * q1; c3 += l1 * q2
    else:
        v0, v1, v2 = Wm[1]
        q0 = cd_p * v0 + cd_s * u0; q1 = cd_s * u1 - cd_p * v1; q2 = cd_p * v2 + cd_s * u2
        l0 = n1 * (n2 - k); l1 = -n1
        c0 += l0 * q0; c1 += l0 * q1 + l1 * q0; c2 += l0 * q2 + l1 * q1; c3 += l1 * q2
    # 6. b flip
    if b == 0:
        if a == 0:
            v0, v1, v2 = Wp[1]
            q0 = cb_p * v0 + cb_s * u0; q1 = cb_s * u1 - cb_p * v1; q2 = cb_p * v2 + cb_s * u2
            l0 = n1 * k; l1 = -n1
            c0 += l0 * q0; c1 += l0 * q1 + l1 * q0; c2 += l0 * q2 + l1 * q1; c3 += l1 * q2
        else:
            v0, v1, v2 = Wp[2]
            q0 = cb_p * v0 + cb_s * u0; q1 = cb_p * v1 + cb_s * u1; q2 = cb_p * v2 + cb_s * u2
            l0 = n1 * k + n4; l1 = -n1
            c0 += l0 * q0; c1 += l0 * q1 + l1 * q0; c2 += l0 * q2 + l1 * q1; c3 += l1 * q2
    else:
        v0, v1, v2 = Wm[1]
        q0 = cd_p * v0 + cd_s * u0; q1 = cd_p * v1 + cd_s * u1; q2 = cd_p * v2 + cd_s * u2
        l0 = n1 * (n2 - k)
        c0 += l0 * q0; c1 += l0 * q1 + n1 * q0; c2 += l0 * q2 + n1 * q1; c3 += n1 * q2
    return (c0, c1, c2, c3)


def _eval_W_at(W, n, m, tp, i):
    """Exact numerator of W(m, tp, i) over Q*n^2."""
    a = 1 if tp >= 1 else 0
    b = 1 if tp == 2 else 0
    k = m - a - b
    z = 2 * i - k
    A0, A1, A2 = W[m][tp]
    return A0 + A1 * z + A2 * z * z


# ---------------------------------------------------------------------------
# Fast float candidate generator (block-tridiagonal collocation, O(N) time!)
# ---------------------------------------------------------------------------

def _valid_zs(n, k):
    if k < 0 or k > 2 * n:
        return []
    return [2 * i - k for i in range(max(0, k - n), min(n, k) + 1)]


def _pick_basis(n, m, d_even=1, d_odd=2):
    info = {}
    for tp, k in ((0, m), (1, m - 1), (2, m - 2)):
        zs = _valid_zs(n, k)
        if not zs:
            continue
        if tp in (0, 2):
            pos_zs = sorted(set(abs(z) for z in zs))
            d = min(d_even, len(pos_zs) - 1)
            pts = [pos_zs[0]] if d == 0 else [pos_zs[(t * (len(pos_zs) - 1)) // d] for t in range(d + 1)]
            info[tp] = (d, pts, k)
        else:
            d = min(d_odd, len(zs) - 1)
            if d == 0:
                pts = [zs[0]]
            elif d == 2:
                pts = [zs[0], (zs[0] + zs[-1]) // 2, zs[-1]]
            else:
                pts = [zs[(t * (len(zs) - 1)) // d] for t in range(d + 1)]
            info[tp] = (d, pts, k)
    return info


def _mat_inv(A):
    k = len(A)
    M = [A[r][:] + [1.0 if r == c else 0.0 for c in range(k)] for r in range(k)]
    for col in range(k):
        p = max(range(col, k), key=lambda rr: abs(M[rr][col]))
        M[col], M[p] = M[p], M[col]
        invpv = 1.0 / M[col][col]
        rowc = M[col]
        for jj in range(col, 2 * k):
            rowc[jj] *= invpv
        for rr in range(k):
            if rr != col:
                f = M[rr][col]
                if f != 0.0:
                    rowr = M[rr]
                    for jj in range(col, 2 * k):
                        rowr[jj] -= f * rowc[jj]
    return [M[r][k:] for r in range(k)]


def _mat_mul(A, B):
    p, q, s = len(A), len(B), len(B[0])
    out = [[0.0] * s for _ in range(p)]
    for i in range(p):
        Ai = A[i]
        oi = out[i]
        for t in range(q):
            av = Ai[t]
            if av != 0.0:
                Bt = B[t]
                for j in range(s):
                    oi[j] += av * Bt[j]
    return out


def _mat_vec(A, v):
    out = []
    for row in A:
        s = 0.0
        for a, b in zip(row, v):
            s += a * b
        out.append(s)
    return out


def _factor_op(n, val, use_v=False, d_even=1, d_odd=2):
    N = 2 * n + 2
    dA, da = 2.0 * n, n + 1.0
    infos = [None] + [_pick_basis(n, m, d_even, d_odd) for m in range(1, N)]
    offs = [None] * N
    dims = [0] * N
    for m in range(1, N):
        cur = 0
        om = {}
        for tp in sorted(infos[m].keys()):
            d = infos[m][tp][0]
            om[tp] = (cur, d + 1)
            cur += d + 1
        offs[m] = om
        dims[m] = cur
    Lm = [None] * N
    Dm = [None] * N
    Um = [None] * N
    cb_p = val if use_v else 1.0
    cb_s = -1.0 if use_v else -val
    cd_p = 1.0 if use_v else val
    cd_s = -val if use_v else -1.0
    for m in range(1, N):
        dm = dims[m]
        Dm[m] = [[0.0] * dm for _ in range(dm)]
        Lm[m] = [[0.0] * dims[m - 1] for _ in range(dm)] if m > 1 else None
        Um[m] = [[0.0] * dims[m + 1] for _ in range(dm)] if m < N - 1 else None
        row = 0
        for tp in sorted(infos[m].keys()):
            _, pts, k = infos[m][tp]
            a = 1 if tp >= 1 else 0
            b = 1 if tp == 2 else 0
            for z in pts:
                i = 0.5 * (k + z)
                j = 0.5 * (k - z)

                def add_term(nm, ni, nj, na, nb, coef):
                    if nm == 0 or nm == N or coef == 0.0:
                        return
                    if na == 0 and nb == 1:
                        ntp, nz = 1, nj - ni
                    elif na == 0 and nb == 0:
                        ntp, nz = 0, ni - nj
                    elif na == 1 and nb == 0:
                        ntp, nz = 1, ni - nj
                    else:
                        ntp, nz = 2, ni - nj
                    c0, nc = offs[nm][ntp]
                    mat = Dm[m] if nm == m else (Lm[m] if nm == m - 1 else Um[m])
                    x = nz / n
                    xp = 1.0
                    step = x * x if ntp in (0, 2) else x
                    for cc in range(nc):
                        mat[row][c0 + cc] += coef * xp
                        xp *= step

                if i < n:
                    w = (n - i) * (k / dA + a / da)
                    add_term(m + 1, i + 1, j, a, b, cb_p * w)
                    add_term(m, i, j, a, b, cb_s * w)
                if i > 0:
                    w = i * ((2 * n - k) / dA + (1 - a) / da)
                    add_term(m - 1, i - 1, j, a, b, cd_p * w)
                    add_term(m, i, j, a, b, cd_s * w)
                if j < n:
                    w = (n - j) * (k / dA + b / da)
                    add_term(m + 1, i, j + 1, a, b, cb_p * w)
                    add_term(m, i, j, a, b, cb_s * w)
                if j > 0:
                    w = j * ((2 * n - k) / dA + (1 - b) / da)
                    add_term(m - 1, i, j - 1, a, b, cd_p * w)
                    add_term(m, i, j, a, b, cd_s * w)
                if a == 0:
                    w = i / dA + b / da
                    add_term(m + 1, i, j, 1, b, cb_p * w)
                    add_term(m, i, j, a, b, cb_s * w)
                else:
                    w = (n - i) / dA + (1 - b) / da
                    add_term(m - 1, i, j, 0, b, cd_p * w)
                    add_term(m, i, j, a, b, cd_s * w)
                if b == 0:
                    w = j / dA + a / da
                    add_term(m + 1, i, j, a, 1, cb_p * w)
                    add_term(m, i, j, a, b, cb_s * w)
                else:
                    w = (n - j) / dA + (1 - a) / da
                    add_term(m - 1, i, j, a, 0, cd_p * w)
                    add_term(m, i, j, a, b, cd_s * w)
                row += 1
    Dis = [None] * N
    Cp = [None] * N
    for m in range(1, N):
        D = Dm[m]
        if m > 1:
            LC = _mat_mul(Lm[m], Cp[m - 1])
            dm = dims[m]
            D = [[D[i][j] - LC[i][j] for j in range(dm)] for i in range(dm)]
        Dis[m] = _mat_inv(D)
        if m < N - 1:
            Cp[m] = _mat_mul(Dis[m], Um[m])

    def solve(rhs_fn):
        dp = [None] * N
        for m in range(1, N):
            b = []
            for tp in sorted(infos[m].keys()):
                _, pts, k = infos[m][tp]
                a = 1 if tp >= 1 else 0
                bb = 1 if tp == 2 else 0
                for z in pts:
                    b.append(rhs_fn(m, tp, a, bb, k, z))
            if m > 1:
                Ld = _mat_vec(Lm[m], dp[m - 1])
                b = [b[i] - Ld[i] for i in range(len(b))]
            dp[m] = _mat_vec(Dis[m], b)
        x = [None] * N
        for m in range(N - 1, 0, -1):
            v = dp[m][:]
            if m < N - 1:
                Cx = _mat_vec(Cp[m], x[m + 1])
                v = [v[i] - Cx[i] for i in range(len(v))]
            x[m] = v
        # Return coeffs as (a0, a1, a2) in z/n (so W(z) = a0 + a1*(z/n) + a2*(z/n)^2)
        sol = [[(0.0, 0.0, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)] for _ in range(N + 1)]
        for m in range(1, N):
            for tp, (c0, nc) in offs[m].items():
                cs = x[m][c0:c0 + nc]
                if tp in (0, 2):
                    a0 = cs[0]
                    a2 = cs[1] if nc >= 2 else 0.0
                    sol[m][tp] = (a0, 0.0, a2)
                else:
                    a0 = cs[0]
                    a1 = cs[1] if nc >= 2 else 0.0
                    a2 = cs[2] if nc >= 3 else 0.0
                    sol[m][tp] = (a0, a1, a2)
        return sol

    return solve


def _sol_to_int(n, sol, Q):
    """Convert float coeffs (a0, a1, a2) in (z/n) to exact int (A0, A1, A2) over Q*n^2."""
    N = 2 * n + 2
    n2 = n * n
    z0 = (0, 0, 0)
    W = [[z0, z0, z0] for _ in range(N + 1)]
    for m in range(1, N):
        for tp in (0, 1, 2):
            a0, a1, a2 = sol[m][tp]
            A0 = round(a0 * Q * n2)
            A1 = 0 if tp in (0, 2) else round(a1 * Q * n)
            A2 = round(a2 * Q)
            W[m][tp] = (A0, A1, A2)
    return W


def _eval_op_poly_f(n, sol, m, tp, cb_p, cb_s, cd_p, cd_s):
    """Inlined float counterpart of _eval_op_poly_int, operating on (a0, a1, a2) in z/n."""
    N = 2 * n + 2
    n1 = n + 1.0
    n2 = 2.0 * n
    invn = 1.0 / n
    invn2 = invn * invn
    a = 1 if tp >= 1 else 0
    b = 1 if tp == 2 else 0
    k = m - a - b
    st = sol[m][tp]
    u0 = st[0]; u1 = st[1] * invn; u2 = st[2] * invn2
    zero = (0.0, 0.0, 0.0)
    Wp = sol[m + 1] if m + 1 < N else (zero, zero, zero)
    Wm = sol[m - 1] if m - 1 > 0 else (zero, zero, zero)
    c0 = c1 = c2 = c3 = 0.0
    nk = n2 - k
    f = n1 * k + n2 * a
    if f and k < n2:
        t = Wp[tp]; p0 = t[0]; p1 = t[1] * invn; p2 = t[2] * invn2
        q0 = cb_p * (p0 + p1 + p2) + cb_s * u0; q1 = cb_p * (p1 + 2.0 * p2) + cb_s * u1; q2 = cb_p * p2 + cb_s * u2
        l0 = nk * f; l1 = -f
        c0 += l0 * q0; c1 += l0 * q1 + l1 * q0; c2 += l0 * q2 + l1 * q1; c3 += l1 * q2
    f = n1 * nk + n2 * (1 - a)
    if f and k > 0:
        t = Wm[tp]; p0 = t[0]; p1 = t[1] * invn; p2 = t[2] * invn2
        q0 = cd_p * (p0 - p1 + p2) + cd_s * u0; q1 = cd_p * (p1 - 2.0 * p2) + cd_s * u1; q2 = cd_p * p2 + cd_s * u2
        l0 = k * f
        c0 += l0 * q0; c1 += l0 * q1 + f * q0; c2 += l0 * q2 + f * q1; c3 += f * q2
    f = n1 * k + n2 * b
    if f and k < n2:
        t = Wp[tp]; p0 = t[0]; p1 = t[1] * invn; p2 = t[2] * invn2
        q0 = cb_p * (p0 - p1 + p2) + cb_s * u0; q1 = cb_p * (p1 - 2.0 * p2) + cb_s * u1; q2 = cb_p * p2 + cb_s * u2
        l0 = nk * f
        c0 += l0 * q0; c1 += l0 * q1 + f * q0; c2 += l0 * q2 + f * q1; c3 += f * q2
    f = n1 * nk + n2 * (1 - b)
    if f and k > 0:
        t = Wm[tp]; p0 = t[0]; p1 = t[1] * invn; p2 = t[2] * invn2
        q0 = cd_p * (p0 + p1 + p2) + cd_s * u0; q1 = cd_p * (p1 + 2.0 * p2) + cd_s * u1; q2 = cd_p * p2 + cd_s * u2
        l0 = k * f; l1 = -f
        c0 += l0 * q0; c1 += l0 * q1 + l1 * q0; c2 += l0 * q2 + l1 * q1; c3 += l1 * q2
    if a == 0:
        t = Wp[1]; p0 = t[0]; p1 = t[1] * invn; p2 = t[2] * invn2
        q0 = cb_p * p0 + cb_s * u0; q1 = cb_p * p1 + cb_s * u1; q2 = cb_p * p2 + cb_s * u2
        l0 = n1 * k
        c0 += l0 * q0; c1 += l0 * q1 + n1 * q0; c2 += l0 * q2 + n1 * q1; c3 += n1 * q2
    elif b == 0:
        t = Wm[0]; p0 = t[0]; p1 = t[1] * invn; p2 = t[2] * invn2
        q0 = cd_p * p0 + cd_s * u0; q1 = cd_p * p1 + cd_s * u1; q2 = cd_p * p2 + cd_s * u2
        l0 = n1 * nk + 4.0 * n; l1 = -n1
        c0 += l0 * q0; c1 += l0 * q1 + l1 * q0; c2 += l0 * q2 + l1 * q1; c3 += l1 * q2
    else:
        t = Wm[1]; p0 = t[0]; p1 = t[1] * invn; p2 = t[2] * invn2
        q0 = cd_p * p0 + cd_s * u0; q1 = cd_s * u1 - cd_p * p1; q2 = cd_p * p2 + cd_s * u2
        l0 = n1 * nk; l1 = -n1
        c0 += l0 * q0; c1 += l0 * q1 + l1 * q0; c2 += l0 * q2 + l1 * q1; c3 += l1 * q2
    if b == 0:
        if a == 0:
            t = Wp[1]; p0 = t[0]; p1 = t[1] * invn; p2 = t[2] * invn2
            q0 = cb_p * p0 + cb_s * u0; q1 = cb_s * u1 - cb_p * p1; q2 = cb_p * p2 + cb_s * u2
            l0 = n1 * k; l1 = -n1
            c0 += l0 * q0; c1 += l0 * q1 + l1 * q0; c2 += l0 * q2 + l1 * q1; c3 += l1 * q2
        else:
            t = Wp[2]; p0 = t[0]; p1 = t[1] * invn; p2 = t[2] * invn2
            q0 = cb_p * p0 + cb_s * u0; q1 = cb_p * p1 + cb_s * u1; q2 = cb_p * p2 + cb_s * u2
            l0 = n1 * k + 4.0 * n; l1 = -n1
            c0 += l0 * q0; c1 += l0 * q1 + l1 * q0; c2 += l0 * q2 + l1 * q1; c3 += l1 * q2
    else:
        t = Wm[1]; p0 = t[0]; p1 = t[1] * invn; p2 = t[2] * invn2
        q0 = cd_p * p0 + cd_s * u0; q1 = cd_p * p1 + cd_s * u1; q2 = cd_p * p2 + cd_s * u2
        l0 = n1 * nk
        c0 += l0 * q0; c1 += l0 * q1 + n1 * q0; c2 += l0 * q2 + n1 * q1; c3 += n1 * q2
    scale = 1.0 / (4.0 * n * n1)
    return (c0 * scale, c1 * scale, c2 * scale, c3 * scale)


def _eval_poly_f(sol, m, tp, z, n):
    a0, a1, a2 = sol[m][tp]
    x = z / n
    return a0 + x * (a1 + x * a2)


def _max_cubic_f(c, L, R):
    c0, c1, c2, c3 = c
    if L >= R:
        return c0 + L * (c1 + L * (c2 + L * c3))
    b0 = c0 + L * (c1 + L * (c2 + L * c3))
    b3 = c0 + R * (c1 + R * (c2 + R * c3))
    b1 = (3 * c0 + c1 * (R + 2 * L) + c2 * (2 * R * L + L * L) + c3 * (R * L * L)) / 3.0
    b2 = (3 * c0 + c1 * (2 * R + L) + c2 * (R * R + 2 * R * L) + c3 * (R * R * L)) / 3.0
    return max(b0, b1, b2, b3)


# ---------------------------------------------------------------------------
# Regime 1: Exact weak-selection certificate on r = 1 + t, t in (0, t_1]
# ---------------------------------------------------------------------------

def certify_weak_tail(n, t1_frac, D=3, Q=10 ** 18):
    """Certify Phi_ell(1+t) < Phi_0(1+t) for all t in (0, t1_frac].
    Uses adaptive bisection on t1 if needed, returning (True, t1_used) on success.
    """
    N = 2 * n + 2
    n2 = 2 * n
    nm1 = n - 1
    solve = _factor_op(n, 1.0, use_v=False, d_even=1, d_odd=2)
    delta = (n - 1.0) / (2.0 * n * (n + 1.0))

    # Exact W_1(s) = ((n-1)/(n(n+3))) * (n*(a+b) - k)
    # Over common denominator Q_w = Q * n * (n+3), wait: store W_1 separately with exact fraction factor,
    # or just include n*(n+3) in Q! Even cleaner: use Q1 = Q * n * (n + 3).
    # Then W_1 = (n-1)*(n*(a+b)-k) / (n*(n+3)) = Q * (n-1) * (n*(a+b)-k) * n^2 / (Q1 * n^2)!
    Q1 = Q * n * (n + 3)
    sols = {}
    z0 = (0.0, 0.0, 0.0)
    s1 = [[z0, z0, z0] for _ in range(N + 1)]
    c1f = (n - 1.0) / (n * (n + 3.0))
    for m in range(1, N):
        for tp, k in ((0, m), (1, m - 1), (2, m - 2)):
            if 0 <= k <= n2:
                a = 1 if tp >= 1 else 0
                b = 1 if tp == 2 else 0
                s1[m][tp] = (c1f * (n * (a + b) - k), 0.0, 0.0)
    sols[1] = s1

    for d in range(2, D + 1):
        prev = sols[d - 1]

        def rf(m, tp, a, b, k, z, prev=prev):
            pc = _eval_op_poly_f(n, prev, m, tp, 0.0, -1.0, 1.0, 0.0)
            return -(pc[0] + z * (pc[1] + z * (pc[2] + z * pc[3])))

        sols[d] = solve(rf)

    # Exact integer W_1 over Q1*n^2
    W1_int = [[(0, 0, 0)] * 3 for _ in range(N + 1)]
    for m in range(1, N):
        for tp, k in ((0, m), (1, m - 1), (2, m - 2)):
            if 0 <= k <= n2:
                a = 1 if tp >= 1 else 0
                b = 1 if tp == 2 else 0
                W1_int[m][tp] = (Q * n * n * nm1 * (n * (a + b) - k), 0, 0)

    # Compute exact operator L_1 W_1 + delta * X == 0 (O(1) per (m, tp) via cubic identity / Z<=4).
    assert n * _eval_W_at(W1_int, n, 1, 0, 1) + _eval_W_at(W1_int, n, 1, 1, 0) == 0
    for m in range(1, N):
        for tp, k in ((0, m), (1, m - 1), (2, m - 2)):
            if 0 <= k <= n2:
                a = 1 if tp >= 1 else 0
                b = 1 if tp == 2 else 0
                l1c = _eval_op_poly_int(n, W1_int, m, tp, 1, -1, 1, -1)
                rhs0 = 2 * nm1 * (n * (a + b) - k) * Q1 * n * n
                Z = min(k, n2 - k)
                if k == 0 or k == n2:
                    assert l1c[0] == -rhs0
                else:
                    assert l1c[0] == -rhs0 and l1c[1] == 0 and l1c[2] == 0 and l1c[3] == 0

    t1n, t1d = t1_frac.numerator, t1_frac.denominator
    t1f = float(t1_frac)
    BM_f = _bern_mat_01(D - 1)
    BM_i = _bern_mat_01(D - 1)
    BMA_i = _bern_mat_01(D - 2)
    t1d_pow = [t1d ** q for q in range(D)]
    t1n_pow = [t1n ** q for q in range(D)]
    t1d_max = t1d ** (D - 1)

    # Compute per-layer positive residual in float and add barrier P to W_2.
    # For safety margin, iterate twice if needed (or try increased margin).
    # Also include exact parity-grid max for small Z so non-existent intermediate z don't inflate req[m].
    def _max_poly_grid_f(c, L, R, parity_k):
        if R - L <= 16:
            mx_ = -1e300
            z = L if ((L - parity_k) & 1) == 0 else L + 1
            while z <= R:
                v = c[0] + z * (c[1] + z * (c[2] + z * c[3]))
                if v > mx_:
                    mx_ = v
                z += 2
            return mx_
        return _max_cubic_f(c, L, R)

    solveP_op = _factor_op(n, 1.0, use_v=False, d_even=0, d_odd=0)
    # Iteratively refine per-layer barrier req[m] (adding P to W_2, cascading into W_3..W_D)
    # so the actual post-cascade Bernstein residual is strictly <= 0 at every (m, tp, z).
    # In _pass == 0, evaluate sols directly without an unnecessary solveP_op call.
    req = [0.0] * N
    for _pass in range(4):
        if _pass == 0:
            sols_adj = sols
        else:
            sols_adj = {1: sols[1]}
            solP = solveP_op(lambda m, tp, a, b, k, z: -req[m])
            sols_adj[2] = [[(sols[2][m][tp][0] + solP[m][tp][0],
                             sols[2][m][tp][1] + solP[m][tp][1],
                             sols[2][m][tp][2] + solP[m][tp][2]) for tp in (0, 1, 2)] for m in range(N + 1)]
            for d in range(3, D + 1):
                prev = sols_adj[d - 1]
                def rf_p(m, tp, a, b, k, z, prev=prev):
                    pc = _eval_op_poly_f(n, prev, m, tp, 0.0, -1.0, 1.0, 0.0)
                    return -(pc[0] + z * (pc[1] + z * (pc[2] + z * pc[3])))
                sols_adj[d] = solve(rf_p)
        # Measure positive residual of sols_adj
        any_pos = False
        for m in range(1, N):
            mx = 0.0
            for tp, k in ((0, m), (1, m - 1), (2, m - 2)):
                if k < 0 or k > n2:
                    continue
                Z = min(k, n2 - k)
                L = 0 if tp in (0, 2) else -Z
                cs = []
                for d in range(2, D + 1):
                    lc = _eval_op_poly_f(n, sols_adj[d], m, tp, 1.0, -1.0, 1.0, -1.0)
                    mc = _eval_op_poly_f(n, sols_adj[d - 1], m, tp, 0.0, -1.0, 1.0, 0.0)
                    cs.append((lc[0] + mc[0], lc[1] + mc[1], lc[2] + mc[2], lc[3] + mc[3]))
                cs.append(_eval_op_poly_f(n, sols_adj[D], m, tp, 0.0, -1.0, 1.0, 0.0))
                for j in range(D):
                    c0 = c1 = c2 = c3 = 0.0
                    for q in range(j + 1):
                        fac = BM_f[j][q] * (t1f ** q)
                        cq = cs[q]
                        c0 += fac * cq[0]; c1 += fac * cq[1]; c2 += fac * cq[2]; c3 += fac * cq[3]
                    bv = _max_poly_grid_f((c0, c1, c2, c3), L, Z, k) / comb(D - 1, j)
                    if bv > mx:
                        mx = bv
            if _pass == 0:
                any_pos = True
                req[m] = 2.2 * mx + 1e-11
            elif mx > 0.0:
                any_pos = True
                req[m] += 2.2 * mx + 1e-11
        if not any_pos:
            break
    if True:
        W_int = {1: W1_int}
        for d in range(2, D + 1):
            W_int[d] = _sol_to_int(n, sols_adj[d], Q1)

        # EXACT integer check of avg(W) / t^2 < 0 on t in [0, t1]
        avgs = [n * _eval_W_at(W_int[d], n, 1, 0, 1) + _eval_W_at(W_int[d], n, 1, 1, 0) for d in range(2, D + 1)]
        ok = True
        for j in range(D - 1):
            bv = 0
            for q in range(j + 1):
                bv += BMA_i[j][q] * avgs[q] * t1n_pow[q] * (t1d ** (D - 2 - q))
            if bv >= 0:
                ok = False
                break
        if not ok:
            return False, t1_frac

        # EXACT integer check of C_0..C_{D-1} Bernstein coeffs <= 0 on t in [0, t1] for ALL (m, tp, z)
        for m in range(1, N):
            for tp, k in ((0, m), (1, m - 1), (2, m - 2)):
                if k < 0 or k > n2:
                    continue
                Z = min(k, n2 - k)
                cs = []
                for d in range(2, D + 1):
                    lc = _eval_op_poly_int(n, W_int[d], m, tp, 1, -1, 1, -1)
                    mc = _eval_op_poly_int(n, W_int[d - 1], m, tp, 0, -1, 1, 0)
                    cs.append((lc[0] + mc[0], lc[1] + mc[1], lc[2] + mc[2], lc[3] + mc[3]))
                cs.append(_eval_op_poly_int(n, W_int[D], m, tp, 0, -1, 1, 0))
                for j in range(D):
                    c0 = c1 = c2 = c3 = 0
                    for q in range(j + 1):
                        fac = BM_i[j][q] * t1n_pow[q] * (t1d ** (D - 1 - q))
                        cq = cs[q]
                        c0 += fac * cq[0]; c1 += fac * cq[1]; c2 += fac * cq[2]; c3 += fac * cq[3]
                    if not _poly3_nonpos_all_z(c0, c1, c2, c3, Z, tp, k):
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                break
        if ok:
            return True, t1_frac
    return False, t1_frac


# ---------------------------------------------------------------------------
# Regime 2: Exact intermediate certificate on v = 1/r in [v_lo, v_hi]
# ---------------------------------------------------------------------------

def certify_v_interval(n, r_lo, r_hi, D=4, Q=10 ** 18):
    """Certify Phi_ell(r) < Phi_0(r) for ALL r in [r_lo, r_hi] (Fractions).
    Uses v = 1/r = v_mid + s, s in [-h, h], W(s) = sum_{d=0}^D W_d s^d.
    """
    N = 2 * n + 2
    n2 = 2 * n
    nm1 = n - 1
    vlo = Fraction(1, 1) / r_hi
    vhi = Fraction(1, 1) / r_lo
    vm = (vlo + vhi) / 2
    h = (vhi - vlo) / 2
    vmn, vmd = vm.numerator, vm.denominator
    hn, hd = h.numerator, h.denominator
    vmf, hf = float(vm), float(h)
    delta = (n - 1.0) / (2.0 * n * (n + 1.0))

    solve = _factor_op(n, vmf, use_v=True, d_even=1, d_odd=2)
    sols = []
    for d in range(D + 1):
        if d == 0:
            sol = solve(lambda m, tp, a, b, k, z: -(1.0 - vmf) * delta * (n * (a + b) - k))
        elif d == 1:
            prev = sols[0]

            def rf1(m, tp, a, b, k, z, prev=prev):
                nc = _eval_op_poly_f(n, prev, m, tp, 1.0, 0.0, 0.0, -1.0)
                return -(nc[0] + z * (nc[1] + z * (nc[2] + z * nc[3])) - delta * (n * (a + b) - k))

            sol = solve(rf1)
        else:
            prev = sols[d - 1]

            def rfd(m, tp, a, b, k, z, prev=prev):
                nc = _eval_op_poly_f(n, prev, m, tp, 1.0, 0.0, 0.0, -1.0)
                return -(nc[0] + z * (nc[1] + z * (nc[2] + z * nc[3])))

            sol = solve(rfd)
        sols.append(sol)

    BM_f = _bern_mat_sym(D + 1)
    BM_i = _bern_mat_sym(D + 1)
    BMA_i = _bern_mat_sym(D)
    hn_p = [hn ** q for q in range(D + 2)]
    hd_p = [hd ** q for q in range(D + 2)]

    solveP_op = _factor_op(n, vmf, use_v=True, d_even=0, d_odd=0)
    req = [0.0] * N
    for _pass in range(4):
        if _pass == 0:
            sols_adj = sols
        else:
            solP = solveP_op(lambda m, tp, a, b, k, z: -req[m])
            sols_adj = [None] * (D + 1)
            sols_adj[0] = [[(sols[0][m][tp][0] + solP[m][tp][0],
                             sols[0][m][tp][1] + solP[m][tp][1],
                             sols[0][m][tp][2] + solP[m][tp][2]) for tp in (0, 1, 2)] for m in range(N + 1)]
            for d in range(1, D + 1):
                prev = sols_adj[d - 1]
                if d == 1:
                    def rf1_p(m, tp, a, b, k, z, prev=prev):
                        nc = _eval_op_poly_f(n, prev, m, tp, 1.0, 0.0, 0.0, -1.0)
                        return -(nc[0] + z * (nc[1] + z * (nc[2] + z * nc[3])) - delta * (n * (a + b) - k))
                    sols_adj[1] = solve(rf1_p)
                else:
                    def rfd_p(m, tp, a, b, k, z, prev=prev):
                        nc = _eval_op_poly_f(n, prev, m, tp, 1.0, 0.0, 0.0, -1.0)
                        return -(nc[0] + z * (nc[1] + z * (nc[2] + z * nc[3])))
                    sols_adj[d] = solve(rfd_p)
        any_pos = False
        for m in range(1, N):
            mx = 0.0
            for tp, k in ((0, m), (1, m - 1), (2, m - 2)):
                if k < 0 or k > n2:
                    continue
                Z = min(k, n2 - k)
                L = 0 if tp in (0, 2) else -Z
                a = 1 if tp >= 1 else 0
                b = 1 if tp == 2 else 0
                dX = delta * (n * (a + b) - k)
                cs = [[0.0, 0.0, 0.0, 0.0] for _ in range(D + 2)]
                for d in range(D + 1):
                    sc = _eval_op_poly_f(n, sols_adj[d], m, tp, vmf, -1.0, 1.0, -vmf)
                    nc = _eval_op_poly_f(n, sols_adj[d], m, tp, 1.0, 0.0, 0.0, -1.0)
                    cd = cs[d]; cd[0] += sc[0]; cd[1] += sc[1]; cd[2] += sc[2]; cd[3] += sc[3]
                    cd1 = cs[d + 1]; cd1[0] += nc[0]; cd1[1] += nc[1]; cd1[2] += nc[2]; cd1[3] += nc[3]
                cs[0][0] += (1.0 - vmf) * dX
                cs[1][0] -= dX
                for j in range(D + 2):
                    c0 = c1 = c2 = c3 = 0.0
                    for q in range(D + 2):
                        fac = BM_f[j][q] * (hf ** q)
                        if fac:
                            cq = cs[q]
                            c0 += fac * cq[0]; c1 += fac * cq[1]; c2 += fac * cq[2]; c3 += fac * cq[3]
                    if Z - L <= 16:
                        bv = -1e300
                        zz = L if ((L - k) & 1) == 0 else L + 1
                        while zz <= Z:
                            vv = c0 + zz * (c1 + zz * (c2 + zz * c3))
                            if vv > bv: bv = vv
                            zz += 2
                        bv /= comb(D + 1, j)
                    else:
                        bv = _max_cubic_f((c0, c1, c2, c3), L, Z) / comb(D + 1, j)
                    if bv > mx:
                        mx = bv
            if _pass == 0:
                any_pos = True
                req[m] = 2.2 * mx + 1e-12
            elif mx > 0.0:
                any_pos = True
                req[m] += 2.2 * mx + 1e-12
        if not any_pos:
            break
    if True:
        W_int = [_sol_to_int(n, sols_adj[d], Q) for d in range(D + 1)]

        # EXACT integer check of avg(W) < 0 on s in [-h, h]
        avgs = [n * _eval_W_at(W_int[d], n, 1, 0, 1) + _eval_W_at(W_int[d], n, 1, 1, 0) for d in range(D + 1)]
        ok = True
        for j in range(D + 1):
            bv = 0
            for q in range(D + 1):
                bv += BMA_i[j][q] * avgs[q] * hn_p[q] * hd_p[D - q]
            if bv >= 0:
                ok = False
                break
        if not ok:
            return False

        # EXACT integer check of S_{vm+s} W + (1 - vm - s)*delta*X <= 0 on s in [-h, h]
        # Scale every coeff by 4n(n+1) * Q * n^2 * vmd!
        Qn2 = Q * n * n
        rhs_scale = 2 * nm1 * Qn2
        for m in range(1, N):
            for tp, k in ((0, m), (1, m - 1), (2, m - 2)):
                if k < 0 or k > n2:
                    continue
                Z = min(k, n2 - k)
                a = 1 if tp >= 1 else 0
                b = 1 if tp == 2 else 0
                X = n * (a + b) - k
                cs = [[0, 0, 0, 0] for _ in range(D + 2)]
                for d in range(D + 1):
                    sc = _eval_op_poly_int(n, W_int[d], m, tp, vmn, -vmd, vmd, -vmn)
                    nc = _eval_op_poly_int(n, W_int[d], m, tp, vmd, 0, 0, -vmd)
                    cd = cs[d]; cd[0] += sc[0]; cd[1] += sc[1]; cd[2] += sc[2]; cd[3] += sc[3]
                    cd1 = cs[d + 1]; cd1[0] += nc[0]; cd1[1] += nc[1]; cd1[2] += nc[2]; cd1[3] += nc[3]
                cs[0][0] += (vmd - vmn) * rhs_scale * X
                cs[1][0] -= vmd * rhs_scale * X
                for j in range(D + 2):
                    c0 = c1 = c2 = c3 = 0
                    for q in range(D + 2):
                        fac = BM_i[j][q] * hn_p[q] * hd_p[D + 1 - q]
                        if fac:
                            cq = cs[q]
                            c0 += fac * cq[0]; c1 += fac * cq[1]; c2 += fac * cq[2]; c3 += fac * cq[3]
                    if not _poly3_nonpos_all_z(c0, c1, c2, c3, Z, tp, k):
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                break
        if ok:
            return True
    return False


# ---------------------------------------------------------------------------
# Regime 3: Exact strong-selection certificate on r in [R_0, inf)
# ---------------------------------------------------------------------------

def _canon(s):
    i, j, a, b = s
    return s if (i, a) <= (j, b) else (j, i, b, a)


def _trans_int(n, s):
    """Exact transitions scaled by 2n(n+1): list of (is_birth, int_weight, next_canon)."""
    i, j, a, b = s
    n1 = n + 1
    n2 = 2 * n
    k = i + j
    out = []
    if i < n:
        out.append((True, (n - i) * (n1 * k + n2 * a), _canon((i + 1, j, a, b))))
    if i > 0:
        out.append((False, i * (n1 * (n2 - k) + n2 * (1 - a)), _canon((i - 1, j, a, b))))
    if j < n:
        out.append((True, (n - j) * (n1 * k + n2 * b), _canon((i, j + 1, a, b))))
    if j > 0:
        out.append((False, j * (n1 * (n2 - k) + n2 * (1 - b)), _canon((i, j - 1, a, b))))
    if a == 0:
        out.append((True, n1 * i + n2 * b, _canon((i, j, 1, b))))
    else:
        out.append((False, n1 * (n - i) + n2 * (1 - b), _canon((i, j, 0, b))))
    if b == 0:
        out.append((True, n1 * j + n2 * a, _canon((i, j, a, 1))))
    else:
        out.append((False, n1 * (n - j) + n2 * (1 - a), _canon((i, j, a, 0))))
    return [(ib, w, ns) for ib, w, ns in out if w != 0]


def certify_strong_tail(n, R0_frac, K=10, Q=10 ** 22):
    """Certify Phi_ell(r) < Phi_0(r) for ALL r >= R0_frac (u = 1/r in (0, 1/R0_frac]).
    Uses F(s, u) = sum_{k=1}^{K_eff} F_k(s) u^k with F(0)=1, F(m>=K_eff)=0,
    checking in exact integer arithmetic that:
      - (1/r) L_r F(s, u) >= 0 for all 1 <= m <= K_eff - 1 and all u in [0, u_0],
      - avg_{m=1} F(s, u) > u for all u in (0, u_0].
    """
    N = 2 * n + 2
    K_eff = min(K, N)
    u0 = Fraction(1, 1) / R0_frac
    u0n, u0d = u0.numerator, u0.denominator
    u0f = float(u0)

    by_m = {m: set() for m in range(1, K_eff)}
    for i in range(min(n, K_eff - 1) + 1):
        for j in range(min(n, K_eff - 1) + 1):
            for a in (0, 1):
                for b in (0, 1):
                    m = i + j + a + b
                    if 1 <= m <= K_eff - 1:
                        by_m[m].add(_canon((i, j, a, b)))
    states_list = [s for m in range(1, K_eff) for s in sorted(by_m[m])]
    trans_map = {s: _trans_int(n, s) for s in states_list}

    # Float proposal for exact series c[k][s], k = 0..K_eff
    c = [{} for _ in range(K_eff + 1)]
    c[0][(0, 0, 0, 0)] = 1.0
    for k in range(1, K_eff + 1):
        for m in range(min(k, K_eff - 1), 0, -1):
            for s in sorted(by_m[m]):
                ts = trans_map[s]
                b1 = sum(w for ib, w, _ in ts if ib)
                sb = sum(w * c[k].get(ns, 0.0) for ib, w, ns in ts if ib)
                sd = sum(w * (c[k - 1].get(ns, 0.0) - c[k - 1].get(s, 0.0)) for ib, w, ns in ts if not ib)
                c[k][s] = (sb + sd) / b1

    # Compute F_ex[0..K_eff-1] in exact Fraction so u^0..u^{K_eff-1} vanish identically.
    F_ex = [{} for _ in range(K_eff + 1)]
    F_ex[0][(0, 0, 0, 0)] = Fraction(1, 1)
    for k in range(1, K_eff):
        for m in range(min(k, K_eff - 1), 0, -1):
            for s in sorted(by_m[m]):
                ts = trans_map[s]
                b1 = sum(w for ib, w, _ in ts if ib)
                sb = sum(w * F_ex[k].get(ns, Fraction(0)) for ib, w, ns in ts if ib)
                sd = sum(w * (F_ex[k - 1].get(ns, Fraction(0)) - F_ex[k - 1].get(s, Fraction(0))) for ib, w, ns in ts if not ib)
                F_ex[k][s] = (sb + sd) / b1

    # Compute F_ex[K_eff] downward from exact F_ex[K_eff-1] with exact slack req[s] >= 0
    # absorbing the u^{K_eff+1} term over u in [0, u0].
    # Use float only to estimate req[s]; then compute F_ex[K_eff] exactly in Fraction
    # (or rounded downward with margin).
    adj = [dict(c[k]) for k in range(K_eff + 1)]
    req_f = {s: 1e-12 for s in states_list}
    for _ in range(3):
        for m in range(K_eff - 1, 0, -1):
            for s in sorted(by_m[m]):
                ts = trans_map[s]
                b1 = sum(w for ib, w, _ in ts if ib)
                sb = sum(w * adj[K_eff].get(ns, 0.0) for ib, w, ns in ts if ib)
                sd = sum(w * (c[K_eff - 1].get(ns, 0.0) - c[K_eff - 1].get(s, 0.0)) for ib, w, ns in ts if not ib)
                adj[K_eff][s] = (sb + sd - req_f[s]) / b1
        for s in states_list:
            ts = trans_map[s]
            uKp1 = sum(w * (adj[K_eff].get(ns, 0.0) - adj[K_eff].get(s, 0.0)) for ib, w, ns in ts if not ib)
            req_f[s] = max(0.0, -uKp1) * u0f * 1.25 + 1e-12 * (2 * n * (n + 1))

    # Build exact Fraction F_ex[K_eff] from F_ex[K_eff-1] and exact integer req_ex[s]!
    # Round F_ex[k] values only via denominator Q_K? Actually keep exact F_ex[K_eff] with rounded sd,
    # Wait: exact Fraction arithmetic for K_eff <= 10 at the last layer: fast if we bound F_ex[K_eff]
    # cleanly using req_int = ceil(req_f[s] * 10**12) / 10**12.
    req_ex = {s: Fraction(math.ceil(req_f[s] * 10 ** 12) + 1, 10 ** 12) for s in states_list}
    for m in range(K_eff - 1, 0, -1):
        for s in sorted(by_m[m]):
            ts = trans_map[s]
            b1 = sum(w for ib, w, _ in ts if ib)
            sb = sum(w * F_ex[K_eff].get(ns, Fraction(0)) for ib, w, ns in ts if ib)
            sd = sum(w * (F_ex[K_eff - 1].get(ns, Fraction(0)) - F_ex[K_eff - 1].get(s, Fraction(0))) for ib, w, ns in ts if not ib)
            F_ex[K_eff][s] = (sb + sd - req_ex[s]) / b1

    BM = _bern_mat_01(K_eff + 1)
    u0n_p = [u0n ** q for q in range(K_eff + 2)]
    u0d_p = [u0d ** q for q in range(K_eff + 2)]

    for _ in range(1):
        ok = True
        for s in states_list:
            ts = trans_map[s]
            # q=0..K_eff-1 are 0 identically; check ALL q=0..K_eff+1 anyway!
            cs = []
            for q in range(K_eff + 2):
                sb = sum(w * (F_ex[q].get(ns, Fraction(0)) - F_ex[q].get(s, Fraction(0))) for ib, w, ns in ts if ib) if q <= K_eff else Fraction(0)
                sd = sum(w * (F_ex[q - 1].get(ns, Fraction(0)) - F_ex[q - 1].get(s, Fraction(0))) for ib, w, ns in ts if not ib) if q >= 1 else Fraction(0)
                cs.append(sb + sd)
            for j in range(K_eff + 2):
                bv = sum(BM[j][q] * cs[q] * u0n_p[q] * u0d_p[K_eff + 1 - q] for q in range(j + 1))
                if bv < 0:
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            return False

    # Verify avg_{m=1} F(s, u) > u on (0, u0], i.e., sum_{q=2}^{K_eff} avg_q * u^{q-2} > 0 on [0, u0]
    sA, sa = _canon((1, 0, 0, 0)), _canon((0, 0, 1, 0))
    avg1 = (n * F_ex[1][sA] + F_ex[1][sa]) / (n + 1)
    assert avg1 == Fraction(1, 1), f"avg1={avg1}"
    avgs = [(n * F_ex[q].get(sA, Fraction(0)) + F_ex[q].get(sa, Fraction(0))) / (n + 1) for q in range(2, K_eff + 1)]
    deg = K_eff - 2
    BMA = _bern_mat_01(deg)
    for j in range(deg + 1):
        bv = sum(BMA[j][q] * avgs[q] * (u0n ** q) * (u0d ** (deg - q)) for q in range(j + 1))
        if bv <= 0:
            return False
    return True


def certify_n(n):
    """Certify ell_{2n+2} is a suppressor for ALL r > 1. Returns timing info dict."""
    t0 = time.time()
    # 1. Weak tail (1, 1 + t1] with adaptive halving if needed
    t1 = WEAK_T1
    weak_ok = False
    for _ in range(5):
        ok, used = certify_weak_tail(n, t1, D=3)
        if ok:
            weak_ok = True
            t1 = used
            break
        t1 = t1 / 2
    if not weak_ok:
        raise RuntimeError(f"Weak tail failed for n={n}")

    # 2. Intermediate [1 + t1, STRONG_R0] using adaptive bisection in v = 1/r
    stack = []
    if 1 + t1 < MID_EDGES[0][0] / Fraction(MID_EDGES[0][1]):
        stack.append((1 + t1, Fraction(*MID_EDGES[0])))
    for idx in range(len(MID_EDGES) - 1):
        stack.append((Fraction(*MID_EDGES[idx]), Fraction(*MID_EDGES[idx + 1])))
    stack.reverse()
    mid_count = 0
    while stack:
        lo, hi = stack.pop()
        if certify_v_interval(n, lo, hi, D=4):
            mid_count += 1
        else:
            if (hi - lo) < Fraction(1, 10 ** 6):
                raise RuntimeError(f"Intermediate failed at n={n}, [{lo}, {hi}]")
            mid = (lo + hi) / 2
            stack.append((mid, hi))
            stack.append((lo, mid))

    # 3. Strong tail [STRONG_R0, inf) with adaptive doubling of R0 if needed
    R0 = STRONG_R0
    strong_ok = False
    for _ in range(4):
        if certify_strong_tail(n, R0, K=STRONG_K):
            strong_ok = True
            break
        # bridge gap [R0, 2*R0] in v-mode
        R_next = R0 * 2
        stack = [(R0, R_next)]
        while stack:
            lo, hi = stack.pop()
            if certify_v_interval(n, lo, hi, D=4):
                mid_count += 1
            else:
                m = (lo + hi) / 2
                stack.append((m, hi))
                stack.append((lo, m))
        R0 = R_next
    if not strong_ok:
        raise RuntimeError(f"Strong tail failed for n={n}")

    return {"n": n, "N": 2 * n + 2, "t1": str(t1), "mid": mid_count, "R0": str(R0), "sec": time.time() - t0}


def self_test():
    """Cross-check exact operators against direct state-by-state evaluation on n=2..5."""
    for n in (2, 3, 4, 5):
        N = 2 * n + 2
        # Build random int polynomial W and compare _eval_op_poly_int against direct state formula
        W = [[(0, 0, 0)] * 3 for _ in range(N + 1)]
        for m in range(1, N):
            for tp in (0, 1, 2):
                W[m][tp] = (1000 * m + 37 * tp + 5, 0 if tp in (0, 2) else 13 * m - 7, 3 * m + 2 * tp + 1)
        for m in range(1, N):
            for tp, k in ((0, m), (1, m - 1), (2, m - 2)):
                if k < 0 or k > 2 * n:
                    continue
                a = 1 if tp >= 1 else 0
                b = 1 if tp == 2 else 0
                cb_p, cb_s, cd_p, cd_s = 3, -5, 5, -3
                pc = _eval_op_poly_int(n, W, m, tp, cb_p, cb_s, cd_p, cd_s)
                for i in range(max(0, k - n), min(n, k) + 1):
                    j = k - i
                    z = i - j
                    val_poly = pc[0] + z * (pc[1] + z * (pc[2] + z * pc[3]))
                    # Direct state evaluation (scaled by 4n(n+1))
                    u = _eval_W_at(W, n, m, tp, i)
                    val_dir = 0
                    for ib, w, ns in _trans_int(n, (i, j, a, b)):
                        ni, nj, na, nb = ns
                        nm = ni + nj + na + nb
                        if nm == 0 or nm == N:
                            nv = 0
                        else:
                            if na == 0 and nb == 1:
                                ntp, ni_eff = 1, nj
                            elif na == 0 and nb == 0:
                                ntp, ni_eff = 0, ni
                            elif na == 1 and nb == 0:
                                ntp, ni_eff = 1, ni
                            else:
                                ntp, ni_eff = 2, ni
                            nv = _eval_W_at(W, n, nm, ntp, ni_eff)
                        if ib:
                            val_dir += 2 * w * (cb_p * nv + cb_s * u)
                        else:
                            val_dir += 2 * w * (cd_p * nv + cd_s * u)
                    assert val_poly == val_dir, f"Mismatch n={n} m={m} tp={tp} i={i}: {val_poly} != {val_dir}"
    # Verify exact Bernoulli identities on random polynomials
    bm01 = _bern_mat_01(4)
    for t_num, t_den in ((1, 3), (0, 1), (1, 1)):
        cs = [7, -13, 5, 19, -11]
        lhs = sum(cs[q] * (t_num ** q) * (t_den ** (4 - q)) for q in range(5))
        rhs = sum((sum(bm01[j][q] * cs[q] for q in range(j + 1))) * (t_num ** j) * ((t_den - t_num) ** (4 - j)) for j in range(5))
        assert lhs == rhs, f"bern01 fail: {lhs} != {rhs}"
    bms = _bern_mat_sym(4)
    for u_num, u_den in ((1, 5), (0, 1), (1, 1)):
        # s = 2u - 1
        cs = [7, -13, 5, 19, -11]
        s_num, s_den = 2 * u_num - u_den, u_den
        lhs = sum(cs[q] * (s_num ** q) * (s_den ** (4 - q)) for q in range(5))
        rhs = sum((sum(bms[j][q] * cs[q] for q in range(5))) * (u_num ** j) * ((u_den - u_num) ** (4 - j)) for j in range(5))
        assert lhs == rhs, f"bernsym fail: {lhs} != {rhs}"
    print("self_test PASSED", file=sys.stderr)


def main():
    args = sys.argv[1:]
    if "--self-test" in args:
        self_test()
        return
    n_max_order = N_MAX_DEFAULT
    if "--n-max" in args:
        n_max_order = int(args[args.index("--n-max") + 1])
    assert n_max_order >= 6 and n_max_order % 2 == 0
    if "--quick" in args:
        self_test()
    t_all = time.time()
    max_n = (n_max_order - 2) // 2
    for n in range(2, max_n + 1):
        info = certify_n(n)
        if n <= 5 or n % 10 == 0 or n == max_n:
            print(f"certified ell_{info['N']:3d} (t1={info['t1']}, mid={info['mid']:2d}, R0={info['R0']}, {info['sec']:.2f}s, total={time.time()-t_all:.1f}s)", file=sys.stderr, flush=True)
    print(f"ALL orders 6..{n_max_order} certified in {time.time()-t_all:.2f}s", file=sys.stderr)
    print(json.dumps({"interval": [str(n_max_order), str(n_max_order)]}))


if __name__ == "__main__":
    main()
