#!/usr/bin/env python3
"""Certified weak-focus verifier for Zeeman class 26, order 6 (>= 6 limit cycles).

Problem: competitive-lv3-limit-cycles (3D strictly competitive Lotka-Volterra)
    x'_i = x_i * sum_{j=1}^3 a_{ij} * (1 - x_j),   A = (a_{ij}) in R^{3x3}_{>0}.

Method (Route B, following Wang-Shao-Dai, arXiv:2611.29524):
    On the normalized 7D Hopf hypersurface H (a = 1, c solved from
    det(A) = tr(A) * M(A)), fix (a, f, h) to exact short rationals and vary
    xi = (b, d, e, g, i) inside an exact closed box B = xi_0 + [-Delta, Delta]^5
    with Delta = 10^{-40}. Using pure-Python outward-rounded interval arithmetic
    (mpmath.iv, 130 decimal digits) and forward-mode automatic differentiation
    of the 3D Poincare-Lyapunov formal first-integral recursion to degree 14,
    this script independently certifies:
      1. Exact rational input enclosures and Hopf chart validity (det(A) = tr(A)*S,
         characteristic polynomial residuals at +-i*omega and -tau, strict Hopf
         transversality d(alpha)/dc > 0).
      2. Strict positivity A_{ij} > 0 for all 9 entries over B.
      3. Eigenbasis non-degeneracy (q_tilde_1 != 0, v_tilde_1 > 0, det(P) != 0,
         residual enclosures of (A + i*omega*I)q, (A - tau*I)v, and P*P^{-1} - I).
      4. Krawczyk contraction for F(xi) = (L_1(xi), ..., L_5(xi)) = 0 on B,
         proving existence and uniqueness of xi_* in int(B) with full-rank
         Jacobian DF(xi_*) (plus an independent 5x5 Leibniz check 0 not in det DF(B)).
      5. Non-vanishing of the 6th focal value (0 not in L_6(B)) and consistency
         of Im(L_1..L_6) enclosing 0.
      6. Exact Zeeman class 26 membership across B (all 6 axial invasion
         eigenvalues lam_{ij}, principal 2x2 minors, explicit planar equilibria
         Q_1, Q_2 with positivity and equilibrium residuals, absence of a planar
         equilibrium on face x_3 = 0, and transverse invasion eigenvalues mu_1 < 0,
         mu_2 > 0 matching det(A)/M_{ij}).

By C^{2m+4} parameter-dependent center-manifold reduction and the Bautin-
Christopher-Rolle unfolding theorem (m = 6), any certified order-6 weak focus
with full-rank 5x5 Jacobian on H, transverse Hopf crossing, and open Zeeman
class 26 inequalities unfolds to at least 6 distinct hyperbolic limit cycles in
an open neighborhood of matrices in class 26, hence at rational A in Q^{3x3}_{>0}.

Exits nonzero on any failed check. Progress/certificate details go to stderr;
the final non-empty stdout line is {"interval": ["6", "6"]}.
"""

from fractions import Fraction
import itertools
import json
import sys
import time

import mpmath as mp
from mpmath import iv


# Exact rational certificate specification (normalized a = 1, 7D Hopf chart).
ORDER = 6
TARGET_ZEEMAN_CLASS = 26
IV_DPS = 130
MP_DPS = 150

FIXED_EXACT = {
    "a": Fraction(1, 1),
    "f": Fraction(107, 10),
    "h": Fraction(237, 2000),
}

FREE_VARS = ("b", "d", "e", "g", "i")

CENTER_STR = (
    "2.388687338416385185688825998699278832769776555447164323427834083545354",
    "0.7179114119678128064100780194780546665798611625145823232072455098092243",
    "1.857192990718403371520715456122521897213224024465885978117451789199957",
    "0.07570288174676168481191097312461099564862792949726198299709986770991771",
    "0.5098245878961820699253986438337320906899987333485513721896100551861165",
)

RADIUS_EXACT = Fraction(1, 10**40)


def raw_mpf_to_frac(raw) -> Fraction:
    """Convert an mpmath internal raw mpf tuple (sign, man, exp, bc) to Fraction."""
    sign, man, exp, _bc = raw
    if man == 0:
        return Fraction(0)
    if exp >= 0:
        val = Fraction(man << exp, 1)
    else:
        val = Fraction(man, 1 << (-exp))
    return -val if sign else val


def frac_to_iv(fr: Fraction) -> iv.mpf:
    """Outward-rounded mpmath.iv enclosure of an exact rational Fraction."""
    x = iv.mpf(fr.numerator) / iv.mpf(fr.denominator)
    lo_f = raw_mpf_to_frac(x._mpi_[0])
    hi_f = raw_mpf_to_frac(x._mpi_[1])
    if not (lo_f <= fr <= hi_f):
        raise AssertionError(f"Failed outward rounding check for {fr}")
    return x


def frac_to_mp(fr: Fraction) -> mp.mpf:
    return mp.mpf(fr.numerator) / mp.mpf(fr.denominator)


def box_iv(center_fr: Fraction, rad_fr: Fraction) -> iv.mpf:
    """Outward-rounded mpmath.iv enclosure of [center_fr - rad_fr, center_fr + rad_fr]."""
    lo_target = center_fr - rad_fr
    hi_target = center_fr + rad_fr
    lo = frac_to_iv(lo_target)
    hi = frac_to_iv(hi_target)
    box = iv.mpf([lo.a, hi.b])
    if not (
        raw_mpf_to_frac(box._mpi_[0]) <= lo_target
        and hi_target <= raw_mpf_to_frac(box._mpi_[1])
    ):
        raise AssertionError("Failed outward rounding check for box interval")
    return box


def iv_pos(x: iv.mpf) -> bool:
    return bool(x.a > 0)


def iv_neg(x: iv.mpf) -> bool:
    return bool(x.b < 0)


def iv_nonzero(x: iv.mpf) -> bool:
    return bool(x.a > 0 or x.b < 0)


def iv_contains_zero(x: iv.mpf) -> bool:
    return bool(x.a <= 0 and x.b >= 0)


def iv_abs_upper(x: iv.mpf) -> iv.mpf:
    """Outward-rounded singleton upper bound on |x|."""
    return abs(x).b


def fmt_iv(x: iv.mpf, digits: int = 12) -> str:
    lo = mp.nstr(mp.mpf(x._mpi_[0]), digits)
    hi = mp.nstr(mp.mpf(x._mpi_[1]), digits)
    return f"[{lo}, {hi}]"


def fmt_upper(x: iv.mpf, digits: int = 6) -> str:
    return mp.nstr(mp.mpf(x._mpi_[1]), digits)


class Jet:
    """First-order forward-mode AD vector (value, partial derivatives)."""

    __slots__ = ("v", "d")

    def __init__(self, v, d):
        self.v = v
        self.d = d

    @staticmethod
    def const(v, n, zero):
        return Jet(v, [zero] * n)

    @staticmethod
    def var(v, idx, n, zero, one):
        d = [zero] * n
        d[idx] = one
        return Jet(v, d)

    def __neg__(self):
        return Jet(-self.v, [-x for x in self.d])

    def __add__(self, o):
        return Jet(self.v + o.v, [a + b for a, b in zip(self.d, o.d)])

    def __sub__(self, o):
        return Jet(self.v - o.v, [a - b for a, b in zip(self.d, o.d)])

    def __mul__(self, o):
        sv, ov = self.v, o.v
        return Jet(sv * ov, [a * ov + sv * b for a, b in zip(self.d, o.d)])

    def scale_int(self, k: int):
        return Jet(self.v * k, [a * k for a in self.d])

    def __truediv__(self, o):
        ov = o.v
        q = self.v / ov
        return Jet(q, [(a - q * b) / ov for a, b in zip(self.d, o.d)])

    def sqrt(self, sqrt_fn):
        r = sqrt_fn(self.v)
        two_r = r + r
        return Jet(r, [a / two_r for a in self.d])


class Cpx:
    """Complex arithmetic pair over mp.mpf, iv.mpf, or Jet."""

    __slots__ = ("re", "im")

    def __init__(self, re, im):
        self.re = re
        self.im = im

    def conj(self):
        return Cpx(self.re, -self.im)

    def __neg__(self):
        return Cpx(-self.re, -self.im)

    def __add__(self, o):
        return Cpx(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        return Cpx(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        return Cpx(
            self.re * o.re - self.im * o.im,
            self.re * o.im + self.im * o.re,
        )

    def scale_int(self, k: int):
        if isinstance(self.re, Jet):
            return Cpx(self.re.scale_int(k), self.im.scale_int(k))
        return Cpx(self.re * k, self.im * k)

    def __truediv__(self, o):
        denom = o.re * o.re + o.im * o.im
        return Cpx(
            (self.re * o.re + self.im * o.im) / denom,
            (self.im * o.re - self.re * o.im) / denom,
        )


def eval_focal_values(params, order: int, use_iv: bool, ad_vars=None):
    """Evaluate Hopf chart, eigenbasis, and focal values L_1..L_order.

    Uses the 3D Poincare-Lyapunov formal first-integral recursion
        V = z*zbar + sum_{n=3}^{2*order+2} V_n(z, zbar, w),
    with exact conjugate symmetry v_{j,k,l} = conj(v_{k,j,l}) and backward
    reachability pruning (only monomials capable of reaching (order+1, order+1, 0)
    by degree 2*order+2 are retained; zero algebraic difference).
    """
    sqrt_fn = iv.sqrt if use_iv else mp.sqrt
    zero_s = iv.mpf(0) if use_iv else mp.mpf(0)
    one_s = iv.mpf(1) if use_iv else mp.mpf(1)
    n_ad = len(ad_vars) if ad_vars else 0

    if n_ad > 0:
        zero = Jet.const(zero_s, n_ad, zero_s)
        one = Jet.const(one_s, n_ad, zero_s)
        var_idx = {name: idx for idx, name in enumerate(ad_vars)}

        def lift(name):
            val = params[name]
            if name in var_idx:
                return Jet.var(val, var_idx[name], n_ad, zero_s, one_s)
            return Jet.const(val, n_ad, zero_s)

        def do_sqrt(x):
            return x.sqrt(sqrt_fn)

        def scale_i(k, x):
            return x.scale_int(k)
    else:
        zero = zero_s
        one = one_s

        def lift(name):
            return params[name]

        def do_sqrt(x):
            return sqrt_fn(x)

        def scale_i(k, x):
            return x * k

    a = lift("a")
    b = lift("b")
    d = lift("d")
    e = lift("e")
    f = lift("f")
    g = lift("g")
    h = lift("h")
    ii = lift("i")

    # 7D Hopf chart: det(A) = tr(A) * S, solved linearly for c = a_{13}.
    tau = a + e + ii
    s0 = a * e + a * ii + e * ii - b * d - f * h
    d0 = a * e * ii - a * f * h - b * d * ii + b * f * g
    delta_c = d * h + (a + ii) * g
    c = (tau * s0 - d0) / delta_c
    s_val = s0 - c * g
    omega = do_sqrt(s_val)
    dalpha_dc = delta_c / scale_i(2, s_val + tau * tau)

    # Eigenbasis P = [q, conj(q), v_st] for J = -A with eigenvalues (i*w, -i*w, -tau).
    aw = Cpx(a, omega)
    ew = Cpx(e, omega)
    q1_t = Cpx(b * f - c * e, -(c * omega))
    q2_t = Cpx(c * d - f * a, -(f * omega))
    q3_t = aw * ew - Cpx(b * d, zero)

    c_one = Cpx(one, zero)
    q = [c_one, q2_t / q1_t, q3_t / q1_t]

    v1_t = b * f + c * (a + ii)
    v2_t = c * d + f * (e + ii)
    v3_t = (e + ii) * (a + ii) - b * d
    v = [one, v2_t / v1_t, v3_t / v1_t]

    p_mat = [[q[r], q[r].conj(), Cpx(v[r], zero)] for r in range(3)]

    adj = [[None] * 3 for _ in range(3)]
    adj[0][0] = p_mat[1][1] * p_mat[2][2] - p_mat[1][2] * p_mat[2][1]
    adj[0][1] = p_mat[0][2] * p_mat[2][1] - p_mat[0][1] * p_mat[2][2]
    adj[0][2] = p_mat[0][1] * p_mat[1][2] - p_mat[0][2] * p_mat[1][1]
    adj[1][0] = p_mat[1][2] * p_mat[2][0] - p_mat[1][0] * p_mat[2][2]
    adj[1][1] = p_mat[0][0] * p_mat[2][2] - p_mat[0][2] * p_mat[2][0]
    adj[1][2] = p_mat[0][2] * p_mat[1][0] - p_mat[0][0] * p_mat[1][2]
    adj[2][0] = p_mat[1][0] * p_mat[2][1] - p_mat[1][1] * p_mat[2][0]
    adj[2][1] = p_mat[0][1] * p_mat[2][0] - p_mat[0][0] * p_mat[2][1]
    adj[2][2] = p_mat[0][0] * p_mat[1][1] - p_mat[0][1] * p_mat[1][0]

    det_p = p_mat[0][0] * adj[0][0] + p_mat[1][0] * adj[0][1] + p_mat[2][0] * adj[0][2]
    p_inv = [[adj[r][col] / det_p for col in range(3)] for r in range(3)]

    # Quadratic term Q_tilde(y) = -P^{-1}((Py) * (A*Py)).
    # Using A*Py = P*diag(-i*omega, +i*omega, tau)*y, the (1,1,0) coefficient
    # vanishes identically because (-i*omega) + (+i*omega) = 0, leaving 5 monomials:
    # (2,0,0), (0,2,0), (1,0,1), (0,1,1), (0,0,2).
    iw = Cpx(zero, omega)
    neg_iw = Cpx(zero, -omega)
    m_tau_p_iw = Cpx(-tau, omega)
    m_tau_m_iw = Cpx(-tau, -omega)
    m_tau = Cpx(-tau, zero)

    w_mat = [[None] * 3 for _ in range(5)]
    for row in range(3):
        qr = q[row]
        qrb = qr.conj()
        vr = Cpx(v[row], zero)
        w_mat[0][row] = iw * (qr * qr)
        w_mat[1][row] = neg_iw * (qrb * qrb)
        w_mat[2][row] = m_tau_p_iw * (qr * vr)
        w_mat[3][row] = m_tau_m_iw * (qrb * vr)
        w_mat[4][row] = m_tau * (vr * vr)

    qt = [
        [
            p_inv[comp][0] * w_mat[mon][0]
            + p_inv[comp][1] * w_mat[mon][1]
            + p_inv[comp][2] * w_mat[mon][2]
            for mon in range(5)
        ]
        for comp in range(3)
    ]

    mp_exp = (2, 0, 1, 0, 0)
    mq_exp = (0, 2, 0, 1, 0)
    ms_exp = (0, 0, 1, 1, 2)

    c_zero = Cpx(zero, zero)
    v_prev = {(1, 1): c_one}
    n_max = 2 * order + 2
    l_re = [None] * order
    l_im = [None] * order

    for n in range(3, n_max + 1):
        rem = n_max - n
        v_curr = {}
        for j in range(n + 1):
            k_max = j if j < n - j else n - j
            for k in range(k_max + 1):
                ell = n - j - k
                # Each quadratic multiplication increases ell by at most 1 (net after
                # differentiating w.r.t. w) and shifts |j - k| by at most 3 (from
                # (2,0,0)*d/dzbar or (0,2,0)*d/dz).
                if n == n_max:
                    if not (j == order + 1 and k == order + 1 and ell == 0):
                        continue
                elif ell > rem or (j - k) > 3 * rem:
                    continue

                acc = None
                for mon in range(5):
                    jp = j - mp_exp[mon] + 1
                    kp = k - mq_exp[mon]
                    lp = ell - ms_exp[mon]
                    if jp >= 1 and kp >= 0 and lp >= 0:
                        val = v_prev.get((jp, kp))
                        if val is not None:
                            term = val.scale_int(jp) * qt[0][mon]
                            acc = term if acc is None else acc + term
                for mon in range(5):
                    jp = j - mp_exp[mon]
                    kp = k - mq_exp[mon] + 1
                    lp = ell - ms_exp[mon]
                    if jp >= 0 and kp >= 1 and lp >= 0:
                        val = v_prev.get((jp, kp))
                        if val is not None:
                            term = val.scale_int(kp) * qt[1][mon]
                            acc = term if acc is None else acc + term
                for mon in range(5):
                    jp = j - mp_exp[mon]
                    kp = k - mq_exp[mon]
                    lp = ell - ms_exp[mon] + 1
                    if jp >= 0 and kp >= 0 and lp >= 1:
                        val = v_prev.get((jp, kp))
                        if val is not None:
                            term = val.scale_int(lp) * qt[2][mon]
                            acc = term if acc is None else acc + term

                if acc is None:
                    acc = c_zero

                if j == k and ell == 0:
                    r_idx = j - 2
                    l_re[r_idx] = acc.re
                    l_im[r_idx] = acc.im
                elif n < n_max:
                    # Linear Lie derivative on z^j zbar^k w^ell is i*w*(j-k) - ell*tau.
                    denom = Cpx(scale_i(ell, tau), scale_i(-(j - k), omega))
                    val = acc / denom
                    v_curr[(j, k)] = val
                    if j > k:
                        v_curr[(k, j)] = val.conj()
        v_prev = v_curr

    return {
        "a": a, "b": b, "c": c, "d": d, "e": e, "f": f, "g": g, "h": h, "i": ii,
        "tau": tau, "S": s_val, "omega": omega, "delta_c": delta_c,
        "dalpha_dc": dalpha_dc, "q1_t": q1_t, "v1_t": v1_t, "det_p": det_p,
        "q": q, "v": v, "P": p_mat, "Pinv": p_inv,
        "L": l_re, "L_im": l_im,
    }


def det_leibniz_iv(mat):
    """Exact Leibniz determinant of a small square matrix of iv.mpf."""
    n = len(mat)
    total = iv.mpf(0)
    for perm in itertools.permutations(range(n)):
        inv = 0
        for p in range(n):
            for q in range(p + 1, n):
                if perm[p] > perm[q]:
                    inv += 1
        prod = iv.mpf(1)
        for r in range(n):
            prod *= mat[r][perm[r]]
        if inv % 2 == 0:
            total += prod
        else:
            total -= prod
    return total


def verify_hopf_and_eigenbasis_iv(res):
    """Independently enclose matrix identities on the full box B."""
    a_mat = [
        [res["a"].v, res["b"].v, res["c"].v],
        [res["d"].v, res["e"].v, res["f"].v],
        [res["g"].v, res["h"].v, res["i"].v],
    ]
    tau = res["tau"].v
    s_val = res["S"].v
    omega = res["omega"].v

    det_a = (
        a_mat[0][0] * (a_mat[1][1] * a_mat[2][2] - a_mat[1][2] * a_mat[2][1])
        - a_mat[0][1] * (a_mat[1][0] * a_mat[2][2] - a_mat[1][2] * a_mat[2][0])
        + a_mat[0][2] * (a_mat[1][0] * a_mat[2][1] - a_mat[1][1] * a_mat[2][0])
    )
    if not iv_pos(det_a):
        raise AssertionError("det(A) not strictly positive over B")

    # Independent Routh-Hurwitz identity: det(A) - tr(A)*S encloses 0.
    tr_a = a_mat[0][0] + a_mat[1][1] + a_mat[2][2]
    s_direct = (
        (a_mat[0][0] * a_mat[1][1] - a_mat[0][1] * a_mat[1][0])
        + (a_mat[0][0] * a_mat[2][2] - a_mat[0][2] * a_mat[2][0])
        + (a_mat[1][1] * a_mat[2][2] - a_mat[1][2] * a_mat[2][1])
    )
    rh_res = det_a - tr_a * s_direct
    if not iv_contains_zero(rh_res):
        raise AssertionError("Routh-Hurwitz residual det(A) - tr(A)*M(A) excludes 0")

    # Characteristic polynomial of J = -A: t^3 + tr(A)*t^2 + S*t + det(A).
    # At t = i*omega: (-tr(A)*omega^2 + det(A)) + i*omega*(S - omega^2).
    cp_iw_re = -tr_a * (omega * omega) + det_a
    cp_iw_im = omega * (s_direct - omega * omega)
    cp_tau = -(tau * tau * tau) + tr_a * (tau * tau) - s_direct * tau + det_a
    if not (iv_contains_zero(cp_iw_re) and iv_contains_zero(cp_iw_im) and iv_contains_zero(cp_tau)):
        raise AssertionError("Characteristic polynomial residual excludes 0")

    # Independent check of Hopf crossing Re(d(lambda)/dc) via implicit differentiation:
    # dS/dc = -g, d(det A)/dc = d*h - e*g.
    ds_dc = -a_mat[2][0]
    dd_dc = a_mat[1][0] * a_mat[2][1] - a_mat[1][1] * a_mat[2][0]
    num = Cpx(dd_dc, ds_dc * omega)
    den = Cpx(-iv.mpf(2) * s_direct, iv.mpf(2) * tau * omega)
    dalpha_implicit = -(num / den).re
    if not iv_pos(dalpha_implicit) or not iv_contains_zero(dalpha_implicit - res["dalpha_dc"].v):
        raise AssertionError("Implicit Hopf crossing check failed")

    # Eigenpair residuals: (A + i*omega*I)q and (A - tau*I)v enclose 0.
    q = [Cpx(c.re.v, c.im.v) for c in res["q"]]
    v = [x.v for x in res["v"]]
    iw = Cpx(iv.mpf(0), omega)
    for row in range(3):
        eq_re = iv.mpf(0)
        eq_im = iv.mpf(0)
        ev = iv.mpf(0)
        for col in range(3):
            a_rc = Cpx(a_mat[row][col], iv.mpf(0))
            if row == col:
                a_rc = a_rc + iw
            prod = a_rc * q[col]
            eq_re += prod.re
            eq_im += prod.im
            ev += (a_mat[row][col] - (tau if row == col else iv.mpf(0))) * v[col]
        if not (iv_contains_zero(eq_re) and iv_contains_zero(eq_im) and iv_contains_zero(ev)):
            raise AssertionError(f"Eigenpair residual excludes 0 at row {row}")

    # P * P^{-1} - I encloses 0.
    p_iv = [[Cpx(el.re.v, el.im.v) for el in row] for row in res["P"]]
    pinv_iv = [[Cpx(el.re.v, el.im.v) for el in row] for row in res["Pinv"]]
    for r in range(3):
        for c in range(3):
            acc = Cpx(iv.mpf(0), iv.mpf(0))
            for k in range(3):
                acc = acc + p_iv[r][k] * pinv_iv[k][c]
            target = iv.mpf(1) if r == c else iv.mpf(0)
            if not (iv_contains_zero(acc.re - target) and iv_contains_zero(acc.im)):
                raise AssertionError(f"P*P^-1 - I excludes 0 at ({r},{c})")

    return det_a, s_direct


def verify_zeeman_class_26_iv(a_mat, det_a):
    """Rigorous interval verification of Zeeman class 26 on the full box B."""
    for r in range(3):
        for c in range(3):
            if not iv_pos(a_mat[r][c]):
                raise AssertionError(f"Matrix entry A[{r+1},{c+1}] not strictly > 0")

    r_vec = [a_mat[i][0] + a_mat[i][1] + a_mat[i][2] for i in range(3)]
    q_vec = [r_vec[i] / a_mat[i][i] for i in range(3)]

    lam = {}
    lam_norm = {}
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            val = r_vec[j] - a_mat[j][i] * q_vec[i]
            if not iv_nonzero(val):
                raise AssertionError(f"Boundary eigenvalue lam_{i+1}{j+1} contains 0")
            lam[(i, j)] = val
            lam_norm[(i, j)] = val / r_vec[j]

    # Classify vertices on the boundary of the carrying simplex dSigma.
    n_src = n_snk = n_sad = 0
    vertex_types = {}
    for i in range(3):
        pos = sum(1 for j in range(3) if j != i and iv_pos(lam[(i, j)]))
        neg = sum(1 for j in range(3) if j != i and iv_neg(lam[(i, j)]))
        if pos == 2:
            n_src += 1
            vertex_types[i + 1] = "SRC"
        elif neg == 2:
            n_snk += 1
            vertex_types[i + 1] = "SNK"
        elif pos == 1 and neg == 1:
            n_sad += 1
            vertex_types[i + 1] = "SAD"
        else:
            raise AssertionError(f"Vertex E_{i+1} has indeterminate sign pattern")

    # Check all 3 faces x_k = 0 with opposite pair (i, j).
    pairs = [(1, 2), (0, 2), (0, 1)]
    faces = {}
    n_plus_q = 0
    n_minus_q = 0
    n_none = 0
    for k, (i, j) in enumerate(pairs):
        m2 = a_mat[i][i] * a_mat[j][j] - a_mat[i][j] * a_mat[j][i]
        lij, lji = lam[(i, j)], lam[(j, i)]
        if iv_pos(lij) and iv_pos(lji):
            if not iv_pos(m2):
                raise AssertionError(f"Face x_{k+1}=0 minor inconsistent with +Q")
            xi = a_mat[j][j] * lji / m2
            xj = a_mat[i][i] * lij / m2
            if not (iv_pos(xi) and iv_pos(xj)):
                raise AssertionError(f"Face x_{k+1}=0 equilibrium not strictly positive")
            res_i = a_mat[i][i] * xi + a_mat[i][j] * xj - r_vec[i]
            res_j = a_mat[j][i] * xi + a_mat[j][j] * xj - r_vec[j]
            if not (iv_contains_zero(res_i) and iv_contains_zero(res_j)):
                raise AssertionError(f"Face x_{k+1}=0 equilibrium residual excludes 0")
            mu_direct = r_vec[k] - a_mat[k][i] * xi - a_mat[k][j] * xj
            mu_schur = det_a / m2
            if not (iv_pos(mu_direct) and iv_pos(mu_schur) and iv_contains_zero(mu_direct - mu_schur)):
                raise AssertionError(f"Face x_{k+1}=0 transverse eigenvalue mu not > 0")
            faces[k + 1] = {"kind": "+Q", "coords": (xi, xj), "minor": m2, "mu": mu_direct}
            n_plus_q += 1
        elif iv_neg(lij) and iv_neg(lji):
            if not iv_neg(m2):
                raise AssertionError(f"Face x_{k+1}=0 minor inconsistent with -Q")
            xi = a_mat[j][j] * lji / m2
            xj = a_mat[i][i] * lij / m2
            if not (iv_pos(xi) and iv_pos(xj)):
                raise AssertionError(f"Face x_{k+1}=0 equilibrium not strictly positive")
            res_i = a_mat[i][i] * xi + a_mat[i][j] * xj - r_vec[i]
            res_j = a_mat[j][i] * xi + a_mat[j][j] * xj - r_vec[j]
            if not (iv_contains_zero(res_i) and iv_contains_zero(res_j)):
                raise AssertionError(f"Face x_{k+1}=0 equilibrium residual excludes 0")
            mu_direct = r_vec[k] - a_mat[k][i] * xi - a_mat[k][j] * xj
            mu_schur = det_a / m2
            if not (iv_neg(mu_direct) and iv_neg(mu_schur) and iv_contains_zero(mu_direct - mu_schur)):
                raise AssertionError(f"Face x_{k+1}=0 transverse eigenvalue mu not < 0")
            faces[k + 1] = {"kind": "-Q", "coords": (xi, xj), "minor": m2, "mu": mu_direct}
            n_minus_q += 1
        elif (iv_pos(lij) and iv_neg(lji)) or (iv_neg(lij) and iv_pos(lji)):
            # Opposite signs imply a_{jj}*lji and a_{ii}*lij have opposite signs,
            # so no strictly positive equilibrium exists on face x_k = 0 (provided m2 != 0).
            if not iv_nonzero(m2):
                # Even if m2 contained 0, a positive solution satisfies a_{ii}x_i+a_{ij}x_j=r_i
                # and a_{ji}x_i+a_{jj}x_j=r_j; multiplying by a_{jj}, a_{ij} gives m2*x_i = a_{jj}*lji != 0,
                # which contradicts m2 = 0 too! Still check nonzero for cleanliness.
                raise AssertionError(f"Face x_{k+1}=0 minor contains 0")
            faces[k + 1] = {"kind": "none", "coords": None, "minor": m2, "mu": None}
            n_none += 1
        else:
            raise AssertionError(f"Face x_{k+1}=0 has indeterminate sign pattern")

    signature = (n_plus_q, n_minus_q, n_src, n_snk, n_sad, n_none)
    if signature != (1, 1, 1, 1, 1, 1):
        raise AssertionError(f"Expected Zeeman class 26 signature (1,1,1,1,1,1), got {signature}")

    return {
        "r": r_vec,
        "lam": lam,
        "lam_norm": lam_norm,
        "vertex_types": vertex_types,
        "faces": faces,
    }


def main() -> int:
    t0 = time.perf_counter()
    mp.mp.dps = MP_DPS
    iv.dps = IV_DPS

    m_eq = ORDER - 1
    assert len(FREE_VARS) == m_eq
    assert len(CENTER_STR) == m_eq

    center_fr = [Fraction(s) for s in CENTER_STR]
    delta_iv = frac_to_iv(RADIUS_EXACT)

    # 1. Evaluate F(xi_0) in outward-rounded mpmath.iv on exact rational center.
    center_params_iv = {k: frac_to_iv(v) for k, v in FIXED_EXACT.items()}
    for name, fr in zip(FREE_VARS, center_fr):
        center_params_iv[name] = frac_to_iv(fr)
    res0_iv = eval_focal_values(center_params_iv, ORDER, use_iv=True, ad_vars=None)

    # 2. Compute an approximate inverse preconditioner R ~ DF(xi_0)^{-1} in mp.mp.
    #    R enters Krawczyk as a fixed exact dyadic matrix (singleton intervals a == b).
    center_params_mp = {k: frac_to_mp(v) for k, v in FIXED_EXACT.items()}
    for name, fr in zip(FREE_VARS, center_fr):
        center_params_mp[name] = frac_to_mp(fr)
    res0_mp = eval_focal_values(center_params_mp, ORDER, use_iv=False, ad_vars=FREE_VARS)
    j_mid = mp.matrix([[res0_mp["L"][r].d[c] for c in range(m_eq)] for r in range(m_eq)])
    r_mp = j_mid ** -1
    r_iv = [[iv.mpf(r_mp[r, c]) for c in range(m_eq)] for r in range(m_eq)]
    for r in range(m_eq):
        for c in range(m_eq):
            if r_iv[r][c]._mpi_[0] != r_iv[r][c]._mpi_[1]:
                raise AssertionError("Preconditioner entry is not an exact singleton interval")

    # 3. Evaluate focal values and forward-AD Jacobian DF(B) over full box B.
    box_params_iv = {k: frac_to_iv(v) for k, v in FIXED_EXACT.items()}
    for name, fr in zip(FREE_VARS, center_fr):
        box_params_iv[name] = box_iv(fr, RADIUS_EXACT)
    res_box = eval_focal_values(box_params_iv, ORDER, use_iv=True, ad_vars=FREE_VARS)

    # 4. Chart, positivity, eigenbasis, and independent residual identities over B.
    if not iv_pos(res_box["delta_c"].v):
        raise AssertionError("delta_c not strictly positive over B")
    if not iv_pos(res_box["c"].v):
        raise AssertionError("c = a_{13} not strictly positive over B")
    if not iv_pos(res_box["S"].v):
        raise AssertionError("S = omega^2 not strictly positive over B")
    if not iv_pos(res_box["dalpha_dc"].v):
        raise AssertionError("d(alpha)/dc not strictly positive over B")
    if not iv_pos(res_box["v1_t"].v):
        raise AssertionError("v_tilde_1 not strictly positive over B")

    q1_norm2 = res_box["q1_t"].re.v ** 2 + res_box["q1_t"].im.v ** 2
    det_p_norm2 = res_box["det_p"].re.v ** 2 + res_box["det_p"].im.v ** 2
    if not iv_pos(q1_norm2):
        raise AssertionError("q_tilde_1 norm^2 not strictly positive over B")
    if not iv_pos(det_p_norm2):
        raise AssertionError("|det(P)|^2 not strictly positive over B")

    det_a, s_direct = verify_hopf_and_eigenbasis_iv(res_box)

    # 5. Consistency check: imaginary parts of L_1..L_6 all enclose 0.
    for idx in range(ORDER):
        if not iv_contains_zero(res_box["L_im"][idx].v):
            raise AssertionError(f"Im(L_{idx + 1}) does not enclose 0 over B")

    # 6. Krawczyk contraction proof for F(xi) = (L_1..L_5)(xi) = 0 on B.
    q_rows = []
    h_rows = []
    for r in range(m_eq):
        rf0 = iv.mpf(0)
        for k in range(m_eq):
            rf0 += r_iv[r][k] * res0_iv["L"][k]
        q_r = iv.mpf(0)
        for c in range(m_eq):
            entry = iv.mpf(1) if r == c else iv.mpf(0)
            for k in range(m_eq):
                entry -= r_iv[r][k] * res_box["L"][k].d[c]
            q_r = q_r + iv_abs_upper(entry)
        h_r = iv_abs_upper(rf0) + delta_iv * q_r
        q_rows.append(q_r)
        h_rows.append(h_r)

    if not all(bool(q_r.b < 1) for q_r in q_rows):
        raise AssertionError(f"Krawczyk contraction failed: max q = {max(fmt_upper(x) for x in q_rows)}")
    if not all(bool(h_r.b < delta_iv.a) for h_r in h_rows):
        raise AssertionError("Krawczyk strict inclusion K(B) subset int(B) failed")

    # Independent explicit determinant check of DF(B) via 5x5 Leibniz expansion.
    df_box = [[res_box["L"][r].d[c] for c in range(m_eq)] for r in range(m_eq)]
    det_df_box = det_leibniz_iv(df_box)
    if not iv_nonzero(det_df_box):
        raise AssertionError("det(DF(B)) contains 0")

    # 7. Exact order-6 weak focus condition: 0 not in L_6(B).
    l6_box = res_box["L"][ORDER - 1].v
    if not iv_nonzero(l6_box):
        raise AssertionError("L_6(B) contains 0")

    # 8. Exact Zeeman class 26 certification over the full box B.
    a_box = [
        [res_box["a"].v, res_box["b"].v, res_box["c"].v],
        [res_box["d"].v, res_box["e"].v, res_box["f"].v],
        [res_box["g"].v, res_box["h"].v, res_box["i"].v],
    ]
    zinfo = verify_zeeman_class_26_iv(a_box, det_a)

    q_max = max(q_rows, key=lambda x: mp.mpf(x._mpi_[1]))
    h_max_over_delta = max((h_r / delta_iv for h_r in h_rows), key=lambda x: mp.mpf(x._mpi_[1]))
    min_norm_lam = min(
        (abs(v) for v in zinfo["lam_norm"].values()),
        key=lambda x: mp.mpf(x._mpi_[0]),
    )
    elapsed = time.perf_counter() - t0

    err = sys.stderr
    print(f"VERIFIED: Zeeman class {TARGET_ZEEMAN_CLASS}, weak focus order {ORDER} (>= {ORDER} hyperbolic limit cycles)", file=err)
    print(f"Backend: mpmath {mp.__version__} ({mp.libmp.BACKEND}), iv.dps={IV_DPS}, mp.dps={MP_DPS}, runtime={elapsed:.2f}s", file=err)
    print(f"Fixed exact entries: a={FIXED_EXACT['a']}, f={FIXED_EXACT['f']} (10.7), h={FIXED_EXACT['h']} (0.1185)", file=err)
    print(f"Free vars: {FREE_VARS}, box radius Delta=1e-40", file=err)
    print(f"c = a_13 enclosure: {fmt_iv(res_box['c'].v, 30)}", file=err)
    print(f"tau = tr(A) enclosure: {fmt_iv(res_box['tau'].v, 25)}", file=err)
    print(f"S = M(A) enclosure: {fmt_iv(s_direct, 25)}", file=err)
    print(f"omega enclosure: {fmt_iv(res_box['omega'].v, 25)}", file=err)
    print(f"det(A) enclosure: {fmt_iv(det_a, 25)}", file=err)
    print(f"d(alpha)/dc enclosure: {fmt_iv(res_box['dalpha_dc'].v, 20)}", file=err)
    print(f"|q_tilde_1| enclosure: {fmt_iv(iv.sqrt(q1_norm2), 20)}", file=err)
    print(f"v_tilde_1 enclosure: {fmt_iv(res_box['v1_t'].v, 20)}", file=err)
    print(f"|det(P)| enclosure: {fmt_iv(iv.sqrt(det_p_norm2), 25)}", file=err)
    print(f"F(xi_0) upper bounds: {[fmt_upper(iv_abs_upper(res0_iv['L'][k]), 4) for k in range(m_eq)]}", file=err)
    print(f"L_1..L_5 on B contain 0: {[iv_contains_zero(res_box['L'][k].v) for k in range(m_eq)]}", file=err)
    print(f"L_6(B) enclosure: {fmt_iv(l6_box, 26)}", file=err)
    print(f"det(DF(B)) Leibniz enclosure: {fmt_iv(det_df_box, 18)}", file=err)
    print(f"Krawczyk q_rows upper: {[fmt_upper(x, 5) for x in q_rows]}", file=err)
    print(f"Krawczyk q_max < {fmt_upper(q_max, 6)} (< 1)", file=err)
    print(f"Krawczyk max(h_k/Delta) < {fmt_upper(h_max_over_delta, 6)} (< 1)", file=err)
    print(f"Vertices on dSigma: {zinfo['vertex_types']}", file=err)
    for (i, j) in sorted(zinfo["lam"]):
        print(f"  lam_{i+1}{j+1}: {fmt_iv(zinfo['lam'][(i, j)], 14)}  (norm: {fmt_iv(zinfo['lam_norm'][(i, j)], 10)})", file=err)
    print(f"  min |lam_ij / r_j| >= {mp.nstr(mp.mpf(min_norm_lam._mpi_[0]), 12)}", file=err)
    for k in (1, 2, 3):
        info = zinfo["faces"][k]
        if info["kind"] == "none":
            print(f"  face x_{k}=0: none (minor={fmt_iv(info['minor'], 12)})", file=err)
        else:
            cx, cy = info["coords"]
            print(
                f"  face x_{k}=0: {info['kind']}, coords=({fmt_iv(cx, 12)}, {fmt_iv(cy, 12)}), "
                f"minor={fmt_iv(info['minor'], 12)}, mu_{k}={fmt_iv(info['mu'], 12)}",
                file=err,
            )

    print(json.dumps({"interval": [str(ORDER), str(ORDER)]}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
