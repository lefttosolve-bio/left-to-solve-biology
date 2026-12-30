#!/usr/bin/env python3
"""
Rigorous Computer-Assisted Certification of an Order-6 Weak Focus in Zeeman Class 26
for the 3-Species Competitive Lotka-Volterra System (Certifying >= 6 Limit Cycles).

System (normalized with positive equilibrium at 1 = (1, 1, 1)):
    dx_i/dt = x_i * sum_{j=1}^3 a_{ij} * (1 - x_j),   i = 1, 2, 3,   A = (a_{ij}) > 0.

Result Certified:
    There exists a unique real-algebraic matrix A* = Phi(u*) inside an explicit
    certified box B = u0 + [-10^{-70}, 10^{-70}]^5 in the exact rational Hopf chart
    (with a_{11} = 1, a_{13} = 443/1000, a_{23} = 71/25, and a_{12} solved rationally
    from det(A) = tr(A) * M(A)) such that:
      1. Every entry a_{ij}(B) > 0, tr(A)(B) > 0, M(B) > 0, det(A)(B) > 0, and
         det(A) - tr(A)*M(A) = 0 algebraically on the chart.
      2. Every matrix in Phi(B) lies strictly in Zeeman (1993) Class 26
         (canonical axial invasion sign tuple (-1, -1, -1, +1, +1, +1), with 2
         hyperbolic boundary saddles E_{ij} of opposite transverse stability).
      3. By the Krawczyk operator applied independently with TWO distinct focal-value
         engines -- Method C (direct 3D complex formal Lyapunov function with exact
         w-degree pruning) and Method A (explicit 2D complex center manifold
         w = h(z, zbar) + planar complex Poincare-Lyapunov method) -- both using
         exact forward-mode MultiDual differentiation over outward-rounded mpmath.iv
         intervals at 110 decimal digits:
            - K(B) is strictly contained in int(B),
            - ||I - C * DF(B)||_inf < 1 (proving det DF(u*) != 0),
            - L_1(A*) = L_2(A*) = L_3(A*) = L_4(A*) = L_5(A*) = 0,
            - L_6(B) < 0 strictly (excluding 0 in both engines with overlapping
              certified enclosures).
      4. The transverse Hopf derivative d(D - T*M)/da_{12} = (a_{11}+a_{22})a_{21} +
         a_{23}a_{31} > 0 strictly over B, so by the block-lower-triangular Bautin
         Jacobian theorem, the full 6x6 Bautin Jacobian of (alpha_0, ..., alpha_5)
         with respect to (a_{12}, u_1, ..., u_5) is nonsingular at A*.

    By the Bautin / Hopf-Takens bifurcation theorem, small perturbations of A*
    unfold 6 pairwise distinct hyperbolic small-amplitude limit cycles in R^3_{>0}
    within the open Zeeman Class 26 region; by openness of hyperbolic limit cycles
    and density of Q^{3x3} in R^{3x3}, there exist infinitely many rational matrices
    A in Q^{3x3}_{>0} in Zeeman Class 26 with at least 6 distinct hyperbolic limit
    cycles, beating the previously reported Class 26 lower bound of 5 (and the
    refereed global frontier of 4).
"""

from itertools import permutations
import json
import time
import mpmath as mp


# ---------------------------------------------------------------------------
# Precision & Exact Rational Interval Helpers
# ---------------------------------------------------------------------------

DPS = 110
mp.mp.dps = DPS
mp.iv.dps = DPS

IV = mp.iv


def assert_finite_iv(v, label="value"):
    """Verify v is a finite, non-empty mpmath.iv interval."""
    lo = mp.mpf(v._mpi_[0])
    hi = mp.mpf(v._mpi_[1])
    if not (mp.isfinite(lo) and mp.isfinite(hi) and lo <= hi):
        raise AssertionError(f"Non-finite or invalid interval for {label}: {v}")


def assert_strict_pos(v, label="value"):
    assert_finite_iv(v, label)
    if (v.a > 0) is not True:
        raise AssertionError(f"Expected strictly positive interval for {label}, got {v}")


def assert_strict_neg(v, label="value"):
    assert_finite_iv(v, label)
    if (v.b < 0) is not True:
        raise AssertionError(f"Expected strictly negative interval for {label}, got {v}")


def assert_strict_nonzero_sign(v, label="value"):
    assert_finite_iv(v, label)
    if (v.a > 0) is True:
        return 1
    if (v.b < 0) is True:
        return -1
    raise AssertionError(f"Interval for {label} does not exclude 0: {v}")


def assert_strict_subset(inner, outer, label="interval"):
    assert_finite_iv(inner, f"{label}.inner")
    assert_finite_iv(outer, f"{label}.outer")
    if not ((inner.a > outer.a) is True and (inner.b < outer.b) is True):
        raise AssertionError(
            f"Strict containment failed for {label}: {inner} not subset of int({outer})"
        )


def assert_encloses_zero(v, label="value"):
    assert_finite_iv(v, label)
    if not ((v.a <= 0) is True and (v.b >= 0) is True):
        raise AssertionError(f"Expected interval for {label} to enclose 0, got {v}")


def assert_overlap(u, v, label="intervals"):
    assert_finite_iv(u, f"{label}.u")
    assert_finite_iv(v, f"{label}.v")
    if not ((u.a <= v.b) is True and (v.a <= u.b) is True):
        raise AssertionError(f"Intervals do not overlap for {label}: {u} vs {v}")


def iv_from_dec(s):
    """Exact outward-rounded enclosure of a decimal rational string (NO float!)."""
    s = s.strip()
    neg = s.startswith("-")
    if neg:
        s = s[1:]
    if "." in s:
        whole, frac = s.split(".")
        num = int(whole + frac)
        den = 10 ** len(frac)
    else:
        num = int(s)
        den = 1
    if neg:
        num = -num
    res = IV.mpf(num) / IV.mpf(den)
    assert_finite_iv(res, f"dec({s})")
    return res


def iv_rat(p, q):
    """Exact outward-rounded enclosure of rational p/q (Python ints)."""
    res = IV.mpf(p) / IV.mpf(q)
    assert_finite_iv(res, f"rat({p}/{q})")
    return res


# ---------------------------------------------------------------------------
# Exact Forward-Mode MultiDual Arithmetic over mpmath.iv
# ---------------------------------------------------------------------------

class MultiDual:
    """First-order multivariate dual number (val, (d_0, ..., d_{n-1})) over mpmath.iv."""
    __slots__ = ("val", "d", "n")

    def __init__(self, val, d):
        self.val = val
        self.d = d
        self.n = len(d)

    @staticmethod
    def const(val, n):
        z = IV.mpf(0)
        return MultiDual(val, (z,) * n)

    @staticmethod
    def var(val, idx, n):
        z = IV.mpf(0)
        o = IV.mpf(1)
        return MultiDual(val, tuple(o if k == idx else z for k in range(n)))

    def __neg__(self):
        return MultiDual(-self.val, tuple(-x for x in self.d))

    def __add__(self, o):
        if isinstance(o, MultiDual):
            return MultiDual(self.val + o.val, tuple(a + b for a, b in zip(self.d, o.d)))
        c = IV.mpf(o) if isinstance(o, int) else o
        return MultiDual(self.val + c, self.d)

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        if isinstance(o, MultiDual):
            return MultiDual(self.val - o.val, tuple(a - b for a, b in zip(self.d, o.d)))
        c = IV.mpf(o) if isinstance(o, int) else o
        return MultiDual(self.val - c, self.d)

    def __rsub__(self, o):
        c = IV.mpf(o) if isinstance(o, int) else o
        return MultiDual(c - self.val, tuple(-x for x in self.d))

    def __mul__(self, o):
        if isinstance(o, MultiDual):
            av, bv = self.val, o.val
            return MultiDual(av * bv, tuple(av * db + bv * da for da, db in zip(self.d, o.d)))
        c = IV.mpf(o) if isinstance(o, int) else o
        return MultiDual(self.val * c, tuple(x * c for x in self.d))

    def __rmul__(self, o):
        return self.__mul__(o)

    def __truediv__(self, o):
        # IMPORTANT: Never write 1 / o for Python int o (would create 64-bit float!).
        if isinstance(o, MultiDual):
            bv = o.val
            assert_strict_nonzero_sign(bv, "MultiDual division denominator")
            q = self.val / bv
            return MultiDual(q, tuple((da - q * db) / bv for da, db in zip(self.d, o.d)))
        c = IV.mpf(o) if isinstance(o, int) else o
        assert_strict_nonzero_sign(c, "MultiDual scalar denominator")
        return MultiDual(self.val / c, tuple(x / c for x in self.d))


# ---------------------------------------------------------------------------
# Arithmetic in R[eta] / (eta^2 + M) (Polymorphic over iv.mpf and MultiDual)
# ---------------------------------------------------------------------------

def q_add(u, v):
    return (u[0] + v[0], u[1] + v[1])


def q_mul(u, v, M):
    return (u[0] * v[0] - M * u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def q_conj(u):
    return (u[0], -u[1])


def q_scale(u, s):
    return (u[0] * s, u[1] * s)


def q_div_lin(s, cT, dpq, M):
    """Divide s in R[eta]/(eta^2+M) by (cT - dpq * eta) = (cT + dpq*eta) / (cT^2 + dpq^2 * M)."""
    den = cT * cT + (dpq * dpq) * M
    num = q_mul(s, (cT, dpq), M)
    return (num[0] / den, num[1] / den)


# ---------------------------------------------------------------------------
# Exact Rational Hopf Chart Phi(u) -> (A, T, M, D, den_hopf, minors)
# ---------------------------------------------------------------------------

# Fixed exact rational entries:
#   a_{11} = 1, a_{13} = 443/1000, a_{23} = 71/25.
# Free 5-vector u = (d, e, g, h, i) = (a_{21}, a_{22}, a_{31}, a_{32}, a_{33}).
FIXED_A11 = (1, 1)
FIXED_A13 = (443, 1000)
FIXED_A23 = (71, 25)


def build_hopf_chart(u, is_dual=False):
    """
    Evaluate the exact rational Hopf parameterization Phi(u) with:
        a = a11 = 1, c = a13 = 443/1000, f = a23 = 71/25,
        (d, e, g, h, i) = u,
        b = a12 solved rationally from D(A) = T(A) * M(A).
    Works identically on iv.mpf tuples and MultiDual tuples.
    """
    d, e, g, h, i = u
    if is_dual:
        n = d.n
        a = MultiDual.const(iv_rat(*FIXED_A11), n)
        c = MultiDual.const(iv_rat(*FIXED_A13), n)
        f = MultiDual.const(iv_rat(*FIXED_A23), n)
    else:
        a = iv_rat(*FIXED_A11)
        c = iv_rat(*FIXED_A13)
        f = iv_rat(*FIXED_A23)

    den_hopf = (a + e) * d + f * g
    num_hopf = (
        a * a * e
        + a * a * i
        + a * e * e
        + 2 * a * e * i
        + a * i * i
        + e * e * i
        + e * i * i
        - a * c * g
        - c * d * h
        - c * g * i
        - e * f * h
        - f * h * i
    )
    b = num_hopf / den_hopf

    T = a + e + i
    M1 = e * i - f * h
    M2 = a * i - c * g
    M3 = a * e - b * d
    M = M1 + M2 + M3
    D = a * M1 - b * (d * i - f * g) + c * (d * h - e * g)
    A = [
        [a, b, c],
        [d, e, f],
        [g, h, i],
    ]
    return A, T, M, D, den_hopf, (M1, M2, M3)


# ---------------------------------------------------------------------------
# Canonical Polynomial Eigenbasis & Projected Quadratic ODE in R[eta]/(eta^2+M)
# ---------------------------------------------------------------------------

def invert_3x3(P):
    """Exact cofactor inversion of a 3x3 matrix (iv.mpf or MultiDual)."""
    a00, a01, a02 = P[0]
    a10, a11, a12 = P[1]
    a20, a21, a22 = P[2]
    c00 = a11 * a22 - a12 * a21
    c01 = -(a10 * a22 - a12 * a20)
    c02 = a10 * a21 - a11 * a20
    detP = a00 * c00 + a01 * c01 + a02 * c02
    c10 = -(a01 * a22 - a02 * a21)
    c11 = a00 * a22 - a02 * a20
    c12 = -(a00 * a21 - a01 * a20)
    c20 = a01 * a12 - a02 * a11
    c21 = -(a00 * a12 - a02 * a10)
    c22 = a00 * a11 - a01 * a10
    invP = [
        [c00 / detP, c10 / detP, c20 / detP],
        [c01 / detP, c11 / detP, c21 / detP],
        [c02 / detP, c12 / detP, c22 / detP],
    ]
    return invP, detP


def quadratic_ode_coeffs(A, T, M, zero, one):
    """
    Compute the exact 5-term quadratic ODE in (z, zbar, w) over R[eta]/(eta^2+M):
        dz/dt =  eta*z + f200 z^2 + f020 zbar^2 + f101 z*w + f011 zbar*w + f002 w^2
        dw/dt = -T*w   + g200 z^2 + g020 zbar^2 + g101 z*w + g011 zbar*w + g002 w^2
    using the canonical nowhere-singular polynomial eigenbasis
        P(A) = [(A - T*I)e_1, -A(A - T*I)e_1, (A^2 + M*I)e_1].
    Note: c110 = 0 identically for every 3D LV system at Hopf.
    """
    v1 = [A[0][0] - T, A[1][0], A[2][0]]
    v2 = [-(A[i][0] * v1[0] + A[i][1] * v1[1] + A[i][2] * v1[2]) for i in range(3)]
    Ae1 = [A[0][0], A[1][0], A[2][0]]
    v3 = [
        A[0][0] * Ae1[0] + A[0][1] * Ae1[1] + A[0][2] * Ae1[2] + M,
        A[1][0] * Ae1[0] + A[1][1] * Ae1[1] + A[1][2] * Ae1[2],
        A[2][0] * Ae1[0] + A[2][1] * Ae1[1] + A[2][2] * Ae1[2],
    ]
    P = [[v1[i], v2[i], v3[i]] for i in range(3)]
    invP, detP = invert_3x3(P)

    q = [(v1[i] / 2, (-v2[i]) / (2 * M)) for i in range(3)]
    eta = (zero, one)
    eta_m_T = (-T, one)

    c200 = [q_mul(eta, q_mul(q[i], q[i], M), M) for i in range(3)]
    c020 = [q_conj(c) for c in c200]
    c101 = [q_mul(eta_m_T, q_scale(q[i], v3[i]), M) for i in range(3)]
    c011 = [q_conj(c) for c in c101]
    c002 = [(-T) * (v3[i] * v3[i]) for i in range(3)]

    qzero = (zero, zero)
    f200 = f020 = f101 = f011 = f002 = qzero
    g200 = g020 = g101 = g011 = qzero
    g002 = zero
    for i in range(3):
        lz = (invP[0][i], invP[1][i])
        lw = invP[2][i]
        f200 = q_add(f200, q_mul(lz, c200[i], M))
        f020 = q_add(f020, q_mul(lz, c020[i], M))
        f101 = q_add(f101, q_mul(lz, c101[i], M))
        f011 = q_add(f011, q_mul(lz, c011[i], M))
        f002 = q_add(f002, q_scale(lz, c002[i]))
        g200 = q_add(g200, q_scale(c200[i], lw))
        g020 = q_add(g020, q_scale(c020[i], lw))
        g101 = q_add(g101, q_scale(c101[i], lw))
        g011 = q_add(g011, q_scale(c011[i], lw))
        g002 = g002 + lw * c002[i]

    return (f200, f020, f101, f011, f002), (g200, g020, g101, g011, g002), detP


# ---------------------------------------------------------------------------
# Engine 1 (Method C): Direct 3D Complex Formal Lyapunov with Exact w-Pruning
# ---------------------------------------------------------------------------

def focal_values_method_C(A, T, M, order, is_dual=False, n_dual=5):
    """
    Compute (L_1, ..., L_order) and their eta-components via Method C:
    direct 3D formal Lyapunov function V(z, zbar, w) = z*zbar + sum_{k>=3} V_k
    satisfying dV/dt = sum_{j=1}^{order} L_j (z*zbar)^{j+1} + O(||(z,zbar,w)||^{2*order+3}),
    with exact w-degree pruning c <= min(k, 2*order + 2 - k).
    """
    if is_dual:
        zero = MultiDual.const(IV.mpf(0), n_dual)
        one = MultiDual.const(IV.mpf(1), n_dual)
    else:
        zero = IV.mpf(0)
        one = IV.mpf(1)

    (f200, f020, f101, f011, f002), (g200, g020, g101, g011, g002), detP = (
        quadratic_ode_coeffs(A, T, M, zero, one)
    )
    fb200 = q_conj(f200)
    fb020 = q_conj(f020)
    fb101 = q_conj(f101)
    fb011 = q_conj(f011)
    fb002 = q_conj(f002)

    qzero = (zero, zero)
    maxD = 2 * order + 2
    V = {(1, 1, 0): (one, zero)}
    L_re = [None] * order
    L_im = [None] * order

    for k in range(3, maxD + 1):
        cmax = min(k, maxD - k)
        S = {}

        def addS(p, q_, c, val):
            if c <= cmax:
                key = (p, q_, c)
                cur = S.get(key)
                S[key] = val if cur is None else q_add(cur, val)

        for (pp, qp, cp), v in V.items():
            if pp > 0:
                vp = q_scale(v, pp)
                if cp <= cmax:
                    addS(pp + 1, qp, cp, q_mul(vp, f200, M))
                    addS(pp - 1, qp + 2, cp, q_mul(vp, f020, M))
                if cp + 1 <= cmax:
                    addS(pp, qp, cp + 1, q_mul(vp, f101, M))
                    addS(pp - 1, qp + 1, cp + 1, q_mul(vp, f011, M))
                if cp + 2 <= cmax:
                    addS(pp - 1, qp, cp + 2, q_mul(vp, f002, M))
            if qp > 0:
                vq = q_scale(v, qp)
                if cp <= cmax:
                    addS(pp + 2, qp - 1, cp, q_mul(vq, fb020, M))
                    addS(pp, qp + 1, cp, q_mul(vq, fb200, M))
                if cp + 1 <= cmax:
                    addS(pp + 1, qp - 1, cp + 1, q_mul(vq, fb011, M))
                    addS(pp, qp, cp + 1, q_mul(vq, fb101, M))
                if cp + 2 <= cmax:
                    addS(pp, qp - 1, cp + 2, q_mul(vq, fb002, M))
            if cp > 0:
                vc = q_scale(v, cp)
                if cp - 1 <= cmax:
                    addS(pp + 2, qp, cp - 1, q_mul(vc, g200, M))
                    addS(pp, qp + 2, cp - 1, q_mul(vc, g020, M))
                if cp <= cmax:
                    addS(pp + 1, qp, cp, q_mul(vc, g101, M))
                    addS(pp, qp + 1, cp, q_mul(vc, g011, M))
                if cp + 1 <= cmax:
                    addS(pp, qp, cp + 1, q_scale(vc, g002))

        Vn = {}
        for (p, q_, c), s in S.items():
            if c == 0 and p == q_:
                L_re[p - 2] = s[0]
                L_im[p - 2] = s[1]
            else:
                Vn[(p, q_, c)] = q_div_lin(s, c * T, p - q_, M)
        V = Vn

    return L_re, L_im, detP


# ---------------------------------------------------------------------------
# Engine 2 (Method A): Explicit 2D Complex Center Manifold + Planar Lyapunov
# ---------------------------------------------------------------------------

def focal_values_method_A(A, T, M, order, is_dual=False, n_dual=5):
    """
    Independent second engine:
      1. Compute the 2D center manifold jet w = h(z, zbar) = sum_{d=2}^{2*order} h_d(z, zbar)
         solving (T + (p-q)*eta) h_{p,q} = R_{p,q}.
      2. Substitute w = h(z, zbar) into dz/dt to obtain the reduced 2D complex ODE
         dz/dt = eta*z + F_tilde(z, zbar) up to degree 2*order + 1.
      3. Solve for the planar formal Lyapunov function V(z, zbar) = z*zbar + sum_{k=3}^{2*order+2} V_k
         with canonical gauge v_{r,r} = 0, extracting L_{r-1} = S_{r,r}.
    """
    if is_dual:
        zero = MultiDual.const(IV.mpf(0), n_dual)
        one = MultiDual.const(IV.mpf(1), n_dual)
    else:
        zero = IV.mpf(0)
        one = IV.mpf(1)

    (f200, f020, f101, f011, f002), (g200, g020, g101, g011, g002), detP = (
        quadratic_ode_coeffs(A, T, M, zero, one)
    )

    max_h = 2 * order       # max degree of h(z, zbar)
    max_F = 2 * order + 1   # max degree of F_tilde(z, zbar)
    max_V = 2 * order + 2   # max degree of V(z, zbar)

    # h_deg[d] maps (p, q) with p+q=d to coefficient in R[eta]/(eta^2+M)
    h_deg = {d: {} for d in range(2, max_h + 1)}
    # F_deg[d] maps (p, q) with p+q=d to coefficient in dz/dt = eta*z + sum F_d
    F_deg = {d: {} for d in range(2, max_F + 1)}
    F_deg[2][(2, 0)] = f200
    F_deg[2][(0, 2)] = f020

    def add_dict(dct, key, val):
        cur = dct.get(key)
        dct[key] = val if cur is None else q_add(cur, val)

    # Step 1: Recursively build h_d and F_{d+1} for d = 2, ..., 2*order
    for d in range(2, max_h + 1):
        R = {}
        if d == 2:
            add_dict(R, (2, 0), g200)
            add_dict(R, (0, 2), g020)
        else:
            # g101 * z * h_{d-1} + g011 * zbar * h_{d-1}
            for (p, q_), hv in h_deg[d - 1].items():
                add_dict(R, (p + 1, q_), q_mul(g101, hv, M))
                add_dict(R, (p, q_ + 1), q_mul(g011, hv, M))
            # g002 * (h^2)_d = g002 * sum_{a+b=d, a>=2, b>=2} h_a * h_b
            for a in range(2, d - 1):
                b = d - a
                if b < 2:
                    continue
                for (p1, q1), h1 in h_deg[a].items():
                    for (p2, q2), h2 in h_deg[b].items():
                        add_dict(R, (p1 + p2, q1 + q2), q_scale(q_mul(h1, h2, M), g002))
            # Subtract (dh/dz * F_tilde + dh/dzbar * conj(F_tilde))_d
            # Note deg(h_a) + deg(F_b) - 1 = d => b = d + 1 - a, with 2 <= a <= d - 1, 2 <= b <= d - 1
            for a in range(2, d):
                b = d + 1 - a
                if b < 2 or b > d - 1:
                    continue
                for (p1, q1), h1 in h_deg[a].items():
                    if p1 > 0:
                        dh_dz = q_scale(h1, p1)
                        for (p2, q2), fv in F_deg[b].items():
                            add_dict(R, (p1 - 1 + p2, q1 + q2), q_scale(q_mul(dh_dz, fv, M), -1))
                    if q1 > 0:
                        dh_dzb = q_scale(h1, q1)
                        for (p2, q2), fv in F_deg[b].items():
                            # conj(fv * z^p2 * zbar^q2) = conj(fv) * z^q2 * zbar^p2
                            add_dict(
                                R,
                                (p1 + q2, q1 - 1 + p2),
                                q_scale(q_mul(dh_dzb, q_conj(fv), M), -1),
                            )

        # Solve (T + (p - q)*eta) h_{p,q} = R_{p,q}, i.e., divide by (T - (q - p)*eta)
        for (p, q_), rv in R.items():
            h_deg[d][(p, q_)] = q_div_lin(rv, T, q_ - p, M)

        # Update F_{d+1} from f101*z*h_d + f011*zbar*h_d + f002*(h^2)_{d+1}
        fd = d + 1
        if fd <= max_F:
            for (p, q_), hv in h_deg[d].items():
                add_dict(F_deg[fd], (p + 1, q_), q_mul(f101, hv, M))
                add_dict(F_deg[fd], (p, q_ + 1), q_mul(f011, hv, M))
            # (h^2)_{d+1}: a + b = d + 1, 2 <= a <= d - 1, 2 <= b <= d - 1
            for a in range(2, fd - 1):
                b = fd - a
                if b < 2 or b > d or a > d:
                    continue
                for (p1, q1), h1 in h_deg[a].items():
                    for (p2, q2), h2 in h_deg[b].items():
                        add_dict(F_deg[fd], (p1 + p2, q1 + q2), q_mul(f002, q_mul(h1, h2, M), M))

    # Step 2: Planar complex Poincare-Lyapunov function V(z, zbar) up to degree 2*order + 2
    V_deg = {k: {} for k in range(2, max_V + 1)}
    V_deg[2][(1, 1)] = (one, zero)
    L_re = [None] * order
    L_im = [None] * order

    for k in range(3, max_V + 1):
        S = {}
        # (dV_a/dz * F_b + dV_a/dzbar * conj(F_b))_k with a + b - 1 = k, 2 <= a <= k - 1, 2 <= b <= k - 1
        for a in range(2, k):
            b = k + 1 - a
            if b < 2 or b > max_F:
                continue
            for (p1, q1), v1 in V_deg[a].items():
                if p1 > 0:
                    dv_dz = q_scale(v1, p1)
                    for (p2, q2), fv in F_deg[b].items():
                        add_dict(S, (p1 - 1 + p2, q1 + q2), q_mul(dv_dz, fv, M))
                if q1 > 0:
                    dv_dzb = q_scale(v1, q1)
                    for (p2, q2), fv in F_deg[b].items():
                        add_dict(S, (p1 + q2, q1 - 1 + p2), q_mul(dv_dzb, q_conj(fv), M))

        for (p, q_), sv in S.items():
            if p == q_:
                L_re[p - 2] = sv[0]
                L_im[p - 2] = sv[1]
            else:
                # (p - q) * eta * v_{p,q} + S_{p,q} = 0 => v_{p,q} = S_{p,q} / (-(p-q)*eta)
                # = (-sv[1]/(p-q), sv[0]/((p-q)*M))
                dpq = p - q_
                V_deg[k][(p, q_)] = ((-sv[1]) / dpq, sv[0] / (dpq * M))

    return L_re, L_im, detP


# ---------------------------------------------------------------------------
# Rigorous Zeeman (1993) Class Certification over Entire Box B
# ---------------------------------------------------------------------------

ZEEMAN_DET_POS_MAP = {
    (-1, -1, -1,  1,  1,  1): 26,
    (-1,  1, -1,  1, -1,  1): 27,
    (-1, -1, -1,  1, -1,  1): 28,
    (-1,  1, -1,  1,  1,  1): 29,
    (-1, -1, -1, -1, -1,  1): 30,
    (-1,  1,  1,  1,  1,  1): 31,
    (-1, -1, -1, -1, -1, -1): 32,
    ( 1,  1,  1,  1,  1,  1): 33,
}


def certify_zeeman_class_26(A, D, minors):
    """
    Rigorously certify that EVERY matrix in the interval box A lies strictly in
    Zeeman (1993) Class 26, including explicit verification of all 6 axial invasion
    inequalities, both planar equilibria E_{ij} in the open positive faces, and
    both transverse eigenvalues mu_k = D / M_k.
    """
    r = [A[i][0] + A[i][1] + A[i][2] for i in range(3)]
    for i in range(3):
        assert_strict_pos(r[i], f"r[{i}]")

    b_vals = {}
    s_vals = {}
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            bij = A[i][i] * r[j] - A[j][i] * r[i]
            sij = assert_strict_nonzero_sign(bij, f"b[{i},{j}]")
            b_vals[(i, j)] = bij
            s_vals[(i, j)] = sij

    # Canonicalize (s01, s10, s12, s21, s20, s02) under S_3
    best_tuple = None
    best_perm = None
    for p in permutations(range(3)):
        tup = (
            s_vals[(p[0], p[1])],
            s_vals[(p[1], p[0])],
            s_vals[(p[1], p[2])],
            s_vals[(p[2], p[1])],
            s_vals[(p[2], p[0])],
            s_vals[(p[0], p[2])],
        )
        if best_tuple is None or tup < best_tuple:
            best_tuple = tup
            best_perm = p

    cls = ZEEMAN_DET_POS_MAP.get(best_tuple)
    if cls != 26:
        raise AssertionError(f"Expected Zeeman Class 26, got Class {cls} with tuple {best_tuple}")

    # Explicit verification of planar equilibria E_{ij} and transverse eigenvalues mu_k
    planar_info = []
    # Face index k opposite edge (i, j): minors[k] = a_ii*a_jj - a_ij*a_ji
    faces = [(1, 2, 0), (0, 2, 1), (0, 1, 2)]
    for i, j, k in faces:
        if s_vals[(i, j)] == s_vals[(j, i)]:
            Mk = minors[k]
            sgn_Mk = assert_strict_nonzero_sign(Mk, f"M_{k+1}")
            if sgn_Mk != s_vals[(i, j)]:
                raise AssertionError(f"Minor M_{k+1} sign mismatch with s_{i}{j}")
            xi = (r[i] * A[j][j] - A[i][j] * r[j]) / Mk
            xj = (A[i][i] * r[j] - A[j][i] * r[i]) / Mk
            assert_strict_pos(xi, f"E_{i+1}{j+1}.x_{i+1}")
            assert_strict_pos(xj, f"E_{i+1}{j+1}.x_{j+1}")
            # Verify equilibrium equations hold identically (enclose 0)
            res_i = r[i] - A[i][i] * xi - A[i][j] * xj
            res_j = r[j] - A[j][i] * xi - A[j][j] * xj
            assert_encloses_zero(res_i, f"E_{i+1}{j+1}.res_{i+1}")
            assert_encloses_zero(res_j, f"E_{i+1}{j+1}.res_{j+1}")
            # Verify transverse eigenvalue mu_k directly and via D / M_k
            mu_direct = r[k] - A[k][i] * xi - A[k][j] * xj
            mu_formula = D / Mk
            assert_overlap(mu_direct, mu_formula, f"mu_{k+1} direct vs D/M_{k+1}")
            sgn_mu = assert_strict_nonzero_sign(mu_direct, f"mu_{k+1}")
            if sgn_mu != s_vals[(i, j)]:
                raise AssertionError(f"Transverse eigenvalue mu_{k+1} sign mismatch")
            planar_info.append((i + 1, j + 1, k + 1, sgn_Mk, sgn_mu, xi, xj, mu_direct))

    # Class 26 has exactly 2 planar equilibria with opposite transverse signs (-1 and +1)
    if len(planar_info) != 2:
        raise AssertionError(f"Class 26 must have 2 planar equilibria, found {len(planar_info)}")
    transverse_signs = sorted(info[4] for info in planar_info)
    if transverse_signs != [-1, 1]:
        raise AssertionError(f"Class 26 must have mixed transverse signs [-1, 1], got {transverse_signs}")

    return cls, best_tuple, best_perm, b_vals, planar_info


# ---------------------------------------------------------------------------
# Krawczyk Verification Driver (Works with Method C or Method A)
# ---------------------------------------------------------------------------

def run_krawczyk_engine(engine_name, focal_fn, u0, B, m=6):
    """
    Execute complete rigorous Krawczyk certification for F(u) = (L_1, ..., L_{m-1}) = 0
    over the box B centered at exact rational u0, plus non-vanishing L_m(B).
    """
    t0 = time.perf_counter()
    neq = m - 1

    # 1. Evaluate F(u0) at the exact rational midpoint u0
    A0, T0, M0, D0, _, _ = build_hopf_chart(u0, is_dual=False)
    L0_re, L0_im, detP0 = focal_fn(A0, T0, M0, m, is_dual=False)
    assert_strict_nonzero_sign(detP0, f"{engine_name}.detP(u0)")
    for k in range(m):
        assert_finite_iv(L0_re[k], f"{engine_name}.L_{k+1}(u0)")
        assert_encloses_zero(L0_im[k], f"{engine_name}.Im(L_{k+1}(u0))")
    Fu0 = L0_re[:neq]

    # 2. Evaluate F(B), DF(B), and L_m(B) across the ENTIRE box B via MultiDual
    uB_dual = tuple(MultiDual.var(B[idx], idx, neq) for idx in range(neq))
    AB, TB, MB, DB, _, _ = build_hopf_chart(uB_dual, is_dual=True)
    LB_re, LB_im, detPB = focal_fn(AB, TB, MB, m, is_dual=True, n_dual=neq)
    assert_strict_nonzero_sign(detPB.val, f"{engine_name}.detP(B)")
    for k in range(m):
        assert_finite_iv(LB_re[k].val, f"{engine_name}.L_{k+1}(B)")
        assert_encloses_zero(LB_im[k].val, f"{engine_name}.Im(L_{k+1}(B))")
        for j in range(neq):
            assert_finite_iv(LB_re[k].d[j], f"{engine_name}.dL_{k+1}/du_{j}(B)")

    DF = [[LB_re[row].d[col] for col in range(neq)] for row in range(neq)]
    Lm_B = LB_re[m - 1].val
    assert_strict_neg(Lm_B, f"{engine_name}.L_{m}(B)")

    # 3. Build point preconditioner C ~ (mid DF(B))^{-1} in high-precision mp.mpf,
    #    then embed C as exact point intervals in mpmath.iv.
    J_mid = mp.matrix(
        [[(mp.mpf(DF[r][c]._mpi_[0]) + mp.mpf(DF[r][c]._mpi_[1])) / 2 for c in range(neq)]
         for r in range(neq)]
    )
    C_mid = J_mid ** -1
    C = [[IV.mpf([C_mid[r, c], C_mid[r, c]]) for c in range(neq)] for r in range(neq)]

    # 4. Compute M_kraw = I - C * DF(B) and certify ||M_kraw||_inf < 1 strictly
    M_kraw = [[None] * neq for _ in range(neq)]
    row_norms = []
    for i in range(neq):
        rsum = IV.mpf(0)
        for j in range(neq):
            s = IV.mpf(0)
            for k in range(neq):
                s = s + C[i][k] * DF[k][j]
            entry = (IV.mpf(1) - s) if i == j else (-s)
            assert_finite_iv(entry, f"{engine_name}.M_kraw[{i},{j}]")
            M_kraw[i][j] = entry
            rsum = rsum + abs(entry)
        assert_finite_iv(rsum, f"{engine_name}.row_norm[{i}]")
        row_norms.append(rsum)

    norm_inf_hi = max(mp.mpf(rn._mpi_[1]) for rn in row_norms)
    if not (norm_inf_hi < mp.mpf(1)):
        raise AssertionError(
            f"{engine_name}: Krawczyk contraction norm >= 1: {mp.nstr(norm_inf_hi, 10)}"
        )

    # 5. Form K(B) = u0 - C * F(u0) + (I - C * DF(B)) * (B - u0)
    B_minus_u0 = [B[j] - u0[j] for j in range(neq)]
    K_B = []
    max_ratio = mp.mpf(0)
    for i in range(neq):
        newton_shift = IV.mpf(0)
        rem_term = IV.mpf(0)
        for j in range(neq):
            newton_shift = newton_shift + C[i][j] * Fu0[j]
            rem_term = rem_term + M_kraw[i][j] * B_minus_u0[j]
        Ki = u0[i] - newton_shift + rem_term
        assert_strict_subset(Ki, B[i], f"{engine_name}.K(B)[{i}]")
        K_B.append(Ki)
        rad_B = (mp.mpf(B[i]._mpi_[1]) - mp.mpf(B[i]._mpi_[0])) / 2
        rad_K = max(
            abs(mp.mpf(Ki._mpi_[0]) - mp.mpf(u0[i]._mpi_[0])),
            abs(mp.mpf(Ki._mpi_[1]) - mp.mpf(u0[i]._mpi_[1])),
        )
        max_ratio = max(max_ratio, rad_K / rad_B)

    elapsed = time.perf_counter() - t0
    return {
        "engine": engine_name,
        "Lm_B": Lm_B,
        "Fu0": Fu0,
        "norm_inf_hi": norm_inf_hi,
        "max_containment_ratio": max_ratio,
        "det_J_mid": mp.det(J_mid),
        "elapsed": elapsed,
    }


# ---------------------------------------------------------------------------
# Main Certification Entrypoint
# ---------------------------------------------------------------------------

def main():
    t_total = time.perf_counter()

    # Exact rational midpoint u0 = (a21, a22, a31, a32, a33) (95 exact decimal digits)
    # with fixed exact rationals a11 = 1, a13 = 443/1000, a23 = 71/25.
    u0_dec = [
        "0.82514841159455308373634110496841219711199444244157128632429204037194825500637046583262162549940",
        "1.70401930457082012193500486634352185870822618609674626872085414362247938655022080937410148882618",
        "0.15231890058819705776708536791715379607413272721857606676546751445052039422099660951057997693130",
        "0.24357818405334157990335552739850467582983001672058197682265218419003274175807095237004262467386",
        "0.28632496407278012560012276188063502664939507918920200010049766381645723191006444797010797730581",
    ]
    u0 = tuple(iv_from_dec(s) for s in u0_dec)
    box_rad = iv_rat(1, 10 ** 70)
    B = tuple(u0_i + IV.mpf([-box_rad.b, box_rad.b]) for u0_i in u0)

    # 1. Certify Hopf chart positivity, invariants, transversality, and non-flat carrying simplex on B
    A_B, T_B, M_B, D_B, den_hopf_B, minors_B = build_hopf_chart(B, is_dual=False)
    assert_strict_pos(den_hopf_B, "Hopf chart denominator (a+e)d + fg")
    for i in range(3):
        for j in range(3):
            assert_strict_pos(A_B[i][j], f"A[{i+1},{j+1}]")
    assert_strict_pos(T_B, "T = tr(A)")
    assert_strict_pos(M_B, "M = M1 + M2 + M3")
    assert_strict_pos(D_B, "D = det(A)")
    assert_encloses_zero(D_B - T_B * M_B, "Hopf algebraic identity D - T*M")

    # Transverse Hopf derivative: dL_0/da_{12} = ((a+e)d + fg) / (2*(T^2 + M)) > 0
    dL0_da12_B = den_hopf_B / (2 * (T_B * T_B + M_B))
    assert_strict_pos(dL0_da12_B, "dL_0/da_{12}")

    # Flat carrying simplex invariant Pi(A) != 0 (excludes integrable center stratum)
    Pi_B = (
        (A_B[0][1] - A_B[1][1]) * (A_B[1][2] - A_B[2][2]) * (A_B[2][0] - A_B[0][0])
        + (A_B[1][0] - A_B[0][0]) * (A_B[2][1] - A_B[1][1]) * (A_B[0][2] - A_B[2][2])
    )
    assert_strict_nonzero_sign(Pi_B, "flat-simplex invariant Pi(A)")

    # 2. Certify Zeeman (1993) Class 26 strictly across the entire box B
    cls, canon_tuple, canon_perm, b_vals, planar_info = certify_zeeman_class_26(
        A_B, D_B, minors_B
    )

    # 3. Primary Krawczyk Certification: Method C (Direct 3D Complex Lyapunov)
    res_C = run_krawczyk_engine("MethodC_3D_Lyapunov", focal_values_method_C, u0, B, m=6)

    # 4. Independent Second-Engine Krawczyk Certification: Method A (2D Center Manifold)
    res_A = run_krawczyk_engine("MethodA_2D_CenterManifold", focal_values_method_A, u0, B, m=6)

    # 5. Cross-engine agreement check on L_6(B) and F(u0)
    assert_overlap(res_C["Lm_B"], res_A["Lm_B"], "L_6(B) Method C vs Method A")
    for k in range(5):
        assert_finite_iv(res_C["Fu0"][k], f"Fu0_C[{k}]")
        assert_finite_iv(res_A["Fu0"][k], f"Fu0_A[{k}]")
    assert_overlap(res_C["Fu0"][0], res_A["Fu0"][0], "L_1(u0) Method C vs Method A")

    # 6. Print human-readable certification summary
    total_time = time.perf_counter() - t_total
    print("=== 3D Competitive Lotka-Volterra: Certified Order-6 Weak Focus in Zeeman Class 26 ===")
    print(f"Precision: mpmath.iv dps = {DPS}, box radius r = 1e-70")
    print(f"Fixed exact rationals: a11 = 1, a13 = 443/1000, a23 = 71/25")
    print(f"Certified Zeeman class over entire box B: Class {cls} (canonical signs {canon_tuple}, perm {canon_perm})")
    print(f"Certified Hopf invariants over B:")
    print(f"  a12 in [{mp.nstr(mp.mpf(A_B[0][1]._mpi_[0]), 20)}, {mp.nstr(mp.mpf(A_B[0][1]._mpi_[1]), 20)}]")
    print(f"  T   in [{mp.nstr(mp.mpf(T_B._mpi_[0]), 20)}, {mp.nstr(mp.mpf(T_B._mpi_[1]), 20)}]")
    print(f"  M   in [{mp.nstr(mp.mpf(M_B._mpi_[0]), 20)}, {mp.nstr(mp.mpf(M_B._mpi_[1]), 20)}]")
    print(f"  D   in [{mp.nstr(mp.mpf(D_B._mpi_[0]), 20)}, {mp.nstr(mp.mpf(D_B._mpi_[1]), 20)}]")
    print(f"  Pi  in [{mp.nstr(mp.mpf(Pi_B._mpi_[0]), 12)}, {mp.nstr(mp.mpf(Pi_B._mpi_[1]), 12)}]")
    print(f"  dL_0/da_12 in [{mp.nstr(mp.mpf(dL0_da12_B._mpi_[0]), 12)}, {mp.nstr(mp.mpf(dL0_da12_B._mpi_[1]), 12)}] > 0")
    min_b = min(min(abs(mp.mpf(v._mpi_[0])), abs(mp.mpf(v._mpi_[1]))) for v in b_vals.values())
    print(f"  min |b_ij| >= {mp.nstr(min_b, 10)} > 0; axial b_ij = a_ii*r_j - a_ji*r_i:")
    for (i, j) in [(0, 1), (1, 0), (1, 2), (2, 1), (2, 0), (0, 2)]:
        v = b_vals[(i, j)]
        sgn = "+" if (v.a > 0) is True else "-"
        print(f"    b_{i+1}{j+1} in [{mp.nstr(mp.mpf(v._mpi_[0]), 12)}, {mp.nstr(mp.mpf(v._mpi_[1]), 12)}] ({sgn})")
    for (i1, j1, k1, sgn_Mk, sgn_mu, xi, xj, mu_d) in planar_info:
        print(
            f"    Planar saddle E_{i1}{j1}: x_{i1}~={mp.nstr(mp.mpf(xi._mpi_[0]), 10)}, "
            f"x_{j1}~={mp.nstr(mp.mpf(xj._mpi_[0]), 10)}, sgn(M_{k1})={sgn_Mk:+d}, "
            f"mu_{k1}~={mp.nstr(mp.mpf(mu_d._mpi_[0]), 10)} (sgn={sgn_mu:+d})"
        )
    for res in (res_C, res_A):
        print(f"Engine [{res['engine']}] ({res['elapsed']:.2f}s):")
        print(f"  ||I - C*DF(B)||_inf <= {mp.nstr(res['norm_inf_hi'], 6)} < 1  (nonsingular DF on B)")
        print(f"  max K(B) radius / B radius <= {mp.nstr(res['max_containment_ratio'], 6)} < 1  (strict K(B) subset int(B))")
        print(f"  L_6(B) in [{mp.nstr(mp.mpf(res['Lm_B']._mpi_[0]), 22)}, {mp.nstr(mp.mpf(res['Lm_B']._mpi_[1]), 22)}] < 0")
        print(f"  det(DF_mid) ~= {mp.nstr(res['det_J_mid'], 12)}")
    print(f"Dual-engine cross-check PASS (L_6(B) intervals overlap strictly below 0). Full 6x6 Bautin Jacobian nonsingular.")
    print(f"Total verification time: {total_time:.2f}s")
    print(json.dumps({"interval": ["6", "6"]}))


if __name__ == "__main__":
    main()
