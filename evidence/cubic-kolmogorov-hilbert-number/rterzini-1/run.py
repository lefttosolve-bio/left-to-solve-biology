#!/usr/bin/env python3
"""Rigorous mpmath.iv Krawczyk + Bautin certification of H_K(3) >= 7 (and M_K(3) >= 7).

This self-contained script certifies the existence of an explicit planar cubic
Kolmogorov system

    dx/dt = x * p(x, y),    dy/dt = y * q(x, y),    deg(p), deg(q) <= 2,

possessing an exact algebraic order-7 weak focus at (x0, y0) = (1, 1) in the
open first quadrant R^2_{>0}, with canonical linear part J_0 = [[0, -1], [1, 0]]
and a nonsingular 7x7 Bautin unfolding Jacobian in BOTH:
  1. The 7-parameter shifted-Hopf basis (tau, p20, p11, p02, q20, q11, q02), and
  2. A 7-parameter raw standard-monomial basis (b01, a20, a11, a02, b20, b11, b02)
     incorporating full Implicit Function Theorem (IFT) equilibrium drift.

Certification architecture (zero Python floats in any certified computation):
  1. Exact rational parsing (fractions.Fraction -> exact integer division in
     mpmath.iv at dps = 120, prec = 402 bits) of the 85-digit midpoint x0 in Q^6
     and closed Krawczyk box B around x0 of radius r = 10^-65.
  2. Exact Q-arithmetic structural Kolmogorov verification and exact affine
     equivalence proof over Q^7 connecting standard (x, y) polynomials p, q to
     the shifted (u, v) = (x - 1, y - 1) representation at (1, 1).
  3. Dense homogeneous O(d) Wallis-telescoping zero-sqrt real-Jordan homological
     solver (degree d = 3..16) in both primal mpmath.iv and dual-number
     mpmath.iv (including exact Euler-degree term -d * mu'(0) * H_d^(0)), with
     mandatory final-row check AND independent direct degree-16 polynomial-
     identity self-check asserting 0 in R[d][k] and max_abs(R[d][k]) < 10^-45
     for every monomial (d, k) on both primal and all 14 dual evaluations.
  4. Rigorous Krawczyk operator K(B) subset int(B) and Neumann contraction
     ||I_6 - C_6 * DF(B)||_inf < 1 proving existence and uniqueness of an exact
     algebraic zero x* in int(B) with L_1(x*) = ... = L_6(x*) = 0 and
     det(DF(x*)) != 0.
  5. Strict uniform sign enclosure L_7(B) > 0 (positive lower endpoint over all
     of B) and rigorous Neumann invertibility certification ||I_7 - C_7 * J_7(B)||_inf < 1
     and ||I_7 - C_raw * M_raw(B)||_inf < 1.

By Bautin's theorem, the Inverse Function Theorem, openness of strict focal-value
sign alternation and orbit containment in R^2_{>0}, and density of Q^12 in R^12,
there exist explicit rational polynomials p, q in Q[x, y] of degree <= 2 whose
cubic Kolmogorov system has at least 7 distinct hyperbolic limit cycles in
{x > 0, y > 0}. Hence H_K(3) >= 7 and M_K(3) >= 7.
"""

from fractions import Fraction
import json
import math
import mpmath as mp


# ---------------------------------------------------------------------------
# Precision & Embedded Exact Rational Certificate Data (Witness A: a=0, b=1)
# ---------------------------------------------------------------------------

IV_DPS = 120
mp.mp.dps = IV_DPS
mp.iv.dps = IV_DPS

PARAM_NAMES = ("p20", "p11", "p02", "q20", "q11", "q02")

# Exact 85-significant-digit decimal rationals for the midpoint x0 in Q^6
# of the canonical (a = 0, b = 1) order-7 weak focus at (x0, y0) = (1, 1).
X0_DECIMAL_STRINGS = (
    "-0.7179061655765296611772957164013082622936157302556573386682455146680718012037578063011",
    "0.6778726912742788266184239184544168240794335978568877528520501582675388452498248516879",
    "0.8914071585538117739860938921790854810963301379353213333220014994552856644737904630436",
    "0.3867586601578493604791276072361911001391194306209175992714712909388010190860085685492",
    "-1.525090042870036192896217488130374467322377310456546639599804004187649874252034970496",
    "0.03260158799661377039593882095626668398326707969665338991657928319809666948891672153169",
)

BOX_RADIUS_EXPONENT = 65          # r = 10^-65
POLY_RESIDUAL_TOL_EXPONENT = 45   # assert max_abs(R[d][k]) < 10^-45
TARGET_ORDER = 7                  # order-7 weak focus -> degree 2*7 + 2 = 16


# Precompute exact double factorials n!! for n in [-1, 20] with (-1)!! = 0!! = 1
def _build_double_factorials(limit):
    table = {}
    for n in range(-1, limit + 1):
        if n <= 0:
            table[n] = 1
        else:
            acc = 1
            for j in range(n, 0, -2):
                acc *= j
            table[n] = acc
    return table


DFACT = _build_double_factorials(2 * TARGET_ORDER + 6)


# ---------------------------------------------------------------------------
# Strict Zero-Float mpmath.iv & Dual-Number Helpers
# ---------------------------------------------------------------------------

def iv_lo(z):
    """Exact lower endpoint of an mpmath.iv.mpf as mp.mpf."""
    return mp.mp.make_mpf(z._mpi_[0])


def iv_hi(z):
    """Exact upper endpoint of an mpmath.iv.mpf as mp.mpf."""
    return mp.mp.make_mpf(z._mpi_[1])


def iv_mid(z):
    """Midpoint of an mpmath.iv.mpf as mp.mpf (used ONLY for preconditioners & display)."""
    return iv_lo(z.mid)


def iv_max_abs(z):
    """Rigorous outward-rounded upper bound on max_{t in z} |t| as mp.mpf."""
    return iv_hi(abs(z))


def iv_contains_zero(z):
    """Exact predicate: 0 in [z.a, z.b]."""
    return iv_lo(z) <= 0 <= iv_hi(z)


def iv_strict_subset(inner, outer):
    """Exact predicate: [inner.a, inner.b] subset (outer.a, outer.b)."""
    return iv_lo(inner) > iv_lo(outer) and iv_hi(inner) < iv_hi(outer)


def iv_from_int(n):
    """Convert an exact Python int (strictly within mp.iv.prec) to an exact point interval."""
    if type(n) is not int:
        raise TypeError(f"Expected exact int, got {type(n).__name__}")
    if abs(n).bit_length() >= mp.iv.prec:
        raise ValueError(f"Integer bit_length {abs(n).bit_length()} >= mp.iv.prec {mp.iv.prec}")
    iv = mp.iv.mpf(n)
    if iv._mpi_[0] != iv._mpi_[1] or int(iv_lo(iv)) != n:
        raise ValueError(f"Non-exact integer interval conversion for {n}")
    return iv


def iv_from_fraction(f):
    """Convert an exact Fraction to a guaranteed outward-rounded mpmath.iv.mpf."""
    if not isinstance(f, Fraction):
        raise TypeError(f"Expected Fraction, got {type(f).__name__}")
    if f.denominator == 1:
        return iv_from_int(f.numerator)
    return iv_from_int(f.numerator) / iv_from_int(f.denominator)


def iv_point_from_mpf(m):
    """Convert an mp.mpf (at prec <= mp.iv.prec) into an exact dyadic point interval [m, m]."""
    if not isinstance(m, mp.mpf):
        raise TypeError(f"Expected mp.mpf, got {type(m).__name__}")
    iv = mp.iv.mpf(m)
    if iv._mpi_[0] != iv._mpi_[1] or iv._mpi_[0] != m._mpf_:
        raise ValueError("Preconditioner entry did not convert as an exact point interval")
    return iv


IV_ZERO = iv_from_int(0)
IV_ONE = iv_from_int(1)
IV_TWO = iv_from_int(2)
IV_HALF = iv_from_fraction(Fraction(1, 2))


class IvDual:
    """First-order dual interval r + d*eps over mpmath.iv[eps]/(eps^2)."""

    __slots__ = ("r", "d")

    def __init__(self, r, d=None):
        self.r = r if isinstance(r, mp.iv.mpf) else iv_from_int(r)
        if d is None:
            self.d = IV_ZERO
        else:
            self.d = d if isinstance(d, mp.iv.mpf) else iv_from_int(d)

    def __neg__(self):
        return IvDual(-self.r, -self.d)

    def __add__(self, other):
        if isinstance(other, IvDual):
            return IvDual(self.r + other.r, self.d + other.d)
        c = other if isinstance(other, mp.iv.mpf) else iv_from_int(other)
        return IvDual(self.r + c, self.d)

    def __sub__(self, other):
        if isinstance(other, IvDual):
            return IvDual(self.r - other.r, self.d - other.d)
        c = other if isinstance(other, mp.iv.mpf) else iv_from_int(other)
        return IvDual(self.r - c, self.d)

    def __mul__(self, other):
        if isinstance(other, IvDual):
            return IvDual(self.r * other.r, self.r * other.d + self.d * other.r)
        c = other if isinstance(other, mp.iv.mpf) else iv_from_int(other)
        return IvDual(self.r * c, self.d * c)

    def __truediv__(self, other):
        if isinstance(other, IvDual):
            if iv_contains_zero(other.r):
                raise ZeroDivisionError("Zero contained in IvDual divisor interval")
            inv = IV_ONE / other.r
            return IvDual(self.r * inv, (self.d * other.r - self.r * other.d) * inv * inv)
        c = other if isinstance(other, mp.iv.mpf) else iv_from_int(other)
        if iv_contains_zero(c):
            raise ZeroDivisionError("Zero contained in scalar divisor interval")
        return IvDual(self.r / c, self.d / c)


# ---------------------------------------------------------------------------
# Exact Structural Kolmogorov Checks & Standard <-> Shifted Equivalence
# ---------------------------------------------------------------------------

def expand_shifted_to_standard(p20, p11, p02, q20, q11, q02, tau, one, two):
    """Expand shifted (u, v) = (x - 1, y - 1) Witness A polynomials into standard (x, y) basis.

    p(1+u, 1+v) = -v + p20*u^2 + p11*u*v + p02*v^2
    q(1+u, 1+v) =  u + tau*v + q20*u^2 + q11*u*v + q02*v^2
    Returns dicts a[(i, j)], b[(i, j)] for p(x,y) = sum a_{ij} x^i y^j, q(x,y) = sum b_{ij} x^i y^j.
    """
    a = {
        (0, 0): one + p20 + p11 + p02,
        (1, 0): -(two * p20) - p11,
        (0, 1): -one - p11 - two * p02,
        (2, 0): p20,
        (1, 1): p11,
        (0, 2): p02,
    }
    b = {
        (0, 0): -one - tau + q20 + q11 + q02,
        (1, 0): one - two * q20 - q11,
        (0, 1): tau - q11 - two * q02,
        (2, 0): q20,
        (1, 1): q11,
        (0, 2): q02,
    }
    return a, b


def shifted_kolmogorov_coeffs(p20, p11, p02, q20, q11, q02, tau, zero, one):
    """Exact shifted Kolmogorov expansion of f(1+u,1+v) = (1+u)*p(1+u,1+v) and g(1+u,1+v)."""
    f_sh = {
        0: [zero],
        1: [zero, -one],
        2: [p20, p11 - one, p02],
        3: [p20, p11, p02, zero],
    }
    g_sh = {
        0: [zero],
        1: [one, tau],
        2: [q20, q11 + one, q02 + tau],
        3: [zero, q20, q11, q02],
    }
    return f_sh, g_sh


def shift_poly3_exact_frac(poly, x0, y0):
    """Exact binomial shift of a degree <= 3 polynomial over Q to (X, Y) = (x - x0, y - y0)."""
    out = {d: [Fraction(0)] * (d + 1) for d in range(4)}
    for (i, j), c in poly.items():
        assert i >= 0 and j >= 0 and i + j <= 3
        for k in range(i + 1):
            ck = math.comb(i, k) * (x0 ** (i - k))
            for l in range(j + 1):
                cl = math.comb(j, l) * (y0 ** (j - l))
                out[k + l][l] += c * ck * cl
    return out


def verify_structural_kolmogorov_and_affine_equivalence(x0_frac):
    """Prove over exact Q:
      1. Affine equivalence standard (x, y) <-> shifted (u, v) on ALL of R^7
         (verified at 8 affine-independent exact rational points: 0 and e_1..e_7).
      2. Exact Kolmogorov structure (deg p, q <= 2; f(0, y) == 0; g(x, 0) == 0),
         open-quadrant equilibrium (1, 1) in R^2_{>0}, exact p(1,1) = q(1,1) = 0,
         and exact linear part J_0 = [[0, -1], [1, 0]] (tr = 0, det = 1) at midpoint x0.
    Returns exact Fraction dicts (a0_frac, b0_frac) of midpoint polynomials p0(x, y), q0(x, y).
    """
    basis_pts = [[Fraction(0)] * 7] + [
        [Fraction(1 if j == i else 0) for j in range(7)] for i in range(7)
    ]
    for pt in basis_pts:
        a_f, b_f = expand_shifted_to_standard(*pt, Fraction(1), Fraction(2))
        assert all(i >= 0 and j >= 0 and i + j <= 2 for (i, j) in a_f)
        assert all(i >= 0 and j >= 0 and i + j <= 2 for (i, j) in b_f)
        f_f = {(i + 1, j): c for (i, j), c in a_f.items()}
        g_f = {(i, j + 1): c for (i, j), c in b_f.items()}
        # Axis invariance: x | f(x, y) and y | g(x, y), total degree <= 3
        assert all(i >= 1 and j >= 0 and i + j <= 3 for (i, j) in f_f)
        assert all(i >= 0 and j >= 1 and i + j <= 3 for (i, j) in g_f)
        f_dir = shift_poly3_exact_frac(f_f, Fraction(1), Fraction(1))
        g_dir = shift_poly3_exact_frac(g_f, Fraction(1), Fraction(1))
        f_exp, g_exp = shifted_kolmogorov_coeffs(*pt, Fraction(0), Fraction(1))
        assert f_dir == f_exp and g_dir == g_exp

    # Verify midpoint x0 in exact Q
    eq_x, eq_y = Fraction(1), Fraction(1)
    assert eq_x > 0 and eq_y > 0
    a0_frac, b0_frac = expand_shifted_to_standard(*x0_frac, Fraction(0), Fraction(1), Fraction(2))
    assert all(i >= 0 and j >= 0 and i + j <= 2 for (i, j) in a0_frac)
    assert all(i >= 0 and j >= 0 and i + j <= 2 for (i, j) in b0_frac)
    f0_frac = {(i + 1, j): c for (i, j), c in a0_frac.items()}
    g0_frac = {(i, j + 1): c for (i, j), c in b0_frac.items()}
    assert all(i >= 1 and i + j <= 3 for (i, j) in f0_frac)
    assert all(j >= 1 and i + j <= 3 for (i, j) in g0_frac)
    # Exact axis vanishing check: f(0, y) == 0, g(x, 0) == 0
    assert sum(c for (i, _), c in f0_frac.items() if i == 0) == 0
    assert sum(c for (_, j), c in g0_frac.items() if j == 0) == 0
    # Exact equilibrium and linear part at (1, 1)
    assert sum(a0_frac.values()) == Fraction(0)
    assert sum(b0_frac.values()) == Fraction(0)
    f0_sh = shift_poly3_exact_frac(f0_frac, eq_x, eq_y)
    g0_sh = shift_poly3_exact_frac(g0_frac, eq_x, eq_y)
    assert f0_sh[0] == [Fraction(0)] and g0_sh[0] == [Fraction(0)]
    j11, j12 = f0_sh[1][0], f0_sh[1][1]
    j21, j22 = g0_sh[1][0], g0_sh[1][1]
    assert (j11, j12, j21, j22) == (Fraction(0), Fraction(-1), Fraction(1), Fraction(0))
    assert j11 + j22 == Fraction(0)
    assert j11 * j22 - j12 * j21 == Fraction(1)
    return a0_frac, b0_frac


def shift_poly3_iv(poly, x0, y0, is_dual=False):
    """Exact binomial shift of a degree <= 3 polynomial in mpmath.iv or IvDual."""
    z0 = IvDual(IV_ZERO, IV_ZERO) if is_dual else IV_ZERO
    one = IvDual(IV_ONE, IV_ZERO) if is_dual else IV_ONE
    xp = [one]
    yp = [one]
    for _ in range(3):
        xp.append(xp[-1] * x0)
        yp.append(yp[-1] * y0)
    out = {d: [z0] * (d + 1) for d in range(4)}
    for (i, j), c in poly.items():
        for k in range(i + 1):
            ck_s = iv_from_int(math.comb(i, k))
            ck = IvDual(ck_s, IV_ZERO) if is_dual else ck_s
            tx = c * ck * xp[i - k]
            for l in range(j + 1):
                cl_s = iv_from_int(math.comb(j, l))
                cl = IvDual(cl_s, IV_ZERO) if is_dual else cl_s
                out[k + l][l] = out[k + l][l] + tx * cl * yp[j - l]
    return out


# ---------------------------------------------------------------------------
# Zero-Sqrt Real-Jordan Normalization & Dense O(d) Wallis Homological Solver
# ---------------------------------------------------------------------------

def apply_real_jordan_deg23(f_sh, g_sh, is_dual=False):
    """Apply zero-sqrt real-Jordan gauge T = [[-b, 0], [a_hat, 1]] to shifted cubic ODE.

    Transforms (X, Y) = T * (u, v) so the linear part becomes:
        u' = mu * u - v + P_2(u, v) + P_3(u, v),
        v' = Delta * u + mu * v + Q_2(u, v) + Q_3(u, v),
    where mu = (a + d)/2, a_hat = (a - d)/2, Delta = -a_hat^2 - b*c > 0.
    Asserts exact primal center condition mu^(0) == [0, 0] and Delta^(0) > 0.
    """
    z0 = IvDual(IV_ZERO, IV_ZERO) if is_dual else IV_ZERO
    one = IvDual(IV_ONE, IV_ZERO) if is_dual else IV_ONE
    half = IvDual(IV_HALF, IV_ZERO) if is_dual else IV_HALF

    a_lin, b_lin = f_sh[1][0], f_sh[1][1]
    c_lin, d_lin = g_sh[1][0], g_sh[1][1]
    mu = (a_lin + d_lin) * half
    a_hat = (a_lin - d_lin) * half
    Delta = -(a_hat * a_hat) - b_lin * c_lin

    if is_dual:
        assert iv_lo(Delta.r) > 0, "Delta.r must be strictly positive"
        assert not iv_contains_zero(b_lin.r), "b_lin.r must be bounded away from 0"
        assert iv_lo(mu.r) == 0 and iv_hi(mu.r) == 0, "Primal mu must be exact [0, 0]"
    else:
        assert iv_lo(Delta) > 0, "Delta must be strictly positive"
        assert not iv_contains_zero(b_lin), "b_lin must be bounded away from 0"
        assert iv_lo(mu) == 0 and iv_hi(mu) == 0, "Primal mu must be exact [0, 0]"

    neg_b = -b_lin
    inv_neg_b = one / neg_b
    a_hat_over_b = a_hat / b_lin

    P_deg = {}
    Q_deg = {}
    for deg in (2, 3):
        f_uv = [z0] * (deg + 1)
        g_uv = [z0] * (deg + 1)
        nb_pow = [one]
        ah_pow = [one]
        for _ in range(deg):
            nb_pow.append(nb_pow[-1] * neg_b)
            ah_pow.append(ah_pow[-1] * a_hat)
        for r in range(deg + 1):
            cf = f_sh[deg][r] * nb_pow[deg - r]
            cg = g_sh[deg][r] * nb_pow[deg - r]
            for s in range(r + 1):
                comb_s = iv_from_int(math.comb(r, s))
                comb_c = IvDual(comb_s, IV_ZERO) if is_dual else comb_s
                fac = comb_c * ah_pow[r - s]
                f_uv[s] = f_uv[s] + cf * fac
                g_uv[s] = g_uv[s] + cg * fac
        P_deg[deg] = [inv_neg_b * f_uv[s] for s in range(deg + 1)]
        Q_deg[deg] = [a_hat_over_b * f_uv[s] + g_uv[s] for s in range(deg + 1)]
    return P_deg, Q_deg, Delta, mu


def hom_solve_and_verify(P_deg, Q_deg, Delta, mu, order_k, is_dual=False):
    """Dense homogeneous O(d) Wallis-telescoping homological solver up to degree 2*order_k+2.

    Computes H(u, v) = (1/2)*(Delta*u^2 + v^2) + sum_{d=3}^{2k+2} H_d(u, v) and
    focal values V_0, V_1, ..., V_k satisfying
        H_u * u' + H_v * v' - sum_{m=0}^{k} V_m * (Delta*u^2 + v^2)^{m+1} == 0 mod (u, v)^{2k+3}.
    In dual mode, includes the exact Euler-degree adjustment -d * mu'(0) * H_d^(0).
    Independently verifies EVERY final-row identity AND expands the full degree-(2k+2)
    polynomial residual directly, asserting 0 in R[d][r] and max_abs(R[d][r]) < 10^-45.
    """
    z0 = IvDual(IV_ZERO, IV_ZERO) if is_dual else IV_ZERO
    o1 = IvDual(IV_ONE, IV_ZERO) if is_dual else IV_ONE
    half = IvDual(IV_HALF, IV_ZERO) if is_dual else IV_HALF
    c_fn = (lambda n: IvDual(iv_from_int(n), IV_ZERO)) if is_dual else iv_from_int
    tol = iv_hi(iv_from_fraction(Fraction(1, 10 ** POLY_RESIDUAL_TOL_EXPONENT)))

    def solve_level(d, rhs_vec, Del, dual_mode):
        zz = IvDual(IV_ZERO, IV_ZERO) if dual_mode else IV_ZERO
        oo = IvDual(IV_ONE, IV_ZERO) if dual_mode else IV_ONE
        cf = (lambda n: IvDual(iv_from_int(n), IV_ZERO)) if dual_mode else iv_from_int
        h = [zz] * (d + 1)
        if d & 1:
            for r in range(0, d, 2):
                prev = h[r - 1] if r > 0 else zz
                h[r + 1] = (rhs_vec[r] + cf(d - r + 1) * prev) / (Del * cf(r + 1))
            for r in range(d, 0, -2):
                nxt = h[r + 1] if r < d else zz
                h[r - 1] = (Del * cf(r + 1) * nxt - rhs_vec[r]) / cf(d - r + 1)
            return h, None

        N = d // 2
        h[0] = zz
        for r in range(1, d, 2):
            h[r + 1] = (rhs_vec[r] + cf(d - r + 1) * h[r - 1]) / (Del * cf(r + 1))

        dpows = [oo]
        for _ in range(N):
            dpows.append(dpows[-1] * Del)

        wsum = zz
        for s_i in range(N + 1):
            wi = DFACT[2 * s_i - 1] * DFACT[2 * N - 2 * s_i - 1]
            wsum = wsum + dpows[s_i] * cf(wi) * rhs_vec[2 * s_i]
        Vm = (-wsum) / (dpows[N] * cf(DFACT[2 * N]))

        for s_i in range(N):
            r = 2 * s_i
            prev = h[r - 1] if r > 0 else zz
            ec = cf(math.comb(N, s_i)) * dpows[N - s_i]
            h[r + 1] = (rhs_vec[r] + Vm * ec + cf(d - r + 1) * prev) / (Del * cf(r + 1))

        # Mandatory final-row consistency check at r = d: -h[d-1] == rhs_vec[d] + Vm
        final_res = -h[d - 1] - rhs_vec[d] - Vm
        if dual_mode:
            assert iv_contains_zero(final_res.r) and iv_contains_zero(final_res.d)
            assert iv_max_abs(final_res.r) < tol and iv_max_abs(final_res.d) < tol
        else:
            assert iv_contains_zero(final_res)
            assert iv_max_abs(final_res) < tol
        return h, Vm

    max_deg = 2 * order_k + 2
    H = {2: [half * Delta, z0, half]}
    V_list = [mu]

    for d in range(3, max_deg + 1):
        R = [z0] * (d + 1)
        for s in range(max(2, d - 2), d):
            nl = d + 1 - s
            Hs = H[s]
            P_nl = P_deg[nl]
            Q_nl = Q_deg[nl]
            for r1 in range(s):
                cu = Hs[r1] * c_fn(s - r1)
                cv = Hs[r1 + 1] * c_fn(r1 + 1)
                for r2 in range(nl + 1):
                    R[r1 + r2] = R[r1 + r2] + cu * P_nl[r2] + cv * Q_nl[r2]
        rhs = [-v for v in R]
        if is_dual:
            # Since mu.r == [0, 0] exactly, d * mu * H_d = eps * (d * mu.d * H_d^(0)) mod eps^2.
            rhs_r = [v.r for v in rhs]
            h_primal, _ = solve_level(d, rhs_r, Delta.r, False)
            d_mu = IvDual(IV_ZERO, iv_from_int(d) * mu.d)
            rhs_adj = [rhs[r] - d_mu * IvDual(h_primal[r], IV_ZERO) for r in range(d + 1)]
            h_vec, Vm = solve_level(d, rhs_adj, Delta, True)
        else:
            h_vec, Vm = solve_level(d, rhs, Delta, False)
        H[d] = h_vec
        if Vm is not None:
            V_list.append(Vm)

    # Independent direct degree-(2*order_k + 2) homogeneous polynomial-identity self-check
    dpows_chk = [o1]
    for _ in range(order_k + 1):
        dpows_chk.append(dpows_chk[-1] * Delta)

    max_res_r = mp.mpf(0)
    max_res_d = mp.mpf(0)
    monomial_count = 0

    # Degrees 0 and 1 vanish identically since H starts at degree 2 and u', v' start at degree 1.
    for d in range(2, max_deg + 1):
        lhs = [z0] * (d + 1)
        Hd = H[d]
        for r in range(d + 1):
            val = c_fn(d) * mu * Hd[r]
            if r > 0:
                val = val - c_fn(d - r + 1) * Hd[r - 1]
            if r < d:
                val = val + Delta * c_fn(r + 1) * Hd[r + 1]
            lhs[r] = val
        for s in range(max(2, d - 2), d):
            nl = d + 1 - s
            Hs = H[s]
            P_nl = P_deg[nl]
            Q_nl = Q_deg[nl]
            for r1 in range(s):
                cu = Hs[r1] * c_fn(s - r1)
                cv = Hs[r1 + 1] * c_fn(r1 + 1)
                for r2 in range(nl + 1):
                    lhs[r1 + r2] = lhs[r1 + r2] + cu * P_nl[r2] + cv * Q_nl[r2]
        if d % 2 == 0:
            N = d // 2
            Vm = V_list[N - 1]
            for s_i in range(N + 1):
                r = 2 * s_i
                lhs[r] = lhs[r] - Vm * c_fn(math.comb(N, s_i)) * dpows_chk[N - s_i]
        for r in range(d + 1):
            monomial_count += 1
            if is_dual:
                assert iv_contains_zero(lhs[r].r) and iv_contains_zero(lhs[r].d), (
                    f"Poly identity check failed (0 not in residual) at d={d}, r={r}"
                )
                mr = iv_max_abs(lhs[r].r)
                md = iv_max_abs(lhs[r].d)
                assert mr < tol and md < tol, f"Residual exceeded 10^-45 at d={d}, r={r}"
                if mr > max_res_r:
                    max_res_r = mr
                if md > max_res_d:
                    max_res_d = md
            else:
                assert iv_contains_zero(lhs[r]), (
                    f"Poly identity check failed (0 not in residual) at d={d}, r={r}"
                )
                mr = iv_max_abs(lhs[r])
                assert mr < tol, f"Residual exceeded 10^-45 at d={d}, r={r}"
                if mr > max_res_r:
                    max_res_r = mr

    # Number of homogeneous monomials of degrees 2..16 is (17*18)/2 - 3 = 150
    assert monomial_count == (max_deg + 1) * (max_deg + 2) // 2 - 3
    return V_list, max_res_r, max_res_d


# ---------------------------------------------------------------------------
# Rigorous Interval Matrix Inversion & Neumann-Series Nonsingularity Check
# ---------------------------------------------------------------------------

def certify_matrix_invertible_neumann(M_iv):
    """Certify that every real matrix M in M_iv (n x n interval matrix) is invertible.

    Computes an approximate inverse C_mp = mid(M_iv)^{-1} in mp.mpf, converts it
    to an exact dyadic point-interval matrix C_iv, evaluates E = I_n - C_iv * M_iv
    strictly in mpmath.iv, and asserts rigorous outward-rounded upper bound
        ||I_n - C * M_iv||_inf < 1.
    Returns (C_iv, E_iv, norm_upper_mpf, det_mid_mpf).
    """
    n = len(M_iv)
    M_mid = mp.matrix([[iv_mid(M_iv[r][c]) for c in range(n)] for r in range(n)])
    C_mp = M_mid ** -1
    C_iv = [[iv_point_from_mpf(C_mp[r, c]) for c in range(n)] for r in range(n)]

    E_iv = [[None] * n for _ in range(n)]
    norm_upper = mp.mpf(0)
    for r in range(n):
        row_abs_sum = IV_ZERO
        for c in range(n):
            acc = IV_ONE if r == c else IV_ZERO
            for k in range(n):
                acc = acc - C_iv[r][k] * M_iv[k][c]
            E_iv[r][c] = acc
            row_abs_sum = row_abs_sum + abs(acc)
        row_ub = iv_hi(row_abs_sum)
        if row_ub > norm_upper:
            norm_upper = row_ub

    assert norm_upper < mp.mpf(1), f"Neumann contraction failed: ||I - C*M||_inf = {norm_upper}"
    return C_iv, E_iv, norm_upper, mp.det(M_mid)


# ---------------------------------------------------------------------------
# Raw Standard-Monomial Dual Shift WITH Full IFT Equilibrium Drift
# ---------------------------------------------------------------------------

def shift_raw_dual_with_ift_drift(fB_sh_primal, gB_sh_primal, aB_std, bB_std, da, db):
    """Build exact dual shifted system for a raw standard-monomial perturbation (da, db).

    At every x in B, the unperturbed equilibrium is exact (1, 1) with exact
    linearization J_0 = [[0, -1], [1, 0]] (proven identically over Q^7).
    Under raw perturbation f -> f + eps*df_raw, g -> g + eps*dg_raw, the IFT
    equilibrium drift solves J_0 * (dx, dy)^T = -(df_raw(1, 1), dg_raw(1, 1))^T,
    giving exact dx = -dg_raw(1, 1) and dy = df_raw(1, 1).

    The dual shifted system is constructed dependency-free with exact primal
    mu.r == [0, 0] and exact zero constant term (0, 0) in both primal and dual,
    AND independently cross-checked coefficient-by-coefficient against direct
    raw shift_poly3_iv(f_dual_raw, 1 + eps*dx, 1 + eps*dy)!
    """
    df_raw = {(i + 1, j): c for (i, j), c in da.items()}
    dg_raw = {(i, j + 1): c for (i, j), c in db.items()}
    df_sh = shift_poly3_iv(df_raw, IV_ONE, IV_ONE, False)
    dg_sh = shift_poly3_iv(dg_raw, IV_ONE, IV_ONE, False)

    # J_0 = [[0, -1], [1, 0]] => (-dy, dx) = (-df(1,1), -dg(1,1))
    dx = -dg_sh[0][0]
    dy = df_sh[0][0]

    fd_sh = {}
    gd_sh = {}
    for d in range(4):
        flist = []
        glist = []
        for r in range(d + 1):
            df_c = df_sh[d][r]
            dg_c = dg_sh[d][r]
            if d < 3:
                du_f = iv_from_int(d + 1 - r) * fB_sh_primal[d + 1][r]
                dv_f = iv_from_int(r + 1) * fB_sh_primal[d + 1][r + 1]
                du_g = iv_from_int(d + 1 - r) * gB_sh_primal[d + 1][r]
                dv_g = iv_from_int(r + 1) * gB_sh_primal[d + 1][r + 1]
                df_c = df_c + dx * du_f + dy * dv_f
                dg_c = dg_c + dx * du_g + dy * dv_g
            flist.append(IvDual(fB_sh_primal[d][r], df_c))
            glist.append(IvDual(gB_sh_primal[d][r], dg_c))
        fd_sh[d] = flist
        gd_sh[d] = glist

    # Verify exact equilibrium preservation in BOTH primal and dual parts
    assert iv_lo(fd_sh[0][0].r) == 0 and iv_hi(fd_sh[0][0].r) == 0
    assert iv_lo(fd_sh[0][0].d) == 0 and iv_hi(fd_sh[0][0].d) == 0
    assert iv_lo(gd_sh[0][0].r) == 0 and iv_hi(gd_sh[0][0].r) == 0
    assert iv_lo(gd_sh[0][0].d) == 0 and iv_hi(gd_sh[0][0].d) == 0

    # Independent cross-check against direct raw standard-monomial binomial shift
    a_d = {k: IvDual(aB_std[k], da.get(k, IV_ZERO)) for k in aB_std}
    b_d = {k: IvDual(bB_std[k], db.get(k, IV_ZERO)) for k in bB_std}
    f_d_raw = {(i + 1, j): c for (i, j), c in a_d.items()}
    g_d_raw = {(i, j + 1): c for (i, j), c in b_d.items()}
    f_chk = shift_poly3_iv(f_d_raw, IvDual(IV_ONE, dx), IvDual(IV_ONE, dy), True)
    g_chk = shift_poly3_iv(g_d_raw, IvDual(IV_ONE, dx), IvDual(IV_ONE, dy), True)
    for d in range(4):
        for r in range(d + 1):
            assert iv_contains_zero(fd_sh[d][r].r - f_chk[d][r].r)
            assert iv_contains_zero(fd_sh[d][r].d - f_chk[d][r].d)
            assert iv_contains_zero(gd_sh[d][r].r - g_chk[d][r].r)
            assert iv_contains_zero(gd_sh[d][r].d - g_chk[d][r].d)

    return fd_sh, gd_sh, dx, dy


def format_exact_decimal_fraction(f):
    """Format a Fraction with power-of-10 denominator cleanly as an exact decimal string."""
    # Find minimal k >= 0 such that f * 10^k is an integer
    den = f.denominator
    p2 = 0
    while den % 2 == 0:
        den //= 2
        p2 += 1
    p5 = 0
    while den % 5 == 0:
        den //= 5
        p5 += 1
    assert den == 1, "Expected terminating decimal Fraction"
    k = max(p2, p5)
    scaled = f.numerator * (10 ** k // f.denominator)
    sign = "-" if scaled < 0 else ""
    digits = str(abs(scaled))
    if k == 0:
        return sign + digits
    if len(digits) <= k:
        digits = "0" * (k - len(digits) + 1) + digits
    int_part = digits[:-k]
    frac_part = digits[-k:].rstrip("0")
    if not frac_part:
        return sign + int_part
    return f"{sign}{int_part}.{frac_part}"


# ---------------------------------------------------------------------------
# Main Certification Pipeline
# ---------------------------------------------------------------------------

def main():
    print("=" * 78)
    print("Rigorous mpmath.iv Krawczyk + Bautin Certification: H_K(3) >= 7, M_K(3) >= 7")
    print("=" * 78)
    print(f"Precision: mp.iv.dps = {mp.iv.dps} (prec = {mp.iv.prec} bits), box radius r = 10^-{BOX_RADIUS_EXPONENT}")

    # 1. Parse exact midpoint rationals and construct rigorous closed box B
    x0_frac = [Fraction(s) for s in X0_DECIMAL_STRINGS]
    x0_iv = [iv_from_fraction(f) for f in x0_frac]
    r_frac = Fraction(1, 10 ** BOX_RADIUS_EXPONENT)
    r_iv = iv_from_fraction(r_frac)

    box_iv = []
    for i in range(6):
        lo_i = iv_lo(x0_iv[i].a - r_iv.b)
        hi_i = iv_hi(x0_iv[i].b + r_iv.b)
        bi = mp.iv.mpf([lo_i, hi_i])
        assert iv_strict_subset(x0_iv[i], bi), f"x0[{i}] not strictly inside B[{i}]"
        box_iv.append(bi)

    # 2. Structural Kolmogorov check + exact Q^7 affine equivalence
    a0_frac, b0_frac = verify_structural_kolmogorov_and_affine_equivalence(x0_frac)
    print("\n[Check 1] Structural Kolmogorov & Exact Q^7 Affine Equivalence: PASS")
    print("  - Open-quadrant equilibrium: (x0, y0) = (1, 1) in R^2_{>0}")
    print("  - Exact unperturbed linearization: J_0 = [[0, -1], [1, 0]] (tr = 0, det = 1)")
    print("  - Exact midpoint polynomials in standard (x, y) monomial basis:")
    mon_order = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))
    for i, j in mon_order:
        print(f"      a_{i}{j} = {format_exact_decimal_fraction(a0_frac[(i, j)])}")
    for i, j in mon_order:
        print(f"      b_{i}{j} = {format_exact_decimal_fraction(b0_frac[(i, j)])}")

    # 3. Point evaluation F(x0) in mpmath.iv + direct degree-16 identity check
    f0_sh, g0_sh = shifted_kolmogorov_coeffs(*x0_iv, IV_ZERO, IV_ZERO, IV_ONE)
    P0, Q0, Del0, mu0 = apply_real_jordan_deg23(f0_sh, g0_sh, False)
    V0_pt, max_res_pt, _ = hom_solve_and_verify(P0, Q0, Del0, mu0, TARGET_ORDER, False)
    max_F0_ub = max(iv_max_abs(V0_pt[m]) for m in range(1, 7))
    print("\n[Check 2] Midpoint F(x0) Evaluation & Degree-16 Polynomial Identity: PASS")
    print(f"  - max_{{1<=m<=6}} |L_m(x0)| <= {mp.nstr(max_F0_ub, 12)}")
    print(f"  - max degree-16 identity residual (150 monomials): <= {mp.nstr(max_res_pt, 10)}")

    # 4. Box primal evaluation over B + L_7(B) > 0 + direct degree-16 identity check
    fB_sh, gB_sh = shifted_kolmogorov_coeffs(*box_iv, IV_ZERO, IV_ZERO, IV_ONE)
    PB, QB, DelB, muB = apply_real_jordan_deg23(fB_sh, gB_sh, False)
    VB_primal, max_res_box, _ = hom_solve_and_verify(PB, QB, DelB, muB, TARGET_ORDER, False)
    L7_B = VB_primal[TARGET_ORDER]
    assert iv_lo(L7_B) > 0, f"L7(B) not strictly positive: [{iv_lo(L7_B)}, {iv_hi(L7_B)}]"
    print("\n[Check 3] Uniform Box Primal Evaluation & Non-Degeneracy L_7(B) > 0: PASS")
    print(f"  - L_7(B) in [{mp.nstr(iv_lo(L7_B), 55)},")
    print(f"               {mp.nstr(iv_hi(L7_B), 55)}]")
    print(f"  - Strictly positive lower endpoint: L_7(B).lo > 0")
    print(f"  - max degree-16 identity residual over B: <= {mp.nstr(max_res_box, 10)}")

    # 5. Full 7x7 shifted-Hopf Jacobian J_7(B) via exact dual-number mpmath.iv AD
    J7_iv = [[None] * 7 for _ in range(7)]
    max_res_j7 = mp.mpf(0)
    for col in range(7):
        tau_d = IvDual(IV_ZERO, IV_ONE if col == 0 else IV_ZERO)
        x_d = [IvDual(box_iv[i], IV_ONE if col == i + 1 else IV_ZERO) for i in range(6)]
        fd_sh, gd_sh = shifted_kolmogorov_coeffs(*x_d, tau_d, IvDual(IV_ZERO, IV_ZERO), IvDual(IV_ONE, IV_ZERO))
        Pd, Qd, Deld, mud = apply_real_jordan_deg23(fd_sh, gd_sh, True)
        Vd, mr, md = hom_solve_and_verify(Pd, Qd, Deld, mud, TARGET_ORDER, True)
        # Verify primal consistency across every dual column
        for m in range(TARGET_ORDER + 1):
            assert iv_contains_zero(Vd[m].r - VB_primal[m]), f"Primal mismatch in J7 col {col}, m={m}"
        if mr > max_res_j7:
            max_res_j7 = mr
        if md > max_res_j7:
            max_res_j7 = md
        for row in range(7):
            J7_iv[row][col] = Vd[row].d

    # Structural check on top row of J_7: dL_0/dtau == 1/2, dL_0/d(p20..q02) == 0
    assert iv_contains_zero(J7_iv[0][0] - IV_HALF), "dL_0/dtau must enclose 1/2"
    for c in range(1, 7):
        assert iv_lo(J7_iv[0][c]) == 0 and iv_hi(J7_iv[0][c]) == 0, f"dL_0/dx_{c} must be exact 0"

    # 6. Rigorous Krawczyk Contraction Proof on F = (L_1, ..., L_6) over B
    DF_B = [[J7_iv[r + 1][c + 1] for c in range(6)] for r in range(6)]
    C6_iv, E6_iv, norm_E6, det_J6_mid = certify_matrix_invertible_neumann(DF_B)

    K_iv = []
    max_krawczyk_ratio = mp.mpf(0)
    for i in range(6):
        cf_i = IV_ZERO
        for k in range(6):
            cf_i = cf_i + C6_iv[i][k] * V0_pt[k + 1]
        lin_i = IV_ZERO
        for j in range(6):
            lin_i = lin_i + E6_iv[i][j] * (box_iv[j] - x0_iv[j])
        ki = x0_iv[i] - cf_i + lin_i
        assert iv_strict_subset(ki, box_iv[i]), f"Krawczyk inclusion failed in coordinate {i}"
        K_iv.append(ki)
        # Rigorous upper bound on |K(B)_i - x0_i| / dist(x0_i, boundary(B_i))
        margin_lo = iv_lo(x0_iv[i].a - box_iv[i].a)
        margin_hi = iv_lo(box_iv[i].b - x0_iv[i].b)
        margin_lb = margin_lo if margin_lo < margin_hi else margin_hi
        assert margin_lb > 0
        ratio_ub = iv_hi(abs(ki - x0_iv[i]) / iv_point_from_mpf(margin_lb))
        if ratio_ub > max_krawczyk_ratio:
            max_krawczyk_ratio = ratio_ub
    assert max_krawczyk_ratio < mp.mpf(1)

    print("\n[Check 4] Krawczyk Contraction Proof (Existence & Uniqueness of x* in int(B)): PASS")
    print(f"  - Strict interior inclusion K(B) subset int(B): PASS (all 6 coordinates)")
    print(f"  - Krawczyk contraction ratio max_i |K(B)_i - x0_i| / margin_i <= {mp.nstr(max_krawczyk_ratio, 10)} < 1")
    print(f"  - Neumann contraction norm ||I_6 - C_6 * DF(B)||_inf <= {mp.nstr(norm_E6, 10)} < 1")
    print(f"  - Midpoint det(DF(x0)) = {mp.nstr(det_J6_mid, 25)} (strictly nonzero on all of B)")

    # 7. Basis 1: Full 7x7 Shifted-Hopf Bautin Unfolding Jacobian J_7(B)
    _, _, norm_E7, det_J7_mid = certify_matrix_invertible_neumann(J7_iv)
    print("\n[Check 5] Basis 1 — Full 7x7 Shifted-Hopf Bautin Jacobian J_7(B): PASS")
    print(f"  - Parameters: (tau, p20, p11, p02, q20, q11, q02)")
    print(f"  - Top row: dL_0/dtau = [{mp.nstr(iv_lo(J7_iv[0][0]), 12)}, {mp.nstr(iv_hi(J7_iv[0][0]), 12)}], dL_0/d(p20..q02) = 0")
    print(f"  - Neumann nonsingularity norm ||I_7 - C_7 * J_7(B)||_inf <= {mp.nstr(norm_E7, 10)} < 1")
    print(f"  - Midpoint det(J_7(x0)) = {mp.nstr(det_J7_mid, 25)} (strictly invertible on all of B)")
    print(f"  - max degree-16 dual identity residual (7 cols): <= {mp.nstr(max_res_j7, 10)}")

    # 8. Basis 2: Full 7x7 Raw Standard-Monomial Jacobian M_raw(B) WITH Full IFT Drift
    aB_std, bB_std = expand_shifted_to_standard(*box_iv, IV_ZERO, IV_ONE, IV_TWO)
    raw_dirs = (
        ("b01", {}, {(0, 1): IV_ONE}),
        ("a20", {(2, 0): IV_ONE}, {}),
        ("a11", {(1, 1): IV_ONE}, {}),
        ("a02", {(0, 2): IV_ONE}, {}),
        ("b20", {}, {(2, 0): IV_ONE}),
        ("b11", {}, {(1, 1): IV_ONE}),
        ("b02", {}, {(0, 2): IV_ONE}),
    )
    Mraw_iv = [[None] * 7 for _ in range(7)]
    max_res_raw = mp.mpf(0)
    drift_summary = []
    for col, (name, da, db) in enumerate(raw_dirs):
        fd_sh, gd_sh, dx, dy = shift_raw_dual_with_ift_drift(fB_sh, gB_sh, aB_std, bB_std, da, db)
        Pd, Qd, Deld, mud = apply_real_jordan_deg23(fd_sh, gd_sh, True)
        Vd, mr, md = hom_solve_and_verify(Pd, Qd, Deld, mud, TARGET_ORDER, True)
        for m in range(TARGET_ORDER + 1):
            assert iv_contains_zero(Vd[m].r - VB_primal[m]), f"Primal mismatch in M_raw col {name}, m={m}"
        if mr > max_res_raw:
            max_res_raw = mr
        if md > max_res_raw:
            max_res_raw = md
        for row in range(7):
            Mraw_iv[row][col] = Vd[row].d
        drift_summary.append((name, iv_mid(dx), iv_mid(dy), iv_mid(Vd[0].d)))

    _, _, norm_Eraw, det_Mraw_mid = certify_matrix_invertible_neumann(Mraw_iv)
    print("\n[Check 6] Basis 2 — Full 7x7 Raw Standard-Monomial Jacobian M_raw(B) w/ IFT Drift: PASS")
    print("  - Raw monomial parameters: (b01, a20, a11, a02, b20, b11, b02)")
    for name, dx_m, dy_m, dv0_m in drift_summary:
        print(f"      {name}: IFT drift (dx, dy) = ({mp.nstr(dx_m, 6)}, {mp.nstr(dy_m, 6)}), dV_0 = {mp.nstr(dv0_m, 16)}")
    print(f"  - Neumann nonsingularity norm ||I_7 - C_raw * M_raw(B)||_inf <= {mp.nstr(norm_Eraw, 10)} < 1")
    print(f"  - Midpoint det(M_raw(x0)) = {mp.nstr(det_Mraw_mid, 25)} (strictly invertible on all of B)")
    print(f"  - max degree-16 dual identity residual (7 cols): <= {mp.nstr(max_res_raw, 10)}")

    print("\nALL CHECKS PASSED: H_K(3) >= 7 and M_K(3) >= 7 rigorously certified.")
    print(json.dumps({"interval": [str(TARGET_ORDER), str(TARGET_ORDER)]}))


if __name__ == "__main__":
    main()
