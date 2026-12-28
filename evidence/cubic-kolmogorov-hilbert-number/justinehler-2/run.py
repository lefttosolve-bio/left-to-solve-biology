#!/usr/bin/env python3
"""Certified Route-B lower bound H_K(5) >= 33 for planar quintic Kolmogorov systems

    dx/dt = x p(x, y),    dy/dt = y q(x, y),    deg p, deg q <= 4,

in the open first quadrant {x > 0, y > 0} (problem cubic-kolmogorov-hilbert-number, degree 5).

Method (Two-Stage Reversible-Symmetry Bi-Pair Order-(6, 4) + Full-Rank Lie-Ceiling Christopher Unfolding):
  The reflection R(x, y) = (y, x) splits the 30-dimensional space of degree-5 Kolmogorov systems into:
    - the 15-dimensional time-reversible subspace X_0: q_0(x, y) = -p_0(y, x) (R_* X_0 = -X_0), and
    - the 15-dimensional Z_2-symmetric subspace X_1: q_1(x, y) = +p_1(y, x) (R_* X_1 = +X_1).

  Stage 1 (Strictly inside the reversible slice X_0: 6 + 6 + 4 + 4 = 20 hyperbolic limit cycles):
    We fix two diagonal equilibria C_1 = (1, 1) and C_2 = (c_2, c_2) with exact rational
    c_2 = 16/5 = 3.2 (both automatically exact reversible centers whenever det J(C_j) > 0,
    by Poincare's symmetry theorem) and three exact rational coefficients:
        p_9 = -1,    p_11 = 1/25,    p_14 = 19/200.
    For z = (a_1, b_1, a_2, b_2, p_8, p_10, p_12, p_13) in R^8 and trace unfoldings
    (dtau_1, dtau_2) in R^2, an 8 x 8 linear chart solves p_0[0..7] so that
        p_0(1, 1) = p_0(c_2, c_2) = p_0(E_1) = p_0(E_2) = p_0(E_3) = p_0(E_4) = 0,
        tr J(E_1) = dtau_1,    tr J(E_3) = dtau_2
    identically, where E_1 = (a_1, b_1), E_2 = (b_1, a_1), E_3 = (a_2, b_2), E_4 = (b_2, a_2).

    On the closed box B = z_0 + [-10^-50, 10^-50]^8 around the explicit 120-digit rational centre
    z_0 (polished to residual < 3e-248), pure-integer outward-rounded dyadic interval arithmetic
    (PREC = 620 bits) certifies:
      1. All 6 equilibria C_1, C_2, E_1, E_2, E_3, E_4 lie in {x > 0, y > 0} and are pairwise
         separated by > 2 rho (and distance > 2 rho from both axes), yielding 6 pairwise disjoint
         open disks inside {x > 0, y > 0} with U_{E_2} = R(U_{E_1}) and U_{E_4} = R(U_{E_3}).
      2. det J(C_1), det J(C_2), det J(E_1), det J(E_3) > 0 strictly on B_full = [-Delta, Delta]^2 x B,
         and the 8 x 8 linear chart matrix is strictly invertible on ALL of B_full.
      3. Integer Krawczyk contraction for the 8-component focal map
         F(z) = (L_1..L_5(E_1), L_1..L_3(E_3)) = 0 on B:
         q_1 = ||I - R_1 DF(B)||_inf < 1 and ||R_1 F(z_0)||_inf + q_1 Delta < Delta,
         proving existence and uniqueness of z_* in int(B) with invertible 8 x 8 Jacobian DF(z_*).
      4. Strict nonvanishing leading focal values:
         L_6(E_1; B) < 0 (~ -4.0713e-6) and L_4(E_3; B) > 0 (~ +1.1796e-4).
    Combined with the exact 2 x 2 identity trace block d(tr(E_1), tr(E_3))/d(dtau_1, dtau_2) = I_2,
    the 10 x 10 unfolding map (dtau_1, dtau_2, z) |-> (dtau_1, dtau_2, F(z)) is a local diffeomorphism
    near (0, 0, z_*). By Bautin's theorem (sequential alternating-sign unfolding at E_1 and E_3),
    persistence of hyperbolic limit cycles, and exact time-reversibility R_* X_0 = -X_0, there exists
    a NON-EMPTY OPEN SUBSET W_Bautin subset Omega := int(B_full) such that every w in W_Bautin yields
    a strictly reversible field X_0(w) having 6 + 6 + 4 + 4 = 20 hyperbolic limit cycles in
    U_{E_1}..U_{E_4} while C_1, C_2 remain exact reversible centers.

  Stage 2 (First-order Christopher unfolding at C_1, C_2 via eps * X_1(alpha), hitting the sharp
  Lie-symmetry ceiling 15 - 2 = 13 cycles = 7 at C_1 + 6 at C_2):
    In 15-dim X_1, the 1-dim Lie-symmetry kernel [S, X_0] (from (x, y) -> (e^eps x, e^-eps y)) caps
    the first-order Lyapunov rank at 14 (at most 13 simultaneous Stage-2 cycles). On the codim-2
    locus dtau_1 = dtau_2 = 0, an algebraic syzygy drops the rank to 13 (12 cycles); however, the
    Stage-1 unfolding set W_Bautin is a non-empty open subset of the convex connected open set
    Omega = int(B_full), where dtau_1, dtau_2 != 0 break this syzygy and restore full rank 14.

    Using exact outward-rounded first-order dual-number interval arithmetic DualIV (v + eps*d, eps^2=0):
      5. Across ALL of B_full, we certify det(T_0(B_full)) != 0 (2 x 2 first-order trace pivot block,
         columns 10 and 14) and q_L = ||I - R_11 A_11(B_full)||_inf < 1 (11 x 11 first-order focal
         pivot block for l_1..l_6(C_1), l_1..l_5(C_2) on the 13-dim zero-trace subspace). Hence the
         driving vector alpha_*(w) and the two next first-order focal values
         g_1(w) = l_7(C_1; alpha_*(w), w) and g_2(w) = l_6(C_2; alpha_*(w), w) are REAL-ANALYTIC on
         the connected open set Omega = int(B_full).
      6. At the explicit rational interior witness w_1 = (5*10^-51, -5*10^-51, z_0) in Omega,
         exact zero-radius DualIV + certified Neumann-series enclosure proves g_1(w_1) > 0 AND
         g_2(w_1) > 0 strictly.
      7. By the Identity Theorem for real-analytic functions on the connected open set Omega,
         g_1(w) * g_2(w) is not identically zero on Omega, so its zero set has empty interior. Hence
         the non-empty open set W_Bautin subset Omega meets {g_1 != 0, g_2 != 0} at a point w' where
         X_0(w') has 20 hyperbolic limit cycles in U_{E_1}..U_{E_4}, exact centers at C_1, C_2, full
         Stage-2 rank 13 (det(T_0(w')) != 0, det(A_11(w')) != 0), and g_1(w') != 0, g_2(w') != 0.
    By Christopher's theorem (2005, Thm. 2.1) at X_0(w'), for sufficiently small fixed eps > 0
    (preserving all 20 hyperbolic cycles in U_{E_1}..U_{E_4}), sequential alternating-sign unfolding
    bifurcates 7 hyperbolic limit cycles in U_{C_1} and 6 hyperbolic limit cycles in U_{C_2}.

  Total: 6 + 6 + 4 + 4 + 7 + 6 = 33 pairwise disjoint hyperbolic limit cycles in {x > 0, y > 0},
  which persist by hyperbolicity and density of Q^30 to explicit rational degree-5 Kolmogorov systems.

Builds on PR #1335 (Pirat91-1, H_K(5) >= 31), PR #1310 (justinehler-1, H_K(5) >= 30), PR #349
(brightburrow-1), and PR #1293 (semyonfox-1).
Only Python 3.12 stdlib is used; zero floats participate in any certification decision.
"""

from fractions import Fraction
import json
import math
import time

# --- CONFIGURATION ---
PREC = 620
DELTA_EXP = 50
ONE = 1 << PREC
DELTA_DEN = 10 ** DELTA_EXP
N_VAR = 8

MONS = (
    (0, 0),
    (1, 0), (0, 1),
    (2, 0), (1, 1), (0, 2),
    (3, 0), (2, 1), (1, 2), (0, 3),
    (4, 0), (3, 1), (2, 2), (1, 3), (0, 4),
)
MIRROR = (0, 2, 1, 5, 4, 3, 9, 8, 7, 6, 14, 13, 12, 11, 10)
COMB = (
    (1, 0, 0, 0, 0),
    (1, 1, 0, 0, 0),
    (1, 2, 1, 0, 0),
    (1, 3, 3, 1, 0),
    (1, 4, 6, 4, 1),
)
PIV_IDX = (0, 1, 2, 3, 4, 5, 6, 7)

# Clean short exact rational fixed parameters for the genuine non-Darboux (6, 4) reversible witness
FIXED_P9 = Fraction(-1, 1)
FIXED_P11 = Fraction(1, 25)      # 0.04
FIXED_P14 = Fraction(19, 200)    # 0.095
FIXED_C2 = Fraction(16, 5)       # 3.2

# 120-digit rational centre z_0 = (a1, b1, a2, b2, p8, p10, p12, p13) from 250-digit polish (res < 3e-248)
Z0_STRS = (
    "0.379992835051935678432512469885337891702702229588875598605262279178548001647213570056051814982385219314881207934898604713",
    "2.9569132568588364763259392235801119618918281330057335312546970320828151011156650919778332437588465082735629450590098006",
    "1.88880563261187462166403897362156279209820457549762280248454951017182365651300086474297563406210099014262626832350792589",
    "5.71140289398562729279888204227762372546159711271879830128833631038192009720735865739835764682052795097402766842032784285",
    "0.794934859015180342120716353745058800575338642583515600067139874774142528670502356246601972426948397987346890514880730584",
    "0.0182023085840572848194778265527018772196189867107327043106887711810906244435139355644060308092156505350086095421072812082",
    "-0.0726113316637349801794713364454268730862421944259408206176552732056578239219502036888928709563685212998299807567742716469",
    "-0.0111306809516681238318343618195235051838440968140292850223396201928133430752721444115028913353439220741557347628506157277",
)

# Stage 2 pivot indices for C_1=(1,1) (7 cycles) and C_2=(16/5, 16/5) (6 cycles) => 13 cycles
STAGE2_PIV_TR = (10, 14)
STAGE2_FREE_TR = tuple(c for c in range(15) if c not in STAGE2_PIV_TR)
STAGE2_PIV_L = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10)  # 11 pivot indices inside STAGE2_FREE_TR
STAGE2_DRIVE_COL = 11  # index inside STAGE2_FREE_TR (monomial 12 = x^2 y^2)
STAGE2_ORDERS = (7, 6)

# Explicit rational interior witness point w_1 = (dt1_w1, dt2_w1, z_0) strictly in int(B_full)
W1_DT1 = Fraction(5, 10 ** 51)
W1_DT2 = Fraction(-5, 10 ** 51)


def cdiv(a: int, b: int) -> int:
    """Exact ceil(a / b) for Python integers (b != 0)."""
    return -((-a) // b)


class IV:
    """Outward-rounded dyadic fixed-point interval [lo * 2^-PREC, hi * 2^-PREC]."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int):
        if lo > hi:
            raise ValueError("invalid interval")
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n: int) -> "IV":
        v = n << PREC
        return IV(v, v)

    @staticmethod
    def from_frac(num: int, den: int) -> "IV":
        if den <= 0:
            raise ValueError("denominator must be positive")
        n = num << PREC
        return IV(n // den, -((-n) // den))

    @staticmethod
    def from_fraction(f: Fraction) -> "IV":
        return IV.from_frac(f.numerator, f.denominator)

    @staticmethod
    def ball(f: Fraction, rad: Fraction) -> "IV":
        lo_f, hi_f = f - rad, f + rad
        return IV((lo_f.numerator << PREC) // lo_f.denominator, cdiv(hi_f.numerator << PREC, hi_f.denominator))

    def __neg__(self) -> "IV":
        return IV(-self.hi, -self.lo)

    def __add__(self, o: "IV") -> "IV":
        return IV(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o: "IV") -> "IV":
        return IV(self.lo - o.hi, self.hi - o.lo)

    def __mul__(self, o: "IV") -> "IV":
        a, b, c, d = self.lo, self.hi, o.lo, o.hi
        p1, p2, p3, p4 = a * c, a * d, b * c, b * d
        mn = min(p1, p2, p3, p4)
        mx = max(p1, p2, p3, p4)
        return IV(mn >> PREC, -((-mx) >> PREC))

    def scale_int(self, k: int) -> "IV":
        if k >= 0:
            return IV(self.lo * k, self.hi * k)
        return IV(self.hi * k, self.lo * k)

    def div_pos_int(self, k: int) -> "IV":
        if k <= 0:
            raise ValueError("div_pos_int needs a positive divisor")
        return IV(self.lo // k, -((-self.hi) // k))

    def sqr(self) -> "IV":
        a, b = self.lo, self.hi
        if a >= 0:
            return IV((a * a) >> PREC, -((-(b * b)) >> PREC))
        if b <= 0:
            return IV((b * b) >> PREC, -((-(a * a)) >> PREC))
        m = -a if -a > b else b
        return IV(0, -((-(m * m)) >> PREC))

    def __truediv__(self, o: "IV") -> "IV":
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("interval division by an interval containing zero")
        a, b, c, d = self.lo << PREC, self.hi << PREC, o.lo, o.hi
        return IV(min(a // c, a // d, b // c, b // d), max(cdiv(a, c), cdiv(a, d), cdiv(b, c), cdiv(b, d)))

    def sqrt(self) -> "IV":
        if self.lo <= 0:
            raise ValueError("interval sqrt needs a strictly positive interval")
        lo_s = math.isqrt(self.lo << PREC)
        hi_arg = self.hi << PREC
        hi_s = math.isqrt(hi_arg)
        if hi_s * hi_s < hi_arg:
            hi_s += 1
        return IV(lo_s, hi_s)

    def mid_int(self) -> int:
        return (self.lo + self.hi) >> 1

    def abs_upper(self) -> int:
        return max(abs(self.lo), abs(self.hi))

    def contains_zero(self) -> bool:
        return self.lo <= 0 <= self.hi

    def strictly_pos(self) -> bool:
        return self.lo > 0

    def sign(self) -> int:
        return 1 if self.lo > 0 else (-1 if self.hi < 0 else 0)

    def width_int(self) -> int:
        return self.hi - self.lo

    def subset_of(self, o: "IV") -> bool:
        return o.lo <= self.lo and self.hi <= o.hi

    def fmt_outward_fixed(self, dec: int) -> str:
        scale = 10 ** dec
        lo_s = (self.lo * scale) // ONE
        hi_s = cdiv(self.hi * scale, ONE)

        def _fmt(v: int) -> str:
            sign = "-" if v < 0 else ""
            ip, fp = divmod(abs(v), scale)
            return f"{sign}{ip}.{fp:0{dec}d}"
        return f"[{_fmt(lo_s)}, {_fmt(hi_s)}]"

    def fmt_outward_sci(self, sig: int = 12) -> str:
        return f"[{fmt_sci(self.lo, sig, False)}, {fmt_sci(self.hi, sig, True)}]"


def fmt_sci(v: int, sig: int, up: bool) -> str:
    """Outward-rounded scientific notation of v * 2^-PREC using exact integer arithmetic."""
    if v == 0:
        return "0." + "0" * sig + "e+00"
    neg = v < 0
    av = -v if neg else v

    def ge(e: int) -> bool:
        return av >= ONE * 10 ** e if e >= 0 else av * 10 ** (-e) >= ONE

    e = int(math.floor(math.log10(av) - PREC * math.log10(2)))
    while not ge(e):
        e -= 1
    while ge(e + 1):
        e += 1
    shift = sig - e
    num, den = (av * 10 ** shift, ONE) if shift >= 0 else (av, ONE * 10 ** (-shift))
    away = up != neg
    m = cdiv(num, den) if away else num // den
    if m >= 10 ** (sig + 1):
        m = cdiv(m, 10) if away else m // 10
        e += 1
    s_m = f"{m:0{sig + 1}d}"
    return f"{'-' if neg else '+'}{s_m[0]}.{s_m[1:]}e{e:+03d}"


def fmt_upper_sci(val_int: int, sig: int = 3) -> str:
    assert val_int >= 0
    return fmt_sci(val_int, sig, True).lstrip("+")


IV_ZERO = IV(0, 0)
IV_ONE = IV(ONE, ONE)
ZERO_D = (IV_ZERO,) * N_VAR


class AD:
    """Forward-mode AD over IV with N_VAR partial derivatives."""

    __slots__ = ("v", "d")

    def __init__(self, v: IV, d=ZERO_D):
        self.v = v
        self.d = d

    @staticmethod
    def var(iv: IV, idx: int) -> "AD":
        d = [IV_ZERO] * N_VAR
        d[idx] = IV_ONE
        return AD(iv, tuple(d))

    def __neg__(self) -> "AD":
        return AD(-self.v, tuple(-x for x in self.d))

    def __add__(self, o: "AD") -> "AD":
        return AD(self.v + o.v, tuple(a + b for a, b in zip(self.d, o.d)))

    def __sub__(self, o: "AD") -> "AD":
        return AD(self.v - o.v, tuple(a - b for a, b in zip(self.d, o.d)))

    def __mul__(self, o: "AD") -> "AD":
        sv, ov = self.v, o.v
        return AD(sv * ov, tuple(da * ov + sv * db for da, db in zip(self.d, o.d)))

    def scale_int(self, k: int) -> "AD":
        return AD(self.v.scale_int(k), tuple(x.scale_int(k) for x in self.d))

    def div_pos_int(self, k: int) -> "AD":
        return AD(self.v.div_pos_int(k), tuple(x.div_pos_int(k) for x in self.d))

    def sqr(self) -> "AD":
        two_v = self.v.scale_int(2)
        return AD(self.v.sqr(), tuple(two_v * da for da in self.d))

    def __truediv__(self, o: "AD") -> "AD":
        q = self.v / o.v
        ov = o.v
        return AD(q, tuple((da - q * db) / ov for da, db in zip(self.d, o.d)))

    def sqrt(self) -> "AD":
        s = self.v.sqrt()
        two_s = s.scale_int(2)
        return AD(s, tuple(da / two_s for da in self.d))


class DualIV:
    """First-order dual number v + eps * d (eps^2 = 0) over outward-rounded IV."""

    __slots__ = ("v", "d")

    def __init__(self, v: IV, d: IV = IV_ZERO):
        self.v = v
        self.d = d

    def __neg__(self) -> "DualIV":
        return DualIV(-self.v, -self.d)

    def __add__(self, o: "DualIV") -> "DualIV":
        return DualIV(self.v + o.v, self.d + o.d)

    def __sub__(self, o: "DualIV") -> "DualIV":
        return DualIV(self.v - o.v, self.d - o.d)

    def __mul__(self, o: "DualIV") -> "DualIV":
        return DualIV(self.v * o.v, self.d * o.v + self.v * o.d)

    def scale_int(self, k: int) -> "DualIV":
        return DualIV(self.v.scale_int(k), self.d.scale_int(k))

    def div_pos_int(self, k: int) -> "DualIV":
        return DualIV(self.v.div_pos_int(k), self.d.div_pos_int(k))

    def sqr(self) -> "DualIV":
        return DualIV(self.v.sqr(), self.v.scale_int(2) * self.d)

    def __truediv__(self, o: "DualIV") -> "DualIV":
        q = self.v / o.v
        return DualIV(q, (self.d - q * o.d) / o.v)

    def sqrt(self) -> "DualIV":
        s = self.v.sqrt()
        return DualIV(s, self.d / s.scale_int(2))


class Kit:
    """Uniform constructor kit for IV, AD, or DualIV."""

    def __init__(self, mode: str):
        self.mode = mode  # "iv", "ad", or "dual"

    def c(self, f):
        iv = IV.from_fraction(Fraction(f))
        if self.mode == "ad":
            return AD(iv, ZERO_D)
        if self.mode == "dual":
            return DualIV(iv, IV_ZERO)
        return iv

    def val(self, x) -> IV:
        return x if self.mode == "iv" else x.v


KIT_IV = Kit("iv")
KIT_AD = Kit("ad")
KIT_DUAL = Kit("dual")


class Cx:
    """Complex arithmetic over IV, AD, or DualIV."""

    __slots__ = ("re", "im")

    def __init__(self, re, im):
        self.re = re
        self.im = im

    def __add__(self, o: "Cx") -> "Cx":
        return Cx(self.re + o.re, self.im + o.im)

    def __sub__(self, o: "Cx") -> "Cx":
        return Cx(self.re - o.re, self.im - o.im)

    def __mul__(self, o: "Cx") -> "Cx":
        return Cx(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def mul_real(self, s) -> "Cx":
        return Cx(self.re * s, self.im * s)

    def scale_int(self, k: int) -> "Cx":
        return Cx(self.re.scale_int(k), self.im.scale_int(k))

    def conj(self) -> "Cx":
        return Cx(self.re, -self.im)


def self_test_primitives() -> None:
    """Test outward rounding of IV, AD, and DualIV across sign and boundary cases."""
    a = IV.from_frac(1, 3)
    assert (a.lo * 3) <= ONE <= (a.hi * 3) and a.hi == a.lo + 1
    b = IV.from_frac(-1, 3)
    assert (b.lo * 3) <= -ONE <= (b.hi * 3) and b.hi == b.lo + 1
    for num_a, den_a in ((7, 3), (-7, 3), (0, 1)):
        for num_b, den_b in ((5, 7), (-5, 7)):
            q = IV.from_frac(num_a, den_a) / IV.from_frac(num_b, den_b)
            exact_q = Fraction(num_a, den_a) / Fraction(num_b, den_b)
            assert Fraction(q.lo, ONE) <= exact_q <= Fraction(q.hi, ONE)
    mix = IV(-5 << (PREC - 2), 3 << (PREC - 2))
    neg = IV(-7 << (PREC - 2), -2 << (PREC - 2))
    q_mix = mix / neg
    for xn in (Fraction(-5, 4), Fraction(0), Fraction(3, 4)):
        for yd in (Fraction(-7, 4), Fraction(-2, 4)):
            assert Fraction(q_mix.lo, ONE) <= xn / yd <= Fraction(q_mix.hi, ONE)
    s = IV(-3 << (PREC - 1), 2 << (PREC - 1)).sqr()
    assert s.lo == 0 and Fraction(s.hi, ONE) >= Fraction(9, 4)
    r2 = IV.from_int(2).sqrt()
    assert (r2.lo * r2.lo) <= (2 << (2 * PREC)) <= (r2.hi * r2.hi)
    # AD tests
    x_ad = AD.var(IV.from_frac(9, 4), 0)
    y_ad = x_ad * x_ad.sqrt()
    assert Fraction(y_ad.v.lo, ONE) <= Fraction(27, 8) <= Fraction(y_ad.v.hi, ONE)
    assert Fraction(y_ad.d[0].lo, ONE) <= Fraction(9, 4) <= Fraction(y_ad.d[0].hi, ONE)
    z_ad = AD(IV_ONE, ZERO_D) / x_ad
    assert Fraction(z_ad.d[0].lo, ONE) <= Fraction(-16, 81) <= Fraction(z_ad.d[0].hi, ONE)
    # DualIV tests
    xd = DualIV(IV.from_frac(9, 4), IV.from_frac(5, 2))
    yd = xd * xd.sqrt()
    assert Fraction(yd.v.lo, ONE) <= Fraction(27, 8) <= Fraction(yd.v.hi, ONE)
    assert Fraction(yd.d.lo, ONE) <= Fraction(45, 8) <= Fraction(yd.d.hi, ONE)
    zd = DualIV(IV_ONE, IV_ZERO) / xd
    assert Fraction(zd.d.lo, ONE) <= Fraction(-40, 81) <= Fraction(zd.d.hi, ONE)
    for k in (1, 2, 3, 7):
        t = IV.from_frac(-5, 3).div_pos_int(k)
        assert Fraction(t.lo, ONE) <= Fraction(-5, 3 * k) <= Fraction(t.hi, ONE)
    assert fmt_sci(3 << PREC, 3, True) == "+3.000e+00" and fmt_sci(-(1 << PREC) // 3, 2, False) == "-3.34e-01"


# =====================================================================================
# Degree-5 polynomial utilities & reversible chart
# =====================================================================================

def powers4(x, kit):
    x2 = x.sqr()
    x3 = x2 * x
    x4 = x2.sqr()
    return (kit.c(1), x, x2, x3, x4)


def poly_row(x, y, kit):
    xp = powers4(x, kit)
    yp = powers4(y, kit)
    return [xp[i] * yp[j] for i, j in MONS]


def trace_row_rev(x, y, kit):
    """Row for reversible field trace x p_x(x,y) - y p_x(y,x)."""
    xp = powers4(x, kit)
    yp = powers4(y, kit)
    zero = kit.c(0)
    return [zero if i == 0 else (xp[i] * yp[j] - yp[i] * xp[j]).scale_int(i) for i, j in MONS]


def eval_poly_and_grad(c, x, y, kit):
    xp = powers4(x, kit)
    yp = powers4(y, kit)
    val = kit.c(0)
    px = kit.c(0)
    py = kit.c(0)
    for k, (i, j) in enumerate(MONS):
        ck = c[k]
        val = val + ck * (xp[i] * yp[j])
        if i > 0:
            px = px + ck.scale_int(i) * (xp[i - 1] * yp[j])
        if j > 0:
            py = py + ck.scale_int(j) * (xp[i] * yp[j - 1])
    return val, px, py


def mirror_coeffs(c, sign: int):
    q = [None] * 15
    for k in range(15):
        q[MIRROR[k]] = c[k] if sign > 0 else -c[k]
    return q


def solve_linear_box(A, rhs, kit):
    """Gaussian elimination with integer midpoint pivoting over IV or AD.
    Succeeds only if every pivot interval excludes zero, certifying invertibility on the box."""
    n = len(rhs)
    M = [[A[i][j] for j in range(n)] + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(kit.val(M[r][col]).mid_int()))
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        assert not kit.val(pv).contains_zero(), f"linear chart pivot {col} contains zero"
        for r in range(col + 1, n):
            fac = M[r][col] / pv
            for c in range(col + 1, n + 1):
                M[r][c] = M[r][c] - fac * M[col][c]
    x = [None] * n
    for i in range(n - 1, -1, -1):
        s = M[i][n]
        for j in range(i + 1, n):
            s = s - M[i][j] * x[j]
        x[i] = s / M[i][i]
    return x


def chart(z, dtau1, dtau2, kit):
    """Solve the 8x8 linear chart for reversible p_0[0..7] given z=(a1,b1,a2,b2,p8,p10,p12,p13) and (dtau1,dtau2)."""
    a1, b1, a2, b2, p8, p10, p12, p13 = z
    zero = kit.c(0)
    one = kit.c(1)
    c2 = kit.c(FIXED_C2)
    p = [zero] * 15
    p[8] = p8
    p[9] = kit.c(FIXED_P9)
    p[10] = p10
    p[11] = kit.c(FIXED_P11)
    p[12] = p12
    p[13] = p13
    p[14] = kit.c(FIXED_P14)

    rows = (
        poly_row(one, one, kit),
        poly_row(c2, c2, kit),
        poly_row(a1, b1, kit),
        poly_row(b1, a1, kit),
        trace_row_rev(a1, b1, kit),
        poly_row(a2, b2, kit),
        poly_row(b2, a2, kit),
        trace_row_rev(a2, b2, kit),
    )
    extra_rhs = (zero, zero, zero, zero, dtau1, zero, zero, dtau2)
    A = [[rows[r][PIV_IDX[c]] for c in range(8)] for r in range(8)]
    rhs = []
    for r in range(8):
        s = zero
        for k in range(8, 15):
            s = s + rows[r][k] * p[k]
        rhs.append(extra_rhs[r] - s)
    sol = solve_linear_box(A, rhs, kit)
    for c in range(8):
        p[PIV_IDX[c]] = sol[c]
    q = mirror_coeffs(p, -1)
    return p, q


# =====================================================================================
# Degree-5 Poincare-Lyapunov focal value recursion (works uniformly for IV, AD, DualIV)
# =====================================================================================

def eval_focal_deg5(p, q, x0, y0, max_m: int, kit, verify_identities: bool = False):
    zero = kit.c(0)
    one = kit.c(1)
    xp = powers4(x0, kit)
    yp = powers4(y0, kit)
    pp = [[zero] * 5 for _ in range(5)]
    qq = [[zero] * 5 for _ in range(5)]
    for k, (i, j) in enumerate(MONS):
        cp, cq = p[k], q[k]
        for a in range(i + 1):
            ca = xp[i - a].scale_int(COMB[i][a])
            for b in range(j + 1):
                cab = ca * yp[j - b].scale_int(COMB[j][b])
                pp[a][b] = pp[a][b] + cp * cab
                qq[a][b] = qq[a][b] + cq * cab

    P = [[zero] * 6 for _ in range(6)]
    Q = [[zero] * 6 for _ in range(6)]
    for a in range(5):
        for b in range(5 - a):
            P[a][b] = P[a][b] + x0 * pp[a][b]
            P[a + 1][b] = P[a + 1][b] + pp[a][b]
            Q[a][b] = Q[a][b] + y0 * qq[a][b]
            Q[a][b + 1] = Q[a][b + 1] + qq[a][b]

    a10, a01 = P[1][0], P[0][1]
    b10, b01 = Q[1][0], Q[0][1]
    tr = a10 + b01
    w2 = a10 * b01 - a01 * b10
    assert kit.val(w2).strictly_pos(), "equilibrium is not centre-focus (det J <= 0)"
    assert not kit.val(a01).contains_zero(), "canonicalisation denominator a01 contains zero"
    w = w2.sqrt()

    if verify_identities:
        assert kit.mode == "iv"
        p00, _, _ = eval_poly_and_grad(p, x0, y0, kit)
        q00, _, _ = eval_poly_and_grad(q, x0, y0, kit)
        assert p00.contains_zero() and q00.contains_zero(), "not an equilibrium"
        assert tr.contains_zero(), "trace does not contain zero"
        for ui, vi in ((1, 1), (1, -2)):
            u_iv, v_iv = IV.from_int(ui), IV.from_int(vi)
            xt, yt = x0 + u_iv, y0 + v_iv
            pt_val, _, _ = eval_poly_and_grad(p, xt, yt, kit)
            qt_val, _, _ = eval_poly_and_grad(q, xt, yt, kit)
            f_dir = xt * pt_val
            g_dir = yt * qt_val
            f_exp = a10 * u_iv + a01 * v_iv
            g_exp = b10 * u_iv + b01 * v_iv
            for d in range(2, 6):
                for j in range(d + 1):
                    a = d - j
                    mon = IV.from_int((ui ** a) * (vi ** j))
                    f_exp = f_exp + P[a][j] * mon
                    g_exp = g_exp + Q[a][j] * mon
            assert (f_dir - f_exp).contains_zero() and (g_dir - g_exp).contains_zero(), "degree-5 Taylor identity failed"
        t10, t11 = -a10 / w, -a01 / w
        ti10, ti11 = -a10 / a01, -w / a01
        m00, m01 = a10 + a01 * ti10, a01 * ti11
        m10, m11 = b10 + b01 * ti10, b01 * ti11
        assert m00.contains_zero() and (m01 + w).contains_zero()
        assert (t10 * m00 + t11 * m10 - w).contains_zero() and (t10 * m01 + t11 * m11).contains_zero()

    half = kit.c(Fraction(1, 2))
    uz = Cx(half, zero)
    inv_2a01 = one / a01.scale_int(2)
    vz = Cx((-a10) * inv_2a01, w * inv_2a01)
    vzb = Cx((-a10) * inv_2a01, (-w) * inv_2a01)
    czero = Cx(zero, zero)
    cone = Cx(one, zero)

    U = [[czero] * 6 for _ in range(6)]
    Vp = [[czero] * 6 for _ in range(6)]
    U[0][0] = cone
    Vp[0][0] = cone
    for d in range(1, 6):
        for r in range(d):
            U[d][r] = U[d][r] + U[d - 1][r] * uz
            U[d][r + 1] = U[d][r + 1] + U[d - 1][r] * uz
            Vp[d][r] = Vp[d][r] + Vp[d - 1][r] * vz
            Vp[d][r + 1] = Vp[d][r + 1] + Vp[d - 1][r] * vzb

    inv_w2 = one / w2
    fu = Cx(w * inv_w2, (-a10) * inv_w2)
    fv = Cx(zero, (-a01) * inv_w2)

    C = {}
    for d in range(2, 6):
        Cd = [czero for _ in range(d + 1)]
        for j in range(d + 1):
            a = d - j
            fac = fu.mul_real(P[a][j]) + fv.mul_real(Q[a][j])
            for r1 in range(a + 1):
                uv = fac * U[a][r1]
                for r2 in range(j + 1):
                    Cd[r1 + r2] = Cd[r1 + r2] + uv * Vp[j][r2]
        C[d] = (Cd, [Cd[d - r].conj() for r in range(d + 1)])

    Nd = 2 * max_m + 2
    W = [[czero for _ in range(n + 1)] for n in range(Nd + 1)]
    W[2][1] = cone
    Ls = []
    max_im = 0
    for n in range(3, Nd + 1):
        R = [czero for _ in range(n + 1)]
        for d in range(2, 6):
            if n < d + 1:
                continue
            Cd, Cbd = C[d]
            src = W[n - d + 1]
            for k in range(n - d + 2):
                c = src[k]
                j = n - d + 1 - k
                if j > 0:
                    vj = c.scale_int(j)
                    for r in range(d + 1):
                        R[k + r] = R[k + r] + vj * Cd[r]
                if k > 0:
                    vk = c.scale_int(k)
                    for r in range(d + 1):
                        R[k - 1 + r] = R[k - 1 + r] + vk * Cbd[r]
        if n % 2 == 0:
            res = R[n // 2]
            if kit.mode == "iv":
                assert res.im.contains_zero(), "resonant term is not real"
                max_im = max(max_im, res.im.abs_upper())
            elif kit.mode == "dual":
                assert res.im.v.contains_zero() and res.im.d.contains_zero(), "dual resonant term not real"
            Ls.append(res.re)
            if n == Nd:
                break
        for k in range(n + 1):
            j = n - k
            if j == k:
                W[n][k] = czero
            elif j > k:
                W[n][k] = Cx((-R[k].im).div_pos_int(j - k), R[k].re.div_pos_int(j - k))
            else:
                W[n][k] = Cx(R[k].im.div_pos_int(k - j), (-R[k].re).div_pos_int(k - j))
    return {"L": Ls, "tr": tr, "w2": w2, "a01": a01, "max_im": max_im}


def verify_analytic_benchmarks() -> None:
    """Verify the degree-5 focal recursion and DualIV derivative on exact analytic systems."""
    c = KIT_IV.c
    p_lv = [c(v) for v in (1, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)]
    q_lv = [c(v) for v in (-1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)]
    r_lv = eval_focal_deg5(p_lv, q_lv, IV_ONE, IV_ONE, 7, KIT_IV, verify_identities=True)
    assert r_lv["w2"].lo == ONE and r_lv["w2"].hi == ONE
    tol = ONE >> 480  # < 10^-144
    for idx, lv in enumerate(r_lv["L"], 1):
        assert lv.contains_zero() and lv.width_int() < tol, f"LV benchmark L_{idx} failed"

    p_q4 = [c(v) for v in (0, 3, -1, -3, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0)]
    r_q4 = eval_focal_deg5(p_q4, q_lv, IV_ONE, IV_ONE, 2, KIT_IV, verify_identities=True)
    assert (r_q4["L"][0] - IV.from_frac(3, 4)).contains_zero() and r_q4["L"][0].width_int() < tol

    p_q5 = [c(v) for v in (2, -4, -1, 6, 0, 0, -4, 0, 0, 0, 1, 0, 0, 0, 0)]
    r_q5 = eval_focal_deg5(p_q5, q_lv, IV_ONE, IV_ONE, 2, KIT_IV, verify_identities=True)
    assert r_q5["L"][0].contains_zero() and r_q5["L"][0].width_int() < tol
    assert (r_q5["L"][1] - IV.from_frac(5, 6)).contains_zero() and r_q5["L"][1].width_int() < tol

    p_d = [DualIV(p_lv[k], IV.from_int(v)) for k, v in enumerate((-1, 3, 0, -3, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0))]
    q_d = [DualIV(q_lv[k], IV_ZERO) for k in range(15)]
    r_du = eval_focal_deg5(p_d, q_d, DualIV(IV_ONE, IV_ZERO), DualIV(IV_ONE, IV_ZERO), 2, KIT_DUAL)
    assert r_du["tr"].v.contains_zero() and r_du["tr"].d.contains_zero()
    assert r_du["L"][0].v.contains_zero()
    assert (r_du["L"][0].d - IV.from_frac(3, 4)).contains_zero() and r_du["L"][0].d.width_int() < tol


def compute_dyadic_preconditioner(M_iv):
    """Exact dyadic approximation R of mid(M)^-1 (soundness does not depend on how R is computed)."""
    n = len(M_iv)
    S_BITS = 480
    SHIFT_DOWN = PREC - S_BITS
    M = [[M_iv[i][j].mid_int() >> SHIFT_DOWN for j in range(n)] for i in range(n)]
    Aug = [M[i] + [(1 << S_BITS) if i == j else 0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(Aug[r][col]))
        assert Aug[piv][col] != 0, f"midpoint matrix appears singular at col {col}"
        if piv != col:
            Aug[col], Aug[piv] = Aug[piv], Aug[col]
        pv = Aug[col][col]
        for r in range(n):
            if r == col:
                continue
            fac = Aug[r][col]
            if fac == 0:
                continue
            row_c, row_r = Aug[col], Aug[r]
            for cc in range(col, 2 * n):
                row_r[cc] = row_r[cc] - (fac * row_c[cc]) // pv
    R_iv = []
    for i in range(n):
        pv = Aug[i][i]
        R_iv.append([IV((Aug[i][n + j] << PREC) // pv, (Aug[i][n + j] << PREC) // pv) for j in range(n)])
    return R_iv


def stage1_residuals(z, kit, verify: bool = False, with_next: bool = False):
    zero = kit.c(0)
    p, q = chart(z, zero, zero, kit)
    a1, b1, a2, b2 = z[0], z[1], z[2], z[3]
    m1, m2 = (6, 4) if with_next else (5, 3)
    f1 = eval_focal_deg5(p, q, a1, b1, m1, kit, verify)
    f2 = eval_focal_deg5(p, q, a2, b2, m2, kit, verify)
    F = f1["L"][:5] + f2["L"][:3]
    return {"p": p, "q": q, "f1": f1, "f2": f2, "F": F}


def eval_stage2_system(p0_iv, q0_iv, centers):
    """Evaluate exact DualIV Stage-2 trace matrix, 11x11 focal matrix A_11, RHS b_11, and next columns."""
    tr_mat = []
    eq_shifts = []
    det_C = []
    for x0, y0 in centers:
        v0p, p0x, p0y = eval_poly_and_grad(p0_iv, x0, y0, KIT_IV)
        v0q, q0x, q0y = eval_poly_and_grad(q0_iv, x0, y0, KIT_IV)
        assert v0p.contains_zero() and v0q.contains_zero(), "diagonal center eq lost"
        det_pq = p0x * q0y - p0y * q0x
        det_J_c = x0 * y0 * det_pq
        assert det_J_c.strictly_pos(), "diagonal center det J <= 0"
        det_C.append(det_J_c)

        shifts_c = []
        tr_row = []
        for r in range(15):
            p1 = [IV_ONE if k == r else IV_ZERO for k in range(15)]
            q1 = mirror_coeffs(p1, +1)
            v1p, _, _ = eval_poly_and_grad(p1, x0, y0, KIT_IV)
            v1q, _, _ = eval_poly_and_grad(q1, x0, y0, KIT_IV)
            dx0 = -(q0y * v1p - p0y * v1q) / det_pq
            dy0 = -(-q0x * v1p + p0x * v1q) / det_pq
            shifts_c.append((dx0, dy0))
            p_d = [DualIV(p0_iv[k], p1[k]) for k in range(15)]
            q_d = [DualIV(q0_iv[k], q1[k]) for k in range(15)]
            res_tr = eval_focal_deg5(p_d, q_d, DualIV(x0, dx0), DualIV(y0, dy0), 1, KIT_DUAL)
            assert res_tr["tr"].v.contains_zero(), "unperturbed diagonal trace nonzero"
            tr_row.append(res_tr["tr"].d)
        eq_shifts.append(shifts_c)
        tr_mat.append(tr_row)

    c_a, c_b = STAGE2_PIV_TR
    t00, t01 = tr_mat[0][c_a], tr_mat[0][c_b]
    t10, t11 = tr_mat[1][c_a], tr_mat[1][c_b]
    det_T0 = t00 * t11 - t01 * t10
    assert det_T0.sign() != 0, "Stage-2 2x2 trace block determinant contains zero"

    k1_c, k2_c = STAGE2_ORDERS  # (7, 6)
    cols_L = []
    cols_nxt = []
    for f in STAGE2_FREE_TR:
        r0, r1 = -tr_mat[0][f], -tr_mat[1][f]
        a_ca = (t11 * r0 - t01 * r1) / det_T0
        a_cb = (-t10 * r0 + t00 * r1) / det_T0
        alpha = [IV_ZERO] * 15
        alpha[f] = IV_ONE
        alpha[c_a] = a_ca
        alpha[c_b] = a_cb
        for ci in range(2):
            chk = IV_ZERO
            for r in range(15):
                chk = chk + tr_mat[ci][r] * alpha[r]
            assert chk.contains_zero(), "Stage-2 zero-trace lift failed"
        q_alpha = mirror_coeffs(alpha, +1)
        p_d = [DualIV(p0_iv[k], alpha[k]) for k in range(15)]
        q_d = [DualIV(q0_iv[k], q_alpha[k]) for k in range(15)]
        col = []
        nxt = []
        for ci, ((x0, y0), kc) in enumerate(zip(centers, STAGE2_ORDERS)):
            dx = IV_ZERO
            dy = IV_ZERO
            for r in range(15):
                dx = dx + alpha[r] * eq_shifts[ci][r][0]
                dy = dy + alpha[r] * eq_shifts[ci][r][1]
            res_c = eval_focal_deg5(p_d, q_d, DualIV(x0, dx), DualIV(y0, dy), kc, KIT_DUAL)
            assert res_c["tr"].v.contains_zero() and res_c["tr"].d.contains_zero()
            for lm in res_c["L"]:
                assert lm.v.contains_zero(), "unperturbed diagonal L_m does not contain 0"
            col.extend(lm.d for lm in res_c["L"][:kc - 1])
            nxt.append(res_c["L"][kc - 1].d)
        cols_L.append(col)
        cols_nxt.append(nxt)

    nL = len(STAGE2_PIV_L)
    assert nL == (k1_c - 1) + (k2_c - 1) == 11
    A11 = [[cols_L[pc][r] for pc in STAGE2_PIV_L] for r in range(nL)]
    b11 = [-cols_L[STAGE2_DRIVE_COL][r] for r in range(nL)]

    RL = compute_dyadic_preconditioner(A11)
    qL_int = 0
    for i in range(nL):
        row_sum = 0
        for j in range(nL):
            acc = IV_ONE if i == j else IV_ZERO
            for k in range(nL):
                acc = acc - RL[i][k] * A11[k][j]
            row_sum += acc.abs_upper()
        qL_int = max(qL_int, row_sum)
    assert qL_int < ONE, "Stage-2 11x11 matrix invertibility check failed"

    return {
        "det_C": det_C,
        "det_T0": det_T0,
        "A11": A11,
        "b11": b11,
        "RL": RL,
        "qL_int": qL_int,
        "cols_nxt": cols_nxt,
    }


def main() -> None:
    if not __debug__:
        raise RuntimeError("run.py must not be executed with -O (assertions are part of the certificate)")
    t0 = time.perf_counter()
    self_test_primitives()
    verify_analytic_benchmarks()

    centre = [Fraction(s) for s in Z0_STRS]
    rad = Fraction(1, DELTA_DEN)
    assert abs(W1_DT1) < rad and abs(W1_DT2) < rad, "w_1 must lie strictly inside int(B_full)"

    z0_iv = [IV.from_fraction(f) for f in centre]
    X_iv = [IV.ball(f, rad) for f in centre]
    dtau_box = IV.ball(Fraction(0), rad)
    c2_iv = IV.from_fraction(FIXED_C2)
    centers = ((IV_ONE, IV_ONE), (c2_iv, c2_iv))

    # ---------------------------------------------------------------------------------
    # 1. Geometry on B: 6 equilibria C1, C2, E1, E2, E3, E4 strictly in {x>0, y>0} and
    #    pairwise separated by > 2 rho (and distance > 2 rho from both axes), yielding
    #    6 pairwise disjoint open disks with U_{E2} = R(U_{E1}) and U_{E4} = R(U_{E3}).
    # ---------------------------------------------------------------------------------
    a1b, b1b, a2b, b2b = X_iv[0], X_iv[1], X_iv[2], X_iv[3]
    pts = (
        (IV_ONE, IV_ONE),
        (c2_iv, c2_iv),
        (a1b, b1b),
        (b1b, a1b),
        (a2b, b2b),
        (b2b, a2b),
    )
    rho_den = 2
    while True:
        two_rho = IV.from_frac(2, rho_den)
        ok = all((coord - two_rho).strictly_pos() for pt in pts for coord in pt)
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                dx = pts[i][0] - pts[j][0]
                dy = pts[i][1] - pts[j][1]
                ok = ok and ((dx - two_rho).strictly_pos() or (-dx - two_rho).strictly_pos()
                             or (dy - two_rho).strictly_pos() or (-dy - two_rho).strictly_pos())
        if ok:
            break
        rho_den *= 2
        assert rho_den < (1 << 40), "equilibria not separated in open first quadrant"
    assert (b1b - a1b - IV.from_frac(2, rho_den)).strictly_pos()
    assert (b2b - a2b - IV.from_frac(2, rho_den)).strictly_pos()

    # ---------------------------------------------------------------------------------
    # 2. Stage 1: Reversible bi-pair weak foci (orders 6 at E1,E2 and 4 at E3,E4 => 20 cycles)
    # ---------------------------------------------------------------------------------
    full1 = stage1_residuals(X_iv, KIT_IV, verify=True, with_next=True)
    f1, f2 = full1["f1"], full1["f2"]
    L6_E1 = f1["L"][5]
    L4_E3 = f2["L"][3]
    assert L6_E1.sign() != 0, "L_6(E1) not sign-definite on B"
    assert L4_E3.sign() != 0, "L_4(E3) not sign-definite on B"

    # Verify exact diagonal centre identities on B up to L_7
    c1_chk = eval_focal_deg5(full1["p"], full1["q"], IV_ONE, IV_ONE, 7, KIT_IV, verify_identities=True)
    c2_chk = eval_focal_deg5(full1["p"], full1["q"], c2_iv, c2_iv, 7, KIT_IV, verify_identities=True)
    for lv in c1_chk["L"] + c2_chk["L"]:
        assert lv.contains_zero(), "diagonal equilibrium failed center identity"

    # Point residual F(z_0) and forward-AD interval Jacobian DF(B)
    F0 = stage1_residuals(z0_iv, KIT_IV)["F"]
    X_ad = [AD.var(X_iv[i], i) for i in range(N_VAR)]
    F_ad = stage1_residuals(X_ad, KIT_AD)["F"]
    F_X = full1["F"]
    for i in range(N_VAR):
        assert F_ad[i].v.lo == F_X[i].lo and F_ad[i].v.hi == F_X[i].hi, f"Stage-1 IV/AD mismatch at {i}"
    J_X = [list(F_ad[i].d) for i in range(N_VAR)]

    # Exact integer Krawczyk test on B
    R1 = compute_dyadic_preconditioner(J_X)
    q1_int = 0
    for i in range(N_VAR):
        row_sum = 0
        for j in range(N_VAR):
            acc = IV_ONE if i == j else IV_ZERO
            for k in range(N_VAR):
                acc = acc - R1[i][k] * J_X[k][j]
            row_sum += acc.abs_upper()
        q1_int = max(q1_int, row_sum)
    y1_int = 0
    for i in range(N_VAR):
        acc = IV_ZERO
        for k in range(N_VAR):
            acc = acc + R1[i][k] * F0[k]
        y1_int = max(y1_int, acc.abs_upper())
    assert q1_int < ONE, "Stage-1 Krawczyk contraction failed"
    krawczyk_lhs = y1_int * DELTA_DEN + q1_int
    assert krawczyk_lhs < ONE, "Stage-1 Krawczyk self-mapping failed"

    # ---------------------------------------------------------------------------------
    # 3A. Stage 2 (Global analyticity & full rank 13 across ALL of B_full = [-Delta, Delta]^2 x B):
    #     Certify det(T_0) != 0 and ||I - R_11 A_11(B_full)||_inf < 1 everywhere on B_full.
    #     Thus g_1(w) = l_7(C_1; alpha_*(w), w) and g_2(w) = l_6(C_2; alpha_*(w), w) are
    #     real-analytic on the convex connected open set Omega = int(B_full).
    # ---------------------------------------------------------------------------------
    p0_full, q0_full = chart(X_iv, dtau_box, dtau_box, KIT_IV)
    s2_box = eval_stage2_system(p0_full, q0_full, centers)

    # ---------------------------------------------------------------------------------
    # 3B. Stage 2 (Interior nonvanishing witness w_1 = (5e-51, -5e-51, z_0) in Omega = int(B_full)):
    #     Certify g_1(w_1) > 0 and g_2(w_1) > 0 via certified Neumann-series enclosure at w_1.
    #     By the Identity Theorem on connected Omega, {g_1*g_2 = 0} has empty interior, so the
    #     non-empty open Stage-1 Bautin set W_Bautin subset Omega meets {g_1 != 0, g_2 != 0}.
    # ---------------------------------------------------------------------------------
    dt1_w1_iv = IV.from_fraction(W1_DT1)
    dt2_w1_iv = IV.from_fraction(W1_DT2)
    assert dt1_w1_iv.subset_of(dtau_box) and dt2_w1_iv.subset_of(dtau_box)
    p0_w1, q0_w1 = chart(z0_iv, dt1_w1_iv, dt2_w1_iv, KIT_IV)
    for k in range(15):
        assert p0_w1[k].subset_of(p0_full[k]), f"p0(w_1)[{k}] not enclosed in p0(B_full)[{k}]"
    s2_w1 = eval_stage2_system(p0_w1, q0_w1, centers)

    nL = len(STAGE2_PIV_L)
    A11_1, b11_1, RL_1, qL1_int = s2_w1["A11"], s2_w1["b11"], s2_w1["RL"], s2_w1["qL_int"]
    u0_iv = []
    for i in range(nL):
        acc = IV_ZERO
        for k in range(nL):
            bm = b11_1[k].mid_int()
            acc = acc + RL_1[i][k] * IV(bm, bm)
        m = acc.mid_int()
        u0_iv.append(IV(m, m))
    r_inf = 0
    for i in range(nL):
        acc = IV_ZERO
        for k in range(nL):
            res_k = b11_1[k]
            for j in range(nL):
                res_k = res_k - A11_1[k][j] * u0_iv[j]
            acc = acc + RL_1[i][k] * res_k
        r_inf = max(r_inf, acc.abs_upper())
    one_minus_qL1 = ONE - qL1_int
    assert one_minus_qL1 > 0
    rad_u1 = cdiv(r_inf << PREC, one_minus_qL1)
    U1_iv = [IV(u0_iv[i].lo - rad_u1, u0_iv[i].hi + rad_u1) for i in range(nL)]

    cols_nxt1 = s2_w1["cols_nxt"]
    l7_C1_w1 = cols_nxt1[STAGE2_DRIVE_COL][0]
    l6_C2_w1 = cols_nxt1[STAGE2_DRIVE_COL][1]
    for idx, pc in enumerate(STAGE2_PIV_L):
        l7_C1_w1 = l7_C1_w1 + U1_iv[idx] * cols_nxt1[pc][0]
        l6_C2_w1 = l6_C2_w1 + U1_iv[idx] * cols_nxt1[pc][1]
    assert l7_C1_w1.sign() != 0, "Stage-2 l_7(C1; w_1) not sign-definite"
    assert l6_C2_w1.sign() != 0, "Stage-2 l_6(C2; w_1) not sign-definite"

    k1_c, k2_c = STAGE2_ORDERS
    n_stage1 = 2 * 6 + 2 * 4  # 20
    n_stage2 = k1_c + k2_c    # 13
    n_total = n_stage1 + n_stage2  # 33
    elapsed = time.perf_counter() - t0
    sgn = {1: "> 0", -1: "< 0"}
    print(f"certified quintic (degree 5) Kolmogorov lower bound H_K(5) >= {n_total} limit cycles, {elapsed:.2f} s")
    print(f"  PREC = {PREC} bits, box radius 10^-{DELTA_EXP}, disjoint disk radius rho = 1/{rho_den}")
    print(f"  fixed exact rationals: p9={FIXED_P9}, p11={FIXED_P11}, p14={FIXED_P14}, c2={FIXED_C2}")
    print(f"  Stage 1 (reversible slice X_0): E1 ~ ({a1b.fmt_outward_fixed(12)}, {b1b.fmt_outward_fixed(12)}), "
          f"E3 ~ ({a2b.fmt_outward_fixed(12)}, {b2b.fmt_outward_fixed(12)})")
    print(f"    det J(E1) in {f1['w2'].fmt_outward_fixed(10)}, det J(E3) in {f2['w2'].fmt_outward_fixed(10)}")
    print(f"    L_6(E1) in {L6_E1.fmt_outward_sci(12)} {sgn[L6_E1.sign()]}")
    print(f"    L_4(E3) in {L4_E3.fmt_outward_sci(12)} {sgn[L4_E3.sign()]}")
    print(f"    Krawczyk q1 <= {fmt_upper_sci(q1_int)}, ||R1 F(z0)|| <= {fmt_upper_sci(y1_int)}, "
          f"(||R1 F(z0)|| + q1 Delta)/Delta <= {fmt_upper_sci(krawczyk_lhs)}")
    print(f"    => 6 + 6 (at E1, E2) + 4 + 4 (at E3, E4) = {n_stage1} hyperbolic limit cycles on non-empty open W_Bautin subset int(B_full)")
    print(f"  Stage 2 (first-order Christopher at C1=(1,1), C2=({FIXED_C2},{FIXED_C2}), Lie-symmetry ceiling 13):")
    print(f"    B_full: det J(C1) in {s2_box['det_C'][0].fmt_outward_fixed(10)}, det J(C2) in {s2_box['det_C'][1].fmt_outward_fixed(10)}")
    print(f"    B_full: 2x2 trace block det(T_0) in {s2_box['det_T0'].fmt_outward_sci(10)} {sgn[s2_box['det_T0'].sign()]}")
    print(f"    B_full: 11x11 focal matrix contraction q_L(B_full) <= {fmt_upper_sci(s2_box['qL_int'])} < 1 (global invertibility & analyticity)")
    print(f"    w_1 = (5e-51, -5e-51, z_0) in int(B_full): q_L(w_1) <= {fmt_upper_sci(qL1_int)}, Neumann radius <= {fmt_upper_sci(rad_u1)}")
    print(f"    l_7(C1; w_1) in {l7_C1_w1.fmt_outward_sci(12)} {sgn[l7_C1_w1.sign()]}")
    print(f"    l_6(C2; w_1) in {l6_C2_w1.fmt_outward_sci(12)} {sgn[l6_C2_w1.sign()]}")
    print(f"    => by Identity Theorem on connected int(B_full), W_Bautin meets {{l_7(C1) != 0, l_6(C2) != 0}}")
    print(f"    => 7 (at C1) + 6 (at C2) = {n_stage2} additional hyperbolic limit cycles")
    print(f"  TOTAL = {n_stage1} + {n_stage2} = {n_total} pairwise disjoint hyperbolic limit cycles in {{x > 0, y > 0}}")
    print(json.dumps({"interval": [str(n_total), str(n_total)]}))


if __name__ == "__main__":
    main()
