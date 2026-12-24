#!/usr/bin/env python3
"""Certified Route B lower bound for the number of limit cycles of planar quartic Kolmogorov systems

    dx/dt = x p(x, y),    dy/dt = y q(x, y),    p, q cubic,

in the open quadrant {x > 0, y > 0} (problem cubic-kolmogorov-hilbert-number, degree 4).

This program generalises the certificate of PR #349 (brightburrow-1, H_K(4) >= 16 from an (8, 8) bi-focus).
The interval and forward-AD arithmetic, the focal value recursion, the benchmarks, the dyadic preconditioner
and the integer Krawczyk test are taken from that run.py and kept as they were. What is new:
  - the second equilibrium E2 = (x2, y2) has both coordinates free. PR #349 fixed y2 = 2, but the only
    continuous symmetries of the Kolmogorov class are x -> a x, y -> b y and a constant time scale, and
    E1 = (1, 1) with p6 = 1 already uses all three, so y2 is a genuine parameter. The family then has
    20 - 3 = 17 parameters: two trace unfoldings (dp1, dq2) plus the 15 coordinates of z below.
  - the focal orders (k1, k2) at E1 and E2 are configurable, and so is an optional third zero-trace focus E3,
    whose coordinates (x3, y3) are then two extra unknowns with p(E3) = q(E3) = tr J(E3) = 0 as equations.

What is certified on the closed box B = z0 + [-Delta, Delta]^n around the rational centre z0 below:
  1. E1 = (1, 1) and E2 = (x2, y2) (and E3) lie in the open quadrant, pairwise apart, with det J > 0 there.
  2. Krawczyk: F(z) = (L_1..L_{k1-1} at E1, L_1..L_{k2-1} at E2 [, p(E3), q(E3), tr J(E3)]) has a unique
     zero z* in B and DF(z*) is invertible.
  3. L_{k1}(E1) and L_{k2}(E2) (and L_1(E3)) have a strict sign on all of B.
  4. The 2 x 2 trace block d(alpha1, alpha2)/d(dp1, dq2) = (y2 - x2)/4 is nonzero on B.
Then the Bautin Jacobian in (dp1, dq2, z) is block lower triangular with nonzero determinant, and the usual
sequential unfolding (README.md) gives k1 + k2 (+ 1) hyperbolic limit cycles in disjoint discs around the
foci, which persist to nearby systems with rational coefficients.
"""

from fractions import Fraction
import json
import math
import time

# --- CONFIG BEGIN
PREC = 400
DELTA_EXP = 40
ORDERS = (10, 7)
THIRD = False
VARS = ["x2", "y2", "p3", "p4", "p5", "p7", "p8", "p9", "q3", "q4", "q5", "q6", "q7", "q8", "q9"]
FIXED = {"p6": "1"}
Z0_STRS = [
    "0.333005430032610375839494395708853392503299894793582871791521088132853",
    "2.9167569079198648218140021358231112298442250308274089152264334494309596",
    "-1.7265865848530000510562643159751740256675418179426096975362702761326801",
    "0.5341588468713061396891699720586919477880365172894908059428225349258875",
    "0.990238978794636410797977503818679565775694038271503620119856448873292",
    "1.1837770091817798153653121622428847119091518105465919165544087124045302",
    "-0.1599595636815010337540806570178848050392336148954573913169376622661498",
    "-0.1783400768603741710783292861690033219884905472298062658160867496071316",
    "0.4319659132827524478674343042578105364385924536727992952880523050799652",
    "-2.3484978409464537031444305960707794648940761456813187340378941979306229",
    "0.0806998469596731070857579344914972650602329460151993694133556961182711",
    "-2.8035334066696442858777992318029462588729415577698861427011478349447817",
    "0.5584733139477180184675119215941013906967799621691080282926794819036189",
    "0.3849504400209701424854837946270735575844048916100372081527864622552768",
    "-0.0086729458656577553406080298498220195616085574212365935984554338959856",
]
# --- CONFIG END

ONE = 1 << PREC
N_VAR = len(VARS)
DELTA_DEN = 10 ** DELTA_EXP
COEF_NAMES = ["p%d" % i for i in range(3, 10)] + ["q%d" % i for i in range(3, 10)]
assert len(Z0_STRS) == N_VAR and len(set(VARS)) == N_VAR
assert set(VARS) | set(FIXED) == set(COEF_NAMES) | {"x2", "y2"} | ({"x3", "y3"} if THIRD else set())
assert not set(VARS) & set(FIXED)
N_EQ = (ORDERS[0] - 1) + (ORDERS[1] - 1) + (3 if THIRD else 0)
assert N_EQ == N_VAR, "F must be square"


def cdiv(a: int, b: int) -> int:
    """exact ceil(a / b) for Python integers (b != 0)"""
    return -((-a) // b)


class IV:
    """outward-rounded real interval [lo * 2^-PREC, hi * 2^-PREC] (from PR #349)"""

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
        """outward enclosure of the closed ball [f - rad, f + rad]"""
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

    def strictly_neg(self) -> bool:
        return self.hi < 0

    def sign(self) -> int:
        """+1 or -1 if the interval has a strict sign, else 0"""
        return 1 if self.lo > 0 else (-1 if self.hi < 0 else 0)

    def to_float_pair(self):
        return (math.ldexp(self.lo, -PREC), math.ldexp(self.hi, -PREC))

    def width_float(self) -> float:
        return math.ldexp(self.hi - self.lo, -PREC)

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
    """outward-rounded scientific form of v * 2^-PREC (rounded up if up, else down), integer arithmetic only"""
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
    away = up != neg  # round the magnitude up for an upper bound of a positive number or a lower bound of a negative one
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
IV_HALF = IV(ONE >> 1, ONE >> 1)
ZERO_D = (IV_ZERO,) * N_VAR


class AD:
    """real interval with N_VAR outward-rounded partial derivatives (forward mode, from PR #349)"""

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


class Kit:
    """constants for one arithmetic (plain intervals or forward-AD intervals)"""

    def __init__(self, ad: bool):
        self.ad = ad

    def c(self, f) -> "IV | AD":
        iv = IV.from_fraction(Fraction(f))
        return AD(iv, ZERO_D) if self.ad else iv


KIT_IV = Kit(False)
KIT_AD = Kit(True)


class Cx:
    """complex number re + i im over IV or AD (the CIV and CAD classes of PR #349 in one)"""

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
    """outward rounding and forward-AD rules across sign cases (from PR #349)"""
    a = IV.from_frac(1, 3)
    assert (a.lo * 3) <= ONE <= (a.hi * 3) and a.hi == a.lo + 1
    b = IV.from_frac(-1, 3)
    assert (b.lo * 3) <= -ONE <= (b.hi * 3) and b.hi == b.lo + 1
    for num_a, den_a in [(7, 3), (-7, 3), (0, 1)]:
        for num_b, den_b in [(5, 7), (-5, 7)]:
            q = IV.from_frac(num_a, den_a) / IV.from_frac(num_b, den_b)
            exact_q = Fraction(num_a, den_a) / Fraction(num_b, den_b)
            assert Fraction(q.lo, ONE) <= exact_q <= Fraction(q.hi, ONE)
    mix = IV(-5 << (PREC - 2), 3 << (PREC - 2))
    neg = IV(-7 << (PREC - 2), -2 << (PREC - 2))
    q_mix = mix / neg
    for x_num in [Fraction(-5, 4), Fraction(0), Fraction(3, 4)]:
        for y_den in [Fraction(-7, 4), Fraction(-2, 4)]:
            assert Fraction(q_mix.lo, ONE) <= x_num / y_den <= Fraction(q_mix.hi, ONE)
    s = IV(-3 << (PREC - 1), 2 << (PREC - 1)).sqr()
    assert s.lo == 0 and Fraction(s.hi, ONE) >= Fraction(9, 4)
    r2 = IV.from_int(2).sqrt()
    assert (r2.lo * r2.lo) <= (2 << (2 * PREC)) <= (r2.hi * r2.hi)
    if N_VAR > 0:
        x_ad = AD.var(IV.from_frac(9, 4), 0)
        y_ad = x_ad * x_ad.sqrt()
        assert Fraction(y_ad.v.lo, ONE) <= Fraction(27, 8) <= Fraction(y_ad.v.hi, ONE)
        assert Fraction(y_ad.d[0].lo, ONE) <= Fraction(9, 4) <= Fraction(y_ad.d[0].hi, ONE)
        z_ad = AD(IV_ONE, ZERO_D) / x_ad
        assert Fraction(z_ad.d[0].lo, ONE) <= Fraction(-16, 81) <= Fraction(z_ad.d[0].hi, ONE)
    for k in (1, 2, 3, 7):
        t = IV.from_frac(-5, 3).div_pos_int(k)
        assert Fraction(t.lo, ONE) <= Fraction(-5, 3 * k) <= Fraction(t.hi, ONE)
    assert fmt_sci(3 << PREC, 3, True) == "+3.000e+00" and fmt_sci(-(1 << PREC) // 3, 2, False) == "-3.34e-01"


# =====================================================================================================
# chart: monomial order [1, x, y, x^2, xy, y^2, x^3, x^2 y, x y^2, y^3], E1 = (1, 1), E2 = (x2, y2).
# the six linear conditions p(E_k) = q(E_k) = 0 and x_k p_x(E_k) + y_k q_y(E_k) = 0 (k = 1, 2) are solved in
# closed form for (p0, p1, p2, q0, q1, q2). the system has determinant (x2 - 1)(y2 - 1)(y2 - x2) up to sign, and
# all three factors are checked to be nonzero on the box before the division is made (IV division refuses 0).
# =====================================================================================================


def tail_at(c, x, y):
    x2_, y2_, xy = x.sqr(), y.sqr(), x * y
    return (c[3] * x2_ + c[4] * xy + c[5] * y2_
            + c[6] * (x2_ * x) + c[7] * (x2_ * y) + c[8] * (x * y2_) + c[9] * (y2_ * y))


def dx_tail(c, x, y):
    x2_, y2_, xy = x.sqr(), y.sqr(), x * y
    return c[3].scale_int(2) * x + c[4] * y + c[6].scale_int(3) * x2_ + c[7].scale_int(2) * xy + c[8] * y2_


def dy_tail(c, x, y):
    x2_, y2_, xy = x.sqr(), y.sqr(), x * y
    return c[4] * x + c[5].scale_int(2) * y + c[7] * x2_ + c[8].scale_int(2) * xy + c[9].scale_int(3) * y2_


def unpack(z, kit):
    """name -> number for every unknown and fixed constant"""
    vals = {name: z[i] for i, name in enumerate(VARS)}
    for name, s in FIXED.items():
        vals[name] = kit.c(Fraction(s))
    return vals


def chart(z, kit):
    vals = unpack(z, kit)
    one = kit.c(1)
    x2, y2 = vals["x2"], vals["y2"]
    zero = kit.c(0)
    p = [zero] * 10
    q = [zero] * 10
    for i in range(3, 10):
        p[i] = vals["p%d" % i]
        q[i] = vals["q%d" % i]
    rhs1 = -(dx_tail(p, one, one) + dy_tail(q, one, one))
    rhs2 = -(x2 * dx_tail(p, x2, y2) + y2 * dy_tail(q, x2, y2))
    det_t = y2 - x2
    p[1] = (y2 * rhs1 - rhs2) / det_t
    q[2] = (rhs2 - x2 * rhs1) / det_t
    r1 = -(p[1] + tail_at(p, one, one))
    r2 = -(x2 * p[1] + tail_at(p, x2, y2))
    p[2] = (r2 - r1) / (y2 - one)
    p[0] = r1 - p[2]
    s1 = -(q[2] + tail_at(q, one, one))
    s2 = -(y2 * q[2] + tail_at(q, x2, y2))
    q[1] = (s2 - s1) / (x2 - one)
    q[0] = s1 - q[1]
    return p, q, vals


def eval_poly(c, x, y):
    x2, y2, xy = x.sqr(), y.sqr(), x * y
    return (c[0] + c[1] * x + c[2] * y + c[3] * x2 + c[4] * xy + c[5] * y2
            + c[6] * (x2 * x) + c[7] * (x2 * y) + c[8] * (x * y2) + c[9] * (y2 * y))


def grad_poly(c, x, y):
    x2, y2, xy = x.sqr(), y.sqr(), x * y
    gx = c[1] + c[3].scale_int(2) * x + c[4] * y + c[6].scale_int(3) * x2 + c[7].scale_int(2) * xy + c[8] * y2
    gy = c[2] + c[4] * x + c[5].scale_int(2) * y + c[7] * x2 + c[8].scale_int(2) * xy + c[9].scale_int(3) * y2
    return gx, gy


def field_trace(p, q, x, y):
    px, _ = grad_poly(p, x, y)
    _, qy = grad_poly(q, x, y)
    return x * px + y * qy


# =====================================================================================================
# focal values (PR #349 recursion). shift to (u, v) = (x - x0, y - y0), take U = u, V = -(a10 u + a01 v)/w,
# z = U + i V, tau = w t. then dz/dtau = i z + sum_d sum_r C_d[r] z^(d-r) zbar^r, and W = z zbar + h.o.t. is
# solved degree by degree with dW/dtau = sum_m L_m (z zbar)^(m+1). on the zero-trace slice and when
# L_1 = ... = L_{m-1} = 0, L_m is a positive multiple of the m-th Lyapunov quantity.
# =====================================================================================================


def eval_focal(p, q, x0, y0, max_m, kit, verify_identities=False):
    x2, y2, xy = x0.sqr(), y0.sqr(), x0 * y0
    P10 = p[1] + p[3].scale_int(2) * x0 + p[4] * y0 + p[6].scale_int(3) * x2 + p[7].scale_int(2) * xy + p[8] * y2
    P01 = p[2] + p[4] * x0 + p[5].scale_int(2) * y0 + p[7] * x2 + p[8].scale_int(2) * xy + p[9].scale_int(3) * y2
    Pd2 = [p[3] + p[6].scale_int(3) * x0 + p[7] * y0,
           p[4] + p[7].scale_int(2) * x0 + p[8].scale_int(2) * y0,
           p[5] + p[8] * x0 + p[9].scale_int(3) * y0]
    Q10 = q[1] + q[3].scale_int(2) * x0 + q[4] * y0 + q[6].scale_int(3) * x2 + q[7].scale_int(2) * xy + q[8] * y2
    Q01 = q[2] + q[4] * x0 + q[5].scale_int(2) * y0 + q[7] * x2 + q[8].scale_int(2) * xy + q[9].scale_int(3) * y2
    Qd2 = [q[3] + q[6].scale_int(3) * x0 + q[7] * y0,
           q[4] + q[7].scale_int(2) * x0 + q[8].scale_int(2) * y0,
           q[5] + q[8] * x0 + q[9].scale_int(3) * y0]
    a10, a01, b10, b01 = x0 * P10, x0 * P01, y0 * Q10, y0 * Q01
    tr = a10 + b01
    w2 = a10 * b01 - a01 * b10
    w2v = w2.v if kit.ad else w2
    a01v = a01.v if kit.ad else a01
    assert w2v.strictly_pos(), "equilibrium is not a centre-focus (det J <= 0)"
    assert not a01v.contains_zero(), "canonicalisation denominator a01 contains zero"
    w = w2.sqrt()
    zero = kit.c(0)
    P2 = [x0 * Pd2[0] + P10, x0 * Pd2[1] + P01, x0 * Pd2[2]]
    P3 = [x0 * p[6] + Pd2[0], x0 * p[7] + Pd2[1], x0 * p[8] + Pd2[2], x0 * p[9]]
    P4 = [p[6], p[7], p[8], p[9], zero]
    Q2 = [y0 * Qd2[0], y0 * Qd2[1] + Q10, y0 * Qd2[2] + Q01]
    Q3 = [y0 * q[6], y0 * q[7] + Qd2[0], y0 * q[8] + Qd2[1], y0 * q[9] + Qd2[2]]
    Q4 = [zero, q[6], q[7], q[8], q[9]]

    if verify_identities:
        assert not kit.ad
        assert eval_poly(p, x0, y0).contains_zero() and eval_poly(q, x0, y0).contains_zero(), "not an equilibrium"
        assert tr.contains_zero(), "trace residual does not contain 0"
        # shifted Taylor expansion against direct evaluation at two test offsets
        for u_i, v_i in [(1, 1), (1, -2)]:
            u_iv, v_iv = IV.from_int(u_i), IV.from_int(v_i)
            x_t, y_t = x0 + u_iv, y0 + v_iv
            f_dir = x_t * eval_poly(p, x_t, y_t)
            g_dir = y_t * eval_poly(q, x_t, y_t)

            def hom(cs, deg):
                acc = IV_ZERO
                for j in range(deg + 1):
                    acc = acc + cs[j] * IV.from_int((u_i ** (deg - j)) * (v_i ** j))
                return acc
            f_exp = a10 * u_iv + a01 * v_iv + hom(P2, 2) + hom(P3, 3) + hom(P4, 4)
            g_exp = b10 * u_iv + b01 * v_iv + hom(Q2, 2) + hom(Q3, 3) + hom(Q4, 4)
            assert (f_dir - f_exp).contains_zero() and (g_dir - g_exp).contains_zero(), "Taylor identity failed"
        # T J T^-1 = [[0, -w], [w, 0]] with T = [[1, 0], [-a10/w, -a01/w]], T^-1 = [[1, 0], [-a10/a01, -w/a01]]
        t10, t11 = -a10 / w, -a01 / w
        ti10, ti11 = -a10 / a01, -w / a01
        m00, m01 = a10 + a01 * ti10, a01 * ti11
        m10, m11 = b10 + b01 * ti10, b01 * ti11
        assert m00.contains_zero() and (m01 + w).contains_zero()
        assert (t10 * m00 + t11 * m10 - w).contains_zero() and (t10 * m01 + t11 * m11).contains_zero()

    half = kit.c(Fraction(1, 2))
    uz = Cx(half, zero)
    inv_2a01 = kit.c(1) / a01.scale_int(2)
    vz = Cx((-a10) * inv_2a01, w * inv_2a01)
    vzb = Cx((-a10) * inv_2a01, (-w) * inv_2a01)
    czero = Cx(zero, zero)
    U = [[czero] * 5 for _ in range(5)]
    Vp = [[czero] * 5 for _ in range(5)]
    U[0][0] = Cx(kit.c(1), zero)
    Vp[0][0] = Cx(kit.c(1), zero)
    U[1][0], U[1][1] = uz, uz
    Vp[1][0], Vp[1][1] = vz, vzb
    for d in range(2, 5):
        for r in range(d):
            U[d][r] = U[d][r] + U[d - 1][r] * uz
            U[d][r + 1] = U[d][r + 1] + U[d - 1][r] * uz
            Vp[d][r] = Vp[d][r] + Vp[d - 1][r] * vz
            Vp[d][r + 1] = Vp[d][r + 1] + Vp[d - 1][r] * vzb
    inv_w2 = kit.c(1) / w2
    fu = Cx(w * inv_w2, (-a10) * inv_w2)
    fv = Cx(zero, (-a01) * inv_w2)

    def build_C(d, Pd, Qd):
        Cd = [czero for _ in range(d + 1)]
        for j in range(d + 1):
            fac = fu.mul_real(Pd[j]) + fv.mul_real(Qd[j])
            for r1 in range(d - j + 1):
                for r2 in range(j + 1):
                    Cd[r1 + r2] = Cd[r1 + r2] + fac * (U[d - j][r1] * Vp[j][r2])
        return Cd, [Cd[d - r].conj() for r in range(d + 1)]

    C = {2: build_C(2, P2, Q2), 3: build_C(3, P3, Q3), 4: build_C(4, P4, Q4)}
    Nd = 2 * max_m + 2
    W = [[czero for _ in range(n + 1)] for n in range(Nd + 1)]
    W[2][1] = Cx(kit.c(1), zero)
    Ls = []
    max_im = 0
    for n in range(3, Nd + 1):
        R = [czero for _ in range(n + 1)]
        for d in (2, 3, 4):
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
            im = res.im.v if kit.ad else res.im
            if not kit.ad:
                assert im.contains_zero(), "resonant term is not real"
                max_im = max(max_im, im.abs_upper())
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


def residuals(z, kit, verify=False, with_next=False):
    """F(z), plus (if with_next) the next focal values and the data needed for the side conditions"""
    p, q, vals = chart(z, kit)
    one = kit.c(1)
    k1, k2 = ORDERS
    m1, m2 = (k1, k2) if with_next else (k1 - 1, k2 - 1)
    f1 = eval_focal(p, q, one, one, m1, kit, verify)
    f2 = eval_focal(p, q, vals["x2"], vals["y2"], m2, kit, verify)
    F = f1["L"][:k1 - 1] + f2["L"][:k2 - 1]
    out = {"p": p, "q": q, "vals": vals, "f1": f1, "f2": f2}
    if THIRD:
        x3, y3 = vals["x3"], vals["y3"]
        F = F + [eval_poly(p, x3, y3), eval_poly(q, x3, y3), field_trace(p, q, x3, y3)]
        if with_next:
            out["f3"] = eval_focal(p, q, x3, y3, 1, kit, False)
    out["F"] = F
    return out


def verify_analytic_benchmarks() -> None:
    """the recursion on two exact systems at (1, 1) (from PR #349)"""
    c = KIT_IV.c
    p_lv = [c(v) for v in (1, 0, -1, 0, 0, 0, 0, 0, 0, 0)]
    q_lv = [c(v) for v in (-1, 1, 0, 0, 0, 0, 0, 0, 0, 0)]
    r = eval_focal(p_lv, q_lv, IV_ONE, IV_ONE, 9, KIT_IV, verify_identities=True)
    assert r["w2"].lo == ONE and r["w2"].hi == ONE
    for idx, lv in enumerate(r["L"], 1):
        assert lv.contains_zero() and lv.width_float() < 1e-100, f"Lotka-Volterra centre L_{idx} nonzero"
    # P = (1 - y) + (x - 1)^3, Q = x - 1: du/dt = -v - uv + u^3 + u^4, dv/dt = u + uv, exact L_1 = 3/4
    p_q = [c(v) for v in (0, 3, -1, -3, 0, 0, 1, 0, 0, 0)]
    r = eval_focal(p_q, q_lv, IV_ONE, IV_ONE, 2, KIT_IV, verify_identities=True)
    assert (r["L"][0] - IV.from_frac(3, 4)).contains_zero() and r["L"][0].width_float() < 1e-100


def compute_dyadic_preconditioner(J_iv):
    """dyadic approximation R of mid(J)^-1 (from PR #349). soundness does not depend on how R is found"""
    n = len(J_iv)
    S_BITS = 200
    SHIFT_DOWN = PREC - S_BITS
    M = [[J_iv[i][j].mid_int() >> SHIFT_DOWN for j in range(n)] for i in range(n)]
    Aug = [M[i] + [(1 << S_BITS) if i == j else 0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(Aug[r][col]))
        assert Aug[piv][col] != 0, "midpoint Jacobian appears singular"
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


def main() -> None:
    t0 = time.perf_counter()
    self_test_primitives()
    verify_analytic_benchmarks()
    k1, k2 = ORDERS

    centre = [Fraction(s) for s in Z0_STRS]
    rad = Fraction(1, DELTA_DEN)
    z0_iv = [IV.from_fraction(f) for f in centre]
    X_iv = [IV.ball(f, rad) for f in centre]

    # geometry on X: the foci lie in the open quadrant, pairwise at sup-distance > 2 rho, and rho below every
    # coordinate, so the discs of radius rho around them are disjoint and inside {x > 0, y > 0}
    names = {n: X_iv[i] for i, n in enumerate(VARS)}
    for n, s in FIXED.items():
        names[n] = IV.from_fraction(Fraction(s))
    pts = [(IV_ONE, IV_ONE), (names["x2"], names["y2"])]
    if THIRD:
        pts.append((names["x3"], names["y3"]))
    rho_den = 2
    while True:
        two_rho = IV.from_frac(2, rho_den)
        ok = all((c - two_rho).strictly_pos() for pt in pts for c in pt)
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                dx, dy = pts[i][0] - pts[j][0], pts[i][1] - pts[j][1]
                ok = ok and ((dx - two_rho).strictly_pos() or (-dx - two_rho).strictly_pos()
                             or (dy - two_rho).strictly_pos() or (-dy - two_rho).strictly_pos())
        if ok:
            break
        rho_den *= 2
        assert rho_den < 2 ** 40, "foci are not separated inside the open quadrant"
    x2b, y2b = names["x2"], names["y2"]
    for factor in (y2b - x2b, y2b - IV_ONE, x2b - IV_ONE):
        assert factor.sign() != 0, "chart determinant factor is not sign-definite on X"
    trace_block = (y2b - x2b).div_pos_int(4)  # det [[1/2, 1/2], [x2/2, y2/2]]
    assert trace_block.sign() != 0

    # IV evaluation on X: identities, next focal values, side conditions
    full = residuals(X_iv, KIT_IV, verify=True, with_next=True)
    f1, f2 = full["f1"], full["f2"]
    Lnext1, Lnext2 = f1["L"][k1 - 1], f2["L"][k2 - 1]
    assert Lnext1.sign() != 0, f"L_{k1}(E1) is not sign-definite on X: {Lnext1.to_float_pair()}"
    assert Lnext2.sign() != 0, f"L_{k2}(E2) is not sign-definite on X: {Lnext2.to_float_pair()}"
    max_im = max(f1["max_im"], f2["max_im"])
    if THIRD:
        f3 = full["f3"]
        assert f3["L"][0].sign() != 0, "L_1(E3) is not sign-definite on X"
        for v in full["F"][-3:]:
            assert v.contains_zero()

    # point residual at the centre
    F0 = residuals(z0_iv, KIT_IV)["F"]
    assert len(F0) == N_VAR

    # forward-AD interval Jacobian on X, value channel checked against the IV evaluation
    X_ad = [AD.var(X_iv[i], i) for i in range(N_VAR)]
    F_ad = residuals(X_ad, KIT_AD)["F"]
    F_X = full["F"]
    for i in range(N_VAR):
        assert F_ad[i].v.lo == F_X[i].lo and F_ad[i].v.hi == F_X[i].hi, f"IV/AD value mismatch at {i}"
    J_X = [list(F_ad[i].d) for i in range(N_VAR)]

    # Krawczyk: q = ||I - R DF(X)||_inf < 1 and ||R F(z0)||_inf + q Delta < Delta, in integers
    R_iv = compute_dyadic_preconditioner(J_X)
    q_int = 0
    for i in range(N_VAR):
        row_sum = 0
        for j in range(N_VAR):
            acc = IV_ONE if i == j else IV_ZERO
            for k in range(N_VAR):
                acc = acc - R_iv[i][k] * J_X[k][j]
            row_sum += acc.abs_upper()
        q_int = max(q_int, row_sum)
    y_int = 0
    for i in range(N_VAR):
        acc = IV_ZERO
        for k in range(N_VAR):
            acc = acc + R_iv[i][k] * F0[k]
        y_int = max(y_int, acc.abs_upper())
    assert q_int < ONE, f"Krawczyk contraction failed: q >= 1 ({math.ldexp(q_int, -PREC):.3e})"
    krawczyk_lhs = y_int * DELTA_DEN + q_int
    assert krawczyk_lhs < ONE, "Krawczyk self-mapping failed: ||R F(z0)|| + q Delta >= Delta"

    n_cycles = k1 + k2 + (1 if THIRD else 0)
    elapsed = time.perf_counter() - t0
    sgn = {1: "> 0", -1: "< 0"}
    print(f"certified quartic Kolmogorov configuration orders {ORDERS}{' + third focus' if THIRD else ''}"
          f" -> {n_cycles} limit cycles, {elapsed:.2f} s")
    print(f"  unknowns {N_VAR}: {', '.join(VARS)}, fixed {FIXED}")
    print(f"  PREC = {PREC} bits, box radius 10^-{DELTA_EXP}, disc radius 1/{rho_den}")
    print(f"  E2: x2 in {x2b.fmt_outward_fixed(15)}, y2 in {y2b.fmt_outward_fixed(15)}")
    print(f"  det J(E1) in {f1['w2'].fmt_outward_fixed(12)}, det J(E2) in {f2['w2'].fmt_outward_fixed(12)}")
    if THIRD:
        print(f"  E3: x3 in {names['x3'].fmt_outward_fixed(15)}, y3 in {names['y3'].fmt_outward_fixed(15)},"
              f" det J(E3) in {f3['w2'].fmt_outward_fixed(12)}")
        print(f"  L_1(E3) in {f3['L'][0].fmt_outward_sci(12)} {sgn[f3['L'][0].sign()]}")
    print(f"  trace block det (y2 - x2)/4 in {trace_block.fmt_outward_fixed(12)}")
    print(f"  max resonant imaginary part on X <= {fmt_upper_sci(max_im)}")
    print(f"  L_{k1}(E1) in {Lnext1.fmt_outward_sci(12)} {sgn[Lnext1.sign()]}")
    print(f"  L_{k2}(E2) in {Lnext2.fmt_outward_sci(12)} {sgn[Lnext2.sign()]}")
    print(f"  Krawczyk q <= {fmt_upper_sci(q_int)}, ||R F(z0)|| <= {fmt_upper_sci(y_int)},"
          f" (||R F(z0)|| + q Delta)/Delta <= {fmt_upper_sci(krawczyk_lhs)}")
    print(json.dumps({"interval": [str(n_cycles), str(n_cycles)]}))


if __name__ == "__main__":
    main()
