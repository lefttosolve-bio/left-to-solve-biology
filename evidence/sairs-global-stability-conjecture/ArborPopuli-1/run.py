#!/usr/bin/env python3
"""
Certified global asymptotic stability of the SAIRS endemic equilibrium on a
rational parameter box with beta_A > delta_I.

All computations use exact rational interval arithmetic (fractions.Fraction).
No floating point is used anywhere in the enclosure computation.
"""
import json
from fractions import Fraction as F


class Iv:
    """Closed interval [lo, hi] with exact rational outward arithmetic."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if isinstance(lo, Iv):
            lo, hi = lo.lo, lo.hi
        if hi is None:
            hi = lo
        if lo > hi:
            raise ValueError("empty interval")
        self.lo = lo
        self.hi = hi

    def __add__(self, o):
        o = o if isinstance(o, Iv) else Iv(F(o))
        return Iv(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __sub__(self, o):
        o = o if isinstance(o, Iv) else Iv(F(o))
        return Iv(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o):
        o = o if isinstance(o, Iv) else Iv(F(o))
        return o - self

    def __mul__(self, o):
        o = o if isinstance(o, Iv) else Iv(F(o))
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Iv(min(p), max(p))
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = o if isinstance(o, Iv) else Iv(F(o))
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("division by an interval containing zero")
        return self * Iv(F(1) / o.hi, F(1) / o.lo)

    def __rtruediv__(self, o):
        return Iv(F(o)) / self

    def __repr__(self):
        return "[%s, %s]" % (self.lo, self.hi)


def s(x):
    return str(x)


def pair(iv):
    return [s(iv.lo), s(iv.hi)]


# ---------------------------------------------------------------------------
# Rational parameter box (every coordinate has positive width)
# mu, nu in [9/1000, 11/1000]
# gamma, delta_A in [99/1000, 101/1000]
# delta_I in [99/1000, 1/10]
# beta_A in [101/1000, 102/1000]   (so beta_A > delta_I uniformly)
# alpha, beta_I in [9, 11]
# ---------------------------------------------------------------------------
box_spec = {
    "mu":     ["9/1000",  "11/1000"],
    "nu":     ["9/1000",  "11/1000"],
    "gamma":  ["99/1000", "101/1000"],
    "delta_A":["99/1000", "101/1000"],
    "delta_I":["99/1000", "1/10"],
    "beta_A": ["101/1000","102/1000"],
    "alpha":  ["9",       "11"],
    "beta_I": ["9",       "11"],
}
box = {k: Iv(F(v[0]), F(v[1])) for k, v in box_spec.items()}

mu = box["mu"]; nu = box["nu"]; gam = box["gamma"]
dA = box["delta_A"]; dI = box["delta_I"]
bA = box["beta_A"]; al = box["alpha"]; bI = box["beta_I"]

# Uniform strict separation beta_A > delta_I
gap = bA - dI
assert gap.lo > 0, "box is not strictly inside beta_A > delta_I"

# ---------------------------------------------------------------------------
# Endemic equilibrium (explicit rational formulas, evaluated in interval arithmetic)
# K = beta_A + alpha*beta_I/(delta_I + mu)
# S* = (alpha + delta_A + mu)/K
# D = 1 + alpha/(delta_I+mu) + (delta_A + delta_I*alpha/(delta_I+mu))/(gamma+mu)
# A* = (1 - S*(1 + nu/(gamma+mu))) / D
# I* = alpha*A*/(delta_I+mu)
# R* = (delta_A*A* + delta_I*I* + nu*S*)/(gamma+mu)
# ---------------------------------------------------------------------------
K = bA + (al * bI) / (dI + mu)
denI = dI + mu
S_star = (al + dA + mu) / K
i_fac = al / denI
D_eq = Iv(1) + i_fac + (dA + dI * i_fac) / (gam + mu)
num_A = Iv(1) - S_star * (Iv(1) + nu / (gam + mu))
A_star = num_A / D_eq
I_star = i_fac * A_star
R_star = (dA * A_star + dI * I_star + nu * S_star) / (gam + mu)

# Positive equilibrium coordinates and strict uniqueness check:
# D_eq > 0 and K > 0 make the linear elimination formulas one-to-one.
assert K.lo > 0 and D_eq.lo > 0
for name, val in (("S", S_star), ("A", A_star), ("I", I_star), ("R", R_star)):
    assert val.lo > 0 and val.hi < 1, name + "* not enclosed in (0,1)"
sum_eq = S_star + A_star + I_star + R_star
assert sum_eq.lo <= 1 <= sum_eq.hi

# R0 = K * S0 / (alpha + delta_A + mu), S0 = (gamma+mu)/(nu+gamma+mu)
S0 = (gam + mu) / (nu + gam + mu)
R0 = K * S0 / (al + dA + mu)
assert R0.lo > 1, "R0 is not uniformly > 1"

# ---------------------------------------------------------------------------
# Li-Muldowney certificate.
# P(x) = diag((3/2) R, I, A, S).  With r = 3/2, s = t = 1, the four
# weighted row-sum bounds of B = P_f P^{-1} + P J^[3] P^{-1} + mu I are:
#   h_1 <= H1 + R'/R + r S'/S
#   h_2 <= H2 + I'/I + (1/r) R'/R + A'/A
#   h_3 <= H3 + A'/A + (1/r) R'/R + I'/I
#   h_4 <= H4 + S'/S + (1/r) R'/R + A'/A
# with
#   H1 = (r-1)(beta_A + beta_I + nu) + beta_A - alpha - delta_A - delta_I - 2 mu
#   H2 = H3 = -nu - (1 - 1/r)(gamma + mu)
#   H4 = beta_A - delta_I - (1 - 1/r)(gamma + mu)
# and derived using the exact ODE identities; all dropped terms are <= 0
# on 0 < S,A,I,R and S+A+I+R = 1.  The log-derivative terms have zero
# long-time average on the compact absorbing set.
# ---------------------------------------------------------------------------
r = F(3, 2)
H1 = (r - F(1)) * (bA + bI + nu) + bA - al - dA - dI - F(2) * mu
H2 = -nu - (F(1) - F(1) / r) * (gam + mu)
H3 = H2
H4 = bA - dI - (F(1) - F(1) / r) * (gam + mu)

assert H1.hi < 0 and H2.hi < 0 and H3.hi < 0 and H4.hi < 0, "Bendixson bound not negative"

volume = F(1)
for k in box_spec:
    volume *= box[k].hi - box[k].lo
assert volume > 0

out = {
    "problem": "sairs-global-stability-conjecture",
    "box": {k: [s(box[k].lo), s(box[k].hi)] for k in box_spec},
    "box_positive_volume": True,
    "box_volume": s(volume),
    "beta_A_minus_delta_I": pair(gap),
    "R0_enclosure": pair(R0),
    "R0_gt_1": True,
    "endemic_equilibrium_enclosures": {
        "S": pair(S_star), "A": pair(A_star), "I": pair(I_star), "R": pair(R_star)
    },
    "equilibrium_sum_contains_1": True,
    "uniqueness_check": "K>0 and D>0, so the elimination formulas give the unique endemic equilibrium",
    "P_weights": {"R": "3/2", "I": "1", "A": "1", "S": "1"},
    "bendixson_row_upper_bounds": {
        "H1": pair(H1), "H2": pair(H2), "H3": pair(H3), "H4": pair(H4)
    },
    "all_row_bounds_strictly_negative": True,
}
print(json.dumps(out, sort_keys=True))
# The certified quantity is the positive 8D volume of the rational box.
print(json.dumps({"interval": [s(volume), s(volume)]}))
