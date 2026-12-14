#!/usr/bin/env python3
"""Certified upper bound for Klarner's constant (the growth rate of polyominoes).

Claim: lambda = lim A(n)^(1/n) <= 9047/2000 = 4.5235.

Method
------
Bui (M. Vuong Bui, "A convolutional approach to bounding the number of
polyominoes", arXiv:2511.00461v2, Section 4) introduces 17 corner-neighbourhood
counts C, D, E, F, G, H, P, Q, R, S, T, U, V, W, X, Y, Z of polyominoes, proves
the convolution inequalities of his Lemma 4.1 for them, and shows: if for some
zeta > 0 there are nonnegative numbers c, d, e, f, g, h, p, q, r, s, t, u, v, w,
x, y, z with

    c >= zeta + zeta e,          d >= zeta + zeta g,
    e >= zeta + zeta f,          f >= g + p,
    g >= e + q,                  h >= d + s,
    p >= e h + q d + x r + v y + u y z,
    q >= zeta g + zeta g e + zeta^2 (u + t g + r u),
    r >= y + w,
    s >= zeta g + zeta e^2 + zeta^2 t + zeta^2 x g + zeta^2 y u,
    t >= x + v,
    u >= d h + s d + y r + w y + u z^2,
    v >= zeta s + zeta^2 (g^2 + t e + r t),
    w >= zeta s + zeta^2 (e g + x e + y t),
    x >= zeta d + zeta^2 (g + u),
    y >= zeta c + zeta^2 (g + t),
    z >= zeta c + zeta^2 (e + x),

then every one of the 17 generating functions is bounded at zeta, so the growth
rate of each sequence -- in particular of the upper-bound sequence for the
number of polyominoes -- is at most 1/zeta.  Consequently lambda <= 1/zeta.

This program exhibits such a certificate for

    zeta = 2000/9047 = 1/4.5235.

Every one of the 17 inequalities is checked below in exact rational arithmetic
(fractions.Fraction); there is no floating-point arithmetic and no rounding
step anywhere in the verification, so no error analysis is needed beyond the
observation that the check is exact.  The certificate is a strict supersolution
(smallest slack is positive, about 9.6e-10).  It is the last point of Bui's
17-variable system: the monotone fixed point of the system ceases to exist for
zeta > 2000/9047, so no certificate of this shape can give a smaller bound.

How the certificate was obtained (not part of the proof): the monotone
fixed-point iteration of the 17 inequalities at zeta = 2000/9047 was run to its
fixed point, refined by Newton's method, then moved a small step (1e-9) along
(1 - J)^(-1) 1, where J is the Jacobian at the fixed point; the result was
rounded up to rationals with denominator 10^12.  The exact check below is the
only statement used by the proof.

The lower endpoint 4.00253 is the published lower bound of Barequet, Rote and
Shalah (ESA 2015 / CACM 2016), quoted here and not recomputed; only the upper
endpoint is certified by this program.

Reference for the increase over the earlier certificate 4.5236 (PR #70 in
lefttosolve-bio/left-to-solve-biology): the same Bui system at the same edge;
this certificate reaches the edge itself.
"""

import json
import sys
from fractions import Fraction

NAMES = "cdefghpqrstuvwxyz"

# zeta = 2000/9047 = 1/4.5235 exactly.
ZETA = Fraction(2000, 9047)

# Certificate (c, d, e, f, g, h, p, q, r, s, t, u, v, w, x, y, z), exact rationals.
CERT = [
    Fraction(348092491317, 10**12),     # c
    Fraction(2692684213, 6250000000),   # d
    Fraction(574596379949, 10**12),     # e
    Fraction(1599186720173, 10**12),    # f
    Fraction(237214280369, 250000000000),  # g
    Fraction(738843257041, 10**12),     # h
    Fraction(650329597697, 10**12),     # p
    Fraction(23391296283, 62500000000),  # q
    Fraction(119421587073, 500000000000),  # r
    Fraction(154006890981, 500000000000),  # s
    Fraction(2264628601, 7812500000),   # t
    Fraction(126061806889, 250000000000),  # u
    Fraction(61807679271, 500000000000),  # v
    Fraction(6334578137, 62500000000),  # w
    Fraction(83128550693, 500000000000),  # x
    Fraction(27497984591, 200000000000),  # y
    Fraction(28289560817, 250000000000),  # z
]


def main():
    zeta = ZETA
    v = dict(zip(NAMES, CERT))
    if len(CERT) != 17:
        print("certificate must have 17 entries")
        return 1
    z2 = zeta * zeta
    # right-hand sides of Bui's 17 inequalities (arXiv:2511.00461v2, Section 4)
    rhs = {
        "c": zeta + zeta * v["e"],
        "d": zeta + zeta * v["g"],
        "e": zeta + zeta * v["f"],
        "f": v["g"] + v["p"],
        "g": v["e"] + v["q"],
        "h": v["d"] + v["s"],
        "p": v["e"] * v["h"] + v["q"] * v["d"] + v["x"] * v["r"]
        + v["v"] * v["y"] + v["u"] * v["y"] * v["z"],
        "q": zeta * v["g"] + zeta * (v["g"] * v["e"])
        + z2 * (v["u"] + v["t"] * v["g"] + v["r"] * v["u"]),
        "r": v["y"] + v["w"],
        "s": zeta * v["g"] + zeta * v["e"] * v["e"] + z2 * v["t"]
        + z2 * v["x"] * v["g"] + z2 * v["y"] * v["u"],
        "t": v["x"] + v["v"],
        "u": v["d"] * v["h"] + v["s"] * v["d"] + v["y"] * v["r"]
        + v["w"] * v["y"] + v["u"] * v["z"] * v["z"],
        "v": zeta * v["s"] + z2 * (v["g"] * v["g"] + v["t"] * v["e"] + v["r"] * v["t"]),
        "w": zeta * v["s"] + z2 * (v["e"] * v["g"] + v["x"] * v["e"] + v["y"] * v["t"]),
        "x": zeta * v["d"] + z2 * (v["g"] + v["u"]),
        "y": zeta * v["c"] + z2 * (v["g"] + v["t"]),
        "z": zeta * v["c"] + z2 * (v["e"] + v["x"]),
    }
    bad = []
    slacks = {}
    for k in NAMES:
        slack = v[k] - rhs[k]
        slacks[k] = slack
        if slack <= 0:
            bad.append(k)
    if bad:
        print("CERTIFICATE INVALID: inequalities violated for " + ", ".join(bad))
        return 1
    smallest = min(slacks.values())
    print("Bui (arXiv:2511.00461v2, Section 4) 17-variable convolution system")
    print("zeta = %s, so 1/zeta = %s" % (zeta, 1 / zeta))
    print("certificate: 17 exact rationals, all 17 inequalities hold exactly")
    print("smallest slack = %s = %.6e" % (smallest, float(smallest)))
    print("therefore lambda <= %s" % (1 / zeta))
    print("interval enclosure (lower endpoint: Barequet-Rote-Shalah 2016, quoted):")
    # last line: the interval this program certifies (exact rational endpoints)
    print(json.dumps({"interval": ["4.00253", "9047/2000"]}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
