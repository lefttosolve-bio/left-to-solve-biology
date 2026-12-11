#!/usr/bin/env python3
"""Certified upper bound for Klarner's constant (the polyomino growth rate).

Method
------
Bui (arXiv:2511.00461v2, Section 4) defines 17 corner-neighbourhood counts
C, D, E, F, G, H, P, Q, R, S, T, U, V, W, X, Y, Z of polyominoes and proves the
system of convolution inequalities of that section.  Let F_C, ..., F_Z be the
generating functions of upper-bound sequences for these counts.  If, for some
zeta > 0, there are positive numbers c, ..., z with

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

then all these generating functions are bounded at zeta (Bui's comparison lemma
of Section 3, by comparison with the monotone fixed-point iteration), hence the
growth rates of all the sequences -- and therefore lambda = lim A(n)^(1/n) --
are at most 1/zeta.

This program checks such a certificate for

    zeta = 500000/2261751 = 1/4.523502

with the 17 rational numbers below; every inequality is checked in exact
rational arithmetic (fractions.Fraction), so there is no floating-point or
rounding step anywhere.  The certificate is printed and its smallest slack is
reported.  It proves lambda <= 4.523502, improving the published bound 4.5238
(Bui 2026; 4.5252 by Barequet-Shalah 2022) and, with it, the rigorous enclosure
4.00253 <= lambda <= 4.523502.

The lower endpoint 4.00253 is the published lower bound of Barequet, Rote and
Shalah (2016); this program does not recompute it.  Only the upper endpoint is
certified here.
"""

import json
import sys
from fractions import Fraction

DEN = 10 ** 15

# Certificate (c, d, e, f, g, h, p, q, r, s, t, u, v, w, x, y, z), each an integer
# over DEN.  Obtained as a strict supersolution: the monotone iteration for the
# system above is run at zeta = 500000/2261751 to its fixed point, then moved by
# a small step along the Perron vector of the Jacobian (spectral radius < 1) and
# rounded up; the exact check below is the only statement that matters.
CERT = [
    348004121550684,   # c
    430642349633351,   # d
    574197339772787,   # e
    1597382814540466,  # f
    948011529702855,   # g
    738335634446158,   # h
    649371284521299,   # p
    373814189781810,   # q
    238645861200754,   # r
    307693284723823,   # s
    289589619360276,   # t
    503612098207476,   # u
    123446355163164,   # v
    101230710015665,   # w
    166143264147545,   # x
    137415151150515,   # y
    113113575753161,   # z
]

ZETA = Fraction(500000, 2261751)  # = 1/4.523502

NAMES = "c d e f g h p q r s t u v w x y z".split()


def inequalities(c, d, e, f, g, h, p, q, r, s, t, u, v, w, x, y, z, Z):
    """The 17 inequalities of Bui's Section 4 system, as (name, lhs, rhs)."""
    Z2 = Z * Z
    return [
        ("c", c, Z + Z * e),
        ("d", d, Z + Z * g),
        ("e", e, Z + Z * f),
        ("f", f, g + p),
        ("g", g, e + q),
        ("h", h, d + s),
        ("p", p, e * h + q * d + x * r + v * y + u * y * z),
        ("q", q, Z * g + Z * g * e + Z2 * (u + t * g + r * u)),
        ("r", r, y + w),
        ("s", s, Z * g + Z * e * e + Z2 * t + Z2 * x * g + Z2 * y * u),
        ("t", t, x + v),
        ("u", u, d * h + s * d + y * r + w * y + u * z * z),
        ("v", v, Z * s + Z2 * (g * g + t * e + r * t)),
        ("w", w, Z * s + Z2 * (e * g + x * e + y * t)),
        ("x", x, Z * d + Z2 * (g + u)),
        ("y", y, Z * c + Z2 * (g + t)),
        ("z", z, Z * c + Z2 * (e + x)),
    ]


def main():
    values = [Fraction(n, DEN) for n in CERT]
    c, d, e, f, g, h, p, q, r, s, t, u, v, w, x, y, z = values
    slack = None
    for name, lhs, rhs in inequalities(c, d, e, f, g, h, p, q, r, s, t, u, v, w, x, y, z, ZETA):
        gap = lhs - rhs
        if gap < 0:
            print(json.dumps({"error": "certificate fails at " + name,
                              "lhs_minus_rhs": str(gap)}))
            return 1
        if slack is None or gap < slack[1]:
            slack = (name, gap)

    print("certificate: zeta = %s, 1/zeta = %s = 4.523502" % (ZETA, 1 / ZETA))
    print("checks: every one of the 17 inequalities of the Section 4 system holds exactly")
    print("smallest slack: %s : %s" % (slack[0], slack[1]))
    print("growth rates of the 17 sequences are <= 1/zeta = 4.523502")
    print("so lambda = lim A(n)^(1/n) <= 4.523502 < 4.5238")
    # The last line is the machine-readable claim.
    print(json.dumps({"interval": ["4.00253", "4.523502"]}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
