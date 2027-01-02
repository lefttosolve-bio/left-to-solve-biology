"""Exact 398-digit scalar checks for the Mackey-Glass threshold proof (Jasmin25-1).

All signs use integers or fractions. No simulated trajectory or frequency
sample enters this certificate. The final interval is computed from scratch.
"""

import json
from fractions import Fraction as F
from math import comb, isqrt

A = F(31, 200)  # bound on |x-1| for bounded complete solutions
H = F(21, 125)  # upper bound on the critical delay


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def alternating(q, terms=300):
    """Enclose sum_{m>=0} (-1)^m / ((2m+1) q^m), q > 1, by even-term truncation."""
    require(q > 1 and terms % 2 == 0 and terms >= 2, "decreasing series")
    lower = sum(F((-1)**m, (2*m + 1) * q**m) for m in range(terms))
    return lower, lower + F(1, (2 * terms + 1) * q**terms)


def threshold():
    # Machin's identity, then T = pi/(2 sqrt(99)) + atan(1/sqrt(99))/sqrt(99).
    a, b = alternating(25, 320)
    c, d = alternating(239**2, 120)
    pi_lo, pi_hi = 16*a/5 - 4*d/239, 16*b/5 - 4*c/239
    require(F(31, 10) < pi_lo < pi_hi < F(63, 20), "pi")
    s = 10**440
    w = isqrt(99 * s*s)
    require(w*w < 99*s*s < (w+1)**2, "square root")
    e, f = alternating(99, 240)
    lo = pi_lo*s / (2*(w+1)) + e/99
    hi = pi_hi*s / (2*w) + f/99
    require(F(1679, 10000) < lo < hi < H, "critical delay")
    require(H - H**2/2 + H**3/6 < A, "excursion from a zero")
    return lo, hi


def frequency(lo, hi):
    # j = 11/(1+100 T). The cutoff is |w|=13.
    jl, ju = F(8, 13), F(5, 8)
    require(jl < 11/(1+100*hi) < 11/(1+100*lo) < ju, "j")
    require((1-ju**2)*13**2 > 99 + ju**2, "phase-free tail")
    require(lo > ju/9 and ju < 9, "increasing phase at T")
    z = 13*jl/9
    require(0 < z < 1 and 13*H - (z - z**3/3) < F(31, 20), "phase < pi")
    # For u=T^2 w^2 <= (13 H)^2, Q(w,T)/w^2 is strictly convex in u.
    require((13*H)**2 < 5, "range of u")
    require(jl/2 - (9-jl)*H/5 - 9*H**2/30 > 0, "A_2 > j/2")
    print("Q: high-frequency envelope, phase and convexity bounds passed")


# Polynomials are lists in ascending order of degree.
def add(*polys):
    out = [0] * max(map(len, polys))
    for poly in polys:
        for i, a in enumerate(poly):
            out[i] += a
    return out


def scale(k, p):
    return [k*a for a in p]


def mul(p, q):
    out = [0] * (len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return out


def positive(p, label):
    """Integer coefficients of (1+z)^n * 200^n * p(A*(z-1)/(z+1))."""
    n = len(p) - 1
    r, s = A.numerator, A.denominator
    # Homogeneous Horner: insert one power of s*(1+z) per degree.
    out = [p[n]]
    for i in range(n-1, -1, -1):
        m = n-i
        term = [p[i] * s**m * comb(m, k) for k in range(m+1)]
        out = add(mul([-r, r], out), term)
    require(len(out) == n+1 and min(out) > 0, label)
    print(label, ":", n+1, "strictly positive coefficients")


def feedback():
    # D = 1+(1+y)^20, R = ((10y-1)D+2)/D = y^2 M/D.
    D = add([1], [comb(20, i) for i in range(21)])
    numerator = add(mul([-1, 10], D), [2])
    require(numerator[:2] == [0, 0], "double zero of R")
    M = numerator[2:]
    difference = add(M, scale(-5, D))
    require(difference[0] == 0, "quadratic coefficient")
    V = difference[1:]  # R-5y^2 = y^3 V/D
    positive(add(scale(28, D), M), "28D+M")
    positive(add(scale(28, D), scale(-1, M)), "28D-M")
    positive(add(scale(11, mul(D, V)), scale(-1, mul(M, M)),
                 scale(-11*75, mul(D, D))), "11DV-M^2-825D^2")
    # pi/9 < 7/20. The cubic integral bound costs at most 73.5.
    margin = 75 - 5 * F(3, 2) * F(7, 20) * 28
    require(margin > 0, "quartic dissipation")
    print("Quartic margin after division by 11:", margin)


def enclosure(lo, hi):
    unit = 10**398
    l = (lo.numerator * unit) // lo.denominator
    r = -((-hi.numerator * unit) // hi.denominator)
    require(0 < l < r < unit and r-l == 1, "outward endpoint rounding")
    return [f"0.{k:0398d}" for k in (l, r)]


if __name__ == "__main__":
    lower, upper = threshold()
    frequency(lower, upper)
    feedback()
    print(json.dumps({"interval": enclosure(lower, upper)}))
