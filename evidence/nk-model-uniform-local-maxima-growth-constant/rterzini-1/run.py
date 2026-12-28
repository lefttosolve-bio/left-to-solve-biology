#!/usr/bin/env python3
"""Certified rational enclosure of width ~2e-15 for the uniform K=1 NK model
local-maxima growth constant lambda_1 (Durrett-Limic 2003).

Certifies lambda_1 in [L, U] with U - L <= 2.2e-15 (target <= 1e-12; published
rigorous interval [0.571455, 0.609273]) using 100% exact rational arithmetic:
  1. Exact action of the integral operator (Th)(x) = int_0^1 F_2(x+y) h(y) dy
     on a degree-16 rational polynomial h(x), where F_2(s) = s^2/2 on [0,1]
     and 1 - (2-s)^2/2 on [1,2].
  2. Exact Bernstein-basis positivity on [0, 1] proving:
       - h(x) > 0 for all x in [0, 1];
       - (Th)(x) - L * h(x) > 0 for all x in [0, 1] (Collatz-Wielandt lower bound);
       - U * h(x) - (Th)(x) > 0 for all x in [0, 1] (Collatz-Wielandt upper bound).
  3. Exact Rayleigh quotient check <h, Th> / <h, h> >= L as an independent lower bound.
"""
from fractions import Fraction
import json
import math

H_COEFFS = [
    Fraction(1, 1),
    Fraction(5416759726763017, 1953125000000000),
    Fraction(449686306070663, 195312500000000),
    Fraction(-2320840426108723, 976562500000000),
    Fraction(4171381455245863, 15625000000000000),
    Fraction(1048829042203741, 7812500000000000),
    Fraction(-4249913829059377, 250000000000000000),
    Fraction(-6735215348667123, 1000000000000000000),
    Fraction(-698929415226097, 500000000000000000),
    Fraction(240484085408903, 500000000000000000),
    Fraction(-21629514943589, 1000000000000000000),
    Fraction(-4918604193411, 1000000000000000000),
    Fraction(73765368119, 250000000000000000),
    Fraction(38450103169, 500000000000000000),
    Fraction(518263979, 125000000000000000),
    Fraction(-34662989, 40000000000000000),
    Fraction(0, 1),
]

L = Fraction(1429169382262471, 2500000000000000)
U = Fraction(357292345565619, 625000000000000)


def poly_add(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(n)]


def poly_sub(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else Fraction(0)) - (b[i] if i < len(b) else Fraction(0)) for i in range(n)]


def poly_scale(a, c):
    return [x * c for x in a]


def poly_pow_1_minus_x(m):
    return [Fraction(math.comb(m, j) * ((-1) ** j)) for j in range(m + 1)]


def poly_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            res[i + j] += ai * bj
    return res


def poly_int01(p):
    return sum(c / (i + 1) for i, c in enumerate(p))


def T_monomial(k):
    """Exact polynomial (T(y^k))(x) = int_0^1 F_2(x + y) y^k dy for x in [0, 1]."""
    p1 = poly_mul([Fraction(0), Fraction(0), Fraction(1, 2 * (k + 1))], poly_pow_1_minus_x(k + 1))
    p2 = poly_mul([Fraction(0), Fraction(1, k + 2)], poly_pow_1_minus_x(k + 2))
    p3 = poly_scale(poly_pow_1_minus_x(k + 3), Fraction(1, 2 * (k + 3)))
    I1 = poly_add(poly_add(p1, p2), p3)

    def int_ym(m):
        return poly_sub([Fraction(1, m + 1)], poly_scale(poly_pow_1_minus_x(m + 1), Fraction(1, m + 1)))

    q0 = int_ym(k)
    q1 = poly_mul([Fraction(2), Fraction(-2), Fraction(1, 2)], int_ym(k))
    q2 = poly_mul([Fraction(2), Fraction(-1)], int_ym(k + 1))
    q3 = poly_scale(int_ym(k + 2), Fraction(1, 2))
    I2 = poly_sub(poly_add(poly_sub(q0, q1), q2), q3)
    return poly_add(I1, I2)


def bernstein_coeffs(p):
    """Exact Bernstein coefficients on [0, 1]. If all >= 0, then p(x) >= 0 on [0, 1]."""
    while len(p) > 1 and p[-1] == 0:
        p = p[:-1]
    m = len(p) - 1
    b = []
    for r in range(m + 1):
        s = Fraction(0)
        for j in range(r + 1):
            if p[j] != 0:
                s += p[j] * Fraction(math.comb(r, j), math.comb(m, j))
        b.append(s)
    return b


def main() -> None:
    Th = [Fraction(0)]
    for k, ck in enumerate(H_COEFFS):
        if ck != 0:
            Th = poly_add(Th, poly_scale(T_monomial(k), ck))

    # 1. Positivity of h on [0, 1]
    assert min(bernstein_coeffs(H_COEFFS)) > 0, "h must be strictly positive on [0, 1]"

    # 2. Independent Rayleigh quotient lower bound (T is symmetric)
    rq = poly_int01(poly_mul(H_COEFFS, Th)) / poly_int01(poly_mul(H_COEFFS, H_COEFFS))
    assert rq >= L, f"Rayleigh quotient {rq} < L={L}"

    # 3. Collatz-Wielandt pointwise inequalities L*h(x) <= (Th)(x) <= U*h(x) on [0, 1]
    assert min(bernstein_coeffs(poly_sub(Th, poly_scale(H_COEFFS, L)))) > 0, "Th - L*h not positive"
    assert min(bernstein_coeffs(poly_sub(poly_scale(H_COEFFS, U), Th))) > 0, "U*h - Th not positive"
    assert U - L <= Fraction(1, 10**12), f"Width {U - L} exceeds 1e-12"

    print(json.dumps({"interval": [f"{L.numerator}/{L.denominator}", f"{U.numerator}/{U.denominator}"]}))


if __name__ == "__main__":
    main()
