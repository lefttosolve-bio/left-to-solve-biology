"""Certified enclosure for the uniform K=1 NK-model growth constant lambda_1
(https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant).

Certifies in exact rational arithmetic (fractions.Fraction only, zero floats)
that 0.57166775290495 <= lambda_1 <= 0.57166775290502 (width 7e-14 <= 1e-12),
where lambda_1 is the largest eigenvalue of the integral operator
  (T g)(x) = int_0^1 F_2(x + y) g(y) dy   on L^2[0, 1],
with F_2(s) = s^2/2 on [0, 1] and F_2(s) = 1 - (2 - s)^2/2 on [1, 2].

Method:
  1. Compute exact polynomial action T(y^k)(x) for k = 0..18 and self-test each
     via the exact ODE/boundary characterization:
       (T y^k)'''(x) = -2 (1 - x)^k,
       (T y^k)(0) = 1/(2(k+3)), (T y^k)'(0) = 1/(k+2), (T y^k)''(0) = 1/(k+1).
  2. For an explicit degree-18 rational polynomial g(x), express g and T(g)
     (degree D = 21) in the Bernstein basis B_{i,D}(x) on [0, 1].
  3. Verify all Bernstein coefficients b_i of g are strictly positive (so g > 0
     on [0, 1]) and compute exact lo = min_i (bTg_i / b_i), hi = max_i (bTg_i / b_i).
     By Collatz-Wielandt / inner product with the strictly positive principal
     eigenfunction phi > 0 of the symmetric positive kernel F_2(x+y),
     lo <= lambda_1 <= hi.
  4. Cross-check the exact Rayleigh quotient <g, Tg>/<g, g> lies in [lo, hi].

Prints {"interval": ["0.57166775290495", "0.57166775290502"]} on its last line.
"""
import json
import math
from fractions import Fraction

SCALE = 10 ** 16
G_INTS = [
    2453521189434084,
    6804549001055404,
    5648972188375250,
    -5830892710539086,
    655012655977144,
    329385541804532,
    -41709310367062,
    -16523238913345,
    -3437041526264,
    1202475201903,
    -103175407628,
    70608153221,
    -99313093946,
    87197920474,
    -52114508885,
    19595308531,
    -3510944786,
    -166468076,
    128538534,
]


def poly_add(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(n)]


def poly_scale(a, s):
    return [c * s for c in a]


def poly_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return res


def poly_deriv(p):
    return [p[i] * i for i in range(1, len(p))]


def poly_inner(a, b):
    prod = poly_mul(a, b)
    return sum(c / (i + 1) for i, c in enumerate(prod))


def pow_1_minus_x(m):
    return [Fraction((-1) ** j * math.comb(m, j)) for j in range(m + 1)]


def T_monomial(k):
    p1 = poly_scale(poly_mul([Fraction(0), Fraction(0), Fraction(1, 2)], pow_1_minus_x(k + 1)), Fraction(1, k + 1))
    p2 = poly_scale(poly_mul([Fraction(0), Fraction(1)], pow_1_minus_x(k + 2)), Fraction(1, k + 2))
    p3 = poly_scale(pow_1_minus_x(k + 3), Fraction(1, 2 * (k + 3)))
    part1 = poly_add(poly_add(p1, p2), p3)

    def int_ym(m):
        q = [-c for c in pow_1_minus_x(m + 1)]
        q[0] += Fraction(1)
        return poly_scale(q, Fraction(1, m + 1))

    q1 = poly_mul([Fraction(-1), Fraction(2), Fraction(-1, 2)], int_ym(k))
    q2 = poly_mul([Fraction(2), Fraction(-1)], int_ym(k + 1))
    q3 = poly_scale(int_ym(k + 2), Fraction(-1, 2))
    part2 = poly_add(poly_add(q1, q2), q3)
    res = poly_add(part1, part2)

    # Exact ODE & boundary self-test uniquely certifying T(y^k)(x)
    d1 = poly_deriv(res)
    d2 = poly_deriv(d1)
    d3 = poly_deriv(d2)
    expected_d3 = poly_scale(pow_1_minus_x(k), Fraction(-2))
    while len(d3) < len(expected_d3):
        d3.append(Fraction(0))
    assert d3[: len(expected_d3)] == expected_d3 and all(c == 0 for c in d3[len(expected_d3) :])
    assert res[0] == Fraction(1, 2 * (k + 3))
    assert d1[0] == Fraction(1, k + 2)
    assert d2[0] == Fraction(1, k + 1)
    return res


def to_bernstein(p, deg):
    b = [Fraction(0)] * (deg + 1)
    for j, c in enumerate(p):
        if c == 0:
            continue
        cdj = math.comb(deg, j)
        for i in range(j, deg + 1):
            b[i] += c * Fraction(math.comb(i, j), cdj)
    return b


def enclosure():
    d = len(G_INTS) - 1
    g = [Fraction(v, SCALE) for v in G_INTS]
    Tm = [T_monomial(k) for k in range(d + 1)]

    Tg = [Fraction(0)] * (d + 4)
    for k, ck in enumerate(g):
        for j, t in enumerate(Tm[k]):
            Tg[j] += ck * t

    D = d + 3
    bg = to_bernstein(g, D)
    bTg = to_bernstein(Tg, D)
    assert all(c > 0 for c in bg), "test polynomial g must have strictly positive Bernstein coefficients"

    ratios = [bTg[i] / bg[i] for i in range(D + 1)]
    lo = min(ratios)
    hi = max(ratios)

    rq = poly_inner(g, Tg) / poly_inner(g, g)
    assert lo <= rq <= hi

    lo_str = "0.57166775290495"
    hi_str = "0.57166775290502"
    clo = Fraction(lo_str)
    chi = Fraction(hi_str)
    assert clo <= lo <= hi <= chi
    assert chi - clo <= Fraction(1, 10 ** 12)

    print(f"Verified T(y^k) for k=0..{d} via exact ODE and boundary conditions")
    print(f"Exact Bernstein Collatz-Wielandt bounds: width <= {chi - clo}")
    print(f"Rayleigh quotient check passed: lo <= <g, Tg>/<g, g> <= hi")
    print(f"Claimed enclosure: [{lo_str}, {hi_str}]")
    return lo_str, hi_str


lo_s, hi_s = enclosure()
print(json.dumps({"interval": [lo_s, hi_s]}))
