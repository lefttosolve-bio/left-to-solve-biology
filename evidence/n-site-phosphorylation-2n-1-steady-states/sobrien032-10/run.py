"""Exact Descartes isolation and restricted-Jacobian certificate for one network."""

import json
from fractions import Fraction as F
from itertools import pairwise
from math import comb, gcd, lcm


# These exponents specify all six rates per site. See rate_constants and README.md.
P_EXP = (0, 188, 380, 540, 700, 828, 956, 1052, 1148, 1212, 1276, 1308, 1340, 1340, 1346)
G_EXP = (-192, -16, 160, 304, 448, 560, 672, 752, 832, 880, 928, 944, 960, 960)
T_EXP = (-206, -22, 146, 298, 434, 554, 658, 746, 818, 874, 914, 938, 946)
F_TOTAL = F(2) ** 412
E_TOTAL = F(999999, 1000000) * F_TOTAL
S_TOTAL = 2 * F_TOTAL
ROOT_BITS = 256


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rate_constants():
    p, g, t = ([F(2) ** k for k in exponents] for exponents in (P_EXP, G_EXP, T_EXP))
    n = len(g)
    check(len(p) == n + 1 and len(t) == n - 1, "incomplete witness table")
    a = [gi - prev for gi, prev in zip(g, [0] + t)]
    b = [gi - cur for gi, cur in zip(g, t + [0])]
    rates = []
    for i in range(n):
        binding = 2 * a[i] * b[i]
        # Kinase on/off/cat, then phosphatase on/off/cat for the reverse step.
        rates.append((binding / p[i], b[i], b[i], binding / p[i + 1], a[i], a[i]))
    check(all(k > 0 for site in rates for k in site), "nonpositive rate")
    check(min(E_TOTAL, F_TOTAL, S_TOTAL) > 0, "nonpositive total")
    return rates


# Polynomials are in ascending order of degree.
def add(p, q):
    result = [0] * max(len(p), len(q))
    for terms in (p, q):
        for i, value in enumerate(terms):
            result[i] += value
    return result


def scale(p, scalar):
    return [scalar * value for value in p]


def multiply(p, q):
    result = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i + j] += a * b
    return result


def evaluate(p, x):
    value = p[-1]
    for coefficient in reversed(p[:-1]):
        value = x * value + coefficient
    return value


def primitive(p):
    common = lcm(*(c.denominator for c in p))
    integers = [c.numerator * (common // c.denominator) for c in p]
    content = gcd(*integers)
    check(content > 0 and integers[-1] != 0, "unexpected degree")
    return [c // content for c in integers]


def reduce_rates(rates):
    kinase, phosphatase, p = [], [], [F(1)]
    for kon, koff, kcat, lon, loff, lcat in rates:
        K = (koff + kcat) / kon
        L = (loff + lcat) / lon
        kinase.append(K)
        phosphatase.append(L)
        p.append(p[-1] * kcat * L / (lcat * K))
    a = [v / K for v, K in zip(p[:-1], kinase)]
    beta = [v / L for v, L in zip(p[1:], phosphatase)]
    b = [0] + beta
    r = E_TOTAL / F_TOTAL
    h = add(scale(b, r), [0] + scale(a, -1))  # H = rB - uA
    d = add(b, scale(a, -1))                  # D = B - A
    linear = [-r, 1]
    q = add(multiply(multiply(linear, p), d),
            scale(multiply(multiply(linear, add(a, beta)), h), F_TOTAL))
    q = add(q, scale(multiply(h, d), -S_TOTAL))
    gap = evaluate(d, r)
    check(gap != 0 and evaluate(h, r) == r * gap, "exceptional enzyme ratio")
    return kinase, phosphatase, p, b, h, d, primitive(q)


def sign(x):
    return (x > 0) - (x < 0)


def variations(coefficients):
    signs = [sign(c) for c in coefficients if c]
    return sum(x != y for x, y in pairwise(signs))


def shift_one(p):
    """Coefficients of p(1+x), from the binomial theorem."""
    return [sum(p[j] * comb(j, i) for j in range(i, len(p))) for i in range(len(p))]


def isolate(q):
    """Descartes bisection on (0, R), including a check at every split point."""
    degree = len(q) - 1
    # R strictly exceeds the Cauchy bound 1 + max |q_i/q_d|.
    bound = 2 + max(abs(c) // abs(q[-1]) for c in q[:-1])
    initial = [c * bound ** i for i, c in enumerate(q)]
    check(q[0] != 0 and sum(initial) != 0, "root at initial endpoint")
    pending = [(F(0), F(bound), initial)]
    isolated = []
    while pending:
        lo, hi, p = pending.pop()
        # p(x) is a positive multiple of Q(lo + (hi-lo)x).
        # In (1+t)^degree p(1/(1+t)), t > 0 parametrizes 0 < x < 1.
        count_bound = variations(shift_one(p[::-1]))
        if count_bound == 0:
            continue
        if count_bound == 1:
            isolated.append((lo, hi))
            continue
        mid = (lo + hi) / 2
        left = [v << (degree - i) for i, v in enumerate(p)]
        right = shift_one(left)
        check(right[0] != 0, "unexpected root at a Descartes split point")
        pending.extend(((mid, hi, right), (lo, mid, left)))
    # An independent global upper bound counts positive roots with multiplicity.
    check(len(isolated) == variations(q), "global Descartes bound did not match")
    return sorted(isolated)


def sign_at(q, x):
    """Sign of denominator(x)^degree times Q(x), using integer Horner evaluation."""
    a, b = x.as_integer_ratio()
    value, power = q[-1], b
    for c in reversed(q[:-1]):
        value = value * a + power * c
        power *= b
    return sign(value)


def refine(q, lo, hi):
    left_sign = sign_at(q, lo)
    check(left_sign * sign_at(q, hi) == -1, "isolating endpoints must change sign")
    while lo == 0 or (hi - lo) * (1 << ROOT_BITS) > lo:
        mid = (lo + hi) / 2
        mid_sign = sign_at(q, mid)
        if mid_sign == 0:
            return Box(mid)
        if mid_sign == left_sign:
            lo = mid
        else:
            hi = mid
    return Box(lo, hi)


class Box:
    """Closed rational interval. Operations use exact endpoints without rounding."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        check(self.lo <= self.hi, "reversed interval")

    @staticmethod
    def of(x):
        return x if isinstance(x, Box) else Box(x)

    def __add__(self, other):
        other = Box.of(other)
        return Box(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-Box.of(other))

    def __mul__(self, other):
        other = Box.of(other)
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return Box(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = Box.of(other)
        check(other.lo > 0 or other.hi < 0, "division interval meets zero")
        return self * Box(1 / other.hi, 1 / other.lo)

    def contains(self, x):
        return self.lo <= x <= self.hi

    def strict_sign(self):
        check(not self.contains(0), "uncertified interval sign")
        return sign(self.lo)


def determinant(matrix):
    (a, b, c), (d, e, f), (g, h, i) = matrix
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def certify_state(u, s0, rates, kinase, phosphatase, p, b):
    f = Box(F_TOTAL) / (1 + s0 * evaluate(b, u))
    e = u * f
    substrates = []
    power = Box(1)
    for coefficient in p:
        substrates.append(s0 * coefficient * power)
        power = power * u
    c = [substrates[i] * e / K for i, K in enumerate(kinase)]
    d = [substrates[i + 1] * f / L for i, L in enumerate(phosphatase)]
    check(all(x.lo > 0 for x in [e, f] + substrates + c + d), "concentration sign")

    for i, (kon, koff, kcat, lon, loff, lcat) in enumerate(rates):
        check((kon * substrates[i] * e - (koff + kcat) * c[i]).contains(0), "ES balance")
        check((lon * substrates[i + 1] * f - (loff + lcat) * d[i]).contains(0), "FS balance")
        check((kcat * c[i] - lcat * d[i]).contains(0), "catalytic flux balance")

    sum_c, sum_d = sum(c), sum(d)
    complexes = sum_c + sum_d
    check((e + sum_c).contains(E_TOTAL) and (f + sum_d).contains(F_TOTAL)
          and (sum(substrates) + complexes).contains(S_TOTAL), "conservation totals")

    # Differentiate the three totals on the kinetic steady-state manifold.
    # Columns refer to log(s0), log(f), log(u). Monomial derivatives multiply
    # the concentration by the corresponding exponent. See the rank proof.
    w_c = sum(j * x for j, x in enumerate(c, 1))
    w_d = sum(j * x for j, x in enumerate(d, 1))
    w_s = sum(j * x for j, x in enumerate(substrates))
    matrix = ((sum_c, Box(E_TOTAL), e + w_c),
              (sum_d, Box(F_TOTAL), w_d),
              (Box(S_TOTAL), complexes, w_s + w_c + w_d))
    return determinant(matrix).strict_sign()


def main():
    rates = rate_constants()
    kinase, phosphatase, p, b, h, d, q = reduce_rates(rates)
    n, r = len(rates), E_TOTAL / F_TOTAL
    check(len(q) - 1 == 2 * n + 1, "degree of Q")
    isolated = isolate(q)
    derivative = [i * q[i] for i in range(1, len(q))]
    print(f"n={n}, degree(Q)={len(q)-1}, positive roots={len(isolated)}, "
          f"sign(B(r)-A(r))={sign(evaluate(d, r)):+d}")
    certified = 0
    for j, (lo, hi) in enumerate(isolated, 1):
        u = refine(q, lo, hi)
        check(u.lo > 0, "root must be positive")
        difference, H, D = u - r, evaluate(h, u), evaluate(d, u)
        sign_u, sign_h, sign_d = (v.strict_sign() for v in (difference, H, D))
        slope = evaluate(derivative, u).strict_sign()
        status = "inadmissible"
        if sign_u == sign_h:
            check(sign_h == sign_d, "sign of the conservation denominator")
            jac_sign = certify_state(u, difference / H, rates, kinase, phosphatase, p, b)
            check(jac_sign == -slope * sign_d, "Jacobian sign disagrees with Q'/D")
            status = f"admissible, sign(det J_tot)={jac_sign:+d}"
            certified += 1
        print(f"root {j}: [{u.lo}, {u.hi}], signs(u-r,H,D)=({sign_u:+d},{sign_h:+d},{sign_d:+d}), "
              f"sign(Q')={slope:+d}, {status}")
    print(json.dumps({"interval": [str(certified), str(certified)]}))


if __name__ == "__main__":
    main()
