#!/usr/bin/env python3
"""Exact existence certificate for bd-reducers-of-fixation-exist."""

import json
from fractions import Fraction
from itertools import product, zip_longest
from math import comb, factorial, gcd, lcm


# Vertex order A0,A1,B0,B1. Rows are parents, columns are replacement sites.
WEIGHTS = (
    (0, 3, 15, 15),
    (3, 0, 15, 15),
    (15, 15, 0, 25),
    (15, 15, 25, 0),
)
N = len(WEIGHTS)
EXTINCT = (0, 0)
FIXED = (2, 2)


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def counts(mask):
    return (mask & 3).bit_count(), (mask >> 2).bit_count()


def reduced_chain():
    """Return the non-holding rates c0+c1*r and verify every labeled state."""
    check(all(WEIGHTS[i][i] == 0 for i in range(N)), "unexpected self-edge")
    check(all(WEIGHTS[i][j] == WEIGHTS[j][i] > 0
              for i in range(N) for j in range(i)), "invalid complete graph")
    replacement = [[Fraction(w, sum(row)) for w in row] for row in WEIGHTS]
    scale = lcm(*(p.denominator for row in replacement for p in row))
    units = [[int(p * scale) for p in row] for row in replacement]
    within_a, a_to_b = units[0][1], units[0][2]
    within_b, b_to_a = units[2][3], units[2][0]
    rates = {}
    for i, j in product(range(3), repeat=2):
        transitions = {
            (i + 1, j): (0, (2 - i) * (i * within_a + j * b_to_a)),
            (i - 1, j): (i * ((2 - i) * within_a + (2 - j) * b_to_a), 0),
            (i, j + 1): (0, (2 - j) * (j * within_b + i * a_to_b)),
            (i, j - 1): (j * ((2 - j) * within_b + (2 - i) * a_to_b), 0),
        }
        rates[i, j] = {t: pair for t, pair in transitions.items() if any(pair)}

    # Check strong lumpability by enumerating every directed replacement in all
    # 16 configurations. Self-transitions cancel from the absorption equations.
    for mask in range(1 << N):
        observed = {}
        for parent in range(N):
            mutant = (mask >> parent) & 1
            for child, rate in enumerate(units[parent]):
                if rate and ((mask >> child) & 1) != mutant:
                    dest = counts(mask ^ (1 << child))
                    observed.setdefault(dest, [0, 0])[mutant] += rate
        check({t: tuple(v) for t, v in observed.items()} == rates[counts(mask)],
              f"lumping mismatch at mask {mask}")
    return rates


def determinant(matrix):
    """Bareiss integer elimination with row pivoting and checked exact division."""
    rows = [row[:] for row in matrix]
    size = len(rows)
    sign = previous = 1
    for k in range(size - 1):
        pivot_row = next((i for i in range(k, size) if rows[i][k]), None)
        if pivot_row is None:
            return 0
        if pivot_row != k:
            rows[k], rows[pivot_row] = rows[pivot_row], rows[k]
            sign = -sign
        pivot = rows[k][k]
        for i in range(k + 1, size):
            for j in range(k + 1, size):
                value = pivot * rows[i][j] - rows[i][k] * rows[k][j]
                rows[i][j], remainder = divmod(value, previous)
                check(remainder == 0, "inexact Bareiss division")
            rows[i][k] = 0
        previous = pivot
    return sign * rows[-1][-1]


def multiply(a, b):
    """Multiply integer polynomials given in ascending order of degree."""
    result = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    return result


def interpolate_integers(values):
    """Recover an integer polynomial from its values at 0,1,...,degree."""
    result = [0] * len(values)
    falling = [1]
    differences = values[:]
    for k in range(len(values)):
        coefficient, remainder = divmod(differences[0], factorial(k))
        check(remainder == 0, "nonintegral Newton coefficient")
        for j, a in enumerate(falling):
            result[j] += coefficient * a
        differences = [b - a for a, b in zip(differences, differences[1:])]
        falling = multiply(falling, [-k, 1])
    return result


def fixation_polynomials(rates):
    """Compute P/(N Q) by Cramer's rule, then remove the common scalar."""
    states = sorted(set(rates) - {EXTINCT, FIXED})
    index = {s: i for i, s in enumerate(states)}
    size = len(states)
    check(size == 7, "wrong quotient size")
    singletons = [counts(1 << i) for i in range(N)]
    numerator_values, denominator_values = [], []
    for r in range(size + 1):
        matrix = [[0] * size for _ in states]
        rhs = [0] * size
        for i, state in enumerate(states):
            for dest, (c0, c1) in rates[state].items():
                weight = c0 + c1 * r
                matrix[i][i] += weight
                if dest == FIXED:
                    rhs[i] += weight
                elif dest != EXTINCT:
                    matrix[i][index[dest]] -= weight
        denominator_values.append(N * determinant(matrix))
        numerator = 0
        for start in set(singletons):
            column = index[start]
            replaced = [row[:] for row in matrix]
            for i, value in enumerate(rhs):
                replaced[i][column] = value
            numerator += singletons.count(start) * determinant(replaced)
        numerator_values.append(numerator)
    # Each determinant has seven rows of affine entries, including any
    # replacement column. Eight integer evaluations determine it identically.
    num = interpolate_integers(numerator_values)
    den = interpolate_integers(denominator_values)
    content = gcd(*num, *den)
    check(content > 0, "zero polynomial pair")
    return [v // content for v in num], [v // content for v in den]


def evaluate(poly, x):
    value = 0
    for coefficient in reversed(poly):
        value = value * x + coefficient
    return value


def full_fixation(r):
    """Solve (I - transition)h=b on all 14 transient masks with Fraction."""
    full = (1 << N) - 1
    size = full - 1
    rows = []
    for mask in range(1, full):
        row = [Fraction(0)] * (size + 1)
        row[mask - 1] = Fraction(1)
        fitness = [r if mask & (1 << i) else Fraction(1) for i in range(N)]
        total = sum(fitness)
        for parent, edges in enumerate(WEIGHTS):
            for child, w in enumerate(edges):
                if w == 0:
                    continue
                probability = (fitness[parent] / total) * Fraction(w, sum(edges))
                if mask & (1 << parent):
                    dest = mask | (1 << child)
                else:
                    dest = mask & ~(1 << child)
                if dest == full:
                    row[-1] += probability
                elif dest:
                    row[dest - 1] -= probability  # includes holding events
        rows.append(row)
    for k in range(size):
        pivot = rows[k][k]
        check(pivot != 0, "singular leading pivot in full chain")
        for i in range(k + 1, size):
            if rows[i][k]:
                factor = rows[i][k] / pivot
                for j in range(k, size + 1):
                    rows[i][j] -= factor * rows[k][j]
    h = [Fraction(0)] * size
    for k in reversed(range(size)):
        row = rows[k]
        h[k] = (row[-1] - sum(row[j] * h[j] for j in range(k + 1, size))) / row[k]
    return sum(h[(1 << i) - 1] for i in range(N)) / N


def certify(num, den):
    # Uniform neutral fixation and equality of the two first derivatives.
    check(all(a > 0 for a in den), "denominator positivity failed")
    a, b = sum(num), sum(den)
    check(N * a == b, "wrong neutral fixation")
    ap = sum(i * x for i, x in enumerate(num))
    bp = sum(i * x for i, x in enumerate(den))
    check(Fraction(ap * b - a * bp, b * b) == Fraction(N - 1, 2 * N),
          "neutral tangency failed")

    # Cross-multiply Phi0=r^3/(1+r+r^2+r^3) and PhiG=num/den.
    left = [0] * (N - 1) + den
    right = multiply([1] * N, num)
    gap = [x - y for x, y in zip_longest(left, right, fillvalue=0)]
    positive = [1, 0, 7]
    factored = multiply(multiply([0, 0, 0, 6], [1, -2, 1]), multiply([1, 1], positive))
    check(gap == factored + [0] * (len(gap) - len(factored)), "gap identity failed")

    # t=r/(1+r). The degree-2 Bernstein coefficients of
    # (1-t)^2 * positive(t/(1-t)) are positive[i]/binom(2,i).
    bernstein = [Fraction(c, comb(2, i)) for i, c in enumerate(positive)]
    check(all(c >= 0 for c in bernstein) and any(c > 0 for c in bernstein),
          "Bernstein positivity failed")


def main():
    num, den = fixation_polynomials(reduced_chain())
    certify(num, den)
    # Full-chain degree <= 14 after clearing the total fitness in each row.
    # The cross-product with our degree-7 answer has degree <= 21.
    # These 23 distinct *exact* evaluations also determine the identity.
    points = {Fraction(1)} | {Fraction(k, 12) for k in range(1, 12)}
    points |= {Fraction(12, k) for k in range(1, 12)}
    check(len(points) > 21, "insufficient full-chain checks")
    for r in sorted(points):
        check(full_fixation(r) == evaluate(num, r) / evaluate(den, r),
              f"full-chain mismatch at r={r}")
    print("Phi_G(r) = numerator/denominator (coefficients in ascending powers of r)")
    print(json.dumps({"numerator": num, "denominator": den}))
    print("Neutral slope 3/8. Gap = 6*r^3*(r-1)^2*(1+7*r^2)/((1+r^2)*denominator).")
    print(f"Checked all 16 masks and {len(points)} exact full-chain evaluations.")
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    main()
