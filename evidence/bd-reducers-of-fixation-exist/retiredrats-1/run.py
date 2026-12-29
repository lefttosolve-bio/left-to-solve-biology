"""Exact fixation probabilities for K6 minus one edge, with one weight parameter."""
from fractions import Fraction
from math import comb, factorial, gcd
import json

A, B = 2, 4
N = A + B
STATES = [(i, j) for i in range(A + 1) for j in range(B + 1)
          if (i, j) not in ((0, 0), (A, B))]
INDEX = {s: k for k, s in enumerate(STATES)}
ORDER = len(STATES)


def determinant(matrix):
    """Bareiss elimination using integer row operations and exact divisions."""
    m = [row.copy() for row in matrix]
    sign = prev = 1
    for k in range(len(m) - 1):
        if not m[k][k]:
            ix = next((i for i in range(k + 1, len(m)) if m[i][k]), None)
            if ix is None:
                return 0
            m[k], m[ix] = m[ix], m[k]
            sign = -sign
        pivot = m[k][k]
        for i in range(k + 1, len(m)):
            factor = m[i][k]
            for j in range(k + 1, len(m)):
                num = m[i][j] * pivot - factor * m[k][j]
                value, rem = divmod(num, prev)
                assert rem == 0
                m[i][j] = value
        prev = pivot
    return sign * m[-1][-1]


def transitions(weight, fitness, i, j):
    u, v = weight.numerator, weight.denominator
    # In units of 1/(4*degree_b), these are the three directed replacement weights.
    ab, ba, bb = A*v + (B-1)*u, B*v, B*u
    return [((i + 1, j), fitness * (A - i) * j * ba),
            ((i, j + 1), fitness * (B - j) * (i * ab + j * bb)),
            ((i - 1, j), i * (B - j) * ba),
            ((i, j - 1), j * ((A - i) * ab + (B - j) * bb))]


def check_quotient():
    # Independent directed-replacement enumeration on all 64 labelled configurations.
    # For integer w both sides, after scaling by B*d_B, are affine in each of r and w.
    for w in (Fraction(1), Fraction(2), Fraction(14,27)):
        adj = [[0 if x==y or max(x,y)<A else w if min(x,y)>=A else 1
                for y in range(N)] for x in range(N)]
        degree = [sum(row) for row in adj]
        scale = B*(A*w.denominator + (B-1)*w.numerator)
        for r in (1, 2):
            for mask in range(1 << N):
                labels = [(mask >> x) & 1 for x in range(N)]
                i, j = sum(labels[:A]), sum(labels[A:])
                totals = {}
                for x in range(N):
                    for y in range(N):
                        if adj[x][y] and labels[x] != labels[y]:
                            df = labels[x] - labels[y]
                            dest = (i+df, j) if y < A else (i, j+df)
                            rate = Fraction(scale*adj[x][y], degree[x]) * (r if labels[x] else 1)
                            totals[dest] = totals.get(dest, 0) + rate
                assert totals == {dest: rate for dest, rate in transitions(w, r, i, j) if rate}


def determinants(w, r):
    """Return D=det M and S, the uniformly weighted sum of two Cramer numerators."""
    matrix = [[0] * ORDER for _ in STATES]
    rhs = [0] * ORDER
    for k, (i, j) in enumerate(STATES):
        for dest, rate in transitions(w, r, i, j):
            if rate == 0:
                continue
            matrix[k][k] += rate
            if dest == (A, B):
                rhs[k] += rate
            elif dest != (0, 0):
                matrix[k][INDEX[dest]] -= rate
    den = determinant(matrix)
    num = 0
    for state, count in [((1, 0), A), ((0, 1), B)]:
        col = INDEX[state]
        part = [row.copy() for row in matrix]
        for k in range(ORDER):
            part[k][col] = rhs[k]
        num += count * determinant(part)
    return den, num


def interpolate(values):
    """Newton's forward formula at 0,1,..., returning ascending integer coefficients."""
    coeffs = [Fraction(0)] * len(values)
    differences = list(values)
    basis = [1]
    for k in range(len(values)):
        c = Fraction(differences[0], factorial(k))
        for i, term in enumerate(basis):
            coeffs[i] += term * c
        basis = [x - k*y for x, y in zip([0]+basis, basis+[0])]
        differences = [b-a for a, b in zip(differences, differences[1:])]
    assert all(c.denominator == 1 for c in coeffs)
    return [int(c) for c in coeffs]


def polynomial_pair(weight):
    pairs = [determinants(weight, r) for r in range(ORDER + 1)]
    return [interpolate(values) for values in zip(*pairs)]


def divide_linear(poly, a, b):
    """Divide by a*x+b with rational coefficients and check zero remainder."""
    q = [Fraction(0)] * (len(poly) - 1)
    for k in range(len(q) - 1, -1, -1):
        high = q[k+1] if k+1 < len(q) else 0
        q[k] = Fraction(poly[k+1] - b*high, a)
    assert poly[0] == b*q[0]
    return q


def positive(poly):
    """A nonzero polynomial with nonnegative coefficients is positive on (0,infinity)."""
    return all(x >= 0 for x in poly) and any(x > 0 for x in poly)


def check_tangencies():
    # S(1,w)=D(1,w) expresses the neutral value 1/6. D and S have degree
    # <= ORDER separately in r and w (integer weights here have v=1).
    values = []
    for w in range(ORDER + 1):
        d, s = polynomial_pair(Fraction(w))
        assert sum(d) == sum(s)
        derivative_difference = sum(i*(x-y) for i, (x,y) in enumerate(zip(d,s)))
        values.append(5*sum(d) + 2*derivative_difference)
    q = interpolate(values)
    for a, b in [(1, -2), (3, -2), (27, -14)]:
        q = divide_linear(q, a, b)
    assert positive(q) or positive([-x for x in q])


def certify(weight):
    d, s = polynomial_pair(weight)
    assert positive(d)
    # Gap numerator after multiplication by 6*D*(1+r+...+r^5).
    gap = [0] * (len(d) + N - 1)
    for i, (den, num) in enumerate(zip(d, s)):
        gap[i+N-1] += N*den
        for j in range(N):
            gap[i+j] -= num
    q = divide_linear(divide_linear(gap, 1, -1), 1, -1)
    # On 0<r<1 set r=t/(1+t) and clear (1+t)^degree. On r>1 set r=1+t.
    degree = len(q) - 1
    below = [sum(q[i] * comb(degree-i, k-i) for i in range(k+1))
             for k in range(degree+1)]
    above = [sum(q[i] * comb(i, k) for i in range(k, degree+1))
             for k in range(degree+1)]
    assert positive(below) and positive(above)
    # Print the exact rational function as two integer coefficient arrays;
    # ascending powers of fitness, numerator followed by denominator.
    den = [N*x for x in d]
    common = gcd(*s, *den)
    return ([x//common for x in s], [x//common for x in den])


if __name__ == "__main__":
    check_quotient()
    check_tangencies()
    for weight in (Fraction(2), Fraction(14, 27)):
        num, den = certify(weight)
        print(json.dumps({"within_clique_weight": str(weight),
                          "fixation_numerator": num, "fixation_denominator": den}))
    print(json.dumps({"interval": ["1", "1"]}))
