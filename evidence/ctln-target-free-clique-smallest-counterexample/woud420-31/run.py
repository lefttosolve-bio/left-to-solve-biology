"""A sharp transition for uniform CTLNs and direct full-matrix checks."""

import json
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, lcm

# Descending coefficients, prime for irreducibility, weights in millionths.
# The quintic used in the search splits as (X^2-X+1)(X^3-X^2+2X-1).
AUX = (
    ((1, 0), 2, 1252984),
    ((1, -1, 1), 2, 482216 + 181661),
    ((1, -1, 2, -1), 2, 181661),
    ((1, -1, 3, -1), 5, 95649),
    ((1, -1, 3, -1, 1), 2, 68799),
    ((1, -2, 7, -8, 10, -5, 2), 3, 46223),
    ((1, -2, 7, -8, 11, -6, 2), 7, 68011),
    ((1, -2, 7, -8, 11, -6, 3), 5, 51483),
)
LOG_DEN = 10**12
GRID = 2**24


def irreducible(p, prime):
    assert prime in (2, 3, 5, 7) and p[0] == 1
    for h in range(1, (len(p) - 1) // 2 + 1):
        for middle in product(range(prime), repeat=h):
            rem = list(p)
            for i in range(len(p) - h):
                for j, c in enumerate(middle, 1):
                    rem[i + j] = (rem[i + j] - rem[i] * c) % prime
            if not any(rem[-h:]):
                return False
    return True


def norm_poly(p, x):
    # b^(2d) |p(x+i sqrt(u))|^2 in descending coefficients of u.
    d = len(p) - 1
    a, b = x.numerator, x.denominator
    q = [
        sum(
            v * comb(j, k) * a ** (j - k) * b ** (d - j + k)
            for j, v in enumerate(reversed(p))
            if j >= k
        )
        for k in range(d + 1)
    ]
    norm = [0] * (d + 1)
    for i, u in enumerate(q):
        for j, v in enumerate(q):
            if (i + j) % 2 == 0:
                norm[(i + j) // 2] += (-1) ** ((i - j) % 4 // 2) * u * v
    assert norm[-1] == b ** (2 * d)
    return norm[::-1], b ** (2 * d)


def log_floor(a, b):
    assert b <= a <= 2 * b
    n, d = a - b, a + b
    n2, d2 = n * n, d * d
    total = 0
    for j in range(1, 25, 2):
        total += (2 * LOG_DEN * n) // (j * d)
        n *= n2
        d *= d2
    return total


LOG_TWO = log_floor(2, 1)


def log_upper(a, b):
    assert a > 0 and b > 0
    shift = a.bit_length() - b.bit_length()
    if shift >= 0:
        b <<= shift
    else:
        a <<= -shift
    if a < b:
        a *= 2
        shift -= 1
    return log_floor(a, b) + 13 + shift * (LOG_TWO + (13 if shift > 0 else 0))


def vertical(x, weights, bound):
    data = [(*norm_poly(p, x), w) for p, w in weights]
    target = x * x + bound

    def cover(lo, hi):
        cost = 0
        for poly, b, w in data:
            a = c = poly[0]
            den = 1
            for v in poly[1:]:
                den *= GRID
                a, c = min(a * lo, a * hi) + v * den, max(c * lo, c * hi) + v * den
            cost += w * log_upper(c, b * den)
        if (
            2 * 10**6 * LOG_DEN * (lo * target.denominator - GRID * target.numerator)
            > cost * GRID * target.denominator
        ):
            return 1
        if hi - lo <= 1:
            raise ArithmeticError((x, lo, bound))
        mid = (lo + hi) // 2
        return cover(lo, mid) + cover(mid, hi)

    return cover(0, 64 * GRID)


def auxiliary():
    assert 2 * LOG_DEN * 9 < 25 * 3**25 * 8
    for p, prime, _ in AUX:
        assert irreducible(p, prime)
        assert sum(abs(v) for v in p) <= 64
        if len(p) == 5:
            assert not hurwitz(translate(p, F(3)))
        elif p != (1, 0):
            assert -3 * p[1] >= len(p) - 1
    tests = [
        (-3, -1474),
        (-F(7, 3), -1021),
        (-2, -819),
        (-1, -293),
        (-F(2, 3), -140),
        (-F(1, 3), -18),
        (F(1, 3), F(701, 5)),
    ]
    weights = [(p, w) for p, _, w in AUX]
    assert sum(w for p, w in weights) <= 3 * 10**6
    assert sum((len(p) - 1) * w for p, w in weights) <= 6 * 10**6
    for x, k in tests:
        bound = F(k, 100)
        pieces = vertical(F(x), weights, bound)
        print("H x", x, "strict lower", bound, "pieces", pieces)


def check_graph(N, d, regular):
    n = len(N)
    assert d > 0 and all(
        len(row) == len(set(row)) == d
        and i not in row
        and min(row) >= 0
        and max(row) < n
        for i, row in enumerate(N)
    )
    assert all(sum(j in row for row in N) == d for j in range(n)) == regular


def matrix(N):
    n = len(N)
    return [[int(j in row) for j in range(n)] for row in N]


def charpoly(A):
    n = len(A)
    U = [[int(i == j) for j in range(n)] for i in range(n)]
    traces = [0]
    coeff = [1]
    for k in range(1, n + 1):
        columns = list(zip(*U))
        U = [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in A]
        traces.append(sum(U[i][i] for i in range(n)))
        q, r = divmod(-sum(coeff[k - i] * traces[i] for i in range(1, k + 1)), k)
        assert r == 0
        coeff.append(q)
    return coeff


def multiply(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for j, x in enumerate(a):
        for i, y in enumerate(b):
            out[i + j] += x * y
    return out


def minors(a):
    n = len(a) - 1
    H = [
        [a[j] if 0 <= (j := 2 * k + 1 - i) <= n else 0 for k in range(n)]
        for i in range(n)
    ]
    prev = 1
    pivots = []
    for i in range(n):
        p = H[i][i]
        pivots.append(p)
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                H[j][k], r = divmod(p * H[j][k] - H[j][i] * H[i][k], prev)
                assert not r
        prev = p
    return pivots


def verify(N, eps, t):
    delta = (t - 1) * eps
    assert 0 < eps < delta / (1 + delta)
    n = len(N)
    D = lcm(eps.denominator, delta.denominator)
    A = [
        [
            -D if i == j else -D - int(D * delta) if j in row else -D + int(D * eps)
            for j in range(n)
        ]
        for i, row in enumerate(N)
    ]
    activity = F(-D, sum(A[0]))
    assert activity > 0 and all(sum(row) * activity == -D for row in A)
    p = charpoly(A)
    assert p[0] == 1 and p[1] == D * n and min(minors(p)) > 0
    print(
        "order",
        n,
        "weights",
        eps,
        delta,
        "activity",
        activity,
        "positive Hurwitz minors",
        n,
    )


def hurwitz(a):
    """Routh array with exact positive row rescalings."""
    n = len(a) - 1
    x = a[::2] + [0]
    y = a[1::2] + [0, 0]
    for j in range(n):
        if y[0] <= 0:
            return False
        if j == n - 1:
            return True
        b = [y[0] * x[k] - x[0] * y[k] for k in range(1, 1 + (n - j) // 2)]
        g = gcd(*b)
        if g > 1:
            b = [v // g for v in b]
        x, y = y, b + [0, 0]
    raise AssertionError


def translate(c, t):
    a, b = t.numerator, t.denominator
    n = len(c) - 1
    return [
        sum(
            comb(n - j, k - j) * x * a**j * b ** (k - j)
            for j, x in enumerate(c[: k + 1])
        )
        for k in range(n + 1)
    ]


def factors(n, a, max_c2, t):
    """Enumerate monic integer polynomials, including all trailing zeros."""
    found = set()
    u, v = t.numerator, t.denominator
    c = [1, -a]
    q = [1, n * v - u * a]
    powers = [u**j for j in range(n + 1)]
    mul = [
        [comb(n - j, k - j) * powers[j] * v ** (k - j) for j in range(k)]
        for k in range(n + 1)
    ]
    weights = [
        [comb((n + (n - k) % 2 - j) // 2, (k - j) // 2) for j in range(k + 1)]
        for k in range(n + 1)
    ]

    def dfs(k):
        if k > n:
            found.add(tuple(c))
            return
        start = sum(x * y for x, y in zip(c, mul[k]))
        scale = powers[k]
        if k == 2:
            upper = max_c2
        elif k == 3:
            upper = (q[1] * q[2] - 1 - start) // scale
        else:
            h = (n - k % 2) // 2
            j = k // 2
            limit = (
                (h - j + 1) * (j - 1) * q[k - 2] ** 2 // ((h - j + 2) * j * q[k - 4])
            )
            upper = (limit - start) // scale
        for choice in range((-start) // scale + 1, upper + 1):
            q.append(start + choice * scale)
            if hurwitz([x * y for x, y in zip(weights[k], q)]):
                c.append(choice)
                dfs(k + 1)
                c.pop()
            q.pop()

    if q[1] > 0:
        dfs(2)
    print("degree", n, "trace", a, "c2 <=", max_c2, "ratio", t, "survivors", len(found))
    return found


P = (1, -3, 13, -25, 48, -57, 58, -39, 20, -6, 1)
Q = (1, -3, 13, -25, 51, -63, 71, -52, 30, -10, 2)
R = (1, -3, 13, -25, 51, -63, 72, -53, 32, -11, 2)
F7 = (1, -2, 8, -10, 14, -9, 5, -1)
LO = F(313319157512, 10**11)
HI = LO + F(1, 10**11)


def obstructions():
    auxiliary()
    for h, a, b in [(7, 1, 3), (10, 2, 7), (13, 3, 11), (13, 4, 18)]:
        assert not factors(h, a, b, F(3))
    assert factors(10, 3, 13, F(3)) == {P, Q, R}
    assert hurwitz(translate(P, LO))
    assert not hurwitz(translate(P, HI))
    assert all(not hurwitz(translate(c, LO)) for c in (Q, R))
    print("critical ratio greater than", LO, "and at most", HI)


M21 = (
    663566,
    164428,
    698880,
    143508,
    280676,
    149772,
    17573,
    9509,
    8789,
    529553,
    527137,
    1049355,
    525395,
    70754,
    35466,
    10849,
    19537,
    576128,
    603200,
    43274,
    53346,
)


def new_graph():
    n = 21
    assert len(M21) == n and all(0 <= x < 1 << n for x in M21)
    N = [[j for j in range(n) if x >> j & 1] for x in M21]
    check_graph(N, 6, False)
    assert sum(i in N[j] for i, row in enumerate(N) for j in row) == 2

    sizes = (1, 1, 1, 3, 3, 2, 2, 2, 2, 2, 2)
    cell = [i for i, size in enumerate(sizes) for _ in range(size)]
    assert len(cell) == n
    counts = [[sum(cell[j] == k for j in row) for k in range(len(sizes))] for row in N]
    quotient = [counts[cell.index(i)] for i in range(len(sizes))]
    assert all(counts[i] == quotient[cell[i]] for i in range(n))
    assert max(map(max, quotient)) == 1
    assert charpoly(negative(quotient)) == multiply([1, 6], P)
    assert charpoly(negative(matrix(N))) == multiply([1, 6], multiply(P, P))

    # A single nonzero column proves the squarefree part does not annihilate -N.
    v = [0] * n
    for a in multiply([1, 6], P):
        v = [a * int(i == 3) - sum(v[j] for j in row) for i, row in enumerate(N)]
    assert any(v)
    print("21 vertices, quotient 11, fourth column of (6I-N)P(-N)", v)

    colors = [0] * n
    for _ in range(2):
        signatures = [
            (
                colors[i],
                tuple(sorted(colors[j] for j in row)),
                tuple(sorted(colors[j] for j, other in enumerate(N) if i in other)),
            )
            for i, row in enumerate(N)
        ]
        colors = [signatures.index(x) for x in signatures]
    assert len(set(colors)) == n
    return N


def negative(A):
    return [[-x for x in row] for row in A]


# Earlier order-22 example, woud420-30.
M22 = (
    (2, 0, 0, 1, 1, 7, 0),
    (0, 2, 6, 1, 1, 0, 2),
    (1, 0, 4, 1, 0, 6, 1),
    (0, 2, 0, 4, 5, 3, 0),
    (6, 0, 6, 0, 0, 0, 2),
    (0, 7, 1, 0, 0, 0, 5),
    (0, 0, 6, 3, 2, 4, 0),
)


def graph(masks, p, reads_root, root_reads):
    k = len(masks)
    assert all(len(row) == k and all(0 <= v < 1 << p for v in row) for row in masks)
    N = []
    for a in range(p):
        for i, row in enumerate(masks):
            sources = [
                k * ((a + h) % p) + j
                for j, v in enumerate(row)
                for h in range(p)
                if (v >> h) & 1
            ]
            if i in reads_root:
                sources.append(k * p)
            N.append(sources)
    turn = [(i + k) % (k * p) for i in range(k * p)]
    if root_reads:
        N.append([k * a + j for j in root_reads for a in range(p)])
        turn.append(k * p)
    assert sorted(turn) == list(range(len(N)))
    assert all(set(N[turn[i]]) == {turn[j] for j in row} for i, row in enumerate(N))
    return N


def examples():
    N = new_graph()
    verify(N, F(1, 4), F(3))
    verify(N, F(1, 4), LO)
    B = graph(M22, 3, [4], [0, 5])
    check_graph(B, 6, False)
    assert len(B) == 22
    assert charpoly(negative(matrix(B))) == multiply(
        [1, 6], multiply(F7, multiply(F7, F7))
    )
    verify(B, F(1, 4), F(33, 10))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    obstructions()
    examples()
    print(json.dumps({"interval": ["1", "1"]}))
