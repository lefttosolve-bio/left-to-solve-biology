"""Finite ESS certificate on 28 strategies. No external data."""

if not __debug__:
    raise SystemExit(1)

from functools import cache
from itertools import combinations, permutations
from math import comb, factorial
import json

N = 28
M = 1000000
CELLS = tuple((r, c) for c in range(7) for r in range(4))


def entry(x, y):
    return int(x == y) - M * ((x[0] == y[0]) + (x[1] == y[1]))


A = tuple(tuple(entry(x, y) for y in CELLS) for x in CELLS)


def representatives():
    # Three two-cell columns connecting all four rows, plus four singletons.
    single = (1, 2, 4, 8)
    edges = [a + b for a, b in combinations(single, 2)]
    for a, b, c in combinations(edges, 3):
        if a | b | c != 15:
            continue
        yield single + (a, b, c)


def mask_of(cols):
    return sum(col << (4 * j) for j, col in enumerate(cols))


def verify(mask):
    assert 0 < mask < (1 << N) and mask.bit_count() == 10
    s = [j for j in range(N) if mask & (1 << j)]
    b = s.pop()
    # Tangent coordinates relative to e_b. Augment -E' A E by E' A e_b.
    rows = [
        [A[i][b] - A[b][b] + A[b][j] - A[i][j] for j in s] + [A[i][b] - A[b][b]]
        for i in s
    ]
    size = len(s)
    # Bareiss elimination. The current diagonal pivot is a leading minor.
    det = 1
    for k, pivot_row in enumerate(rows):
        pivot = pivot_row[k]
        assert pivot > 0
        # Symmetry supplies the multiplier from the upper triangle.
        # Update that triangle and the augmented column only.
        for i in range(k + 1, size):
            row = rows[i]
            factor = pivot_row[i]
            for j in range(i, size + 1):
                row[j], rem = divmod(pivot * row[j] - factor * pivot_row[j], det)
                assert rem == 0
        det = pivot

    # Recover det times the stationary distribution.
    z = [0] * N
    for k in reversed(range(size)):
        row = rows[k]
        rhs = det * row[-1] - sum(row[j] * z[s[j]] for j in range(k + 1, size))
        z[s[k]], rem = divmod(rhs, row[k])
        assert rem == 0
    z[b] = det - sum(z)
    assert sum(z) == det and min(z) >= 0
    assert all((z[i] > 0) == bool(mask & (1 << i)) for i in range(N))
    s.append(b)
    pay = [sum(row[j] * z[j] for j in s) for row in A]
    for i, value in enumerate(pay):
        if z[i]:
            assert value == pay[b]
        else:
            assert value < pay[b]


def lower():
    assert len(CELLS) == len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert M == 1000**2 and 11 * 28 < 1000
    # The adjacent transpositions generate all column permutations.
    for c in range(6):
        perm = [CELLS.index((r, j + (j == c) - (j == c + 1))) for r, j in CELLS]
        assert sorted(perm) == list(range(N))
        assert all(A[i][j] == A[perm[i]][perm[j]] for i in range(N) for j in range(N))
    masks = set()
    for cols in representatives():
        verify(mask_of(cols))
        for order in permutations(cols):
            mask = mask_of(order)
            assert mask.bit_count() == 10 and mask not in masks
            masks.add(mask)
    return len(masks)


@cache
def weight(p, s):
    assert 0 < s < N - p
    return factorial(N) // factorial(p + s) * factorial(s)


def allocate(m, e, z, leaf):
    # t counts vertices of degree two. Then 2e-2t have degree one.
    lo = max(0, 2 * e - m)
    hi = min(e - leaf, e - int(0 < e <= 2))

    def value(t):
        return (m - 2 * e + t) * z[0] + (2 * e - 2 * t) * z[1] + t * z[2]

    return max(value(lo), value(hi))


def ordered(p, m, b):
    w = tuple(weight(p, s) for s in range(2, min(N - 1 - p, m) + 1))
    return count(w, m, b)


@cache
def count(w, m, b):
    # w[s-2] is the current weight of a size-s member.
    # The b singleton witnesses contribute no weight.
    if not w or m < 2:
        return (0,)
    # For sums over ALL vertex links divide by the multiplicity.
    assert all(x % s == 0 for s, x in enumerate(w[1:], 3))
    scaled = tuple(x // s for s, x in enumerate(w[1:], 3))
    rows = []
    for j in range(3):
        r = max(0, m - 1 - j)
        rows.append(count(scaled[:max(0, r - 1)], r, j))
    scores = [max(row) for row in rows]
    priced = {}
    if scaled and m <= 16:
        for i in range(1, 7):
            price = scaled[0] * i // 6
            priced[price] = [
                max(x - price * t for t, x in enumerate(row)) for row in rows
            ]

    out = []
    for e in range(min(m - int(b > 0), comb(m, 2)) + 1):
        leaf = int(e > 0 and b > 0)
        best = allocate(m, e, scores, leaf)
        # At most 2m - 2e triples, each counted in three links.
        for price, z in priced.items():
            best = min(best, allocate(m, e, z, leaf) + price * 6 * (m - e))
        h = max(0, e + b - 2)
        if h and m <= 16:
            k = m - h
            initial = count(w[:k - 1], k, b)[0]
            # One link per group. Shift the weights without dividing.
            entering = max(count(w[1:k - 1], k - 1, 1))
            best = min(best, initial + h * entering)
        out.append(e * w[0] + best)
    return tuple(out)


def split(p, m, e, f):
    # One forbidden graph with f edges, maximum degree two.
    # Price its incidences, keeping the actual degrees separate.
    scores = []
    prices = {0}
    for j in range(3):
        row = []
        for k in range(min(f, 2, m - 1 - j) + 1):
            r = m - 1 - j - k
            row.append(max(ordered(p + 1, r, j) if j else general(p + 1, r)))
        scores.append(row)
        for a, b in combinations(range(len(row)), 2):
            prices.add((row[b] - row[a]) // (b - a))

    def bound(price):
        z = [max(x - price * k for k, x in enumerate(row)) for row in scores]
        return 2 * f * price + allocate(m, e, z, 0)

    return min(map(bound, prices))


def triples(row):
    # Seventeen vertices, no pairs. Each link has at most 16 pairs.
    assert len(row) == 17
    top = row[16]
    two = 15 * top + 2 * row[15]
    # For deficit >= 5, the chord bound is no larger.
    assert top >= row[0] and 17 * top * 16 - 5 * (top - row[0]) <= 16 * two
    assert all(16 * x <= k * top + (16 - k) * row[0] for k, x in enumerate(row))
    return two


@cache
def general(p, m, f=0):
    if m < 2 or p >= N - 2:
        return (0,)
    out = []
    for e in range(min(m, comb(m, 2) - f) + 1):
        if f:
            extra = split(p, m, e, f)
        elif (p, m, e) == (11, 17, 0):
            extra = triples(general(12, 16))
        else:
            # At depth 12 keep the e pairs in links of isolated vertices.
            keep = e if p == 12 and m == 16 and e < m else 0
            scores = [max(general(p + 1, m - 1, keep))]
            scores += [max(ordered(p + 1, max(0, m - 1 - j), j)) for j in (1, 2)]
            extra = allocate(m, e, scores, 0)
        out.append(e * weight(p, 2) + extra)
    return tuple(out)


def upper():
    cases = (max(general(0, N)) // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert cases == (10214257, 5037650, 2457762)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo == 16 * factorial(7) == 80640 and lo**24 > 15120**N
    assert lo <= hi and 100 * hi < 26 * comb(N, 14)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
