"""Exact minimum of a 34-leaf tanglegram. Python 3.12, standard library."""

import json
from itertools import combinations, product
from math import comb

N = 34
LEFT = [
    [[[[3, 0], [2, 1]], [[7, 4], [6, 5]]], [[[11, 9], [10, 8]], [[15, 12], [14, 13]]]],
    [
        [[[19, 16], [18, 17]], [[23, 20], [22, 21]]],
        [[[27, 25], [26, 24]], [[[33, 28], [31, 30]], [32, 29]]],
    ],
]
RIGHT = [
    [
        [[[28, 0], [20, 8]], [[24, 12], [16, 4]]],
        [[[29, 1], [17, 9]], [[[30, 5], 21], [25, 13]]],
    ],
    [
        [[[31, 10], [22, 6]], [[26, 2], [18, 14]]],
        [[[32, 15], [23, 7]], [[[33, 11], 19], [27, 3]]],
    ],
]
FRONT = 8
UPPER = list(range(1, FRONT))


def split(tree):
    branches = {}

    def visit(t, i):
        if type(t) is int:
            return {t}
        a, b = t
        x, y = visit(a, 2 * i), visit(b, 2 * i + 1)
        assert x.isdisjoint(y)
        branches[i] = (x, y)
        return x | y

    assert visit(tree, 1) == set(range(N))
    assert len(branches) == N - 1 and all(i in branches for i in UPPER)
    return branches


def coefficients(left, right):
    H = {}
    pairs = 0
    for i, (a, b) in left.items():
        for j, (c, d) in right.items():
            plus = len(a & c) * len(b & d)
            minus = len(a & d) * len(b & c)
            if i >= FRONT and j >= FRONT:
                assert plus + minus == 0
            H[i, j] = plus - minus
            pairs += plus + minus
    assert pairs == comb(N, 2)
    return H


def choices(free, matrix):
    # For each upper sign assignment on one side optimize every
    # remaining free vertex on the opposite side independently.
    for bits in product((-1, 1), repeat=len(UPPER)):
        signs = dict(zip(UPPER, bits))
        values = {j: sum(signs[i] * matrix[i, j] for i in UPPER) for j in free}
        yield (
            signs,
            sum(map(abs, values.values())),
            1 << sum(v == 0 for v in values.values()),
            {j: 1 if v >= 0 else -1 for j, v in values.items()},
        )


def layout(t, signs, i=1):
    if type(t) is int:
        return [t]
    a, b = layout(t[0], signs, 2 * i), layout(t[1], signs, 2 * i + 1)
    return a + b if signs[i] > 0 else b + a


def exact():
    left, right = split(LEFT), split(RIGHT)
    H = coefficients(left, right)
    X = list(choices(sorted(set(right) - set(UPPER)), H))
    Y = list(
        choices(sorted(set(left) - set(UPPER)), {(j, i): v for (i, j), v in H.items()})
    )
    terms = [(i, j, H[i, j]) for i in UPPER for j in UPPER if H[i, j]]
    best = -comb(N, 2) - 1
    ways = 0
    witness = None
    for x, a, u, lower_right in X:
        for y, b, v, lower_left in Y:
            score = a + b + sum(x[i] * y[j] * w for i, j, w in terms)
            if score > best:
                best, ways = score, 0
                witness = (x | lower_left, y | lower_right)
            if score == best:
                ways += u * v
    assert len(X) * len(Y) == 16384 and best == 69 and ways == 509952
    x, y = witness
    orders = [layout(LEFT, x), layout(RIGHT, y)]
    rank = {k: i for i, k in enumerate(orders[1])}
    minimum = sum(rank[i] > rank[j] for i, j in combinations(orders[0], 2))
    assert sorted(orders[0]) == sorted(orders[1]) == list(range(N))
    assert 2 * minimum + best == comb(N, 2)
    return minimum, ways, orders


def newick(t):
    return str(t) if type(t) is int else "(" + newick(t[0]) + "," + newick(t[1]) + ")"


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python with assertions enabled.")
    value, multiplicity, attaining = exact()
    print(
        json.dumps(
            {
                "L": newick(LEFT) + ";",
                "R": newick(RIGHT) + ";",
                "matching": list(range(N)),
                "layout": attaining,
                "ways": multiplicity,
            }
        )
    )
    print(json.dumps({"interval": [str(value), str(value)]}))
