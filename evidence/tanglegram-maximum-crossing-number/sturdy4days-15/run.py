"""Exact minimum of a 33-leaf tanglegram. Python 3.12, standard library."""

import json
from itertools import combinations, product
from math import comb

N = 33
LEFT = [
    [[[2, 0], 1], [[[8, 4], 5], [[7, 3], 6]]],
    [
        [[[11, 9], 10], [[17, [15, 12]], [16, [14, 13]]]],
        [
            [[23, [21, 18]], [[22, 20], 19]],
            [[[26, 24], 25], [[32, [29, 28]], [31, [30, 27]]]],
        ],
    ],
]
RIGHT = [
    [[27, [[18, 3], 12]], [[28, [[19, 4], 9]], [24, [13, 0]]]],
    [
        [[[[29, 5], 14], 20], [[[30, 6], 10], [25, [[21, 1], 15]]]],
        [[26, [[22, 7], 11]], [[31, [16, 8]], [32, [[23, 2], 17]]]],
    ],
]
UPPER = [1, 2, 3, 6, 7, 15]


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
            if i not in UPPER and j not in UPPER:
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
    assert len(X) * len(Y) == 4096 and best == 68 and ways == 1544192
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
