"""A complete 5 by 7 tanglegram. Exact arithmetic, Python 3.12."""

import json
from itertools import combinations, product
from math import comb

N = 35
LEFT = [
    [[[6, [4, [3, 1]]], [5, [2, 0]]], [[[13, 7], 10], [12, [[11, 8], 9]]]],
    [
        [[[20, 15], 16], [19, [[18, 14], 17]]],
        [
            [[[27, 22], 23], [26, [[25, 21], 24]]],
            [[[[34, 29], 30], 32], [33, [31, 28]]],
        ],
    ],
]
RIGHT = [
    [[[28, 0], [[21, 7], 14]], [[[29, 1], 15], [22, 8]]],
    [
        [[[30, [16, 9]], [23, 2]], [[31, [17, 10]], [24, 3]]],
        [
            [[32, [18, 11]], [25, 4]],
            [[[33, 12], [26, [19, 5]]], [[34, 13], [27, [20, 6]]]],
        ],
    ],
]


def split(tree, groups):
    """The split at each internal vertex, and the vertices above the blocks."""
    branches = {}
    whole = set()
    upper = []

    def visit(t, i):
        if type(t) is int:
            return frozenset([t])
        a, b = t
        x, y = visit(a, 2 * i), visit(b, 2 * i + 1)
        assert x.isdisjoint(y)
        branches[i] = (x, y)
        z = x | y
        if z in groups:
            whole.add(z)
        if len(z) > len(groups[0]):
            upper.append(i)
        return z

    assert visit(tree, 1) == frozenset(range(N))
    assert whole == set(groups) and len(upper) == len(groups) - 1
    assert len(branches) == N - 1
    return branches, sorted(upper)


def coefficients(left, right, X, Y):
    H = {}
    pairs = 0
    for i, (a, b) in left.items():
        for j, (c, d) in right.items():
            plus = len(a & c) * len(b & d)
            minus = len(a & d) * len(b & c)
            if i not in X and j not in Y:
                assert plus + minus == 0
            if i in X and j in Y:
                assert plus == minus
            H[i, j] = plus - minus
            pairs += plus + minus
    assert pairs == comb(N, 2)
    return H


def optimize(upper, free, matrix):
    # Each component has its own simultaneous reversal. Fix its upper root
    # to +1, count both orientations, and recover one maximizing assignment.
    assert upper[0] == 1 and free
    best = -1
    ways = 0
    for bits in product((1, -1), repeat=len(upper) - 1):
        signs = dict(zip(upper, (1,) + bits))
        values = {j: sum(signs[i] * matrix[i, j] for i in upper) for j in free}
        score = sum(map(abs, values.values()))
        if score > best:
            best, ways = score, 0
            witness = signs, {j: 1 if v >= 0 else -1 for j, v in values.items()}
        if score == best:
            ways += 2 << sum(v == 0 for v in values.values())
    return best, ways, witness


def layout(t, signs, i=1):
    if type(t) is int:
        return [t]
    a, b = layout(t[0], signs, 2 * i), layout(t[1], signs, 2 * i + 1)
    return a + b if signs[i] > 0 else b + a


def exact():
    rows = [frozenset(range(7 * i, 7 * i + 7)) for i in range(5)]
    cols = [frozenset(range(j, N, 7)) for j in range(7)]
    left, X = split(LEFT, rows)
    right, Y = split(RIGHT, cols)
    H = coefficients(left, right, X, Y)
    a, u, (x, lower_right) = optimize(X, sorted(set(right) - set(Y)), H)
    b, v, (y, lower_left) = optimize(
        Y, sorted(set(left) - set(X)), {(j, i): w for (i, j), w in H.items()}
    )
    assert (a, u, b, v) == (34, 320, 41, 544)
    orders = [layout(LEFT, x | lower_left), layout(RIGHT, y | lower_right)]
    rank = {k: i for i, k in enumerate(orders[1])}
    minimum = sum(rank[i] > rank[j] for i, j in combinations(orders[0], 2))
    assert sorted(orders[0]) == sorted(orders[1]) == list(range(N))
    assert 2 * minimum + a + b == comb(N, 2)
    return minimum, u * v, orders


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
