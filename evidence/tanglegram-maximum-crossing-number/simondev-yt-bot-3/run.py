"""Exact crossing counts of two labelled tanglegrams built on complete grids."""
import json
from itertools import combinations, product
from math import comb
from functools import cache


TOP10 = (((0, 1), (2, (3, 4))), ((5, 6), (7, (8, 9))))
FOREST10 = [
   (((9, 0), (5, 3)), (((8, 2), (6, 1)), (7, 4))),
   (((9, 2), ((7, 1), (6, 4))), ((8, 3), (5, 0))),
   (((9, 2), ((7, 0), (5, 4))), ((8, 1), (6, 3))),
   (((9, 2), ((7, 1), (5, 3))), ((8, 4), (6, 0))),
   (((9, 0), (5, 2)), ((8, 4), ((7, 1), (6, 3)))),
   (((9, 3), ((7, 0), (6, 2))), ((8, 1), (5, 4))),
   (((9, 1), (6, 3)), (((8, 2), (5, 0)), (7, 4))),
   (((9, 0), (6, 4)), ((8, 3), ((7, 2), (5, 1)))),
   (((9, 1), (5, 4)), ((8, 3), ((7, 2), (6, 0)))),
   (((9, 3), ((7, 0), (6, 4))), ((8, 1), (5, 2))),
]
TOP13 = (((0, 1), (2, (3, 4))), ((5, (6, 7)), ((8, 9), (10, (11, 12)))))
FOREST13 = [
   ((((12, 0), (9, (5, 2))), (10, (7, 3))), ((11, 4), (8, (6, 1)))),
   (((12, (7, 0)), (8, 3)), (((11, 2), 6), ((10, 4), (9, (5, 1))))),
]


def graft(tree, f):
    if isinstance(tree, int):
        return f(tree)
    a, b = tree
    return graft(a, f), graft(b, f)


def leaves(tree):
    if isinstance(tree, int):
        return (tree,)
    a, b = tree
    return leaves(a) + leaves(b)


def orders(tree):
    if isinstance(tree, int):
        yield (tree,)
        return
    a, b = tree
    for x, y in product(orders(a), orders(b)):
        yield x + y
        yield y + x


def optimal_order(tree, position):
    if isinstance(tree, int):
        return 0, (tree,)
    a, b = tree
    ca, x = optimal_order(a, position)
    cb, y = optimal_order(b, position)
    xy = sum(position[i] > position[j] for i in x for j in y)
    yx = len(x) * len(y) - xy
    if xy <= yx:
        return ca + cb + xy, x + y
    return ca + cb + yx, y + x


def choose(top, forest):
    """Optimize all trees in a forest against one common order."""
    labels = sorted(leaves(top))
    assert labels == list(range(len(labels)))
    assert all(sorted(leaves(t)) == labels for t in forest)
    best = None
    for order in orders(top):
        position = {x: i for i, x in enumerate(order)}
        costs, inner = zip(*(optimal_order(t, position) for t in forest))
        candidate = sum(costs), order, inner
        if best is None or candidate < best:
            best = candidate
    return best


def newick(tree):
    if isinstance(tree, int):
        return str(tree)
    a, b = tree
    return "(" + newick(a) + "," + newick(b) + ")"


def check(row_tree, column_tree, by_row, by_column):
    m, n = len(by_row), len(by_column)
    row_cost, columns, row_orders = choose(column_tree, by_row)
    column_cost, rows, column_orders = choose(row_tree, by_column)
    fixed = comb(m, 2) * comb(n, 2)
    minimum = fixed + row_cost + column_cost
    left = graft(row_tree, lambda i: graft(by_row[i], lambda j: n * i + j))
    right = graft(column_tree, lambda j: graft(by_column[j], lambda i: n * i + j))
    ids = list(range(m * n))
    assert sorted(leaves(left)) == sorted(leaves(right)) == ids
    L = [n * i + j for i in rows for j in row_orders[i]]
    R = [n * i + j for j in columns for i in column_orders[j]]
    assert sorted(L) == sorted(R) == ids
    pos = {x: i for i, x in enumerate(R)}
    assert sum(pos[i] > pos[j] for i, j in combinations(L, 2)) == minimum
    print(json.dumps(dict(left=newick(left) + ";", right=newick(right) + ";",
                          matching=ids, left_order=L, right_order=R,
                          costs=[fixed, row_cost, column_cost], minimum=minimum)))
    return minimum


@cache
def shapes(n):
    if n == 1:
        return ((),)
    return tuple((x, y) for i in range(1, n // 2 + 1)
                 for x in shapes(i) for y in shapes(n - i)
                 if 2 * i != n or x <= y)


@cache
def absolute_mean(weights):
    # 512 times E|sum of independent signed weights|, at most nine weights.
    values = [0]
    for x in weights:
        values = [v + x for v in values] + [v - x for v in values]
    assert 512 % len(values) == 0
    return sum(map(abs, values)) * (512 // len(values))


def least_bias(top, splits):
    # For a top cut X|Y and graft cut A|B the four intersection
    # sizes give the coefficient of the random top sign.
    cuts = []
    def label(shape, start):
        if not shape:
            return 1 << start
        x = label(shape[0], start)
        y = label(shape[1], start + x.bit_count())
        cuts.append((x, y))
        return x | y
    full = label(top, 0)
    best = [0] * (full + 1)
    for group, alternatives in splits:
        value = 512 * 45
        for a, b in alternatives:
            subtotal = best[a] + best[b]
            if subtotal >= value:
                continue
            weights = []
            for x, y in cuts:
                coefficient = ((a & x).bit_count() * (b & y).bit_count()
                               - (b & x).bit_count() * (a & y).bit_count())
                if coefficient:
                    weights.append(abs(coefficient))
            subtotal += absolute_mean(tuple(sorted(weights)))
            value = min(value, subtotal)
        best[group] = value
    return best[full]


def grid_upper():
    splits = []
    for group in range(1, 1024):
        if group.bit_count() == 1:
            continue
        a = (group - 1) & group
        alternatives = []
        while a > (group ^ a):
            alternatives.append((a, group ^ a))
            a = (a - 1) & group
        splits.append((group, alternatives))
    candidates = shapes(10)
    assert len(candidates) == 98
    bias = min(least_bias(t, splits) for t in candidates)
    bound = (10 * (512 * 45 - bias)) // 1024
    print(json.dumps(dict(top_shapes=len(candidates), minimum_bias_times_512=bias,
                          complete_10x10_grid_upper=2025 + 2 * bound)))


def main():
    primary = check(TOP10, TOP10, FOREST10, FOREST10)
    check((0, 1), TOP13, FOREST13, [(0, 1)] * 13)
    grid_upper()
    print(json.dumps({"interval": [str(primary), str(primary)]}))


if __name__ == "__main__":
    main()
