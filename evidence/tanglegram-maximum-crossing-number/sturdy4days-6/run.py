"""Exact minimum crossings of the 28-leaf example, including ties.

This counts inverted pairs directly. Only the Python standard library is used.
"""

import json
from collections import Counter
from itertools import combinations
from math import comb, prod

if not __debug__:
    raise RuntimeError("This replay requires assertions")

N = 28
LEFT_TOP = ((0, (1, 2)), (3, (4, 5)))
RIGHT_TOP = ((0, (1, 2)), (3, (4, 5)))
LEFT = (
    (((0, 3), (2, 4)), (1, 5)),
    (6, 7),
    (((8, 13), (9, 11)), (10, 12)),
    (((14, 19), (16, 17)), (15, 18)),
    ((20, 23), (21, 22)),
    ((24, 27), (25, 26)),
)
RIGHT = (
    ((0, 14), (8, 20)),
    ((1, 15), (9, 24)),
    (((2, 21), (6, 16)), (10, 25)),
    ((3, 26), (11, 17)),
    ((4, 22), (12, 18)),
    (((5, 27), (7, 19)), (13, 23)),
)


def flatten(tree):
    if isinstance(tree, int):
        return (tree,)
    a, b = tree
    return flatten(a) + flatten(b)


def graft(t, blocks):
    return blocks[t] if isinstance(t, int) else tuple(graft(c, blocks) for c in t)


def newick(t):
    return str(t) if isinstance(t, int) else "(" + ",".join(map(newick, t)) + ")"


def orders(tree):
    if isinstance(tree, int):
        yield (tree,)
        return
    a, b = tree
    for s in orders(a):
        for t in orders(b):
            yield s + t
            yield t + s


def partition(top, blocks):
    assert sorted(flatten(top)) == list(range(len(blocks)))
    tree = graft(top, blocks)
    assert sorted(flatten(tree)) == list(range(N))
    return tree, {x: i for i, u in enumerate(blocks) for x in flatten(u)}


def rank(order):
    return {x: i for i, x in enumerate(order)}


def inversions(order, position):
    return sum(position[x] > position[y] for x, y in combinations(order, 2))


def optimize(blocks, opposite, opposite_order):
    index = rank(opposite_order)
    position = {x: index[opposite[x]] for x in range(N)}
    cost, ways, witness = 0, 1, []
    for t in blocks:
        assert len({position[x] for x in flatten(t)}) == len(flatten(t))
        possibilities = [(inversions(o, position), o) for o in orders(t)]
        best, choice = min(possibilities)
        cost += best
        ways *= sum(k == best for k, _ in possibilities)
        witness.append(choice)
    return cost, ways, witness


def main():
    left, row = partition(LEFT_TOP, LEFT)
    right, col = partition(RIGHT_TOP, RIGHT)
    assert len({(row[x], col[x]) for x in range(N)}) == N
    # All leaf pairs belong to exactly one of the following three classes.
    both = [
        (a, b) for a, b in combinations(range(N), 2) if row[a] != row[b] and col[a] != col[b]
    ]
    within = [sum(comb(len(flatten(t)), 2) for t in parts) for parts in (LEFT, RIGHT)]
    assert len(both) + sum(within) == comb(N, 2)
    top_left, top_right = list(orders(LEFT_TOP)), list(orders(RIGHT_TOP))
    assert len(set(top_left)) == len(set(top_right)) == 32
    local_left = {v: optimize(LEFT, col, v) for v in top_right}
    local_right = {u: optimize(RIGHT, row, u) for u in top_left}
    best = comb(N, 2) + 1
    ways = 0
    histogram = Counter()
    for u in top_left:
        p = rank(u)
        cr, wr, tr = local_right[u]
        for v in top_right:
            q = rank(v)
            cl, wl, tl = local_left[v]
            across = sum((p[row[a]] < p[row[b]]) != (q[col[a]] < q[col[b]]) for a, b in both)
            score = across + cl + cr
            histogram[score] += 1
            if score < best:
                best, ways = score, 0
                left_order = sum((tl[i] for i in u), ())
                right_order = sum((tr[i] for i in v), ())
            if score == best:
                ways += wl * wr

    assert sum(histogram.values()) == 32**2
    assert 32 * prod(2 ** (len(flatten(t)) - 1) for t in LEFT) == 2 ** (N - 1)
    assert 32 * prod(2 ** (len(flatten(t)) - 1) for t in RIGHT) == 2 ** (N - 1)
    assert inversions(left_order, rank(right_order)) == best
    print("Left", newick(left) + ";")
    print("Right", newick(right) + ";")
    print("Matching", list(enumerate(range(N))))
    print("Leaf pairs across both, within left, within right", len(both), *within)
    print("Minimum versus number of upper layout pairs", sorted(histogram.items()))
    print("One minimizing pair", left_order, right_order)
    print("Minimizing pairs of complete layouts", ways)
    print(json.dumps({"interval": [str(best), str(best)]}))


if __name__ == "__main__":
    main()
