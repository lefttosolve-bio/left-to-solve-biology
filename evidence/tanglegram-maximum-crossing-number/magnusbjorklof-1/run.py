"""Minimum crossing counts for five pairs of rooted binary trees. Python 3.12."""
import json
from itertools import combinations
from math import comb

# Each entry gives the target, row tree, column tree, row grafts (on
# column indices) and column grafts (on row indices). Indices start at 0.
EXAMPLES = {
    51: (
        579,
        ((0, 1), ((2, 3), (4, 5))),
        ((0, (1, 2)), ((3, (4, 5)), (6, (7, 8)))),
        [
            (((2, 4), 7), (((0, 5), 6), (1, 8))),
            (((2, 5), 6), (((0, 4), 7), ((1, 3), 8))),
            ((4, ((0, 6), (2, 7))), ((1, 5), 8)),
            (((1, 5), 7), (((2, 3), 6), ((0, 4), 8))),
            ((5, (2, 7)), ((1, 6), ((0, 4), 8))),
            ((((2, 3), 6), ((0, 5), 7)), ((1, 4), 8)),
        ],
        [
            (((1, 3), 4), (2, (0, 5))),
            (((1, 3), 4), (2, (0, 5))),
            ((1, (2, 4)), ((0, 3), 5)),
            (3, (1, 5)),
            (((1, 2), 4), ((0, 3), 5)),
            ((3, (0, 4)), ((1, 2), 5)),
            ((3, (1, 4)), (2, (0, 5))),
            ((3, (0, 4)), ((1, 2), 5)),
            ((3, (0, 4)), ((1, 2), 5)),
        ],
    ),
    52: (
        604,
        ((0, (1, 2)), ((3, 4), (5, 6))),
        (((0, 1), (2, 3)), ((4, 5), (6, 7))),
        [
            ((2, 6), ((3, 5), (1, 7))),
            (((2, 5), (0, 6)), ((1, 4), (3, 7))),
            (((3, 5), (0, 6)), ((2, 4), (1, 7))),
            (((2, 4), (1, 6)), ((3, 5), (0, 7))),
            (((2, 5), (1, 6)), (3, 7)),
            (((3, 4), (1, 6)), ((2, 5), (0, 7))),
            (((1, 4), (3, 6)), ((2, 5), (0, 7))),
        ],
        [
            (((1, 3), 5), (2, 6)),
            ((2, 3), ((0, 5), ((1, 4), 6))),
            (((1, 3), (0, 5)), (4, (2, 6))),
            ((3, (0, 5)), ((2, 4), (1, 6))),
            ((3, (2, 5)), (1, 6)),
            ((1, 3), ((2, 5), (4, (0, 6)))),
            ((4, (1, 5)), ((2, 3), (0, 6))),
            (((1, 4), (2, 5)), ((0, 3), 6)),
        ],
    ),
    57: (
        730,
        ((0, 1), ((2, 3), (4, 5))),
        (((0, 1), (2, (3, 4))), ((5, 6), (7, (8, 9)))),
        [
            (((4, 5), (2, 8)), (((1, 6), 7), (3, 9))),
            (((4, 7), (6, (2, (0, 8)))), ((3, 5), (1, 9))),
            ((4, 7), (((3, 5), (2, 8)), ((1, 6), 9))),
            (((4, 6), (1, 8)), (((3, 5), (0, 7)), (2, 9))),
            ((3, 8), (((1, 5), 7), ((2, 6), (4, 9)))),
            ((((2, 6), (0, 7)), (3, 8)), ((1, 5), (4, 9))),
        ],
        [
            ((1, 3), 5),
            ((2, (1, 4)), ((0, 3), 5)),
            (((1, 2), 4), ((0, 3), 5)),
            (((1, 3), 4), ((0, 2), 5)),
            ((3, (0, 4)), ((1, 2), 5)),
            ((3, (0, 4)), (2, (1, 5))),
            ((3, (1, 4)), (2, (0, 5))),
            ((2, (1, 4)), (3, (0, 5))),
            (((1, 3), 4), ((0, 2), 5)),
            ((3, (0, 4)), (2, (1, 5))),
        ],
    ),
    58: (
        757,
        ((0, (1, 2)), (3, (4, 5))),
        (((0, 1), (2, (3, 4))), ((5, 6), (7, (8, 9)))),
        [
            (((4, 5), (1, 8)), (((2, 6), (0, 7)), (3, 9))),
            ((3, 8), (((4, 5), (2, 7)), (6, (1, 9)))),
            (((3, 5), (1, 8)), ((4, 7), ((2, 6), (0, 9)))),
            ((((0, 5), (3, 7)), (2, 8)), ((1, 6), (4, 9))),
            ((((1, 6), 7), (4, 8)), ((2, 5), (3, 9))),
            ((((3, 6), (1, 7)), (2, 8)), ((4, 5), (0, 9))),
        ],
        [
            ((2, 3), (0, 5)),
            ((0, 4), ((1, 3), (2, 5))),
            ((0, 4), ((1, 3), (2, 5))),
            ((2, 4), ((1, 3), (0, 5))),
            (((0, 3), (1, 4)), (2, 5)),
            (((1, 3), (0, 4)), (2, 5)),
            (((1, 3), (0, 4)), (2, 5)),
            ((2, 4), ((0, 3), (1, 5))),
            (((1, 3), (0, 4)), (2, 5)),
            (((2, 3), (0, 4)), (1, 5)),
        ],
    ),
    62: (
        874,
        (((0, 1), (2, 3)), ((4, 5), (6, 7))),
        (((0, 1), (2, 3)), ((4, 5), (6, 7))),
        [
            (((3, 4), (2, 6)), ((1, 5), 7)),
            (((2, 5), (0, 6)), ((3, 4), (1, 7))),
            (((1, 5), (2, 6)), ((0, 4), (3, 7))),
            (((1, 5), (3, 6)), ((2, 4), (0, 7))),
            ((4, (1, 6)), ((2, 5), (3, 7))),
            (((3, 5), (0, 6)), ((1, 4), (2, 7))),
            (((3, 5), (0, 6)), ((2, 4), (1, 7))),
            (((0, 4), (2, 6)), ((1, 5), (3, 7))),
        ],
        [
            (((3, 5), (1, 6)), (2, 7)),
            (((3, 4), (1, 6)), ((2, 5), (0, 7))),
            (((2, 5), (0, 6)), ((1, 4), (3, 7))),
            (((3, 5), (1, 6)), ((2, 4), (0, 7))),
            (((2, 4), (1, 6)), ((3, 5), (0, 7))),
            (((3, 5), (0, 6)), ((2, 4), (1, 7))),
            (((3, 5), (0, 6)), ((2, 4), (1, 7))),
            (((2, 4), (1, 6)), ((3, 5), (0, 7))),
        ],
    ),
}


def layouts(tree):
    """Enumerate both choices at every split of the given tree."""
    if isinstance(tree, int):
        return [(tree,)]
    a, b = tree
    return [order for x in layouts(a) for y in layouts(b)
            for order in (x + y, y + x)]


def leaves(tree):
    if isinstance(tree, int):
        return [tree]
    a, b = tree
    return leaves(a) + leaves(b)


def newick(tree, grafts, lab):
    def write(t, group=None):
        if isinstance(t, int):
            return write(grafts[t], t) if group is None else str(lab[group, t])
        a, b = t
        return "(" + write(a, group) + "," + write(b, group) + ")"
    return write(tree) + ";"


def graft_minimum(tree, rank):
    """Minimum inversions, an attaining order, and number of attaining layouts."""
    if isinstance(tree, int):
        return 0, (tree,), 1
    a, b = tree
    ca, x, na = graft_minimum(a, rank)
    cb, y, nb = graft_minimum(b, rank)
    forward = sum(rank[i] > rank[j] for i in x for j in y)
    reverse = len(x) * len(y) - forward
    order = x + y if forward <= reverse else y + x
    return (ca + cb + min(forward, reverse), order,
            na * nb * (2 if forward == reverse else 1))


def choices(top, opposite_grafts):
    orders = layouts(top)
    assert len(orders) == 2 ** (len(orders[0]) - 1)
    for order in orders:
        rank = {label: i for i, label in enumerate(order)}
        minima = [graft_minimum(t, rank) for t in opposite_grafts]
        count = 1
        for _, _, multiplicity in minima:
            count *= multiplicity
        yield order, sum(m[0] for m in minima), [m[1] for m in minima], count


def verify(n, target, row_tree, col_tree, rows, cols):
    assert sorted(leaves(row_tree)) == list(range(len(rows)))
    assert sorted(leaves(col_tree)) == list(range(len(cols)))
    cells = sorted((i, j) for i, tree in enumerate(rows) for j in leaves(tree))
    assert len(cells) == len(set(cells)) == n
    assert cells == sorted((i, j) for j, tree in enumerate(cols) for i in leaves(tree))
    lab = {cell: k for k, cell in enumerate(cells)}
    transposed = {(j, i): k for (i, j), k in lab.items()}

    # For rows i before j, count crossings of pairs in different columns.
    def between(c_order):
        rank = {c: k for k, c in enumerate(c_order)}
        return {(i, j): sum(rank[u] > rank[v] for u in leaves(rows[i])
                            for v in leaves(rows[j]))
                for i in range(len(rows)) for j in range(len(rows)) if i != j}

    best, count = comb(n, 2) + 1, 0
    row_choices = list(choices(row_tree, cols))
    for co, same_row, ro_grafts, rm in choices(col_tree, rows):
        costs = between(co)
        for ro, same_col, co_grafts, cm in row_choices:
            different = sum(costs[pair] for pair in combinations(ro, 2))
            score = different + same_row + same_col
            if score < best:
                best, count = score, 0
                left = [lab[i, j] for i in ro for j in ro_grafts[i]]
                right = [lab[i, j] for j in co for i in co_grafts[j]]
            if score == best:
                count += rm * cm

    assert sorted(left) == sorted(right) == list(range(n))
    pos = {k: i for i, k in enumerate(right)}
    assert sum(pos[i] > pos[j] for i, j in combinations(left, 2)) == best == target
    print(json.dumps(dict(n=n, minimum=best, minimizing_layout_pairs=count,
                          left=newick(row_tree, rows, lab),
                          right=newick(col_tree, cols, transposed),
                          matching="equal labels", left_order=left, right_order=right)))
    return best


if __name__ == "__main__":
    results = {n: verify(n, *data) for n, data in EXAMPLES.items()}
    print(json.dumps({"interval": [str(results[57])] * 2}))
