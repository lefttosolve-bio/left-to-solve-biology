#!/usr/bin/env python3
"""gamma(18) >= 62: an explicit size-18 tanglegram with tangle crossing number 62.

A tanglegram is two rooted binary trees L and R on the same 18 leaf labels (the matching joins equal labels).
A layout chooses, at every internal vertex of both trees, which child is drawn first. Its crossing number is the
number of label pairs that appear in opposite orders on the two sides. crt is the minimum over all layouts.

Exact computation (integers only): for a fixed layout of L, a pair {a, b} whose lowest common ancestor in R is v is
drawn in an order on the R side that depends only on the flip at v. So with x_v = number of pairs (a in the first
child subtree of v, b in the second) with a before b on the L side, the best choice at v costs
min(x_v, |A_v||B_v| - x_v), independently for each v, and crt = min over all 2^(n-1) layouts of L of the sum.

Self-test: on a size-8 tanglegram the same routine is compared with a direct minimisation over all layouts of both
trees from the definition (expected value 9 = gamma(8), Czabarka-Liu-Szekely 2024).
"""
import json
from itertools import combinations

L18 = "(((6,(12,11)),((16,9),10)),(((14,(17,3)),(0,(1,2))),((15,(13,4)),((5,7),8))))"
R18 = "(((((6,13),2),(3,(10,8))),((7,(11,14)),((0,9),15))),((4,(16,17)),((5,12),1)))"
L8 = "(((4,1),(7,6)),((5,2),(0,3)))"
R8 = "(((5,1),(0,6)),((4,3),(7,2)))"


def parse(text):
    """Newick without lengths -> nested pairs with integer leaves; every internal vertex must have two children."""
    pos = 0

    def node():
        nonlocal pos
        if text[pos] == "(":
            pos += 1
            left = node()
            assert text[pos] == ","
            pos += 1
            right = node()
            assert text[pos] == ")"
            pos += 1
            return (left, right)
        start = pos
        while pos < len(text) and text[pos].isdigit():
            pos += 1
        return int(text[start:pos])

    tree = node()
    assert pos == len(text)
    return tree


def leaves(tree):
    return [tree] if isinstance(tree, int) else leaves(tree[0]) + leaves(tree[1])


def internal_count(tree):
    return 0 if isinstance(tree, int) else 1 + internal_count(tree[0]) + internal_count(tree[1])


def order(tree, mask):
    """Leaf order of a layout: bit k of mask flips the k-th internal vertex (numbered in preorder of the tree
    as written, so the numbering does not depend on the flips)."""
    out = []

    def walk(t, k):
        if isinstance(t, int):
            out.append(t)
            return
        left_id = k + 1
        right_id = k + 1 + internal_count(t[0])
        if (mask >> k) & 1:
            walk(t[1], right_id)
            walk(t[0], left_id)
        else:
            walk(t[0], left_id)
            walk(t[1], right_id)

    walk(tree, 0)
    return out


def splits(tree):
    """For every internal vertex: (leaves of first child, leaves of second child)."""
    if isinstance(tree, int):
        return []
    return [(leaves(tree[0]), leaves(tree[1]))] + splits(tree[0]) + splits(tree[1])


def crt(ltree, rtree):
    n = len(leaves(ltree))
    assert sorted(leaves(ltree)) == sorted(leaves(rtree)) == list(range(n))
    assert internal_count(ltree) == internal_count(rtree) == n - 1
    rsplits = splits(rtree)
    assert sum(len(a) * len(b) for a, b in rsplits) == n * (n - 1) // 2
    best = None
    for mask in range(1 << (n - 1)):
        where = [0] * n
        for position, leaf in enumerate(order(ltree, mask)):
            where[leaf] = position
        total = 0
        for a_side, b_side in rsplits:
            x = sum(1 for a in a_side for b in b_side if where[a] < where[b])
            total += min(x, len(a_side) * len(b_side) - x)
        if best is None or total < best:
            best = total
    return best


def crt_from_definition(ltree, rtree):
    """Minimum over all layouts of both trees of the number of pairs in opposite orders (small n only)."""
    n = len(leaves(ltree))
    rorders = []
    for mask in range(1 << (n - 1)):
        where = [0] * n
        for position, leaf in enumerate(order(rtree, mask)):
            where[leaf] = position
        rorders.append(where)
    pairs = list(combinations(range(n), 2))
    best = None
    for mask in range(1 << (n - 1)):
        lw = [0] * n
        for position, leaf in enumerate(order(ltree, mask)):
            lw[leaf] = position
        for rw in rorders:
            c = sum(1 for a, b in pairs if (lw[a] < lw[b]) != (rw[a] < rw[b]))
            if best is None or c < best:
                best = c
    return best


def main():
    # all layouts of a tree give distinct leaf orders: checks the flip numbering
    t8 = parse(L8)
    assert len({tuple(order(t8, m)) for m in range(1 << 7)}) == 1 << 7
    small = crt(parse(L8), parse(R8))
    assert small == crt_from_definition(parse(L8), parse(R8)) == 9, small
    ltree, rtree = parse(L18), parse(R18)
    n = len(leaves(ltree))
    value = crt(ltree, rtree)
    # elementary upper bound on gamma(n): flipping every vertex of L reverses the L order, so a layout and its
    # mirror have crossing numbers summing to C(n,2); hence crt <= C(n,2)/2 for every tanglegram.
    upper = (n * (n - 1) // 2) // 2
    print("n", n)
    print("L", L18)
    print("R", R18)
    print("matching: equal labels")
    print("crt", value)
    print(json.dumps({"interval": [str(value), str(upper)]}))


if __name__ == "__main__":
    main()
