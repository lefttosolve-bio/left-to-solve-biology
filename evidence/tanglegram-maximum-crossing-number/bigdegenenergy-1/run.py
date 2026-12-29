#!/usr/bin/env python3
"""Exhaustive exact certificate for gamma(6)."""
import json
import sys
from functools import cache
from itertools import combinations, permutations
from math import comb, factorial

N = 6


@cache
def shapes(n):
    """Canonical unordered shapes: () is a leaf, (a,b) is a node."""
    if n == 1:
        return ((),)
    return tuple(sorted({tuple(sorted((a, b)))
                         for k in range(1, n)
                         for a in shapes(k)
                         for b in shapes(n - k)}))


def relabel(tree, labels):
    """Assign labels in the traversal order, starting with the first child."""
    it = iter(labels)

    def visit(node):
        return tuple(visit(child) for child in node) if node else next(it)

    result = visit(tree)
    assert next(it, None) is None
    return result


def layouts(tree, fix_root=False):
    """Yield the leaf order for every choice of child orders."""
    if isinstance(tree, int):
        yield (tree,)
        return
    a, b = tree
    for x in layouts(a):
        for y in layouts(b):
            yield x + y
            if not fix_root:
                yield y + x


def positions(order):
    pos = [0] * len(order)
    for k, label in enumerate(order):
        pos[label] = k
    return pos


def newick(t):
    if isinstance(t, int):
        return str(t)
    return '(' + ','.join(map(newick, t)) + ')'


def main():
    leaf_ids = tuple(range(N))
    perms = tuple(permutations(leaf_ids))
    assert len(perms) == factorial(N)
    pairs = tuple(combinations(leaf_ids, 2))
    mask = {}
    for order in perms:
        pos = positions(order)
        mask[order] = sum(1 << k for k, (i, j) in enumerate(pairs)
                          if pos[i] > pos[j])

    trees = tuple(relabel(s, leaf_ids) for s in shapes(N))
    print(f'{len(trees)} unordered shapes on {N} leaves', file=sys.stderr)
    left_masks = [tuple(mask[o] for o in layouts(t, fix_root=True))
                  for t in trees]
    right_orders = [tuple(layouts(t)) for t in trees]
    assert all(len(set(m)) == 1 << (N - 2) for m in left_masks)
    assert all(len(set(o)) == 1 << (N - 1) for o in right_orders)

    best = -1
    witness = None
    histogram = [0] * (comb(N, 2) + 1)
    for i, left in enumerate(left_masks):
        for j, orders in enumerate(right_orders):
            for p in perms:
                # The canonical right leaf k is matched to left leaf p[k].
                right = [mask[tuple(p[k] for k in order)] for order in orders]
                minimum = min((x ^ y).bit_count() for x in left for y in right)
                histogram[minimum] += 1
                if minimum > best:
                    best = minimum
                    witness = (i, j, p)
        print(f'Finished left shape {i + 1}/{len(trees)}; maximum so far {best}',
              file=sys.stderr)
    assert sum(histogram) == len(trees)**2 * factorial(N)
    print(f'Minima histogram (indexed by crossing number): {histogram}',
          file=sys.stderr)

    # Recheck the maximizing witness directly, with neither bit masks
    # nor a fixed root. Use common leaf IDs to specify the matching.
    i, j, p = witness
    a, b = trees[i], relabel(shapes(N)[j], p)
    check = min(sum((x[u] - x[v]) * (y[u] - y[v]) < 0 for u, v in pairs)
                for x in map(positions, layouts(a))
                for y in map(positions, layouts(b)))
    assert check == best
    print(f'Witness: L={newick(a)}; R={newick(b)}; match equal labels.',
          file=sys.stderr)
    print(json.dumps({'interval': [str(best), str(best)]}))


if __name__ == '__main__':
    main()
