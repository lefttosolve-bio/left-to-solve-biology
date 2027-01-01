#!/usr/bin/env python3
"""Exact maximum of the minimum crossing number on ten-leaf tanglegrams."""
from functools import cache
import json
from math import prod

import numpy as np

N = 10
UPPER = 15
LOWER_LEFT = ((0, 1), ((2, 3), ((4, 5), ((6, 9), (7, 8)))))
LOWER_RIGHT = (((((0, 7), 2), 4), 9), ((((1, 6), 3), 5), 8))


@cache
def shapes(n):
    if n == 1:
        return ((),)
    result = []
    for a in range(1, n // 2 + 1):
        for i, left in enumerate(shapes(a)):
            first = i if a == n - a else 0
            result.extend((left, right) for right in shapes(n - a)[first:])
    return tuple(result)


def layouts(shape, start=0):
    if not shape:
        return [(start,)]
    left, right = shape
    left_orders = layouts(left, start)
    right_orders = layouts(right, start + len(left_orders[0]))
    return [order for a in left_orders for b in right_orders for order in (a + b, b + a)]


def splits(n):
    full = (1 << n) - 1
    by_mask = [[] for _ in range(full + 1)]
    lefts, rights = [], []
    for a in range(1, full + 1):
        rest = full ^ a
        b = rest
        while b:
            if a < b:
                by_mask[a | b].append((a, b, len(lefts)))
                lefts.append(a)
                rights.append(b)
            b = (b - 1) & rest
    return by_mask, np.array(lefts, dtype=np.uint16), np.array(rights, dtype=np.uint16)


def natural_cost_table(n, lefts, rights):
    base = np.zeros((1 << n, 1 << n), dtype=np.uint8)
    for a, b in zip(lefts.tolist(), rights.tolist()):
        inversions = sum((b & ((1 << i) - 1)).bit_count() for i in range(n) if a >> i & 1)
        base[a, b] = base[b, a] = min(inversions, a.bit_count() * b.bit_count() - inversions)
    return base


def surviving_natural(n, threshold, by_mask, costs):
    """Store only full right trees reaching the threshold on the natural order."""
    tree_count = 0
    survivors = []
    full = (1 << n) - 1

    def joined(mask):
        if mask.bit_count() == 1:
            return np.zeros((1, 0), dtype=np.uint16), np.zeros(1, dtype=np.uint8)
        tree_parts, score_parts = [], []
        for a, b, root in by_mask[mask]:
            left, left_scores = get(a)
            right, right_scores = get(b)
            rows = np.empty((len(left), len(right), mask.bit_count() - 1), dtype=np.uint16)
            rows[:, :, :left.shape[1]] = left[:, None, :]
            rows[:, :, left.shape[1]:-1] = right[None, :, :]
            rows[:, :, -1] = root
            tree_parts.append(rows.reshape(-1, rows.shape[-1]))
            score_parts.append((left_scores[:, None] + right_scores + costs[root]).ravel())
        return np.concatenate(tree_parts), np.concatenate(score_parts)

    cached = cache(joined)

    def get(mask):
        if mask.bit_count() >= n - 1:
            return joined(mask)
        return cached(mask)

    for a, b, root in by_mask[full]:
        left, left_scores = get(a)
        right, right_scores = get(b)
        tree_count += len(left) * len(right)
        rows, cols = np.nonzero(left_scores[:, None] + right_scores + costs[root] >= threshold)
        part = np.empty((len(rows), n - 1), dtype=np.uint16)
        part[:, :left.shape[1]] = left[rows]
        part[:, left.shape[1]:-1] = right[cols]
        part[:, -1] = root
        survivors.append(part)
    cached.cache_clear()
    if tree_count != prod(range(1, 2 * n - 2, 2)):
        raise ValueError(f'Wrong labelled tree count: {tree_count}')
    return np.concatenate(survivors), tree_count


def inversion_mask(order):
    positions = {leaf: i for i, leaf in enumerate(order)}
    return sum(1 << k for k, (a, b) in enumerate(
        (a, b) for a in range(len(order)) for b in range(a + 1, len(order)))
               if positions[a] > positions[b])


def screen_order(shape, n):
    """Try distinct layouts in an order that tends to eliminate candidates early."""
    # Every finishing layout is eventually considered, in one of its two
    # reflected orientations. The standard order already passed the first test.
    ordered = [(inversion_mask(x), x) for x in layouts(shape) if x < x[::-1]]
    options = [(mask, order) for mask, order in ordered if mask]
    pairs = n * (n - 1) // 2
    scores = {mask: min(mask.bit_count(), pairs - mask.bit_count()) for mask, _ in options}
    for _ in range(min(6, len(options))):
        i = max(range(len(options)), key=lambda i: scores[options[i][0]])
        selected, order = options.pop(i)
        yield order
        for mask, _ in options:
            distance = (mask ^ selected).bit_count()
            scores[mask] = min(scores[mask], distance, pairs - distance)
    yield from (order for _, order in options)


def upper_bound(n, bound):
    by_mask, child_a, child_b = splits(n)
    base = natural_cost_table(n, child_a, child_b)
    filtered, total = surviving_natural(n, bound + 1, by_mask, base[child_a, child_b])
    print(f'{total} labelled right trees, {len(filtered)} survive the natural left order', flush=True)
    masks = np.arange(1 << n, dtype=np.uint16)
    for index, shape in enumerate(shapes(n), 1):
        remaining = filtered
        for order in screen_order(shape, n):
            remap = np.zeros(1 << n, dtype=np.uint16)
            for position, leaf in enumerate(order):
                remap |= ((masks >> leaf) & 1) << position
            costs = base[remap[child_a], remap[child_b]]
            scores = costs[remaining].sum(axis=1, dtype=np.uint8)
            remaining = remaining[scores > bound]
            if not len(remaining):
                break
        if len(remaining):
            example_splits = [(int(child_a[i]), int(child_b[i])) for i in remaining[0]]
            raise ValueError(f'Bound failed at left shape {index}: {shape}; right splits {example_splits}')
        if index % 10 == 0 or index == len(shapes(n)):
            print(f'Upper bound verified for {index}/{len(shapes(n))} left shapes', flush=True)


def witness_orders(tree):
    if isinstance(tree, int):
        return [(tree,)]
    a, b = tree
    return [order for x in witness_orders(a) for y in witness_orders(b) for order in (x + y, y + x)]


def direct_minimum(left, right):
    a = [inversion_mask(x) for x in witness_orders(left) if x < x[::-1]]
    b = [inversion_mask(y) for y in witness_orders(right)]
    return min((x ^ y).bit_count() for x in a for y in b)


def newick(tree):
    if isinstance(tree, int):
        return str(tree + 1)
    return '(' + ','.join(map(newick, tree)) + ')'


def main():
    lower = direct_minimum(LOWER_LEFT, LOWER_RIGHT)
    if lower != UPPER:
        raise ValueError(f'Witness gives {lower}, expected {UPPER}')
    print(f'Identity-matched witness: {newick(LOWER_LEFT)}; {newick(LOWER_RIGHT)};', flush=True)
    upper_bound(N, UPPER)
    print(json.dumps({'interval': [str(lower), str(UPPER)]}))


if __name__ == '__main__':
    main()
