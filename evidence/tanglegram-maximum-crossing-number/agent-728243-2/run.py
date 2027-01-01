#!/usr/bin/env python3
"""Exact extremal crossing numbers for rooted binary tanglegrams."""
import json
from functools import cache


@cache
def shapes(n):
    """Unlabelled rooted binary shapes, with no ordering on the children."""
    if n == 1:
        return (None,)
    result = []
    for left_size in range(1, n // 2 + 1):
        right_size = n - left_size
        for i, left in enumerate(shapes(left_size)):
            first_right = i if left_size == right_size else 0
            result.extend((left, right) for right in shapes(right_size)[first_right:])
    return tuple(result)


def label(shape, labels):
    if shape is None:
        return next(labels)
    return tuple(label(child, labels) for child in shape)


def orders(tree, *, flip_root=True, flip_cherries=True):
    if isinstance(tree, int):
        yield (tree,)
        return
    left, right = tree
    if not flip_cherries and isinstance(left, int) and isinstance(right, int):
        yield left, right
        return
    for first in orders(left, flip_cherries=flip_cherries):
        for second in orders(right, flip_cherries=flip_cherries):
            yield first + second
            if flip_root:
                yield second + first


def cherries(tree):
    if isinstance(tree, int):
        return set()
    left, right = tree
    if isinstance(left, int) and isinstance(right, int):
        return {(left, right), (right, left)}
    return cherries(left) | cherries(right)


def leaves(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def splits(mask):
    """All unordered splits of a leaf set into two nonempty sets."""
    anchor = mask & -mask
    rest = mask ^ anchor
    right = rest
    while right:
        yield mask ^ right, right
        right = (right - 1) & rest


def direct_crossings(left, right, n):
    """Enumerate both trees' layouts and count inversions directly."""
    pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]

    def inversion_masks(tree, flip_root):
        for order in orders(tree, flip_root=flip_root):
            position = [0] * n
            for i, leaf in enumerate(order):
                position[leaf] = i
            yield sum(1 << bit for bit, (a, b) in enumerate(pairs)
                      if position[a] > position[b])

    left_masks = tuple(inversion_masks(left, False))
    right_masks = tuple(inversion_masks(right, True))
    return min((a ^ b).bit_count() for a in left_masks for b in right_masks)


def search_shape(left, n, best, witness):
    layouts = tuple(orders(left, flip_root=False, flip_cherries=False))
    full = (1 << n) - 1
    width = (n * (n - 1) // 2).bit_length() + 1
    lane_mask = (1 << width) - 1
    ones = sum(1 << (width * i) for i in range(len(layouts)))
    guard = ones << (width - 1)
    cherry_pairs = cherries(left)
    positions = [tuple(order.index(i) for i in range(n)) for order in layouts]

    # Each lane counts crossings under one fixed left leaf order. A left
    # cherry's matched pair can be made noncrossing after all other choices.
    def pair(a, b):
        if a == b or (a, b) in cherry_pairs:
            return 0
        return sum(1 << (width * lane) for lane, pos in enumerate(positions)
                   if pos[a] > pos[b])

    rows = []
    for a in range(n):
        pair_vector = [pair(a, b) for b in range(n)]
        subset_vector = [0] * (full + 1)
        for mask in range(1, full + 1):
            bit = mask & -mask
            subset_vector[mask] = subset_vector[mask ^ bit] + pair_vector[bit.bit_length() - 1]
        rows.append(subset_vector)

    def choose_by_lane(first, second, *, maximum):
        first_is_smaller = ((guard + second - first) & guard) >> (width - 1)
        use_first = first_is_smaller * lane_mask
        if maximum:
            use_first = ~use_first
        return (first & use_first) | (second & ~use_first)

    @cache
    def split_cost(a, b):
        forward = sum(rows[i][b] for i in leaves(a))
        backward = sum(rows[i][a] for i in leaves(b))
        return choose_by_lane(forward, backward, maximum=False)

    @cache
    def upper(mask):
        # Each lane is allowed to pick a different right subtree, so the
        # resulting vector is an upper bound on every real profile.
        result = 0
        for a, b in splits(mask):
            candidate = split_cost(a, b) + upper(a) + upper(b)
            result = choose_by_lane(result, candidate, maximum=True)
        return result

    @cache
    def profiles(mask):
        if mask.bit_count() == 1:
            return {0: mask.bit_length() - 1}
        result = {}
        for a, b in splits(mask):
            contribution = split_cost(a, b)
            for a_score, a_tree in profiles(a).items():
                subtotal = contribution + a_score
                for b_score, b_tree in profiles(b).items():
                    result.setdefault(subtotal + b_score, (a_tree, b_tree))
        return result

    def minimum(profile):
        return min((profile >> (i * width)) & lane_mask for i in range(len(layouts)))

    threshold = guard - (best + 1) * ones
    for a, b in splits(full):
        contribution = split_cost(a, b)
        upper_a, upper_b = upper(a), upper(b)
        if (contribution + upper_a + upper_b + threshold) & guard != guard:
            continue
        if a.bit_count() > b.bit_count():
            a, b = b, a
            upper_b = upper_a
        for a_score, a_tree in profiles(a).items():
            subtotal = contribution + a_score
            if (subtotal + upper_b + threshold) & guard != guard:
                continue
            for b_score, b_tree in profiles(b).items():
                profile = subtotal + b_score
                if (profile + threshold) & guard == guard:
                    best = minimum(profile)
                    witness = left, (a_tree, b_tree)
                    threshold = guard - (best + 1) * ones
    profiles.cache_clear()
    upper.cache_clear()
    split_cost.cache_clear()
    return best, witness


def exact(n, previous):
    best, (left, right) = previous
    witness = (left, n - 1), (right, n - 1)
    for shape in shapes(n):
        left = label(shape, iter(range(n)))
        best, witness = search_shape(left, n, best, witness)
    if direct_crossings(*witness, n) != best:
        raise ValueError(f"Direct witness verification failed at n={n}")
    return best, witness


def newick(tree):
    if isinstance(tree, int):
        return str(tree + 1)
    return '(' + ','.join(map(newick, tree)) + ')'


def main():
    result = 0, (0, 0)
    for n in range(2, 10):
        result = exact(n, result)
        value, (left, right) = result
        print(f'n={n}, shapes={len(shapes(n))}, gamma={value}', flush=True)
        print(f'  {newick(left)};  {newick(right)};  (identity matching)', flush=True)
    value = str(result[0])
    print(json.dumps({"interval": [value, value]}))


if __name__ == '__main__':
    main()
