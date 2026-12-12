"""Exact certificate for a 512-leaf tanglegram with shifted Walsh blocks."""

import json
from math import comb


DEPTH = 9
LEAVES = 1 << DEPTH


def matching_bit(left_depth, right_depth, left_prefix, right_prefix, shifted):
    if left_depth <= right_depth:
        short_depth, row, column = left_depth, left_prefix, right_prefix
    else:
        short_depth, row, column = right_depth, right_prefix, left_prefix

    if short_depth <= 2:
        return 0 if row == 0 else (column >> (row - 1)) & 1
    walsh_bit = (row & column).bit_count() & 1
    shift_bit = shifted and short_depth == 3 and row == 0 and bool(column & 8)
    return walsh_bit ^ int(shift_bit)


def make_matching(shifted):
    partners = []
    for left in range(LEAVES):
        right = 0
        for right_depth in range(DEPTH):
            left_depth = DEPTH - 1 - right_depth
            left_prefix = left >> (right_depth + 1)
            left_next_bit = (left >> right_depth) & 1
            bit = matching_bit(left_depth, right_depth, left_prefix, right, shifted)
            right = (right << 1) | (left_next_bit ^ bit)
        partners.append(right)
    if sorted(partners) != list(range(LEAVES)):
        raise ArithmeticError("The leaf matching is not a bijection")
    return partners


def ancestor_matrix(partners):
    matrix = [[0] * LEAVES for _ in range(LEAVES)]
    for left_a, right_a in enumerate(partners):
        for left_b in range(left_a + 1, LEAVES):
            right_b = partners[left_b]
            left_ancestor = (LEAVES + left_a) >> (left_a ^ left_b).bit_length()
            right_ancestor = (LEAVES + right_a) >> (right_a ^ right_b).bit_length()
            matrix[left_ancestor][right_ancestor] += 1 if right_a < right_b else -1
    return matrix


def maximize_block(block):
    row_count = len(block)
    column_masks = tuple(sum(1 << i for i, entry in enumerate(column) if entry < 0)
                         for column in zip(*block))

    def column_scores(row_mask):
        return tuple(row_count - 2 * (row_mask ^ mask).bit_count() for mask in column_masks)

    best_score, row_mask = max((sum(map(abs, column_scores(mask))), mask)
                               for mask in range(1 << (row_count - 1)))
    row_flips = tuple(bool(row_mask & (1 << i)) for i in range(row_count))
    col_flips = tuple(value < 0 for value in column_scores(row_mask))
    return best_score, row_flips, col_flips


def place_flips(flips, depth, choices):
    first = 1 << depth
    flips[first:first + len(choices)] = choices


def maximize_agreement(matrix, shifted):
    left_flips = [False] * LEAVES
    right_flips = [False] * LEAVES
    maxima = []
    for left_depth in range(DEPTH):
        right_depth = DEPTH - 1 - left_depth
        row_nodes = range(1 << left_depth, 2 << left_depth)
        col_nodes = range(1 << right_depth, 2 << right_depth)
        block = tuple(tuple(matrix[row][column] for column in col_nodes) for row in row_nodes)
        for left_prefix, entries in enumerate(block):
            for right_prefix, actual in enumerate(entries):
                bit = matching_bit(left_depth, right_depth, left_prefix, right_prefix, shifted)
                if actual != 1 - 2 * bit:
                    raise ArithmeticError("A literal ancestor coefficient disagrees with its expected block")

        if left_depth <= right_depth:
            score, left_choices, right_choices = maximize_block(block)
        else:
            score, right_choices, left_choices = maximize_block(tuple(zip(*block)))
        maxima.append(score)
        place_flips(left_flips, left_depth, left_choices)
        place_flips(right_flips, right_depth, right_choices)

    if sum(value != 0 for row in matrix for value in row) != DEPTH * (LEAVES // 2):
        raise ArithmeticError("Unexpected nonzero entries outside the verified blocks")
    return maxima, left_flips, right_flips


def leaf_order(node, flips):
    if node >= LEAVES:
        return (node - LEAVES,)
    left = leaf_order(2 * node, flips)
    right = leaf_order(2 * node + 1, flips)
    return right + left if flips[node] else left + right


def verify_crossings(shifted):
    partners = make_matching(shifted)
    maxima, left_flips, right_flips = maximize_agreement(ancestor_matrix(partners), shifted)
    signed_maximum = sum(maxima)
    numerator = comb(LEAVES, 2) - signed_maximum
    if numerator < 0 or numerator % 2:
        raise ArithmeticError("Invalid crossing count from the signed maximum")
    crossings = numerator // 2

    left = leaf_order(1, left_flips)
    right_position = {label: index for index, label in enumerate(leaf_order(1, right_flips))}
    positions = tuple(right_position[partners[left_label]] for left_label in left)
    observed = sum(a > b for i, a in enumerate(positions) for b in positions[i + 1:])
    if observed != crossings:
        raise ArithmeticError("Literal inversion count disagrees with the block optimum")
    return crossings, maxima, partners


def newick(node):
    if node >= LEAVES:
        return str(node - LEAVES)
    return f"({newick(2 * node)},{newick(2 * node + 1)})"


def main():
    crossings, maxima, partners = verify_crossings(shifted=True)
    previous_crossings, previous_maxima, _ = verify_crossings(shifted=False)
    if previous_crossings != 64816:
        raise ArithmeticError("The ordinary construction did not reproduce the prior comparison")
    shape = newick(1) + ";"
    print(json.dumps({
        "leaves": LEAVES,
        "left_newick": shape,
        "right_newick": shape,
        "matching_by_left_label": partners,
        "signed_block_maxima": maxima,
        "ordinary_signed_block_maxima": previous_maxima,
        "ordinary_crossings": previous_crossings,
    }))
    print(json.dumps({"interval": [str(crossings), str(crossings)]}))


if __name__ == "__main__":
    main()
