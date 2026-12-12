"""Exact crossing certificate for a 256-leaf tanglegram."""

from functools import cache
from itertools import product
import json
from math import comb


CHERRIES = 8
SIDE = 2 * CHERRIES
LOCAL_EIGHT = (
    (((1, 4), (2, 6)), ((0, 5), (3, 7))),
    (((1, 4), (3, 6)), ((0, 5), (2, 7))),
    (((0, 4), (2, 6)), ((1, 5), (3, 7))),
    (((3, 5), (1, 6)), ((2, 4), (0, 7))),
    (((0, 5), (2, 6)), ((1, 4), (3, 7))),
    (((3, 5), (0, 6)), ((2, 4), (1, 7))),
    (((2, 5), (1, 6)), ((3, 4), (0, 7))),
    (((3, 4), (0, 6)), ((2, 5), (1, 7))),
)


def perfect_tree(labels):
    if len(labels) == 1:
        return labels[0]
    half = len(labels) // 2
    return perfect_tree(labels[:half]), perfect_tree(labels[half:])


def map_leaves(tree, function):
    if isinstance(tree, int):
        return function(tree)
    return tuple(map_leaves(child, function) for child in tree)


@cache
def orders(tree):
    if isinstance(tree, int):
        return ((tree,),)
    result = []
    for left, right in product(*map(orders, tree)):
        result.extend((left + right, right + left))
    return tuple(result)


def positions(order):
    return {label: index for index, label in enumerate(order)}


def inversions(order, position):
    return sum(position[a] > position[b]
               for i, a in enumerate(order) for b in order[i + 1:])


def lower_split_optimum():
    macro_orders = orders(perfect_tree(tuple(range(CHERRIES))))
    local_orders = tuple(map(orders, LOCAL_EIGHT))
    for tree_orders in local_orders:
        if len(tree_orders) != 1 << (CHERRIES - 1) or sorted(tree_orders[0]) != list(range(CHERRIES)):
            raise ArithmeticError("Invalid eight-leaf attached tree")
    optima = []
    for macro_order in macro_orders:
        position = positions(macro_order)
        minima = tuple(min((inversions(local_order, position), local_order)
                           for local_order in tree_orders)
                       for tree_orders in local_orders)
        optima.append((sum(count for count, _ in minima), macro_order,
                       tuple(order for _, order in minima)))
    return min(optima)


def root_patterns():
    return tuple(tuple((-1 if (character & cherry).bit_count() % 2 else 1) *
                       (-1 if shifted and cherry == 0 else 1)
                       for cherry in range(CHERRIES))
                 for shifted in (False, True) for character in range(CHERRIES))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def highest_root_agreement(patterns):
    return max((sum(abs(dot(pattern, direction)) for pattern in patterns), direction)
               for direction in product((-1, 1), repeat=CHERRIES))


def cherry_label(pattern, cherry, opposite):
    second = pattern[cherry] < 0
    return 2 * cherry + int(second != opposite)


def build_trees(patterns):
    local = tuple(tuple(map_leaves(LOCAL_EIGHT[index % CHERRIES],
                                   lambda cherry: cherry_label(pattern, cherry, opposite))
                        for opposite in (False, True))
                  for index, pattern in enumerate(patterns))
    macro = perfect_tree(tuple(range(SIDE)))
    left = map_leaves(macro, lambda row: map_leaves(local[row], lambda col: SIDE * row + col))
    right = map_leaves(macro, lambda col: map_leaves(local[col], lambda row: SIDE * row + col))
    return left, right


def construct_best_layout(patterns, directions, macro_order, local_orders):
    expanded_macro = tuple(2 * cherry + bit for cherry in macro_order
                           for bit in ((0, 1) if directions[cherry] > 0 else (1, 0)))
    expanded_local = []
    for index, pattern in enumerate(patterns):
        children = (False, True) if dot(pattern, directions) >= 0 else (True, False)
        expanded_local.append(tuple(cherry_label(pattern, cherry, opposite)
                                    for opposite in children
                                    for cherry in local_orders[index % CHERRIES]))
    left = tuple(SIDE * row + col for row in expanded_macro for col in expanded_local[row])
    right = tuple(SIDE * row + col for col in expanded_macro for row in expanded_local[col])
    return left, right


def check_layout(tree, position):
    """Check that every pair of child subtrees occupies disjoint intervals of the layout."""
    def span(part):
        if isinstance(part, int):
            return position[part], position[part]
        lower, upper = map(span, part)
        if lower[1] >= upper[0] and upper[1] >= lower[0]:
            raise ArithmeticError("A purported layout interleaves two child subtrees")
        return min(lower[0], upper[0]), max(lower[1], upper[1])

    if span(tree) != (0, len(position) - 1):
        raise ArithmeticError("A purported layout has the wrong span")


def newick(tree):
    if isinstance(tree, int):
        return str(tree)
    return "(" + ",".join(map(newick, tree)) + ")"


def main():
    child_score, macro_order, local_orders = lower_split_optimum()
    patterns = root_patterns()
    root_agreement, directions = highest_root_agreement(patterns)
    root_pairs = SIDE * CHERRIES ** 2
    if root_agreement > root_pairs or (root_pairs - root_agreement) % 2:
        raise ArithmeticError("Invalid root contribution")
    one_side = 4 * child_score + (root_pairs - root_agreement) // 2
    crossing_number = comb(SIDE, 2) ** 2 + 2 * one_side

    left, right = build_trees(patterns)
    left_order, right_order = construct_best_layout(patterns, directions, macro_order, local_orders)
    labels = list(range(SIDE ** 2))
    if sorted(left_order) != labels or sorted(right_order) != labels:
        raise ArithmeticError("A purported layout omits a label")
    check_layout(left, positions(left_order))
    check_layout(right, positions(right_order))
    if inversions(left_order, positions(right_order)) != crossing_number:
        raise ArithmeticError("The full inversion count disagrees with the component minima")

    print(json.dumps({
        "leaves": SIDE ** 2,
        "left_newick": newick(left) + ";",
        "right_newick": newick(right) + ";",
        "matching_by_label": labels,
        "eight_leaf_family_crossings": child_score,
        "maximum_root_agreement": root_agreement,
        "same_row_or_column_crossings": one_side,
    }))
    print(json.dumps({"interval": [str(crossing_number), str(crossing_number)]}))


if __name__ == "__main__":
    main()
