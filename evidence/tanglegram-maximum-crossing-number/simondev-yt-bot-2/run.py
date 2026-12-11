"""Exact minimum crossing number of one rooted binary tanglegram on 63 leaves."""

from collections import defaultdict
from itertools import combinations, product
from math import comb
import json


SIZE = 64
LEFT_OMISSION = 0
RIGHT_OMISSION = 60
PARTNERS = (
    60, 20, 0, 36, 26, 44, 14, 62, 48, 10, 40, 30, 16, 34, 6, 54,
    28, 50, 12, 38, 42, 4, 18, 56, 8, 32, 24, 52, 2, 46, 22, 58,
    61, 13, 23, 39, 25, 47, 7, 49, 57, 11, 41, 31, 17, 35, 3, 55,
    29, 51, 15, 37, 43, 5, 19, 59, 9, 33, 27, 53, 1, 45, 21, 63,
)

# Condition on these left-tree vertices before solving the resulting components.
CONDITIONED = (1, 2, 4, 8, 16)


def pruned_tree(first, size, missing, node=1):
    """Return a leaf label or an internal (heap index, left, right) triple."""
    if size == 1:
        return None if first == missing else first
    half = size // 2
    left = pruned_tree(first, half, missing, 2 * node)
    right = pruned_tree(first + half, half, missing, 2 * node + 1)
    if left is None:
        return right
    if right is None:
        return left
    return node, left, right


def paths(tree, offset, prefix=()):
    if isinstance(tree, int):
        return {tree: prefix}
    node, left, right = tree
    prefix = (*prefix, offset + node)
    return paths(left, offset, prefix) | paths(right, offset, prefix)


def lowest_common_ancestor(first, second):
    """Take the last equal vertex in the common prefix of two root paths."""
    for parent, other in zip(first, second):
        if parent != other:
            break
        common = parent
    return common


def leaf_order(tree, offset, signs):
    if isinstance(tree, int):
        return [tree]
    node, left, right = tree
    if signs.get(offset + node, 1) == -1:
        left, right = right, left
    return leaf_order(left, offset, signs) + leaf_order(right, offset, signs)


def newick(tree):
    if isinstance(tree, int):
        return str(tree)
    _, left, right = tree
    return f"({newick(left)},{newick(right)})"


def score_graph(tree_left, tree_right, matching):
    left_paths = paths(tree_left, 0)
    right_paths = paths(tree_right, SIZE)
    if set(left_paths) != set(matching) or set(right_paths) != set(matching.values()):
        raise ValueError("The matching and pruned trees have different leaves")
    weights = defaultdict(int)
    for a, b in combinations(sorted(matching), 2):
        ra, rb = matching[a], matching[b]
        left = lowest_common_ancestor(left_paths[a], left_paths[b])
        right = lowest_common_ancestor(right_paths[ra], right_paths[rb])
        weights[left, right] += 1 if ra < rb else -1
    return {pair: weight for pair, weight in weights.items() if weight}


def residual_components(weights):
    adjacency = {node: set() for edge in weights for node in edge if node not in CONDITIONED}
    for left, right in weights:
        if left not in CONDITIONED:
            adjacency[left].add(right)
            adjacency[right].add(left)
    unseen = set(adjacency)
    components = []
    while unseen:
        root = min(unseen)
        unseen.remove(root)
        component = [root]
        for current in component:
            fresh = adjacency[current] & unseen
            component.extend(sorted(fresh))
            unseen.difference_update(fresh)
        left = [node for node in component if node < SIZE]
        right = [node for node in component if node >= SIZE]
        if len(left) <= len(right):
            components.append((left, right))
        else:
            components.append((right, left))
    return components


def edge_weight(weights, a, b):
    return weights.get((min(a, b), max(a, b)), 0)


def solve_component(weights, biases, fixed, free):
    """Enumerate one side, then maximize every sign on the other independently."""
    vectors = [tuple(edge_weight(weights, a, b) for a in fixed) for b in free]
    fixed_biases = [biases.get(a, 0) for a in fixed]
    free_biases = [biases.get(b, 0) for b in free]
    best_value = None
    for choice in product((-1, 1), repeat=len(fixed)):
        field = [
            base + sum(weight * sign for weight, sign in zip(vector, choice))
            for base, vector in zip(free_biases, vectors)
        ]
        value = sum(base * sign for base, sign in zip(fixed_biases, choice))
        value += sum(map(abs, field))
        if best_value is None or value > best_value:
            best_value = value
            best_signs = dict(zip(fixed, choice))
            best_signs.update(zip(free, (1 if entry >= 0 else -1 for entry in field)))
    return best_value, best_signs


def optimum_score(weights):
    components = residual_components(weights)
    best_value = None
    # Reversing every sign on both trees preserves all pair products.
    for remaining in product((-1, 1), repeat=len(CONDITIONED) - 1):
        signs = dict(zip(CONDITIONED, (-1, *remaining)))
        biases = defaultdict(int)
        for (left, right), weight in weights.items():
            if left in signs:
                biases[right] += signs[left] * weight
        value = 0
        for fixed, free in components:
            subtotal, selected = solve_component(weights, biases, fixed, free)
            value += subtotal
            signs.update(selected)
        if best_value is None or value > best_value:
            best_value, best_signs = value, signs
    return best_value, best_signs, [list(map(len, pair)) for pair in components]


def main():
    if sorted(PARTNERS) != list(range(SIZE)) or PARTNERS[LEFT_OMISSION] != RIGHT_OMISSION:
        raise ValueError("Invalid witness permutation or omitted pair")
    left = pruned_tree(0, SIZE, LEFT_OMISSION)
    right = pruned_tree(0, SIZE, RIGHT_OMISSION)
    pairs = {a: b for a, b in enumerate(PARTNERS) if a != LEFT_OMISSION}
    weights = score_graph(left, right, pairs)
    score, signs, component_sizes = optimum_score(weights)
    count, remainder = divmod(comb(len(pairs), 2) - score, 2)
    right_positions = {leaf: i for i, leaf in enumerate(leaf_order(right, SIZE, signs))}
    order = [right_positions[pairs[leaf]] for leaf in leaf_order(left, 0, signs)]
    literal_crossings = sum(a > b for a, b in combinations(order, 2))
    if remainder or literal_crossings != count:
        raise ArithmeticError("The attaining layout disagreed with the exact optimum")
    print(json.dumps({
        "leaves": len(pairs), "crossing_number": count, "maximum_signed_score": score,
        "component_sizes": component_sizes, "left": newick(left) + ";",
        "right": newick(right) + ";", "matching": list(pairs.items()),
    }))
    print(json.dumps({"interval": [str(count), str(count)]}))


if __name__ == "__main__":
    main()
