"""Exact crossing number of one tanglegram on two perfect 64-leaf trees."""

from collections import defaultdict
from itertools import combinations, product
from math import comb
import json


SIZE = 64
PARTNERS = (
    62, 14, 20, 36, 26, 44, 4, 50, 56, 10, 40, 30, 16, 34, 2, 54,
    28, 48, 12, 38, 42, 6, 18, 58, 8, 32, 24, 52, 0, 46, 22, 60,
    61, 13, 23, 39, 25, 47, 7, 49, 57, 11, 41, 31, 17, 35, 3, 55,
    29, 51, 15, 37, 43, 5, 19, 59, 9, 33, 27, 53, 1, 45, 21, 63,
)


def tree(first, size, node=1):
    """Return a leaf label or an internal (heap index, left, right) triple."""
    if size == 1:
        return first
    half = size // 2
    return node, tree(first, half, 2 * node), tree(first + half, half, 2 * node + 1)


def paths(node, offset, prefix=()):
    if isinstance(node, int):
        return {node: prefix}
    index, left, right = node
    prefix = (*prefix, offset + index)
    return paths(left, offset, prefix) | paths(right, offset, prefix)


def lowest_common_ancestor(first, second):
    """Take the last equal vertex in the common prefix of two root paths."""
    common = first[0]
    for ancestor, other in zip(first, second):
        if ancestor != other:
            break
        common = ancestor
    return common


def leaf_order(node, offset, signs):
    if isinstance(node, int):
        return [node]
    index, left, right = node
    if signs.get(offset + index, 1) == -1:
        left, right = right, left
    return leaf_order(left, offset, signs) + leaf_order(right, offset, signs)


def newick(node):
    if isinstance(node, int):
        return str(node)
    _, left, right = node
    return f"({newick(left)},{newick(right)})"


def score_graph(left, right, matching):
    left_paths = paths(left, 0)
    right_paths = paths(right, SIZE)
    weights = defaultdict(int)
    for a, b in combinations(range(len(matching)), 2):
        ra, rb = matching[a], matching[b]
        lca_left = lowest_common_ancestor(left_paths[a], left_paths[b])
        lca_right = lowest_common_ancestor(right_paths[ra], right_paths[rb])
        weights[lca_left, lca_right] += 1 if ra < rb else -1
    return {pair: weight for pair, weight in weights.items() if weight}


def components(weights):
    adjacency = defaultdict(set)
    for left, right in weights:
        adjacency[left].add(right)
        adjacency[right].add(left)
    unseen = set(adjacency)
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
        yield (left, right) if len(left) <= len(right) else (right, left)


def solve_component(weights, enumerated, optimized):
    """Enumerate signs on one side and optimize the signs on the other."""
    vectors = [
        tuple(weights.get((min(a, b), max(a, b)), 0) for a in enumerated)
        for b in optimized
    ]
    best_value = -1
    # Reversing every sign in this component preserves all edge products.
    for rest in product((-1, 1), repeat=len(enumerated) - 1):
        choice = (1, *rest)
        field = [
            sum(weight * sign for weight, sign in zip(vector, choice))
            for vector in vectors
        ]
        value = sum(map(abs, field))
        if value > best_value:
            best_value = value
            best_signs = dict(zip(enumerated, choice))
            best_signs.update(zip(optimized, (1 if entry >= 0 else -1 for entry in field)))
    return best_value, best_signs


def main():
    if sorted(PARTNERS) != list(range(SIZE)):
        raise ValueError("The matching must be a permutation")
    topology = tree(0, SIZE)
    weights = score_graph(topology, topology, PARTNERS)

    score = 0
    signs = {}
    component_sizes = []
    for enumerated, optimized in components(weights):
        value, layout = solve_component(weights, enumerated, optimized)
        score += value
        signs.update(layout)
        component_sizes.append((len(enumerated), len(optimized)))

    crossing_number, remainder = divmod(comb(SIZE, 2) - score, 2)
    layout_left = leaf_order(topology, 0, signs)
    layout_right = leaf_order(topology, SIZE, signs)
    right_positions = {leaf: index for index, leaf in enumerate(layout_right)}
    end_positions = [right_positions[PARTNERS[leaf]] for leaf in layout_left]
    literal_crossings = sum(a > b for a, b in combinations(end_positions, 2))
    if remainder or literal_crossings != crossing_number:
        raise ArithmeticError("The attaining layout disagreed with the exact optimum")

    description = newick(topology) + ";"
    print(json.dumps({
        "leaves": SIZE, "crossing_number": crossing_number, "maximum_signed_score": score,
        "component_sizes": component_sizes, "left": description, "right": description,
        "matching": PARTNERS, "layout_left": layout_left, "layout_right": layout_right,
    }))
    print(json.dumps({"interval": [str(crossing_number), str(crossing_number)]}))


if __name__ == "__main__":
    main()
