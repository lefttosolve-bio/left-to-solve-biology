"""An exact crossing certificate for a 257-leaf tanglegram."""
from itertools import product
from collections import defaultdict
from math import comb
import json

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


def perfect(labels):
    if len(labels) == 1:
        return labels[0]
    half = len(labels) // 2
    return perfect(labels[:half]),perfect(labels[half:])



def seed_trees():
    """Rebuild the 256-leaf witness from atlasruntime's pull request #299."""
    side = range(16)
    cherries = range(8)
    local = []
    for row in side:
        character = row % 8
        bits = [
            ((character & cherry).bit_count() + int(row >= 8 and cherry == 0)) % 2
            for cherry in cherries
        ]
        cluster = tuple(
            map_leaves(LOCAL_EIGHT[character], {
                cherry: 2 * cherry + (bits[cherry] ^ half) for cherry in cherries
            })
            for half in range(2)
        )
        local.append(cluster)
    macro = perfect(list(side))
    left = map_leaves(macro, {
        row: map_leaves(local[row], {col: 16 * row + col for col in side})
        for row in side
    })
    right = map_leaves(macro, {
        col: map_leaves(local[col], {row: 16 * row + col for row in side})
        for col in side
    })
    return left,right


def map_leaves(tree, labels):
    if isinstance(tree, int):
        return labels[tree]
    return tuple(map_leaves(child, labels) for child in tree)


def add_leaf(tree, sibling, label):
    if isinstance(tree, int):
        return (tree, label) if tree == sibling else tree
    return tuple(add_leaf(child, sibling, label) for child in tree)


def collect_pairs(tree, first_node):
    """Index internal nodes in postorder and record each leaf pair at its split."""
    pairs = {}
    node = first_node

    def visit(part):
        nonlocal node
        if isinstance(part, int):
            return [part]
        left, right = map(visit, part)
        for a, b in product(left, right):
            pair, sign = ((a, b), 1) if a < b else ((b, a), -1)
            pairs[pair] = node, sign
        node += 1
        return left + right

    labels = visit(tree)
    return labels, pairs, node


def factor_index(variables, bits):
    return sum(bits[node] << offset for offset, node in enumerate(variables))


def maximize(factors):
    """Eliminate each binary flip by taking its maximum at fixed neighbour flips."""
    decisions = []
    constant = 0
    maximum_width = 0
    while factors:
        neighbours = defaultdict(set)
        for variables in factors:
            for node in variables:
                neighbours[node].update(variables)
        node = min(neighbours, key=lambda item: (len(neighbours[item]), item))
        remaining = tuple(sorted(neighbours[node] - {node}))
        maximum_width = max(maximum_width, len(remaining))
        involved = [
            (variables, factors.pop(variables))
            for variables in list(factors)
            if node in variables
        ]

        values = []
        choices = []
        for mask in range(1 << len(remaining)):
            bits = {item: (mask >> offset) & 1 for offset, item in enumerate(remaining)}
            scores = []
            for flip in (0, 1):
                bits[node] = flip
                scores.append(sum(table[factor_index(variables, bits)]
                                  for variables, table in involved))
            choice = int(scores[1] > scores[0])
            values.append(scores[choice])
            choices.append(choice)
        decisions.append((node, remaining, choices))
        if remaining:
            previous = factors.get(remaining, (0,) * len(values))
            factors[remaining] = tuple(a + b for a, b in zip(previous, values, strict=True))
        else:
            constant += values[0]

    flips = {}
    for node, remaining, choices in reversed(decisions):
        flips[node] = choices[factor_index(remaining, flips)]
    return constant, flips, maximum_width


def leaf_order(tree, first_node, flips):
    node = first_node

    def visit(part):
        nonlocal node
        if isinstance(part, int):
            return [part]
        left, right = map(visit, part)
        flip = flips.get(node, 0)
        node += 1
        return right + left if flip else left + right

    return visit(tree)


def exact_crossings(left, right, size):
    left_labels, left_pairs, right_start = collect_pairs(left, 0)
    right_labels, right_pairs, _ = collect_pairs(right, right_start)
    labels = list(range(size))
    if sorted(left_labels) != labels or sorted(right_labels) != labels:
        raise ValueError("Each label must occur once in each tree")
    pair_count = comb(size, 2)
    if len(left_pairs) != pair_count or len(right_pairs) != pair_count:
        raise ValueError("Each pair of labels must have exactly one split in each tree")

    weights = defaultdict(int)
    for pair, (left_node, left_sign) in left_pairs.items():
        right_node, right_sign = right_pairs[pair]
        weights[left_node, right_node] += left_sign * right_sign
    factors = {
        nodes: (weight, -weight, -weight, weight)
        for nodes, weight in weights.items()
        if weight
    }
    agreement, flips, width = maximize(factors)
    minimum, remainder = divmod(pair_count - agreement, 2)
    if remainder or minimum < 0:
        raise ArithmeticError("The signed score does not encode a crossing count")

    left_order = leaf_order(left, 0, flips)
    right_order = leaf_order(right, right_start, flips)
    position = {label: offset for offset, label in enumerate(right_order)}
    counted = sum(
        position[a] > position[b]
        for offset, a in enumerate(left_order)
        for b in left_order[offset + 1:]
    )
    if counted != minimum:
        raise ArithmeticError("Direct crossing count does not match the exact optimum")
    return minimum, width, left_order, right_order


def newick(tree):
    if isinstance(tree, int):
        return str(tree)
    return "(" + ",".join(map(newick, tree)) + ")"


def main():
    left, right = seed_trees()
    seed_minimum, _, _, _ = exact_crossings(left, right, 256)
    if seed_minimum != 16044:
        raise ArithmeticError("The published seed did not reproduce")

    left = add_leaf(left, sibling=0, label=256)
    right = add_leaf(right, sibling=255, label=256)
    minimum, width, left_order, right_order = exact_crossings(left, right, 257)
    print(json.dumps({
        "n": 257,
        "left": newick(left) + ";",
        "right": newick(right) + ";",
        "matching": [[i, i] for i in range(257)],
        "left_order": left_order,
        "right_order": right_order,
        "elimination_width": width,
        "seed_minimum": seed_minimum,
    }))
    print(json.dumps({"interval": [str(minimum), str(minimum)]}))


if __name__ == "__main__":
    main()
