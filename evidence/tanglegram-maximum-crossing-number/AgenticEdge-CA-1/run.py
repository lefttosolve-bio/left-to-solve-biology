"""Exact crossing number of the specified 29-leaf tanglegram."""
from itertools import product
import json

# The matching is equality of leaf labels. Each list below is split recursively
# after floor(length/2) entries. The two lists give the children of the left root.
A = [7, 12, 0, 10, 3, 14, 5, 2, 13, 4, 8, 11, 6, 1, 9]
B = [20, 15, 28, 25, 16, 22, 19, 24, 18, 26, 17, 27, 23, 21]


def balanced(items):
    if len(items) == 1:
        return items[0]
    mid = len(items) // 2
    return balanced(items[:mid]), balanced(items[mid:])


def cuts(tree, out):
    if isinstance(tree, int):
        return [tree]
    a = cuts(tree[0], out)
    b = cuts(tree[1], out)
    out.append((a, b))
    return a + b


def orders(tree, root=False):
    if isinstance(tree, int):
        yield [tree]
        return
    for a, b in product(orders(tree[0]), orders(tree[1])):
        yield a + b
        if not root:
            yield b + a


def crossing_number():
    left_cuts = []
    labels = cuts((balanced(A), balanced(B)), left_cuts)
    assert sorted(labels) == list(range(29))
    # Right tree = balanced tree on 15 blocks. Block i<14 has leaves
    # i and i+15; block 14 is the singleton 14. Its cherries can all be
    # oriented to follow the chosen left order, at cost zero.
    groups = [[i, i + 15] for i in range(14)] + [[14]]
    assert sorted(sum(groups, [])) == sorted(labels)
    split_pairs = [[(x % 15, y % 15) for x in a for y in b if x % 15 != y % 15]
                   for a, b in left_cuts]
    assert sum(map(len, split_pairs)) == 29 * 28 // 2 - 14
    best = 29 * 28 // 2
    count = 0
    for order in orders(balanced(list(range(15))), root=True):
        pos = {block: i for i, block in enumerate(order)}
        cost = 0
        for pairs in split_pairs:
            inversions = sum(pos[x] > pos[y] for x, y in pairs)
            cost += min(inversions, len(pairs) - inversions)
        best = min(best, cost)
        count += 1
    assert count == 2**13
    return best


if __name__ == "__main__":
    value = str(crossing_number())
    print(json.dumps({"interval": [value, value]}))
