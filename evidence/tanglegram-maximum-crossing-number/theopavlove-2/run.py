"""Certified enclosure for tanglegram-maximum-crossing-number
(https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

Quantity: the crossing number crt(T) of the explicit tanglegram T below
(n = 15 leaves).

Exact integer arithmetic only: crt(T) is an integer and the program computes it
exactly by the formula stated in the problem's verification contract,

    crt(T) = min over the 2^(n-2) layouts of L
             of  sum over internal vertices v of R of min(x_v, a_v*b_v - x_v),

where x_v counts the pairs (one leaf in each child subtree of v) whose leaves
appear in left-to-right order on the L side.  The flip at the root of L is
irrelevant (it complements every x_v, leaving each minimum unchanged), hence
2^(n-2) layouts.  Leaf i of L is matched with leaf i of R (same label).

As an independent check the program recomputes, for every layout of L, the same
number a second way: it fixes the per-vertex optimal flips of R, builds both
leaf orders and counts the inversions between them; the two values are asserted
equal on every layout.

The last printed line is {"interval": ["lo", "hi"]} with exact endpoints.
"""

import json
from fractions import Fraction

# ---------------------------------------------------------------------------
# The explicit tanglegram: two rooted binary trees on the labels 0..14.
# A leaf is an int; an internal vertex is the pair (left child, right child).
LEFT = (((0, (1, 2)), ((3, 4), (5, 6))),
        (((7, 8), (9, 10)), ((11, 12), (13, 14))))
RIGHT = (((8, (2, 14)), ((6, 12), (9, 4))),
         (((0, 11), (7, 3)), ((13, 5), (10, 1))))


def leaves_of(t):
    if isinstance(t, int):
        return [t]
    out = []
    for child in t:
        out.extend(leaves_of(child))
    return out


def internal_nodes(t):
    """Bottom-up list of (vertex, left subtree, right subtree)."""
    out = []
    stack = [t]
    while stack:
        node = stack.pop()
        if isinstance(node, int):
            continue
        stack.append(node[0])
        stack.append(node[1])
        out.append((node, node[0], node[1]))
    return out


def order_of(t, flips):
    """Leaf order of t under the layout given by flips (dict vertex -> bool)."""
    if isinstance(t, int):
        return [t]
    left, right = t
    if flips.get(t):
        left, right = right, left
    return order_of(left, flips) + order_of(right, flips)


def crossing_number(left, right):
    """Exact minimum crossing number, by the contract's formula."""
    n = len(leaves_of(left))
    assert sorted(leaves_of(left)) == list(range(n)), "left leaves must be 0..n-1"
    assert sorted(leaves_of(right)) == list(range(n)), "right leaves must be 0..n-1"

    rnodes = []
    for v, lsub, rsub in internal_nodes(right):
        lmask = 0
        for a in leaves_of(lsub):
            lmask |= 1 << a
        rnodes.append((v, lsub, rsub, lmask, leaves_of(lsub), leaves_of(rsub)))

    # the flip at the root of L is irrelevant: it complements every x_v
    free = [v for v, _, _ in internal_nodes(left) if v != left]
    best = None
    for mask in range(1 << len(free)):
        order = order_of(left, {free[i]: bool(mask >> i & 1) for i in range(len(free))})
        pos = [0] * n
        for i, a in enumerate(order):
            pos[a] = i
        total = 0
        flips_r = {}
        for v, lsub, rsub, lmask, lside, rside in rnodes:
            x = 0
            for a in lside:
                pa = pos[a]
                for b in rside:
                    if pa < pos[b]:
                        x += 1
            prod = len(lside) * len(rside)
            # unflipped: every pair of the left child precedes one of the right
            # child on the R side, so the contribution is prod - x;
            # flipped: the two children are exchanged and it is x.
            if 2 * x <= prod:
                total += x
                flips_r[v] = True
            else:
                total += prod - x
                flips_r[v] = False
        # independent recomputation for this layout: inversions between the orders
        order_r = order_of(right, flips_r)
        pos_r = [0] * n
        for i, a in enumerate(order_r):
            pos_r[a] = i
        inversions = 0
        for i in range(n):
            ai = order[i]
            for j in range(i + 1, n):
                if pos_r[ai] > pos_r[order[j]]:
                    inversions += 1
        assert inversions == total, (mask, inversions, total)
        if best is None or total < best:
            best = total
    return best


def main():
    n = len(leaves_of(LEFT))
    crt = crossing_number(LEFT, RIGHT)
    upper = Fraction(n * (n - 1), 4) - Fraction(n, 4)   # published upper bound
    print(json.dumps({"tanglegram": {
        "n": n,
        "left": LEFT,
        "right": RIGHT,
        "matching": [[i, i] for i in range(n)],
    }}))
    print(json.dumps({"note": "layouts checked: %d; gamma(%d) <= %s by the published bound"
                             % (1 << (n - 2), n, upper)}))
    print(json.dumps({"interval": [str(Fraction(crt)), str(Fraction(crt))]}))


if __name__ == "__main__":
    main()
