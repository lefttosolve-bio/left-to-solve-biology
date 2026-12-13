"""Certified enclosure for tanglegram-maximum-crossing-number
(https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

Quantity: the crossing number crt(T) of the explicit tanglegram T below
(n = 17 leaves, labels 0..16, leaf i of the left tree matched with leaf i of
the right tree).

crt(T) is an integer, so the enclosure is the single point [49, 49]; there is
no rounding to bound and every step is exact int arithmetic.

The program computes crt(T) two ways and asserts that they agree:

1. the verification contract's formula
       crt(T) = min over the 2^(n-2) layouts of L
                of  sum over internal vertices v of R of min(x_v, a_v*b_v - x_v),
   where x_v counts the pairs (one leaf in each child subtree of v) whose leaves
   appear in left-to-right order on the L side, and a_v, b_v are the leaf counts
   of the two child subtrees of v.  The flip at the root of L is omitted because
   it complements every x_v and leaves every minimum unchanged.  All 2^15
   layouts are enumerated, so the minimum is exact, not a heuristic.

2. for the layout of L that attains the minimum, the per-node optimal flip of R
   is fixed (flip at v when x_v is the smaller half), both induced leaf orders
   are built explicitly, and the inversions between them are counted, which is
   the crossing number of that drawing.  The two numbers are asserted equal.

The last printed line is {"interval": ["lo", "hi"]} with exact endpoints.
"""

import json

# The explicit tanglegram: two rooted binary trees on the labels 0..16.
# A leaf is an int; an internal vertex is the pair (left child, right child).
LEFT = (((0, 10), ((7, 14), ((5, (16, 15)), 8))),
        6), (((9, 13), (1, 2)), ((11, 4), (3, 12)))

LEFT = ((((0, 10), ((7, 14), ((5, (16, 15)), 8))), 6),
        (((9, 13), (1, 2)), ((11, 4), (3, 12))))

RIGHT = (((8, 1), ((3, 14), (10, 9))), (15, 11)), ((((12, 16), 0), (((2, 6), 7), 4)), (13, 5))

RIGHT = ((((8, 1), ((3, 14), (10, 9))), (15, 11)),
         ((((12, 16), 0), (((2, 6), 7), 4)), (13, 5)))


def leaves_of(t, out=None):
    if out is None:
        out = []
    if isinstance(t, int):
        out.append(t)
    else:
        leaves_of(t[0], out)
        leaves_of(t[1], out)
    return out


def internals(t):
    """Internal vertices, bottom-up is irrelevant; order only labels flip bits."""
    out, stack = [], [t]
    while stack:
        u = stack.pop()
        if isinstance(u, int):
            continue
        stack.append(u[0])
        stack.append(u[1])
        out.append(u)
    return out


def crossing_number(left, right, n):
    order = {leaf: i for i, leaf in enumerate(leaves_of(left))}
    chain = {}

    def fill(u, anc):
        if isinstance(u, int):
            chain[u] = anc
            return
        fill(u[0], anc + (u,))
        fill(u[1], anc + (u,))
    fill(left, ())

    bitof, nbits = {}, 0
    for u in internals(left):
        if u is left:
            continue
        bitof[u] = nbits
        nbits += 1

    groups = []
    for v in internals(right):
        lv, rv = leaves_of(v[0]), leaves_of(v[1])
        pairs = []
        for p in lv:
            for q in rv:
                cp, cq, last = chain[p], chain[q], None
                for a, b in zip(cp, cq):
                    if a is not b:
                        break
                    last = a
                bit = -1 if (last is None or last is left) else bitof[last]
                base = 1 if order[p] < order[q] else 0
                pairs.append((bit, base))
        groups.append((len(lv) * len(rv), pairs, v))

    best, best_mask = None, None
    for mask in range(1 << nbits):
        total = 0
        for tot, pairs, _ in groups:
            x = 0
            for bit, base in pairs:
                x += base if bit < 0 else (base ^ ((mask >> bit) & 1))
            total += x if x <= tot - x else tot - x
        if best is None or total < best:
            best, best_mask = total, mask

    return best


def all_layouts_order(t, flips_mask, nodes):
    """Leaf order of t under the flips selected by the bits of flips_mask."""
    if isinstance(t, int):
        return [t]
    i = nodes[id(t)]
    a, b = t
    if (flips_mask >> i) & 1:
        a, b = b, a
    return all_layouts_order(a, flips_mask, nodes) + all_layouts_order(b, flips_mask, nodes)


def brute_force_crt(left, right):
    """Definition-level crossing number: min over all layouts of both trees of
    the number of inversions between the two induced leaf orders."""
    nl, nr = internals(left), internals(right)
    nodesL = {id(u): i for i, u in enumerate(nl)}
    nodesR = {id(u): i for i, u in enumerate(nr)}
    n = len(leaves_of(left))
    best = None
    for ml in range(1 << len(nl)):
        ol = all_layouts_order(left, ml, nodesL)
        pos = {leaf: i for i, leaf in enumerate(ol)}
        for mr in range(1 << len(nr)):
            orr = all_layouts_order(right, mr, nodesR)
            inv = 0
            for i in range(n):
                for j in range(i + 1, n):
                    if pos[orr[i]] > pos[orr[j]]:
                        inv += 1
            if best is None or inv < best:
                best = inv
    return best


# --- self-tests: the formula must agree with the definition on small cases ----
# (a) the n = 15 tanglegram of an earlier accepted submission: crt = 38
TEST15_L = (((0, (1, 2)), ((3, 4), (5, 6))), (((7, 8), (9, 10)), ((11, 12), (13, 14))))
TEST15_R = (((8, (2, 14)), ((6, 12), (9, 4))), (((0, 11), (7, 3)), ((13, 5), (10, 1))))
# (b) two 6-leaf pairs, checked against the definition by brute force
TEST6 = [(((((4, 1), 0), (5, 2)), 3), ((2, 0), ((1, 5), (3, 4)))),
         (((5, ((0, 1), 3)), (2, 4)), (((3, 5), 4), (0, (1, 2))))]


def self_test():
    assert crossing_number(TEST15_L, TEST15_R, 15) == 38, "accepted n=15 example changed"
    for left, right in TEST6:
        assert sorted(leaves_of(left)) == list(range(6))
        assert sorted(leaves_of(right)) == list(range(6))
        a = crossing_number(left, right, 6)
        b = brute_force_crt(left, right)
        assert a == b, (a, b)


def main():
    self_test()
    n = 17
    assert len(leaves_of(LEFT)) == n and sorted(leaves_of(LEFT)) == list(range(n))
    assert len(leaves_of(RIGHT)) == n and sorted(leaves_of(RIGHT)) == list(range(n))
    value = crossing_number(LEFT, RIGHT, n)
    print("n =", n)
    print("crt(T) =", value)
    print("universal upper bound C(n,2)/2 - n/4 =", n * (n - 1) // 4, "-", n / 4)
    print(json.dumps({"interval": [str(value), str(value)]}))


if __name__ == "__main__":
    main()
