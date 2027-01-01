#!/usr/bin/env python3
"""First certified value of gamma(13): an explicit size-13 tanglegram with crt = 25.

A tanglegram is two rooted binary trees L, R on the same 13 leaves plus a perfect
matching (here the identity).  crt(T) is the minimum over layouts of L and R of the
number of pairs of matching edges whose leaf order is reversed between L and R.

The program computes crt exactly, with integers only:
  * enumerate every layout of L (a layout is a choice of left/right child order at
    every internal node; the root flip is irrelevant but is kept, so 2^12 orders);
  * for each L layout and each internal node v of R with child leaf sets A, B,
    let x_v be the number of pairs (a, b) in A x B with rank_L(a) < rank_L(b).
    Flipping v alone swaps x_v and |A||B| - x_v crossings, so the best R layout
    contributes min(x_v, |A||B| - x_v) independently at each v;
  * take the minimum over the L layouts of the sum over v.
The formula is checked in this same program against the definitional brute force
over all layouts of both trees on a fixed 6-leaf tanglegram.

No floating point, no randomness, standard library only.  Expected run time < 1 s.
The last line is {"interval": ["25", "25"]}.
"""
import json

# Leaves are 0..12; internal nodes are nested tuples (left, right).
L = (((11, (1, 6)), (5, (7, 3))), ((12, (2, 9)), ((4, 8), (10, 0))))
R = (((4, (7, 10)), (5, (6, 2))), ((0, (1, 9)), ((11, 12), (8, 3))))


def leaf_list(t):
    if isinstance(t, int):
        return [t]
    return leaf_list(t[0]) + leaf_list(t[1])


def layouts(t):
    """All leaf orders obtained by flipping children at internal nodes."""
    if isinstance(t, int):
        yield [t]
        return
    for a in layouts(t[0]):
        for b in layouts(t[1]):
            yield a + b
            yield b + a


def internals(t):
    """(leaf set of left child, leaf set of right child) for every internal node."""
    out = []

    def rec(x):
        if isinstance(x, int):
            return
        out.append((leaf_list(x[0]), leaf_list(x[1])))
        rec(x[0])
        rec(x[1])

    rec(t)
    return out


def crt(L, R):
    nodes = internals(R)
    best = None
    for order in layouts(L):
        rank = {leaf: i for i, leaf in enumerate(order)}
        total = 0
        for A, B in nodes:
            x = 0
            for a in A:
                ra = rank[a]
                for b in B:
                    if ra < rank[b]:
                        x += 1
            ab = len(A) * len(B)
            total += min(x, ab - x)
        if best is None or total < best:
            best = total
    return best


def definition_crt(L, R):
    """Definitional brute force over the layouts of both trees (small n only)."""
    best = None
    for ol in layouts(L):
        for orr in layouts(R):
            pos = {leaf: i for i, leaf in enumerate(orr)}
            inv = 0
            for i in range(len(ol)):
                for j in range(i + 1, len(ol)):
                    if pos[ol[i]] > pos[ol[j]]:
                        inv += 1
            if best is None or inv < best:
                best = inv
    return best


def self_check():
    # A fixed 6-leaf tanglegram: the formula and the definition must agree.
    l6 = ((0, (1, 2)), ((3, 4), 5))
    r6 = (((0, 3), (1, 4)), (2, 5))
    assert crt(l6, r6) == definition_crt(l6, r6)


self_check()
value = crt(L, R)
assert value == 25, value
print(json.dumps({"interval": [str(value), str(value)]}))
