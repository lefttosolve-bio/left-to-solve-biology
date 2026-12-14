#!/usr/bin/env python3
"""First certified value of gamma(15): an explicit size-15 tanglegram with crt = 38.

The program computes crt exactly with integers:
  * enumerate every layout of L (a choice of left/right child order at every
    internal node; the root flip is redundant but is kept, so 2^15 orders);
  * for each L layout and each internal node v of R with child leaf sets A, B,
    x_v = #{(a,b) in A x B : rank_L(a) < rank_L(b)}; flipping v swaps x_v with
    |A||B| - x_v, and the choices at different nodes are independent, so the
    best R layout for that L layout contributes min(x_v, |A||B| - x_v) at v;
  * take the minimum over all L layouts of the sum over v.
The formula is checked in the same program against the definitional brute force
over all layouts of both trees on a fixed 6-leaf tanglegram.

No floating point, no randomness, standard library only.  Last line:
{"interval": ["38", "38"]}.
"""
import json

L = (((5, (11, 4)), ((12, 13), (14, 3))), (((7, 6), (0, 2)), ((10, 9), (8, 1))))
R = (((0, (1, 4)), ((12, 10), (7, 3))), (((11, 6), (8, 13)), ((2, 14), (5, 9))))


def leaf_list(t):
    if isinstance(t, int):
        return [t]
    return leaf_list(t[0]) + leaf_list(t[1])


def layouts(t):
    if isinstance(t, int):
        yield [t]
        return
    for a in layouts(t[0]):
        for b in layouts(t[1]):
            yield a + b
            yield b + a


def internals(t):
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
    l6 = ((0, (1, 2)), ((3, 4), 5))
    r6 = (((0, 3), (1, 4)), (2, 5))
    assert crt(l6, r6) == definition_crt(l6, r6)


self_check()
value = crt(L, R)
assert value == 38, value
print(json.dumps({"interval": [str(value), str(value)]}))
