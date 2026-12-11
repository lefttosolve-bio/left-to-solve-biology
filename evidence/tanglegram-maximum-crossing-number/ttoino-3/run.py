#!/usr/bin/env python3
"""A first certified value for gamma(17): an explicit size-17 tanglegram with crt = 51.

The program embeds L, R and the perfect matching sigma (leaf i of L is matched
to leaf sigma[i] of R) and computes crt exactly with integers:
  * enumerate every layout of L (a choice of left/right child order at every
    internal node; the root flip is redundant but is kept, so 2^16 orders);
  * for each L layout and each internal node v of R with child leaf sets A, B,
    x_v = #{(a,b) in A x B : rank_L(inv[a]) > rank_L(inv[b])}, where
    inv[r] is the L-leaf matched to R-leaf r; flipping v swaps x_v with
    |A||B| - x_v, and the choices at different nodes are independent, so the
    best R layout contributes min(x_v, |A||B| - x_v) at v;
  * take the minimum over all L layouts of the sum over v.
The formula is checked in the same program against the definitional brute force
over the layouts of both trees on a fixed 6-leaf tanglegram.

No floating point, no randomness, standard library only.  Last line:
{"interval": ["51", "51"]}.
"""
import json

L = ((((0, 1), (2, 3)), ((4, 5), (9, 12))), (((8, 10), (6, 11)), ((7, 13), (14, (15, 16)))))
R = ((((0, 1), (2, 3)), ((4, 5), (6, 7))), (((8, 9), (10, 11)), ((12, 13), (14, (15, 16)))))
SIGMA = [9, 3, 15, 4, 0, 11, 5, 7, 14, 6, 1, 8, 12, 16, 10, 13, 2]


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


def crt(L, R, sigma):
    n = len(sigma)
    inv = [0] * n
    for i, r in enumerate(sigma):
        inv[r] = i
    nodes = internals(R)
    best = None
    for order in layouts(L):
        rank = {leaf: i for i, leaf in enumerate(order)}
        total = 0
        for A, B in nodes:
            x = 0
            for a in A:
                ra = rank[inv[a]]
                for b in B:
                    if ra > rank[inv[b]]:
                        x += 1
            ab = len(A) * len(B)
            total += min(x, ab - x)
        if best is None or total < best:
            best = total
    return best


def definition_crt(L, R, sigma):
    best = None
    for ol in layouts(L):
        for orr in layouts(R):
            pos = {leaf: i for i, leaf in enumerate(orr)}
            seq = [pos[sigma[leaf]] for leaf in ol]
            inv = 0
            for i in range(len(seq)):
                for j in range(i + 1, len(seq)):
                    if seq[i] > seq[j]:
                        inv += 1
            if best is None or inv < best:
                best = inv
    return best


def self_check():
    l6 = ((0, (1, 2)), ((3, 4), 5))
    r6 = (((0, 3), (1, 4)), (2, 5))
    s6 = [2, 0, 5, 1, 4, 3]
    assert crt(l6, r6, s6) == definition_crt(l6, r6, s6)


self_check()
value = crt(L, R, SIGMA)
assert value == 51, value
print(json.dumps({"interval": [str(value), str(value)]}))
