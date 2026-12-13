#!/usr/bin/env python3
"""Explicit size-16 tanglegram with crossing number 46 (published lower bound: 44).

Tanglegram T = (L, R, sigma): two rooted binary trees with leaves labelled 0..15,
matched by sigma = identity (leaf i of L is matched to leaf i of R).

crt(T) is computed exactly, in integer arithmetic, by the contract's formula:
    crt(T) = min over the 2^(n-1) layouts of L of
             sum over internal nodes v of R of  min(x_v, a_v*b_v - x_v),
where a_v, b_v are the leaf counts of the two child subtrees of v and x_v counts the
pairs (one leaf of each child subtree) whose leaf of the first child subtree comes
before its partner in the left-to-right order fixed by the L layout.
For each v the two possible child orders of v give x_v and a_v*b_v - x_v crossings,
and the pairs are partitioned by their lowest common ancestor in R, so the per-node
minimum is attained simultaneously by one layout of R. Nothing is estimated: every
loop below is over a finite complete enumeration and every value is a Python int.
"""
import itertools
import sys

N = 16

# L: the balanced tree on leaves 0..15 in natural order.
L = ('N', ('N', ('N', ('N', 0, 1), ('N', 2, 3)), ('N', ('N', 4, 5), ('N', 6, 7))),
          ('N', ('N', ('N', 8, 9), ('N', 10, 11)), ('N', ('N', 12, 13), ('N', 14, 15))))
# R: the tree found by local search inside the family of pairs of rooted binary trees.
R = ('N', ('N', ('N', 9, 0), ('N', ('N', 7, ('N', 3, 12)), ('N', ('N', 5, 11), 14))),
          ('N', ('N', ('N', 1, 15), ('N', 10, 6)), ('N', ('N', 2, 13), ('N', 8, 4))))


def leaves(t):
    if isinstance(t, int):
        return [t]
    return leaves(t[1]) + leaves(t[2])


def internals(t):
    """every internal node as the pair of leaf lists of its two child subtrees"""
    out = []

    def rec(u):
        if isinstance(u, int):
            return [u]
        a = rec(u[1])
        b = rec(u[2])
        out.append((a, b))
        return a + b

    rec(t)
    return out


def layouts(t):
    """every left-to-right leaf order obtained by choosing a child order at each node"""
    if isinstance(t, int):
        return [(t,)]
    a = layouts(t[1])
    b = layouts(t[2])
    out = []
    for x in a:
        for y in b:
            out.append(x + y)
            out.append(y + x)
    return out


def newick(t):
    if isinstance(t, int):
        return str(t)
    return '(' + newick(t[1]) + ',' + newick(t[2]) + ')'


def crt(L, R):
    nodes = internals(R)
    best = None
    count = 0
    for order in layouts(L):
        count += 1
        pos = [0] * N
        for i, leaf in enumerate(order):
            pos[leaf] = i
        total = 0
        for A, B in nodes:
            x = 0
            for i in A:
                pi = pos[i]
                for j in B:
                    if pi < pos[j]:
                        x += 1
            m = len(A) * len(B)
            total += x if x < m - x else m - x
        if best is None or total < best:
            best = total
    return best, count


def main():
    for t, name in ((L, 'L'), (R, 'R')):
        lab = sorted(leaves(t))
        assert lab == list(range(N)), (name, lab)
    value, count = crt(L, R)
    assert count == 2 ** (N - 1), count
    print('tanglegram of size', N)
    print('sigma (matching): identity, leaf i of L is matched to leaf i of R')
    print('L newick:', newick(L))
    print('R newick:', newick(R))
    print('layouts of L enumerated:', count)
    print('crt(T) =', value)
    sys.stdout.write('{"interval": ["%d", "%d"]}\n' % (value, value))


if __name__ == '__main__':
    main()
