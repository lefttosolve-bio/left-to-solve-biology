"""Certified crt value for an explicit size-17 tanglegram.

The two rooted binary trees are drawn with a fixed seed (reproducible from this
file), the matching is the identity on leaf labels 0..16, and `crt` is computed
by minimising exactly over all 2^15 layouts of the left tree (the root flip is
irrelevant), summing over internal vertices v of the right tree the minimum of
`x_v` and `a_v*b_v - x_v`, where `x_v` counts pairs (one leaf from each child
subtree of v) that appear in left-to-right order on the left side.

Integer arithmetic only.  Prints the interval [crt, crt] on the last line.
"""
import json
import random

N = 17
random.seed(12345)


def rand_tree(leaves):
    labels = list(leaves)
    if len(labels) == 1:
        return ('L', labels[0])
    k = random.randrange(1, len(labels))
    random.shuffle(labels)
    return ('N', rand_tree(labels[:k]), rand_tree(labels[k:]))


def internal_nodes(t):
    out = []

    def go(x):
        if x[0] == 'N':
            out.append(x)
            go(x[1])
            go(x[2])

    go(t)
    return out


def leaf_order(t, flips):
    out = []

    def go(x):
        if x[0] == 'L':
            out.append(x[1])
            return
        l, r = x[1], x[2]
        if flips.get(id(x), False):
            go(r)
            go(l)
        else:
            go(l)
            go(r)

    go(t)
    return out


def leaf_sets(t):
    res = {}

    def go(x):
        if x[0] == 'L':
            return [x[1]]
        ls = go(x[1])
        rs = go(x[2])
        res[id(x)] = (ls, rs)
        return ls + rs

    go(t)
    return res


def crt(L, R, n):
    internals_L = internal_nodes(L)
    internals_R = internal_nodes(R)
    sets = leaf_sets(R)
    best = None
    for mask in range(1 << len(internals_L)):
        flips = {}
        for i, node in enumerate(internals_L):
            flips[id(node)] = bool((mask >> i) & 1)
        order = leaf_order(L, flips)
        pos = [0] * n
        for idx, lab in enumerate(order):
            pos[lab] = idx
        total = 0
        for node in internals_R:
            ls, rs = sets[id(node)]
            a, b = len(ls), len(rs)
            x = 0
            for u in ls:
                pu = pos[u]
                for w in rs:
                    if pu < pos[w]:
                        x += 1
            total += min(x, a * b - x)
        if best is None or total < best:
            best = total
    return best


L = rand_tree(range(N))
R = rand_tree(range(N))
c = crt(L, R, N)
print('L =', L)
print('R =', R)
print('matching = identity on leaf labels 0..', N - 1)
print(json.dumps({"interval": [str(c), str(c)]}))
