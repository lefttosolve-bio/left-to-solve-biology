"""Certified tangle crossing numbers crt(T) of explicit tanglegrams
(https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

A tanglegram T = (L, R, sigma): L and R are rooted binary trees with n leaves each, written below as nested
pairs (a leaf is 1); the leaves of each tree are numbered 0..n-1 from left to right in that writing; leaf i
of L is matched to leaf sigma[i] of R.  A layout chooses, at every internal vertex of L and of R, the order
of its two children.  Its crossing number is the number of pairs of matching edges whose ends come in
opposite orders on the two sides.  crt(T) is the minimum over all layouts, and gamma(n) is the maximum of
crt over all size-n tanglegrams, so every value computed here is a lower bound on gamma(n).

Method (exact, integers only; no floating point anywhere).
(a) Fix an order of the leaves of L.  A pair of matching edges whose R-ends have lowest common ancestor v in
    R changes its crossing status exactly when v is flipped, and no other flip in R touches it.  So the best
    layout of R for that order costs the sum over internal vertices v of R of min(x_v, p_v - x_v), where
    p_v is the number of pairs with R-ancestor v and x_v the number of them that cross when v is not flipped.
(b) A cherry of L is an internal vertex whose two children are leaves.  Flipping it changes the status of
    one pair only (its own two leaves) and of nothing else, whatever the rest of the layout is.  So in an
    optimal layout each of these pairs is uncrossed, and they can be left out: crt(T) is the minimum, over
    the flips of the NON-cherry internal vertices of L, of the sum in (a) taken over the other pairs.
crt(..., reduced=True) enumerates every such order of L explicitly and uses (a) and (b): 2^7 orders for the
complete binary tree with 16 leaves, 2^15 for the one with 32 leaves.  crt(..., reduced=False) enumerates
every order of L with all flips (2^15 orders for 16 leaves) and uses (a) only.

Checks made on every run, all of which must pass before the interval is printed:
 1. for each tanglegram, an explicit layout of both trees is rebuilt and its crossings are recounted pair by
    pair; the count must equal the minimum found (so the value is attained);
 2. both methods are compared with a brute force over ALL layouts of BOTH trees (every pair of leaf orders,
    crossings recounted pair by pair) on 60 pseudo-random tanglegrams of sizes 4 to 7 and on a size-8
    tanglegram of crossing number 9, the known value of gamma(8);
 3. both methods agree on the size-16 tanglegram.

Python 3.12, standard library and NumPy (int64 arrays only).  Run time: a few seconds.
"""
import json
import random
from fractions import Fraction

import numpy as np

# ---------------------------------------------------------------------------------------------------------
B2 = (1, 1)
B4 = (B2, B2)
B8 = (B4, B4)
B16 = (B8, B8)                      # the complete binary tree with 16 leaves
B32 = (B16, B16)                    # the complete binary tree with 32 leaves

# Size 16: L = R = B16.
SIGMA16 = [8, 2, 6, 13, 1, 14, 5, 11, 12, 0, 9, 4, 3, 10, 15, 7]
EXPECTED16 = 48
# Size 32: L = R = B32.
SIGMA32 = [30, 6, 11, 19, 12, 23, 3, 24, 28, 5, 20, 15, 8, 17, 1, 27, 14, 25, 7, 18, 21, 2, 9, 29, 4, 16, 13, 26, 0, 22, 10, 31]
EXPECTED32 = 220
# ---------------------------------------------------------------------------------------------------------


def size(t):
    return 1 if t == 1 else size(t[0]) + size(t[1])


def newick(t, lo=0):
    """Newick string of a nested-pair tree, leaves named by their left-to-right number."""
    if t == 1:
        return str(lo)
    return "(" + newick(t[0], lo) + "," + newick(t[1], lo + size(t[0])) + ")"


def leaf_orders(t, lo=0, keep_cherries=False):
    """Every left-to-right order of the leaves obtainable by flipping internal vertices, as tuples.
    With keep_cherries, the cherries (vertices with two leaf children) are never flipped."""
    if t == 1:
        return [(lo,)]
    a = leaf_orders(t[0], lo, keep_cherries)
    b = leaf_orders(t[1], lo + size(t[0]), keep_cherries)
    straight = [x + y for x in a for y in b]
    if keep_cherries and t == (1, 1):
        return straight
    return straight + [y + x for x in a for y in b]


def internal_vertices(t, lo=0):
    """For every internal vertex: (leaves of its first child, leaves of its second child)."""
    if t == 1:
        return []
    k = size(t[0])
    here = [(list(range(lo, lo + k)), list(range(lo + k, lo + size(t))))]
    return here + internal_vertices(t[0], lo) + internal_vertices(t[1], lo + k)


def crossings(order_l, order_r, sigma):
    """Crossing number of one layout, recounted pair by pair (Python integers)."""
    n = len(sigma)
    pos_r = [0] * n
    for p, leaf in enumerate(order_r):
        pos_r[leaf] = p
    seq = [pos_r[sigma[leaf]] for leaf in order_l]
    return sum(1 for i in range(n) for j in range(i + 1, n) if seq[i] > seq[j])


def crt(l_tree, r_tree, sigma, reduced):
    """Exact tangle crossing number and a layout (order of L, order of R) attaining it.
    reduced=False: every flip of L is enumerated, step (a) only.
    reduced=True:  cherries of L are not enumerated and their pairs are left out, steps (a) and (b)."""
    n = size(l_tree)
    assert size(r_tree) == n and sorted(sigma) == list(range(n))
    inv = [0] * n                                   # inv[r] = the leaf of L matched to leaf r of R
    for i, r in enumerate(sigma):
        inv[r] = i
    cherries = [(f[0], s[0]) for f, s in internal_vertices(l_tree) if len(f) == 1 and len(s) == 1]
    skipped = set(cherries) if reduced else set()   # pairs of L-leaves left out of the count
    orders = np.array(leaf_orders(l_tree, 0, reduced), dtype=np.int64)
    n_flipped = (n - 1) - (len(cherries) if reduced else 0)
    assert orders.shape == (1 << n_flipped, n)      # every combination of the enumerated flips, once each
    pos = np.empty_like(orders)                     # pos[k, leaf] = position of that leaf of L in order k
    np.put_along_axis(pos, orders, np.tile(np.arange(n, dtype=np.int64), (len(orders), 1)), axis=1)
    verts = internal_vertices(r_tree)
    total = np.zeros(len(orders), dtype=np.int64)
    per_vertex = []
    counted = 0
    for first, second in verts:
        # x = number of counted pairs (a in first, b in second) that cross when this vertex of R is not
        # flipped, i.e. when a is drawn before b on the R side: they cross iff the L-partner of a comes
        # after the L-partner of b.  p = number of counted pairs at this vertex.
        x = np.zeros(len(orders), dtype=np.int64)
        p = 0
        for a in first:
            for b in second:
                if (min(inv[a], inv[b]), max(inv[a], inv[b])) in skipped:
                    continue
                x += (pos[:, inv[a]] > pos[:, inv[b]])
                p += 1
        counted += p
        per_vertex.append((x, p))
        total += np.minimum(x, p - x)
    assert counted + len(skipped) == n * (n - 1) // 2          # every pair is at exactly one vertex of R
    k = int(np.argmin(total))
    value = int(total[k])

    # A layout attaining the value: order k of L; in R flip exactly the vertices where flipping is cheaper;
    # then (reduced case) put each cherry of L in the order of its partners on the R side.
    flip = {}
    for (first, second), (x, p) in zip(verts, per_vertex):
        flip[(first[0], second[-1])] = int(x[k]) > p - int(x[k])

    def order_r(t, lo=0):
        if t == 1:
            return (lo,)
        m = size(t[0])
        a, b = order_r(t[0], lo), order_r(t[1], lo + m)
        return b + a if flip[(lo, lo + size(t) - 1)] else a + b

    w_r = order_r(r_tree)
    w_l = [int(v) for v in orders[k]]
    if reduced:
        pos_r = {leaf: p for p, leaf in enumerate(w_r)}
        for i, j in cherries:
            pi, pj = w_l.index(i), w_l.index(j)
            assert abs(pi - pj) == 1                 # the two leaves of a cherry are adjacent in every order
            if (pi < pj) != (pos_r[sigma[i]] < pos_r[sigma[j]]):
                w_l[pi], w_l[pj] = w_l[pj], w_l[pi]
    assert crossings(w_l, w_r, sigma) == value       # the minimum is attained by this explicit layout
    return value, (w_l, list(w_r))


def brute_force(l_tree, r_tree, sigma):
    """Minimum over every layout of both trees, crossings recounted pair by pair. Small sizes only."""
    return min(crossings(a, b, sigma) for a in leaf_orders(l_tree) for b in leaf_orders(r_tree))


def random_tree(n, rng):
    if n == 1:
        return 1
    k = rng.randint(1, n - 1)
    return (random_tree(k, rng), random_tree(n - k, rng))


def self_test():
    rng = random.Random(20261210)
    for n in (4, 5, 6, 7):
        for _ in range(15):
            lt, rt = random_tree(n, rng), random_tree(n, rng)
            sg = rng.sample(range(n), n)
            b = brute_force(lt, rt, sg)
            assert crt(lt, rt, sg, False)[0] == b == crt(lt, rt, sg, True)[0]
    # A size-8 tanglegram with crossing number 9 = gamma(8) (Czabarka, Liu, Szekely 2024, Fig. 3 value).
    sg8 = [2, 4, 0, 7, 5, 1, 6, 3]
    assert crt(B8, B8, sg8, False)[0] == 9 == brute_force(B8, B8, sg8) == crt(B8, B8, sg8, True)[0]


def report(name, l_tree, r_tree, sigma, value, witness):
    n = len(sigma)
    print(name, "size", n)
    print("  L =", newick(l_tree) + ";")
    print("  R =", newick(r_tree) + ";")
    print("  matching, leaf i of L -> leaf sigma[i] of R: sigma =", sigma)
    print("  a layout attaining the minimum: L order", witness[0], "R order", witness[1])
    print("  crt =", value, "  (published bounds on gamma(%d): lower %d, upper %d)"
          % (n, {16: 44, 32: 208}[n], (n * (n - 1) // 2) // 2 - n // 4))


def enclosure():
    """Return (lo, hi): exact integers with lo <= crt(T16) <= hi; here lo = hi, the value is exact."""
    self_test()
    v16, w16 = crt(B16, B16, SIGMA16, True)
    assert crt(B16, B16, SIGMA16, False)[0] == v16 == EXPECTED16
    report("T16:", B16, B16, SIGMA16, v16, w16)
    v32, w32 = crt(B32, B32, SIGMA32, True)
    assert v32 == EXPECTED32
    report("T32:", B32, B32, SIGMA32, v32, w32)
    return v16, v16


lo, hi = enclosure()
print(json.dumps({"interval": [str(Fraction(lo)), str(Fraction(hi))]}))
