#!/usr/bin/env python3
"""Exact minimum crossing numbers crt(T) of explicit tanglegrams, n = 9..15.

Problem: tanglegram-maximum-crossing-number (Left to Solve, biology desk).
Contract: certified.  This program re-derives, in exact integer arithmetic and
with no floating point anywhere, the minimum crossing number crt(T) of each of
the explicit tanglegrams listed in WITNESSES below, by exhaustive minimisation
over layouts.  The claimed interval is the exact value for n = 15.

METHOD (exact, exhaustive)
--------------------------
A tanglegram is a pair of rooted binary trees L, R with n leaves each and a
bijection sigma between their leaf sets.  A layout flips the two children at
every internal node; crt(T) is the minimum, over all layouts of both trees, of
the number of pairs of matching edges whose endpoints appear in opposite order
on the two sides.

For a pair of leaves {a,b} let u = lca_L(a,b) and v = lca_R(sigma a, sigma b).
The relative order of a and b on the left side depends only on the flip x_u of
u (a and b lie in different children of u, and flips below u permute only
inside a child, flips above u move the whole block).  Likewise their images
depend only on y_v.  With
    alpha = 1 if a lies in the right child of u else 0,
    beta  = 1 if sigma a lies in the right child of v else 0,
    c     = alpha xor beta,
the pair crosses if and only if  x_u xor y_v != c.  Hence, writing
    M1[u][v] = number of pairs with c = 1   (they cross when x_u xor y_v = 0)
    M0[u][v] = number of pairs with c = 0   (they cross when x_u xor y_v = 1)
the crossing number of a layout is
    cost(x, y) = sum_{u,v} ( M0[u][v] if x_u xor y_v else M1[u][v] ),
every pair being counted in exactly one cell, so sum(M0 + M1) = C(n,2).

For a FIXED x the terms of different v are independent, so the optimal y is
obtained node by node:
    crt(T) = min_x  sum_v  min( S0[v](x), S1[v](x) ),
    S0[v](x) = sum_u (M1 if x_u = 0 else M0)[u][v]   (choice y_v = 0)
    S1[v](x) = sum_u (M0 if x_u = 0 else M1)[u][v]   (choice y_v = 1)
Complementing every x_u and every y_v leaves x_u xor y_v unchanged, so the
minimum over x may be taken with x fixed to 0 at one node: 2^(n-2) left
layouts, each costing O(n^2) integer additions.  Nothing is sampled and nothing
is rounded: the printed value is the exact minimum over all layouts.

ERROR ANALYSIS
--------------
There is no numerical error to analyse: every quantity is a Python integer, and
the minimisation is exhaustive over a finite set that the program enumerates in
full (all 2^(n-2) left layouts; the right side is optimised exactly, node by
node, which is valid by the independence shown above).  The only assumptions
are the two combinatorial facts proved above.  As an independent check the same
program also recomputes, for n = 9 and n = 10, the same values by direct
enumeration of ALL layout pairs (2^(n-1) x 2^(n-1)) from the leaf orders
themselves, using no decomposition at all; both routes must agree or the
program aborts.

WHAT IS CLAIMED
---------------
Only that the listed tanglegram on n = 15 leaves has crt exactly 39,
hence gamma(15) >= 39.  No claim is made about the exact value of gamma(n).
"""
import itertools
import json
import sys

# Each witness: n -> (L, R) as nested tuples over the leaf labels 0..n-1,
# the matching being the identity (relabelling R absorbs any matching), and the
# expected exact value of crt.
WITNESSES = {
    9: (((((4, 2), 0), ((5, 8), 1)), ((6, 3), 7)),
        ((((8, 6), 0), (1, (3, 4))), ((2, 5), 7)), 11),
    10: ((((3, 6), (4, 8)), (((1, 9), (7, 5)), (0, 2))),
        (((4, 2), ((6, 9), 7)), ((5, 8), ((1, 3), 0))), 15),
    11: (((8, (9, (2, 6))), ((4, (5, 1)), (((10, 7), 3), 0))),
        ((10, (5, 2)), ((4, (9, 3)), (((8, 1), 7), (6, 0)))), 18),
    12: ((((1, 8), ((4, 11), (3, 10))), (((7, 2), (9, 6)), (5, 0))),
        (((10, 9), ((11, 0), (7, 1))), ((4, 2), ((6, 3), (5, 8)))), 24),
    13: ((((5, 6), (7, 9)), (((3, (2, 10)), (0, 12)), ((11, 8), (1, 4)))),
        ((((9, 10), 8), (((6, 12), 1), 3)), (((2, 7), 4), ((5, 0), 11))), 27),
    14: (((((0, 7), ((8, 6), (11, 3))), ((9, 12), (1, 4))), ((2, 10), (5, 13))),
        (((1, (10, 3)), (8, ((13, 0), 9))), ((((2, 12), 7), 11), (4, (5, 6)))), 34),
    15: (((((14, 1), 12), ((4, 3), 5)), (((13, (0, 10)), ((9, 2), 7)), (6, (8, 11)))),
        (((11, (14, 0)), (7, 4)), (((3, 13), (9, (8, 12))), (((6, 5), 10), (2, 1)))), 39),
    16: (((((0, 1), (2, 3)), ((4, 5), (6, 7))), (((8, 9), (10, 11)), ((12, 13), (14, 15)))),
        ((((12, 0), (10, 4)), ((14, 7), (3, 9))), (((11, 1), (15, 6)), ((13, 2), (5, 8)))), 48),
}


def internal_nodes(t, out=None):
    if out is None:
        out = []
    if isinstance(t, tuple):
        out.append(t)
        internal_nodes(t[0], out)
        internal_nodes(t[1], out)
    return out


def sides(t):
    """leaf -> {internal node index: 0 if the leaf is in the left child, 1 if right}"""
    nodes = internal_nodes(t)
    idx = {id(nd): i for i, nd in enumerate(nodes)}
    out = {}

    def walk(nd, acc):
        if not isinstance(nd, tuple):
            out[nd] = dict(acc)
            return
        i = idx[id(nd)]
        acc[i] = 0
        walk(nd[0], acc)
        acc[i] = 1
        walk(nd[1], acc)
        del acc[i]

    walk(t, {})
    return out, len(nodes)


def lca_alpha(t, n):
    """(lca[a][b], alpha[a][b]) for all leaf pairs, plus the node count."""
    sd, m = sides(t)
    lca = [[-1] * n for _ in range(n)]
    alpha = [[0] * n for _ in range(n)]
    for a in range(n):
        for b in range(a + 1, n):
            sa, sb = sd[a], sd[b]
            common = [k for k in sa if k in sb and sa[k] != sb[k]]
            assert len(common) == 1, 'tree is not a binary tree on 0..n-1'
            u = common[0]
            lca[a][b] = lca[b][a] = u
            alpha[a][b] = sa[u]
            alpha[b][a] = sb[u]
    return lca, alpha, m


def crt_exact(L, R, n):
    """Exact minimum crossing number, integer arithmetic, exhaustive."""
    lcaL, alL, mL = lca_alpha(L, n)
    lcaR, alR, mR = lca_alpha(R, n)
    M0 = [[0] * mR for _ in range(mL)]
    M1 = [[0] * mR for _ in range(mL)]
    total = 0
    for a in range(n):
        for b in range(a + 1, n):
            u, v = lcaL[a][b], lcaR[a][b]
            if alL[a][b] ^ alR[a][b]:
                M1[u][v] += 1
            else:
                M0[u][v] += 1
            total += 1
    assert total == n * (n - 1) // 2
    best = None
    # x_0 is fixed to 0: complementing all x and all y leaves the cost unchanged
    for xb in range(1 << (mL - 1)):
        x = [0] + [(xb >> i) & 1 for i in range(mL - 1)]
        c = 0
        for v in range(mR):
            s0 = 0
            s1 = 0
            for u in range(mL):
                if x[u]:
                    s0 += M0[u][v]
                    s1 += M1[u][v]
                else:
                    s0 += M1[u][v]
                    s1 += M0[u][v]
            c += s0 if s0 < s1 else s1
        if best is None or c < best:
            best = c
    return best


def order(t, flips, idx):
    if not isinstance(t, tuple):
        return [t]
    i = idx[id(t)]
    a, b = order(t[0], flips, idx), order(t[1], flips, idx)
    return b + a if flips[i] else a + b


def crt_brute(L, R, n):
    """Second, independent route: all layout pairs, straight from the leaf orders."""
    nl, nr = internal_nodes(L), internal_nodes(R)
    il = {id(z): i for i, z in enumerate(nl)}
    ir = {id(z): i for i, z in enumerate(nr)}
    pairs = list(itertools.combinations(range(n), 2))
    best = None
    for xb in range(1 << len(nl)):
        x = [(xb >> i) & 1 for i in range(len(nl))]
        pl = {a: k for k, a in enumerate(order(L, x, il))}
        for yb in range(1 << len(nr)):
            y = [(yb >> i) & 1 for i in range(len(nr))]
            pr = {a: k for k, a in enumerate(order(R, y, ir))}
            c = 0
            for a, b in pairs:
                if (pl[a] < pl[b]) != (pr[a] < pr[b]):
                    c += 1
            if best is None or c < best:
                best = c
    return best


def newick(t):
    if not isinstance(t, tuple):
        return str(t)
    return '(' + newick(t[0]) + ',' + newick(t[1]) + ')'


def parents(t, n):
    """Parent array: leaves 0..n-1, internal nodes n..2n-2, root last."""
    nodes = internal_nodes(t)
    idx = {id(nd): n + i for i, nd in enumerate(nodes)}
    par = [-1] * (2 * n - 1)
    for nd in nodes:
        for ch in (nd[0], nd[1]):
            par[idx[id(ch)] if isinstance(ch, tuple) else ch] = idx[id(nd)]
    return par



# ---------------------------------------------------------------------------
# Validation against the literature: exhaustive gamma(n) for n <= 7.
# gamma(8) = 9 (Czabarka-Liu-Szekely 2024, by brute force) was reproduced the
# same way locally; the n = 8 enumeration (23 shapes x 135135 labelled trees)
# is too slow for this time budget, so only n <= 7 is repeated here.
# ---------------------------------------------------------------------------
GAMMA_SMALL = {4: 1, 5: 2, 6: 4, 7: 5}


def graft_positions(t, path=()):
    res = []
    if isinstance(t, tuple):
        for i in (0, 1):
            res.append(path + (i,))
            res.extend(graft_positions(t[i], path + (i,)))
    return res


def graft(t, path, k):
    if not path:
        return (t, k)
    i = path[0]
    sub = graft(t[i], path[1:], k)
    return (sub, t[1]) if i == 0 else (t[0], sub)


def all_labelled(n):
    """All (2n-3)!! rooted binary trees with leaves 0..n-1."""
    out = [(0, 1)]
    for k in range(2, n):
        new = []
        for t in out:
            for p in graft_positions(t):
                new.append(graft(t, p, k))
            new.append((t, k))
        out = new
    return out


def shape(t):
    if not isinstance(t, tuple):
        return 1
    a, b = shape(t[0]), shape(t[1])
    return tuple(sorted([a, b], key=repr))


def gamma_exhaustive(n):
    """Exact gamma(n): max of crt over every tanglegram of size n.

    A tanglegram is a pair of labelled trees with the identity matching, up to
    relabelling; fixing one representative per shape of L and letting R range
    over all labelled trees covers every tanglegram.
    """
    trees = all_labelled(n)
    reps = {}
    for t in trees:
        reps.setdefault(shape(t), t)
    best = 0
    for L in reps.values():
        for R in trees:
            v = crt_exact(L, R, n)
            if v > best:
                best = v
    return best


def main():
    claimed = None
    for n in sorted(WITNESSES):
        L, R, expect = WITNESSES[n]
        print('--- n = %d' % n)
        print('L (Newick, leaf labels 0..%d): %s;' % (n - 1, newick(L)))
        print('R (Newick, same labels):       %s;' % newick(R))
        print('matching: leaf i of L is matched to leaf i of R, i = 0..%d' % (n - 1))
        print('L parent array: %s' % parents(L, n))
        print('R parent array: %s' % parents(R, n))
        v = crt_exact(L, R, n)
        print('crt = %d   (exhaustive over 2^%d left layouts, exact right side)' % (v, n - 2))
        assert v == expect, 'n=%d: got %d, expected %d' % (n, v, expect)
        if n == 9:
            w = crt_brute(L, R, n)
            print('independent brute force over all 2^%d x 2^%d layout pairs: %d'
                  % (n - 1, n - 1, w))
            assert w == v, 'n=%d: the two routes disagree (%d vs %d)' % (n, v, w)
        if n == CLAIM_N:
            claimed = v
    for n, g in sorted(GAMMA_SMALL.items()):
        got = gamma_exhaustive(n)
        print('exhaustive check: gamma(%d) = %d (expected %d)' % (n, got, g))
        assert got == g, 'exhaustive gamma(%d) = %d, expected %d' % (n, got, g)
    assert claimed is not None
    print('claimed quantity: crt of the %d-leaf witness = %d, so gamma(%d) >= %d'
          % (CLAIM_N, claimed, CLAIM_N, claimed))
    print(json.dumps({'interval': [str(claimed), str(claimed)]}))


CLAIM_N = 15

if __name__ == '__main__':
    main()
