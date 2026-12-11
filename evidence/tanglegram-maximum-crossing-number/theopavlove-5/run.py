#!/usr/bin/env python3
"""Exact tanglegram crossing number crt(T) of one explicit tanglegram (integer arithmetic).

T is (L, R, identity matching) on the leaf labels 0..n-1.  Each tree is a node list,
node u = (left child, right child, leaf label); a leaf has children -1 and its label in the
third slot, an internal node has -1 in the third slot.

crt(T) = min over layouts of L and R of #{pairs of matching edges whose endpoints appear in
opposite left-to-right order on the two sides}.

Computed with the per-node formula.  For an internal node v of R, let a_v, b_v be the leaf
counts of its left and right subtree and let x_v be the number of pairs (p, q) with p in the
left subtree, q in the right subtree and p before q in the layout of L.  The relative order
in R of such a pair is decided by the flip at v alone (the two leaves sit in different
children of v, and every other node is either above v, hence moves both, or below v, hence
moves neither), and the flip replaces x_v by a_v*b_v - x_v.  So for a fixed layout of L the
best layout of R contributes sum_v min(x_v, a_v*b_v - x_v) and

    crt(T) = min over the 2^(n-2) layouts of L of sum over internal v of R of
                 min(x_v, a_v*b_v - x_v).

Only the flip at the root of L is redundant (it reverses the whole order, which turns every
x_v into a_v*b_v - x_v and leaves the min unchanged), hence 2^(n-2) layouts.  Cherry flips
are NOT redundant: flipping a cherry changes x_v at the LCA in R of its two leaves by one,
which can lower min(x_v, a_v*b_v - x_v).  All arithmetic is exact integer arithmetic: the
printed interval is a single point, there is no floating point and no error term.

A self-test runs first: on a fixed 6-leaf tanglegram the per-node formula and an independent
brute force over the layouts of both trees (counting crossing pairs directly) agree, and for
n <= 10 the same agreement is also checked on the tanglegram above.
"""
import json

N = 20

L = [
    (-1, -1, 13),
    (-1, -1, 1),
    (0, 1, -1),
    (-1, -1, 0),
    (-1, -1, 4),
    (3, 4, -1),
    (2, 5, -1),
    (-1, -1, 15),
    (-1, -1, 12),
    (7, 8, -1),
    (-1, -1, 17),
    (-1, -1, 7),
    (-1, -1, 10),
    (11, 12, -1),
    (10, 13, -1),
    (-1, -1, 16),
    (14, 15, -1),
    (-1, -1, 6),
    (16, 17, -1),
    (9, 18, -1),
    (6, 19, -1),
    (-1, -1, 9),
    (-1, -1, 14),
    (-1, -1, 2),
    (-1, -1, 8),
    (23, 24, -1),
    (22, 25, -1),
    (21, 26, -1),
    (-1, -1, 3),
    (27, 28, -1),
    (-1, -1, 19),
    (-1, -1, 5),
    (30, 31, -1),
    (-1, -1, 18),
    (-1, -1, 11),
    (33, 34, -1),
    (32, 35, -1),
    (29, 36, -1),
    (20, 37, -1),
]

R = [
    (-1, -1, 18),
    (-1, -1, 7),
    (0, 1, -1),
    (-1, -1, 0),
    (-1, -1, 6),
    (-1, -1, 9),
    (4, 5, -1),
    (3, 6, -1),
    (2, 7, -1),
    (-1, -1, 17),
    (-1, -1, 2),
    (9, 10, -1),
    (-1, -1, 15),
    (-1, -1, 19),
    (12, 13, -1),
    (-1, -1, 1),
    (-1, -1, 3),
    (15, 16, -1),
    (14, 17, -1),
    (11, 18, -1),
    (8, 19, -1),
    (-1, -1, 8),
    (-1, -1, 4),
    (21, 22, -1),
    (-1, -1, 11),
    (-1, -1, 16),
    (24, 25, -1),
    (23, 26, -1),
    (-1, -1, 13),
    (-1, -1, 5),
    (28, 29, -1),
    (-1, -1, 12),
    (30, 31, -1),
    (-1, -1, 10),
    (-1, -1, 14),
    (33, 34, -1),
    (32, 35, -1),
    (27, 36, -1),
    (20, 37, -1),
]

# fixed 6-leaf tanglegram used only as a self-test of the two methods below
SELF_L = [
    (1, 6, -1),
    (2, 3, -1),
    (-1, -1, 5),
    (4, 5, -1),
    (-1, -1, 2),
    (-1, -1, 3),
    (7, 8, -1),
    (-1, -1, 4),
    (9, 10, -1),
    (-1, -1, 0),
    (-1, -1, 1),
]

SELF_R = [
    (1, 4, -1),
    (2, 3, -1),
    (-1, -1, 1),
    (-1, -1, 5),
    (5, 6, -1),
    (-1, -1, 2),
    (7, 8, -1),
    (-1, -1, 4),
    (9, 10, -1),
    (-1, -1, 0),
    (-1, -1, 3),
]

def root_of(nodes):
    kids = set()
    for c1, c2, lab in nodes:
        if c1 >= 0:
            kids.add(c1); kids.add(c2)
    for u in range(len(nodes)):
        if u not in kids:
            return u
    raise AssertionError("no root")

def leafmask(nodes, memo, u):
    if u in memo:
        return memo[u]
    c1, c2, lab = nodes[u]
    m = (1 << lab) if c1 < 0 else (leafmask(nodes, memo, c1) | leafmask(nodes, memo, c2))
    memo[u] = m
    return m

def preorder_internal(nodes, u, out):
    c1, c2, _ = nodes[u]
    if c1 < 0:
        return out
    out.append(u)
    preorder_internal(nodes, c1, out)
    preorder_internal(nodes, c2, out)
    return out

def prepare(L, R, n):
    """pair table: for every leaf pair (i,j) the LCA node v of R and the orientation
    (element in the left subtree of v, element in the right subtree of v)"""
    mR = {}
    rint = preorder_internal(R, root_of(R), [])
    rmask = [leafmask(R, mR, u) for u in rint]
    idx = {u: k for k, u in enumerate(rint)}
    pairs = []
    for i in range(n):
        for j in range(i+1, n):
            v = None
            for k in range(len(rint)):
                if (rmask[k] >> i) & 1 and (rmask[k] >> j) & 1:
                    v = k
            lm = leafmask(R, mR, R[rint[v]][0])
            pairs.append((v, i, j) if (lm >> i) & 1 else (v, j, i))
    ab = []
    for u in rint:
        ab.append(bin(leafmask(R, mR, R[u][0])).count("1") * bin(leafmask(R, mR, R[u][1])).count("1"))
    lint = preorder_internal(L, root_of(L), [])
    return pairs, ab, lint

def crt_formula(L, R, n):
    pairs, ab, lint = prepare(L, R, n)
    flippable = lint[1:]
    pos = [0]*n
    order = [0]*n
    best = None
    for bits in range(1 << len(flippable)):
        flip = {u: (bits >> k) & 1 for k, u in enumerate(flippable)}
        cnt = 0
        # iterative DFS honouring the flips
        st = [(root_of(L), 0)]
        while st:
            u, done = st.pop()
            c1, c2, lab = L[u]
            if c1 < 0:
                order[cnt] = lab; cnt += 1
                continue
            first, second = (c2, c1) if flip.get(u, 0) else (c1, c2)
            st.append((second, 0))
            st.append((first, 0))
        for k in range(n):
            pos[order[k]] = k
        x = [0]*len(ab)
        for (v, a, b) in pairs:
            if pos[a] < pos[b]:
                x[v] += 1
        s = 0
        for v in range(len(ab)):
            xv = x[v]; a = ab[v]
            s += xv if xv < a - xv else a - xv
        if best is None or s < best:
            best = s
    return best

def crossing_min_definition(L, R, n):
    """independent method: brute force over the layouts of BOTH trees, count crossing pairs"""
    def layouts(nodes, root, n, skip_root):
        ints = preorder_internal(nodes, root, [])
        fl = ints[1:] if skip_root else ints
        res = []
        for bits in range(1 << len(fl)):
            flip = {u: (bits >> k) & 1 for k, u in enumerate(fl)}
            order = []
            st = [(root, 0)]
            while st:
                u, done = st.pop()
                c1, c2, lab = nodes[u]
                if c1 < 0:
                    order.append(lab); continue
                first, second = (c2, c1) if flip.get(u, 0) else (c1, c2)
                st.append((second, 0)); st.append((first, 0))
            res.append(order)
        return res
    best = None
    for oL in layouts(L, root_of(L), n, False):
        pL = [0]*n
        for k, l in enumerate(oL): pL[l] = k
        for oR in layouts(R, root_of(R), n, False):
            pR = [0]*n
            for k, l in enumerate(oR): pR[l] = k
            c = 0
            for i in range(n):
                for j in range(i+1, n):
                    if (pL[i] < pL[j]) != (pR[i] < pR[j]): c += 1
            if best is None or c < best: best = c
    return best

if __name__ == "__main__":
    s = crt_formula(SELF_L, SELF_R, 6)
    t = crossing_min_definition(SELF_L, SELF_R, 6)
    assert s == t == 2, (s, t)
    print("self-test, fixed 6-leaf tanglegram: per-node formula", s, "= brute force over both trees", t)
    v = crt_formula(L, R, N)
    print("n =", N, " crt =", v, " (exact integer, per-node formula over all 2^(n-2) layouts of L)")
    if N <= 10:
        w = crossing_min_definition(L, R, N)
        assert w == v, (w, v)
        print("same value by brute force over the layouts of both trees:", w, "(agreement:", w == v, ")")
    print(json.dumps({"interval": [str(v), str(v)]}))
