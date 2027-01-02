#!/usr/bin/env python3
"""Exact tanglegram crossing number crt(T) of one explicit size-16 tanglegram.

T = (L, R, matching) on the leaf labels 0..15, given as two Newick trees and the
matching "R leaf i is matched to L leaf M[i]" (a permutation of 0..15).

crt(T) = min over the layouts of L and R of the number of pairs of matched edges
whose two ends appear in opposite left-to-right order on the two sides.

Reduction used (exact, integers only).  Fix a layout of L.  For an internal node v
of R with child leaf sets A_v, B_v, a pair (p, q) with p in A_v, q in B_v has its
two R-ends in different children of v, so its order on the R side is decided by the
flip at v alone; the flip at v replaces x_v (the number of such pairs already in
order on the L side) by a_v*b_v - x_v.  Flips at different nodes are independent,
so

    crt(T) = min over the layouts of L of  sum over internal v of R of
                                            min(x_v, a_v*b_v - x_v).

Every layout of L is enumerated: 2^15 of them, i.e. all flips of the internal nodes
of L, including the flip at the root (whose effect is absorbed by the min at the root
of R; enumerating it costs nothing and leaves no convention to argue about).
Integer arithmetic throughout: no floats, no sampling, no heuristic search.

Two self-tests run before the interval is printed, and must pass:
 1. on a small embedded 6-leaf tanglegram the per-node formula is compared with a
    brute force over the layouts of BOTH trees that counts crossing pairs straight
    from the definition (no formula involved);
 2. on the submitted tanglegram the minimising layout of L is materialised together
    with the per-node flip choices for R that the formula selects, and the crossing
    pairs of that real layout pair are recounted from the definition.
"""
import json

N = 16

# root of L is balanced over this order of the leaves; label = the leaf
L_NEWICK = "((((0,14),(4,2)),((6,13),(1,11))),(((5,10),(3,8)),((12,15),(7,9))))"
R_NEWICK = "((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15))))"
MATCH = [15, 4, 11, 3, 14, 10, 7, 6, 0, 9, 1, 8, 5, 2, 12, 13]  # R leaf i <-> L leaf MATCH[i]


# ---------------------------------------------------------------- trees as ids
def parse(s):
    """Newick -> nested tuples; leaves are the integer labels."""
    pos = 0

    def rec():
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            a = rec()
            pos += 1                      # ','
            b = rec()
            pos += 1                      # ')'
            return (a, b)
        start = pos
        while pos < len(s) and s[pos].isdigit():
            pos += 1
        return int(s[start:pos])

    t = rec()
    assert pos == len(s), "trailing characters in the Newick string: " + s[pos:]
    return t


def to_nodes(t):
    """Tree -> (children, root): internal nodes are ids 0..k-1 in postorder, a leaf
    label x is the negative id -(x+1).  Flip bit i refers to internal node i."""
    ch = []

    def rec(u):
        if isinstance(u, int):
            return -(u + 1)
        a = rec(u[0])
        b = rec(u[1])
        ch.append((a, b))
        return len(ch) - 1

    root = rec(t)
    return ch, root


def leaf_lists(ch, root):
    """postorder leaf list of every node (list index = node id for internals)."""
    got = {}

    def rec(u):
        if u < 0:
            lab = -u - 1
            got[u] = [lab]
            return got[u]
        a, b = ch[u]
        rec(a)
        rec(b)
        got[u] = got[a] + got[b]
        return got[u]

    rec(root)
    return got


def order_of(ch, root, mask):
    """leaf order of a tree under a flip mask (bit i flips internal node i)"""
    out = []
    st = [root]
    while st:
        u = st.pop()
        if u < 0:
            out.append(-u - 1)
            continue
        a, b = ch[u]
        if (mask >> u) & 1:
            a, b = b, a
        st.append(b)
        st.append(a)
    return out


def pair_classes(ch, root):
    """for each internal node of the tree: (leaves of left child, leaves of right child)"""
    ll = leaf_lists(ch, root)
    out = []
    for u in range(len(ch)):
        a, b = ch[u]
        out.append((ll[a], ll[b]))
    return out


# ------------------------------------------------------------------ the values
def crossing_pairs(order_l, order_r, match):
    """number of matched pairs whose ends are in opposite left-to-right order on the
    two sides.  match[i] is the L leaf matched to R leaf i."""
    n = len(order_l)
    pos_l = [0] * n
    pos_r = [0] * n
    for p, lab in enumerate(order_l):
        pos_l[lab] = p
    for p, lab in enumerate(order_r):
        pos_r[lab] = p
    c = 0
    for i in range(n):
        for j in range(i + 1, n):
            if (pos_l[match[i]] < pos_l[match[j]]) != (pos_r[i] < pos_r[j]):
                c += 1
    return c


def crt_with_layout(ch_l, root_l, classes_r, match, n):
    """(crt of the formula, the layout of L attaining it, the per-node counts of R)"""
    best, best_mask, best_counts = None, None, None
    for mask in range(1 << len(ch_l)):
        order = order_of(ch_l, root_l, mask)
        pos = [0] * n
        for p, lab in enumerate(order):
            pos[lab] = p
        tot = 0
        counts = []
        for (A, B) in classes_r:
            m = len(A) * len(B)
            x = 0
            for p in A:
                pp = pos[match[p]]
                for q in B:
                    if pp < pos[match[q]]:
                        x += 1
            counts.append(x)
            tot += x if x < m - x else m - x
        if best is None or tot < best:
            best, best_mask, best_counts = tot, mask, counts
    return best, best_mask, best_counts


def crt_formula(ch_l, root_l, ch_r, root_r, match, n):
    return crt_with_layout(ch_l, root_l, pair_classes(ch_r, root_r), match, n)[0]


def crt_brute(ch_l, root_l, ch_r, root_r, match, n):
    """full double enumeration over the layouts of both trees, counting from the definition"""
    best = None
    for ml in range(1 << len(ch_l)):
        ol = order_of(ch_l, root_l, ml)
        for mr in range(1 << len(ch_r)):
            v = crossing_pairs(ol, order_of(ch_r, root_r, mr), match)
            if best is None or v < best:
                best = v
    return best


def recount(ch_l, root_l, ch_r, root_r, match, n, mask, counts):
    """materialise the chosen layouts of both trees and count crossings directly"""
    ol = order_of(ch_l, root_l, mask)
    classes = pair_classes(ch_r, root_r)
    flip = []
    for (A, B), x in zip(classes, counts):
        m = len(A) * len(B)
        flip.append(0 if m - x <= x else 1)
    # rebuild R's order from the per-node choices (internal ids are postorder)
    order = []
    st = [(root_r, 0)]
    while st:
        u, _ = st.pop()
        if u < 0:
            order.append(-u - 1)
            continue
        a, b = ch_r[u]
        if flip[u]:
            a, b = b, a
        st.append((b, 0))
        st.append((a, 0))
    return crossing_pairs(ol, order, match)


# ---------------------------------------------------------------------- checks
def self_test():
    """6-leaf tanglegram: the formula must agree with the double brute force"""
    # a 6-leaf tanglegram, embedded as literal data
    l_str = "(((0,1),2),(3,(4,5)))"
    r_str = "((0,(1,2)),((3,4),5))"
    match = [3, 0, 5, 2, 4, 1]
    tl, tr = parse(l_str), parse(r_str)
    ch_l, root_l = to_nodes(tl)
    ch_r, root_r = to_nodes(tr)
    a = crt_formula(ch_l, root_l, ch_r, root_r, match, 6)
    b = crt_brute(ch_l, root_l, ch_r, root_r, match, 6)
    assert a == b, ("self-test failed on the 6-leaf tanglegram", a, b)
    return a, b


def main():
    self_test()

    assert sorted(MATCH) == list(range(N)), "the matching is not a permutation"
    tl, tr = parse(L_NEWICK), parse(R_NEWICK)
    ch_l, root_l = to_nodes(tl)
    ch_r, root_r = to_nodes(tr)
    assert len(ch_l) == N - 1 and len(ch_r) == N - 1, "both trees must be binary with 16 leaves"
    for ch, root in ((ch_l, root_l), (ch_r, root_r)):
        assert sorted(leaf_lists(ch, root)[root]) == list(range(N)), "leaf labels must be 0..15"

    value, mask, counts = crt_with_layout(ch_l, root_l, pair_classes(ch_r, root_r), MATCH, N)
    direct = recount(ch_l, root_l, ch_r, root_r, MATCH, N, mask, counts)
    assert value == direct, ("the chosen layouts do not recount to the formula value", value, direct)

    print(json.dumps({"interval": [str(value), str(value)]}))


if __name__ == "__main__":
    main()
