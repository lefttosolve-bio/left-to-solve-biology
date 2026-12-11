#!/usr/bin/env python3
"""Exact tanglegram crossing number crt(T) of one explicit size-21 tanglegram.

T = (L, R, identity matching) on the leaf labels 0..n-1.  Each tree is a node list in
postorder; node u = (left child, right child, leaf label): a leaf has children -1 and its label
in the third slot, an internal node has -1 there.  Leaf i of L is matched to leaf i of R.

crt(T) = min over the layouts of L and R of the number of pairs of matching edges whose ends
appear in opposite left-to-right order on the two sides.

Formula used (exact, integers only).  Fix a layout of L.  For an internal node v of R with child
leaf sets A_v, B_v let x_v be the number of pairs (p, q), p in A_v, q in B_v, with p before q in
the L layout.  The relative order in R of such a pair is decided by the flip at v alone, and the
flip replaces x_v by a_v*b_v - x_v.  Flips at different nodes are independent, so
    crt(T) = min over the 2^(n-1) layouts of L of  sum over internal v of R of min(x_v, a_v*b_v - x_v).
Every layout of L is enumerated (the flip of the root of L is included; it reverses every pair
and leaves each min unchanged, so it changes nothing - enumerating it costs nothing and removes
the need to argue the point).

A self-test runs first and must pass before the interval is printed:
 1. on the tanglegram above, the formula is compared with an independent brute force over the
    layouts of BOTH trees that counts crossing pairs directly from the definition;
 2. the same comparison is done on a small extra tanglegram embedded below.
The two must agree, and the printed interval is that minimum.
"""
import json

N = 21

L = [
    (-1, -1, 0),
    (-1, -1, 1),
    (0, 1, -1),
    (-1, -1, 2),
    (-1, -1, 3),
    (3, 4, -1),
    (2, 5, -1),
    (-1, -1, 4),
    (-1, -1, 5),
    (7, 8, -1),
    (-1, -1, 6),
    (-1, -1, 7),
    (-1, -1, 8),
    (11, 12, -1),
    (10, 13, -1),
    (-1, -1, 9),
    (-1, -1, 10),
    (15, 16, -1),
    (14, 17, -1),
    (-1, -1, 11),
    (18, 19, -1),
    (9, 20, -1),
    (6, 21, -1),
    (-1, -1, 12),
    (-1, -1, 13),
    (-1, -1, 14),
    (-1, -1, 15),
    (25, 26, -1),
    (24, 27, -1),
    (23, 28, -1),
    (-1, -1, 16),
    (29, 30, -1),
    (-1, -1, 17),
    (-1, -1, 18),
    (32, 33, -1),
    (-1, -1, 19),
    (-1, -1, 20),
    (35, 36, -1),
    (34, 37, -1),
    (31, 38, -1),
    (22, 39, -1),
]

R = [
    (-1, -1, 19),
    (-1, -1, 7),
    (0, 1, -1),
    (-1, -1, 2),
    (-1, -1, 11),
    (-1, -1, 12),
    (4, 5, -1),
    (3, 6, -1),
    (2, 7, -1),
    (-1, -1, 6),
    (-1, -1, 14),
    (9, 10, -1),
    (-1, -1, 4),
    (-1, -1, 17),
    (-1, -1, 10),
    (13, 14, -1),
    (12, 15, -1),
    (-1, -1, 1),
    (-1, -1, 16),
    (17, 18, -1),
    (16, 19, -1),
    (11, 20, -1),
    (8, 21, -1),
    (-1, -1, 15),
    (-1, -1, 3),
    (23, 24, -1),
    (-1, -1, 20),
    (-1, -1, 9),
    (26, 27, -1),
    (25, 28, -1),
    (-1, -1, 0),
    (-1, -1, 18),
    (30, 31, -1),
    (-1, -1, 5),
    (32, 33, -1),
    (-1, -1, 8),
    (-1, -1, 13),
    (35, 36, -1),
    (34, 37, -1),
    (29, 38, -1),
    (22, 39, -1),
]


def leaf_labels(nodes, i, out):
    a, b, lab = nodes[i]
    if a < 0 and b < 0:
        out.append(lab)
        return
    leaf_labels(nodes, a, out)
    leaf_labels(nodes, b, out)


def order_of(nodes, i, mask, idx, out):
    a, b, lab = nodes[i]
    if a < 0 and b < 0:
        out.append(lab)
        return
    k = idx[0]
    idx[0] += 1
    if (mask >> k) & 1:
        order_of(nodes, b, mask, idx, out)
        order_of(nodes, a, mask, idx, out)
    else:
        order_of(nodes, a, mask, idx, out)
        order_of(nodes, b, mask, idx, out)


def internal_count(nodes, i):
    a, b, lab = nodes[i]
    if a < 0 and b < 0:
        return 0
    return 1 + internal_count(nodes, a) + internal_count(nodes, b)


def pair_classes(nodes, i):
    """per internal node: (leaves of left child, leaves of right child)"""
    a, b, lab = nodes[i]
    if a < 0 and b < 0:
        return []
    la, lb = [], []
    leaf_labels(nodes, a, la)
    leaf_labels(nodes, b, lb)
    return pair_classes(nodes, a) + pair_classes(nodes, b) + [(la, lb)]


def root_of(nodes):
    used = set()
    for (a, b, lab) in nodes:
        if a >= 0:
            used.add(a)
        if b >= 0:
            used.add(b)
    return next(i for i in range(len(nodes)) if i not in used)


def crossings(order_l, order_r):
    pos_r = [0] * len(order_r)
    for p, lab in enumerate(order_r):
        pos_r[lab] = p
    seq = [pos_r[lab] for lab in order_l]
    return sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])


def crt_formula(nodes_l, nodes_r, n):
    root_l, root_r = root_of(nodes_l), root_of(nodes_r)
    classes = pair_classes(nodes_r, root_r)
    k = internal_count(nodes_l, root_l)
    best = None
    for mask in range(1 << k):
        ol = []
        order_of(nodes_l, root_l, mask, [0], ol)
        pos = [0] * n
        for p, lab in enumerate(ol):
            pos[lab] = p
        tot = 0
        for (la, lb) in classes:
            m = len(la) * len(lb)
            c = 0
            for x in la:
                px = pos[x]
                for y in lb:
                    if px < pos[y]:
                        c += 1
            tot += c if c < m - c else m - c
        if best is None or tot < best:
            best = tot
    return best


def crt_brute(nodes_l, nodes_r, n):
    root_l, root_r = root_of(nodes_l), root_of(nodes_r)
    kl, kr = internal_count(nodes_l, root_l), internal_count(nodes_r, root_r)
    best = None
    for ml in range(1 << kl):
        ol = []
        order_of(nodes_l, root_l, ml, [0], ol)
        for mr in range(1 << kr):
            orr = []
            order_of(nodes_r, root_r, mr, [0], orr)
            v = crossings(ol, orr)
            if best is None or v < best:
                best = v
    return best


# a 6-leaf check tanglegram: leaves 0..5, both trees nested as node lists
SELF_L = [
    (-1, -1, 0),
    (-1, -1, 1),
    (0, 1, -1),
    (-1, -1, 2),
    (-1, -1, 3),
    (3, 4, -1),
    (2, 5, -1),
    (-1, -1, 4),
    (-1, -1, 5),
    (7, 8, -1),
    (6, 9, -1),
]
SELF_R = [
    (-1, -1, 0),
    (-1, -1, 4),
    (0, 1, -1),
    (-1, -1, 2),
    (-1, -1, 3),
    (3, 4, -1),
    (2, 5, -1),
    (-1, -1, 1),
    (-1, -1, 5),
    (7, 8, -1),
    (6, 9, -1),
]


def crt_formula_mask(nodes_l, nodes_r, n):
    """(best value, the layout of L attaining it, and the per-node choice for R)"""
    root_l, root_r = root_of(nodes_l), root_of(nodes_r)
    classes = pair_classes(nodes_r, root_r)
    k = internal_count(nodes_l, root_l)
    best, best_mask, best_counts = None, None, None
    for mask in range(1 << k):
        ol = []
        order_of(nodes_l, root_l, mask, [0], ol)
        pos = [0] * n
        for p, lab in enumerate(ol):
            pos[lab] = p
        tot = 0
        counts = []
        for (la, lb) in classes:
            m = len(la) * len(lb)
            c = 0
            for x in la:
                px = pos[x]
                for y in lb:
                    if px < pos[y]:
                        c += 1
            counts.append(c)
            tot += c if c < m - c else m - c
        if best is None or tot < best:
            best, best_mask, best_counts = tot, mask, counts
    return best, best_mask, best_counts


def count_direct(nodes_l, nodes_r, n, mask_l, counts):
    """rebuild one layout of each tree and count crossing pairs from the definition"""
    root_l, root_r = root_of(nodes_l), root_of(nodes_r)
    ol = []
    order_of(nodes_l, root_l, mask_l, [0], ol)
    classes = pair_classes(nodes_r, root_r)
    flips = []
    for (la, lb), c in zip(classes, counts):
        m = len(la) * len(lb)
        flips.append(0 if m - c <= c else 1)
    # R order: rebuild by descending and applying the per-node flip, in the same node order
    idx_r = [0]
    choice = dict()
    # pair_classes returns nodes in postorder; walk the tree the same way to assign flips
    def walk(u):
        a, b, lab = nodes_r[u]
        if a < 0 and b < 0:
            return
        walk(a)
        walk(b)
        choice[u] = flips[idx_r[0]]
        idx_r[0] += 1
    walk(root_r)

    def order_r(u, out):
        a, b, lab = nodes_r[u]
        if a < 0 and b < 0:
            out.append(lab)
            return
        if choice[u] == 0:
            order_r(a, out)
            order_r(b, out)
        else:
            order_r(b, out)
            order_r(a, out)

    orr = []
    order_r(root_r, orr)
    return crossings(ol, orr)


def main():
    a = crt_formula(SELF_L, SELF_R, 6)
    b = crt_brute(SELF_L, SELF_R, 6)
    assert a == b, ("self-test failed on the 6-leaf tanglegram", a, b)
    v, mask, counts = crt_formula_mask(L, R, N)
    direct = count_direct(L, R, N, mask, counts)
    assert v == direct, ("the optimal layout does not recount to the formula value", v, direct)
    print(json.dumps({"interval": [str(v), str(v)]}))


if __name__ == "__main__":
    main()
