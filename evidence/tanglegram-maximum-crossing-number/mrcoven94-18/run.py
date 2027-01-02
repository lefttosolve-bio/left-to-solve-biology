#!/usr/bin/env python3
"""Certified exact crossing number crt(T) = 6679 for a 167-leaf rooted binary tanglegram.

Proves gamma(167) >= 6679 via a 13 x 13 two-hole incomplete square grid (vacant cells at
(row 11, col 3) and (row 12, col 11); symmetric 4+(4+(2+3)) top trees on both sides) using
100% pure Python 3.12 standard-library exact integer arithmetic (zero floats, zero true
divisions, zero third-party dependencies).
"""

if not __debug__:
    raise SystemExit(1)

import json


# Primary 167-leaf witness (13 x 13 incomplete grid with 2 Frobenius-balanced vacant cells:
# (11, 3) and (12, 11)). Labels 0..166 use the identity matching i <-> i.
LEFT_NEWICK = (
    "(((((((0,12),5),(9,(7,(10,3)))),((11,(6,1)),(8,(2,4)))),((((13,18),25),(21,((24"
    ",14),19))),((20,(16,22)),(23,(17,15))))),((((31,(28,35)),(37,(26,32))),(((29,30)"
    ",36),((33,(27,38)),34))),((((41,46),49),((43,(47,39)),50)),(((40,51),45),(48,(42"
    ",44)))))),((((((58,(53,64)),(57,((61,55),62))),(((52,56),63),(59,(54,60)))),(((7"
    "6,(66,72)),((70,67),74)),((77,(69,65)),(75,((73,68),71))))),(((((84,(80,89)),87)"
    ",((88,79),82)),((86,(85,81)),(83,(90,78)))),(((101,(97,94)),((91,100),96)),((99,"
    "((98,92),102)),((103,93),95))))),(((((108,(105,114)),((111,107),112)),(((109,104"
    "),115),(113,(110,(106,116))))),(((126,(121,120)),((129,118),123)),(((117,127),12"
    "4),(((128,119),122),125)))),(((((131,135),141),((137,132),138)),(((130,136),142)"
    ",(139,((133,134),140)))),((((146,153),((145,148),150)),((154,(147,(151,144))),(("
    "143,149),152))),(((164,(157,159)),((155,162),166)),(((165,156),160),(161,(163,15"
    "8)))))))));"
)

RIGHT_NEWICK = (
    "((((((78,(155,13)),(104,(65,(130,39)))),(((0,52),117),((26,143),91))),(((53,(40,"
    "118)),(79,(144,14))),((((131,1),92),105),((156,27),66)))),((((93,(28,157)),((67,"
    "2),106)),(((54,41),145),(119,((132,15),80)))),((((120,16),81),(55,(29,133))),((("
    "107,3),68),(94,(42,158)))))),((((((82,(4,146)),((134,43),69)),(((17,159),56),((9"
    "5,(30,108)),121))),((((160,18),96),(((44,135),57),109)),((83,(5,122)),((147,31),"
    "70)))),((((58,(6,161)),((136,45),84)),(((71,(110,19)),123),(97,(148,32)))),((((4"
    "6,111),98),((149,7),59)),((85,(162,33)),((72,(137,20)),124))))),((((((21,86),125"
    "),(73,(150,47))),((60,(163,8)),((99,(34,138)),112))),(((100,(22,139)),((35,151),"
    "74)),((87,(9,164)),(113,((61,48),126))))),(((((152,23),62),((36,114),88)),((127,"
    "((49,140),101)),((165,10),75))),(((((115,37),76),(89,(141,24))),(((50,153),63),("
    "102,(11,128)))),(((90,(38,166)),(129,((12,142),64))),(((51,116),103),(154,(77,25"
    ")))))))));"
)

EXPECTED_N = 167
EXPECTED_R = 13
EXPECTED_C = 13
EXPECTED_CRT = 6679
EXPECTED_MAX_G = 503
EXPECTED_TOP_TIES = 212
EXPECTED_TOTAL_MIN_LAYOUT_PAIRS = 71955264783462826060168560640


def parse_newick(text: str):
    """Parse a strictly binary rooted tree Newick string with integer leaf labels."""
    s = text.strip()
    assert s.endswith(";"), "Newick string must end with ';'"
    s = s[:-1]
    pos = [0]
    n_chars = len(s)

    def parse_node():
        assert pos[0] < n_chars, "Unexpected end of Newick string"
        if s[pos[0]] == "(":
            pos[0] += 1
            left = parse_node()
            assert pos[0] < n_chars and s[pos[0]] == ",", "Expected ',' in binary node"
            pos[0] += 1
            right = parse_node()
            assert pos[0] < n_chars and s[pos[0]] == ")", "Expected ')' in binary node"
            pos[0] += 1
            return (left, right)
        start = pos[0]
        while pos[0] < n_chars and s[pos[0]].isdigit():
            pos[0] += 1
        assert pos[0] > start, "Expected non-negative integer leaf label"
        return int(s[start:pos[0]])

    tree = parse_node()
    assert pos[0] == n_chars, "Trailing characters in Newick string"
    return tree


def verify_tree_and_collect_splits(tree, expected_n: int):
    """Verify full rooted binary tree axioms on leaves 0..expected_n-1 and collect splits."""
    splits = []
    clades = []
    seen_leaves = []

    def dfs(node):
        if isinstance(node, int):
            assert 0 <= node < expected_n, "Leaf label out of range"
            seen_leaves.append(node)
            mask = 1 << node
            clades.append(mask)
            return mask
        assert isinstance(node, tuple) and len(node) == 2, "Non-binary internal node"
        ml = dfs(node[0])
        mr = dfs(node[1])
        assert ml > 0 and mr > 0 and (ml & mr) == 0, "Overlapping or empty child clades"
        splits.append((ml, mr))
        union = ml | mr
        clades.append(union)
        return union

    root_mask = dfs(tree)
    assert len(seen_leaves) == expected_n, "Incorrect leaf count"
    assert len(set(seen_leaves)) == expected_n, "Duplicate leaf labels"
    assert root_mask == (1 << expected_n) - 1, "Leaf set is not {0..n-1}"
    assert len(splits) == expected_n - 1, "Binary tree must have n-1 internal nodes"
    return splits, clades


def build_and_verify_H(splits_L, splits_R, n: int):
    """Build the (n-1) x (n-1) signed-agreement matrix H via two independent methods.

    Method 1: Enumerate all C(n, 2) unordered leaf pairs {a, b}, find their unique LCAs
    in L and R, and accumulate +1 for reference agreement and -1 for disagreement.
    Method 2: H[i][j] = |A_i & C_j|*|B_i & D_j| - |A_i & D_j|*|B_i & C_j|.
    Asserts both methods agree on every single entry.
    """
    m = n - 1
    assert len(splits_L) == m and len(splits_R) == m

    lca_L = {}
    for idx, (a_mask, b_mask) in enumerate(splits_L):
        la = [x for x in range(n) if (a_mask >> x) & 1]
        lb = [x for x in range(n) if (b_mask >> x) & 1]
        for a in la:
            for b in lb:
                if a < b:
                    pair = (a, b)
                    sgn = 1
                else:
                    pair = (b, a)
                    sgn = -1
                assert pair not in lca_L, "Pair separated by multiple splits in L"
                lca_L[pair] = (idx, sgn)

    lca_R = {}
    for idx, (c_mask, d_mask) in enumerate(splits_R):
        lc = [x for x in range(n) if (c_mask >> x) & 1]
        ld = [x for x in range(n) if (d_mask >> x) & 1]
        for c in lc:
            for d in ld:
                if c < d:
                    pair = (c, d)
                    sgn = 1
                else:
                    pair = (d, c)
                    sgn = -1
                assert pair not in lca_R, "Pair separated by multiple splits in R"
                lca_R[pair] = (idx, sgn)

    expected_pairs = n * (n - 1) // 2
    assert len(lca_L) == expected_pairs and len(lca_R) == expected_pairs

    H_pair = [[0] * m for _ in range(m)]
    for pair, (i, s_l) in lca_L.items():
        j, s_r = lca_R[pair]
        H_pair[i][j] += s_l * s_r

    H_det = [[0] * m for _ in range(m)]
    for i, (a_mask, b_mask) in enumerate(splits_L):
        for j, (c_mask, d_mask) in enumerate(splits_R):
            val = (
                (a_mask & c_mask).bit_count() * (b_mask & d_mask).bit_count()
                - (a_mask & d_mask).bit_count() * (b_mask & c_mask).bit_count()
            )
            assert val == H_pair[i][j], "H-matrix cross-check mismatch"
            H_det[i][j] = val

    return H_det


def layout_from_signs(tree, split_signs):
    """Materialize the leaf ordering induced by post-order internal flip signs (+1/-1)."""
    idx = [0]

    def dfs(node):
        if isinstance(node, int):
            return [node]
        left_ord = dfs(node[0])
        right_ord = dfs(node[1])
        s = split_signs[idx[0]]
        idx[0] += 1
        assert s in (1, -1)
        if s == 1:
            return left_ord + right_ord
        return right_ord + left_ord

    order = dfs(tree)
    assert idx[0] == len(split_signs)
    return order


def verify_valid_layout(order, clade_masks, n: int):
    """Verify `order` is a permutation of 0..n-1 in which every tree clade is contiguous."""
    assert len(order) == n and len(set(order)) == n
    pos = [0] * n
    for p, leaf in enumerate(order):
        assert 0 <= leaf < n
        pos[leaf] = p
    for mask in clade_masks:
        size = mask.bit_count()
        lo = n
        hi = -1
        tmp = mask
        while tmp:
            lsb = tmp & -tmp
            leaf = lsb.bit_length() - 1
            p = pos[leaf]
            if p < lo:
                lo = p
            if p > hi:
                hi = p
            tmp ^= lsb
        assert hi - lo + 1 == size, "Clade is not contiguous in materialized layout"


def count_inversions_direct(pi_L, pi_R):
    """Count crossing pairs directly from two linear leaf orders on 0..n-1."""
    n = len(pi_L)
    assert len(pi_R) == n
    pos_R = [0] * n
    for idx, leaf in enumerate(pi_R):
        pos_R[leaf] = idx
    inv = 0
    for i in range(n):
        pr_i = pos_R[pi_L[i]]
        for j in range(i + 1, n):
            if pr_i > pos_R[pi_L[j]]:
                inv += 1
    return inv


def enumerate_all_layouts_bruteforce(tree):
    """Enumerate all 2^(n-1) leaf orderings of a small rooted binary tree directly."""
    if isinstance(tree, int):
        return [[tree]]
    left_orders = enumerate_all_layouts_bruteforce(tree[0])
    right_orders = enumerate_all_layouts_bruteforce(tree[1])
    out = []
    for a in left_orders:
        for b in right_orders:
            out.append(a + b)
            out.append(b + a)
    return out


def exact_crt_full_sign_enum(H, n: int):
    """Exact crt(T) for small n by enumerating ALL 2^(n-1) left sign vectors."""
    m = n - 1
    max_g = -1
    for mask in range(1 << m):
        x = [1 if ((mask >> b) & 1) == 0 else -1 for b in range(m)]
        val = 0
        for j in range(m):
            col_dot = 0
            for i in range(m):
                col_dot += x[i] * H[i][j]
            val += col_dot if col_dot >= 0 else -col_dot
        if val > max_g:
            max_g = val
    pairs = n * (n - 1) // 2
    assert (pairs - max_g) % 2 == 0
    return (pairs - max_g) // 2, max_g


def find_grid_frontiers(tree_L, tree_R, target_R: int, target_C: int):
    """Contract tree_L into target_R row clades and tree_R into target_C column clades
    by top-down largest-clade splitting, then verify every row/column pair shares at most
    one leaf (validity is independently re-verified by the block-zero assertion on H)."""
    def clade_mask(node):
        if isinstance(node, int):
            return 1 << node
        return clade_mask(node[0]) | clade_mask(node[1])

    def split_top_k(root, k: int):
        front = [(root, clade_mask(root))]
        while len(front) < k:
            best_idx = 0
            best_sz = -1
            for idx, (node, mask) in enumerate(front):
                if isinstance(node, tuple):
                    sz = mask.bit_count()
                    if sz > best_sz:
                        best_sz = sz
                        best_idx = idx
            assert best_sz >= 2, "Cannot split tree into requested frontier size"
            node, _ = front[best_idx]
            front[best_idx : best_idx + 1] = [
                (node[0], clade_mask(node[0])),
                (node[1], clade_mask(node[1])),
            ]
        return [m for _, m in front]

    row_masks = split_top_k(tree_L, target_R)
    col_masks = split_top_k(tree_R, target_C)
    for rm in row_masks:
        for cm in col_masks:
            assert (rm & cm).bit_count() <= 1, "Row/column frontier pair shares >1 leaf"
    return row_masks, col_masks


def exact_crt_block_zero(splits_L, splits_R, H, row_masks, col_masks, n: int):
    """Exact crossing number over ALL 2^(2n-2) layout pairs via verified block-zero decomposition.

    Partitions splits_L into (topL, graftL) and splits_R into (topR, graftR), explicitly
    asserts H[i][j] == 0 for ALL i in graftL and j in graftR, and exhaustively
    enumerates ALL 2^|topL| x 2^|topR| top-sign pairs (x, y) in verified Gray-code order
    without symmetry shortcuts.
    """
    m = n - 1
    topL, graftL = [], []
    for i, (a_m, b_m) in enumerate(splits_L):
        u = a_m | b_m
        if any((u & rm) == u for rm in row_masks):
            graftL.append(i)
        else:
            topL.append(i)

    topR, graftR = [], []
    for j, (c_m, d_m) in enumerate(splits_R):
        v = c_m | d_m
        if any((v & cm) == v for cm in col_masks):
            graftR.append(j)
        else:
            topR.append(j)

    kL = len(topL)
    kR = len(topR)
    assert kL == len(row_masks) - 1 and kR == len(col_masks) - 1
    assert kL + len(graftL) == m and kR + len(graftR) == m

    for i in graftL:
        row_i = H[i]
        for j in graftR:
            assert row_i[j] == 0, "Non-zero graft-graft entry violates block-zero theorem"

    A = [[H[i][j] for j in topR] for i in topL]
    B = [[H[i][j] for j in graftR] for i in topL]
    C = [[H[i][j] for j in topR] for i in graftL]

    nX = 1 << kL
    nY = 1 << kR
    n_gL = len(graftL)
    n_gR = len(graftR)

    B_nz = [[(u, B[u][q]) for u in range(kL) if B[u][q] != 0] for q in range(n_gR)]
    C_nz = [[(v, C[p][v]) for v in range(kR) if C[p][v] != 0] for p in range(n_gL)]

    all_X = []
    xA_list = []
    termB_list = []
    zB_list = []
    for mx in range(nX):
        x = [1 if ((mx >> b) & 1) == 0 else -1 for b in range(kL)]
        all_X.append(x)
        xA = [0] * kR
        for u in range(kL):
            xu = x[u]
            au = A[u]
            for v in range(kR):
                xA[v] += xu * au[v]
        xA_list.append(xA)
        tb = 0
        zb = 0
        for col in B_nz:
            s = 0
            for u, val in col:
                s += x[u] * val
            if s == 0:
                zb += 1
            else:
                tb += s if s > 0 else -s
        termB_list.append(tb)
        zB_list.append(zb)

    all_Y = []
    termC_list = []
    zC_list = []
    for my in range(nY):
        y = [1 if ((my >> b) & 1) == 0 else -1 for b in range(kR)]
        all_Y.append(y)
        tc = 0
        zc = 0
        for row in C_nz:
            s = 0
            for v, val in row:
                s += val * y[v]
            if s == 0:
                zc += 1
            else:
                tc += s if s > 0 else -s
        termC_list.append(tc)
        zC_list.append(zc)

    # Exact Gray-code traversal over all nY = 2^kR masks (1 bit flip per step).
    gray_order = [idx ^ (idx >> 1) for idx in range(nY)]
    assert gray_order[0] == 0 and len(set(gray_order)) == nY
    gray_steps = []
    for t in range(1, nY):
        prev_my = gray_order[t - 1]
        cur_my = gray_order[t]
        diff = prev_my ^ cur_my
        assert diff > 0 and (diff & (diff - 1)) == 0
        b = diff.bit_length() - 1
        delta_idx = (b + kR) if ((cur_my >> b) & 1) else b
        gray_steps.append((delta_idx, cur_my, termC_list[cur_my]))

    y_last = all_Y[gray_order[-1]]
    tc0 = termC_list[0]
    zc0 = zC_list[0]

    max_g = -1
    top_ties = 0
    total_mult = 0
    best_mx = 0
    best_my = 0

    for mx in range(nX):
        xA = xA_list[mx]
        tb = termB_list[mx]
        zb = zB_list[mx]
        deltas = [2 * v for v in xA] + [-2 * v for v in xA]
        cur = sum(xA) + tb
        g0 = cur + tc0
        if g0 >= max_g:
            if g0 > max_g:
                max_g = g0
                top_ties = 1
                total_mult = 1 << (zb + zc0)
                best_mx = mx
                best_my = 0
            else:
                top_ties += 1
                total_mult += 1 << (zb + zc0)
        for delta_idx, my, tc in gray_steps:
            cur += deltas[delta_idx]
            g_val = cur + tc
            if g_val >= max_g:
                if g_val > max_g:
                    max_g = g_val
                    top_ties = 1
                    total_mult = 1 << (zb + zC_list[my])
                    best_mx = mx
                    best_my = my
                else:
                    top_ties += 1
                    total_mult += 1 << (zb + zC_list[my])
        assert cur - tb == sum(xA[v] * y_last[v] for v in range(kR)), (
            "Gray-code accumulator cross-check failed"
        )

    pairs = n * (n - 1) // 2
    assert (pairs - max_g) % 2 == 0
    crt = (pairs - max_g) // 2

    x_best = all_X[best_mx]
    y_best = all_Y[best_my]
    sL = [0] * m
    sR = [0] * m
    for u, i in enumerate(topL):
        sL[i] = x_best[u]
    for v, j in enumerate(topR):
        sR[j] = y_best[v]
    for p, i in enumerate(graftL):
        cp = C[p]
        val = 0
        for v in range(kR):
            val += cp[v] * y_best[v]
        sL[i] = 1 if val >= 0 else -1
    for q, j in enumerate(graftR):
        val = 0
        for u in range(kL):
            val += x_best[u] * B[u][q]
        sR[j] = 1 if val >= 0 else -1

    quad = 0
    for i in range(m):
        si = sL[i]
        hi = H[i]
        for j in range(m):
            quad += si * hi[j] * sR[j]
    assert quad == max_g, "Reconstructed sign vector does not attain max_g"

    return {
        "crt": crt,
        "max_g": max_g,
        "top_pairs_checked": nX * nY,
        "top_ties": top_ties,
        "total_min_layout_pairs": total_mult,
        "sL": sL,
        "sR": sR,
        "topL_size": kL,
        "topR_size": kR,
        "graft_zero_entries": n_gL * n_gR,
    }


def run_self_tests():
    """Verify exactness on two independent small controls before running the n=167 proof."""
    # Self-test 1: 6-leaf 2x3 grid tanglegram (gamma(6) = 3).
    t6L = parse_newick("(((0,1),2),((3,4),5));")
    t6R = parse_newick("((0,3),((1,4),(2,5)));")
    sp6L, cl6L = verify_tree_and_collect_splits(t6L, 6)
    sp6R, cl6R = verify_tree_and_collect_splits(t6R, 6)
    H6 = build_and_verify_H(sp6L, sp6R, 6)

    bf_min = 1000
    orders_6L = enumerate_all_layouts_bruteforce(t6L)
    orders_6R = enumerate_all_layouts_bruteforce(t6R)
    assert len(orders_6L) == 32 and len(orders_6R) == 32
    for oL in orders_6L:
        for oR in orders_6R:
            c = count_inversions_direct(oL, oR)
            if c < bf_min:
                bf_min = c
    assert bf_min == 3

    crt6_full, g6_full = exact_crt_full_sign_enum(H6, 6)
    assert crt6_full == bf_min == 3

    rm6, cm6 = find_grid_frontiers(t6L, t6R, 2, 3)
    res6_bz = exact_crt_block_zero(sp6L, sp6R, H6, rm6, cm6, 6)
    assert res6_bz["crt"] == bf_min == 3 and res6_bz["max_g"] == g6_full
    pi6L = layout_from_signs(t6L, res6_bz["sL"])
    pi6R = layout_from_signs(t6R, res6_bz["sR"])
    verify_valid_layout(pi6L, cl6L, 6)
    verify_valid_layout(pi6R, cl6R, 6)
    assert count_inversions_direct(pi6L, pi6R) == 3

    # Self-test 2: 8-leaf published optimum (gamma(8) = 9, Billey-Konvalinka-Matsen 2017).
    t8L = parse_newick("(((0,1),(2,3)),((4,5),(6,7)));")
    t8R = parse_newick("(((3,7),(4,1)),((2,5),(0,6)));")
    sp8L, _ = verify_tree_and_collect_splits(t8L, 8)
    sp8R, _ = verify_tree_and_collect_splits(t8R, 8)
    H8 = build_and_verify_H(sp8L, sp8R, 8)
    crt8, g8 = exact_crt_full_sign_enum(H8, 8)
    assert crt8 == 9 and g8 == 10

    orders_8L = enumerate_all_layouts_bruteforce(t8L)
    assert len(orders_8L) == 128
    min_direct_8 = 1000
    for oL in orders_8L:
        posL = [0] * 8
        for p, leaf in enumerate(oL):
            posL[leaf] = p
        cost = 0
        for c_m, d_m in sp8R:
            lc = [x for x in range(8) if (c_m >> x) & 1]
            ld = [x for x in range(8) if (d_m >> x) & 1]
            ab = len(lc) * len(ld)
            xv = 0
            for a in lc:
                pa = posL[a]
                for b in ld:
                    if pa > posL[b]:
                        xv += 1
            cost += xv if xv <= ab - xv else ab - xv
        if cost < min_direct_8:
            min_direct_8 = cost
    assert min_direct_8 == 9


def main():
    run_self_tests()

    tree_L = parse_newick(LEFT_NEWICK)
    tree_R = parse_newick(RIGHT_NEWICK)
    splits_L, clades_L = verify_tree_and_collect_splits(tree_L, EXPECTED_N)
    splits_R, clades_R = verify_tree_and_collect_splits(tree_R, EXPECTED_N)

    H = build_and_verify_H(splits_L, splits_R, EXPECTED_N)
    row_masks, col_masks = find_grid_frontiers(tree_L, tree_R, EXPECTED_R, EXPECTED_C)

    grid_rows = []
    occ_total = 0
    for rm in row_masks:
        bits = []
        for cm in col_masks:
            cnt = (rm & cm).bit_count()
            assert cnt in (0, 1)
            occ_total += cnt
            bits.append("1" if cnt == 1 else "0")
        grid_rows.append("".join(bits))
    assert occ_total == EXPECTED_N

    res = exact_crt_block_zero(splits_L, splits_R, H, row_masks, col_masks, EXPECTED_N)
    assert res["crt"] == EXPECTED_CRT
    assert res["max_g"] == EXPECTED_MAX_G
    assert res["top_ties"] == EXPECTED_TOP_TIES
    assert res["total_min_layout_pairs"] == EXPECTED_TOTAL_MIN_LAYOUT_PAIRS

    pi_L = layout_from_signs(tree_L, res["sL"])
    pi_R = layout_from_signs(tree_R, res["sR"])
    verify_valid_layout(pi_L, clades_L, EXPECTED_N)
    verify_valid_layout(pi_R, clades_R, EXPECTED_N)
    direct_crossings = count_inversions_direct(pi_L, pi_R)
    assert direct_crossings == EXPECTED_CRT

    summary = {
        "n": EXPECTED_N,
        "grid": f"{EXPECTED_R}x{EXPECTED_C}",
        "vacant_cells": EXPECTED_R * EXPECTED_C - EXPECTED_N,
        "occupancy": grid_rows,
        "left_newick": LEFT_NEWICK,
        "right_newick": RIGHT_NEWICK,
        "matching": "identity (0..166)",
        "pairs": EXPECTED_N * (EXPECTED_N - 1) // 2,
        "max_signed_agreement": res["max_g"],
        "exact_crt": res["crt"],
        "graft_zero_entries_verified": res["graft_zero_entries"],
        "top_sign_pairs_checked": res["top_pairs_checked"],
        "minimizing_top_sign_pairs": res["top_ties"],
        "minimizing_complete_layout_pairs": res["total_min_layout_pairs"],
        "attaining_pi_L": pi_L,
        "attaining_pi_R": pi_R,
        "direct_recount_crossings": direct_crossings,
        "self_tests": {"n6_grid_bruteforce_crt": 3, "n8_published_control_crt": 9},
    }
    print(json.dumps(summary, separators=(",", ":")))
    print(json.dumps({"interval": [str(EXPECTED_CRT), str(EXPECTED_CRT)]}))


if __name__ == "__main__":
    main()
