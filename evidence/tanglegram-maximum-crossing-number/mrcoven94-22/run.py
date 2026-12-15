#!/usr/bin/env python3
"""Certified exact crossing number crt(T) = 17897 for a 271-leaf rooted binary tanglegram.

Proves gamma(271) >= 17897 (98.206% of the universal ceiling 18224) via a 16 x 17
single-hole incomplete grid (unique vacant cell at (row 15, col 16); double-tilt
lowest-Frobenius (4,(4,(4,4))) left top tree and (4,(4,(4,5))) depth-6 right top tree)
using 100% pure Python 3.12 standard-library exact integer arithmetic (zero floats, zero
true divisions, zero third-party dependencies).
"""

if not __debug__:
    raise SystemExit(1)

import json


# Primary 271-leaf witness (16 x 17 incomplete grid with unique vacant cell at (15, 16)).
# Labels 0..270 use the identity matching i <-> i.
LEFT_NEWICK = (
    "((((((9,(7,(14,3))),(12,(10,(4,(15,0))))),((11,(6,(1,16))),(8,((13,2),5)))),(((2"
    "7,(23,(33,19))),(26,(22,(29,17)))),(((30,((18,31),21)),25),((24,(20,32)),28)))),"
    "((((44,(38,(49,37))),((((35,47),40),46),43)),(((41,(36,48)),42),(45,((50,34),39)"
    "))),(((59,(57,(66,51))),((61,((53,65),55)),64)),((62,(56,(67,52))),(60,(58,(63,5"
    "4))))))),((((((78,((82,71),75)),(80,((73,(68,83)),76))),((((84,69),72),77),((74,"
    "(81,70)),79))),(((((99,86),89),94),(95,((101,87),92))),((93,(90,(88,100))),((98,"
    "((85,97),91)),96)))),((((112,((117,102),106)),((110,(104,114)),(109,115))),((((1"
    "03,116),107),113),((108,(118,105)),111))),(((128,((134,121),126)),(132,(129,(123"
    ",(120,133))))),((((135,122),125),127),(130,(124,(131,119))))))),((((((((152,136)"
    ",143),147),((140,(149,139)),144)),((((138,151),141),146),(145,(((150,137),142),1"
    "48)))),(((163,((169,153),159)),((157,(166,156)),161)),(((162,(165,155)),(167,160"
    ")),(164,((154,168),158))))),(((((176,(182,171)),180),((174,(186,173)),179)),(((1"
    "83,(175,(185,172))),178),(((170,184),177),181))),(((197,(194,(203,189))),(((200,"
    "188),192),195)),((((190,202),191),198),(((187,201),196),(199,193)))))),(((((212,"
    "(210,(205,219))),(216,(((206,218),208),215))),((((220,207),209),213),(214,(211,("
    "217,204))))),(((232,(((224,236),227),233)),(((222,235),226),229)),((231,(228,(23"
    "4,221))),(230,((237,223),225))))),((((249,((250,240),242)),(246,(245,(239,254)))"
    "),(((251,244),((241,252),248)),(247,((238,253),243)))),(((263,(261,(267,256))),("
    "265,(260,(257,270)))),((((268,258),262),266),(264,(259,(269,255))))))))));"
)

RIGHT_NEWICK = (
    "((((((221,(119,(0,187))),((85,(153,51)),255)),((170,((34,204),68)),(238,((136,17"
    "),102)))),((((69,(1,256)),188),(((205,52),103),137)),((171,((18,222),86)),(154,("
    "239,(120,35)))))),((((((19,206),104),189),((87,(257,36)),138)),((((53,223),70),1"
    "55),((121,(2,240)),172))),(((156,(71,(54,241))),((122,(20,207)),190)),((139,((3,"
    "224),105)),(((37,258),88),173))))),((((((174,((225,55),72)),(157,(106,(4,242))))"
    ",((140,(89,(21,208))),(((259,38),123),191))),(((158,(73,(226,22))),(175,((260,39"
    "),107))),((141,(90,(209,56))),(192,((243,5),124))))),((((227,(74,(142,23))),(((4"
    "0,261),125),193)),((((210,6),108),159),(176,((244,57),91)))),(((143,((228,58),92"
    ")),(194,(109,(24,245)))),((160,((41,262),126)),(211,(75,(177,7))))))),((((((144,"
    "((8,229),76)),(263,((42,195),110))),((212,(127,(59,161))),(((178,25),93),246))),"
    "(((264,(111,(9,162))),(213,(77,(60,196)))),((247,(94,(179,43))),(((26,145),128),"
    "230)))),((((146,(231,(10,112))),(197,(78,(44,248)))),((163,(95,(214,61))),(((129"
    ",27),265),180))),((((96,(215,28)),164),(198,(113,(45,249)))),((((147,62),130),23"
    "2),(((11,266),79),181))))),(((((199,(131,(63,233))),((80,(29,250)),148)),((182,("
    "(46,216),97)),(165,(114,(12,267))))),(((((217,64),132),183),(149,((268,30),81)))"
    ",((166,((47,251),98)),(200,((13,234),115))))),((((184,(218,(31,82))),(150,(116,("
    "252,65)))),(((99,(14,269)),167),(201,(235,(48,133))))),((((185,((66,236),117)),("
    "(100,(15,270)),151)),((168,((219,49),134)),(202,(253,(83,32))))),(((169,(135,(25"
    "4,50))),((203,16),84)),((186,(237,(33,101))),(152,(118,(67,220)))))))))));"
)

EXPECTED_N = 271
EXPECTED_R = 16
EXPECTED_C = 17
EXPECTED_CRT = 17897
EXPECTED_MAX_G = 791
EXPECTED_TOP_TIES = 3036
EXPECTED_TOTAL_MIN_LAYOUT_PAIRS = 11616829328654009789380521099264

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
    """Exact crossing number over ALL 2^(2n-2) layout pairs via verified block-zero and
    exact active-projection decomposition.

    1. Partitions splits into (topL, graftL) and (topR, graftR) and explicitly asserts
       H[i][j] == 0 for ALL (i, j) in graftL x graftR.
    2. Explicitly identifies active rows/columns of top-top block A = H[topL, topR] and
       asserts every row outside activeL and every column outside activeR vanishes
       identically in A.
    3. Exhaustively evaluates ||x^T B||_1 over ALL 2^|topL| left top-sign vectors x and
       ||C y||_1 over ALL 2^|topR| right top-sign vectors y, grouping exact maxima and
       complete-layout multiplicities by their projections onto (activeL, activeR).
    4. Exhaustively combines ALL 2^|activeL| x 2^|activeR| projected pairs to certify the
       exact global maximum G, exact top-sign tie count, and exact complete-layout count
       over all 2^|topL| x 2^|topR| top-sign pairs without any approximation or symmetry
       shortcut.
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

    # Identify exact support of A and assert all entries outside activeL x activeR are 0.
    activeL = [u for u in range(kL) if any(A[u][v] != 0 for v in range(kR))]
    activeR = [v for v in range(kR) if any(A[u][v] != 0 for u in range(kL))]
    actL_set = set(activeL)
    actR_set = set(activeR)
    for u in range(kL):
        for v in range(kR):
            if u not in actL_set or v not in actR_set:
                assert A[u][v] == 0, "Unexpected non-zero entry outside active support of A"

    nX = 1 << kL
    nY = 1 << kR
    nAL = 1 << len(activeL)
    nAR = 1 << len(activeR)
    n_gL = len(graftL)
    n_gR = len(graftR)

    B_nz = [[(u, B[u][q]) for u in range(kL) if B[u][q] != 0] for q in range(n_gR)]
    C_nz = [[(v, C[p][v]) for v in range(kR) if C[p][v] != 0] for p in range(n_gL)]

    # Exhaustively evaluate all nX = 2^kL left top-sign vectors x and bucket by activeL bits.
    maxB = [-1] * nAL
    cntB = [0] * nAL
    multB = [0] * nAL
    repX = [0] * nAL
    total_x_seen = 0
    for mx in range(nX):
        x = [1 if ((mx >> b) & 1) == 0 else -1 for b in range(kL)]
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
        pL = 0
        for bit_idx, u in enumerate(activeL):
            if (mx >> u) & 1:
                pL |= 1 << bit_idx
        total_x_seen += 1
        if tb > maxB[pL]:
            maxB[pL] = tb
            cntB[pL] = 1
            multB[pL] = 1 << zb
            repX[pL] = mx
        elif tb == maxB[pL]:
            cntB[pL] += 1
            multB[pL] += 1 << zb
    assert total_x_seen == nX and all(v >= 0 for v in maxB)

    # Exhaustively evaluate all nY = 2^kR right top-sign vectors y and bucket by activeR bits.
    maxC = [-1] * nAR
    cntC = [0] * nAR
    multC = [0] * nAR
    repY = [0] * nAR
    total_y_seen = 0
    for my in range(nY):
        y = [1 if ((my >> b) & 1) == 0 else -1 for b in range(kR)]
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
        pR = 0
        for bit_idx, v in enumerate(activeR):
            if (my >> v) & 1:
                pR |= 1 << bit_idx
        total_y_seen += 1
        if tc > maxC[pR]:
            maxC[pR] = tc
            cntC[pR] = 1
            multC[pR] = 1 << zc
            repY[pR] = my
        elif tc == maxC[pR]:
            cntC[pR] += 1
            multC[pR] += 1 << zc
    assert total_y_seen == nY and all(v >= 0 for v in maxC)

    # Reduced active-support submatrix A_act (len(activeL) x len(activeR)).
    A_act = [[A[u][v] for v in activeR] for u in activeL]
    kAL = len(activeL)
    kAR = len(activeR)
    y_act_vecs = [
        [1 if ((pR >> b) & 1) == 0 else -1 for b in range(kAR)]
        for pR in range(nAR)
    ]

    max_g = -1
    top_ties = 0
    total_mult = 0
    best_pL = 0
    best_pR = 0

    for pL in range(nAL):
        x_act = [1 if ((pL >> b) & 1) == 0 else -1 for b in range(kAL)]
        xA = [0] * kAR
        for u in range(kAL):
            xu = x_act[u]
            au = A_act[u]
            for v in range(kAR):
                xA[v] += xu * au[v]
        mb = maxB[pL]
        cb = cntB[pL]
        mub = multB[pL]
        for pR in range(nAR):
            ya = y_act_vecs[pR]
            dot_a = 0
            for v in range(kAR):
                dot_a += xA[v] * ya[v]
            g_val = dot_a + mb + maxC[pR]
            if g_val > max_g:
                max_g = g_val
                top_ties = cb * cntC[pR]
                total_mult = mub * multC[pR]
                best_pL = pL
                best_pR = pR
            elif g_val == max_g:
                top_ties += cb * cntC[pR]
                total_mult += mub * multC[pR]

    pairs = n * (n - 1) // 2
    assert (pairs - max_g) % 2 == 0
    crt = (pairs - max_g) // 2

    best_mx = repX[best_pL]
    best_my = repY[best_pR]
    x_best = [1 if ((best_mx >> b) & 1) == 0 else -1 for b in range(kL)]
    y_best = [1 if ((best_my >> b) & 1) == 0 else -1 for b in range(kR)]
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
        "active_topL": kAL,
        "active_topR": kAR,
        "top_ties": top_ties,
        "total_min_layout_pairs": total_mult,
        "sL": sL,
        "sR": sR,
        "topL_size": kL,
        "topR_size": kR,
        "graft_zero_entries": n_gL * n_gR,
    }


def run_self_tests():
    """Verify exactness on two independent small controls before running the n=271 proof."""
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
        "matching": "identity (0..270)",
        "pairs": EXPECTED_N * (EXPECTED_N - 1) // 2,
        "max_signed_agreement": res["max_g"],
        "exact_crt": res["crt"],
        "graft_zero_entries_verified": res["graft_zero_entries"],
        "active_top_block_dims": [res["active_topL"], res["active_topR"]],
        "top_sign_pairs_certified": res["top_pairs_checked"],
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
