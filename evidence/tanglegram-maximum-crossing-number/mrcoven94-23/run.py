#!/usr/bin/env python3
"""Certified exact crossing number crt(T) = 31595 for a 359-leaf rooted binary tanglegram.

Proves gamma(359) >= 31595 (98.611% of the universal ceiling 32040) via an 18 x 20
single-hole incomplete grid (unique vacant cell at (row 17, col 19); (6,(6,6)) left top
tree and (8,(4,(4,4))) right top tree) using 100% pure Python 3.12 standard-library exact
integer arithmetic with cherry-first reflected Gray-code active-projection certification
over all 68,719,476,736 top-sign pairs (zero floats, zero true divisions, zero third-party
dependencies).
"""

if not __debug__:
    raise SystemExit(1)

import json


# Primary 359-leaf witness (18 x 20 incomplete grid with unique vacant cell at (17, 19)).
# Labels 0..358 use the identity matching i <-> i.
LEFT_NEWICK = (
    "((((((((5,11),((2,18),12)),((1,17),((15,7),8))),((((4,14),9),(19,0)),((10,(3,16)"
    "),(6,13)))),((((33,26),((37,21),31)),((38,23),((24,29),34))),(((22,30),(32,(36,2"
    "5))),((28,(39,27)),(35,20))))),((((43,58),(48,(55,44))),((53,40),(51,(56,47)))),"
    "((((59,46),54),(50,42)),((57,45),(49,(52,41)))))),((((((64,78),(71,(62,74))),((7"
    "7,(60,68)),(66,73))),((75,((63,76),(69,65))),((61,72),((70,67),79)))),((((96,84)"
    ",((81,93),90)),((87,94),(88,(83,99)))),(((82,92),(97,(89,86))),(((91,80),95),(98"
    ",85))))),((((118,105),(115,(108,101))),(((117,106),111),(103,112))),(((116,100),"
    "(110,(104,113))),((102,114),((119,107),109)))))),((((((((120,139),(128,(132,124)"
    ")),((131,(137,122)),(127,134))),((133,((136,125),(129,121))),((138,(130,126)),(1"
    "23,135)))),((((153,147),((141,158),150)),((144,155),(148,(142,157)))),(((152,140"
    "),((159,146),151)),((143,156),((149,145),154))))),((((169,(174,165)),(160,176)),"
    "(((167,171),173),(178,162))),(((164,175),(177,(163,170))),(((172,161),168),(179,"
    "166))))),((((((199,183),(189,(184,192))),((195,(197,187)),(180,191))),(((190,(19"
    "4,186)),(181,198)),((193,182),((196,185),188)))),((((218,204),(210,(212,203))),("
    "(217,207),((214,201),209))),(((211,(215,205)),(216,202)),((213,206),((219,200),2"
    "08))))),((((225,234),((220,236),228)),((223,231),((226,239),232))),(((224,237),("
    "229,(233,221))),((222,235),(230,(238,227))))))),(((((((247,259),((249,242),254))"
    ",(((257,241),251),(253,245))),((255,((256,240),(250,246))),((248,(252,243)),(258"
    ",244)))),(((272,((265,277),(270,263))),(((278,260),(267,268)),274)),(((264,276),"
    "((261,275),271)),((262,273),(269,(266,279)))))),(((293,((280,289),(285,298))),(("
    "(283,290),297),(294,286))),(((291,(299,284)),(281,295)),(((282,296),(288,287)),2"
    "92)))),(((((312,302),(308,(306,319))),((317,300),(314,(310,305)))),(((303,315),("
    "311,(318,304))),((316,301),(309,(313,307))))),((((((329,322),335),(336,327)),((("
    "320,338),332),(325,330))),((((331,326),334),(321,339)),((324,333),(328,(323,337)"
    ")))),((((349,(354,341)),(344,356)),((355,(351,342)),(352,346))),(((343,358),(347"
    ",348)),((357,345),((353,340),350)))))))));"
)

RIGHT_NEWICK = (
    "((((((((140,(280,20)),(220,(300,80))),(((320,40),160),(200,(100,260)))),(((60,34"
    "0),120),(180,(240,0)))),((((241,(161,21)),((101,301),201)),((221,(61,281)),(121,"
    "(41,341)))),(((81,181),261),(141,(321,1))))),(((((202,(42,262)),((102,302),122))"
    ",((222,(282,2)),((62,322),162))),((182,(82,342)),(142,(22,242)))),((((163,(343,1"
    "03)),(223,(3,243))),((143,(43,303)),(183,(63,263)))),((203,(23,323)),((83,283),1"
    "23))))),(((((204,(344,4)),((64,264),144)),((((44,304),224),((84,244),124)),((184"
    ",(24,324)),(164,(104,284))))),((((5,325),165),((285,85),205)),(((225,(45,345)),("
    "145,(245,105))),((185,(65,265)),((25,305),125))))),(((((146,(26,306)),(226,(86,2"
    "86))),((206,(246,46)),(166,(66,346)))),(((6,266),126),(186,(326,106)))),((((87,3"
    "27),207),((47,267),147)),(((127,(107,287)),((7,347),227)),(((247,27),187),(167,("
    "307,67)))))))),(((((((228,(68,348)),((268,8),168)),(((288,48),208),(128,(308,88)"
    "))),(((28,328),148),((248,108),188))),(((209,(89,329)),(129,(9,249))),((((69,269"
    "),169),((349,29),229)),((149,(109,309)),((49,289),189))))),(((((170,(70,290)),(("
    "50,330),190)),((250,(90,150)),(230,(10,350)))),(((310,110),130),((270,30),210)))"
    ",(((211,(71,311)),((11,251),151)),(((171,(271,111)),((31,331),231)),((291,(131,5"
    "1)),(351,(91,191))))))),((((((192,(72,332)),((12,172),272)),((((212,92),252),((5"
    "2,352),132)),((152,(32,312)),((112,292),232)))),(((193,(53,253)),(333,(93,133)))"
    ",((((113,353),153),(213,(13,293))),(((33,273),173),(233,(73,313)))))),(((((294,("
    "74,154)),(194,(314,54))),((214,(114,354)),(254,(34,174)))),(((14,334),134),(234,"
    "(274,94)))),(((235,(75,335)),(155,(35,255))),(((135,(275,15)),((355,115),215)),("
    "((195,95),295),(175,(55,315))))))),((((((76,356),136),((296,36),216)),(((236,(33"
    "6,56)),((116,276),156)),((176,(96,256)),(196,(16,316))))),(((217,(77,277)),((37,"
    "337),157)),(((237,(57,257)),((97,317),177)),((197,(117,297)),(137,(357,17)))))),"
    "(((((338,58),238),(278,(138,78))),((((118,298),178),((18,318),198)),((158,(358,9"
    "8)),(218,(258,38))))),((((39,159),279),(199,(299,79))),(((59,139),((339,119),219"
    ")),(((179,99),319),((259,19),239)))))))));"
)

EXPECTED_N = 359
EXPECTED_R = 18
EXPECTED_C = 20
EXPECTED_CRT = 31595
EXPECTED_MAX_G = 1071
EXPECTED_TOP_TIES = 4968
EXPECTED_TOTAL_MIN_LAYOUT_PAIRS = 299311042048443098861981947066811157719008968317050095828729856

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


def _gray_bucket_l1(mat_cols, k: int, n_out: int, active_indices):
    """Exhaustively evaluate ||M^T v||_1 and zero-entry counts over ALL 2^k sign vectors
    v in {+1, -1}^k using an exact sparsity-ordered (cherry-first) reflected Gray code.

    `mat_cols[u]` is the list of (idx, val) nonzero entries affected by coordinate u.
    Zero approximation and zero symmetry shortcuts: visits every single one of the 2^k
    sign vectors once (verified bijectively) and cross-checks the final running vector
    against a direct from-scratch recomputation.
    """
    n_states = 1 << k
    n_act = 1 << len(active_indices)
    act_pos = {u: idx for idx, u in enumerate(active_indices)}

    # Order Gray-code bits by ascending nonzero count so sparsest (cherry) splits flip most often.
    order = sorted(range(k), key=lambda u: (len(mat_cols[u]), u))
    assert len(order) == k and sorted(order) == list(range(k))

    # Precompute +2*val (flip -1 -> +1) and -2*val (flip +1 -> -1) delta lists per Gray bit.
    delta_to_neg = [[(q, -2 * val) for q, val in mat_cols[u]] for u in order]
    delta_to_pos = [[(q, 2 * val) for q, val in mat_cols[u]] for u in order]
    orig_bit_mask = [1 << u for u in order]
    act_bit_mask = [(1 << act_pos[u]) if u in act_pos else 0 for u in order]

    # Initial state: g_mask = 0 (all signs +1, orig mask = 0, proj = 0).
    s = [0] * n_out
    for u in range(k):
        for q, val in mat_cols[u]:
            s[q] += val
    total_l1 = 0
    z_cnt = 0
    for val in s:
        if val == 0:
            z_cnt += 1
        elif val > 0:
            total_l1 += val
        else:
            total_l1 -= val

    max_v = [-1] * n_act
    cnt_v = [0] * n_act
    mult_v = [0] * n_act
    rep_m = [0] * n_act

    max_v[0] = total_l1
    cnt_v[0] = 1
    mult_v[0] = 1 << z_cnt
    rep_m[0] = 0

    g_mask = 0
    orig_m = 0
    proj = 0
    states_seen = 1

    for t in range(1, n_states):
        lsb = t & -t
        b = lsb.bit_length() - 1
        g_mask ^= lsb
        orig_m ^= orig_bit_mask[b]
        proj ^= act_bit_mask[b]
        deltas = delta_to_neg[b] if (g_mask & lsb) else delta_to_pos[b]
        for q, d in deltas:
            old = s[q]
            new = old + d
            s[q] = new
            if old == 0:
                z_cnt -= 1
                total_l1 += new if new > 0 else -new
            elif new == 0:
                z_cnt += 1
                total_l1 -= old if old > 0 else -old
            else:
                old_abs = old if old > 0 else -old
                new_abs = new if new > 0 else -new
                total_l1 += new_abs - old_abs
        states_seen += 1
        mv = max_v[proj]
        if total_l1 > mv:
            max_v[proj] = total_l1
            cnt_v[proj] = 1
            mult_v[proj] = 1 << z_cnt
            rep_m[proj] = orig_m
        elif total_l1 == mv:
            cnt_v[proj] += 1
            mult_v[proj] += 1 << z_cnt

    # Exact bijection & drift-free end-state verification against from-scratch recomputation.
    assert states_seen == n_states
    assert g_mask == ((n_states - 1) ^ ((n_states - 1) >> 1))
    assert all(v >= 0 for v in max_v)
    s_check = [0] * n_out
    for u in range(k):
        sgn = -1 if ((orig_m >> u) & 1) else 1
        for q, val in mat_cols[u]:
            s_check[q] += sgn * val
    assert s == s_check, "Gray-code running vector mismatch"
    assert total_l1 == sum(v if v >= 0 else -v for v in s_check)
    assert z_cnt == sum(1 for v in s_check if v == 0)
    proj_check = 0
    for idx, u in enumerate(active_indices):
        if (orig_m >> u) & 1:
            proj_check |= 1 << idx
    assert proj == proj_check
    return max_v, cnt_v, mult_v, rep_m


def exact_crt_block_zero(splits_L, splits_R, H, row_masks, col_masks, n: int):
    """Exact crossing number over ALL 2^(2n-2) layout pairs via verified block-zero and
    exact active-projection decomposition with sparsity-ordered Gray-code enumeration.

    1. Partitions splits into (topL, graftL) and (topR, graftR) and explicitly asserts
       H[i][j] == 0 for ALL (i, j) in graftL x graftR.
    2. Explicitly identifies active rows/columns of top-top block A = H[topL, topR] and
       asserts every row outside activeL and every column outside activeR vanishes
       identically in A.
    3. Exhaustively evaluates ||x^T B||_1 over ALL 2^|topL| left top-sign vectors x and
       ||C y||_1 over ALL 2^|topR| right top-sign vectors y via exact cherry-first Gray
       code, grouping exact maxima and complete-layout multiplicities by their
       projections onto (activeL, activeR).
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

    # Coordinate-indexed nonzero lists for sparsity-ordered Gray-code evaluation.
    B_by_u = [[(q, B[u][q]) for q in range(n_gR) if B[u][q] != 0] for u in range(kL)]
    C_by_v = [[(p, C[p][v]) for p in range(n_gL) if C[p][v] != 0] for v in range(kR)]

    maxB, cntB, multB, repX = _gray_bucket_l1(B_by_u, kL, n_gR, activeL)
    maxC, cntC, multC, repY = _gray_bucket_l1(C_by_v, kR, n_gL, activeR)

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
    """Verify exactness on two independent small controls before running the n=359 proof."""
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
        "matching": "identity (0..358)",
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
