#!/usr/bin/env python3
"""Certified exact crossing number crt(T) = 47402 for a 439-leaf rooted binary tanglegram.

Proves gamma(439) >= 47402 (98.837% of the universal ceiling 47960) via a 20 x 22
single-hole incomplete grid (unique vacant cell at (row 19, col 21); (8,(4,(4,4))) left
top tree and (8,(8,(2,4))) right top tree, all 21 cherries) using 100% pure Python 3.12
standard-library exact integer arithmetic with cherry-first reflected Gray-code
active-projection certification over all 1,099,511,627,776 (>1.099 trillion) top-sign
pairs (zero floats, zero true divisions, zero third-party dependencies).
"""

if not __debug__:
    raise SystemExit(1)

import json


# Primary 439-leaf witness (20 x 22 incomplete grid with unique vacant cell at (19, 21)).
# Labels 0..438 use the identity matching i <-> i.
LEFT_NEWICK = (
    "((((((((14,(16,7)),(9,(19,2))),((12,1),(11,(20,4)))),(((13,3),((21,6),10)),(((18"
    ",5),15),(8,(0,17))))),(((((31,29),(35,(42,24))),(37,(23,38))),(32,(40,26))),(((3"
    "6,(22,43)),(28,33)),((34,(25,41)),((39,27),30))))),(((((56,(60,50)),(52,(63,44))"
    "),((55,46),((65,48),59))),(((53,(64,49)),(58,47)),((54,(62,45)),(57,(51,61))))),"
    "((((74,73),((86,66),78)),((76,(68,82)),(80,(85,71)))),(((69,75),(79,(87,72))),(("
    "(70,84),77),((67,83),81)))))),((((((97,(105,95)),(103,(107,88))),(((109,92),98),"
    "(100,91))),(((90,99),(102,(93,108))),(((106,94),101),(96,(89,104))))),((((120,(1"
    "31,111)),(123,116)),(((112,129),118),((126,115),125))),(((119,110),((130,117),12"
    "2)),(((114,127),124),((113,128),121))))),(((((138,141),(146,(134,153))),((145,(1"
    "36,150)),((132,148),142))),(((133,140),(147,(152,137))),(((139,151),143),((135,1"
    "49),144)))),((((167,155),((160,174),164)),((163,(158,173)),(169,(170,157)))),((("
    "154,168),(165,(175,159))),(((161,172),166),((156,171),162))))))),(((((((176,184)"
    ",(191,(197,181))),((186,(178,193)),(189,(195,183)))),(((185,182),(190,(177,196))"
    "),(((179,194),188),((180,192),187)))),(((((201,218),206),(203,210)),((208,(199,2"
    "17)),(212,(214,204)))),(((211,(219,202)),(198,209)),((207,(200,215)),(213,(205,2"
    "16)))))),(((((224,234),(228,(223,241))),((231,(226,236)),(233,(239,220)))),(((22"
    "7,229),(235,(240,221))),(((222,237),232),((225,238),230)))),((((255,249),(250,(2"
    "63,244))),((256,(243,261)),(252,(259,246)))),(((242,254),(251,(262,247))),(((248"
    ",260),257),((245,258),253)))))),(((((((271,276),((285,266),275)),((273,(265,283)"
    "),(279,(280,269)))),(((278,264),((270,284),274)),(((268,282),272),((267,281),277"
    ")))),(((((289,302),297),((293,304),301)),(((306,287),299),(294,291))),(((295,290"
    "),(300,(286,307))),((298,(303,292)),((305,288),296))))),(((((315,326),316),(((32"
    "2,311),(318,(329,312))),(320,(309,324)))),((((308,327),323),(317,(325,314))),((("
    "328,313),321),(310,319)))),((((345,(350,334)),(333,338)),((340,(349,331)),(342,("
    "347,336)))),(((339,337),((332,351),344)),((343,(330,348)),((335,346),341)))))),("
    "(((((362,(371,352)),(367,(368,359))),((361,355),((373,357),365))),(((364,358),(3"
    "63,(372,354))),(((369,353),366),(360,(356,370))))),(((((393,375),384),(388,380))"
    ",((386,(395,376)),(383,(379,391)))),(((381,387),((394,374),385)),(((378,392),382"
    "),((377,390),389))))),(((((406,(417,399)),(403,411)),(((412,400),404),(408,(396,"
    "414)))),((((416,397),407),(410,401)),((405,(398,413)),(409,(402,415))))),((((431"
    ",(418,438)),(422,429)),((426,420),((425,435),433))),(((424,432),((421,437),428))"
    ",((430,(419,434)),(427,(436,423))))))))));"
)

RIGHT_NEWICK = (
    "((((((((198,(374,22)),(110,330)),((154,264),(242,(66,396)))),((308,((88,176),(35"
    "2,44))),((418,0),(286,(220,132))))),((((353,45),((287,155),177)),((221,1),((397,"
    "111),309))),(((265,(133,419)),(199,67)),((375,89),((23,331),243))))),(((((90,222"
    "),(288,(420,68))),((332,156),(178,(24,376)))),(((46,398),((266,134),244)),(((310"
    ",2),200),(354,112)))),((((399,25),((289,91),245)),((333,47),((355,157),201))),(("
    "(179,(69,311)),(377,113)),((267,135),((223,3),421)))))),(((((((356,158),224),(70"
    ",268)),((312,114),((400,26),202))),(((4,422),((334,136),180)),((48,246),(290,(92"
    ",378))))),((((137,225),(335,(357,27))),((423,49),((269,93),181))),(((115,401),(2"
    "03,(5,313))),(((291,71),247),(159,379))))),((((((292,50),204),(380,160)),(((248,"
    "6),(424,116)),314)),((((28,336),182),(358,138)),(((72,270),226),(94,402)))),(((("
    "403,(73,205)),(337,117)),((139,293),((381,7),227))),((((29,271),183),(359,95)),("
    "((315,161),249),(425,51))))))),((((((((8,426),(228,(118,272))),((74,360),((316,1"
    "62),184))),(((250,(294,52)),(404,140)),((382,30),((96,338),206)))),((((185,(405,"
    "141)),(53,339)),((119,383),((9,273),229))),(((317,(31,251)),(427,97)),(295,((207"
    ",75),(361,163)))))),(((((318,98),((54,384),230)),(((32,208),(406,142)),296)),((("
    "(10,252),(428,164)),274),((186,76),((362,120),340)))),(((((231,121),(55,363)),27"
    "5),(((407,33),209),(319,143))),(((11,187),(297,(429,99))),((77,385),((341,165),2"
    "53)))))),((((((12,342),(232,(408,166))),(276,((100,210),(386,56)))),(((320,34),("
    "(144,188),430)),(298,((364,122),(254,78))))),((((277,(79,409)),(189,101)),((35,3"
    "21),((387,167),255))),(((211,(343,145)),(431,57)),(((299,123),233),(365,13))))),"
    "((((((36,322),256),(146,388)),((124,432),((278,58),212))),(((234,(344,80)),(410,"
    "102)),((300,14),(366,(190,168))))),((((411,169),((15,257),323)),(((279,103),191)"
    ",(59,389))),((((235,37),(433,125)),301),(((81,213),367),(345,147))))))),((((((21"
    "4,(280,104)),(16,390)),((170,324),(236,(434,82)))),(((38,302),((368,126),258)),("
    "(148,346),((412,60),192)))),(((((259,105),(413,61)),325),((171,369),((281,17),19"
    "3))),(((39,391),((303,127),215)),((83,347),(237,(435,149)))))),((((((238,(326,17"
    "2)),(392,62)),((414,40),((304,128),194))),((((370,150),260),(282,84)),((216,(106"
    ",348)),(436,18)))),((((393,41),(239,(305,151))),((327,85),((415,107),195))),(((6"
    "3,371),((349,129),261)),(((283,19),217),(437,173))))),((((((86,416),262),(328,10"
    "8)),((152,372),(218,(306,20)))),(((196,(42,284)),(438,174)),((240,(350,130)),(39"
    "4,64)))),(((((395,175),241),(329,43)),((65,307),(219,(109,373)))),(((21,417),(26"
    "3,131)),((351,87),(197,(285,153))))))))));"
)

EXPECTED_N = 439
EXPECTED_R = 20
EXPECTED_C = 22
EXPECTED_CRT = 47402
EXPECTED_MAX_G = 1337
EXPECTED_TOP_TIES = 9480
EXPECTED_TOTAL_MIN_LAYOUT_PAIRS = 6028425645917774424981147049507365867838971202271317460714195682206636375539712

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

    # Precompute +2*val (flip -1 -> +1) and -2*val (flip +1 -> -1) delta tuples per Gray bit,
    # separating the dominant |delta| == 2 cherry/unit updates from general deltas.
    def _split_deltas(entries, factor):
        pos2, neg2, other = [], [], []
        for q, val in entries:
            d = factor * val
            if d == 2:
                pos2.append(q)
            elif d == -2:
                neg2.append(q)
            else:
                other.append((q, d))
        return (tuple(pos2), tuple(neg2), tuple(other))

    delta_to_neg = [_split_deltas(mat_cols[u], -2) for u in order]
    delta_to_pos = [_split_deltas(mat_cols[u], 2) for u in order]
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
    _abs = abs

    for t in range(1, n_states):
        lsb = t & -t
        b = lsb.bit_length() - 1
        g_mask ^= lsb
        orig_m ^= orig_bit_mask[b]
        proj ^= act_bit_mask[b]
        pos2, neg2, other = delta_to_neg[b] if (g_mask & lsb) else delta_to_pos[b]
        for q in pos2:
            old = s[q]
            s[q] = old + 2
            if old > 0:
                total_l1 += 2
            elif old < -2:
                total_l1 -= 2
            elif old == 0:
                total_l1 += 2
                z_cnt -= 1
            elif old == -2:
                total_l1 -= 2
                z_cnt += 1
        for q in neg2:
            old = s[q]
            s[q] = old - 2
            if old < 0:
                total_l1 += 2
            elif old > 2:
                total_l1 -= 2
            elif old == 0:
                total_l1 += 2
                z_cnt -= 1
            elif old == 2:
                total_l1 -= 2
                z_cnt += 1
        for q, d in other:
            old = s[q]
            new = old + d
            s[q] = new
            if old == 0:
                z_cnt -= 1
                total_l1 += _abs(new)
            elif new == 0:
                z_cnt += 1
                total_l1 -= _abs(old)
            else:
                total_l1 += _abs(new) - _abs(old)
        states_seen += 1
        mv = max_v[proj]
        if total_l1 >= mv:
            if total_l1 > mv:
                max_v[proj] = total_l1
                cnt_v[proj] = 1
                mult_v[proj] = 1 << z_cnt
                rep_m[proj] = orig_m
            else:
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
    """Verify exactness on two independent small controls before running the n=439 proof."""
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
        "matching": "identity (0..438)",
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
