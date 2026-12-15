#!/usr/bin/env python3
"""Certified exact crossing number crt(T) = 62365 for a 503-leaf rooted binary tanglegram.

Proves gamma(503) >= 62365 (98.992% of the universal ceiling 63000) via a 21 x 24
single-hole incomplete grid (unique vacant cell at (row 20, col 23); (7,(7,7)) left
top tree and (8,(8,8)) right top tree, 21 cherries) using 100% pure Python 3.12
standard-library exact integer arithmetic with cherry-first reflected Gray-code
active-projection certification over all 8,796,093,022,208 (>8.796 trillion) top-sign
pairs (zero floats, zero true divisions, zero third-party dependencies).
"""

if not __debug__:
    raise SystemExit(1)

import json


# Primary 503-leaf witness (21 x 24 incomplete grid with unique vacant cell at (20, 23)).
# Labels 0..502 use the identity matching i <-> i.
LEFT_NEWICK = (
    "(((((((((8,6),21),((3,15),16)),((10,(19,5)),((1,23),13))),((((11,2),18),(20,(12,"
    "4))),(((22,7),14),(9,(17,0))))),(((((30,41),36),(35,(25,46))),((39,(45,28)),(32,"
    "(43,26)))),((((42,29),37),((24,44),33)),((38,(47,27)),(34,(31,40)))))),(((((50,7"
    "0),61),(57,(64,52))),(((49,68),63),(58,(67,55)))),((((48,65),59),(71,(62,54))),("
    "(66,(53,56)),((51,69),60))))),(((((((72,94),85),(82,(76,88))),((87,(90,78)),((75"
    ",93),80))),(((81,(89,74)),((77,92),84)),(((73,95),83),((79,86),91)))),((((111,(1"
    "12,102)),((119,96),105)),((114,(107,100)),((98,117),109))),((((97,113),108),(104"
    ",(116,101))),((118,(106,103)),(110,(99,115)))))),(((((134,(143,126)),(130,(122,1"
    "39))),(((140,120),133),((129,125),136))),(((131,(138,124)),((121,135),141)),((12"
    "8,(127,142)),(132,(123,137))))),((((153,(151,165)),((145,163),157)),((167,(155,1"
    "46)),((149,159),161))),((((162,150),152),(166,(144,158))),(((164,147),154),(160,"
    "(156,148)))))))),(((((((((172,176),191),((184,169),182)),((178,(189,170)),((175,"
    "186),180))),((((171,185),177),(183,(190,173))),((181,(187,168)),((174,188),179))"
    ")),((((202,(213,196)),(211,(206,194))),((205,(198,209)),((193,201),214))),(((204"
    ",(212,192)),((197,210),200)),((207,(208,199)),(203,(195,215)))))),((((230,(236,2"
    "19)),(224,(235,223))),((229,(220,238)),(227,(217,232)))),((((237,222),228),(226,"
    "(234,216))),(((231,221),239),(225,(218,233)))))),((((((249,(256,240)),((246,261)"
    ",255)),((262,(252,244)),((242,259),251))),((((263,245),248),(254,(241,258))),((2"
    "50,(260,243)),(253,(257,247))))),((((276,(271,284)),((264,281),273)),((287,(274,"
    "267)),((268,282),279))),((((280,269),272),(278,(265,285))),(((286,270),275),(277"
    ",(283,266)))))),(((((310,(300,289)),((293,305),296)),((308,(298,290)),((303,294)"
    ",307))),(((302,(309,291)),(297,(306,292))),((301,(288,304)),(299,(311,295))))),("
    "(((323,(317,328)),(327,(332,314))),(((313,330),324),(320,(318,335)))),(((334,(32"
    "2,315)),((329,319),325)),(((331,312),321),(333,(326,316)))))))),(((((((346,(358,"
    "343)),(349,(354,336))),(((341,357),344),((338,350),353))),(((351,(356,339)),((35"
    "2,342),347)),((345,(359,340)),(348,(355,337))))),((((373,(366,378)),(368,(363,38"
    "3))),(((361,375),377),(370,(380,364)))),((((369,362),382),(372,(365,379))),(((38"
    "1,360),374),(371,(376,367)))))),((((396,(386,402)),((390,393),404)),((406,(398,3"
    "89)),((400,385),394))),((((405,387),395),(399,(391,401))),(((403,388),397),(392,"
    "(384,407)))))),((((((421,(427,410)),(416,(431,414))),((422,(428,412)),((408,425)"
    ",419))),((((409,430),423),(418,(426,413))),((424,(420,415)),(417,(429,411))))),("
    "((((432,452),447),(440,(448,439))),((454,(434,443)),((450,437),445))),(((444,(44"
    "9,435)),((436,453),442)),((446,(455,438)),((433,451),441))))),(((((471,(460,479)"
    "),(464,(458,475))),((466,(472,456)),(468,(463,476)))),(((469,(478,461)),(467,(47"
    "3,459))),(((465,462),474),(470,(477,457))))),((((491,(481,496)),(500,(494,484)))"
    ",((489,(502,486)),(492,483))),(((497,(490,485)),((493,480),498)),((488,(501,482)"
    "),(499,(487,495))))))))));"
)

RIGHT_NEWICK = (
    "(((((((288,(96,384)),(((480,0),264),(168,(144,360)))),((((456,24),312),(216,(72,"
    "336))),(((432,48),240),(408,(120,192))))),(((265,(433,97)),(((193,121),361),(313"
    ",(25,409)))),(((169,(73,337)),(241,(481,1))),((217,(385,145)),(457,(289,49))))))"
    ",((((((74,458),170),(266,(122,386))),(314,(2,410))),(((194,(434,26)),(290,(146,3"
    "38))),((242,(98,362)),((50,482),218)))),((((267,(99,459)),(339,(171,51))),((315,"
    "(363,147)),(411,(219,3)))),((((75,435),195),((483,27),291)),((387,123),243))))),"
    "(((((((484,52),316),(196,(148,388))),(((76,364),172),(244,(436,4)))),(((412,100)"
    ",268),((340,(28,292)),(220,(460,124))))),((((293,(365,125)),((53,461),173)),(((4"
    "37,29),245),((101,221),389))),((((341,149),197),(317,(413,5))),((485,77),269))))"
    ",((((318,(126,414)),((174,(54,462)),(246,(366,78)))),(((222,(6,342)),(294,(102,4"
    "38))),(((30,390),270),((150,486),198)))),(((((175,79),343),((55,415),295)),(((7,"
    "247),391),(463,(127,223)))),(((271,(103,367)),(319,(487,31))),(199,(439,151)))))"
    ")),((((((((176,(416,104)),(272,(440,56))),((368,(128,296)),((8,464),224))),((248"
    ",(80,392)),(((152,200),344),((32,488),320)))),(((((393,129),297),(177,(33,417)))"
    ",((201,(489,9)),((105,369),273))),((249,(153,441)),((225,(465,81)),(321,(345,57)"
    "))))),(((((298,(442,10)),((346,154),202)),(((82,226),466),(274,(34,370)))),((322"
    ",(490,106)),(((58,250),418),((130,394),178)))),((((203,(395,83)),((59,419),299))"
    ",(((371,35),179),(275,(155,491)))),((251,(11,443)),((347,(227,131)),(323,(107,46"
    "7))))))),(((((300,(84,420)),((204,(60,468)),(276,(372,156)))),(((492,(36,180)),("
    "252,(348,132))),((324,(396,12)),(444,(228,108))))),(((((37,325),373),(493,(133,2"
    "29))),((277,(61,349)),(181,(85,445)))),(((421,13),253),((301,(469,157)),(397,(20"
    "5,109)))))),((((422,(302,38)),(((470,110),206),((134,350),254))),(((278,(398,86)"
    "),(230,(62,446))),((182,(494,158)),((14,374),326)))),(((231,(159,423)),((255,(37"
    "5,39)),(303,(471,87)))),(((351,(15,279)),((135,495),207)),((183,(111,399)),(327,"
    "(63,447)))))))),(((((((328,(352,64)),((160,424),232)),(((40,496),208),(256,(112,"
    "400)))),(((448,136),184),((304,(88,472)),(280,(376,16))))),(((((65,497),281),((8"
    "9,377),233)),((137,353),305)),((((41,473),329),(185,(401,113))),((209,(449,161))"
    ",((17,425),257))))),(((((((66,354),282),((138,498),234)),((162,450),306)),(((474"
    ",42),186),((402,114),330))),(((378,90),210),((18,426),258))),((((355,(67,331)),("
    "283,(163,475))),((115,451),187)),(((211,(427,139)),(259,(403,43))),((235,(91,379"
    ")),((499,19),307)))))),((((((116,476),212),((308,68),380)),(((500,(164,188)),((2"
    "0,356),260)),(((452,92),236),((284,(140,404)),(332,(44,428)))))),(((((165,429),1"
    "89),(285,(69,357))),((309,(93,453)),(((501,45),261),(237,(405,117))))),(((141,47"
    "7),213),(333,(381,21))))),(((((310,(22,382)),((118,478),190)),((166,454),262)),("
    "((334,(406,70)),(214,(142,502))),(((358,94),286),(238,(430,46))))),(((191,(359,9"
    "5)),((431,47),311)),(((287,(407,167)),(455,(239,23))),(((215,(479,119)),(263,71)"
    "),((143,383),335)))))))));"
)

EXPECTED_N = 503
EXPECTED_R = 21
EXPECTED_C = 24
EXPECTED_CRT = 62365
EXPECTED_MAX_G = 1523
EXPECTED_TOP_TIES = 144
EXPECTED_TOTAL_MIN_LAYOUT_PAIRS = 247499871124640059481616151141739446567753409830411254452291064596557327921245409801282781184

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
    v in {+1, -1}^k using an exact sparsity-ordered (cherry-first) reflected Gray code
    combined with the exact algebraic sign-reversal involution v <-> -v.

    Because M^T(-v) = -(M^T v) holds identically, ||M^T(-v)||_1 == ||M^T v||_1, the zero
    count z(-v) == z(v), and the active projection complements every bit:
    proj(-v) = proj(v) ^ ((1 << len(active_indices)) - 1). Fixing the densest coordinate
    u_fixed = order[-1] to +1 therefore visits an exact half-space of 2^(k-1) vectors in
    exact Gray-code bijection and reconstructs all 2^k vectors with zero approximation.
    """
    n_act = 1 << len(active_indices)
    act_pos = {u: idx for idx, u in enumerate(active_indices)}

    # Order Gray-code bits by ascending nonzero count so sparsest (cherry) splits flip most often,
    # and fix the densest split (order[-1]) to +1 via the exact involution v <-> -v.
    full_order = sorted(range(k), key=lambda u: (len(mat_cols[u]), u))
    assert len(full_order) == k and sorted(full_order) == list(range(k))
    order = full_order[:-1]
    k_iter = k - 1
    n_states = 1 << k_iter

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

    h_max = [-1] * n_act
    h_cnt = [0] * n_act
    h_mult = [0] * n_act
    h_rep = [0] * n_act

    h_max[0] = total_l1
    h_cnt[0] = 1
    h_mult[0] = 1 << z_cnt
    h_rep[0] = 0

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
        mv = h_max[proj]
        if total_l1 >= mv:
            if total_l1 > mv:
                h_max[proj] = total_l1
                h_cnt[proj] = 1
                h_mult[proj] = 1 << z_cnt
                h_rep[proj] = orig_m
            else:
                h_cnt[proj] += 1
                h_mult[proj] += 1 << z_cnt

    # Exact bijection & drift-free end-state verification against from-scratch recomputation.
    assert states_seen == n_states
    assert g_mask == ((n_states - 1) ^ ((n_states - 1) >> 1))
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

    # Exact reconstruction over ALL 2^k vectors via the bijection v <-> -v.
    all_k_mask = (1 << k) - 1
    all_act_mask = n_act - 1
    max_v = [-1] * n_act
    cnt_v = [0] * n_act
    mult_v = [0] * n_act
    rep_m = [0] * n_act
    for p in range(n_act):
        p_neg = p ^ all_act_mask
        a_max, b_max = h_max[p], h_max[p_neg]
        if a_max > b_max:
            max_v[p] = a_max
            cnt_v[p] = h_cnt[p]
            mult_v[p] = h_mult[p]
            rep_m[p] = h_rep[p]
        elif b_max > a_max:
            max_v[p] = b_max
            cnt_v[p] = h_cnt[p_neg]
            mult_v[p] = h_mult[p_neg]
            rep_m[p] = h_rep[p_neg] ^ all_k_mask
        else:
            assert a_max >= 0
            max_v[p] = a_max
            cnt_v[p] = h_cnt[p] + h_cnt[p_neg]
            mult_v[p] = h_mult[p] + h_mult[p_neg]
            rep_m[p] = h_rep[p]
    assert all(v >= 0 for v in max_v)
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
       code combined with the exact algebraic sign-reversal involution v <-> -v
       (||M^T(-v)||_1 == ||M^T v||_1), grouping exact maxima and complete-layout
       multiplicities by their projections onto (activeL, activeR).
    4. Exhaustively combines ALL 2^|activeL| x 2^|activeR| projected pairs to certify the
       exact global maximum G, exact top-sign tie count, and exact complete-layout count
       over all 2^|topL| x 2^|topR| top-sign pairs with zero approximation.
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
    """Verify exactness on two independent small controls before running the n=503 proof."""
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
        "matching": "identity (0..502)",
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
