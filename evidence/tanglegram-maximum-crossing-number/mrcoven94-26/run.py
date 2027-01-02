#!/usr/bin/env python3
"""Certified exact crossing number crt(T) = 80470 for a 571-leaf rooted binary tanglegram.

Proves gamma(571) >= 80470 (99.072% of the universal ceiling 81224 -- breaking the 99.000%
universal ceiling barrier!) via a 22 x 26 single-hole incomplete grid (unique vacant cell
at (row 21, col 25); all-cherry (8,(6,8)) left top tree and all-cherry (8,(8,(4,6))) right
top tree, 24 cherries) using 100% pure Python 3.12 standard-library exact integer arithmetic
with exact Cherry-Bridge factorization (|Q_br| = 1 on both B and C) certifying all
70,368,744,177,664 (>70.36 trillion) top-sign pairs across all 2^1140 ordered layout pairs
(zero floats, zero true divisions, zero approximation, zero third-party dependencies).
"""

if not __debug__:
    raise SystemExit(1)

import json


# Primary 571-leaf witness (22 x 26 incomplete grid with unique vacant cell at (21, 25)).
# Labels 0..570 use the identity matching i <-> i.
LEFT_NEWICK = (
    "((((((((19,(13,(22,0))),((4,20),10)),((15,(25,3)),(17,(9,7)))),(((8,(1,18)),(14,"
    "(6,24))),((16,(12,(2,21))),((5,23),11)))),(((((31,45),35),((51,29),38)),(((40,(3"
    "3,46)),42),((49,27),37))),(((41,(43,30)),(34,(28,50))),(((26,48),39),(44,(36,(32"
    ",47))))))),(((((65,(69,59)),(61,(52,77))),((67,(54,75)),((73,(57,62)),71))),(((("
    "53,76),60),((70,56),64)),(((74,58),63),(68,(66,(55,72)))))),((((((99,81),90),97)"
    ",((84,101),86)),((93,(83,95)),(89,(78,103)))),(((87,(98,79)),(92,(102,82))),((91"
    ",(85,100)),(96,(88,(94,80)))))))),((((((115,(128,108)),((106,123),116)),((119,(1"
    "26,105)),(121,(112,(111,124))))),((((122,104),117),(114,(110,129))),(((127,109),"
    "118),(120,(113,(107,125)))))),(((((150,136),145),((132,153),138)),(((154,130),14"
    "3),(146,(141,(149,134))))),((((155,133),139),(144,(148,137))),((142,(152,135)),("
    "147,(140,(151,131))))))),(((((((158,179),167),172),((161,176),171)),(((163,180),"
    "165),(169,(174,156)))),(((((162,177),168),173),((157,178),166)),((164,(175,159))"
    ",(170,(181,160))))),((((193,(184,198)),((189,195),207)),((201,(196,(204,187))),("
    "190,(182,203)))),(((197,(206,185)),(192,(200,188))),(((191,(202,186)),199),(194,"
    "(205,183)))))))),(((((((216,(230,213)),((223,(210,226)),225)),((221,(233,214)),("
    "219,(228,209)))),((((211,232),217),((212,224),222)),(((218,(231,215)),227),((229"
    ",208),220)))),(((((258,237),246),((252,239),244)),(((235,257),243),(250,(255,(24"
    "9,240))))),((((259,241),245),(247,(251,236))),((((238,254),248),253),((234,256),"
    "242))))),((((((271,(264,278)),(275,(285,261))),(((268,(283,262)),277),(272,(267,"
    "280)))),(((270,(265,284)),(273,(263,276))),((279,(269,(282,260))),(274,(281,266)"
    ")))),(((((290,311),295),((289,303),299)),((304,((306,286),300)),(309,(292,297)))"
    "),((((288,308),294),(302,(298,(291,307)))),((301,(293,310)),(296,(305,287)))))),"
    "(((((326,(313,336)),((331,318),321)),(((316,333),322),(329,(325,(335,314))))),(("
    "(327,(334,312)),(330,(323,(332,317)))),(((328,319),324),((337,315),320)))),((((("
    "338,357),350),((342,362),349)),((((344,361),352),355),(347,(358,340)))),((((363,"
    "345),353),(354,(346,(356,339)))),(((341,359),348),(351,(343,360)))))))),(((((((3"
    "76,(386,364)),(381,((384,370),373))),((378,(383,367)),((388,369),375))),(((372,("
    "371,380)),((379,365),389)),((374,(387,366)),(382,(377,(368,385)))))),((((402,(40"
    "6,391)),((415,396),401)),((409,((395,413),399)),(405,(410,392)))),((((414,393),4"
    "04),(400,(397,408))),((403,(412,394)),(407,(411,(398,390))))))),((((((422,432),4"
    "24),(431,(416,440))),((429,(421,439)),(435,(427,(437,419))))),(((434,((438,423),"
    "425)),((418,436),428)),(((441,417),426),(433,(430,420))))),((((461,(455,(443,462"
    "))),(451,(447,464))),(((444,467),456),(452,(448,458)))),(((459,(450,(463,449))),"
    "((454,445),465)),(((466,446),457),((442,460),453)))))),((((((481,(469,492)),(476"
    ",(485,473))),((486,(478,(488,471))),((491,474),483))),((((472,480),493),(477,(48"
    "4,468))),((487,((475,489),482)),(490,(479,470))))),((((518,(507,499)),(505,(511,"
    "495))),((502,(497,515)),(513,(508,(517,501))))),((((500,519),503),((510,494),506"
    ")),(((509,(496,514)),512),((516,498),504))))),(((((534,(537,521)),(529,(544,524)"
    ")),((538,((540,523),531)),(533,(543,527)))),(((528,(520,542)),(((541,525),535),5"
    "36)),((530,(539,522)),(545,(526,532))))),((((554,(566,551)),((548,569),558)),((5"
    "56,(570,552)),(564,(560,(546,563))))),((((547,567),557),(561,(562,550))),((559,("
    "565,553)),(555,(549,568))))))))));"
)

RIGHT_NEWICK = (
    "((((((((0,442),((104,312),546)),((260,(390,52)),(494,(182,208)))),(((156,520),(2"
    "34,(416,78))),(((26,364),286),((338,130),468)))),((((365,157),(339,(547,53))),(("
    "287,(469,105)),(443,(209,27)))),(((235,(417,79)),(521,131)),((261,(495,1)),(313,"
    "(391,183)))))),(((((28,522),((366,106),262)),((340,(444,158)),(236,(470,80)))),("
    "((418,184),(314,(548,2))),((392,(132,210)),(288,(496,54))))),(((((55,549),419),("
    "133,341)),(((497,3),237),(289,(393,159)))),(((367,(185,315)),(29,523)),(((81,445"
    "),263),(211,(471,107))))))),(((((((550,160),264),(394,(238,56))),((134,420),((30"
    ",498),316))),((((472,4),342),(186,368)),((212,(446,108)),(524,(290,82))))),((((("
    "187,343),525),(57,369)),(((499,109),265),(421,(5,213)))),((((317,83),551),(291,("
    "447,161))),((239,(31,395)),(135,473))))),(((((344,(110,396)),((6,474),240)),((58"
    ",526),((188,266),448))),((((318,84),552),(162,422)),((292,(500,32)),(370,(136,21"
    "4))))),(((449,((33,553),(189,267))),(((111,241),501),(371,(59,319)))),(((215,(16"
    "3,397)),(345,(7,527))),((85,475),(423,(293,137)))))))),(((((((((112,346),476),(3"
    "98,(8,268))),((190,424),((554,60),216))),(((320,(86,528)),((138,450),242)),(372,"
    "((164,502),(34,294))))),((((113,399),(555,(243,9))),((503,(191,295)),(321,(451,8"
    "7)))),(((217,(61,373)),((165,477),269)),((347,(139,425)),(529,35))))),(((((556,("
    "296,140)),(426,62)),((374,(10,322)),(218,(192,478)))),(((270,(400,36)),((114,530"
    "),244)),((504,166),((88,348),452)))),(((((11,219),(193,557)),427),(((89,323),479"
    "),(271,(375,115)))),((((297,167),(505,37)),453),((245,(401,63)),((531,141),349))"
    ")))),((((((480,(168,298)),(454,(246,64))),(((558,12),350),(376,142))),(((272,(38"
    ",428)),((506,194),220)),((90,402),((116,324),532)))),((((481,(273,143)),(91,403)"
    "),(((559,39),221),(325,(455,195)))),(((507,(247,13)),(377,169)),(((65,533),299),"
    "(429,(117,351)))))),(((((508,(352,196)),(248,(40,456))),((66,378),((560,118),274"
    "))),(((14,326),482),(((222,144),430),((300,(534,170)),(404,92))))),((((67,509),("
    "(405,145),223)),((535,(275,171)),(327,(431,15)))),(((93,483),(353,(457,119))),(("
    "561,(301,197)),((41,379),249))))))),(((((((68,406),(562,(276,146))),(((172,224),"
    "510),(458,(354,42)))),(((94,380),((484,198),302)),((328,(536,16)),((432,120),250"
    ")))),((((459,(173,537)),(17,277)),((511,(225,95)),((147,381),355))),((((563,43),"
    "303),(407,121)),((251,(485,199)),((69,329),433))))),((((((174,382),356),((564,18"
    "),278)),(((486,70),(252,148)),434)),(((512,122),((408,44),330)),((226,(200,460))"
    ",(538,(96,304))))),(((((409,71),305),(565,(357,149))),(((513,201),(45,227)),461)"
    "),(((435,(539,19)),(253,175)),((279,(123,383)),(331,(487,97))))))),((((((358,(41"
    "0,176)),((98,488),228)),(((124,436),280),(46,566))),(((150,462),(332,(72,540))),"
    "((514,(202,306)),(254,(384,20))))),((((73,567),(411,(125,255))),((333,(177,463))"
    ",(489,(21,307)))),((((99,541),229),((203,437),359)),(((151,281),515),(385,47))))"
    "),((((((568,204),(230,(48,386))),((516,(126,308)),(360,(74,438)))),(((490,178),("
    "(100,412),334)),(((152,282),464),(256,(22,542))))),((((439,49),(335,(517,179))),"
    "((413,(283,127)),(257,(75,543)))),((((23,361),387),(231,(153,569))),(((205,491),"
    "465),(309,101))))),((((((258,50),(128,544)),440),((284,(492,180)),((388,76),336)"
    ")),(((102,232),(414,(206,518))),((362,(466,154)),((570,24),310)))),((((415,(103,"
    "545)),(207,259)),((285,(441,25)),((155,363),493))),(((467,(311,77)),((233,51),(1"
    "29,519))),(389,(337,181))))))))));"
)

EXPECTED_N = 571
EXPECTED_R = 22
EXPECTED_C = 26
EXPECTED_CRT = 80470
EXPECTED_MAX_G = 1795
EXPECTED_TOP_TIES = 167600
EXPECTED_TOTAL_MIN_LAYOUT_PAIRS = 27889559782846085514180522689683607717131906864670828964109068898171378276626871658373283738011303936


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


def _direct_bucket_l1(mat_full, k: int, n_out: int, active_indices):
    """Direct exhaustive enumeration over ALL 2^k sign vectors (used for small self-tests)."""
    n_act = 1 << len(active_indices)
    max_v = [-1] * n_act
    cnt_v = [0] * n_act
    mult_v = [0] * n_act
    rep_m = [0] * n_act
    for m in range(1 << k):
        sgn = [-1 if ((m >> u) & 1) else 1 for u in range(k)]
        l1 = 0
        zc = 0
        for q in range(n_out):
            s = 0
            for u in range(k):
                s += sgn[u] * mat_full[u][q]
            if s == 0:
                zc += 1
            elif s > 0:
                l1 += s
            else:
                l1 -= s
        p = 0
        for bi, u in enumerate(active_indices):
            if (m >> u) & 1:
                p |= 1 << bi
        if l1 > max_v[p]:
            max_v[p] = l1
            cnt_v[p] = 1
            mult_v[p] = 1 << zc
            rep_m[p] = m
        elif l1 == max_v[p]:
            cnt_v[p] += 1
            mult_v[p] += 1 << zc
    return max_v, cnt_v, mult_v, rep_m


def _bridge_bucket_l1(mat_full, k: int, n_out: int, active_indices, K1, K2):
    """Exact Cherry-Bridge factorization over ALL 2^k sign vectors v in {+1, -1}^k.

    Partitions coordinate indices 0..k-1 into disjoint subsets (K1, K2) and partitions
    output rows 0..n_out-1 into (Q1, Q2, Q_br, Q_empty), explicitly asserting that EVERY
    cross-block entry mat_full[u][q] equals 0 for all (u in K2, q in Q1) and all
    (u in K1, q in Q2). Then for every v = (v1, v2):

        ||M^T v||_1 = ||M_{Q1,K1}^T v1||_1 + ||M_{Q2,K2}^T v2||_1
                      + sum_{q in Q_br} |b1(v1)_q + b2(v2)_q|.

    Exhaustively enumerates ALL 2^|K1| vectors v1 and ALL 2^|K2| vectors v2 via exact
    reflected Gray code (with end-state bijection and from-scratch recomputation checks),
    buckets by (active_proj, bridge_vector), and combines all bucket pairs with zero
    approximation and zero symmetry shortcuts.
    """
    assert sorted(K1 + K2) == list(range(k)) and len(set(K1) & set(K2)) == 0
    if not K1 or not K2:
        max_v, cnt_v, mult_v, rep_m = _direct_bucket_l1(mat_full, k, n_out, active_indices)
        return max_v, cnt_v, mult_v, rep_m, {
            "k1": len(K1), "k2": len(K2), "q1": n_out, "q2": 0, "q_br": 0,
            "cross_zeros_verified": 0, "keys_1": 0, "keys_2": 0,
        }

    act_pos = {u: idx for idx, u in enumerate(active_indices)}
    n_act = 1 << len(active_indices)

    Q1, Q2, Qbr = [], [], []
    z_empty = 0
    for q in range(n_out):
        has1 = any(mat_full[u][q] != 0 for u in K1)
        has2 = any(mat_full[u][q] != 0 for u in K2)
        if has1 and not has2:
            Q1.append(q)
        elif has2 and not has1:
            Q2.append(q)
        elif has1 and has2:
            Qbr.append(q)
        else:
            z_empty += 1

    # Explicitly assert EVERY cross-block zero entry on (K2 x Q1) and (K1 x Q2).
    cross_zeros = 0
    for u in K2:
        row_u = mat_full[u]
        for q in Q1:
            assert row_u[q] == 0, "Non-zero entry violates Cherry-Bridge decomposition (K2 x Q1)"
            cross_zeros += 1
    for u in K1:
        row_u = mat_full[u]
        for q in Q2:
            assert row_u[q] == 0, "Non-zero entry violates Cherry-Bridge decomposition (K1 x Q2)"
            cross_zeros += 1
    assert cross_zeros == len(K2) * len(Q1) + len(K1) * len(Q2)

    n_br = len(Qbr)

    def _enum_half(Ks, Q_only):
        m = len(Ks)
        n_states = 1 << m
        cols_only = [[(i, mat_full[u][q]) for i, q in enumerate(Q_only) if mat_full[u][q] != 0] for u in Ks]
        cols_br = [[(i, mat_full[u][q]) for i, q in enumerate(Qbr) if mat_full[u][q] != 0] for u in Ks]
        # Order local Gray bits by ascending nonzero count on Q_only.
        order = sorted(range(m), key=lambda bi: (len(cols_only[bi]), bi))
        co = [cols_only[bi] for bi in order]
        cb = [cols_br[bi] for bi in order]
        orig_bit = [1 << Ks[bi] for bi in order]
        act_bit = [(1 << act_pos[Ks[bi]]) if Ks[bi] in act_pos else 0 for bi in order]

        d_neg = [[(i, -2 * v) for i, v in c] for c in co]
        d_pos = [[(i, 2 * v) for i, v in c] for c in co]
        b_neg = [[(i, -2 * v) for i, v in c] for c in cb]
        b_pos = [[(i, 2 * v) for i, v in c] for c in cb]

        s = [0] * len(Q_only)
        sb = [0] * n_br
        for bi in range(m):
            for i, v in co[bi]:
                s[i] += v
            for i, v in cb[bi]:
                sb[i] += v
        l1 = 0
        zc = 0
        for v in s:
            if v == 0:
                zc += 1
            elif v > 0:
                l1 += v
            else:
                l1 -= v

        buckets = {(0, tuple(sb)): [l1, 1, 1 << zc, 0]}
        gm = 0
        om = 0
        proj = 0
        seen = 1
        for t in range(1, n_states):
            lsb = t & -t
            b = lsb.bit_length() - 1
            gm ^= lsb
            om ^= orig_bit[b]
            proj ^= act_bit[b]
            neg = bool(gm & lsb)
            for i, d in (d_neg[b] if neg else d_pos[b]):
                old = s[i]
                new = old + d
                s[i] = new
                if old == 0:
                    zc -= 1
                    l1 += new if new > 0 else -new
                elif new == 0:
                    zc += 1
                    l1 -= old if old > 0 else -old
                else:
                    l1 += (new if new > 0 else -new) - (old if old > 0 else -old)
            for i, d in (b_neg[b] if neg else b_pos[b]):
                sb[i] += d
            seen += 1
            key = (proj, tuple(sb))
            ent = buckets.get(key)
            if ent is None:
                buckets[key] = [l1, 1, 1 << zc, om]
            elif l1 > ent[0]:
                ent[0] = l1
                ent[1] = 1
                ent[2] = 1 << zc
                ent[3] = om
            elif l1 == ent[0]:
                ent[1] += 1
                ent[2] += 1 << zc

        # Exact bijection & from-scratch end-state verification.
        assert seen == n_states
        assert gm == ((n_states - 1) ^ ((n_states - 1) >> 1))
        s_chk = [0] * len(Q_only)
        sb_chk = [0] * n_br
        for u in Ks:
            sgn = -1 if ((om >> u) & 1) else 1
            row_u = mat_full[u]
            for i, q in enumerate(Q_only):
                s_chk[i] += sgn * row_u[q]
            for i, q in enumerate(Qbr):
                sb_chk[i] += sgn * row_u[q]
        assert s == s_chk and sb == sb_chk, "Cherry-Bridge Gray-code end-state mismatch"
        assert l1 == sum(v if v >= 0 else -v for v in s_chk)
        assert zc == sum(1 for v in s_chk if v == 0)
        p_chk = 0
        for u in Ks:
            if u in act_pos and ((om >> u) & 1):
                p_chk |= 1 << act_pos[u]
        assert proj == p_chk
        return buckets

    b1 = _enum_half(K1, Q1)
    b2 = _enum_half(K2, Q2)

    max_v = [-1] * n_act
    cnt_v = [0] * n_act
    mult_v = [0] * n_act
    rep_m = [0] * n_act
    z_shift = 1 << z_empty
    b2_items = list(b2.items())

    for (p1, br1), (m1, c1, mu1, rm1) in b1.items():
        for (p2, br2), (m2, c2, mu2, rm2) in b2_items:
            p = p1 | p2
            br_l1 = 0
            br_z = 0
            for i in range(n_br):
                sv = br1[i] + br2[i]
                if sv == 0:
                    br_z += 1
                elif sv > 0:
                    br_l1 += sv
                else:
                    br_l1 -= sv
            tot = m1 + m2 + br_l1
            mv = max_v[p]
            if tot >= mv:
                cmult = mu1 * mu2 * (z_shift << br_z)
                if tot > mv:
                    max_v[p] = tot
                    cnt_v[p] = c1 * c2
                    mult_v[p] = cmult
                    rep_m[p] = rm1 | rm2
                else:
                    cnt_v[p] += c1 * c2
                    mult_v[p] += cmult

    assert all(v >= 0 for v in max_v)
    info = {
        "k1": len(K1), "k2": len(K2), "q1": len(Q1), "q2": len(Q2), "q_br": n_br,
        "cross_zeros_verified": cross_zeros, "keys_1": len(b1), "keys_2": len(b2),
    }
    return max_v, cnt_v, mult_v, rep_m, info


def exact_crt_block_zero(splits_L, splits_R, H, row_masks, col_masks, n: int):
    """Exact crossing number over ALL 2^(2n-2) layout pairs via verified block-zero,
    exact active-projection, and exact Cherry-Bridge decomposition.

    1. Partitions splits into (topL, graftL) and (topR, graftR) and explicitly asserts
       H[i][j] == 0 for ALL (i, j) in graftL x graftR.
    2. Explicitly identifies active rows/columns of top-top block A = H[topL, topR] and
       asserts every entry outside activeL x activeR equals 0.
    3. Identifies cherry vs non-cherry splits of topL (on B) and topR (on C) purely from
       their grid clade sizes (cherry = union of exactly 2 row/col clades), explicitly
       asserts all cross-block zeros (K2 x Q1 and K1 x Q2), and runs exact Cherry-Bridge
       factorization over ALL 2^|topL| x 2^|topR| top-sign pairs with zero approximation
       and zero symmetry shortcuts.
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
    C_T = [[C[p][v] for p in range(len(graftL))] for v in range(kR)]

    # Identify exact support of A and assert all entries outside activeL x activeR are 0.
    activeL = [u for u in range(kL) if any(A[u][v] != 0 for v in range(kR))]
    activeR = [v for v in range(kR) if any(A[u][v] != 0 for u in range(kL))]
    actL_set = set(activeL)
    actR_set = set(activeR)
    a_zeros = 0
    for u in range(kL):
        for v in range(kR):
            if u not in actL_set or v not in actR_set:
                assert A[u][v] == 0, "Unexpected non-zero entry outside active support of A"
                a_zeros += 1

    # Identify top-tree cherries structurally: splits whose clade equals the union of 2 frontier clades.
    row_set = set(row_masks)
    col_set = set(col_masks)
    K1_L = [u for u, i in enumerate(topL) if splits_L[i][0] in row_set and splits_L[i][1] in row_set]
    K2_L = [u for u in range(kL) if u not in set(K1_L)]
    K1_R = [v for v, j in enumerate(topR) if splits_R[j][0] in col_set and splits_R[j][1] in col_set]
    K2_R = [v for v in range(kR) if v not in set(K1_R)]

    maxB, cntB, multB, repX, infoB = _bridge_bucket_l1(B, kL, len(graftR), activeL, K1_L, K2_L)
    maxC, cntC, multC, repY, infoC = _bridge_bucket_l1(C_T, kR, len(graftL), activeR, K1_R, K2_R)

    A_act = [[A[u][v] for v in activeR] for u in activeL]
    kAL = len(activeL)
    kAR = len(activeR)
    nAL = 1 << kAL
    nAR = 1 << kAR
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
        "top_pairs_checked": (1 << kL) * (1 << kR),
        "active_topL": kAL,
        "active_topR": kAR,
        "a_zeros_verified": a_zeros,
        "top_ties": top_ties,
        "total_min_layout_pairs": total_mult,
        "sL": sL,
        "sR": sR,
        "topL_size": kL,
        "topR_size": kR,
        "graft_zero_entries": len(graftL) * len(graftR),
        "bridge_B": infoB,
        "bridge_C": infoC,
    }


def run_self_tests():
    """Verify exactness on three independent small controls before running the n=571 proof."""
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

    # Self-test 3: 15-leaf 4x4 single-hole Cherry-Bridge control (|Q_br| == 1 on BOTH B and C),
    # cross-checking _bridge_bucket_l1 bit-for-bit against direct non-bridge 2^k enumeration!
    t15L = parse_newick("((((0,2),(1,3)),((4,7),(5,6))),(((8,10),(9,11)),((12,14),13)));")
    t15R = parse_newick("((((0,8),(4,12)),((1,13),(5,9))),(((2,10),(6,14)),((3,11),7)));")
    sp15L, cl15L = verify_tree_and_collect_splits(t15L, 15)
    sp15R, cl15R = verify_tree_and_collect_splits(t15R, 15)
    H15 = build_and_verify_H(sp15L, sp15R, 15)
    rm15, cm15 = find_grid_frontiers(t15L, t15R, 4, 4)
    res15 = exact_crt_block_zero(sp15L, sp15R, H15, rm15, cm15, 15)
    assert res15["bridge_B"]["q_br"] == 1 and res15["bridge_C"]["q_br"] == 1
    # Direct non-bridge enumeration over all 2^3 x 2^3 = 64 top-sign pairs on B and C:
    top15L = [i for i, (a, b) in enumerate(sp15L) if not any(((a | b) & r) == (a | b) for r in rm15)]
    gr15L = [i for i, (a, b) in enumerate(sp15L) if any(((a | b) & r) == (a | b) for r in rm15)]
    top15R = [j for j, (c, d) in enumerate(sp15R) if not any(((c | d) & col) == (c | d) for col in cm15)]
    gr15R = [j for j, (c, d) in enumerate(sp15R) if any(((c | d) & col) == (c | d) for col in cm15)]
    A15 = [[H15[i][j] for j in top15R] for i in top15L]
    B15 = [[H15[i][j] for j in gr15R] for i in top15L]
    C15T = [[H15[i][j] for i in gr15L] for j in top15R]
    act15L = [u for u in range(3) if any(A15[u][v] != 0 for v in range(3))]
    act15R = [v for v in range(3) if any(A15[u][v] != 0 for u in range(3))]
    dB = _direct_bucket_l1(B15, 3, len(gr15R), act15L)
    dC = _direct_bucket_l1(C15T, 3, len(gr15L), act15R)
    bB = _bridge_bucket_l1(B15, 3, len(gr15R), act15L, [0, 1], [2])
    bC = _bridge_bucket_l1(C15T, 3, len(gr15L), act15R, [0, 1], [2])
    assert bB[:3] == dB[:3] and bC[:3] == dC[:3], "Cherry-Bridge vs direct mismatch on n=15 control"
    pi15L = layout_from_signs(t15L, res15["sL"])
    pi15R = layout_from_signs(t15R, res15["sR"])
    verify_valid_layout(pi15L, cl15L, 15)
    verify_valid_layout(pi15R, cl15R, 15)
    assert count_inversions_direct(pi15L, pi15R) == res15["crt"]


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
        "matching": "identity (0..570)",
        "pairs": EXPECTED_N * (EXPECTED_N - 1) // 2,
        "max_signed_agreement": res["max_g"],
        "exact_crt": res["crt"],
        "graft_zero_entries_verified": res["graft_zero_entries"],
        "active_top_block_dims": [res["active_topL"], res["active_topR"]],
        "a_outside_zeros_verified": res["a_zeros_verified"],
        "bridge_B": res["bridge_B"],
        "bridge_C": res["bridge_C"],
        "top_sign_pairs_certified": res["top_pairs_checked"],
        "minimizing_top_sign_pairs": res["top_ties"],
        "minimizing_complete_layout_pairs": res["total_min_layout_pairs"],
        "attaining_pi_L": pi_L,
        "attaining_pi_R": pi_R,
        "direct_recount_crossings": direct_crossings,
        "self_tests": {
            "n6_grid_bruteforce_crt": 3,
            "n8_published_control_crt": 9,
            "n15_cherry_bridge_vs_direct_exact": True,
        },
    }
    print(json.dumps(summary, separators=(",", ":")))
    print(json.dumps({"interval": [str(EXPECTED_CRT), str(EXPECTED_CRT)]}))


if __name__ == "__main__":
    main()
