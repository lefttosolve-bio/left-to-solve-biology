"""Exact pure-integer certificate for A_4^{GC}(16, 6, 8)."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from functools import cache
from math import comb, perm

N, D, W = 16, 6, 8
M = 145920
UPPER = 566859
M_EXCL = 566860
FULL = (1 << N) - 1
LETTERS = "ATCG"

# 190 mutually compatible (gc_coset, t_coset) pairs in RM(2, 4) / RM(1, 4) = F_2^6
# (strictly 2-dominating independent set in the Klein-quadric conflict graph:
#  8 GC cosets carrying full 8-coset Nordstrom-Robinson fibers, 18 carrying 6, 9 carrying 2).
# With no reverse-complement trimming needed, every pair yields 24 * 32 = 768 distinct
# constant-GC words, giving 190 * 768 = 145,920 words of minimum Hamming distance 6.
COSET_PAIRS = (
    (1, 7), (1, 21), (1, 26), (1, 32), (1, 44), (1, 59), (2, 9), (2, 18), (2, 30), (2, 39),
    (2, 40), (2, 53), (3, 2), (3, 14), (3, 20), (3, 25), (3, 37), (3, 43), (3, 55), (3, 56),
    (4, 3), (4, 12), (4, 17), (4, 45), (4, 54), (4, 58), (5, 1), (5, 15), (5, 19), (5, 28),
    (5, 38), (5, 42), (5, 48), (5, 61), (6, 27), (6, 36), (7, 4), (7, 8), (7, 31), (7, 35),
    (7, 49), (7, 62), (8, 4), (8, 11), (8, 22), (8, 42), (8, 49), (8, 61), (9, 17), (9, 46),
    (10, 5), (10, 8), (10, 19), (10, 31), (10, 38), (10, 41), (10, 52), (10, 58), (11, 3), (11, 15),
    (11, 24), (11, 36), (11, 54), (11, 57), (16, 2), (16, 13), (16, 31), (16, 35), (16, 52), (16, 56),
    (17, 24), (17, 39), (20, 4), (20, 11), (20, 23), (20, 25), (20, 37), (20, 40), (20, 50), (20, 62),
    (21, 9), (21, 20), (21, 27), (21, 34), (21, 46), (21, 53), (24, 9), (24, 54), (25, 5), (25, 10),
    (25, 23), (25, 25), (25, 38), (25, 43), (25, 48), (25, 60), (30, 18), (30, 45), (31, 1), (31, 13),
    (31, 22), (31, 42), (31, 55), (31, 56), (32, 15), (32, 20), (32, 24), (32, 33), (32, 46), (32, 51),
    (34, 6), (34, 57), (36, 29), (36, 34), (38, 0), (38, 13), (38, 22), (38, 26), (38, 35), (38, 44),
    (38, 49), (38, 63), (40, 3), (40, 14), (40, 21), (40, 25), (40, 32), (40, 47), (40, 50), (40, 60),
    (42, 2), (42, 13), (42, 16), (42, 44), (42, 55), (42, 59), (45, 12), (45, 51), (47, 6), (47, 20),
    (47, 27), (47, 33), (47, 45), (47, 58), (48, 7), (48, 10), (48, 16), (48, 28), (48, 38), (48, 41),
    (48, 53), (48, 59), (51, 30), (51, 33), (52, 1), (52, 22), (52, 26), (52, 32), (52, 47), (52, 61),
    (55, 15), (55, 18), (55, 29), (55, 36), (55, 40), (55, 51), (56, 6), (56, 17), (56, 29), (56, 39),
    (56, 40), (56, 58), (59, 8), (59, 21), (59, 26), (59, 35), (59, 47), (59, 52), (61, 7), (61, 11),
    (61, 16), (61, 44), (61, 49), (61, 62), (62, 3), (62, 12), (62, 30), (62, 34), (62, 53), (62, 57),
)

# Exact pure-integer association-scheme PSD + occupancy dual certificate proving
# A_4^{GC}(16, 6, 8) <= 566,859 (excluding m = 566,860).
DUAL = {
    (0, 0): [0, 0, 2696318770723, 342848652631, 29422546912, 2220728140, 166035226, 12151879, 0],
    (1, 0): [2026004818990783, 430748263594526, 49607116735754, 4397291762896, 359903774912, 31692426441, 3643956184, 777768456],
    (1, 1): [2631630664571699, 485326810781810, 51248455870967, 4263688135479, 325821299123, 25205028016, 1998178574, 71596983],
    (2, 0): [2662202710674038, 527000571737983, 56971045756241, 4661090230859, 333055308186, 21235323930, 0],
    (2, 1): [6630466546754846, 1188699169757461, 122447374535838, 9933691993434, 735444317353, 52852319942, 2103183481],
    (2, 2): [3486135794848308, 584390186361817, 54906937709680, 3860372255407, 223806114855, 10185657855, 0],
    (3, 0): [3532275351831646, 702969897579907, 77127686387169, 6524407591036, 519519021002, 55715905687],
    (3, 1): [7350636616266643, 1285073030548574, 126439925551687, 9335309395644, 542175885492, 0],
    (3, 2): [6697904169963060, 1048430469884284, 85188848344471, 4045189377953, 0, 0],
    (3, 3): [2513462157601978, 343903230669802, 19676052160303, 0, 73010424909, 197059192616],
    (4, 0): [3058825362759908, 587443439604478, 53533685541345, 2376008762209, 0],
    (4, 1): [7247787095698178, 1192156023569857, 99258734188613, 4282202155804, 0],
    (4, 2): [5025971989090319, 660127212354419, 31017346020627, 0, 1856884690282],
    (4, 3): [2616555319987823, 268217258653133, 0, 0, 2907848643254],
    (4, 4): [0, 2416880233629, 671355620628, 100703343164, 0],
    (5, 0): [2564747233970742, 497412971372167, 25769736363363, 0],
    (5, 1): [5386437581684888, 664110331213936, 0, 0],
    (5, 2): [2806247132329683, 262334594034122, 0, 20569819051457],
    (5, 3): [0, 43002097947799, 12559006871338, 4542535159105],
    (5, 4): [0, 850350437169488, 212587609292068, 0],
    (5, 5): [0, 1058909912741984, 264727478184754, 0],
    (6, 0): [0, 0, 43673914502280],
    (6, 1): [2659137660365776, 81979491589185, 121015025378233],
    (6, 2): [0, 218524222435396, 210467954992022],
    (6, 3): [138574102065257, 1097581571978641, 0],
    (6, 4): [0, 2117819825476984, 0],
    (6, 5): [0, 3172701604499228, 0],
    (6, 6): [107952409516127, 6694585464594710, 4553805670459015],
    (7, 1): [0, 6695888057207250],
    (7, 4): [737675140955007, 0],
    (7, 5): [0, 20204021199830608],
    (7, 6): [0, 48366375708106984],
    (7, 7): [0, 58306212853470224],
    (8, 0): [29498273663125556],
    (8, 5): [97399202429742240],
    (8, 6): [89843277813122384],
    (8, 7): [312541105765651264],
}

CELLS = {
    (5, 0, 2, 0): 179676785477499328,
    (5, 3, 0, 0): 25197030367566556,
    (6, 0, 1, 0): 378481171332027904,
    (6, 1, 0, 0): 175618848092582144,
}


def build_rm24():
    """Construct RM(1, 4) (32 words) and quadratic coset representatives QREP[0..63]."""
    rm1_gens = (0xFFFF, 0xAAAA, 0xCCCC, 0xF0F0, 0xFF00)
    rm1 = [0]
    for g in rm1_gens:
        rm1 += [w ^ g for w in rm1]
    assert len(rm1) == 32 and len(set(rm1)) == 32

    q_gens = []
    for a in range(4):
        for b in range(a + 1, 4):
            mask = 0
            for x in range(16):
                if ((x >> a) & 1) and ((x >> b) & 1):
                    mask |= 1 << x
            q_gens.append(mask)
    assert len(q_gens) == 6
    qrep = [0]
    for q in q_gens:
        qrep += [w ^ q for w in qrep]
    assert len(qrep) == 64 and len(set(qrep)) == 64
    return tuple(rm1), tuple(qrep)


def word_from_masks(g, t):
    return "".join(
        LETTERS[(((g >> i) & 1) << 1) | ((t >> i) & 1)]
        for i in range(N)
    )


def build_and_encode(rm1, qrep):
    """Build all 145,920 constant-GC words and losslessly pack them."""
    assert len(COSET_PAIRS) == 190 and len(set(COSET_PAIRS)) == 190
    by_g = {}
    for gc_c, t_c in COSET_PAIRS:
        assert 0 <= gc_c < 64 and 0 <= t_c < 64
        gq = qrep[gc_c]
        tq = qrep[t_c]
        g_masks = [gq ^ r for r in rm1 if (gq ^ r).bit_count() == W]
        assert len(g_masks) == 24
        t_masks = [tq ^ r for r in rm1]
        for gm in g_masks:
            by_g.setdefault(gm, []).extend(t_masks)

    total_words = 0
    buf = bytearray()
    for gm in sorted(by_g):
        ts = sorted(by_g[gm])
        assert len(ts) == len(set(ts))
        total_words += len(ts)
        buf.extend(gm.to_bytes(2, "little"))
        buf.extend(len(ts).to_bytes(2, "little"))
        prev = 0
        for tm in ts:
            buf.extend((tm ^ prev).to_bytes(2, "little"))
            prev = tm
    assert total_words == M
    payload = zlib.compress(bytes(buf), 9)
    return base64.b64encode(payload).decode("ascii")


def certify_decoded(words_b64, rm1, qrep):
    """Independently decode the emitted payload and exhaustively certify all constraints."""
    # 1. Verify letter encoding bijection and GC classification.
    for code in range(4):
        g_bit = code >> 1
        ch = LETTERS[code]
        assert ch in "ACGT"
        assert (ch in "CG") == (g_bit == 1)

    # 2. Independently verify RM(1, 4) linearity, min nonzero weight >= 8, and RM(2, 4) coset partition.
    rm1_set = set(rm1)
    assert 0 in rm1_set and len(rm1_set) == 32
    for a in rm1:
        if a != 0:
            assert a.bit_count() >= 8
        for b in rm1:
            assert (a ^ b) in rm1_set

    qrep_set = set(qrep)
    assert 0 in qrep_set and len(qrep_set) == 64
    for a in qrep:
        for b in qrep:
            assert (a ^ b) in qrep_set

    coset_of_word = {}
    min_w = []
    for c, q in enumerate(qrep):
        mw = N + 1
        for r in rm1:
            w = q ^ r
            assert w not in coset_of_word
            coset_of_word[w] = c
            bc = w.bit_count()
            if bc < mw:
                mw = bc
        min_w.append(mw)
    assert len(coset_of_word) == 2048

    # 3. Round-trip decode the emitted base64 + zlib stream into explicit (g, t) masks.
    raw = zlib.decompress(base64.b64decode(words_b64.encode("ascii")))
    pos = 0
    prev_gm = -1
    decoded_by_g = {}
    total_words = 0
    while pos < len(raw):
        gm = int.from_bytes(raw[pos:pos + 2], "little")
        cnt = int.from_bytes(raw[pos + 2:pos + 4], "little")
        pos += 4
        assert gm > prev_gm and 0 <= gm <= FULL and gm.bit_count() == W and cnt > 0
        prev_gm = gm
        tm = 0
        prev_tm = -1
        ts = []
        for _ in range(cnt):
            tm ^= int.from_bytes(raw[pos:pos + 2], "little")
            pos += 2
            assert tm > prev_tm and 0 <= tm <= FULL
            prev_tm = tm
            ts.append(tm)
        decoded_by_g[gm] = ts
        total_words += cnt
    assert pos == len(raw) and total_words == M

    # 4. Verify each decoded GC mask's t-list is an exact disjoint union of RM(1, 4) cosets,
    #    and verify explicit 16-char ASCII DNA formatting on boundary words.
    g_list = sorted(decoded_by_g)
    n_masks = len(g_list)
    assert n_masks == 840
    mask_cosets = []
    mask_counts = []
    total_blocks = 0
    for gm in g_list:
        ts = decoded_by_g[gm]
        assert len(ts) % 32 == 0
        cosets = set()
        for tm in ts:
            assert tm in coset_of_word
            cosets.add(coset_of_word[tm])
        assert len(cosets) * 32 == len(ts)
        mask_cosets.append(tuple(sorted(cosets)))
        mask_counts.append(len(ts))
        total_blocks += len(cosets)
    assert total_blocks == 4560

    # Verify explicit ASCII DNA string conversion on boundary words and find an exact d=6 witness pair.
    w_first = word_from_masks(g_list[0], decoded_by_g[g_list[0]][0])
    w_last = word_from_masks(g_list[-1], decoded_by_g[g_list[-1]][-1])
    for w_chk in (w_first, w_last):
        assert len(w_chk) == N and all(ch in LETTERS for ch in w_chk)
        assert sum(ch in "CG" for ch in w_chk) == W

    # 5. Exhaustively certify ALL C(M, 2) = 10,646,250,240 unordered pairs of distinct words!
    #    (a) Within-mask pairs: all pairs inside each of the 840 GC masks.
    min_pair_d = N + 1
    within_pairs = 0
    d6_witness = None
    for i, cs in enumerate(mask_cosets):
        cnt = mask_counts[i]
        within_pairs += cnt * (cnt - 1) // 2
        if cnt > 1 and 8 < min_pair_d:
            min_pair_d = 8  # same RM(1,4) coset has min distance 8
        for a_idx in range(len(cs)):
            c1 = cs[a_idx]
            for b_idx in range(a_idx + 1, len(cs)):
                d = min_w[c1 ^ cs[b_idx]]
                assert d >= D
                if d < min_pair_d:
                    min_pair_d = d
                if d == D and d6_witness is None:
                    gm = g_list[i]
                    t1 = qrep[c1]
                    for r in rm1:
                        t2 = qrep[cs[b_idx]] ^ r
                        if (t1 ^ t2).bit_count() == D:
                            d6_witness = (word_from_masks(gm, t1), word_from_masks(gm, t2))
                            break

    #    (b) Cross-mask pairs across all C(840, 2) = 352,380 distinct GC-mask pairs.
    cross_ge6_pairs = 0
    cross_short_pairs = 0
    short_mask_pairs = 0
    cross_min_d_cache = {}
    for i in range(n_masks):
        g1 = g_list[i]
        cs1 = mask_cosets[i]
        cnt1 = mask_counts[i]
        for j in range(i + 1, n_masks):
            dg = g1 ^ g_list[j]
            wdg = dg.bit_count()
            pair_cnt = cnt1 * mask_counts[j]
            if wdg >= D:
                cross_ge6_pairs += pair_cnt
                if wdg < min_pair_d:
                    min_pair_d = wdg
            else:
                short_mask_pairs += 1
                cross_short_pairs += pair_cnt
                table = cross_min_d_cache.get(dg)
                if table is None:
                    table = []
                    for dc in range(64):
                        qdc = qrep[dc]
                        md = N + 1
                        for r in rm1:
                            d = (dg | (qdc ^ r)).bit_count()
                            if d < md:
                                md = d
                        table.append(md)
                    cross_min_d_cache[dg] = tuple(table)
                cs2 = mask_cosets[j]
                for c1 in cs1:
                    for c2 in cs2:
                        d = table[c1 ^ c2]
                        assert d >= D
                        if d < min_pair_d:
                            min_pair_d = d

    total_pairs = within_pairs + cross_short_pairs + cross_ge6_pairs
    assert total_pairs == M * (M - 1) // 2
    assert min_pair_d == D and d6_witness is not None
    assert sum(a != b for a, b in zip(d6_witness[0], d6_witness[1], strict=True)) == D
    return {
        "gc_masks": n_masks,
        "rm1_coset_blocks": total_blocks,
        "short_gc_mask_pairs": short_mask_pairs,
        "distinct_short_diffs": len(cross_min_d_cache),
        "unordered_pairs_certified": total_pairs,
        "within_mask_pairs": within_pairs,
        "cross_short_pairs": cross_short_pairs,
        "cross_ge6_pairs": cross_ge6_pairs,
        "min_pairwise_distance": min_pair_d,
        "d6_pair_witness": list(d6_witness),
    }


@cache
def kraw(n, a, j):
    return sum((-1) ** i * comb(j, i) * comb(n - j, a - i) for i in range(a + 1))


@cache
def contrast(a, b, ell, r):
    return sum(
        (-1) ** i * comb(ell, i) * perm(W - r - a, ell - i)
        * perm(N - W - r - b, ell - i) * perm(r, i) ** 2
        for i in range(ell + 1)
    )


def kernel(idx, r, j, t):
    a, b, *tail = idx
    u, v = W - r, N - W - r
    if a > u or b > v:
        return 0
    if len(tail) == 2:
        c, d = tail
        return comb(u - j, a) * comb(v - t, b) * comb(u - a, c) * comb(v - b, d)
    ell, = tail
    return kraw(u, a, j) * kraw(v, b, t) * contrast(a, b, ell, r)


def collisions(idx, m):
    a, b, c, d = idx
    cells = (
        comb(N, a) * comb(N - a, b) * comb(N - a - b, c)
        * comb(N - a - b - c, d) * (1 << (a + b))
    )
    hits = m * comb(W, a) * comb(N - W, b) * comb(W - a, c) * comb(N - W - b, d)
    q, e = divmod(hits, cells)
    return (cells - e) * q * q + e * (q + 1) ** 2


def upper_bound():
    """Exact pure-integer association-scheme LP + occupancy upper bound for A_4^{GC}(16, 6, 8)."""
    m = M_EXCL
    raw = {
        (a, b, ell): v
        for (a, b), row in DUAL.items()
        for ell, v in enumerate(row)
        if v
    }
    raw.update(CELLS)
    coeff = {}
    for idx, v in raw.items():
        a, b, *tail = idx
        assert 0 <= a <= W and 0 <= b <= N - W and v > 0
        if len(tail) == 1:
            assert 0 <= tail[0] <= min(W - a, N - W - b)
        else:
            c, d = tail
            assert 0 <= c <= W - a and 0 <= d <= N - W - b
        assert kernel(idx, 0, 0, 0) > 0
        coeff[idx] = v

    def score(r, j, t):
        return sum(
            c * (kernel(idx, r, j, t) + kernel(idx, r, t, j))
            for idx, c in coeff.items()
        )

    values = [
        score(r, j, t)
        for r in range(W + 1)
        for j in range(W - r + 1)
        for t in range(N - W - r + 1)
        if 2 * r + j + t >= D
    ]
    diag = score(0, 0, 0)
    max_off = max(values)
    cap = m * diag + m * (m - 1) * max_off
    floor = 2 * sum(coeff[idx] * collisions(idx, m) for idx in CELLS)
    assert diag == 3251404799999082861288
    assert max_off == 465416875973504
    assert floor - cap == 2013152925520026217760
    assert len(values) == 251
    assert floor > cap
    return m - 1


if __name__ == "__main__":
    rm1, qrep = build_rm24()
    words_b64 = build_and_encode(rm1, qrep)
    stats = certify_decoded(words_b64, rm1, qrep)
    upper = upper_bound()
    assert upper == UPPER
    record = json.dumps(
        {
            "table": "GC",
            "n": N,
            "d": D,
            "w": W,
            "size": M,
            "upper_bound": upper,
            "encoding": "ATCG bit planes (2*g_i+t_i), g-grouped LE16 masks + count + LE16 XOR-delta t, zlib/base64",
            "verification": stats,
            "words": words_b64,
        },
        separators=(",", ":"),
    )
    claim = json.dumps({"interval": [str(M), str(upper)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
