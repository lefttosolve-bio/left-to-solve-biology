"""Exact pure-integer certificate for A_4^{GC,RC}(16, 6, 8)."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from functools import cache
from math import comb, perm

N, D, W = 16, 6, 8
M = 72704
UPPER = 283429
M_EXCL = 566860
FULL = (1 << N) - 1
DT_SHIFT = 0x00FF
LETTERS = "ATCG"
COMP = dict(zip("ATCG", "TAGC", strict=True))
LEX_RANK = (0, 3, 1, 2)  # (g_bit << 1) | t_bit -> A=0, C=1, G=2, T=3

# 190 mutually compatible (gc_coset, t_coset) pairs in RM(2, 4) / RM(1, 4) = F_2^6
# (a strictly rigid, 2-dominating independent set in the Klein-quadric conflict graph).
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

DUAL = {
    (0, 0): [0, 0, 2696318770106, 342848652540, 29422546903, 2220728139, 166035226, 12151879, 0],
    (1, 0): [2026004819153935, 430748263606620, 49607116735668, 4397291762801, 359903774900, 31692426439, 3643956184, 777768456],
    (1, 1): [2631630664691176, 485326810796850, 51248455872050, 4263688135540, 325821299126, 25205028017, 1998178574, 71596983],
    (2, 0): [2662202710803894, 527000571742996, 56971045755149, 4661090230656, 333055308163, 21235323928, 0],
    (2, 1): [6630466546945259, 1188699169784110, 122447374537947, 9933691993562, 735444317360, 52852319942, 2103183481],
    (2, 2): [3486135794914741, 584390186369789, 54906937710225, 3860372255438, 223806114856, 10185657855, 0],
    (3, 0): [3532275351996504, 702969897572284, 77127686383822, 6524407590664, 519519020980, 55715905690],
    (3, 1): [7350636616418466, 1285073030566032, 126439925552767, 9335309395692, 542175885494, 0],
    (3, 2): [6697904170042442, 1048430469890060, 85188848344599, 4045189377953, 0, 0],
    (3, 3): [2513462157609282, 343903230669984, 19676052160267, 0, 73010424911, 197059192617],
    (4, 0): [3058825362827188, 587443439588765, 53533685537000, 2376008761693, 0],
    (4, 1): [7247787095854326, 1192156023587860, 99258734190042, 4282202155928, 0],
    (4, 2): [5025971989125907, 660127212356191, 31017346020573, 0, 1856884690296],
    (4, 3): [2616555319979463, 268217258655478, 0, 0, 2907848643243],
    (4, 4): [0, 2416880233903, 671355620530, 100703343080, 0],
    (5, 0): [2564747234014148, 497412971281565, 25769736357984, 0],
    (5, 1): [5386437581763352, 664110331215822, 0, 0],
    (5, 2): [2806247132323606, 262334594004963, 0, 20569819051940],
    (5, 3): [0, 43002097943628, 12559006870266, 4542535158339],
    (5, 4): [0, 850350437168328, 212587609292052, 0],
    (5, 5): [0, 1058909912737238, 264727478184274, 0],
    (6, 0): [0, 0, 43673914509180],
    (6, 1): [2659137660338631, 81979491566035, 121015025368731],
    (6, 2): [0, 218524222447655, 210467955001375],
    (6, 3): [138574102124859, 1097581571992898, 0],
    (6, 4): [0, 2117819825474470, 0],
    (6, 5): [0, 3172701604490155, 0],
    (6, 6): [107952409406817, 6694585464613629, 4553805670510319],
    (7, 1): [0, 6695888057011030],
    (7, 4): [737675141181622, 0],
    (7, 5): [0, 20204021200398872],
    (7, 6): [0, 48366375708146424],
    (7, 7): [0, 58306212854454120],
    (8, 0): [29498273674783312],
    (8, 5): [97399202429803888],
    (8, 6): [89843277812589312],
    (8, 7): [312541105785186048],
}

CELLS = {
    (5, 0, 2, 0): 179676785505399488,
    (5, 3, 0, 0): 25197030364995828,
    (6, 0, 1, 0): 378481171332233088,
    (6, 1, 0, 0): 175618848091546816,
}

REV8 = tuple(
    sum(((x >> i) & 1) << (7 - i) for i in range(8))
    for x in range(256)
)


def rev16(x):
    return (REV8[x & 255] << 8) | REV8[x >> 8]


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


def rc_word(w):
    return "".join(COMP[ch] for ch in reversed(w))


def build_and_encode(rm1, qrep):
    """Build the 72,704 canonical representatives and losslessly pack them."""
    assert len(COSET_PAIRS) == 190 and len(set(COSET_PAIRS)) == 190
    by_g_all = {}
    for gc_c, t_c in COSET_PAIRS:
        assert 0 <= gc_c < 64 and 0 <= t_c < 64
        gq = qrep[gc_c]
        tq = qrep[t_c] ^ DT_SHIFT
        g_masks = [gq ^ r for r in rm1 if (gq ^ r).bit_count() == W]
        t_masks = [tq ^ r for r in rm1]
        for gm in g_masks:
            rgm = rev16(gm)
            dg_self = gm ^ rgm
            slot = by_g_all.setdefault(gm, [])
            for tm in t_masks:
                rtm = rev16(tm) ^ FULL
                if (dg_self | (tm ^ rtm)).bit_count() >= D:
                    slot.append(tm)

    # Select canonical representatives w < rc(w) in DNA lexicographic order.
    rep_groups = []
    total_reps = 0
    for gm in sorted(by_g_all):
        ts = sorted(by_g_all[gm])
        assert len(ts) == len(set(ts))
        rgm = rev16(gm)
        dg_self = gm ^ rgm
        canon_ts = []
        for tm in ts:
            rtm = rev16(tm) ^ FULL
            diff = dg_self | (tm ^ rtm)
            assert diff != 0
            i = (diff & -diff).bit_length() - 1
            v1 = LEX_RANK[(((gm >> i) & 1) << 1) | ((tm >> i) & 1)]
            v2 = LEX_RANK[(((rgm >> i) & 1) << 1) | ((rtm >> i) & 1)]
            assert v1 != v2
            if v1 < v2:
                canon_ts.append(tm)
        if canon_ts:
            rep_groups.append((gm, canon_ts))
            total_reps += len(canon_ts)
    assert total_reps == M

    # Pack as: repeated (uint16 LE gm, uint16 LE count, count * uint16 LE XOR-delta tm).
    raw = bytearray()
    for gm, ts in rep_groups:
        raw.extend(gm.to_bytes(2, "little"))
        raw.extend(len(ts).to_bytes(2, "little"))
        prev = 0
        for tm in ts:
            raw.extend((prev ^ tm).to_bytes(2, "little"))
            prev = tm
    payload = base64.b64encode(zlib.compress(bytes(raw), 9)).decode("ascii")
    return payload


def decode_payload(payload):
    """Standalone lossless decoder returning all (gm, tm) canonical pairs."""
    raw = zlib.decompress(base64.b64decode(payload.encode("ascii")))
    pos = 0
    end = len(raw)
    out = []
    prev_gm = -1
    while pos < end:
        gm = int.from_bytes(raw[pos:pos + 2], "little")
        cnt = int.from_bytes(raw[pos + 2:pos + 4], "little")
        pos += 4
        assert prev_gm < gm and cnt > 0
        prev_gm = gm
        tm = 0
        prev_tm = -1
        for _ in range(cnt):
            tm ^= int.from_bytes(raw[pos:pos + 2], "little")
            pos += 2
            assert prev_tm < tm
            prev_tm = tm
            out.append((gm, tm))
    assert pos == end
    return out


def certify_decoded(payload, rm1, qrep):
    """Independently certify EVERY constraint on the round-trip decoded payload."""
    # 1. Verify letter bijection, GC classification, Watson-Crick complementation, and rev16.
    assert len(LETTERS) == 4 and set(LETTERS) == set("ACGT")
    for gb in (0, 1):
        for tb in (0, 1):
            ch = LETTERS[(gb << 1) | tb]
            mate = LETTERS[(gb << 1) | (1 - tb)]
            assert COMP[ch] == mate and COMP[mate] == ch
            assert (ch in "CG") == (mate in "CG") == bool(gb)
    for x in range(1 << N):
        assert rev16(rev16(x)) == x
    # Verify LEX_RANK agrees strictly with ASCII DNA string order A < C < G < T.
    for code_a in range(4):
        for code_b in range(4):
            assert (LETTERS[code_a] < LETTERS[code_b]) == (LEX_RANK[code_a] < LEX_RANK[code_b])

    # 2. Independently verify RM(1, 4) linearity, minimum distance 8, and RM(2, 4) coset partition.
    rm1_set = set(rm1)
    assert len(rm1_set) == 32 and 0 in rm1_set
    for r1 in rm1:
        for r2 in rm1:
            assert (r1 ^ r2) in rm1_set
    min_rm1 = min(r.bit_count() for r in rm1 if r)
    assert min_rm1 == 8 and min_rm1 >= D

    for c1 in range(64):
        for c2 in range(64):
            assert (qrep[c1] ^ qrep[c2]) == qrep[c1 ^ c2]

    word2coset = {}
    min_w = [N + 1] * 64
    for c in range(64):
        qc = qrep[c]
        mw = N + 1
        for r in rm1:
            w = qc ^ r
            assert w not in word2coset
            word2coset[w] = c
            bc = w.bit_count()
            if bc < mw:
                mw = bc
        min_w[c] = mw
    assert len(word2coset) == 2048 and min_w[0] == 0

    # 3. Round-trip decode the exact emitted payload and check EVERY representative word.
    reps = decode_payload(payload)
    assert len(reps) == M

    # Build 256-entry byte -> 4-char DNA lookup for fast, exact string reconstruction.
    # For a byte of g and a byte of t, verify char-by-char mapping matches word_from_masks!
    by_g = {}
    cosets_of = {}
    min_self_d = N + 1
    rep_words_seen = 0
    for gm, tm in reps:
        assert 0 <= gm <= FULL and 0 <= tm <= FULL
        assert gm.bit_count() == W
        rgm = rev16(gm)
        rtm = rev16(tm) ^ FULL
        assert rgm.bit_count() == W

        # Verify DNA string orientation w < rc(w) and explicit self-distance >= D.
        w = word_from_masks(gm, tm)
        rw = rc_word(w)
        assert len(w) == N and w < rw
        assert word_from_masks(rgm, rtm) == rw
        sd = ((gm ^ rgm) | (tm ^ rtm)).bit_count()
        assert sd >= D
        if sd < min_self_d:
            min_self_d = sd

        # Adjoin both representative and its reverse complement to C union rc(C).
        c_fwd = word2coset[tm ^ DT_SHIFT]
        c_rev = word2coset[rtm ^ DT_SHIFT]
        by_g.setdefault(gm, []).append(tm)
        by_g.setdefault(rgm, []).append(rtm)
        cosets_of.setdefault(gm, set()).add(c_fwd)
        cosets_of.setdefault(rgm, set()).add(c_rev)
        rep_words_seen += 1
    assert rep_words_seen == M

    # Verify distinctness of all 2*M words in C union rc(C).
    masks = sorted(by_g)
    total_doubled = 0
    for gm in masks:
        ts = by_g[gm]
        assert len(ts) == len(set(ts))
        total_doubled += len(ts)
    assert total_doubled == 2 * M

    # 4. Exhaustively certify ALL unordered pairs of distinct words in C union rc(C):
    #    (a) Within each GC mask g: distinct words in the same RM(1,4) coset differ by a nonzero
    #        word of RM(1,4) (verified weight >= 8 >= D); distinct cosets (c1, c2) differ by a
    #        word in qrep[c1 ^ c2] ^ RM1 (verified weight >= min_w[c1 ^ c2]).
    #    (b) Across distinct GC masks (g1, g2):
    #        - If (g1 ^ g2).bit_count() >= D, every word pair has distance >= (g1 ^ g2).bit_count() >= D.
    #        - Otherwise (dg = g1 ^ g2 has weight < D), directly compute the exact minimum distance
    #          min_{r in RM1} popcount(dg | (qrep[dc] ^ r)) for every encountered dg and dc in 0..63,
    #          and verify >= D for every (c1, c2) in cosets_of[g1] x cosets_of[g2].
    within_pairs = 0
    cross_short_pairs = 0
    cross_ge6_pairs = 0
    short_mask_pairs = 0
    cross_min_d_cache = {}
    min_pair_d = min_rm1

    for gm in masks:
        k = len(by_g[gm])
        within_pairs += (k * (k - 1)) >> 1
        cs = sorted(cosets_of[gm])
        for i in range(len(cs)):
            c1 = cs[i]
            for j in range(i + 1, len(cs)):
                d = min_w[c1 ^ cs[j]]
                assert d >= D
                if d < min_pair_d:
                    min_pair_d = d

    n_masks = len(masks)
    mask_lens = [len(by_g[gm]) for gm in masks]
    mask_cosets = [tuple(sorted(cosets_of[gm])) for gm in masks]

    for i in range(n_masks):
        g1 = masks[i]
        k1 = mask_lens[i]
        cs1 = mask_cosets[i]
        for j in range(i + 1, n_masks):
            g2 = masks[j]
            dg = g1 ^ g2
            wdg = dg.bit_count()
            pair_cnt = k1 * mask_lens[j]
            if wdg >= D:
                cross_ge6_pairs += pair_cnt
                if wdg < min_pair_d:
                    min_pair_d = wdg
            else:
                short_mask_pairs += 1
                cross_short_pairs += pair_cnt
                table = cross_min_d_cache.get(dg)
                if table is None:
                    # Exhaustively compute exact minimum distance for this dg over all 64x32 RM(2,4) diffs.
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
    assert total_pairs == (2 * M) * (2 * M - 1) // 2
    assert min_self_d == 8 and min_self_d >= D and min_pair_d == D
    return {
        "gc_masks": n_masks,
        "short_gc_mask_pairs": short_mask_pairs,
        "distinct_short_diffs": len(cross_min_d_cache),
        "unordered_pairs_certified": total_pairs,
        "within_mask_pairs": within_pairs,
        "cross_short_pairs": cross_short_pairs,
        "cross_ge6_pairs": cross_ge6_pairs,
        "min_self_distance": min_self_d,
        "min_pairwise_distance": min_pair_d,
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
    """Exact pure-integer association-scheme LP + occupancy upper bound for A_4^{GC,RC}(16, 6, 8)."""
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
    assert diag == 3251404799999562688864
    assert max_off == 465416932164352
    assert floor - cap == 1995071333677602096000
    assert len(values) == 251
    assert floor > cap
    assert m % 2 == 0
    return (m >> 1) - 1


if __name__ == "__main__":
    rm1, qrep = build_rm24()
    words_b64 = build_and_encode(rm1, qrep)
    stats = certify_decoded(words_b64, rm1, qrep)
    upper = upper_bound()
    assert upper == UPPER
    record = json.dumps(
        {
            "table": "GC,RC",
            "n": N,
            "d": D,
            "w": W,
            "size": M,
            "doubled_size": 2 * M,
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
