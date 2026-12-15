r"""Certified interval for A_4^(GC,RC)(17, 11, 8) in pure Python 3.12 exact integer arithmetic.

Proves:
    91 <= A_4^(GC,RC)(17, 11, 8) <= 450

- Lower bound (91 canonical reverse-complement pairs = 182 distinct 17-letter DNA words):
  Constructed in three stages and certified explicitly character-by-character:
    (1) Pure algebraic seed core (72 RC pairs): the 256-word [16, 4, 11]_4 elliptic-quadric
        subcode Q_16 = {c_0 + c_1*a + c_2*b + c_3*(w*a^2 + a*b + b^2) : c_0..c_3 in F_4}
        inside RM_4(2, 2) on AG(2, 4) = F_4^2, mirror-paired under a -> a + 1 with alternating
        per-pair balanced symbol maps R_MAP6 = (3, 3, 0, 0, 3, 3, 0, 0) and right-half low-bit
        complement, has 120 non-fixed RC orbits (self-RC distance in {12, 16}), of which 72
        have outer-16 GC weight in {7, 8}; center-lifting at position 8 ('C'/'G' for gc16 = 7,
        'A'/'T' for gc16 = 8) yields 72 valid RC pairs (+5.88% over ASP 2012 = 68, +16.13%
        over GK 2010 / LRG 2016 = 62).
    (2) Ambient S(17, 8) simulated-annealing extension: adjoins 16 compatible RC pairs to reach
        88 RC pairs.
    (3) Simultaneous fluid Metropolis relaxation in S(17, 8): climbs 88 -> 89 -> 90 -> 91
        canonical RC pairs (182 distinct DNA words of constant GC weight 8), retaining 39 exact
        orbits of the 72-pair algebraic Q_16 core.
  Beats Aboluion-Smith-Perkins (2012, Table 8: 68) by +23 RC pairs (+33.8235%) and beats
  Gaborit-King (2010, second table: 62) and Limbachiya-Rao-Gupta (2016, Table XII: 62) by
  +29 RC pairs (+46.7742%).

- Upper bound (450 reverse-complement pairs):
  Direct 19-term pure-integer PSD (15 degree-<=3 Johnson-Hamming modes) + occupancy (4 degree-3
  cells: (0,3,0,0), (1,2,0,0), (2,0,1,0), (3,0,0,0)) dual refutation of m = 902 on S(17, 8)
  over all 174 admissible (r, j, t) triples with 2r + j + t >= 11:
      LHS <= 902 * 2,030,313,136 + 902 * 901 * 5,780,870 = 6,529,467,059,412
          <  6,529,993,670,032 <= RHS   (strict contradiction margin +526,610,620).
  This certifies A_4^(GC)(17, 11, 8) <= 901; since C union rc(C) is a disjoint union of 2M
  constant-GC words in S(17, 8) with pairwise distance >= 11, 2M <= 901 implies
  A_4^(GC,RC)(17, 11, 8) <= floor(901 / 2) = 450 (-2 RC pairs below the raw S(17, 8)
  Delsarte LP bound floor(904 / 2) = 452).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import hashlib
import json
from math import comb, gcd, perm

# Primary RC-table cell parameters
N = 17
D = 11
W = 8
W2 = N - W  # 9
CENTER_POS = 8
EXPECTED_CORE_PAIRS = 72
EXPECTED_SHARED_CORE = 39
LOWER_BOUND = 91
EXPECTED_CLOSURE = 2 * LOWER_BOUND  # 182

# Upper-bound refutation parameters on S(17, 8) at d = 11
M_EXCL = 902
EXPECTED_GC_UPPER = M_EXCL - 1  # 901
UPPER_BOUND = EXPECTED_GC_UPPER // 2  # 450

ALPHABET = "ACGT"
VALID_SET = frozenset(ALPHABET)
GC_SET = frozenset("CG")
COMP_TABLE = str.maketrans("ACGT", "TGCA")

# GF(4) = {0, 1, 2=w, 3=w^2=w+1} with w^2 + w + 1 = 0
GF4_MUL = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)
GF4_SQ = (0, 1, 3, 2)
# 2-bit DNA coding: 0=A, 1=T, 2=C, 3=G (complement is ^ 1, GC bit is (sym >> 1) & 1)
DNA_2BIT = "ATCG"
SYM6 = (
    (0, 1, 2, 3),
    (2, 3, 0, 1),
    (0, 2, 1, 3),
    (2, 0, 3, 1),
    (0, 2, 3, 1),
    (2, 0, 1, 3),
)
CORE_QUADRICS = (
    (0, 0, 0),
    (2, 1, 1),
    (3, 2, 2),
    (1, 3, 3),
)
CORE_R_MAP6 = (3, 3, 0, 0, 3, 3, 0, 0)

# Exact 91 canonical RC representatives (lexicographically sorted; every w satisfies w < rc(w))
CANONICAL_REPS: tuple[str, ...] = (
    "AAACGAGCATACTGTGG", "AAATCGTCTCTGCATCC", "AACAAGCGAATTCTGGG", "AACGGTTGGTGCAAGAA",
    "AACGTAAGAGAATCGCC", "AAGCATGATAGTAGCCC", "AAGGACACGACTGCTAA", "AAGTTCTATGCAGACGG",
    "AATAGCCTATCCGTACC", "AATGCTATTCGGACAGG", "ACAACTTGAACCTCCGT", "ACACAAGGGCTAAACTG",
    "ACATTGCGTTATGGCAC", "ACCCTCACTTGTCAAGT", "ACCGCAGCTATCATAAC", "ACCTATCTGCCATGACA",
    "ACGCGTATAGCGTATAC", "ACTAACTATCGACCGAC", "ACTCCGAATAACGAGCA", "ACTGTTGCGTCTTTGTG",
    "AGAAATACCTAGCGGCT", "AGACCATTTGGTGTGAG", "AGAGTCCTTCTCTAGGA", "AGATGGGTAACAACGTC",
    "AGCATGAATCCCAGTAG", "AGCGAACAATGGGATTC", "AGCTCTGAAGATCCTGA", "AGGACACACCAGTTCAA",
    "AGGAGAAGTAGAGGAGA", "AGGCTTTGTCACCTATC", "AGGTACGGATTGTCAAG", "AGTACCACAGTTTGCTC",
    "AGTCAGTCATCGATCGA", "AGTCTGGTCGTACGAAA", "AGTGGTCCAAAACACAG", "ATACTACATACGCCACG",
    "ATAGCCCCCTGAAGATA", "ATATAGGAGGGCTTAGC", "ATCACGGTTTGATACCG", "ATCCACCTTGACACCAT",
    "ATGAAAGCAGCCCAGTA", "ATGTGCACACATATGCG", "ATTATCGGGAAGAGTGC", "ATTCGGCGTCGTTCTTA",
    "ATTGATTGTGTCGGTCG", "CAAATCGTTCATCCCTG", "CAATCAATTGCCAGCCA", "CACCCTCATGTCTAATG",
    "CACGTGTAACGTGTACA", "CACTGCAATAAGCGAAC", "CAGCACCGTTAACATCA", "CATAGTGCAATGTCGCA",
    "CATCTACCACCTAAGAC", "CGAAACTCTAGCAAACG", "CGATGACCGGTTCTATA", "CGGAGGTATTATTAGGC",
    "CGTACCTTCCCAGATTA", "CTAGCTAGAAGTCAGTC", "CTATAATGACAGGCGGA", "CTCGGGACAGTAAATGA",
    "CTCTTCTCTTCCTCTTC", "CTGAAGCTACTGAGATC", "CTGCCCGTTACTTTAGA", "CTGGTAGTCTACGAAAG",
    "CTTATTCAATGCCGCGA", "CTTCAAATCATCCCTGC", "CTTCGAGATGAAGTCTC", "GAAATATAGAGCGGGTC",
    "GAACGTAATCCACTGGA", "GACAACTTTGGGTGTGA", "GAGTTGCCAAACACAGA", "GATGCAGGATTTGACGA",
    "GCAACACTTGAACAAGC", "GCACATGTATGCGCATA", "GCCAGCCAAACTAACTA", "GCGTAGTGCGTATTGTA",
    "GCTGTAACACAGCGTTA", "GGACCTCGTATGAGTAA", "GGCATCGCATAAGTGAA", "GGGTAGATACGTCACAA",
    "GGTGGATAAGCCTCAAA", "GGTTCAAGGTCACTTAC", "GTAAGAACTTGGACCAC", "GTACTTTCGGATTCCCA",
    "GTCCAGTGGAAAGAAAC", "GTTGAACTGAGGATGCA", "TACCCATCTAGACCCTA", "TAGTCCGAGCTAAGGAA",
    "TCGGCTTACATGCAAGA", "TGAAAGCAAGTAGCCCA", "TGCCGAGTACAGAAACA",
)

# 19-term exact pure-integer dual certificate on S(17, 8) at d = 11 (gcd = 1):
# 15 PSD modes (a, b, ell, weight) of degree <= 3 + 4 occupancy cells (a, b, c, d, weight) of degree 3
PSD_TERMS: tuple[tuple[int, int, int, int], ...] = (
    (0, 0, 2, 4415),
    (0, 0, 3, 250),
    (0, 1, 0, 218972),
    (0, 1, 1, 80082),
    (0, 1, 2, 5198),
    (0, 2, 1, 58235),
    (0, 3, 0, 221360),
    (1, 0, 0, 689326),
    (1, 0, 1, 76780),
    (1, 0, 2, 4596),
    (1, 1, 0, 1424109),
    (1, 1, 1, 87298),
    (1, 2, 0, 652161),
    (2, 0, 1, 42604),
    (2, 1, 0, 657311),
)

CELL_TERMS: tuple[tuple[int, int, int, int, int], ...] = (
    (0, 3, 0, 0, 3487614),
    (1, 2, 0, 0, 41205),
    (2, 0, 1, 0, 73035),
    (3, 0, 0, 0, 5258491),
)


def rc_word(w: str) -> str:
    return w[::-1].translate(COMP_TABLE)


def hamming(u: str, v: str) -> int:
    return sum(1 for a, b in zip(u, v) if a != b)


def sha256_lines(words: list[str]) -> str:
    return hashlib.sha256(("\n".join(words) + "\n").encode("ascii")).hexdigest()


def verify_algebraic_seed_core() -> tuple[frozenset[str], dict]:
    """Reconstruct and certify the 72-pair algebraic elliptic-quadric seed Q_16 inside RM_4(2, 2)."""
    # 1. Verify GF(4) axioms and DNA 2-bit bijection invariants.
    for a in range(4):
        assert GF4_SQ[a] == GF4_MUL[a][a]
        for b in range(4):
            assert GF4_MUL[a][b] == GF4_MUL[b][a]
            for c in range(4):
                assert GF4_MUL[a][b ^ c] == (GF4_MUL[a][b] ^ GF4_MUL[a][c])
    assert (GF4_SQ[2] ^ 2 ^ 1) == 0  # w^2 + w + 1 = 0
    for row in SYM6:
        assert sorted(row) == [0, 1, 2, 3]
    for g_bit in (0, 1):
        for t_bit in (0, 1):
            ch = DNA_2BIT[(g_bit << 1) | t_bit]
            mate = DNA_2BIT[(g_bit << 1) | (1 - t_bit)]
            assert ch.translate(COMP_TABLE) == mate
            assert (ch in GC_SET) == (mate in GC_SET) == bool(g_bit)

    # 2. Construct mirror-paired AG(2, 4) = F_4^2 coordinates under a -> a + 1.
    ag_pts: list[tuple[int, int]] = [(0, 0)] * 16
    pair_idx = 0
    for b in range(4):
        for a in (0, 2):
            ag_pts[pair_idx] = (a, b)
            ag_pts[15 - pair_idx] = (a ^ 1, b)
            pair_idx += 1
    assert pair_idx == 8 and len(set(ag_pts)) == 16

    # 3. Build all 256 words of Q_16 = {c0 + c1*a + c2*b + c3*(w*a^2 + a*b + b^2)} and verify [16, 4, 11]_4.
    q16_wt_hist: dict[int, int] = {}
    core_reps_list: list[str] = []
    non_fixed_pairs = 0
    fixed_words = 0
    for q_idx, (c3, c4, c5) in enumerate(CORE_QUADRICS):
        for lin in range(64):
            c0 = lin & 3
            c1 = (lin >> 2) & 3
            c2 = (lin >> 4) & 3
            idx = lin | (q_idx << 6)
            nc0 = c0 ^ c1 ^ c3
            nc2 = c2 ^ c4
            mate_idx = (nc0 | (c1 << 2) | (nc2 << 4)) | (q_idx << 6)
            vals = [
                c0
                ^ GF4_MUL[c1][a]
                ^ GF4_MUL[c2][b]
                ^ GF4_MUL[c3][GF4_SQ[a]]
                ^ GF4_MUL[c4][GF4_MUL[a][b]]
                ^ GF4_MUL[c5][GF4_SQ[b]]
                for a, b in ag_pts
            ]
            wt16 = sum(1 for v in vals if v != 0)
            q16_wt_hist[wt16] = q16_wt_hist.get(wt16, 0) + 1
            if idx == mate_idx:
                fixed_words += 1
            elif idx < mate_idx:
                non_fixed_pairs += 1
                chars = ["A"] * N
                gc16 = 0
                for i in range(8):
                    m_i = CORE_R_MAP6[i]
                    sl = SYM6[m_i][vals[i]]
                    sr = SYM6[m_i][vals[15 - i]] ^ 1
                    chars[i] = DNA_2BIT[sl]
                    chars[16 - i] = DNA_2BIT[sr]
                    gc16 += ((sl >> 1) & 1) + ((sr >> 1) & 1)
                if gc16 in (7, 8):
                    chars[CENTER_POS] = "C" if gc16 == 7 else "A"
                    w_str = "".join(chars)
                    rw_str = rc_word(w_str)
                    core_reps_list.append(w_str if w_str < rw_str else rw_str)

    assert q16_wt_hist == {0: 1, 11: 144, 12: 60, 15: 48, 16: 3}
    assert fixed_words == 16 and non_fixed_pairs == 120
    assert fixed_words + 2 * non_fixed_pairs == 256
    core_reps = sorted(core_reps_list)
    assert len(core_reps) == EXPECTED_CORE_PAIRS and len(set(core_reps)) == EXPECTED_CORE_PAIRS

    # Verify full 144-word closure of the 72-pair algebraic seed directly.
    core_full = sorted(core_reps + [rc_word(w) for w in core_reps])
    assert len(core_full) == 2 * EXPECTED_CORE_PAIRS and len(set(core_full)) == 2 * EXPECTED_CORE_PAIRS
    for w in core_full:
        assert len(w) == N and sum(1 for ch in w if ch in GC_SET) == W
        assert hamming(w, rc_word(w)) >= D
    min_core_d = N + 1
    for i in range(len(core_full)):
        wi = core_full[i]
        for j in range(i + 1, len(core_full)):
            hd = hamming(wi, core_full[j])
            assert hd >= D
            if hd < min_core_d:
                min_core_d = hd
    assert min_core_d == D

    core_info = {
        "name": "Q_16 elliptic-quadric [16, 4, 11]_4 subcode of RM_4(2, 2) on AG(2, 4)",
        "r_map6": list(CORE_R_MAP6),
        "q16_words": 256,
        "q16_fixed_words": fixed_words,
        "q16_non_fixed_rc_pairs": non_fixed_pairs,
        "q16_weight_enumerator": {str(k): v for k, v in sorted(q16_wt_hist.items())},
        "seed_rc_pairs": EXPECTED_CORE_PAIRS,
        "seed_min_distance": min_core_d,
    }
    return frozenset(core_reps), core_info


def verify_lower_bound() -> tuple[list[str], list[str], dict]:
    """Certify the 91 canonical RC pairs (182 distinct 17-letter DNA words) exhaustively."""
    core_reps, core_info = verify_algebraic_seed_core()

    reps = list(CANONICAL_REPS)
    assert len(reps) == LOWER_BOUND
    assert reps == sorted(reps)
    assert len(set(reps)) == LOWER_BOUND

    for w in reps:
        assert len(w) == N
        assert all(ch in VALID_SET for ch in w)
        assert sum(1 for ch in w if ch in GC_SET) == W
        rw = rc_word(w)
        assert rc_word(rw) == w
        assert w < rw

    rc_reps = [rc_word(w) for w in reps]
    full_words = sorted(reps + rc_reps)
    full_set = frozenset(full_words)
    assert len(full_words) == EXPECTED_CLOSURE and len(full_set) == EXPECTED_CLOSURE
    assert frozenset(reps).isdisjoint(frozenset(rc_reps))

    for w in full_words:
        assert len(w) == N
        assert all(ch in VALID_SET for ch in w)
        assert sum(1 for ch in w if ch in GC_SET) == W
        rw = rc_word(w)
        assert rw in full_set and rw != w

    # Self-RC distances across all 91 canonical pairs.
    self_hist: dict[int, int] = {}
    min_self = N + 1
    for w in reps:
        sd = hamming(w, rc_word(w))
        assert sd >= D
        assert sd % 2 == 1, "At odd length n=17, center base differs from its complement so d_self is odd"
        if sd < min_self:
            min_self = sd
        self_hist[sd] = self_hist.get(sd, 0) + 1
    assert sum(self_hist.values()) == LOWER_BOUND
    assert min_self == D
    assert self_hist == {11: 2, 13: 57, 15: 9, 17: 23}

    # Rep-rep and rep-rc(other) distances across all C(91, 2) = 4,095 pairs.
    rep_rep_hist: dict[int, int] = {}
    rep_rc_other_hist: dict[int, int] = {}
    min_rep_rep = N + 1
    min_rep_rc_other = N + 1
    for i in range(LOWER_BOUND):
        wi = reps[i]
        for j in range(i + 1, LOWER_BOUND):
            wj = reps[j]
            d1 = hamming(wi, wj)
            assert d1 >= D
            if d1 < min_rep_rep:
                min_rep_rep = d1
            rep_rep_hist[d1] = rep_rep_hist.get(d1, 0) + 1

            d2 = hamming(wi, rc_word(wj))
            assert d2 >= D
            if d2 < min_rep_rc_other:
                min_rep_rc_other = d2
            rep_rc_other_hist[d2] = rep_rc_other_hist.get(d2, 0) + 1

    # Full closure distances across all C(182, 2) = 16,471 unordered pairs.
    full_hist: dict[int, int] = {}
    min_full = N + 1
    m_full = len(full_words)
    for i in range(m_full):
        wi = full_words[i]
        for j in range(i + 1, m_full):
            hd = hamming(wi, full_words[j])
            assert hd >= D
            if hd < min_full:
                min_full = hd
            full_hist[hd] = full_hist.get(hd, 0) + 1

    assert sum(full_hist.values()) == comb(m_full, 2)
    assert min_full == D
    assert full_hist == {11: 3590, 12: 6062, 13: 3159, 14: 408, 15: 1323, 16: 1710, 17: 219}
    for dist_val in range(D, N + 1):
        expected = (
            self_hist.get(dist_val, 0)
            + 2 * rep_rep_hist.get(dist_val, 0)
            + 2 * rep_rc_other_hist.get(dist_val, 0)
        )
        assert full_hist.get(dist_val, 0) == expected

    # Center-position (pos 8) and outer-16 palindromic GC balance checks.
    center_counts = {ch: sum(1 for w in full_words if w[CENTER_POS] == ch) for ch in ALPHABET}
    assert center_counts == {"A": 68, "C": 23, "G": 23, "T": 68}
    pos_gc_counts = [sum(1 for w in full_words if w[p] in GC_SET) for p in range(N)]
    assert pos_gc_counts == pos_gc_counts[::-1]
    assert sum(pos_gc_counts) == m_full * W

    shared_with_core = len(frozenset(reps) & core_reps)
    assert shared_with_core == EXPECTED_SHARED_CORE
    core_info["shared_rc_pairs_with_final_91"] = shared_with_core

    sha_reps = sha256_lines(reps)
    sha_full = sha256_lines(full_words)
    assert sha_reps == "5d9db79f314962d699be24ed7dd0eee3351f7f7a9076232ed9300c089c566d5b"
    assert sha_full == "914f0a9b5968cbd6f4d93b9c91162063ff021c166e7e8ad77dee1fa7c45e0366"

    cert = {
        "alphabet": list(ALPHABET),
        "n": N,
        "d": D,
        "w": W,
        "rc_pairs": LOWER_BOUND,
        "closure_words": m_full,
        "algebraic_seed_core": core_info,
        "center_position_counts": center_counts,
        "position_gc_counts": pos_gc_counts,
        "min_self_rc_distance": min_self,
        "min_rep_rep_distance": min_rep_rep,
        "min_rep_rc_other_distance": min_rep_rc_other,
        "min_full_closure_distance": min_full,
        "self_rc_distance_histogram": {str(k): v for k, v in sorted(self_hist.items())},
        "rep_rep_distance_histogram": {str(k): v for k, v in sorted(rep_rep_hist.items())},
        "rep_rc_other_distance_histogram": {
            str(k): v for k, v in sorted(rep_rc_other_hist.items())
        },
        "full_closure_distance_histogram": {
            str(k): v for k, v in sorted(full_hist.items())
        },
        "sha256_canonical_reps": sha_reps,
        "sha256_full_closure": sha_full,
        "words": reps,
    }
    return reps, full_words, cert


@cache
def kraw(u: int, a: int, j: int) -> int:
    """Exact binary Krawtchouk value K_a^(u)(j) = [z^a](1 - z)^j (1 + z)^(u - j)."""
    total = 0
    for i in range(a + 1):
        term = comb(j, i) * comb(u - j, a - i)
        total += -term if (i & 1) else term
    return total


@cache
def contrast(a: int, b: int, ell: int, r: int) -> int:
    """Exact Johnson contrast sum for signed ordered GC/AT pair-feature Gram kernel."""
    total = 0
    for i in range(ell + 1):
        u_rem = W - r - a
        v_rem = W2 - r - b
        if u_rem < ell - i or v_rem < ell - i or r < i:
            continue
        ri = perm(r, i)
        term = comb(ell, i) * perm(u_rem, ell - i) * perm(v_rem, ell - i) * ri * ri
        total += -term if (i & 1) else term
    return total


def psd_kernel(a: int, b: int, ell: int, r: int, j: int, t: int) -> int:
    u = W - r
    v = W2 - r
    if a > u or b > v:
        return 0
    return kraw(u, a, j) * kraw(v, b, t) * contrast(a, b, ell, r)


def cell_kernel(a: int, b: int, c: int, d_cnt: int, r: int, j: int, t: int) -> int:
    u = W - r
    v = W2 - r
    if a > u or b > v:
        return 0
    return comb(u - j, a) * comb(v - t, b) * comb(u - a, c) * comb(v - b, d_cnt)


def min_sum_of_squares(total_hits: int, num_buckets: int) -> int:
    """Exact minimum of sum_{i=1}^{num_buckets} c_i^2 over integers c_i >= 0 summing to total_hits."""
    assert total_hits >= 0 and num_buckets >= 1
    q, rem = divmod(total_hits, num_buckets)
    return (num_buckets - rem) * q * q + rem * (q + 1) * (q + 1)


def cell_collision_lb(a: int, b: int, c: int, d_cnt: int, m: int) -> tuple[int, int, int]:
    """Exact lower bound on sum_{x, y in C} cell_kernel(a,b,c,d; s(x,y)) for |C| = m in S(17, 8)."""
    num_cells = (
        comb(N, a)
        * comb(N - a, b)
        * comb(N - a - b, c)
        * comb(N - a - b - c, d_cnt)
        * (1 << (a + b))
    )
    hits_per_word = comb(W, a) * comb(W2, b) * comb(W - a, c) * comb(W2 - b, d_cnt)
    total_hits = m * hits_per_word
    return num_cells, total_hits, min_sum_of_squares(total_hits, num_cells)


def verify_upper_bound() -> dict:
    """Certify A_4^(GC)(17, 11, 8) <= 901 and A_4^(GC,RC)(17, 11, 8) <= 450 in exact integers."""
    # Validate dual term indices, strict positivity, and coprimality.
    all_weights: list[int] = []
    for a, b, ell, coeff in PSD_TERMS:
        assert a >= 0 and b >= 0 and ell >= 0 and (a + b + ell) >= 1
        assert a + ell <= W and b + ell <= W2
        assert coeff > 0
        all_weights.append(coeff)
    for a, b, c, d_cnt, coeff in CELL_TERMS:
        assert a >= 0 and b >= 0 and c >= 0 and d_cnt >= 0 and (a + b + c + d_cnt) >= 1
        assert a + c <= W and b + d_cnt <= W2
        assert coeff > 0
        all_weights.append(coeff)
    weight_gcd = 0
    for w_val in all_weights:
        weight_gcd = gcd(weight_gcd, w_val)
    assert weight_gcd == 1

    def eval_dual(r: int, j: int, t: int) -> int:
        total = 0
        for a, b, ell, coeff in PSD_TERMS:
            total += coeff * psd_kernel(a, b, ell, r, j, t)
        for a, b, c, d_cnt, coeff in CELL_TERMS:
            total += coeff * cell_kernel(a, b, c, d_cnt, r, j, t)
        return total

    # Enumerate ALL S(17, 8) association-scheme states and ALL admissible states with 2r + j + t >= 11.
    all_states = [
        (r, j, t)
        for r in range(min(W, W2) + 1)
        for j in range(W - r + 1)
        for t in range(W2 - r + 1)
    ]
    adm_states = [s for s in all_states if 2 * s[0] + s[1] + s[2] >= D]
    assert len(all_states) == 330
    assert len(adm_states) == 174

    f_diag = eval_dual(0, 0, 0)
    assert f_diag == 2030313136

    t_max: int | None = None
    max_states: list[list[int]] = []
    for r, j, t in adm_states:
        val = eval_dual(r, j, t)
        if t_max is None or val > t_max:
            t_max = val
            max_states = [[r, j, t]]
        elif val == t_max:
            max_states.append([r, j, t])
    assert t_max == 5780870
    assert max_states == [[1, 7, 2]]

    # Lower bound on sum_{x, y in C} F(s(x, y)) for any |C| = 902:
    # Each PSD mode contributes >= 0 (Gram matrix sum of squares of feature totals);
    # Each occupancy cell contributes >= cell_collision_lb(a, b, c, d, 902).
    rhs_lb = 0
    cell_summaries = []
    for a, b, c, d_cnt, coeff in CELL_TERMS:
        nc, hits, coll_lb = cell_collision_lb(a, b, c, d_cnt, M_EXCL)
        rhs_lb += coeff * coll_lb
        cell_summaries.append(
            {
                "cell": [a, b, c, d_cnt],
                "weight": coeff,
                "num_buckets": nc,
                "total_hits": hits,
                "collision_lb": coll_lb,
            }
        )

    lhs_ub = M_EXCL * f_diag + M_EXCL * (M_EXCL - 1) * t_max
    margin = rhs_lb - lhs_ub
    assert lhs_ub == 6529467059412
    assert rhs_lb == 6529993670032
    assert margin == 526610620
    assert lhs_ub < rhs_lb

    # Deduce A_4^(GC)(17, 11, 8) <= 901 and A_4^(GC,RC)(17, 11, 8) <= floor(901 / 2) = 450.
    gc_upper = M_EXCL - 1
    assert gc_upper == EXPECTED_GC_UPPER
    rc_upper = gc_upper // 2
    assert rc_upper == UPPER_BOUND
    assert 2 * rc_upper <= gc_upper < 2 * (rc_upper + 1)

    return {
        "scheme": "S(17, 8)",
        "d": D,
        "refuted_gc_size": M_EXCL,
        "certified_gc_upper": gc_upper,
        "certified_rc_upper": rc_upper,
        "raw_delsarte_lp_gc_upper": 904,
        "raw_delsarte_lp_rc_upper": 452,
        "total_scheme_states": len(all_states),
        "admissible_states_checked": len(adm_states),
        "num_psd_terms": len(PSD_TERMS),
        "num_cell_terms": len(CELL_TERMS),
        "weight_gcd": weight_gcd,
        "diagonal_value_F0": f_diag,
        "max_admissible_value_Tmax": t_max,
        "max_attaining_states": max_states,
        "lhs_upper_bound": lhs_ub,
        "rhs_lower_bound": rhs_lb,
        "strict_contradiction_margin": margin,
        "cell_breakdown": cell_summaries,
    }


def main() -> None:
    _, _, lower_cert = verify_lower_bound()
    upper_cert = verify_upper_bound()

    assert LOWER_BOUND <= UPPER_BOUND

    report = {
        "problem": "dna-codes-constant-gc-content",
        "table": "GC,RC",
        "cell": {"n": N, "d": D, "w": W},
        "certified_interval": [str(LOWER_BOUND), str(UPPER_BOUND)],
        "lower_bound_certificate": lower_cert,
        "upper_bound_certificate": upper_cert,
    }
    print(json.dumps(report, separators=(",", ":")))
    print(json.dumps({"interval": [str(LOWER_BOUND), str(UPPER_BOUND)]}))


if __name__ == "__main__":
    main()
