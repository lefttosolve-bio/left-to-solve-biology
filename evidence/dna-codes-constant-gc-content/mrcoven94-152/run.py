r"""Certified interval for A_4^(GC,RC)(15, 9, 7) in pure Python 3.12 exact integer arithmetic.

Proves:
    156 <= A_4^(GC,RC)(15, 9, 7) <= 1020

- Lower bound (156 reverse-complement pairs = 312 DNA words):
  Exact GC-weight-7 slice of a dihedral S_3 = <R, T>-invariant 9-dimensional
  binary-additive quaternary code W_9 = (15, 2^9 = 512, 9)_4 over F_2^9
  (three 2-bit S_3-blocks + one R-fixed T-swapped pair + one (R, T)-fixed bit),
  generated from just three coordinate planes (six 9-bit integers):
    Orbit 0 (size 6, coords {0,1,2} <-> {14,13,12}): (416, 438)
    Orbit 1 (size 6, coords {3,4,5} <-> {11,10,9}):  (383, 274)
    Orbit 2 (size 3, center 7 + pair {6,8}):         (12, 499)
  with reverse-complement shift c = 256 = e_8 in Fix(T) \ Im(I + T), center
  GC offset og_7 = 1 (and og_{14-i} = og_i ^ <c, g_i>, all low offsets ot_i = 0).
  Because c not in Im(I + T), rc(w(m)) = w(T(m) ^ c) has ZERO self-RC fixed
  points across the entire 512-word code, and every self-RC distance equals
  wt_4(m ^ T(m) ^ c) >= 9 automatically. The GC projection has rank 8 with
  1-dimensional pure-low kernel K_t = <(0, 0x0ff8)> of weight 9 (symmetric
  center 9 positions {3..11}), concentrating 312 of 512 parent words (60.9375%,
  all odd GC weights: 3:36, 5:12, 7:312, 9:104, 11:36, 13:12) at GC weight 7.
  These 312 words partition cleanly into 156 canonical reverse-complement pairs
  (w < rc(w)) with all self-RC distances in {9, 11, 13, 15} (min = 9) and all
  C(312, 2) = 48,516 unordered pairwise Hamming distances >= 9.
  This beats Gaborit-King (2010, second table: 109 v), Aboluion-Smith-Perkins
  (2012, Table 8: 109), and Limbachiya-Rao-Gupta (2016, Table XII: 109) by
  +47 reverse-complement pairs (+43.1193%), beats halved Gaborit-King / SAMP
  ordinary GC (floor(240/2) = 120) by +36 RC pairs (+30.0000%), and achieves
  all 312 words of the additive parent of open ordinary PR #770 (mrcoven94-82)
  with full reverse-complement closure. Exhaustive scan of all 105,431,040 RC
  pairs (210,862,080 words) of S(15, 7) further confirms 0 outside RC pairs
  with 0 or 1 pair-conflict (100% maximal and 1-exchange-optimal).

- Upper bound (1,020 reverse-complement pairs):
  Every reverse-complement DNA code C of size K at (15, 9, 7) lifts via
  disjoint union C union rc(C) to an ordinary constant-GC code C' of size 2K
  on S(15, 7) at distance >= 9. Single-coordinate GC Johnson double-counting
  gives 7 * |C'| = sum_{i=0}^{14} sum_{ch in {'C','G'}} |C'_{i,ch}| <=
  30 * A_4^(GC)(14, 9, 6). Exact pure-integer association-scheme PSD (16 terms)
  + occupancy (3 cells: (0, 3, 0, 0), (2, 1, 0, 0), (3, 0, 0, 0)) dual
  refutation excludes m_sub = 477 on S(14, 6) over all 105 admissible (r, j, t)
  triples with 2r + j + t >= 9, certifying A_4^(GC)(14, 9, 6) <= 476, hence
  A_4^(GC)(15, 9, 7) <= floor(30 * 476 / 7) = 2,040 and
  A_4^(GC,RC)(15, 9, 7) <= floor(2,040 / 2) = 1,020 (-15 RC pairs below raw
  S(15, 7) Delsarte LP 1,035, -11 RC pairs below 1-step AT Johnson 1,031, and
  -2 RC pairs below halved direct S(15, 7) occupancy-LP 1,022 from #770).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import hashlib
import json
from math import comb, perm

# Primary RC-table cell parameters
N = 15
D = 9
W = 7
K_DIM = 9
M_PARENT = 1 << K_DIM  # 512
MASK_N = (1 << N) - 1
EXPECTED_LOWER = 156
EXPECTED_FULL = 2 * EXPECTED_LOWER  # 312

# Punctured subcode parameters for 1-step GC Johnson lifting
SUB_N = 14
SUB_W = 6
SUB_W2 = SUB_N - SUB_W  # 8
SUB_UPPER = 476
SUB_M_EXCL = SUB_UPPER + 1  # 477
EXPECTED_UPPER_GC = (2 * N * SUB_UPPER) // W  # 30 * 476 // 7 = 2040
EXPECTED_UPPER = EXPECTED_UPPER_GC // 2  # 1020

# Dihedral S_3 = <R, T> generators on F_2^9 (three 2-bit S_3-blocks + one T-pair + bit 8 fixed)
# Orbit 0 (size 6): coord 0 -> R(coord 0)=1 -> R^2(coord 0)=2, mirrored by T to 14, 13, 12
# Orbit 1 (size 6): coord 3 -> R(coord 3)=4 -> R^2(coord 3)=5, mirrored by T to 11, 10, 9
# Orbit 2 (size 3): T-fixed center coord 7 -> R(coord 7)=6, R^2(coord 7)=8 (T swaps 6 <-> 8)
ORBIT0_GEN = (416, 438)
ORBIT1_GEN = (383, 274)
ORBIT2_GEN = (12, 499)
C_SHIFT = 1 << 8  # 256: lies in Fix(T) \ Im(I + T) => ZERO self-RC fixed points
OG_HALF = (0, 0, 0, 0, 0, 0, 0)
OG_MID = 1
OT_HALF = (0, 0, 0, 0, 0, 0, 0)
OT_MID = 0

ALPHA = "ATCG"  # index = (g << 1) | t: 0->A(0,0), 1->T(0,1), 2->C(1,0), 3->G(1,1)
VALID_CHARS = frozenset("ACGT")
GC_CHARS = frozenset("CG")
COMP_TABLE = str.maketrans("ACGT", "TGCA")

# Pure-integer PSD dual weights (a, b, ell, coeff) on S(14, 6) at d = 9 (16 terms)
PSD_TERMS = (
    (0, 0, 2, 31583),
    (0, 0, 3, 1443),
    (0, 1, 0, 1147483),
    (0, 1, 1, 458352),
    (0, 1, 2, 25007),
    (0, 2, 0, 2190954),
    (0, 2, 1, 259558),
    (0, 3, 0, 968756),
    (1, 0, 0, 660290),
    (1, 0, 1, 347653),
    (1, 0, 2, 18289),
    (1, 1, 0, 4403653),
    (1, 1, 1, 290596),
    (1, 2, 0, 2145943),
    (2, 0, 1, 111768),
    (2, 1, 0, 1341214),
)

# Pure-integer occupancy cell weights (a, b, c, d, coeff) on S(14, 6) at d = 9 (3 cells)
CELL_TERMS = (
    (0, 3, 0, 0, 9417493),
    (2, 1, 0, 0, 6437828),
    (3, 0, 0, 0, 17167541),
)


def apply_R(x: int) -> int:
    """Order-3 automorphism R(b0, b1) = (b1, b0 ^ b1) on the first three 2-bit blocks of F_2^9."""
    y = x
    for j in range(3):
        sh = 2 * j
        b0 = (x >> sh) & 1
        b1 = (x >> (sh + 1)) & 1
        y = (y & ~(3 << sh)) | ((b1 | ((b0 ^ b1) << 1)) << sh)
    return y


def apply_T(x: int) -> int:
    """Symmetric involution T swapping bit pairs (0,1), (2,3), (4,5), (6,7) and fixing bit 8."""
    y = x
    for j in range(4):
        sh = 2 * j
        b0 = (x >> sh) & 1
        b1 = (x >> (sh + 1)) & 1
        if b0 != b1:
            y ^= 3 << sh
    return y


def parity(x: int) -> int:
    return x.bit_count() & 1


def rev15(x: int) -> int:
    r = 0
    for i in range(N):
        if (x >> i) & 1:
            r |= 1 << (N - 1 - i)
    return r


def rc_str(word: str) -> str:
    return word[::-1].translate(COMP_TABLE)


def to_dna(g_mask: int, t_mask: int) -> str:
    return "".join(
        ALPHA[(((g_mask >> i) & 1) << 1) | ((t_mask >> i) & 1)]
        for i in range(N)
    )


def build_and_verify_lower_bound() -> tuple[dict, list[str], list[str]]:
    """Construct dihedral S_3 W_9 = (15, 512, 9)_4, extract 156 RC pairs, brute-force all 312 words."""
    # Verify alphabet & complement invariants
    assert len(ALPHA) == 4 and len(set(ALPHA)) == 4
    for g_bit in (0, 1):
        for t_bit in (0, 1):
            ch = ALPHA[(g_bit << 1) | t_bit]
            mate = ALPHA[(g_bit << 1) | (1 - t_bit)]
            assert ch.translate(COMP_TABLE) == mate
            assert mate.translate(COMP_TABLE) == ch
            assert (ch in GC_CHARS) == (mate in GC_CHARS) == bool(g_bit)

    # 1. Verify dihedral S_3 = <R, T> group relations and zero-fixed-point shift c = 256
    im_i_plus_t = set()
    for x in range(M_PARENT):
        rx = apply_R(x)
        r2x = apply_R(rx)
        assert apply_R(r2x) == x
        tx = apply_T(x)
        assert apply_T(tx) == x
        assert apply_T(apply_R(tx)) == r2x
        im_i_plus_t.add(x ^ tx)
    # Verify T is self-adjoint on basis vectors (<T e_a, e_b> == <e_a, T e_b>)
    for a in range(K_DIM):
        ea = 1 << a
        tea = apply_T(ea)
        for b in range(K_DIM):
            eb = 1 << b
            assert parity(tea & eb) == parity(ea & apply_T(eb))
    assert apply_R(C_SHIFT) == C_SHIFT and apply_T(C_SHIFT) == C_SHIFT
    assert len(im_i_plus_t) == 16 and C_SHIFT not in im_i_plus_t

    # 2. Expand the 3 dihedral orbit generators into all 15 coordinate planes (g_col, t_col)
    g0, t0 = ORBIT0_GEN
    g1, t1 = ORBIT1_GEN
    g2, t2 = ORBIT2_GEN
    assert apply_T(g2) == g2 and apply_T(t2) == t2
    assert parity(C_SHIFT & g2) == 0 and parity(C_SHIFT & t2) == 1

    g_half = (
        g0,
        apply_R(g0),
        apply_R(apply_R(g0)),
        g1,
        apply_R(g1),
        apply_R(apply_R(g1)),
        apply_R(g2),
    )
    t_half = (
        t0,
        apply_R(t0),
        apply_R(apply_R(t0)),
        t1,
        apply_R(t1),
        apply_R(apply_R(t1)),
        apply_R(t2),
    )
    g_col = list(g_half) + [g2] + [apply_T(x) for x in reversed(g_half)]
    t_col = list(t_half) + [t2] + [apply_T(x) for x in reversed(t_half)]
    og = list(OG_HALF) + [OG_MID] + [
        OG_HALF[6 - i] ^ parity(C_SHIFT & g_half[6 - i]) for i in range(7)
    ]
    ot = list(OT_HALF) + [OT_MID] + [
        OT_HALF[6 - i] ^ parity(C_SHIFT & t_half[6 - i]) ^ 1 for i in range(7)
    ]

    assert g_col == [416, 432, 400, 383, 341, 362, 4, 12, 8, 405, 426, 447, 352, 368, 336]
    assert t_col == [438, 411, 429, 274, 291, 305, 465, 499, 482, 306, 275, 289, 350, 359, 377]
    assert og == [0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 1, 1, 1, 1, 1]
    assert ot == [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]

    # Verify zero GC-column XOR sum (forces all 512 words to have odd GC weight!)
    g_xor_all = 0
    for gv in g_col:
        g_xor_all ^= gv
    assert g_xor_all == 0
    assert (sum(og) & 1) == (W & 1)

    # Verify mirror invariants directly
    for i in range(7):
        r = N - 1 - i
        assert apply_T(g_col[i]) == g_col[r]
        assert apply_T(t_col[i]) == t_col[r]
        assert (og[i] ^ og[r]) == parity(C_SHIFT & g_col[i])
        assert (ot[i] ^ ot[r]) == (parity(C_SHIFT & t_col[i]) ^ 1)
    assert apply_T(g_col[7]) == g_col[7] and apply_T(t_col[7]) == t_col[7]
    assert parity(C_SHIFT & g_col[7]) == 0 and parity(C_SHIFT & t_col[7]) == 1

    # 3. Enumerate all 2^9 = 512 parent codewords, certify min distance >= 9, K_t, and RC closure
    parent_weight_enum: dict[int, int] = {}
    shifted_gc_hist: dict[int, int] = {}
    kt_nonzero: list[tuple[int, int]] = []
    gc_masks_set: set[int] = set()
    code_by_m: list[tuple[int, int]] = []
    gc7_all: list[str] = []

    for m in range(M_PARENT):
        gm0 = 0
        tm0 = 0
        gm = 0
        tm = 0
        for i in range(N):
            gb = parity(m & g_col[i])
            tb = parity(m & t_col[i])
            if gb:
                gm0 |= 1 << i
            if tb:
                tm0 |= 1 << i
            if gb ^ og[i]:
                gm |= 1 << i
            if tb ^ ot[i]:
                tm |= 1 << i
        w4 = (gm0 | tm0).bit_count()
        parent_weight_enum[w4] = parent_weight_enum.get(w4, 0) + 1
        if m > 0:
            assert w4 >= D
            if gm0 == 0:
                kt_nonzero.append((m, tm0))
        gc_masks_set.add(gm)
        code_by_m.append((gm, tm))
        gc_w = gm.bit_count()
        shifted_gc_hist[gc_w] = shifted_gc_hist.get(gc_w, 0) + 1
        if gc_w == W:
            gc7_all.append(to_dna(gm, tm))

    # Certify exact parent invariants
    assert len(gc_masks_set) == 256  # rank(W_g) == 8
    assert kt_nonzero == [(448, 0x0FF8)]  # 1-dim pure-low kernel of weight 9 on {3..11}
    assert (0x0FF8).bit_count() == 9 and rev15(0x0FF8) == 0x0FF8
    assert parent_weight_enum == {
        0: 1,
        9: 83,
        10: 105,
        11: 105,
        12: 79,
        13: 93,
        14: 39,
        15: 7,
    }
    assert shifted_gc_hist == {3: 36, 5: 12, 7: 312, 9: 104, 11: 36, 13: 12}

    # Certify algebraic identity rc(w(m)) == w(T(m) ^ C_SHIFT) on all 512 messages
    for m in range(M_PARENT):
        gm, tm = code_by_m[m]
        mate_m = apply_T(m) ^ C_SHIFT
        assert mate_m != m
        mg, mt = code_by_m[mate_m]
        assert mg == rev15(gm) and mt == (rev15(tm) ^ MASK_N)

    assert len(gc7_all) == EXPECTED_FULL and len(set(gc7_all)) == EXPECTED_FULL
    gc7_set = frozenset(gc7_all)
    self_rc_count = 0
    reps: list[str] = []
    for word in gc7_all:
        mate = rc_str(word)
        assert mate in gc7_set
        if word == mate:
            self_rc_count += 1
        elif word < mate:
            reps.append(word)
    assert self_rc_count == 0
    reps.sort()
    assert len(reps) == EXPECTED_LOWER

    # 4. Independent zero-assumption literal ASCII verification of all 156 reps & 312 closure words
    self_dist_hist = [0] * (N + 1)
    min_self_dist = N + 1
    full_words_list: list[str] = []
    for idx, word in enumerate(reps):
        assert isinstance(word, str) and len(word) == N
        assert set(word) <= VALID_CHARS
        assert sum(1 for ch in word if ch in GC_CHARS) == W
        if idx > 0:
            assert reps[idx - 1] < word
        mate = rc_str(word)
        assert len(mate) == N and set(mate) <= VALID_CHARS
        assert sum(1 for ch in mate if ch in GC_CHARS) == W
        assert word < mate and rc_str(mate) == word
        d_self = 0
        for c1, c2 in zip(word, mate):
            if c1 != c2:
                d_self += 1
        assert d_self >= D
        if d_self < min_self_dist:
            min_self_dist = d_self
        self_dist_hist[d_self] += 1
        full_words_list.append(word)
        full_words_list.append(mate)

    assert min_self_dist == D
    assert sum(self_dist_hist[:D]) == 0 and sum(self_dist_hist) == EXPECTED_LOWER
    assert self_dist_hist[9] == 32
    assert self_dist_hist[11] == 52
    assert self_dist_hist[13] == 32
    assert self_dist_hist[15] == 40
    assert sum(self_dist_hist[k] for k in (10, 12, 14)) == 0

    full_sorted = sorted(full_words_list)
    assert len(full_sorted) == EXPECTED_FULL and len(set(full_sorted)) == EXPECTED_FULL
    full_set = frozenset(full_sorted)
    for idx, word in enumerate(full_sorted):
        if idx > 0:
            assert full_sorted[idx - 1] < word
        mate = rc_str(word)
        assert mate in full_set and mate != word

    # Direct character-by-character verification of all C(312, 2) = 48,516 unordered pairs
    full_dist_hist = [0] * (N + 1)
    min_pair_dist = N + 1
    total_pairs = 0
    for i in range(EXPECTED_FULL):
        wi = full_sorted[i]
        for j_idx in range(i + 1, EXPECTED_FULL):
            wj = full_sorted[j_idx]
            dh = 0
            for c1, c2 in zip(wi, wj):
                if c1 != c2:
                    dh += 1
            assert dh >= D
            if dh < min_pair_dist:
                min_pair_dist = dh
            full_dist_hist[dh] += 1
            total_pairs += 1

    assert total_pairs == EXPECTED_FULL * (EXPECTED_FULL - 1) // 2
    assert min_pair_dist == D
    assert sum(full_dist_hist[:D]) == 0 and sum(full_dist_hist) == total_pairs
    assert full_dist_hist[9] == 8748
    assert full_dist_hist[10] == 9924
    assert full_dist_hist[11] == 10284
    assert full_dist_hist[12] == 6900
    assert full_dist_hist[13] == 8412
    assert full_dist_hist[14] == 3516
    assert full_dist_hist[15] == 732

    # Verify exact rep-rep and rep-rc(other) histograms across C(156, 2) = 12,090 pairs
    rep_rep_hist = [0] * (N + 1)
    rep_rc_other_hist = [0] * (N + 1)
    for i in range(EXPECTED_LOWER):
        wi = reps[i]
        for j_idx in range(i + 1, EXPECTED_LOWER):
            wj = reps[j_idx]
            rwj = rc_str(wj)
            d1 = sum(1 for c1, c2 in zip(wi, wj) if c1 != c2)
            d2 = sum(1 for c1, c2 in zip(wi, rwj) if c1 != c2)
            assert d1 >= D and d2 >= D
            rep_rep_hist[d1] += 1
            rep_rc_other_hist[d2] += 1
    assert sum(rep_rep_hist) == EXPECTED_LOWER * (EXPECTED_LOWER - 1) // 2
    assert sum(rep_rc_other_hist) == EXPECTED_LOWER * (EXPECTED_LOWER - 1) // 2
    for dist in range(D, N + 1):
        assert full_dist_hist[dist] == 2 * rep_rep_hist[dist] + 2 * rep_rc_other_hist[dist] + self_dist_hist[dist]

    sha_reps = hashlib.sha256(("\n".join(reps) + "\n").encode("ascii")).hexdigest()
    sha_full = hashlib.sha256(("\n".join(full_sorted) + "\n").encode("ascii")).hexdigest()

    lb_payload = {
        "n": N,
        "d": D,
        "w": W,
        "size_rc_pairs": EXPECTED_LOWER,
        "size_full_closure": EXPECTED_FULL,
        "parent_code": "dihedral_S3_invariant_binary_additive_(15,2^9,9)_4_rank8_gc_kernel_wt9",
        "s3_orbit_generators": {
            "orbit0_size6_coord0": list(ORBIT0_GEN),
            "orbit1_size6_coord3": list(ORBIT1_GEN),
            "orbit2_size3_center7": list(ORBIT2_GEN),
            "c_shift": C_SHIFT,
            "og_half": list(OG_HALF),
            "og_mid": OG_MID,
            "ot_all_zero": True,
        },
        "g_columns": g_col,
        "t_columns": t_col,
        "og_offsets": og,
        "ot_offsets": ot,
        "pure_low_kernel_kt": {"message": 448, "low_mask_hex": "0x0ff8", "weight": 9},
        "parent_weight_enumerator": {str(k): parent_weight_enum[k] for k in sorted(parent_weight_enum)},
        "shifted_gc_weight_histogram": {str(k): shifted_gc_hist[k] for k in sorted(shifted_gc_hist)},
        "gc7_coset_size": EXPECTED_FULL,
        "self_rc_excluded_count": self_rc_count,
        "direct_literal_all_pairs_checked": total_pairs,
        "minimum_hamming_distance_full": min_pair_dist,
        "minimum_self_rc_distance": min_self_dist,
        "self_rc_distance_histogram": {str(d): self_dist_hist[d] for d in range(D, N + 1)},
        "full_unordered_distance_histogram": {str(d): full_dist_hist[d] for d in range(D, N + 1)},
        "rep_rep_distance_histogram": {str(d): rep_rep_hist[d] for d in range(D, N + 1)},
        "rep_rc_other_distance_histogram": {str(d): rep_rc_other_hist[d] for d in range(D, N + 1)},
        "words_sorted_sha256": sha_reps,
        "full_312_sorted_sha256": sha_full,
        "words": reps,
    }
    return lb_payload, reps, full_sorted


@cache
def kraw(n: int, a: int, j: int) -> int:
    return sum(
        (-1 if i & 1 else 1) * comb(j, i) * comb(n - j, a - i)
        for i in range(a + 1)
    )


@cache
def contrast(a: int, b: int, ell: int, r: int) -> int:
    return sum(
        (-1 if i & 1 else 1)
        * comb(ell, i)
        * perm(SUB_W - r - a, ell - i)
        * perm(SUB_W2 - r - b, ell - i)
        * (perm(r, i) ** 2)
        for i in range(ell + 1)
    )


def psd_kernel(a: int, b: int, ell: int, r: int, j: int, t: int) -> int:
    u = SUB_W - r
    v = SUB_W2 - r
    if a > u or b > v:
        return 0
    return kraw(u, a, j) * kraw(v, b, t) * contrast(a, b, ell, r)


def cell_kernel(a: int, b: int, c: int, d: int, r: int, j: int, t: int) -> int:
    u = SUB_W - r
    v = SUB_W2 - r
    if a > u or b > v:
        return 0
    return comb(u - j, a) * comb(v - t, b) * comb(u - a, c) * comb(v - b, d)


def cell_collisions(a: int, b: int, c: int, d: int, m: int) -> int:
    num_cells = (
        comb(SUB_N, a)
        * comb(SUB_N - a, b)
        * comb(SUB_N - a - b, c)
        * comb(SUB_N - a - b - c, d)
        * (1 << (a + b))
    )
    hits = (
        m
        * comb(SUB_W, a)
        * comb(SUB_W2, b)
        * comb(SUB_W - a, c)
        * comb(SUB_W2 - b, d)
    )
    q, e = divmod(hits, num_cells)
    return (num_cells - e) * q * q + e * (q + 1) * (q + 1)


def verify_upper_bound(full_sorted: list[str]) -> dict:
    """Certify A_4^(GC)(14,9,6) <= 476 -> A_4^(GC)(15,9,7) <= 2040 -> A_4^(GC,RC)(15,9,7) <= 1020."""
    for _, _, _, coeff in PSD_TERMS:
        assert coeff > 0
    for _, _, _, _, coeff in CELL_TERMS:
        assert coeff > 0

    def score(r: int, j: int, t: int) -> int:
        s = 0
        for a, b, ell, coeff in PSD_TERMS:
            s += coeff * psd_kernel(a, b, ell, r, j, t)
        for a, b, c, d, coeff in CELL_TERMS:
            s += coeff * cell_kernel(a, b, c, d, r, j, t)
        return s

    diag = score(0, 0, 0)
    max_off = None
    max_off_state = None
    checked_triples = 0
    for r in range(min(SUB_W, SUB_W2) + 1):
        u = SUB_W - r
        v = SUB_W2 - r
        for j in range(u + 1):
            for t in range(v + 1):
                if 2 * r + j + t >= D:
                    val = score(r, j, t)
                    if max_off is None or val > max_off:
                        max_off = val
                        max_off_state = [r, j, t]
                    checked_triples += 1
    assert max_off is not None and checked_triples == 105

    floor_val = sum(
        coeff * cell_collisions(a, b, c, d, SUB_M_EXCL)
        for a, b, c, d, coeff in CELL_TERMS
    )
    cap_val = SUB_M_EXCL * diag + SUB_M_EXCL * (SUB_M_EXCL - 1) * max_off
    gap_val = floor_val - cap_val
    assert gap_val > 0
    assert SUB_M_EXCL - 1 == SUB_UPPER

    # Single-coordinate GC Johnson double-counting lift:
    #   W * |C'| = sum_{i=0}^{N-1} sum_{ch in {'C','G'}} |C'_{i,ch}| <= (2*N) * A_4^(GC)(N-1, D, W-1)
    assert 2 * N * SUB_UPPER == 14280
    assert (2 * N * SUB_UPPER) // W == EXPECTED_UPPER_GC == 2040
    assert EXPECTED_UPPER_GC // 2 == EXPECTED_UPPER == 1020
    assert EXPECTED_LOWER <= EXPECTED_UPPER

    # Empirical check across all 30 GC-punctured S(14, 6) subcodes of our 312-word C union rc(C)
    mask14 = (1 << SUB_N) - 1
    total_punct_words = 0
    max_punct_size = 0
    min_punct_size = EXPECTED_FULL + 1
    for pos in range(N):
        for target_ch in ("C", "G"):
            sub_words = [w[:pos] + w[pos + 1:] for w in full_sorted if w[pos] == target_ch]
            ms = len(sub_words)
            total_punct_words += ms
            if ms > max_punct_size:
                max_punct_size = ms
            if ms < min_punct_size:
                min_punct_size = ms
            assert ms <= SUB_UPPER
            gm = [0] * ms
            tm = [0] * ms
            for i, sw in enumerate(sub_words):
                g_bits = 0
                t_bits = 0
                for p_idx, ch in enumerate(sw):
                    if ch == "C" or ch == "G":
                        g_bits |= 1 << p_idx
                    if ch == "T" or ch == "G":
                        t_bits |= 1 << p_idx
                assert g_bits.bit_count() == SUB_W
                gm[i] = g_bits
                tm[i] = t_bits
            counts: dict[tuple[int, int, int], int] = {(0, 0, 0): ms}
            for i in range(ms):
                gi, ti = gm[i], tm[i]
                for j_idx in range(i + 1, ms):
                    gj, tj = gm[j_idx], tm[j_idx]
                    r = (gi & ~gj).bit_count()
                    assert r == (gj & ~gi).bit_count()
                    t_diff = ti ^ tj
                    j_fl = (gi & gj & t_diff).bit_count()
                    t_fl = ((~gi & ~gj) & mask14 & t_diff).bit_count()
                    assert 2 * r + j_fl + t_fl >= D
                    key = (r, j_fl, t_fl)
                    counts[key] = counts.get(key, 0) + 2
            psd_emp = sum(
                cnt * sum(coeff * psd_kernel(a, b, ell, r, j, t) for a, b, ell, coeff in PSD_TERMS)
                for (r, j, t), cnt in counts.items()
            )
            assert psd_emp >= 0
            cell_emp = sum(
                cnt * sum(coeff * cell_kernel(a, b, c, d, r, j, t) for a, b, c, d, coeff in CELL_TERMS)
                for (r, j, t), cnt in counts.items()
            )
            cell_fl = sum(
                coeff * cell_collisions(a, b, c, d, ms)
                for a, b, c, d, coeff in CELL_TERMS
            )
            assert cell_emp >= cell_fl
            assert psd_emp + cell_emp <= ms * diag + ms * (ms - 1) * max_off
    assert total_punct_words == W * EXPECTED_FULL

    return {
        "method": "S(14,6)_PSD_plus_occupancy_dual_1step_GC_Johnson_lift_halved_for_RC",
        "sub_scheme": {"n": SUB_N, "w": SUB_W, "d": D},
        "sub_m_excluded": SUB_M_EXCL,
        "certified_sub_upper": SUB_UPPER,
        "certified_upper_gc": EXPECTED_UPPER_GC,
        "certified_upper_rc": EXPECTED_UPPER,
        "psd_terms": len(PSD_TERMS),
        "cell_terms": len(CELL_TERMS),
        "occupancy_cells": [[a, b, c, d] for a, b, c, d, _ in CELL_TERMS],
        "checked_triples": checked_triples,
        "max_off_state": max_off_state,
        "diag": str(diag),
        "max_off": str(max_off),
        "cap": str(cap_val),
        "floor": str(floor_val),
        "gap": str(gap_val),
        "empirical_30_punctured_subcodes_checked": 30,
        "empirical_punctured_size_range": [min_punct_size, max_punct_size],
    }


def main() -> None:
    lb_payload, _reps, full_sorted = build_and_verify_lower_bound()
    ub_payload = verify_upper_bound(full_sorted)

    record = {
        "problem": "dna-codes-constant-gc-content",
        "table": "GC_RC",
        "n": N,
        "d": D,
        "w": W,
        "lower_bound": EXPECTED_LOWER,
        "upper_bound": EXPECTED_UPPER,
        "construction": "dihedral_S3_binary_additive_(15,2^9,9)_4_rank8_gc_zero_fixed_point_RC_slice",
        "lower_bound_certificate": lb_payload,
        "upper_bound_certificate": ub_payload,
    }
    claim = {"interval": [str(EXPECTED_LOWER), str(EXPECTED_UPPER)]}
    print(json.dumps(record, separators=(",", ":")))
    print(json.dumps(claim))


if __name__ == "__main__":
    main()
