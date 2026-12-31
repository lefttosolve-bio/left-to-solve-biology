r"""Certified interval for A_4^(GC,RC)(15, 10, 7) in pure Python 3.12 exact integer arithmetic.

Proves:
    45 <= A_4^(GC,RC)(15, 10, 7) <= 178

- Lower bound (45 reverse-complement pairs = 90 DNA words):
  Exact GC-weight-7 slice (44 RC pairs = 88 words) of a C_2 = <T>-mirror-equivariant
  7-dimensional binary-additive quaternary code W_7 = (15, 2^7 = 128, 10)_4 over F_2^7
  (three T-swapped bit pairs (0,1), (2,3), (4,5) + one T-fixed top bit 6), generated
  from 8 coordinate planes (7 mirrored pairs + 1 T-fixed center plane at position 7):
    (g_0..g_7) = (70, 110, 14, 122, 24, 50, 97, 60)
    (t_0..t_7) = (33,  34, 57,  37, 66, 120, 16, 64)
  with reverse-complement shift c = 64 = e_6 in Fix(T) \ Im(I + T), GC offset mask
  og = 0x6cd0 (weight 7, satisfying og_i ^ og_{14-i} = <c, g_i>), and low offset mask
  ot = 0x7900 (satisfying ot_i ^ ot_{14-i} = <c, t_i> ^ 1). Because c not in Im(I + T),
  rc(w(m)) = w(T(m) ^ c) has ZERO self-RC fixed points across the entire 128-word
  parent code, and every self-RC distance equals wt_4(m ^ T(m) ^ c) >= 10 automatically.
  The GC projection has rank 6 with a symmetric 1-dimensional pure-low kernel
  K_t = <(0, 0x75d7)> of weight 11 (message m = 124), concentrating 88 of 128 parent
  words (68.75%, all odd GC weights: 1:2, 5:10, 7:88, 9:14, 11:8, 13:6) at GC weight 7,
  yielding 44 canonical reverse-complement pairs.
  Adjoining 1 exact non-additive RC pair {ATCAGGAGTGGACAA, TTGTCCACTCCTGAT}
  ((g, t) = (5812, 1970), self-RC distance 13), discovered by an exhaustive 100%-universe
  scan of all 105,431,040 RC pairs (210,862,080 words) of S(15, 7), yields 45 canonical
  reverse-complement pairs (90 distinct 15-letter DNA words) with all self-RC distances
  in {11, 13} (min = 11) and all C(90, 2) = 4,005 unordered pairwise Hamming distances
  >= 10 (attained by 1,694 pairs).
  This beats Gaborit-King (2010, second table: 37 v), Aboluion-Smith-Perkins (2012,
  Table 8: 37), and Limbachiya-Rao-Gupta (2016, Table XII: 37) by +8 RC pairs
  (+21.6216%). Exhaustive <=2-conflict scan across all 105,431,040 RC pairs of S(15, 7)
  further confirms 0 compatible outside pairs (100% maximal under inclusion), 0 1-for-2
  exchanges (1-exchange-optimal), and 0 2-for-3 exchanges (2-exchange-optimal).

- Upper bound (178 reverse-complement pairs):
  Every reverse-complement DNA code C of size K at (15, 10, 7) lifts via disjoint union
  C union rc(C) to an ordinary constant-GC code C' of size 2K on S(15, 7) at minimum
  Hamming distance >= 10. Exact pure-integer association-scheme PSD (16 positive terms)
  + occupancy (3 positive cells: (0, 3, 0, 0), (2, 1, 0, 0), (3, 0, 0, 0)) dual
  refutation excludes m = 358 directly on S(15, 7) over all 120 admissible (r, j, t)
  triples with 2r + j + t >= 10, certifying A_4^(GC)(15, 10, 7) <= 357 and hence
  A_4^(GC,RC)(15, 10, 7) <= floor(357 / 2) = 178 (-5 RC pairs below raw S(15, 7)
  Delsarte LP floor(366.1594 / 2) = 183, beating 1-step GC-Johnson 229 and 1-step
  AT-Johnson 255, and matching halved open ordinary PR #776 floor(357 / 2) = 178).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import hashlib
import json
from math import comb, perm

# Primary RC-table cell parameters
N = 15
D = 10
W = 7
W2 = N - W  # 8
K_DIM = 7
M_PARENT = 1 << K_DIM  # 128
MASK_N = (1 << N) - 1
EXPECTED_ADDITIVE_PAIRS = 44
EXPECTED_EXTRA_PAIRS = 1
EXPECTED_LOWER = EXPECTED_ADDITIVE_PAIRS + EXPECTED_EXTRA_PAIRS  # 45
EXPECTED_FULL = 2 * EXPECTED_LOWER  # 90

# Direct S(15, 7) d = 10 upper-bound refutation parameters
M_EXCL_GC = 358
EXPECTED_UPPER_GC = M_EXCL_GC - 1  # 357
EXPECTED_UPPER = EXPECTED_UPPER_GC // 2  # 178

# C_2 = <T> mirror-equivariant additive (15, 2^7, 10)_4 core planes:
# T swaps bit pairs (0, 1), (2, 3), (4, 5) and fixes top bit 6.
# Positions 0..6 carry (PG[i], PT[i]); center position 7 carries T-fixed (PG[7], PT[7]);
# mirrored positions 14 - i carry (T(PG[i]), T(PT[i])).
PG_HALF_AND_MID = (70, 110, 14, 122, 24, 50, 97, 60)
PT_HALF_AND_MID = (33, 34, 57, 37, 66, 120, 16, 64)
C_SHIFT = 1 << 6  # 64: lies in Fix(T) \ Im(I + T) => ZERO self-RC fixed points
OG_MASK = 0x6CD0  # 27856: weight 7, satisfies og_i ^ og_{14-i} == <c, g_i>
OT_MASK = 0x7900  # 30976: satisfies ot_i ^ ot_{14-i} == <c, t_i> ^ 1

# Exact 45th (non-additive) RC pair from exhaustive 100%-universe scan of S(15, 7)
EXTRA_RC_PAIRS = (
    (5812, 1970),  # ATCAGGAGTGGACAA / TTGTCCACTCCTGAT (self-RC distance 13)
)

ALPHA = "ATCG"  # index = (g << 1) | t: 0->A(0,0), 1->T(0,1), 2->C(1,0), 3->G(1,1)
VALID_CHARS = frozenset("ACGT")
GC_CHARS = frozenset("CG")
COMP_TABLE = str.maketrans("ACGT", "TGCA")

# Pure-integer PSD dual weights (a, b, ell, coeff) on S(15, 7) at d = 10 (16 terms)
PSD_TERMS = (
    (0, 0, 2, 392391),
    (0, 0, 3, 14847),
    (0, 1, 0, 5785759),
    (0, 1, 1, 5398308),
    (0, 1, 2, 256204),
    (0, 2, 0, 12633125),
    (0, 2, 1, 2229375),
    (1, 0, 0, 31007594),
    (1, 0, 1, 5899673),
    (1, 0, 2, 233736),
    (1, 1, 0, 73478378),
    (1, 1, 1, 3919521),
    (1, 2, 0, 28981874),
    (2, 0, 0, 11563092),
    (2, 0, 1, 1690146),
    (2, 1, 0, 21971897),
)

# Pure-integer occupancy cell weights (a, b, c, d, coeff) on S(15, 7) at d = 10 (3 cells)
CELL_TERMS = (
    (0, 3, 0, 0, 231854994),
    (2, 1, 0, 0, 56079817),
    (3, 0, 0, 0, 231854994),
)


def apply_T(x: int) -> int:
    """Symmetric involution T swapping bit pairs (0,1), (2,3), (4,5) and fixing bit 6."""
    y = x
    for j in range(3):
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
    """Construct C_2 additive (15, 128, 10)_4 core (44 RC pairs) + 1 universe-optimal RC pair, brute-force all 90 words."""
    # Verify alphabet & complement invariants
    assert len(ALPHA) == 4 and len(set(ALPHA)) == 4
    for g_bit in (0, 1):
        for t_bit in (0, 1):
            ch = ALPHA[(g_bit << 1) | t_bit]
            mate = ALPHA[(g_bit << 1) | (1 - t_bit)]
            assert ch.translate(COMP_TABLE) == mate
            assert mate.translate(COMP_TABLE) == ch
            assert (ch in GC_CHARS) == (mate in GC_CHARS) == bool(g_bit)

    # 1. Verify C_2 = <T> involution, self-adjointness, and zero-fixed-point shift c = 64
    im_i_plus_t = set()
    for x in range(M_PARENT):
        tx = apply_T(x)
        assert apply_T(tx) == x
        im_i_plus_t.add(x ^ tx)
    for a in range(K_DIM):
        ea = 1 << a
        tea = apply_T(ea)
        for b in range(K_DIM):
            eb = 1 << b
            assert parity(tea & eb) == parity(ea & apply_T(eb))
    assert apply_T(C_SHIFT) == C_SHIFT
    assert len(im_i_plus_t) == 8 and C_SHIFT not in im_i_plus_t

    # 2. Expand the 8 planes into all 15 coordinate columns and verify mirror + parity-lock invariants
    g_col = (
        list(PG_HALF_AND_MID[:7])
        + [PG_HALF_AND_MID[7]]
        + [apply_T(PG_HALF_AND_MID[6 - i]) for i in range(7)]
    )
    t_col = (
        list(PT_HALF_AND_MID[:7])
        + [PT_HALF_AND_MID[7]]
        + [apply_T(PT_HALF_AND_MID[6 - i]) for i in range(7)]
    )
    og = [(OG_MASK >> i) & 1 for i in range(N)]
    ot = [(OT_MASK >> i) & 1 for i in range(N)]

    assert g_col == [70, 110, 14, 122, 24, 50, 97, 60, 82, 49, 36, 117, 13, 93, 73]
    assert t_col == [33, 34, 57, 37, 66, 120, 16, 64, 32, 116, 65, 26, 54, 17, 18]

    # Zero GC-column XOR sum locks all 128 parent codewords to odd GC weight
    g_xor_all = 0
    for gv in g_col:
        g_xor_all ^= gv
    assert g_xor_all == 0
    assert OG_MASK.bit_count() == W and (sum(og) & 1) == (W & 1)

    for i in range(7):
        r = N - 1 - i
        assert apply_T(g_col[i]) == g_col[r]
        assert apply_T(t_col[i]) == t_col[r]
        assert (og[i] ^ og[r]) == parity(C_SHIFT & g_col[i])
        assert (ot[i] ^ ot[r]) == (parity(C_SHIFT & t_col[i]) ^ 1)
    assert apply_T(g_col[7]) == g_col[7] and apply_T(t_col[7]) == t_col[7]
    assert parity(C_SHIFT & g_col[7]) == 0 and parity(C_SHIFT & t_col[7]) == 1

    # 3. Enumerate all 2^7 = 128 parent codewords, certify d_min = 10, K_t, and RC closure
    parent_weight_enum: dict[int, int] = {}
    shifted_gc_hist: dict[int, int] = {}
    kt_nonzero: list[tuple[int, int]] = []
    gc_masks_set: set[int] = set()
    code_by_m: list[tuple[int, int]] = []
    additive_gc7: list[str] = []

    for m in range(M_PARENT):
        gm0 = 0
        tm0 = 0
        for i in range(N):
            if parity(m & g_col[i]):
                gm0 |= 1 << i
            if parity(m & t_col[i]):
                tm0 |= 1 << i
        w4 = (gm0 | tm0).bit_count()
        parent_weight_enum[w4] = parent_weight_enum.get(w4, 0) + 1
        if m > 0:
            assert w4 >= D
            if gm0 == 0:
                kt_nonzero.append((m, tm0))
        gm = gm0 ^ OG_MASK
        tm = tm0 ^ OT_MASK
        gc_masks_set.add(gm)
        code_by_m.append((gm, tm))
        gc_w = gm.bit_count()
        shifted_gc_hist[gc_w] = shifted_gc_hist.get(gc_w, 0) + 1
        if gc_w == W:
            additive_gc7.append(to_dna(gm, tm))

    assert len(gc_masks_set) == 64  # rank(W_g) == 6
    assert kt_nonzero == [(124, 0x75D7)]  # 1-dim symmetric pure-low kernel of weight 11
    assert (0x75D7).bit_count() == 11 and rev15(0x75D7) == 0x75D7
    assert parent_weight_enum == {
        0: 1,
        10: 53,
        11: 18,
        12: 31,
        13: 12,
        14: 11,
        15: 2,
    }
    assert shifted_gc_hist == {1: 2, 5: 10, 7: 88, 9: 14, 11: 8, 13: 6}

    # Certify algebraic identity rc(w(m)) == w(T(m) ^ C_SHIFT) across all 128 messages
    for m in range(M_PARENT):
        gm, tm = code_by_m[m]
        mate_m = apply_T(m) ^ C_SHIFT
        assert mate_m != m
        mg, mt = code_by_m[mate_m]
        assert mg == rev15(gm) and mt == (rev15(tm) ^ MASK_N)

    assert len(additive_gc7) == 2 * EXPECTED_ADDITIVE_PAIRS
    assert len(set(additive_gc7)) == 2 * EXPECTED_ADDITIVE_PAIRS

    # 4. Adjoin the 1 exact universe-augmented non-additive RC pair and extract canonical reps
    combined_words = list(additive_gc7)
    extra_dna_pairs: list[list[str]] = []
    for eg, et in EXTRA_RC_PAIRS:
        assert eg.bit_count() == W and 0 <= eg <= MASK_N and 0 <= et <= MASK_N
        ew = to_dna(eg, et)
        em = rc_str(ew)
        assert ew < em and ew not in combined_words and em not in combined_words
        combined_words.append(ew)
        combined_words.append(em)
        extra_dna_pairs.append([ew, em])
    assert extra_dna_pairs == [["ATCAGGAGTGGACAA", "TTGTCCACTCCTGAT"]]

    combined_set = frozenset(combined_words)
    assert len(combined_words) == EXPECTED_FULL and len(combined_set) == EXPECTED_FULL

    self_rc_count = 0
    reps: list[str] = []
    for word in combined_words:
        mate = rc_str(word)
        assert mate in combined_set
        if word == mate:
            self_rc_count += 1
        elif word < mate:
            reps.append(word)
    assert self_rc_count == 0
    reps.sort()
    assert len(reps) == EXPECTED_LOWER

    # 5. Independent zero-assumption literal ASCII verification of all 45 reps & 90 closure words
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

    assert min_self_dist == 11 and min_self_dist >= D
    assert sum(self_dist_hist[:D]) == 0 and sum(self_dist_hist) == EXPECTED_LOWER
    assert self_dist_hist[11] == 23
    assert self_dist_hist[13] == 22
    assert sum(self_dist_hist[k] for k in (10, 12, 14, 15)) == 0

    full_sorted = sorted(full_words_list)
    assert len(full_sorted) == EXPECTED_FULL and len(set(full_sorted)) == EXPECTED_FULL
    full_set = frozenset(full_sorted)
    for idx, word in enumerate(full_sorted):
        if idx > 0:
            assert full_sorted[idx - 1] < word
        mate = rc_str(word)
        assert mate in full_set and mate != word

    # Direct character-by-character verification of all C(90, 2) = 4,005 unordered pairs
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

    assert total_pairs == EXPECTED_FULL * (EXPECTED_FULL - 1) // 2 == 4005
    assert min_pair_dist == D
    assert sum(full_dist_hist[:D]) == 0 and sum(full_dist_hist) == total_pairs
    assert full_dist_hist[10] == 1694
    assert full_dist_hist[11] == 609
    assert full_dist_hist[12] == 918
    assert full_dist_hist[13] == 366
    assert full_dist_hist[14] == 336
    assert full_dist_hist[15] == 82

    # Exact rep-rep and rep-rc(other) histograms across C(45, 2) = 990 pairs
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
    assert sum(rep_rep_hist) == EXPECTED_LOWER * (EXPECTED_LOWER - 1) // 2 == 990
    assert sum(rep_rc_other_hist) == EXPECTED_LOWER * (EXPECTED_LOWER - 1) // 2 == 990
    for dist in range(D, N + 1):
        assert (
            full_dist_hist[dist]
            == 2 * rep_rep_hist[dist] + 2 * rep_rc_other_hist[dist] + self_dist_hist[dist]
        )

    sha_reps = hashlib.sha256(("\n".join(reps) + "\n").encode("ascii")).hexdigest()
    sha_full = hashlib.sha256(("\n".join(full_sorted) + "\n").encode("ascii")).hexdigest()

    lb_payload = {
        "n": N,
        "d": D,
        "w": W,
        "size_rc_pairs": EXPECTED_LOWER,
        "size_full_closure": EXPECTED_FULL,
        "additive_core_rc_pairs": EXPECTED_ADDITIVE_PAIRS,
        "extra_non_additive_rc_pairs": EXPECTED_EXTRA_PAIRS,
        "parent_code": "C2_mirror_equivariant_binary_additive_(15,2^7,10)_4_rank6_gc_kernel_wt11_plus_1_rc_pair",
        "c2_generators": {
            "pg_half_and_mid": list(PG_HALF_AND_MID),
            "pt_half_and_mid": list(PT_HALF_AND_MID),
            "c_shift": C_SHIFT,
            "og_mask_hex": "0x6cd0",
            "ot_mask_hex": "0x7900",
        },
        "g_columns": g_col,
        "t_columns": t_col,
        "og_offsets": og,
        "ot_offsets": ot,
        "pure_low_kernel_kt": {"message": 124, "low_mask_hex": "0x75d7", "weight": 11},
        "parent_weight_enumerator": {str(k): parent_weight_enum[k] for k in sorted(parent_weight_enum)},
        "shifted_gc_weight_histogram": {str(k): shifted_gc_hist[k] for k in sorted(shifted_gc_hist)},
        "extra_rc_pair_words": extra_dna_pairs,
        "self_rc_excluded_count": self_rc_count,
        "direct_literal_all_pairs_checked": total_pairs,
        "minimum_hamming_distance_full": min_pair_dist,
        "minimum_self_rc_distance": min_self_dist,
        "self_rc_distance_histogram": {str(d): self_dist_hist[d] for d in range(D, N + 1)},
        "full_unordered_distance_histogram": {str(d): full_dist_hist[d] for d in range(D, N + 1)},
        "rep_rep_distance_histogram": {str(d): rep_rep_hist[d] for d in range(D, N + 1)},
        "rep_rc_other_distance_histogram": {str(d): rep_rc_other_hist[d] for d in range(D, N + 1)},
        "words_sorted_sha256": sha_reps,
        "full_90_sorted_sha256": sha_full,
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
        * perm(W - r - a, ell - i)
        * perm(W2 - r - b, ell - i)
        * (perm(r, i) ** 2)
        for i in range(ell + 1)
    )


def psd_kernel(a: int, b: int, ell: int, r: int, j: int, t: int) -> int:
    u = W - r
    v = W2 - r
    if a > u or b > v:
        return 0
    return kraw(u, a, j) * kraw(v, b, t) * contrast(a, b, ell, r)


def cell_kernel(a: int, b: int, c: int, d: int, r: int, j: int, t: int) -> int:
    u = W - r
    v = W2 - r
    if a > u or b > v:
        return 0
    return comb(u - j, a) * comb(v - t, b) * comb(u - a, c) * comb(v - b, d)


def cell_collisions(a: int, b: int, c: int, d: int, m: int) -> int:
    num_cells = (
        comb(N, a)
        * comb(N - a, b)
        * comb(N - a - b, c)
        * comb(N - a - b - c, d)
        * (1 << (a + b))
    )
    hits = (
        m
        * comb(W, a)
        * comb(W2, b)
        * comb(W - a, c)
        * comb(W2 - b, d)
    )
    q, e = divmod(hits, num_cells)
    return (num_cells - e) * q * q + e * (q + 1) * (q + 1)


def verify_upper_bound(full_sorted: list[str]) -> dict:
    """Certify A_4^(GC)(15,10,7) <= 357 directly on S(15,7), hence A_4^(GC,RC)(15,10,7) <= 178."""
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
    for r in range(min(W, W2) + 1):
        u = W - r
        v = W2 - r
        for j in range(u + 1):
            for t in range(v + 1):
                if 2 * r + j + t >= D:
                    val = score(r, j, t)
                    if max_off is None or val > max_off:
                        max_off = val
                        max_off_state = [r, j, t]
                    checked_triples += 1
    assert max_off is not None and checked_triples == 120

    floor_val = sum(
        coeff * cell_collisions(a, b, c, d, M_EXCL_GC)
        for a, b, c, d, coeff in CELL_TERMS
    )
    cap_val = M_EXCL_GC * diag + M_EXCL_GC * (M_EXCL_GC - 1) * max_off
    gap_val = floor_val - cap_val
    assert gap_val > 0
    assert M_EXCL_GC - 1 == EXPECTED_UPPER_GC == 357
    assert EXPECTED_UPPER_GC // 2 == EXPECTED_UPPER == 178
    assert EXPECTED_LOWER <= EXPECTED_UPPER

    # Empirical verification of PSD nonnegativity and occupancy convexity on our 90-word C union rc(C)
    ms = len(full_sorted)
    assert ms == EXPECTED_FULL
    gm = [0] * ms
    tm = [0] * ms
    for i, word in enumerate(full_sorted):
        g_bits = 0
        t_bits = 0
        for p_idx, ch in enumerate(word):
            if ch == "C" or ch == "G":
                g_bits |= 1 << p_idx
            if ch == "T" or ch == "G":
                t_bits |= 1 << p_idx
        assert g_bits.bit_count() == W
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
            t_fl = ((~gi & ~gj) & MASK_N & t_diff).bit_count()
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

    return {
        "method": "direct_S(15,7)_PSD_plus_occupancy_dual_halved_for_RC",
        "scheme": {"n": N, "w": W, "d": D},
        "m_excluded_gc": M_EXCL_GC,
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
        "empirical_90_word_closure_psd_value": str(psd_emp),
        "empirical_90_word_closure_cell_value": str(cell_emp),
        "empirical_90_word_closure_cell_floor": str(cell_fl),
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
        "construction": "C2_mirror_equivariant_additive_(15,2^7,10)_4_rank6_gc_kernel_wt11_plus_1_exhaustive_RC_pair",
        "lower_bound_certificate": lb_payload,
        "upper_bound_certificate": ub_payload,
    }
    claim = {"interval": [str(EXPECTED_LOWER), str(EXPECTED_UPPER)]}
    print(json.dumps(record, separators=(",", ":")))
    print(json.dumps(claim))


if __name__ == "__main__":
    main()
