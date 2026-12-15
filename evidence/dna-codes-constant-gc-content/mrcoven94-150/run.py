"""Certified interval for A_4^(GC,RC)(20, 14, 10) in pure Python 3.12 exact integer arithmetic.

Proves:
    54 <= A_4^(GC,RC)(20, 14, 10) <= 184

- Lower bound (54 reverse-complement pairs = 108 DNA words):
  Exact GC-weight-10, self-RC-free slice of the reverse-complement-closed coset
  (sg, st) + W_7 of a new bit-reversal-invariant 7-dimensional binary-additive
  quaternary code W_7 = (20, 2^7, 14)_4 over the GC-indicator space
  RM(1, 4) x A2_swap (p = 1 symmetric generator, q = 3 swapped pairs).
  The outer 16 coordinates carry first-order Reed-Muller RM(1, 4) = [16, 5, 8]_2
  under the fixed-point-free affine involution T(a, b, c, d) = (a^1, b, d, c),
  and the inner 4 coordinates (8..11) carry A2_swap = <{8, 9}, {10, 11}>.
  The parent 128-word code W_7 is completely defined by four 20-bit integers
  (f_sym = 0xbb0dd, f_pair = [0xe85b5, 0x23754, 0xefcc8]), has all-even
  quaternary weight enumerator
      A_0 = 1, A_14 = 76, A_16 = 33, A_18 = 16, A_20 = 2,
  and its shifted coset (sg = 0x00600, st = 0xffc00) + W_7 has GC-weight
  distribution (GC 2: 4, GC 10: 120, GC 18: 4) — 93.75% GC-10 yield.
  All 120 GC-10 words are closed under reverse complement; excluding the 12
  self-reverse-complement words (w == rc(w)) partitions the remaining 108 DNA
  words into 54 canonical reverse-complement pairs with all pairwise and
  self-RC Hamming distances in {14, 16, 18, 20}.
  This beats Gaborit-King (2010, second table), Aboluion-Smith-Perkins (2012,
  Tables 8-9), and Limbachiya-Rao-Gupta (2016, Table XIII) (all 33) by +21
  reverse-complement pairs (+63.6364%), while matching the 108-word ordinary
  constant-GC size of open PR #766 (mrcoven94-79) with full RC closure.
  Every one of the C(108, 2) = 5,778 unordered pairs in C union rc(C) and all
  54 self-RC pairs (w, rc(w)) are directly verified character-by-character on
  the literal 20-char ASCII strings, and all 54 sorted canonical representatives
  are emitted verbatim in stdout.

- Upper bound (184 reverse-complement pairs):
  Every reverse-complement DNA code C of size K at (20, 14, 10) lifts via
  disjoint union C union rc(C) to an ordinary constant-GC code of size 2K on
  S(20, 10) with minimum distance >= 14. Exact pure-integer association-scheme
  PSD (10 symmetrized / 16 unsymmetrized terms) + occupancy (2 symmetrized /
  4 unsymmetrized cells: (3, 0, 0, 0), (0, 3, 0, 0), (2, 0, 1, 0), (0, 2, 0, 1))
  dual refutation excludes m = 369 on S(20, 10) over all 218 unsymmetrized
  (r, j, t) triples with 2r + j + t >= 14, proving A_4^(GC)(20, 14, 10) <= 368
  and hence A_4^(GC,RC)(20, 14, 10) <= floor(368 / 2) = 184 (cutting -2 RC
  pairs below raw Delsarte LP 186, -24 below 1-step GC Johnson lifting 208,
  and -18 below 2-step GC Johnson lifting 202).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import hashlib
import json
from math import comb, perm

# Primary RC-table cell parameters
N = 20
D = 14
W = 10
MASK_N = (1 << N) - 1
EXPECTED_LOWER = 54
EXPECTED_FULL = 2 * EXPECTED_LOWER
EXPECTED_UPPER_GC = 368
EXPECTED_UPPER = EXPECTED_UPPER_GC // 2
M_EXCL = EXPECTED_UPPER_GC + 1

# Exact 4-integer definition of the rev-equivariant t-map f: W_g -> F_2^20
# on RM(1, 4) x A2_swap (p = 1 symmetric generator, q = 3 swapped pairs)
F_SYM = (0xBB0DD,)
F_PAIR = (0xE85B5, 0x23754, 0xEFCC8)
SG_SHIFT = (1 << 9) | (1 << 10)  # 0x00600 (rev-symmetric, GC weight 2 on middle 4 bits)
ST_SHIFT = 0xFFC00               # st ^ rev(st) ^ MASK_N == 0

ALPHA = "ATCG"  # index = (g << 1) | t: 0->A(0,0), 1->T(0,1), 2->C(1,0), 3->G(1,1)
VALID_CHARS = frozenset("ACGT")
GC_CHARS = frozenset("CG")
COMP_TABLE = str.maketrans("ACGT", "TGCA")

# Symmetrized (a >= b) pure-integer PSD dual weights (a, b, ell, coeff) on S(20, 10) at d = 14
PSD_SYM = (
    (0, 0, 2, 92687),
    (0, 0, 3, 1366),
    (1, 0, 0, 22576171),
    (1, 0, 1, 2124259),
    (1, 0, 2, 35081),
    (1, 1, 0, 40466721),
    (1, 1, 1, 899260),
    (2, 0, 0, 7593755),
    (2, 0, 1, 371569),
    (2, 1, 0, 8093344),
)

# Symmetrized pure-integer occupancy cell weights (a, b, c, d, coeff)
CELL_SYM = (
    (3, 0, 0, 0, 64746754),
    (2, 0, 1, 0, 5620378),
)


def rev20(x: int) -> int:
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


def build_and_verify_lower_bound() -> tuple[dict, list[str], dict[tuple[int, int, int], int]]:
    """Construct RM(1,4) x A2_swap W_7, extract 54 RC pairs, and brute-force certify all 108 words."""
    # Verify alphabet & complement mapping invariants
    assert len(ALPHA) == 4 and len(set(ALPHA)) == 4
    for g_bit in (0, 1):
        for t_bit in (0, 1):
            ch = ALPHA[(g_bit << 1) | t_bit]
            mate = ALPHA[(g_bit << 1) | (1 - t_bit)]
            assert ch.translate(COMP_TABLE) == mate
            assert mate.translate(COMP_TABLE) == ch
            assert (ch in GC_CHARS) == (mate in GC_CHARS) == bool(g_bit)

    # 1. Construct outer RM(1, 4) generators under T(a, b, c, d) = (a^1, b, d, c)
    #    Bits 0..7 index (a=0, b, c, d); bits 19..12 index T(0, b, c, d) = (1, b, d, c).
    mb = 0
    ma = 0
    mc = 0
    for i in range(8):
        b_bit = (i >> 2) & 1
        c_bit = (i >> 1) & 1
        d_bit = i & 1
        li = i
        ri = N - 1 - i
        if b_bit:
            mb |= (1 << li) | (1 << ri)
        ma |= 1 << li
        if c_bit:
            mc |= 1 << li
        if d_bit:
            mc |= 1 << ri

    sym_g = (mb,)
    pair_g = (ma, mc, (1 << 8) | (1 << 9))

    # Verify exact bit-reversal symmetry invariants of generators and coset shifts
    assert sym_g[0] == 0x0F0F0 and rev20(sym_g[0]) == sym_g[0]
    assert F_SYM[0] == 0xBB0DD and rev20(F_SYM[0]) == F_SYM[0]
    assert SG_SHIFT == 0x00600 and rev20(SG_SHIFT) == SG_SHIFT
    assert ST_SHIFT == 0xFFC00 and (rev20(ST_SHIFT) ^ MASK_N) == ST_SHIFT
    for g_val in pair_g:
        assert 0 < g_val <= MASK_N and rev20(g_val) != g_val
    for t_val in F_PAIR:
        assert 0 <= t_val <= MASK_N

    g_basis = (
        sym_g[0],
        pair_g[0],
        rev20(pair_g[0]),
        pair_g[1],
        rev20(pair_g[1]),
        pair_g[2],
        rev20(pair_g[2]),
    )
    t_basis = (
        F_SYM[0],
        F_PAIR[0],
        rev20(F_PAIR[0]),
        F_PAIR[1],
        rev20(F_PAIR[1]),
        F_PAIR[2],
        rev20(F_PAIR[2]),
    )

    # 2. Enumerate all 2^7 = 128 parent codewords of W_7
    wg = [0]
    wt = [0]
    for b_idx in range(7):
        gb = g_basis[b_idx]
        tb = t_basis[b_idx]
        wg.extend([x ^ gb for x in wg])
        wt.extend([x ^ tb for x in wt])
    assert len(wg) == 128 and len(wt) == 128
    assert len(set(wg)) == 128  # g-projection is full rank 7

    # Verify exact rev-invariance of W_7 and parent quaternary weight enumerator
    parent_set = set(zip(wg, wt))
    assert len(parent_set) == 128
    parent_weight_enum: dict[int, int] = {}
    for idx in range(128):
        g_val = wg[idx]
        t_val = wt[idx]
        assert (rev20(g_val), rev20(t_val)) in parent_set
        w4 = (g_val | t_val).bit_count()
        parent_weight_enum[w4] = parent_weight_enum.get(w4, 0) + 1
        if idx > 0:
            assert w4 >= D and (w4 & 1) == 0
    assert parent_weight_enum == {0: 1, 14: 76, 16: 33, 18: 16, 20: 2}

    # Verify outer RM(1, 4) x A2_swap GC-weight distribution on shifted coset (sg, st) + W_7
    shifted_gc_hist: dict[int, int] = {}
    gc10_all: list[str] = []
    for idx in range(128):
        g_s = wg[idx] ^ SG_SHIFT
        t_s = wt[idx] ^ ST_SHIFT
        gc_w = g_s.bit_count()
        shifted_gc_hist[gc_w] = shifted_gc_hist.get(gc_w, 0) + 1
        if gc_w == W:
            gc10_all.append(to_dna(g_s, t_s))
    assert shifted_gc_hist == {2: 4, 10: 120, 18: 4}
    assert len(gc10_all) == 120 and len(set(gc10_all)) == 120

    # Verify RC closure of all 120 GC-10 words, count 12 self-RC exclusions, extract 54 reps
    gc10_set = frozenset(gc10_all)
    self_rc_excluded = []
    reps = []
    for word in gc10_all:
        mate = rc_str(word)
        assert mate in gc10_set
        if word == mate:
            self_rc_excluded.append(word)
        elif word < mate:
            reps.append(word)
    assert len(self_rc_excluded) == 12
    reps.sort()
    assert len(reps) == EXPECTED_LOWER

    # 3. Independent zero-assumption literal ASCII verification of all 54 reps & 108 full words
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
        # Direct character-by-character self-RC Hamming distance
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
    assert self_dist_hist[14] == 24
    assert self_dist_hist[16] == 6
    assert self_dist_hist[18] == 8
    assert self_dist_hist[20] == 16

    full_sorted = sorted(full_words_list)
    assert len(full_sorted) == EXPECTED_FULL
    assert len(set(full_sorted)) == EXPECTED_FULL
    full_set = frozenset(full_sorted)
    for idx, word in enumerate(full_sorted):
        if idx > 0:
            assert full_sorted[idx - 1] < word
        mate = rc_str(word)
        assert mate in full_set and mate != word

    # Re-parse bitmasks directly from literal ASCII strings of C union rc(C) (108 words)
    g_masks = [0] * EXPECTED_FULL
    t_masks = [0] * EXPECTED_FULL
    for i, word in enumerate(full_sorted):
        gm = 0
        tm = 0
        for pos, ch in enumerate(word):
            if ch == "C" or ch == "G":
                gm |= 1 << pos
            if ch == "T" or ch == "G":
                tm |= 1 << pos
        assert gm.bit_count() == W
        g_masks[i] = gm
        t_masks[i] = tm

    # Exhaustive direct character-by-character verification of all C(108, 2) = 5,778 pairs
    full_dist_hist = [0] * (N + 1)
    ordered_rjt_counts: dict[tuple[int, int, int], int] = {(0, 0, 0): EXPECTED_FULL}
    min_pair_dist = N + 1
    total_pairs = 0

    for i in range(EXPECTED_FULL):
        wi = full_sorted[i]
        gi = g_masks[i]
        ti = t_masks[i]
        for j_idx in range(i + 1, EXPECTED_FULL):
            wj = full_sorted[j_idx]
            dh_str = 0
            for c1, c2 in zip(wi, wj):
                if c1 != c2:
                    dh_str += 1

            gj = g_masks[j_idx]
            tj = t_masks[j_idx]
            gc_diff = gi ^ gj
            r = (gi & ~gj).bit_count()
            assert r == (gj & ~gi).bit_count()
            same_gc = gi & gj
            same_at = (~gi & ~gj) & MASK_N
            t_diff = ti ^ tj
            j_flips = (same_gc & t_diff).bit_count()
            t_flips = (same_at & t_diff).bit_count()
            dh_scheme = 2 * r + j_flips + t_flips
            assert dh_str == dh_scheme
            assert dh_str == (gc_diff | t_diff).bit_count()
            assert dh_str >= D

            if dh_str < min_pair_dist:
                min_pair_dist = dh_str
            full_dist_hist[dh_str] += 1
            total_pairs += 1

            key = (r, j_flips, t_flips)
            ordered_rjt_counts[key] = ordered_rjt_counts.get(key, 0) + 2

    assert total_pairs == EXPECTED_FULL * (EXPECTED_FULL - 1) // 2
    assert sum(ordered_rjt_counts.values()) == EXPECTED_FULL * EXPECTED_FULL
    assert min_pair_dist == D
    assert sum(full_dist_hist[:D]) == 0 and sum(full_dist_hist) == total_pairs
    assert full_dist_hist[14] == 3432
    assert full_dist_hist[15] == 0
    assert full_dist_hist[16] == 1510
    assert full_dist_hist[17] == 0
    assert full_dist_hist[18] == 728
    assert full_dist_hist[19] == 0
    assert full_dist_hist[20] == 108

    # Also verify exact rep-rep and rep-rc(other) histograms across C(54, 2) = 1,431 pairs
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
        "parent_code": "rev_invariant_binary_additive_(20,2^7,14)_4_over_RM(1,4)xA2_swap",
        "rev_module_type": {"p_symmetric": 1, "q_swapped_pairs": 3, "dimension": 7},
        "g_basis_hex": [f"0x{x:05x}" for x in g_basis],
        "t_basis_hex": [f"0x{x:05x}" for x in t_basis],
        "f_sym_hex": [f"0x{x:05x}" for x in F_SYM],
        "f_pair_hex": [f"0x{x:05x}" for x in F_PAIR],
        "coset_shift_hex": {"sg": f"0x{SG_SHIFT:05x}", "st": f"0x{ST_SHIFT:05x}"},
        "parent_weight_enumerator": {str(k): parent_weight_enum[k] for k in sorted(parent_weight_enum)},
        "shifted_gc_weight_histogram": {str(k): shifted_gc_hist[k] for k in sorted(shifted_gc_hist)},
        "gc10_coset_size": 120,
        "self_rc_excluded_count": len(self_rc_excluded),
        "direct_literal_all_pairs_checked": total_pairs,
        "minimum_hamming_distance_full": min_pair_dist,
        "minimum_self_rc_distance": min_self_dist,
        "self_rc_distance_histogram": {str(d): self_dist_hist[d] for d in range(D, N + 1)},
        "full_unordered_distance_histogram": {str(d): full_dist_hist[d] for d in range(D, N + 1)},
        "rep_rep_distance_histogram": {str(d): rep_rep_hist[d] for d in range(D, N + 1)},
        "rep_rc_other_distance_histogram": {str(d): rep_rc_other_hist[d] for d in range(D, N + 1)},
        "words_sorted_sha256": sha_reps,
        "full_108_sorted_sha256": sha_full,
        "words": reps,
    }
    return lb_payload, reps, ordered_rjt_counts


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
        * perm(N - W - r - b, ell - i)
        * (perm(r, i) ** 2)
        for i in range(ell + 1)
    )


def psd_kernel(a: int, b: int, ell: int, r: int, j: int, t: int) -> int:
    u = W - r
    v = N - W - r
    if a > u or b > v:
        return 0
    return kraw(u, a, j) * kraw(v, b, t) * contrast(a, b, ell, r)


def cell_kernel(a: int, b: int, c: int, d: int, r: int, j: int, t: int) -> int:
    u = W - r
    v = N - W - r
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
        * comb(N - W, b)
        * comb(W - a, c)
        * comb(N - W - b, d)
    )
    q, e = divmod(hits, num_cells)
    return (num_cells - e) * q * q + e * (q + 1) * (q + 1)


def verify_upper_bound(ordered_rjt_counts: dict[tuple[int, int, int], int]) -> dict:
    """Certify A_4^(GC)(20, 14, 10) <= 368 and hence A_4^(GC,RC)(20, 14, 10) <= 184."""
    psd_terms: list[tuple[int, int, int, int]] = []
    for a, b, ell, coeff in PSD_SYM:
        assert coeff > 0
        psd_terms.append((a, b, ell, coeff))
        if a != b:
            psd_terms.append((b, a, ell, coeff))

    cell_terms: list[tuple[int, int, int, int, int]] = []
    for a, b, c, d, coeff in CELL_SYM:
        assert coeff > 0
        cell_terms.append((a, b, c, d, coeff))
        if (a, c) != (b, d):
            cell_terms.append((b, a, d, c, coeff))

    def score(r: int, j: int, t: int) -> int:
        s = 0
        for a, b, ell, coeff in psd_terms:
            s += coeff * psd_kernel(a, b, ell, r, j, t)
        for a, b, c, d, coeff in cell_terms:
            s += coeff * cell_kernel(a, b, c, d, r, j, t)
        return s

    diag = score(0, 0, 0)
    max_off = None
    checked_triples = 0
    for r in range(W + 1):
        u = W - r
        v = N - W - r
        for j in range(u + 1):
            for t in range(v + 1):
                if 2 * r + j + t >= D:
                    val = score(r, j, t)
                    if max_off is None or val > max_off:
                        max_off = val
                    checked_triples += 1
    assert max_off is not None and checked_triples == 218

    floor_val = sum(
        coeff * cell_collisions(a, b, c, d, M_EXCL)
        for a, b, c, d, coeff in cell_terms
    )
    cap_val = M_EXCL * diag + M_EXCL * (M_EXCL - 1) * max_off
    gap_val = floor_val - cap_val
    assert gap_val > 0
    assert M_EXCL - 1 == EXPECTED_UPPER_GC
    assert EXPECTED_UPPER_GC // 2 == EXPECTED_UPPER
    assert EXPECTED_LOWER <= EXPECTED_UPPER

    # Full-code empirical check across all 108 * 108 = 11,664 ordered pairs of C union rc(C)
    psd_emp = sum(
        cnt * sum(coeff * psd_kernel(a, b, ell, r, j, t) for a, b, ell, coeff in psd_terms)
        for (r, j, t), cnt in ordered_rjt_counts.items()
    )
    assert psd_emp >= 0
    cell_emp = sum(
        cnt * sum(coeff * cell_kernel(a, b, c, d, r, j, t) for a, b, c, d, coeff in cell_terms)
        for (r, j, t), cnt in ordered_rjt_counts.items()
    )
    cell_floor_code = sum(
        coeff * cell_collisions(a, b, c, d, EXPECTED_FULL)
        for a, b, c, d, coeff in cell_terms
    )
    assert cell_emp >= cell_floor_code
    assert psd_emp + cell_emp <= EXPECTED_FULL * diag + EXPECTED_FULL * (EXPECTED_FULL - 1) * max_off

    return {
        "method": "S(20,10)_PSD_plus_occupancy_exact_integer_dual_halved_for_RC",
        "m_excluded_gc": M_EXCL,
        "certified_upper_gc": EXPECTED_UPPER_GC,
        "certified_upper_rc": EXPECTED_UPPER,
        "sym_psd_terms": len(PSD_SYM),
        "unsym_psd_terms": len(psd_terms),
        "sym_cell_terms": len(CELL_SYM),
        "unsym_cell_terms": len(cell_terms),
        "occupancy_cells": [[a, b, c, d] for a, b, c, d, _ in cell_terms],
        "checked_triples": checked_triples,
        "diag": str(diag),
        "max_off": str(max_off),
        "cap": str(cap_val),
        "floor": str(floor_val),
        "gap": str(gap_val),
        "empirical_full_108_psd_nonneg": psd_emp >= 0,
        "empirical_full_108_occ_above_floor": cell_emp >= cell_floor_code,
    }


def main() -> None:
    lb_payload, _reps, ordered_rjt_counts = build_and_verify_lower_bound()
    ub_payload = verify_upper_bound(ordered_rjt_counts)

    record = {
        "problem": "dna-codes-constant-gc-content",
        "table": "GC_RC",
        "n": N,
        "d": D,
        "w": W,
        "lower_bound": EXPECTED_LOWER,
        "upper_bound": EXPECTED_UPPER,
        "construction": "rev_invariant_binary_additive_(20,2^7,14)_4_RM(1,4)xA2_swap_RC_slice",
        "lower_bound_certificate": lb_payload,
        "upper_bound_certificate": ub_payload,
    }
    claim = {"interval": [str(EXPECTED_LOWER), str(EXPECTED_UPPER)]}
    print(json.dumps(record, separators=(",", ":")))
    print(json.dumps(claim))


if __name__ == "__main__":
    main()
