"""Certified interval for A_4^(GC,RC)(20, 13, 10) in pure Python 3.12 exact integer arithmetic.

Proves:
    108 <= A_4^(GC,RC)(20, 13, 10) <= 902

- Lower bound (108 reverse-complement pairs = 216 DNA words):
  Exact GC-weight-10 slice of the reverse-complement-closed, zero-fixed-point
  coset (sg, st) + W_8 of a new bit-reversal-invariant 8-dimensional
  binary-additive quaternary code W_8 = (20, 2^8 = 256, 13)_4 over the
  GC-indicator space (RM(1, 4) + <a*b>) x <{8, 11}, {9, 10}> (p = 2 symmetric
  generators, q = 3 swapped pairs).
  Outer 16 coordinates {0..7, 12..19} carry first-order Reed-Muller RM(1, 4)
  adjoined with the rank-1 quadratic a*b under the fixed-point-free affine
  involution T(a, b, c, d) = (a^1, b, d, c), giving 54 weight-8 words out of 64.
  Inner 4 coordinates {8, 9, 10, 11} carry the two rev-symmetric pairs
  <{8, 11}, {9, 10}> shifted by sg = {10, 11} = 0x00c00, forcing all 4 inner
  vectors to weight 2 while placing sg ^ rev(sg) = 0x00f00 = {8, 11} ^ {9, 10}
  strictly outside Im(I + rev) — eliminating ALL self-reverse-complement words
  (self_rc_excluded = 0). Thus 54 * 4 = 216 of the 256 parent words (84.375%)
  have GC weight 10 and partition completely into 108 canonical reverse-complement
  pairs with all self-RC distances in {14, 16, 20} and all C(216, 2) = 23,220
  unordered pairwise distances >= 13.
  The entire 256-word parent code is specified by five 20-bit integers
  (f_sym = (0x6f6f6, 0x9dfb9), f_pair = (0xccdc0, 0x25193, 0x20d2f),
  sg = 0x00c00, st = 0x0d400).
  This beats Gaborit-King (2010, second table), Aboluion-Smith-Perkins (2012,
  Tables 8-9), and Limbachiya-Rao-Gupta (2016, Table XIII) (all 77) by +31
  reverse-complement pairs (+40.2597%), and matches all 216 words of open
  ordinary constant-GC PR #799 (mrcoven94-102) with full RC closure.

- Upper bound (902 reverse-complement pairs):
  Every reverse-complement DNA code C of size K at (20, 13, 10) lifts via
  disjoint union C union rc(C) to an ordinary constant-GC code C' of size 2K
  on S(20, 10) at distance >= 13. Single-coordinate GC Johnson double-counting
  gives 10 * |C'| = sum_{i=0}^{19} sum_{ch in {'C','G'}} |C'_{i,ch}| <=
  40 * A_4^(GC)(19, 13, 9). Exact pure-integer association-scheme PSD (17 terms)
  + occupancy (2 cells: (1, 2, 0, 0) and (3, 0, 0, 0)) dual refutation excludes
  m_sub = 452 on S(19, 9) over all 202 admissible (r, j, t) triples with
  2r + j + t >= 13, certifying A_4^(GC)(19, 13, 9) <= 451, hence
  A_4^(GC)(20, 13, 10) <= 4 * 451 = 1,804 and A_4^(GC,RC)(20, 13, 10) <=
  floor(1,804 / 2) = 902 (-6 RC pairs below raw S(20, 10) Delsarte LP 908 and
  -2 RC pairs below direct S(20, 10) PSD+occupancy 904).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import hashlib
import json
from math import comb, perm

# Primary RC-table cell parameters
N = 20
D = 13
W = 10
MASK_N = (1 << N) - 1
EXPECTED_LOWER = 108
EXPECTED_FULL = 2 * EXPECTED_LOWER

# Punctured subcode parameters for 1-step GC Johnson lifting
SUB_N = 19
SUB_W = 9
SUB_W2 = SUB_N - SUB_W  # 10
SUB_UPPER = 451
SUB_M_EXCL = SUB_UPPER + 1
EXPECTED_UPPER_GC = 4 * SUB_UPPER  # 1804
EXPECTED_UPPER = EXPECTED_UPPER_GC // 2  # 902

# Exact 5-integer definition of rev-equivariant t-map f: W_g -> F_2^20
# on (RM(1, 4) + <a*b>) x <{8, 11}, {9, 10}> (p = 2 symmetric, q = 3 pairs)
F_SYM = (0x6F6F6, 0x9DFB9)
F_PAIR = (0xCCDC0, 0x25193, 0x20D2F)
SG_SHIFT = (1 << 10) | (1 << 11)  # 0x00c00: sg ^ rev(sg) = 0x00f00 strictly outside Im(I + rev)
ST_SHIFT = 0x0D400                # st ^ rev(st) ^ MASK_N == F_SYM[0] ^ F_SYM[1]

ALPHA = "ATCG"  # index = (g << 1) | t: 0->A(0,0), 1->T(0,1), 2->C(1,0), 3->G(1,1)
VALID_CHARS = frozenset("ACGT")
GC_CHARS = frozenset("CG")
COMP_TABLE = str.maketrans("ACGT", "TGCA")

# Pure-integer PSD dual weights (a, b, ell, coeff) on S(19, 9) at d = 13 (17 terms)
PSD_TERMS = (
    (0, 0, 2, 724930),
    (0, 0, 3, 19708),
    (0, 1, 0, 6503699),
    (0, 1, 1, 13344147),
    (0, 1, 2, 463817),
    (0, 2, 0, 115125179),
    (0, 2, 1, 7421072),
    (0, 3, 0, 76733941),
    (1, 0, 1, 11963894),
    (1, 0, 2, 423046),
    (1, 1, 0, 115125179),
    (1, 1, 1, 7421072),
    (1, 2, 0, 49424277),
    (2, 0, 0, 120658177),
    (2, 0, 1, 6116409),
    (2, 1, 0, 76733941),
    (3, 0, 0, 27245011),
)

# Pure-integer occupancy cell weights (a, b, c, d, coeff) on S(19, 9) at d = 13 (2 cells)
CELL_TERMS = (
    (1, 2, 0, 0, 218477309),
    (3, 0, 0, 0, 395911437),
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


def build_and_verify_lower_bound() -> tuple[dict, list[str], list[str]]:
    """Construct (RM(1,4)+ab) x <{8,11},{9,10}> W_8, extract 108 RC pairs, brute-force all 216 words."""
    # Verify alphabet & complement invariants
    assert len(ALPHA) == 4 and len(set(ALPHA)) == 4
    for g_bit in (0, 1):
        for t_bit in (0, 1):
            ch = ALPHA[(g_bit << 1) | t_bit]
            mate = ALPHA[(g_bit << 1) | (1 - t_bit)]
            assert ch.translate(COMP_TABLE) == mate
            assert mate.translate(COMP_TABLE) == ch
            assert (ch in GC_CHARS) == (mate in GC_CHARS) == bool(g_bit)

    # 1. Construct outer (RM(1, 4) + <a*b>) generators on bits {0..7, 12..19}
    #    Bits 0..7 index (a=0, b, c, d); bits 19..12 index T(0, b, c, d) = (1, b, d, c).
    ma_hi = 0  # indicator of a = 1 (bits 12..19)
    mc = 0     # indicator of linear form c(a, b, c, d) (equals d on right half via T)
    mab = 0    # indicator of a & b (bits 12..15)
    for i in range(8):
        b_bit = (i >> 2) & 1
        c_bit = (i >> 1) & 1
        d_bit = i & 1
        li = i          # point (a=0, b, c, d)
        ri = N - 1 - i  # point (a=1, b, d, c)
        ma_hi |= 1 << ri
        if c_bit:
            mc |= 1 << li
        if d_bit:
            mc |= 1 << ri
        if b_bit:
            mab |= 1 << ri

    sym_g = ((1 << 8) | (1 << 11), (1 << 9) | (1 << 10))
    pair_g = (ma_hi, mc, mab)

    # Verify exact generator constants and bit-reversal symmetry invariants
    assert sym_g == (0x00900, 0x00600)
    assert pair_g == (0xFF000, 0x550CC, 0x0F000)
    for s_val, fs_val in zip(sym_g, F_SYM, strict=True):
        assert rev20(s_val) == s_val
        assert rev20(fs_val) == fs_val
    for p_val, fp_val in zip(pair_g, F_PAIR, strict=True):
        assert 0 < p_val <= MASK_N and rev20(p_val) != p_val
        assert 0 <= fp_val <= MASK_N

    # Verify zero-fixed-point RC shift invariant:
    #   (sg ^ rev(sg), st ^ rev(st) ^ MASK_N) == (sym_g[0] ^ sym_g[1], F_SYM[0] ^ F_SYM[1])
    assert SG_SHIFT == 0x00C00 and (SG_SHIFT ^ rev20(SG_SHIFT)) == (sym_g[0] ^ sym_g[1])
    assert ST_SHIFT == 0x0D400 and (ST_SHIFT ^ rev20(ST_SHIFT) ^ MASK_N) == (F_SYM[0] ^ F_SYM[1])

    g_basis = (
        sym_g[0],
        sym_g[1],
        pair_g[0],
        rev20(pair_g[0]),
        pair_g[1],
        rev20(pair_g[1]),
        pair_g[2],
        rev20(pair_g[2]),
    )
    t_basis = (
        F_SYM[0],
        F_SYM[1],
        F_PAIR[0],
        rev20(F_PAIR[0]),
        F_PAIR[1],
        rev20(F_PAIR[1]),
        F_PAIR[2],
        rev20(F_PAIR[2]),
    )

    # 2. Enumerate all 2^8 = 256 parent codewords of W_8
    wg = [0]
    wt = [0]
    for b_idx in range(8):
        gb = g_basis[b_idx]
        tb = t_basis[b_idx]
        wg.extend([x ^ gb for x in wg])
        wt.extend([x ^ tb for x in wt])
    assert len(wg) == 256 and len(wt) == 256
    assert len(set(wg)) == 256

    # Verify rev-invariance of W_8, Im(I + rev) exclusion of shift diff, and parent weight enumerator
    parent_set = set(zip(wg, wt))
    assert len(parent_set) == 256
    im_rev_g = {g ^ rev20(g) for g in wg}
    assert len(im_rev_g) == 8  # q = 3 swapped pairs -> dim Im(I + rev) = 3
    assert (SG_SHIFT ^ rev20(SG_SHIFT)) not in im_rev_g  # guarantees ZERO self-RC fixed points!

    parent_weight_enum: dict[int, int] = {}
    for idx in range(256):
        g_val = wg[idx]
        t_val = wt[idx]
        assert (rev20(g_val), rev20(t_val)) in parent_set
        w4 = (g_val | t_val).bit_count()
        parent_weight_enum[w4] = parent_weight_enum.get(w4, 0) + 1
        if idx > 0:
            assert w4 >= D
    assert parent_weight_enum == {
        0: 1,
        13: 64,
        14: 48,
        15: 52,
        16: 35,
        17: 32,
        18: 8,
        19: 12,
        20: 4,
    }

    # Verify shifted coset GC-weight distribution and zero self-RC words
    shifted_gc_hist: dict[int, int] = {}
    gc10_all: list[str] = []
    for idx in range(256):
        g_s = wg[idx] ^ SG_SHIFT
        t_s = wt[idx] ^ ST_SHIFT
        gc_w = g_s.bit_count()
        shifted_gc_hist[gc_w] = shifted_gc_hist.get(gc_w, 0) + 1
        if gc_w == W:
            gc10_all.append(to_dna(g_s, t_s))
    assert shifted_gc_hist == {2: 4, 6: 16, 10: 216, 14: 16, 18: 4}
    assert len(gc10_all) == EXPECTED_FULL and len(set(gc10_all)) == EXPECTED_FULL

    gc10_set = frozenset(gc10_all)
    self_rc_count = 0
    reps: list[str] = []
    for word in gc10_all:
        mate = rc_str(word)
        assert mate in gc10_set
        if word == mate:
            self_rc_count += 1
        elif word < mate:
            reps.append(word)
    assert self_rc_count == 0
    reps.sort()
    assert len(reps) == EXPECTED_LOWER

    # 3. Independent zero-assumption literal ASCII verification of all 108 reps & 216 closure words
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

    assert min_self_dist == 14 and min_self_dist >= D
    assert sum(self_dist_hist[:D]) == 0 and sum(self_dist_hist) == EXPECTED_LOWER
    assert self_dist_hist[14] == 52
    assert self_dist_hist[16] == 40
    assert self_dist_hist[20] == 16
    assert sum(self_dist_hist[k] for k in (13, 15, 17, 18, 19)) == 0

    full_sorted = sorted(full_words_list)
    assert len(full_sorted) == EXPECTED_FULL and len(set(full_sorted)) == EXPECTED_FULL
    full_set = frozenset(full_sorted)
    for idx, word in enumerate(full_sorted):
        if idx > 0:
            assert full_sorted[idx - 1] < word
        mate = rc_str(word)
        assert mate in full_set and mate != word

    # Direct character-by-character verification of all C(216, 2) = 23,220 unordered pairs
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
    assert full_dist_hist[13] == 5824
    assert full_dist_hist[14] == 4328
    assert full_dist_hist[15] == 4768
    assert full_dist_hist[16] == 3164
    assert full_dist_hist[17] == 2880
    assert full_dist_hist[18] == 744
    assert full_dist_hist[19] == 1120
    assert full_dist_hist[20] == 392

    # Also verify exact rep-rep and rep-rc(other) histograms across C(108, 2) = 5,778 pairs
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
        "parent_code": "rev_invariant_binary_additive_(20,2^8,13)_4_over_(RM(1,4)+ab)x<{8,11},{9,10}>",
        "rev_module_type": {"p_symmetric": 2, "q_swapped_pairs": 3, "dimension": 8},
        "g_basis_hex": [f"0x{x:05x}" for x in g_basis],
        "t_basis_hex": [f"0x{x:05x}" for x in t_basis],
        "f_sym_hex": [f"0x{x:05x}" for x in F_SYM],
        "f_pair_hex": [f"0x{x:05x}" for x in F_PAIR],
        "coset_shift_hex": {"sg": f"0x{SG_SHIFT:05x}", "st": f"0x{ST_SHIFT:05x}"},
        "parent_weight_enumerator": {str(k): parent_weight_enum[k] for k in sorted(parent_weight_enum)},
        "shifted_gc_weight_histogram": {str(k): shifted_gc_hist[k] for k in sorted(shifted_gc_hist)},
        "gc10_coset_size": EXPECTED_FULL,
        "self_rc_excluded_count": self_rc_count,
        "direct_literal_all_pairs_checked": total_pairs,
        "minimum_hamming_distance_full": min_pair_dist,
        "minimum_self_rc_distance": min_self_dist,
        "self_rc_distance_histogram": {str(d): self_dist_hist[d] for d in range(D, N + 1)},
        "full_unordered_distance_histogram": {str(d): full_dist_hist[d] for d in range(D, N + 1)},
        "rep_rep_distance_histogram": {str(d): rep_rep_hist[d] for d in range(D, N + 1)},
        "rep_rc_other_distance_histogram": {str(d): rep_rc_other_hist[d] for d in range(D, N + 1)},
        "words_sorted_sha256": sha_reps,
        "full_216_sorted_sha256": sha_full,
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
    """Certify A_4^(GC)(19,13,9) <= 451 -> A_4^(GC)(20,13,10) <= 1804 -> A_4^(GC,RC)(20,13,10) <= 902."""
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
                    checked_triples += 1
    assert max_off is not None and checked_triples == 202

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
    assert (2 * N * SUB_UPPER) // W == EXPECTED_UPPER_GC
    assert EXPECTED_UPPER_GC // 2 == EXPECTED_UPPER
    assert EXPECTED_LOWER <= EXPECTED_UPPER

    # Empirical check across all 40 GC-punctured S(19, 9) subcodes of our 216-word C union rc(C)
    mask19 = (1 << SUB_N) - 1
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
            # Compute exact S(19, 9) (r, j, t) counts on this punctured subcode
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
                    t_fl = ((~gi & ~gj) & mask19 & t_diff).bit_count()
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
        "method": "S(19,9)_PSD_plus_occupancy_dual_1step_GC_Johnson_lift_halved_for_RC",
        "sub_scheme": {"n": SUB_N, "w": SUB_W, "d": D},
        "sub_m_excluded": SUB_M_EXCL,
        "certified_sub_upper": SUB_UPPER,
        "certified_upper_gc": EXPECTED_UPPER_GC,
        "certified_upper_rc": EXPECTED_UPPER,
        "psd_terms": len(PSD_TERMS),
        "cell_terms": len(CELL_TERMS),
        "occupancy_cells": [[a, b, c, d] for a, b, c, d, _ in CELL_TERMS],
        "checked_triples": checked_triples,
        "diag": str(diag),
        "max_off": str(max_off),
        "cap": str(cap_val),
        "floor": str(floor_val),
        "gap": str(gap_val),
        "empirical_40_punctured_subcodes_checked": 40,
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
        "construction": "rev_invariant_binary_additive_(20,2^8,13)_4_(RM(1,4)+ab)x<{8,11},{9,10}>_RC_slice",
        "lower_bound_certificate": lb_payload,
        "upper_bound_certificate": ub_payload,
    }
    claim = {"interval": [str(EXPECTED_LOWER), str(EXPECTED_UPPER)]}
    print(json.dumps(record, separators=(",", ":")))
    print(json.dumps(claim))


if __name__ == "__main__":
    main()
