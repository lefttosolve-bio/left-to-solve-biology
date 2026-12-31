r"""Certified interval for A_4^(GC,RC)(19, 13, 9) in pure Python 3.12 exact integer arithmetic.

Proves:
    47 <= A_4^(GC,RC)(19, 13, 9) <= 225

- Lower bound (47 reverse-complement pairs = 94 DNA words):
  Pure algebraic two-coset construction from a single 7-dimensional (128-word)
  parity-locked e_rc-twisted T-equivariant F_2-additive quaternary code C_0 of length 19
  and minimum Hamming distance 13 (exact weight enumerator 0:1, 13:42, 14:44, 15:19,
  16:9, 17:2, 18:10, 19:1):
    - Symmetries on F_2^7: symmetric involution T swapping bit pairs (0,1), (2,3), (4,5)
      and fixing bit 6 = e_rc (64), so sigma(u) = T(u) ^ e_rc is a fixed-point-free
      involution on all 128 vectors of F_2^7.
    - Mirror-paired columns: G[18 - m] = T(G[m]) and T_VEC[18 - m] = T(T_VEC[m]) for all
      outer mirror pairs m = 0..8, with exact center parity lock
      G[9] = xor_{m=0..8} (G[m] ^ T(G[m])) = 15 (in Fix(T) & ~e_rc) and
      T_VEC[9] = 124 (in Fix(T) | e_rc). The parity lock forces all 128 codewords of any
      self-RC coset to carry strictly ODD GC weight, doubling concentration at w = 9.
    - Coset 0 (SG0 = 199373, SP0 = 246784): self-RC closed with zero fixed points, odd-only
      GC-weight histogram 3:2, 5:2, 7:12, 9:84, 11:10, 13:10, 15:8, yielding 42 canonical
      RC pairs (84 words, 65.625% of 128, zero exclusions).
    - Coset 1 (SG1 = 307746, SP1 = 163564): palindromic self-RC shift of the exact same
      core C_0 (odd-only GC-weight histogram 5:8, 7:10, 9:74, 11:20, 13:12, 15:2, 17:2),
      adjoining 5 additional compatible RC pairs (10 words) at Hamming distance >= 13 from
      all 84 words of Coset 0.
    - Combined union: 47 sorted canonical 19-letter DNA representatives (94 distinct words
      in C union rc(C)), exact GC weight 9, zero self-RC fixed points, minimum self-RC
      distance 13 (13:19, 15:20, 19:8), and minimum pairwise Hamming distance 13 across all
      C(94, 2) = 4,371 unordered pairs in C union rc(C).
  Beats Gaborit-King (2010, second table: 39 v), Aboluion-Smith-Perkins (2012, Table 8:
  39), and Limbachiya-Rao-Gupta (2016, Table XII: 39) by +8 RC pairs (+20.5128%).

- Upper bound (225 reverse-complement pairs):
  Direct 19-term pure-integer PSD (17 degree-<=3 modes) + occupancy (2 degree-3 exact-letter
  cells: (1, 2, 0, 0) and (3, 0, 0, 0)) dual refutation of m = 452 on the constant-GC
  association scheme S(19, 9) at d = 13 across all 202 admissible (r, j, t) triples with
  2r + j + t >= 13. This certifies A_4^(GC)(19, 13, 9) <= 451, and by disjoint-union RC
  halving A_4^(GC,RC)(19, 13, 9) <= floor(451 / 2) = 225 (-2 RC pairs / -3 ordinary words
  strictly below the raw S(19, 9) Delsarte LP ceiling floor(454 / 2) = 227).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import hashlib
import json
from math import comb, perm

# Primary RC-table cell parameters
N = 19
D = 13
W = 9
W2 = N - W  # 10
CENTER_POS = 9
MASK_N = (1 << N) - 1

K_DIM = 7
M_CORE = 1 << K_DIM  # 128
ERC = 1 << (K_DIM - 1)  # 64
EXPECTED_C0_PAIRS = 42
EXPECTED_C1_PAIRS = 5
EXPECTED_LOWER = EXPECTED_C0_PAIRS + EXPECTED_C1_PAIRS  # 47
EXPECTED_FULL = 2 * EXPECTED_LOWER  # 94

# Direct S(19, 9) d = 13 upper-bound refutation parameters
M_EXCL_GC = 452
EXPECTED_UPPER_GC = M_EXCL_GC - 1  # 451
EXPECTED_UPPER = EXPECTED_UPPER_GC // 2  # 225

# Parity-locked e_rc-twisted T-equivariant K = 7 core generator columns
G_VEC = (94, 100, 56, 81, 27, 10, 87, 59, 40, 15, 20, 55, 107, 5, 39, 98, 52, 88, 109)
T_VEC = (75, 42, 14, 43, 53, 126, 92, 110, 4, 124, 8, 93, 108, 125, 58, 23, 13, 21, 71)

# Two palindromically related self-RC coset shifts (Sg, Sp) of C_0
SG0 = 199373
SP0 = 246784
SG1 = 307746
SP1 = 163564

ALPHA = "ATCG"  # 2-bit symbol: 0->A(0,0), 1->T(0,1), 2->C(1,0), 3->G(1,1)
VALID_CHARS = frozenset("ACGT")
GC_CHARS = frozenset("CG")
COMP_TABLE = str.maketrans("ACGT", "TGCA")

# Exact 19-term pure-integer dual on S(19, 9) at d = 13 (17 degree-<=3 PSD modes + 2 occupancy cells)
PSD_TERMS = (
    (0, 0, 2, 1812328),
    (0, 0, 3, 49270),
    (0, 1, 0, 16257024),
    (0, 1, 1, 33360320),
    (0, 1, 2, 1159543),
    (0, 2, 0, 287812224),
    (0, 2, 1, 18552688),
    (0, 3, 0, 191835000),
    (1, 0, 1, 29909628),
    (1, 0, 2, 1057616),
    (1, 1, 0, 287812224),
    (1, 1, 1, 18552688),
    (1, 2, 0, 123560640),
    (2, 0, 0, 301644000),
    (2, 0, 1, 15291000),
    (2, 1, 0, 191835000),
    (3, 0, 0, 68113440),
)
CELL_TERMS = (
    (1, 2, 0, 0, 546193088),
    (3, 0, 0, 0, 989778960),
)


def rc_str(word: str) -> str:
    return word[::-1].translate(COMP_TABLE)


def apply_t(x: int) -> int:
    """Symmetric involution on F_2^7 swapping bit pairs (0,1), (2,3), (4,5) and fixing bit 6."""
    y = x & ~0x3F
    for p in range(3):
        u = (x >> (2 * p)) & 1
        v = (x >> (2 * p + 1)) & 1
        y |= (v << (2 * p)) | (u << (2 * p + 1))
    return y


def encode_word(gm: int, pm: int) -> str:
    return "".join(ALPHA[(((gm >> i) & 1) << 1) | ((pm >> i) & 1)] for i in range(N))


def build_and_verify_lower_bound() -> tuple[dict, list[str], list[str]]:
    """Construct the 47-pair (94-word) two-coset RC(19, 13, 9) code and verify every invariant."""
    # 1. Verify alphabet complement invariants and T-involution axioms
    assert len(ALPHA) == 4 and len(set(ALPHA)) == 4
    for g_bit in (0, 1):
        for t_bit in (0, 1):
            ch = ALPHA[(g_bit << 1) | t_bit]
            mate = ALPHA[(g_bit << 1) | (1 - t_bit)]
            assert ch.translate(COMP_TABLE) == mate
            assert mate.translate(COMP_TABLE) == ch
            assert (ch in GC_CHARS) == (mate in GC_CHARS) == bool(g_bit)

    assert len(G_VEC) == N and len(T_VEC) == N
    for u in range(M_CORE):
        tu = apply_t(u)
        assert apply_t(tu) == u
        su = tu ^ ERC
        assert su != u and (apply_t(su) ^ ERC) == u

    # 2. Verify mirror-pair T-equivariance, center fixed-point conditions, and exact parity lock
    xor_g = 0
    for m in range(CENTER_POS):
        assert 0 <= G_VEC[m] < M_CORE and 0 <= T_VEC[m] < M_CORE
        assert G_VEC[N - 1 - m] == apply_t(G_VEC[m])
        assert T_VEC[N - 1 - m] == apply_t(T_VEC[m])
        xor_g ^= G_VEC[m] ^ G_VEC[N - 1 - m]
    assert G_VEC[CENTER_POS] == xor_g == 15
    assert apply_t(G_VEC[CENTER_POS]) == G_VEC[CENTER_POS]
    assert (G_VEC[CENTER_POS] & ERC) == 0
    assert apply_t(T_VEC[CENTER_POS]) == T_VEC[CENTER_POS]
    assert (T_VEC[CENTER_POS] & ERC) == ERC

    # Verify both coset shifts satisfy the exact self-RC shift equations and odd GC parity
    for sg, sp in ((SG0, SP0), (SG1, SP1)):
        assert 0 <= sg <= MASK_N and 0 <= sp <= MASK_N
        twists = 0
        for m in range(CENTER_POS):
            tw_g = 1 if (G_VEC[m] & ERC) else 0
            tw_p = 0 if (T_VEC[m] & ERC) else 1
            assert (((sg >> m) ^ (sg >> (N - 1 - m))) & 1) == tw_g
            assert (((sp >> m) ^ (sp >> (N - 1 - m))) & 1) == tw_p
            twists ^= tw_g
        assert ((sg >> CENTER_POS) & 1) == ((W & 1) ^ twists)

    # Verify Coset 1 differs from Coset 0 by a purely palindromic (dg, dp) pair
    dg_pal = SG0 ^ SG1
    dp_pal = SP0 ^ SP1
    for m in range(CENTER_POS):
        assert ((dg_pal >> m) & 1) == ((dg_pal >> (N - 1 - m)) & 1)
        assert ((dp_pal >> m) & 1) == ((dp_pal >> (N - 1 - m)) & 1)

    # 3. Generate all 128 linear core vectors (g0[u], p0[u]) and certify d_min(C_0) == 13
    g0_list = [0] * M_CORE
    p0_list = [0] * M_CORE
    core_wt_hist: dict[int, int] = {}
    for u in range(M_CORE):
        gm = 0
        pm = 0
        for i in range(N):
            if (G_VEC[i] & u).bit_count() & 1:
                gm |= 1 << i
            if (T_VEC[i] & u).bit_count() & 1:
                pm |= 1 << i
        g0_list[u] = gm
        p0_list[u] = pm
        w4 = (gm | pm).bit_count()
        core_wt_hist[w4] = core_wt_hist.get(w4, 0) + 1
        if u > 0:
            assert w4 >= D
    assert core_wt_hist == {0: 1, 13: 42, 14: 44, 15: 19, 16: 9, 17: 2, 18: 10, 19: 1}

    # 4. Generate Coset 0 (all 84 GC=9 words = 42 RC pairs) and verify rc(x(u)) == x(T(u) ^ ERC)
    def generate_coset(sg: int, sp: int) -> tuple[dict[int, int], list[tuple[int, int, str]]]:
        gc_hist: dict[int, int] = {}
        all_dna = [""] * M_CORE
        gc_w_items: list[tuple[int, int, str]] = []
        for u in range(M_CORE):
            gm = g0_list[u] ^ sg
            pm = p0_list[u] ^ sp
            gw = gm.bit_count()
            assert (gw & 1) == (W & 1)  # Parity-lock guarantee: 100% odd GC weight
            gc_hist[gw] = gc_hist.get(gw, 0) + 1
            word = encode_word(gm, pm)
            all_dna[u] = word
            if gw == W:
                gc_w_items.append((gm, pm, word))
        for u in range(M_CORE):
            partner = apply_t(u) ^ ERC
            assert rc_str(all_dna[u]) == all_dna[partner]
        return gc_hist, gc_w_items

    c0_gc_hist, c0_items = generate_coset(SG0, SP0)
    c1_gc_hist, c1_items = generate_coset(SG1, SP1)
    assert c0_gc_hist == {3: 2, 5: 2, 7: 12, 9: 84, 11: 10, 13: 10, 15: 8}
    assert c1_gc_hist == {5: 8, 7: 10, 9: 74, 11: 20, 13: 12, 15: 2, 17: 2}
    assert len(c0_items) == 2 * EXPECTED_C0_PAIRS == 84

    # Adjoin all words of Coset 1 at GC weight 9 lying at Hamming distance >= 13 from all of Coset 0
    c1_compat: list[tuple[int, int, str]] = []
    for gm1, pm1, word1 in c1_items:
        if all(((gm1 ^ gm0) | (pm1 ^ pm0)).bit_count() >= D for gm0, pm0, _ in c0_items):
            c1_compat.append((gm1, pm1, word1))
    assert len(c1_compat) == 2 * EXPECTED_C1_PAIRS == 10

    full_sorted = sorted(w for _, _, w in c0_items + c1_compat)
    assert len(full_sorted) == EXPECTED_FULL and len(set(full_sorted)) == EXPECTED_FULL
    full_set = frozenset(full_sorted)

    reps = sorted(w for w in full_sorted if w < rc_str(w))
    assert len(reps) == EXPECTED_LOWER and len(set(reps)) == EXPECTED_LOWER

    # 5. Independent zero-assumption literal ASCII verification of all 47 reps & 94 closure words
    self_dist_hist = [0] * (N + 1)
    min_self_dist = N + 1
    rebuilt_full: list[str] = []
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
        assert mate in full_set
        d_self = sum(1 for c1, c2 in zip(word, mate) if c1 != c2)
        assert d_self >= D
        if d_self < min_self_dist:
            min_self_dist = d_self
        self_dist_hist[d_self] += 1
        rebuilt_full.append(word)
        rebuilt_full.append(mate)

    assert sorted(rebuilt_full) == full_sorted
    assert min_self_dist == D
    assert sum(self_dist_hist) == EXPECTED_LOWER and sum(self_dist_hist[:D]) == 0
    assert {d: self_dist_hist[d] for d in range(D, N + 1) if self_dist_hist[d]} == {
        13: 19,
        15: 20,
        19: 8,
    }

    for idx, word in enumerate(full_sorted):
        if idx > 0:
            assert full_sorted[idx - 1] < word
        mate = rc_str(word)
        assert mate in full_set and mate != word

    # Direct character-by-character verification of all C(94, 2) = 4,371 unordered pairs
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

    assert total_pairs == EXPECTED_FULL * (EXPECTED_FULL - 1) // 2 == 4371
    assert min_pair_dist == D
    assert sum(full_dist_hist[:D]) == 0 and sum(full_dist_hist) == total_pairs
    assert {d: full_dist_hist[d] for d in range(D, N + 1)} == {
        13: 1461,
        14: 1544,
        15: 588,
        16: 322,
        17: 128,
        18: 296,
        19: 32,
    }

    # Exact rep-rep and rep-rc(other) histograms across C(47, 2) = 1,081 pairs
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
    assert sum(rep_rep_hist) == EXPECTED_LOWER * (EXPECTED_LOWER - 1) // 2 == 1081
    assert sum(rep_rc_other_hist) == EXPECTED_LOWER * (EXPECTED_LOWER - 1) // 2 == 1081
    for dist in range(D, N + 1):
        assert (
            full_dist_hist[dist]
            == 2 * rep_rep_hist[dist] + 2 * rep_rc_other_hist[dist] + self_dist_hist[dist]
        )

    center_counts_full = {ch: sum(1 for w in full_sorted if w[CENTER_POS] == ch) for ch in "ACGT"}
    assert center_counts_full == {"A": 32, "C": 15, "G": 15, "T": 32}

    sha_reps = hashlib.sha256(("\n".join(reps) + "\n").encode("ascii")).hexdigest()
    sha_full = hashlib.sha256(("\n".join(full_sorted) + "\n").encode("ascii")).hexdigest()

    lb_payload = {
        "n": N,
        "d": D,
        "w": W,
        "size_rc_pairs": EXPECTED_LOWER,
        "size_full_closure": EXPECTED_FULL,
        "coset0_rc_pairs": EXPECTED_C0_PAIRS,
        "coset1_rc_pairs": EXPECTED_C1_PAIRS,
        "parent_code": "two_coset_parity_locked_erc_twisted_T_equivariant_K7_additive_code",
        "algebraic_parameters": {
            "dimension_k": K_DIM,
            "nswap": 3,
            "erc": ERC,
            "g_vec": list(G_VEC),
            "t_vec": list(T_VEC),
            "coset0_shift_sg_sp": [SG0, SP0],
            "coset1_shift_sg_sp": [SG1, SP1],
            "palindromic_delta_sg_sp": [dg_pal, dp_pal],
        },
        "core_C0_weight_enumerator": {str(k): core_wt_hist[k] for k in sorted(core_wt_hist)},
        "coset0_gc_histogram": {str(k): c0_gc_hist[k] for k in sorted(c0_gc_hist)},
        "coset1_gc_histogram": {str(k): c1_gc_hist[k] for k in sorted(c1_gc_hist)},
        "center_base_counts_full_94": center_counts_full,
        "self_rc_excluded_count": 0,
        "direct_literal_all_pairs_checked": total_pairs,
        "minimum_hamming_distance_full": min_pair_dist,
        "minimum_self_rc_distance": min_self_dist,
        "self_rc_distance_histogram": {str(d): self_dist_hist[d] for d in range(D, N + 1)},
        "full_unordered_distance_histogram": {str(d): full_dist_hist[d] for d in range(D, N + 1)},
        "rep_rep_distance_histogram": {str(d): rep_rep_hist[d] for d in range(D, N + 1)},
        "rep_rc_other_distance_histogram": {str(d): rep_rc_other_hist[d] for d in range(D, N + 1)},
        "words_sorted_sha256": sha_reps,
        "full_94_sorted_sha256": sha_full,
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
    """Certify A_4^(GC)(19, 13, 9) <= 451 via 19-term pure-integer dual on S(19, 9), then halve to RC <= 225."""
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
    max_off_states: list[list[int]] = []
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
                        max_off_states = [[r, j, t]]
                    elif val == max_off:
                        max_off_states.append([r, j, t])
                    checked_triples += 1
    assert max_off is not None and checked_triples == 202
    assert diag == 907199818560 and max_off == 2762649792
    assert max_off_states == [[8, 0, 1]]

    floor_val = sum(
        coeff * cell_collisions(a, b, c, d, M_EXCL_GC)
        for a, b, c, d, coeff in CELL_TERMS
    )
    cap_val = M_EXCL_GC * diag + M_EXCL_GC * (M_EXCL_GC - 1) * max_off
    gap_val = floor_val - cap_val
    assert floor_val == 973228696906752 and cap_val == 973226003387904 and gap_val == 2693518848
    assert gap_val > 0

    upper_gc = M_EXCL_GC - 1
    assert upper_gc == EXPECTED_UPPER_GC == 451
    upper_rc = upper_gc // 2
    assert upper_rc == EXPECTED_UPPER == 225
    assert 2 * (upper_rc + 1) > upper_gc
    assert EXPECTED_LOWER <= upper_rc

    # Empirical verification of PSD nonnegativity, occupancy convexity, and dual cap
    # directly on our 94-word closure C union rc(C) in S(19, 9)
    ms = len(full_sorted)
    gm = [0] * ms
    tm = [0] * ms
    for i, word in enumerate(full_sorted):
        gb = 0
        tb = 0
        for p_idx, ch in enumerate(word):
            if ch == "C" or ch == "G":
                gb |= 1 << p_idx
            if ch == "T" or ch == "G":
                tb |= 1 << p_idx
        assert gb.bit_count() == W
        gm[i] = gb
        tm[i] = tb
    counts: dict[tuple[int, int, int], int] = {(0, 0, 0): ms}
    for i in range(ms):
        gi, ti = gm[i], tm[i]
        for j_idx in range(i + 1, ms):
            gj, tj = gm[j_idx], tm[j_idx]
            r = (gi & ~gj).bit_count()
            assert r == (gj & ~gi).bit_count()
            td = ti ^ tj
            jf = (gi & gj & td).bit_count()
            tf = ((~gi & ~gj) & MASK_N & td).bit_count()
            assert 2 * r + jf + tf >= D
            key = (r, jf, tf)
            counts[key] = counts.get(key, 0) + 2

    psd_emp = sum(
        cnt * sum(coeff * psd_kernel(a, b, ell, r, j, t) for a, b, ell, coeff in PSD_TERMS)
        for (r, j, t), cnt in counts.items()
    )
    cell_emp = sum(
        cnt * sum(coeff * cell_kernel(a, b, c, d, r, j, t) for a, b, c, d, coeff in CELL_TERMS)
        for (r, j, t), cnt in counts.items()
    )
    cell_fl = sum(
        coeff * cell_collisions(a, b, c, d, ms)
        for a, b, c, d, coeff in CELL_TERMS
    )
    assert psd_emp >= 0
    assert cell_emp >= cell_fl
    assert psd_emp + cell_emp <= ms * diag + ms * (ms - 1) * max_off

    return {
        "method": "direct_S(19,9)_19term_PSD_plus_occupancy_dual_halved_for_RC",
        "scheme": {"n": N, "w": W, "d": D},
        "m_excluded_gc": M_EXCL_GC,
        "certified_upper_gc": upper_gc,
        "certified_upper_rc": upper_rc,
        "psd_terms": [[a, b, ell, coeff] for a, b, ell, coeff in PSD_TERMS],
        "cell_terms": [[a, b, c, d, coeff] for a, b, c, d, coeff in CELL_TERMS],
        "checked_triples": checked_triples,
        "binding_max_off_states": max_off_states,
        "diag": str(diag),
        "max_off": str(max_off),
        "cap": str(cap_val),
        "floor": str(floor_val),
        "gap": str(gap_val),
        "empirical_witness_closure_94": {
            "closure_size": ms,
            "distinct_rjt_states": len(counts),
            "psd_value": str(psd_emp),
            "cell_value": str(cell_emp),
            "cell_floor": str(cell_fl),
        },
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
        "construction": "two_coset_parity_locked_erc_twisted_T_equivariant_K7_additive_code",
        "lower_bound_certificate": lb_payload,
        "upper_bound_certificate": ub_payload,
    }
    claim = {"interval": [str(EXPECTED_LOWER), str(EXPECTED_UPPER)]}
    print(json.dumps(record, separators=(",", ":")))
    print(json.dumps(claim))


if __name__ == "__main__":
    main()
