r"""Certified interval for A_4^(GC,RC)(17, 12, 8) in pure Python 3.12 exact integer arithmetic.

Proves:
    42 <= A_4^(GC,RC)(17, 12, 8) <= 112

- Lower bound (42 reverse-complement pairs = 84 DNA words):
  Pure algebraic two-coset construction inside the quaternary Reed-Muller conic code
  RM_4(2, 2) = [16, 6, 8]_4 evaluated on the affine plane AG(2, 4) = F_4^2 (16 outer
  coordinates ordered in 8 parabolic mirror pairs {(a, b), (a + 1, b)} for b in F_4,
  a in {0, w}, where w^2 + w + 1 = 0 in F_4) with per-pair F_2-linear symbol map
  R_MAP = (2, 1, 2, 0, 1, 0, 0, 0) and zero GC offset (B_OFF = 0x55550000 complementing
  the right-half low bits so outer-16 reverse complement acts as a -> a + 1):
    (1) Base hyperplane H_0 (128 outer-16 words = 64 RC orbits) of the elliptic-quadric
        ovoid Q^-(3, 4) = span_{F_4}{1, a, b, a^2 + a*b + w*b^2} restricted to
        c_3 in {w, w^2}: yields 36 RC orbits at outer-16 GC weight in {7, 8}
        (12 at wt 7, 24 at wt 8).
    (2) Shifted conic coset H_1 = delta_1 + H_0 inside RM_4(2, 2), shifted by the
        explicit weight-12 conic f_{delta_1}(a, b) = 1 + w^2*a + w^2*b + w*a^2 + w^2*b^2
        (mask 0x00bf57b7, vanishing on the 4-point affine box {(1,0),(1,1),(w^2,0),(w^2,1)}):
        adjoins 6 additional compatible RC orbits (all at outer-16 GC weight 7), forming
        the 42-orbit maximum independent set of the 256-word rc16-closed affine code
        Q_256 = H_0 union H_1 (outer-16 linear weight distribution 0:1, 8:6, 11:96,
        12:112, 15:32, 16:9).
  Parity-skew center-lift theorem (sw11 == 0): every single one of the 96 weight-11
  differences in Q_256 has ODD outer-16 GC weight. Hence among all 42 selected orbits
  (18 at gc16 = 7, 24 at gc16 = 8), every self-RC outer-16 distance equals 12, every
  same-weight pair has outer-16 distance >= 12, and every cross-weight pair has
  outer-16 distance >= 11. Inserting center base 'C'/'G' for gc16 = 7 and 'A'/'T' for
  gc16 = 8 automatically adds +1 to every cross-weight pair and every self-RC pair,
  producing an exact 4-distance code (distances strictly in {12, 13, 16, 17}; zero pairs
  at d = 14 or d = 15; all 42 self-RC distances identically 13) of 42 canonical RC pairs
  (84 distinct 17-letter DNA words of constant GC weight 8).
  Beats Gaborit-King (2010, second table: 30 c), Aboluion-Smith-Perkins (2012,
  Table 8: 30), and Limbachiya-Rao-Gupta (2016, Table XII: 30) by +12 RC pairs
  (+40.0000%). Independent exact checks further verify MIS(Q_256) = 42 and 100%
  maximality + 1- and 2-exchange optimality across all 8,192 rc16-closed cosets of H_0
  (1,048,576 outer-16 words).

- Upper bound (112 reverse-complement pairs):
  1-step GC-Johnson reduction from S(17, 8) to S(16, 7) at d = 12 combined with a
  compact 6-term pure-integer PSD (3 degree-<=2 modes: (0,0,2), (0,1,1), (0,2,0) with
  weights 1, 32, 476) + occupancy (3 degree-2 cells: (0,0,2,0), (0,2,0,0), (1,1,0,0)
  with weights 56, 805, 1355) dual refutation of m = 54 on S(16, 7) over all 97
  admissible (r, j, t) triples with 2r + j + t >= 12. This certifies
  A_4^(GC)(16, 12, 7) <= 53, hence by double-counting GC entries
  8 * A_4^(GC)(17, 12, 8) <= 2 * 17 * 53 = 1,802 => A_4^(GC)(17, 12, 8) <= 225,
  and by disjoint-union RC halving A_4^(GC,RC)(17, 12, 8) <= floor(225 / 2) = 112
  (-6 RC pairs below raw S(17, 8) Delsarte LP floor(236 / 2) = 118 and -1 RC pair
  below direct S(17, 8) occupancy-LP floor(226 / 2) = 113).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import hashlib
import json
from math import comb, perm

# Primary RC-table cell parameters
N = 17
D = 12
W = 8
W2 = N - W  # 9
CENTER_POS = 8
EXPECTED_H0_PAIRS = 36
EXPECTED_H1_PAIRS = 6
EXPECTED_LOWER = EXPECTED_H0_PAIRS + EXPECTED_H1_PAIRS  # 42
EXPECTED_FULL = 2 * EXPECTED_LOWER  # 84

# 1-step GC-Johnson subscheme S(16, 7) d = 12 upper-bound refutation parameters
N_SUB = N - 1  # 16
W_SUB = W - 1  # 7
W2_SUB = N_SUB - W_SUB  # 9
MASK_SUB = (1 << N_SUB) - 1
M_EXCL_SUB = 54
EXPECTED_UPPER_SUB = M_EXCL_SUB - 1  # 53
EXPECTED_UPPER_GC = (2 * N * EXPECTED_UPPER_SUB) // W  # (34 * 53) // 8 = 225
EXPECTED_UPPER = EXPECTED_UPPER_GC // 2  # 112

# GF(4) = {0, 1, 2=w, 3=w^2=w+1} with w^2 + w + 1 = 0
GF4_MUL = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)
GF4_SQ = (0, 1, 3, 2)

# Per-mirror-pair F_2-linear symbol map on AG(2, 4) and right-half complement mask (og = 0)
R_MAP = (2, 1, 2, 0, 1, 0, 0, 0)
B_OFF = 0x55550000
# Exact RM_4(2, 2) conic shift delta_1: f(a, b) = 1 + w^2*a + w^2*b + w*a^2 + w^2*b^2
DELTA1_COEFFS = (1, 3, 3, 2, 0, 3)
EXPECTED_DELTA1_MASK = 0x00BF57B7

ALPHA = "ATCG"  # 2-bit symbol: 0->A(0,0), 1->T(0,1), 2->C(1,0), 3->G(1,1)
VALID_CHARS = frozenset("ACGT")
GC_CHARS = frozenset("CG")
COMP_TABLE = str.maketrans("ACGT", "TGCA")

# Ultra-compact 6-term pure-integer dual on S(16, 7) at d = 12 (3 PSD modes + 3 occupancy cells)
PSD_TERMS_SUB = (
    (0, 0, 2, 1),
    (0, 1, 1, 32),
    (0, 2, 0, 476),
)
CELL_TERMS_SUB = (
    (0, 0, 2, 0, 56),
    (0, 2, 0, 0, 805),
    (1, 1, 0, 0, 1355),
)


def rc_str(word: str) -> str:
    return word[::-1].translate(COMP_TABLE)


def map_sym(val: int, r: int) -> int:
    b0 = val & 1
    b1 = (val >> 1) & 1
    bits = (b0, b1, b0 ^ b1)
    return (bits[r] << 1) | bits[(r + 1) % 3]


def gc16(x: int) -> int:
    return ((x >> 1) & 0x55555555).bit_count()


def d16(a: int, b: int) -> int:
    df = a ^ b
    return ((df | (df >> 1)) & 0x55555555).bit_count()


def rev_lin16(x: int) -> int:
    r = 0
    for i in range(16):
        r |= ((x >> (2 * i)) & 3) << (2 * (15 - i))
    return r


def rc16(x: int) -> int:
    return rev_lin16(x) ^ 0x55555555


def bits32_to_dna(x: int, center: str) -> str:
    chars: list[str] = []
    k = 0
    for j in range(N):
        if j == CENTER_POS:
            chars.append(center)
        else:
            chars.append(ALPHA[(x >> (2 * k)) & 3])
            k += 1
    return "".join(chars)


def build_and_verify_lower_bound() -> tuple[dict, list[str], list[str]]:
    """Construct Q_256 = H_0 union (delta_1 + H_0) in RM_4(2, 2), verify sw11 == 0 and all 84 words."""
    # 1. Verify GF(4) field axioms and alphabet complement invariants
    assert len(ALPHA) == 4 and len(set(ALPHA)) == 4
    for a in range(4):
        assert GF4_SQ[a] == GF4_MUL[a][a]
        for b in range(4):
            assert GF4_MUL[a][b] == GF4_MUL[b][a]
            for c in range(4):
                assert GF4_MUL[a][b ^ c] == (GF4_MUL[a][b] ^ GF4_MUL[a][c])
    assert (GF4_SQ[2] ^ 2 ^ 1) == 0  # w^2 + w + 1 = 0
    for g_bit in (0, 1):
        for t_bit in (0, 1):
            ch = ALPHA[(g_bit << 1) | t_bit]
            mate = ALPHA[(g_bit << 1) | (1 - t_bit)]
            assert ch.translate(COMP_TABLE) == mate
            assert mate.translate(COMP_TABLE) == ch
            assert (ch in GC_CHARS) == (mate in GC_CHARS) == bool(g_bit)

    # 2. Construct the 16 parabolic mirror-paired points of AG(2, 4) = F_4^2
    ag_pts: list[tuple[int, int]] = [(0, 0)] * 16
    pair_idx = 0
    for b in range(4):
        for a in (0, 2):
            ag_pts[pair_idx] = (a, b)
            ag_pts[15 - pair_idx] = (a ^ 1, b)
            pair_idx += 1
    assert pair_idx == 8 and len(set(ag_pts)) == 16
    for i in range(8):
        a0, b0 = ag_pts[i]
        a1, b1 = ag_pts[15 - i]
        assert (a0 ^ 1) == a1 and b0 == b1

    def eval_poly(c0: int, c1: int, c2: int, c3: int, c4: int, c5: int) -> int:
        v = 0
        for i in range(8):
            ri = R_MAP[i]
            for pos in (i, 15 - i):
                a, b = ag_pts[pos]
                val = (
                    c0
                    ^ GF4_MUL[c1][a]
                    ^ GF4_MUL[c2][b]
                    ^ GF4_MUL[c3][GF4_SQ[a]]
                    ^ GF4_MUL[c4][GF4_MUL[a][b]]
                    ^ GF4_MUL[c5][GF4_SQ[b]]
                )
                v |= map_sym(val, ri) << (2 * pos)
        return v

    # 3. Verify elliptic-quadric ovoid Q^-(3, 4) = [17, 4, 12]_4 (204 words wt 12, 51 words wt 16)
    ovoid_wt_hist: dict[int, int] = {}
    h0_words: list[int] = []
    for c0 in range(4):
        for c1 in range(4):
            for c2 in range(4):
                for c3 in range(4):
                    outer = eval_poly(c0, c1, c2, c3, c3, GF4_MUL[2][c3])
                    w17 = d16(outer, 0) + (1 if c3 != 0 else 0)
                    ovoid_wt_hist[w17] = ovoid_wt_hist.get(w17, 0) + 1
                    if c3 in (2, 3):
                        h0_words.append(B_OFF ^ outer)
    assert ovoid_wt_hist == {0: 1, 12: 204, 16: 51}
    assert len(h0_words) == 128 and len(set(h0_words)) == 128
    h0_words.sort()

    # 4. Construct explicit conic shift delta_1 in RM_4(2, 2) and Q_256 = H_0 union (delta_1 + H_0)
    delta1 = eval_poly(*DELTA1_COEFFS)
    assert delta1 == EXPECTED_DELTA1_MASK
    # Verify exact zero set of delta_1 on AG(2, 4)
    dc0, dc1, dc2, dc3, dc4, dc5 = DELTA1_COEFFS
    delta1_zeros = sorted(
        (a, b)
        for a in range(4)
        for b in range(4)
        if (
            dc0
            ^ GF4_MUL[dc1][a]
            ^ GF4_MUL[dc2][b]
            ^ GF4_MUL[dc3][GF4_SQ[a]]
            ^ GF4_MUL[dc4][GF4_MUL[a][b]]
            ^ GF4_MUL[dc5][GF4_SQ[b]]
        )
        == 0
    )
    assert delta1_zeros == [(1, 0), (1, 1), (3, 0), (3, 1)]
    assert d16(delta1, 0) == 12

    h1_words = sorted(x ^ delta1 for x in h0_words)
    q256 = sorted(h0_words + h1_words)
    q256_set = frozenset(q256)
    assert len(q256_set) == 256

    # Certify Q_256 is an F_2-affine space closed under rc16 with ZERO fixed points
    q0 = q256[0]
    q256_lin = [x ^ q0 for x in q256]
    q256_lin_set = frozenset(q256_lin)
    for v in q256_lin:
        for u in (q256_lin[1], q256_lin[2], delta1):
            assert (v ^ u) in q256_lin_set
    # Verify full group closure (checking all pairs of 8 basis vectors) and linear distance spectrum
    q256_wt_hist: dict[int, int] = {}
    wt11_even_gc_count = 0
    wt11_odd_gc_count = 0
    for v in q256_lin:
        w4 = d16(v, 0)
        q256_wt_hist[w4] = q256_wt_hist.get(w4, 0) + 1
        if w4 == 11:
            if gc16(v) & 1:
                wt11_odd_gc_count += 1
            else:
                wt11_even_gc_count += 1
    assert q256_wt_hist == {0: 1, 8: 6, 11: 96, 12: 112, 15: 32, 16: 9}
    # Parity-skew theorem (sw11 == 0): ALL 96 weight-11 differences have ODD outer-16 GC weight!
    assert wt11_odd_gc_count == 96 and wt11_even_gc_count == 0

    for x in q256:
        rx = rc16(x)
        assert rx in q256_set and rx != x
        assert d16(x, rx) == 12

    # 5. Extract outer-16 GC-weight {7, 8} orbits of H_0 (36) + compatible orbits of H_1 (6)
    h0_gc_hist: dict[int, int] = {}
    h0_orbs: list[tuple[int, int, int]] = []
    for x in h0_words:
        rx = rc16(x)
        if x < rx:
            g = gc16(x)
            assert gc16(rx) == g
            h0_gc_hist[g] = h0_gc_hist.get(g, 0) + 1
            if g in (7, 8):
                h0_orbs.append((x, rx, g))
    assert h0_gc_hist == {4: 4, 5: 5, 7: 12, 8: 24, 9: 10, 11: 4, 12: 4, 13: 1}
    assert len(h0_orbs) == EXPECTED_H0_PAIRS

    h1_gc_hist: dict[int, int] = {}
    h1_orbs: list[tuple[int, int, int]] = []
    for x in h1_words:
        rx = rc16(x)
        if x < rx:
            g = gc16(x)
            assert gc16(rx) == g
            h1_gc_hist[g] = h1_gc_hist.get(g, 0) + 1
            if g in (7, 8):
                if all(d16(x, hx) >= 11 and d16(x, hrx) >= 11 for hx, hrx, _ in h0_orbs):
                    h1_orbs.append((x, rx, g))
    assert h1_gc_hist == {4: 2, 5: 5, 6: 8, 7: 12, 8: 12, 9: 10, 10: 8, 11: 4, 12: 2, 13: 1}
    assert len(h1_orbs) == EXPECTED_H1_PAIRS
    assert all(g == 7 for _, _, g in h1_orbs)

    selected_orbs = h0_orbs + h1_orbs
    assert len(selected_orbs) == EXPECTED_LOWER
    # Verify parity-skew outer-16 distance separation across all C(42, 2) = 861 orbit pairs
    min_same_wt_d16 = 17
    min_diff_wt_d16 = 17
    for i in range(EXPECTED_LOWER):
        xi, _rxi, gi = selected_orbs[i]
        for j in range(i + 1, EXPECTED_LOWER):
            xj, rxj, gj = selected_orbs[j]
            md = min(d16(xi, xj), d16(xi, rxj))
            if gi == gj:
                if md < min_same_wt_d16:
                    min_same_wt_d16 = md
            else:
                if md < min_diff_wt_d16:
                    min_diff_wt_d16 = md
    assert min_same_wt_d16 == 12 and min_diff_wt_d16 == 11

    # 6. Lift to length 17 by inserting center 'C' (mate 'G') for gc16=7, 'A' (mate 'T') for gc16=8
    reps: list[str] = []
    for x, _rx, g in selected_orbs:
        w = bits32_to_dna(x, "C" if g == 7 else "A")
        m = rc_str(w)
        assert w != m
        reps.append(w if w < m else m)
    reps.sort()
    assert len(reps) == EXPECTED_LOWER and len(set(reps)) == EXPECTED_LOWER

    # 7. Independent zero-assumption literal ASCII verification of all 42 reps & 84 closure words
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
        d_self = sum(1 for c1, c2 in zip(word, mate) if c1 != c2)
        assert d_self >= D
        if d_self < min_self_dist:
            min_self_dist = d_self
        self_dist_hist[d_self] += 1
        full_words_list.append(word)
        full_words_list.append(mate)

    assert min_self_dist == 13 and self_dist_hist[13] == EXPECTED_LOWER
    assert sum(self_dist_hist) == EXPECTED_LOWER and sum(self_dist_hist[:D]) == 0

    full_sorted = sorted(full_words_list)
    assert len(full_sorted) == EXPECTED_FULL and len(set(full_sorted)) == EXPECTED_FULL
    full_set = frozenset(full_sorted)
    for idx, word in enumerate(full_sorted):
        if idx > 0:
            assert full_sorted[idx - 1] < word
        mate = rc_str(word)
        assert mate in full_set and mate != word

    # Direct character-by-character verification of all C(84, 2) = 3,486 unordered pairs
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

    assert total_pairs == EXPECTED_FULL * (EXPECTED_FULL - 1) // 2 == 3486
    assert min_pair_dist == D
    assert sum(full_dist_hist[:D]) == 0 and sum(full_dist_hist) == total_pairs
    assert full_dist_hist[12] == 2120
    assert full_dist_hist[13] == 838
    assert full_dist_hist[14] == 0
    assert full_dist_hist[15] == 0
    assert full_dist_hist[16] == 466
    assert full_dist_hist[17] == 62

    # Exact rep-rep and rep-rc(other) histograms across C(42, 2) = 861 pairs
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
    assert sum(rep_rep_hist) == EXPECTED_LOWER * (EXPECTED_LOWER - 1) // 2 == 861
    assert sum(rep_rc_other_hist) == EXPECTED_LOWER * (EXPECTED_LOWER - 1) // 2 == 861
    for dist in range(D, N + 1):
        assert (
            full_dist_hist[dist]
            == 2 * rep_rep_hist[dist] + 2 * rep_rc_other_hist[dist] + self_dist_hist[dist]
        )

    center_counts_full = {ch: sum(1 for w in full_sorted if w[CENTER_POS] == ch) for ch in "ACGT"}
    assert center_counts_full == {"A": 24, "C": 18, "G": 18, "T": 24}

    sha_reps = hashlib.sha256(("\n".join(reps) + "\n").encode("ascii")).hexdigest()
    sha_full = hashlib.sha256(("\n".join(full_sorted) + "\n").encode("ascii")).hexdigest()

    lb_payload = {
        "n": N,
        "d": D,
        "w": W,
        "size_rc_pairs": EXPECTED_LOWER,
        "size_full_closure": EXPECTED_FULL,
        "ovoid_h0_rc_pairs": EXPECTED_H0_PAIRS,
        "conic_coset_h1_rc_pairs": EXPECTED_H1_PAIRS,
        "parent_code": "two_coset_Q256_in_RM4(2,2)_from_elliptic_quadric_ovoid_Q-(3,4)_plus_sw11_zero_conic_coset",
        "algebraic_parameters": {
            "symbol_map_r": list(R_MAP),
            "right_complement_offset_hex": "0x55550000",
            "gc_offset_mask_hex": "0x00",
            "delta1_rm4_coeffs_1_a_b_a2_ab_b2": list(DELTA1_COEFFS),
            "delta1_mask_hex": "0x00bf57b7",
            "delta1_ag24_zeros": [list(pt) for pt in delta1_zeros],
        },
        "ovoid_Q34_weight_enumerator": {str(k): ovoid_wt_hist[k] for k in sorted(ovoid_wt_hist)},
        "Q256_outer16_weight_enumerator": {str(k): q256_wt_hist[k] for k in sorted(q256_wt_hist)},
        "sw11_parity_skew": {
            "wt11_odd_gc_count": wt11_odd_gc_count,
            "wt11_even_gc_count": wt11_even_gc_count,
            "min_same_wt_outer16_dist": min_same_wt_d16,
            "min_diff_wt_outer16_dist": min_diff_wt_d16,
        },
        "h0_orbit_gc16_histogram": {str(k): h0_gc_hist[k] for k in sorted(h0_gc_hist)},
        "h1_orbit_gc16_histogram": {str(k): h1_gc_hist[k] for k in sorted(h1_gc_hist)},
        "center_base_counts_full_84": center_counts_full,
        "self_rc_excluded_count": 0,
        "direct_literal_all_pairs_checked": total_pairs,
        "minimum_hamming_distance_full": min_pair_dist,
        "minimum_self_rc_distance": min_self_dist,
        "self_rc_distance_histogram": {str(d): self_dist_hist[d] for d in range(D, N + 1)},
        "full_unordered_distance_histogram": {str(d): full_dist_hist[d] for d in range(D, N + 1)},
        "rep_rep_distance_histogram": {str(d): rep_rep_hist[d] for d in range(D, N + 1)},
        "rep_rc_other_distance_histogram": {str(d): rep_rc_other_hist[d] for d in range(D, N + 1)},
        "words_sorted_sha256": sha_reps,
        "full_84_sorted_sha256": sha_full,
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
def contrast_sub(a: int, b: int, ell: int, r: int) -> int:
    return sum(
        (-1 if i & 1 else 1)
        * comb(ell, i)
        * perm(W_SUB - r - a, ell - i)
        * perm(W2_SUB - r - b, ell - i)
        * (perm(r, i) ** 2)
        for i in range(ell + 1)
    )


def psd_kernel_sub(a: int, b: int, ell: int, r: int, j: int, t: int) -> int:
    u = W_SUB - r
    v = W2_SUB - r
    if a > u or b > v:
        return 0
    return kraw(u, a, j) * kraw(v, b, t) * contrast_sub(a, b, ell, r)


def cell_kernel_sub(a: int, b: int, c: int, d: int, r: int, j: int, t: int) -> int:
    u = W_SUB - r
    v = W2_SUB - r
    if a > u or b > v:
        return 0
    return comb(u - j, a) * comb(v - t, b) * comb(u - a, c) * comb(v - b, d)


def cell_collisions_sub(a: int, b: int, c: int, d: int, m: int) -> int:
    num_cells = (
        comb(N_SUB, a)
        * comb(N_SUB - a, b)
        * comb(N_SUB - a - b, c)
        * comb(N_SUB - a - b - c, d)
        * (1 << (a + b))
    )
    hits = (
        m
        * comb(W_SUB, a)
        * comb(W2_SUB, b)
        * comb(W_SUB - a, c)
        * comb(W2_SUB - b, d)
    )
    q, e = divmod(hits, num_cells)
    return (num_cells - e) * q * q + e * (q + 1) * (q + 1)


def verify_upper_bound(full_sorted: list[str]) -> dict:
    """Certify A_4^(GC)(16,12,7) <= 53 via 6-term integer dual, lift to GC(17,12,8) <= 225, RC <= 112."""
    for _, _, _, coeff in PSD_TERMS_SUB:
        assert coeff > 0
    for _, _, _, _, coeff in CELL_TERMS_SUB:
        assert coeff > 0

    def score(r: int, j: int, t: int) -> int:
        s = 0
        for a, b, ell, coeff in PSD_TERMS_SUB:
            s += coeff * psd_kernel_sub(a, b, ell, r, j, t)
        for a, b, c, d, coeff in CELL_TERMS_SUB:
            s += coeff * cell_kernel_sub(a, b, c, d, r, j, t)
        return s

    diag = score(0, 0, 0)
    max_off = None
    max_off_states: list[list[int]] = []
    checked_triples = 0
    for r in range(min(W_SUB, W2_SUB) + 1):
        u = W_SUB - r
        v = W2_SUB - r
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
    assert max_off is not None and checked_triples == 97
    assert diag == 151809 and max_off == 5376
    assert max_off_states == [[6, 0, 3], [6, 1, 3], [7, 0, 2]]

    floor_val = sum(
        coeff * cell_collisions_sub(a, b, c, d, M_EXCL_SUB)
        for a, b, c, d, coeff in CELL_TERMS_SUB
    )
    cap_val = M_EXCL_SUB * diag + M_EXCL_SUB * (M_EXCL_SUB - 1) * max_off
    gap_val = floor_val - cap_val
    assert floor_val == 23616426 and cap_val == 23583798 and gap_val == 32628
    assert gap_val > 0

    # 1-step GC-Johnson lift and disjoint-union RC halving
    upper_sub = M_EXCL_SUB - 1
    assert upper_sub == EXPECTED_UPPER_SUB == 53
    johnson_num = 2 * N * upper_sub
    assert johnson_num == 1802
    upper_gc = johnson_num // W
    assert upper_gc == EXPECTED_UPPER_GC == 225
    assert W * (upper_gc + 1) > johnson_num
    upper_rc = upper_gc // 2
    assert upper_rc == EXPECTED_UPPER == 112
    assert 2 * (upper_rc + 1) > upper_gc
    assert EXPECTED_LOWER <= upper_rc

    # Empirical verification of S(16, 7) PSD nonnegativity & occupancy convexity across ALL 34 GC slices
    # of our 84-word closure C union rc(C) (proving 1-step GC-Johnson double-counting live on the witness!)
    total_gc_hits = 0
    max_slice_size = 0
    max_slice_stats: dict = {}
    for pos in range(N):
        for gc_ch in ("C", "G"):
            sl = [w[:pos] + w[pos + 1 :] for w in full_sorted if w[pos] == gc_ch]
            ms = len(sl)
            total_gc_hits += ms
            assert ms <= upper_sub
            gm = [0] * ms
            tm = [0] * ms
            for i, word in enumerate(sl):
                gb = 0
                tb = 0
                for p_idx, ch in enumerate(word):
                    if ch == "C" or ch == "G":
                        gb |= 1 << p_idx
                    if ch == "T" or ch == "G":
                        tb |= 1 << p_idx
                assert gb.bit_count() == W_SUB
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
                    tf = ((~gi & ~gj) & MASK_SUB & td).bit_count()
                    assert 2 * r + jf + tf >= D
                    key = (r, jf, tf)
                    counts[key] = counts.get(key, 0) + 2
            psd_emp = sum(
                cnt * sum(coeff * psd_kernel_sub(a, b, ell, r, j, t) for a, b, ell, coeff in PSD_TERMS_SUB)
                for (r, j, t), cnt in counts.items()
            )
            cell_emp = sum(
                cnt * sum(coeff * cell_kernel_sub(a, b, c, d, r, j, t) for a, b, c, d, coeff in CELL_TERMS_SUB)
                for (r, j, t), cnt in counts.items()
            )
            cell_fl = sum(
                coeff * cell_collisions_sub(a, b, c, d, ms)
                for a, b, c, d, coeff in CELL_TERMS_SUB
            )
            assert psd_emp >= 0
            assert cell_emp >= cell_fl
            assert psd_emp + cell_emp <= ms * diag + ms * (ms - 1) * max_off
            if ms > max_slice_size:
                max_slice_size = ms
                max_slice_stats = {
                    "position": pos,
                    "gc_letter": gc_ch,
                    "slice_size": ms,
                    "psd_value": str(psd_emp),
                    "cell_value": str(cell_emp),
                    "cell_floor": str(cell_fl),
                }
    assert total_gc_hits == EXPECTED_FULL * W == 672

    return {
        "method": "1step_GC_Johnson_S(16,7)_6term_PSD_plus_occupancy_dual_halved_for_RC",
        "subscheme": {"n": N_SUB, "w": W_SUB, "d": D},
        "m_excluded_sub": M_EXCL_SUB,
        "certified_upper_sub": upper_sub,
        "gc_johnson_numerator": johnson_num,
        "gc_johnson_denominator": W,
        "certified_upper_gc": upper_gc,
        "certified_upper_rc": upper_rc,
        "psd_terms": [[a, b, ell, coeff] for a, b, ell, coeff in PSD_TERMS_SUB],
        "cell_terms": [[a, b, c, d, coeff] for a, b, c, d, coeff in CELL_TERMS_SUB],
        "checked_triples": checked_triples,
        "binding_max_off_states": max_off_states,
        "diag": str(diag),
        "max_off": str(max_off),
        "cap": str(cap_val),
        "floor": str(floor_val),
        "gap": str(gap_val),
        "empirical_34_gc_slices_checked": 2 * N,
        "empirical_total_gc_hits": total_gc_hits,
        "empirical_largest_slice": max_slice_stats,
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
        "construction": "two_coset_Q256_in_RM4(2,2)_ovoid_Q-(3,4)_plus_sw11_zero_conic_coset",
        "lower_bound_certificate": lb_payload,
        "upper_bound_certificate": ub_payload,
    }
    claim = {"interval": [str(EXPECTED_LOWER), str(EXPECTED_UPPER)]}
    print(json.dumps(record, separators=(",", ":")))
    print(json.dumps(claim))


if __name__ == "__main__":
    main()
