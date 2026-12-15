r"""Certified interval for A_4^(GC)(15, 11, 7) in pure Python 3.12 exact integer arithmetic.

Proves:
    43 <= A_4^(GC)(15, 11, 7) <= 77

- Lower bound (43 ordinary constant-GC DNA words):
  Pure projective-geometry 15-line partial-spread construction inside
  Pool45 = PG(5, 2) \ ((V_4 \ {0}) union L), where V_4 = {0..15} is the standard
  4-dimensional subspace of F_2^6 and L = {16, 32, 48} is a disjoint projective line
  (missing 18 points in total, leaving 45 points):
    (1) Partition Pool45 into 15 pairwise disjoint projective lines
        L_i = {G_i, T_i, G_i ^ T_i} (i = 0..14), defining a 64-word F_2-additive
        quaternary code C_64 subset F_4^15 via x_i(u) = (popcount(G_i & u) mod 2,
        popcount(T_i & u) mod 2) for u in F_2^6. Because the 18 missing points
        (V_4 \ {0}) union L meet every hyperplane z^perp of PG(5, 2) in exactly
        16, 10, or 8 points (leaving 15, 21, or 23 points of Pool45 in z^perp,
        i.e., 0, 3, or 4 full lines L_i subset z^perp), every nonzero codeword of
        C_64 has exact Hamming weight in {11, 12, 15} (weight enumerator
        0:1, 11:45, 12:15, 15:3).
    (2) Optimal (7, 7, 1) Walsh-spectrum GC projection: select the 15 GC-bit
        functionals G_0..G_14 across the three V_4-cosets as
            G[0..6]  = 48 + x       (x in P_1 = (1, 5, 7, 9, 10, 13, 14)),  S_i = 1,
            G[7..13] = 32 + (x ^ 12) (x in P_1),                            S_i = 0,
            G[14]    = 16 + 12 = 28,                                        S_14 = 0,
        with zero phase shift (S_p = 0). Then XOR_{i=0}^{14} G_i = 0 (making every
        word of S + C_64 have odd GC weight), and P_1 achieves the unique maximum
        full-rank 7-point F_2^4 Walsh spectrum (k_1, k_3, k_5, k_7) = (11, 3, 1, 1).
        Each of the 11 cosets with |W(u_low)| = 1 lifts to 3 words at GC weight 7
        and each of the remaining 5 cosets lifts to 2 words at GC weight 7, yielding
        11 * 3 + 5 * 2 = 43 distinct 15-letter DNA words of exact GC weight 7 and
        exact 3-distance spectrum {11: 655, 12: 210, 15: 38} across all C(43, 2) = 903
        unordered pairs (zero pairs at d = 13 or d = 14).
  Beats Gaborit-King (2010, first table: 34 v) by +9 words (+26.4706%) and beats
  the doubled reverse-complement benchmark of Gaborit-King (2010, second table:
  18 m) / Aboluion-Smith-Perkins (2012, Table 8: 18) / Limbachiya-Rao-Gupta
  (2016, Table XII: 18) (2 * 18 = 36) by +7 words (+19.4444%).

- Upper bound (77 ordinary constant-GC DNA words):
  1-step GC-Johnson reduction from S(15, 7) to S(14, 6) at d = 11 combined with an
  exact 2-term pure-integer degree-1 occupancy-convexity dual refutation of m = 19
  on S(14, 6) over all 59 admissible (r, j, t) triples with 2r + j + t >= 11:
  for m = 19 words in S(14, 6), total GC-slot collisions >= 466 (off-diag >= 352)
  and AT-slot collisions >= 832 (off-diag >= 680), giving total collisions
  floor = 1,298 > cap = 19 * 14 + 19 * 18 * 3 = 1,292 (positive gap = +6 > 0).
  Hence A_4^(GC)(14, 11, 6) <= 18, and by double-counting GC entries
  7 * A_4^(GC)(15, 11, 7) <= 2 * 15 * 18 = 540 => A_4^(GC)(15, 11, 7) <= floor(540 / 7) = 77
  (-5 words below raw S(15, 7) Delsarte LP 82, -4 below 1-step raw Johnson 81,
  -2 below direct S(15, 7) occupancy-LP 79, and -1 below 1-step AT-Johnson 78).
"""

if not __debug__:
    raise SystemExit(1)

import hashlib
import json
from math import comb

# Primary ordinary constant-GC table cell parameters
N = 15
D = 11
W = 7
W2 = N - W
EXPECTED_LOWER = 43
EXPECTED_UPPER = 77

# Punctured subcode parameters for 1-step GC-Johnson reduction S(15, 7) -> S(14, 6)
N_SUB = N - 1
W_SUB = W - 1
W2_SUB = N_SUB - W_SUB
MASK_SUB = (1 << N_SUB) - 1
M_EXCL_SUB = 19
EXPECTED_UPPER_SUB = 18

# Canonical Pool45 = {16..63} \ {16, 32, 48} 15-line partial spread in PG(5, 2)
P1_LOW = (1, 5, 7, 9, 10, 13, 14)
TRANSLATION_G0 = 12
G_VEC = (49, 53, 55, 57, 58, 61, 62, 33, 34, 37, 38, 41, 43, 45, 28)
T_VEC = (22, 27, 24, 19, 30, 17, 29, 18, 25, 26, 20, 31, 23, 21, 40)
SHIFT_MASK = 0x007F  # Bit i == 1 iff coordinate i is in coset 3 (i in 0..6)

# Encoding (g_bit << 1) | t_bit -> ASCII DNA letter: 00=A, 01=T, 10=C, 11=G
ALPHABET = "ATCG"

# Exact pure-integer 2-term degree-1 occupancy dual certificate on S(14, 6) for m = 19
# (0 PSD terms, 2 degree-1 occupancy cells: GC letter matches (1,0,0,0) and AT letter matches (0,1,0,0))
PSD_TERMS_SUB: tuple[tuple[int, int, int, int], ...] = ()
CELL_TERMS_SUB: tuple[tuple[int, int, int, int, int], ...] = (
    (1, 0, 0, 0, 1),
    (0, 1, 0, 0, 1),
)


def cell_kernel_sub(a: int, b: int, c: int, d: int, r: int, j: int, t: int) -> int:
    """Exact integer occupancy-cell kernel on S(N_SUB, W_SUB) = S(14, 6)."""
    u = W_SUB - r
    v = W2_SUB - r
    if a > u or b > v:
        return 0
    return comb(u - j, a) * comb(v - t, b) * comb(u - a, c) * comb(v - b, d)


def cell_collisions_sub(a: int, b: int, c: int, d: int, m: int) -> int:
    """Exact discrete-convexity minimum sum_{gamma} n_gamma^2 for m words in S(14, 6)."""
    num_cells = (
        comb(N_SUB, a)
        * comb(N_SUB - a, b)
        * comb(N_SUB - a - b, c)
        * comb(N_SUB - a - b - c, d)
        * (1 << (a + b))
    )
    hits = m * comb(W_SUB, a) * comb(W2_SUB, b) * comb(W_SUB - a, c) * comb(W2_SUB - b, d)
    q, e = divmod(hits, num_cells)
    return (num_cells - e) * q * q + e * (q + 1) * (q + 1)


def build_and_verify_lower_bound() -> tuple[dict, list[str]]:
    """Construct the 43-word Pool45 partial-spread code from scratch and certify all invariants."""
    assert len(G_VEC) == N and len(T_VEC) == N

    # 1. Verify exact (7, 7, 1) translated Walsh structure of G_VEC and SHIFT_MASK
    p1_set = frozenset(P1_LOW)
    p2_expected = tuple(sorted(x ^ TRANSLATION_G0 for x in P1_LOW))
    assert len(p1_set) == 7 and all(1 <= x <= 15 for x in P1_LOW)
    assert G_VEC[:7] == tuple(48 + x for x in P1_LOW)
    assert G_VEC[7:14] == tuple(32 + x for x in p2_expected)
    assert G_VEC[14] == 16 + TRANSLATION_G0 == 28
    assert SHIFT_MASK == ((1 << 7) - 1) and SHIFT_MASK.bit_count() == 7

    # Verify sum(G_VEC) == 0 in F_2^6 (forces every shifted word to have odd GC weight)
    xor_g = 0
    for g in G_VEC:
        xor_g ^= g
    assert xor_g == 0

    # Verify full-rank 7-point Walsh spectrum (k_1, k_3, k_5, k_7) = (11, 3, 1, 1) on F_2^4
    walsh_abs_hist: dict[int, int] = {}
    for u_low in range(16):
        s_val = sum(-1 if ((x & u_low).bit_count() & 1) else 1 for x in P1_LOW)
        a_val = abs(s_val)
        walsh_abs_hist[a_val] = walsh_abs_hist.get(a_val, 0) + 1
    assert walsh_abs_hist == {1: 11, 3: 3, 5: 1, 7: 1}
    assert sum(a * a * cnt for a, cnt in walsh_abs_hist.items()) == 16 * 7

    # 2. Verify exact 15-line partial spread partitioning Pool45 = PG(5, 2) \ ((V_4 \ {0}) U L)
    missing_v4 = frozenset(range(1, 16))
    missing_l = frozenset((16, 32, 48))
    expected_pool45 = frozenset(range(1, 64)) - missing_v4 - missing_l
    assert len(expected_pool45) == 45

    lines: list[tuple[int, int, int]] = []
    covered: set[int] = set()
    for i in range(N):
        g_i = G_VEC[i]
        t_i = T_VEC[i]
        gt_i = g_i ^ t_i
        assert g_i != 0 and t_i != 0 and gt_i != 0
        assert len({g_i, t_i, gt_i}) == 3
        for pt in (g_i, t_i, gt_i):
            assert pt in expected_pool45 and pt not in covered
            covered.add(pt)
        lines.append((g_i, t_i, gt_i))
    assert covered == expected_pool45

    # Verify projective hyperplane intersection law on the 18 missing points -> weights in {11, 12, 15}
    missing18 = missing_v4 | missing_l
    hyperplane_hits_hist: dict[int, int] = {}
    for z in range(1, 64):
        m_hits = sum(1 for pt in missing18 if ((pt & z).bit_count() & 1) == 0)
        hyperplane_hits_hist[m_hits] = hyperplane_hits_hist.get(m_hits, 0) + 1
        lines_in_perp = sum(
            1
            for g_i, t_i, _ in lines
            if ((g_i & z).bit_count() & 1) == 0 and ((t_i & z).bit_count() & 1) == 0
        )
        # 31 nonzero points in z^perp = m_hits (missing) + 15 + 2 * lines_in_perp (from 15 disjoint lines)
        assert m_hits + 15 + 2 * lines_in_perp == 31
    assert hyperplane_hits_hist == {8: 45, 10: 15, 16: 3}

    # 3. Generate all 64 codewords of the F_2-affine parent S + C_64 and extract the 43 weight-7 words
    parent_linear_wt_hist: dict[int, int] = {}
    parent_gc_wt_hist: dict[int, int] = {}
    coset_lift_hist: dict[int, int] = {}
    raw_words: list[str] = []

    for u_low in range(16):
        lifts_here = 0
        for top in range(4):
            u = (top << 4) | u_low
            lg_mask = 0
            tp_mask = 0
            for i in range(N):
                if (G_VEC[i] & u).bit_count() & 1:
                    lg_mask |= 1 << i
                if (T_VEC[i] & u).bit_count() & 1:
                    tp_mask |= 1 << i
            lin_wt = (lg_mask | tp_mask).bit_count()
            parent_linear_wt_hist[lin_wt] = parent_linear_wt_hist.get(lin_wt, 0) + 1
            if u != 0:
                assert lin_wt in (11, 12, 15)

            gc_mask = lg_mask ^ SHIFT_MASK
            gc_wt = gc_mask.bit_count()
            assert gc_wt & 1 == 1
            parent_gc_wt_hist[gc_wt] = parent_gc_wt_hist.get(gc_wt, 0) + 1
            if gc_wt == W:
                lifts_here += 1
                chars = []
                for i in range(N):
                    sym = (((gc_mask >> i) & 1) << 1) | ((tp_mask >> i) & 1)
                    chars.append(ALPHABET[sym])
                raw_words.append("".join(chars))
        coset_lift_hist[lifts_here] = coset_lift_hist.get(lifts_here, 0) + 1

    assert parent_linear_wt_hist == {0: 1, 11: 45, 12: 15, 15: 3}
    assert parent_gc_wt_hist == {1: 1, 3: 1, 5: 3, 7: 43, 9: 11, 11: 3, 13: 1, 15: 1}
    assert coset_lift_hist == {2: 5, 3: 11}
    assert 11 * 3 + 5 * 2 == EXPECTED_LOWER

    # 4. Zero-assumption character-by-character verification of all 43 sorted words and 903 pairs
    words = sorted(raw_words)
    assert len(words) == EXPECTED_LOWER
    assert len(set(words)) == EXPECTED_LOWER
    for i in range(EXPECTED_LOWER - 1):
        assert words[i] < words[i + 1]

    letter_counts = {"A": 0, "C": 0, "G": 0, "T": 0}
    for w in words:
        assert len(w) == N
        gc_cnt = 0
        for ch in w:
            assert ch in letter_counts
            letter_counts[ch] += 1
            if ch == "C" or ch == "G":
                gc_cnt += 1
        assert gc_cnt == W

    dist_hist = [0] * (N + 1)
    min_d = N + 1
    for i in range(EXPECTED_LOWER):
        wi = words[i]
        for j in range(i + 1, EXPECTED_LOWER):
            wj = words[j]
            hd = 0
            for k in range(N):
                if wi[k] != wj[k]:
                    hd += 1
            assert hd >= D
            if hd < min_d:
                min_d = hd
            dist_hist[hd] += 1

    assert min_d == D
    assert sum(dist_hist) == comb(EXPECTED_LOWER, 2) == 903
    assert {k: v for k, v in enumerate(dist_hist) if v} == {11: 655, 12: 210, 15: 38}

    words_sha256 = hashlib.sha256(("\n".join(words) + "\n").encode("ascii")).hexdigest()

    lb_payload = {
        "size": EXPECTED_LOWER,
        "min_pairwise_distance": min_d,
        "unordered_pairs_checked": comb(EXPECTED_LOWER, 2),
        "unordered_distance_histogram": dist_hist,
        "unordered_distance_nonzero": {str(k): v for k, v in enumerate(dist_hist) if v},
        "letter_totals": letter_counts,
        "pool45_partial_spread": {
            "missing_v4": [1, 15],
            "missing_line_L": [16, 32, 48],
            "p1_low": list(P1_LOW),
            "translation_g0": TRANSLATION_G0,
            "g_vec": list(G_VEC),
            "t_vec": list(T_VEC),
            "shift_mask_hex": f"0x{SHIFT_MASK:04x}",
            "p1_walsh_abs_spectrum": {str(k): v for k, v in sorted(walsh_abs_hist.items())},
            "coset_lift_counts": {str(k): v for k, v in sorted(coset_lift_hist.items())},
            "hyperplane_missing18_hits": {str(k): v for k, v in sorted(hyperplane_hits_hist.items())},
            "parent_64_linear_weight_dist": {str(k): v for k, v in sorted(parent_linear_wt_hist.items())},
            "parent_64_gc_weight_dist": {str(k): v for k, v in sorted(parent_gc_wt_hist.items())},
        },
        "words_sorted_sha256": words_sha256,
        "words": words,
    }
    return lb_payload, words


def verify_upper_bound(words: list[str]) -> dict:
    """Certify A_4^(GC)(14, 11, 6) <= 18 via exact 2-term occupancy dual, then lift to GC(15, 11, 7) <= 77."""
    for _, _, _, _, coeff in CELL_TERMS_SUB:
        assert coeff > 0

    def score(r: int, j: int, t: int) -> int:
        return sum(coeff * cell_kernel_sub(a, b, c, d, r, j, t) for a, b, c, d, coeff in CELL_TERMS_SUB)

    diag = score(0, 0, 0)
    max_off = None
    max_off_states: list[list[int]] = []
    checked_triples = 0
    for r in range(min(W_SUB, W2_SUB) + 1):
        u = W_SUB - r
        v = W2_SUB - r
        for j in range(u + 1):
            for t in range(v + 1):
                dist_val = 2 * r + j + t
                if dist_val >= D:
                    val = score(r, j, t)
                    # Algebraic identity: (W_SUB - r - j) + (W2_SUB - r - t) == N_SUB - (2r + j + t)
                    assert val == N_SUB - dist_val
                    if max_off is None or val > max_off:
                        max_off = val
                        max_off_states = [[r, j, t]]
                    elif val == max_off:
                        max_off_states.append([r, j, t])
                    checked_triples += 1

    assert max_off is not None and checked_triples == 59
    assert diag == N_SUB == 14 and max_off == N_SUB - D == 3
    assert len(max_off_states) == 21

    floor_gc = cell_collisions_sub(1, 0, 0, 0, M_EXCL_SUB)
    floor_at = cell_collisions_sub(0, 1, 0, 0, M_EXCL_SUB)
    floor_val = sum(
        coeff * cell_collisions_sub(a, b, c, d, M_EXCL_SUB)
        for a, b, c, d, coeff in CELL_TERMS_SUB
    )
    assert floor_gc == 466 and floor_at == 832 and floor_val == 1298
    cap_val = M_EXCL_SUB * diag + M_EXCL_SUB * (M_EXCL_SUB - 1) * max_off
    gap_val = floor_val - cap_val
    assert cap_val == 1292 and gap_val == 6 and gap_val > 0

    # Equivalent off-diagonal matching-pair counts
    off_diag_gc_floor = floor_gc - M_EXCL_SUB * W_SUB
    off_diag_at_floor = floor_at - M_EXCL_SUB * W2_SUB
    off_diag_cap = M_EXCL_SUB * (M_EXCL_SUB - 1) * max_off
    assert off_diag_gc_floor == 352 and off_diag_at_floor == 680
    assert off_diag_gc_floor + off_diag_at_floor == 1032
    assert off_diag_cap == 1026
    assert (off_diag_gc_floor + off_diag_at_floor) - off_diag_cap == gap_val == 6

    # 1-step GC-Johnson reduction S(15, 7) -> S(14, 6)
    upper_sub = M_EXCL_SUB - 1
    assert upper_sub == EXPECTED_UPPER_SUB == 18
    johnson_num = 2 * N * upper_sub
    assert johnson_num == 540
    upper_gc = johnson_num // W
    assert upper_gc == EXPECTED_UPPER == 77
    assert W * (upper_gc + 1) > johnson_num
    assert EXPECTED_LOWER <= upper_gc

    # Empirical check of all 30 GC-coordinate slices of the 43-word witness in S(14, 6)
    total_gc_hits = 0
    max_slice_size = 0
    max_slice_stats: dict = {}
    for pos in range(N):
        for gc_ch in ("C", "G"):
            sl = [w[:pos] + w[pos + 1 :] for w in words if w[pos] == gc_ch]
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
            cell_emp = sum(cnt * score(r, j, t) for (r, j, t), cnt in counts.items())
            cell_fl = sum(
                coeff * cell_collisions_sub(a, b, c, d, ms)
                for a, b, c, d, coeff in CELL_TERMS_SUB
            )
            assert cell_emp >= cell_fl
            assert cell_emp <= ms * diag + ms * (ms - 1) * max_off
            if ms > max_slice_size:
                max_slice_size = ms
                max_slice_stats = {
                    "position": pos,
                    "gc_letter": gc_ch,
                    "slice_size": ms,
                    "cell_value": str(cell_emp),
                    "cell_floor": str(cell_fl),
                }
    assert total_gc_hits == EXPECTED_LOWER * W == 301

    return {
        "method": "1step_GC_Johnson_S(14,6)_2term_occupancy_convexity_dual",
        "subscheme": {"n": N_SUB, "w": W_SUB, "d": D},
        "m_excluded_sub": M_EXCL_SUB,
        "certified_upper_sub": upper_sub,
        "gc_johnson_numerator": johnson_num,
        "gc_johnson_denominator": W,
        "certified_upper_gc": upper_gc,
        "psd_terms": [],
        "cell_terms": [[a, b, c, d, coeff] for a, b, c, d, coeff in CELL_TERMS_SUB],
        "checked_triples": checked_triples,
        "binding_max_off_count": len(max_off_states),
        "binding_max_off_states": max_off_states,
        "diag": str(diag),
        "max_off": str(max_off),
        "floor_gc": str(floor_gc),
        "floor_at": str(floor_at),
        "off_diag_gc_floor": str(off_diag_gc_floor),
        "off_diag_at_floor": str(off_diag_at_floor),
        "off_diag_cap": str(off_diag_cap),
        "cap": str(cap_val),
        "floor": str(floor_val),
        "gap": str(gap_val),
        "empirical_30_gc_slices_checked": 2 * N,
        "empirical_total_gc_hits": total_gc_hits,
        "empirical_largest_slice": max_slice_stats,
    }


def main() -> None:
    lb_payload, words = build_and_verify_lower_bound()
    ub_payload = verify_upper_bound(words)

    record = {
        "problem": "dna-codes-constant-gc-content",
        "table": "GC",
        "n": N,
        "d": D,
        "w": W,
        "lower_bound": EXPECTED_LOWER,
        "upper_bound": EXPECTED_UPPER,
        "construction": "Pool45_PG(5,2)_15line_partial_spread_optimal_7_7_1_Walsh_GC_projection",
        "lower_bound_certificate": lb_payload,
        "upper_bound_certificate": ub_payload,
    }
    claim = {"interval": [str(EXPECTED_LOWER), str(EXPECTED_UPPER)]}
    print(json.dumps(record, separators=(",", ":")))
    print(json.dumps(claim))


if __name__ == "__main__":
    main()
