r"""Exact pure-integer certificate for 79 <= A_4^{GC,RC}(13, 8, 6) <= 383.

Lower bound (79 reverse-complement pairs = 158 distinct 13-letter DNA words):
  Discovered by seeding from a 76-pair (152-word) single-coset center-parity-
  locked e_rc-twisted T-equivariant K = 8 additive quaternary core (100% even
  GC weight across all 256 words, 59.375% hitting w = 6, already +13.43% over
  owhs/DNA_GC_codes_2026 = 67 and +22.58% over Gaborit-King / Aboluion-Smith-
  Perkins / Limbachiya-Rao-Gupta = 62), then climbing 76 -> 77 -> 78 -> 79 via
  full-universe S(13, 6) exact-clique large-neighborhood search. All 79 sorted
  canonical 13-letter representatives (158 closure words) are verified directly
  character-by-character from scratch (length 13, alphabet {A, C, G, T}, exact
  GC weight 6, distinctness, rc-closure, odd self-RC distance >= 9, and all
  C(158, 2) = 12,403 pairwise Hamming distances >= 8).

Upper bound (A_4^{GC,RC}(13, 8, 6) <= 383, cutting -39 RC pairs below raw
S(13, 6) Delsarte LP floor(845.983/2) = 422):
  1. Elementary degree-1 exact-letter occupancy discrete convexity on S(10, 4)
     at d = 8 refutes m = 13: every pair agrees in <= 2 coordinates (cap =
     13 * 10 + 13 * 12 * 2 = 442), while 52 GC symbols across 20 buckets (>= 140)
     plus 78 AT symbols across 20 buckets (>= 306) force >= 446 > 442 (gap +4),
     certifying A_4^{GC}(10, 8, 4) <= 12.
  2. Three-step exact integer constant-GC Johnson recursion:
       S(10, 4) -> S(11, 4): A_4^{GC}(11, 8, 4) <= (2 * 11 * 12) // 7 = 37
       S(11, 4) -> S(12, 5): A_4^{GC}(12, 8, 5) <= (2 * 12 * 37) // 5 = 177
       S(12, 5) -> S(13, 6): A_4^{GC}(13, 8, 6) <= (2 * 13 * 177) // 6 = 767
  3. Disjoint-union RC halving: every x in C has d_H(x, rc(x)) >= 8 > 0, so
     C and rc(C) are disjoint and 2 * K <= 767 ==> K <= 767 // 2 = 383.

Uses pure Python 3.12 stdlib exact integer arithmetic (zero floats, zero
floating-point division, zero ctypes) and rejects -O / -OO.
"""

if not __debug__:
    raise SystemExit(1)

import hashlib
import json
from math import comb

N = 13
D = 8
W = 6
LOWER_BOUND = 79
UPPER_BOUND = 383

ALPHABET = ("A", "C", "G", "T")
GC_SET = frozenset(("C", "G"))
COMP_MAP = {"A": "T", "T": "A", "C": "G", "G": "C"}

# 76-pair parity-locked e_rc-twisted T-equivariant K = 8 algebraic seed core:
# T swaps bit pairs (0,1), (2,3), (4,5) and fixes bits 6, 7; e_rc = 128 = 2^7.
CORE_K = 8
CORE_NSWAP = 3
CORE_ERC = 128
CORE_G_VEC = (21, 20, 253, 220, 56, 210, 15, 225, 52, 236, 254, 40, 42)
CORE_T_VEC = (92, 95, 222, 86, 208, 156, 207, 172, 224, 105, 237, 111, 108)
CORE_SG0 = 6097
CORE_SP0 = 6656

# 79 sorted canonical 13-letter DNA representatives (min(w, rc(w))).
CANONICAL_REPS = (
    "AAACACAACACGG", "AAAGAGACGCGAA", "AAAGGTGGGACTT", "AACCCCTGTGTAA",
    "AACGCGATATAGG", "AACGTTGAAGTCC", "AAGATTAGGCTGG", "AATTACCGTTCCC",
    "AATTGATCTGGGG", "ACAAGGATTCCTG", "ACACTGGAGTATC", "ACATAACCACCGT",
    "ACATGCTGAAGCA", "ACCATGACCTTCA", "ACGCCATCAATTG", "ACGGCTTATCACA",
    "ACTCAATTGGCCA", "ACTCACGATCGAT", "ACTGATTGCTGTG", "AGACAGCGCTTAT",
    "AGACGTACCGATA", "AGAGAAGTTGGTC", "AGAGGATAGTTCG", "AGCCTTTTTAGCG",
    "AGCGTATGACCTA", "AGGACCTTGTGTA", "AGGATAGAGGCAT", "AGGTTGTTCCAAC",
    "AGTAACACACACG", "AGTAGAGGAATGC", "ATATGTCACTGGC", "ATCACAAACCGAG",
    "ATCATCGTCACTC", "ATCTCTTCGACGA", "ATGCTGAAAGGGA", "ATGGTCTCTTCAG",
    "ATTCATCCGCTTC", "ATTCGGTGGAAAG", "ATTGGCATCCTGA", "CAAATCAGCTGAC",
    "CACGTACCTAATG", "CACTGGTCAATAC", "CAGCATAAGGAAC", "CATCGTAGATCGA",
    "CATGCATTTCCAC", "CCGAGAATATACC", "CCGTAGCCTTAAA", "CCTTTTTACACCC",
    "CGAATGCACAAGA", "CGATCATGGAATC", "CGCAATACTTCTC", "CGCTGAGTCTTTA",
    "CGTAGTCTTGAAG", "CGTCTCATAGTTC", "CTACCCGTTCATA", "CTAGTTACACAGC",
    "CTGAGTCCAAGTA", "CTGTACTTTAGGC", "CTTACGTAGTTGC", "CTTTCACGACTCA",
    "GACCGAAAGAGTA", "GAGTACTCAGCTA", "GATACGTGCCATA", "GATTTACAGCAGC",
    "GCATCATACGTGA", "GCCAATTTACGGA", "GCTCTCACTAAGA", "GGACCGTTAACAA",
    "GGCGACAACTAAA", "GGGAGATCTCTAA", "GGTTTTTGGGGAA", "GTAATCTAGCCCA",
    "GTCAAAGCAGAAC", "GTCTGGATTGACA", "GTGCATAGCATCA", "TAATGGGGTCTGA",
    "TAGGCACAAACGA", "TGAAATCGAGCCA", "TTACGAGCGTCAA",
)


def rc_word(word: str) -> str:
    return "".join(COMP_MAP[ch] for ch in reversed(word))


def hamming(a: str, b: str) -> int:
    dist = 0
    for ca, cb in zip(a, b):
        if ca != cb:
            dist += 1
    return dist


def sha256_lines(words: list[str]) -> str:
    payload = ("\n".join(words) + "\n").encode("ascii")
    return hashlib.sha256(payload).hexdigest()


def apply_T_involution(x: int) -> int:
    y = x & (~((1 << (2 * CORE_NSWAP)) - 1))
    for p in range(CORE_NSWAP):
        u = (x >> (2 * p)) & 1
        v = (x >> (2 * p + 1)) & 1
        y |= (v << (2 * p)) | (u << (2 * p + 1))
    return y


def verify_algebraic_seed_core() -> tuple[set[str], dict]:
    """Verify the 76-pair single-coset K = 8 center-parity-locked algebraic seed core."""
    m_core = 1 << CORE_K
    p_mid = N // 2
    assert len(CORE_G_VEC) == N and len(CORE_T_VEC) == N

    # 1. Verify T-equivariance on all 6 outer mirror pairs and center invariants.
    parity_xor = 0
    for m in range(p_mid):
        assert CORE_G_VEC[N - 1 - m] == apply_T_involution(CORE_G_VEC[m])
        assert CORE_T_VEC[N - 1 - m] == apply_T_involution(CORE_T_VEC[m])
        parity_xor ^= CORE_G_VEC[m] ^ CORE_G_VEC[N - 1 - m]
    assert CORE_G_VEC[p_mid] == parity_xor
    assert CORE_G_VEC[p_mid] == apply_T_involution(CORE_G_VEC[p_mid])
    assert (CORE_G_VEC[p_mid] & CORE_ERC) == 0
    assert CORE_T_VEC[p_mid] == apply_T_involution(CORE_T_VEC[p_mid])
    assert (CORE_T_VEC[p_mid] & CORE_ERC) == CORE_ERC

    # Verify outer self-RC shift equations & even center parity.
    expected_mid_sg = 0
    for m in range(p_mid):
        g_erc = 1 if (CORE_G_VEC[m] & CORE_ERC) else 0
        t_erc = 1 if (CORE_T_VEC[m] & CORE_ERC) else 0
        assert (((CORE_SG0 >> m) ^ (CORE_SG0 >> (N - 1 - m))) & 1) == g_erc
        assert (((CORE_SP0 >> m) ^ (CORE_SP0 >> (N - 1 - m))) & 1) == (1 ^ t_erc)
        expected_mid_sg ^= g_erc
    assert ((CORE_SG0 >> p_mid) & 1) == expected_mid_sg

    # 2. Verify quaternary minimum weight d_min(C_0) == 8 across all 255 nonzero vectors.
    wt_enum: dict[int, int] = {}
    for u in range(m_core):
        w_q = 0
        for i in range(N):
            gb = (CORE_G_VEC[i] & u).bit_count() & 1
            tb = (CORE_T_VEC[i] & u).bit_count() & 1
            if gb | tb:
                w_q += 1
        wt_enum[w_q] = wt_enum.get(w_q, 0) + 1
        if u != 0:
            assert w_q >= D
    assert wt_enum.get(0, 0) == 1 and min(k for k in wt_enum if k > 0) == D

    # 3. Materialize the 256-word self-RC coset, verify 100% even GC weight and 76 RC pairs at w = 6.
    base_map = ("A", "T", "C", "G")
    gc_hist: dict[int, int] = {}
    core_w6: list[str] = []
    coset_words: list[str] = []
    for u in range(m_core):
        chars = []
        gc_w = 0
        for i in range(N):
            gb = ((CORE_G_VEC[i] & u).bit_count() ^ (CORE_SG0 >> i)) & 1
            tb = ((CORE_T_VEC[i] & u).bit_count() ^ (CORE_SP0 >> i)) & 1
            chars.append(base_map[(gb << 1) | tb])
            gc_w += gb
        word = "".join(chars)
        assert gc_w % 2 == 0, "Center parity lock must force even GC weight on all 256 words"
        gc_hist[gc_w] = gc_hist.get(gc_w, 0) + 1
        coset_words.append(word)
        if gc_w == W:
            core_w6.append(word)

    for u in range(m_core):
        v = apply_T_involution(u) ^ CORE_ERC
        assert v != u
        assert rc_word(coset_words[u]) == coset_words[v]

    assert len(core_w6) == 152
    core_reps = {min(w, rc_word(w)) for w in core_w6}
    assert len(core_reps) == 76

    return core_reps, {
        "K": CORE_K,
        "nswap": CORE_NSWAP,
        "erc": CORE_ERC,
        "coset_size": m_core,
        "G_vec": list(CORE_G_VEC),
        "T_vec": list(CORE_T_VEC),
        "Sg0": CORE_SG0,
        "Sp0": CORE_SP0,
        "weight_enumerator": {str(k): v for k, v in sorted(wt_enum.items())},
        "coset_gc_weight_histogram": {str(k): v for k, v in sorted(gc_hist.items())},
        "core_rc_pairs_at_w6": len(core_reps),
    }


def verify_lower_bound() -> tuple[list[str], list[str], dict]:
    core_reps, core_info = verify_algebraic_seed_core()

    reps = list(CANONICAL_REPS)
    assert len(reps) == LOWER_BOUND
    assert reps == sorted(reps)
    assert len(set(reps)) == LOWER_BOUND

    full_set: set[str] = set()
    for w in reps:
        assert len(w) == N
        assert all(ch in ALPHABET for ch in w)
        assert sum(1 for ch in w if ch in GC_SET) == W
        rw = rc_word(w)
        assert w < rw, "Every stored representative must be canonical min(w, rc(w))"
        assert rc_word(rw) == w
        full_set.add(w)
        full_set.add(rw)

    assert len(full_set) == 2 * LOWER_BOUND
    full_words = sorted(full_set)
    rc_reps = [rc_word(w) for w in reps]
    assert set(reps).isdisjoint(set(rc_reps))
    assert sorted(reps + rc_reps) == full_words

    # Check every closure word directly character-by-character.
    for w in full_words:
        assert len(w) == N
        assert all(ch in ALPHABET for ch in w)
        assert sum(1 for ch in w if ch in GC_SET) == W
        rw = rc_word(w)
        assert rw in full_set and rw != w

    # Self-RC distances across all 79 pairs.
    self_hist: dict[int, int] = {}
    min_self = N + 1
    for w in reps:
        sd = hamming(w, rc_word(w))
        assert sd >= D
        assert sd % 2 == 1, "At odd length n=13, center base disagrees with its complement so d_self is odd"
        if sd < min_self:
            min_self = sd
        self_hist[sd] = self_hist.get(sd, 0) + 1
    assert sum(self_hist.values()) == LOWER_BOUND

    # Rep-rep and rep-rc(other) distances across all C(79, 2) = 3,081 pairs.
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

    # Full closure distances across all C(158, 2) = 12,403 unordered pairs.
    full_hist: dict[int, int] = {}
    min_full = N + 1
    m_full = len(full_words)
    for i in range(m_full):
        wi = full_words[i]
        for j in range(i + 1, m_full):
            d = hamming(wi, full_words[j])
            assert d >= D
            if d < min_full:
                min_full = d
            full_hist[d] = full_hist.get(d, 0) + 1

    assert sum(full_hist.values()) == comb(m_full, 2)
    assert min_full == D
    assert min_self == 9
    for dist_val in range(D, N + 1):
        expected = (
            self_hist.get(dist_val, 0)
            + 2 * rep_rep_hist.get(dist_val, 0)
            + 2 * rep_rc_other_hist.get(dist_val, 0)
        )
        assert full_hist.get(dist_val, 0) == expected

    # Center-position (pos 6) RC balance check.
    center_counts = {ch: sum(1 for w in full_words if w[N // 2] == ch) for ch in ALPHABET}
    assert center_counts["A"] == center_counts["T"]
    assert center_counts["C"] == center_counts["G"]
    assert sum(center_counts.values()) == m_full

    shared_with_core = len(set(reps) & core_reps)
    assert shared_with_core == 36
    core_info["shared_rc_pairs_with_final_79"] = shared_with_core

    cert = {
        "alphabet": list(ALPHABET),
        "n": N,
        "d": D,
        "w": W,
        "rc_pairs": LOWER_BOUND,
        "closure_words": m_full,
        "algebraic_seed_core": core_info,
        "center_position_counts": center_counts,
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
        "sha256_canonical_reps": sha256_lines(reps),
        "sha256_full_closure": sha256_lines(full_words),
        "words": reps,
    }
    return reps, full_words, cert


def min_sum_of_squares(total_hits: int, num_buckets: int) -> int:
    """Exact minimum of sum_{b=1}^{num_buckets} c_b^2 over integers c_b >= 0
    summing to total_hits."""
    assert total_hits >= 0 and num_buckets >= 1
    q, rem = divmod(total_hits, num_buckets)
    return (num_buckets - rem) * q * q + rem * (q + 1) * (q + 1)


def verify_upper_bound(full_words: list[str]) -> dict:
    # === Stage 1: Exact S(10, 4) at d = 8 occupancy discrete convexity (A_4^{GC}(10, 8, 4) <= 12) ===
    n0, w0, d0 = 10, 4, 8
    w0_at = n0 - w0
    m_refute = 13

    # Enumerate all S(10, 4) association-scheme states (r, j, t) and all admissible states (2r + j + t >= 8).
    all_s10_states = [
        (r, j, t)
        for r in range(min(w0, w0_at) + 1)
        for j in range(w0 - r + 1)
        for t in range(w0_at - r + 1)
    ]
    adm_s10_states = [s for s in all_s10_states if 2 * s[0] + s[1] + s[2] >= d0]
    assert len(all_s10_states) == 85
    assert len(adm_s10_states) == 26

    # Degree-1 exact-letter occupancy kernel F(r, j, t) = (w0 - r - j) + (w0_at - r - t) == n0 - (2r + j + t).
    for r, j, t in all_s10_states:
        cell_gc = w0 - r - j
        cell_at = w0_at - r - t
        assert cell_gc + cell_at == n0 - (2 * r + j + t)

    s0_diag = n0
    u_max_offdiag = max((w0 - r - j) + (w0_at - r - t) for r, j, t in adm_s10_states)
    assert s0_diag == 10 and u_max_offdiag == 2

    # Discrete convexity lower floors for m = 13 words in S(10, 4):
    #   GC hits: 13 * 4 = 52 across 2 * 10 = 20 buckets -> >= 140
    #   AT hits: 13 * 6 = 78 across 2 * 10 = 20 buckets -> >= 306
    gc_buckets = 2 * n0
    at_buckets = 2 * n0
    h_gc = min_sum_of_squares(m_refute * w0, gc_buckets)
    h_at = min_sum_of_squares(m_refute * w0_at, at_buckets)
    h_total = h_gc + h_at
    cap_m13 = m_refute * s0_diag + m_refute * (m_refute - 1) * u_max_offdiag
    gap_m13 = h_total - cap_m13
    assert h_gc == 140 and h_at == 306 and h_total == 446
    assert cap_m13 == 442 and gap_m13 == 4 and gap_m13 > 0

    ub_10_4 = m_refute - 1
    assert ub_10_4 == 12

    # === Stage 2: Three-step exact integer constant-GC Johnson recursion ===
    # Step 2a: S(10, 4) -> S(11, 4) via AT-puncturing (7 AT positions per word, 2*11 = 22 AT slots)
    ub_11_4 = (2 * 11 * ub_10_4) // (11 - 4)
    assert ub_11_4 == 37
    assert (11 - 4) * (ub_11_4 + 1) > 2 * 11 * ub_10_4  # 7 * 38 = 266 > 264

    # Step 2b: S(11, 4) -> S(12, 5) via GC-puncturing (5 GC positions per word, 2*12 = 24 GC slots)
    ub_12_5 = (2 * 12 * ub_11_4) // 5
    assert ub_12_5 == 177
    assert 5 * (ub_12_5 + 1) > 2 * 12 * ub_11_4  # 5 * 178 = 890 > 888

    # Step 2c: S(12, 5) -> S(13, 6) via GC-puncturing (6 GC positions per word, 2*13 = 26 GC slots)
    ub_13_6_gc = (2 * 13 * ub_12_5) // 6
    assert ub_13_6_gc == 767
    assert 6 * (ub_13_6_gc + 1) > 2 * 13 * ub_12_5  # 6 * 768 = 4608 > 4602

    # === Stage 3: Disjoint-union RC halving ===
    ub_13_6_rc = ub_13_6_gc // 2
    assert ub_13_6_rc == UPPER_BOUND

    # Empirical witness cross-check on all 26 GC-punctured S(12, 5) and 26 AT-punctured S(12, 6) subcodes.
    max_sub_gc = 0
    max_sub_at = 0
    for pos in range(N):
        for sym in ("C", "G"):
            cnt = sum(1 for w in full_words if w[pos] == sym)
            assert cnt <= ub_12_5
            if cnt > max_sub_gc:
                max_sub_gc = cnt
        for sym in ("A", "T"):
            cnt = sum(1 for w in full_words if w[pos] == sym)
            if cnt > max_sub_at:
                max_sub_at = cnt

    return {
        "method": "S(10,4)_d8_exact_letter_occupancy_convexity_plus_3step_GC_Johnson_plus_RC_halving",
        "base_S10_4_d8_refutation": {
            "n": n0,
            "w": w0,
            "d": d0,
            "refuted_m": m_refute,
            "all_states_checked": len(all_s10_states),
            "admissible_states_checked": len(adm_s10_states),
            "cells": [[1, 0, 0, 0], [0, 1, 0, 0]],
            "S0_diag": s0_diag,
            "U_max_offdiag": u_max_offdiag,
            "H_gc_floor": h_gc,
            "H_at_floor": h_at,
            "H_total_floor": h_total,
            "upper_cap": cap_m13,
            "contradiction_gap": gap_m13,
            "certified_A4_GC_10_8_4_ub": ub_10_4,
        },
        "johnson_cascade": {
            "step1_AT_S11_4_ub": ub_11_4,
            "step2_GC_S12_5_ub": ub_12_5,
            "step3_GC_S13_6_ub": ub_13_6_gc,
            "rc_halving_A4_GC_RC_13_8_6_ub": ub_13_6_rc,
        },
        "witness_puncture_crosscheck": {
            "max_S12_5_subcode_size": max_sub_gc,
            "max_S12_6_subcode_size": max_sub_at,
        },
    }


def main() -> None:
    _, full_words, lb_cert = verify_lower_bound()
    ub_cert = verify_upper_bound(full_words)
    assert lb_cert["rc_pairs"] == LOWER_BOUND
    assert ub_cert["johnson_cascade"]["rc_halving_A4_GC_RC_13_8_6_ub"] == UPPER_BOUND
    assert LOWER_BOUND <= UPPER_BOUND

    report = {
        "problem": "dna-codes-constant-gc-content",
        "variant": "reverse-complement",
        "parameters": {"n": N, "d": D, "w": W},
        "lower_bound_certificate": lb_cert,
        "upper_bound_certificate": ub_cert,
    }
    print(json.dumps(report, sort_keys=True, separators=(",", ":")))
    print(json.dumps({"interval": [str(LOWER_BOUND), str(UPPER_BOUND)]}))


if __name__ == "__main__":
    main()
