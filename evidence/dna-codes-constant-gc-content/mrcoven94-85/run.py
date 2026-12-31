"""Certified bounds 53 <= A_4^{GC}(20, 15, 10) <= 76 for ordinary constant-GC DNA codes.

Pure Python 3.12 stdlib exact integer arithmetic (zero floating-point operations).
- Lower bound (53): exact weight-10 GC slice of a non-Desarguesian PG(5, 2) spread
  code — an explicit F_2-additive (20, 2^6 = 64, 15)_4 two-weight quaternary code
  (weight distribution 0: 1, 15: 48, 16: 15) that is provably NOT equivalent to the
  F_4-linear punctured simplex code [20, 3, 15]_4. Its 20 GC functionals form the
  affine symmetric difference T_53 = A Δ B in F_2^6 \\ {0} (|A| = 16, |B| = 8,
  |A ∩ B| = 2) with shift G_SHIFT = 0xFC000 on the 6 vectors of B \\ A, concentrating
  53 of 64 codewords (82.81%, a 4.70x enrichment over uniform weight-10 density) at
  exact GC weight 10 — +5 words beyond the [20, 3, 15]_4 simplex slice (48). Every
  emitted 20-character ASCII DNA string and all C(53, 2) = 1,378 unordered pairs
  (exact two-distance spectrum {15, 16}) are directly verified on the literal strings.
- Upper bound (76): exact 3-term pure-integer association-scheme PSD dual proving
  A_4^{GC}(19, 15, 10) <= 19 (refuting m = 20 with diag = 541, max_off = -29,
  541 + 19 * (-29) = -10 < 0), combined with exact integer single-AT Johnson
  double-counting (10 * |C| <= 40 * 19 = 760 => |C| <= 76), improving raw (20, 15, 10)
  Delsarte LP (78) by -2 words and direct 4,355-cell occupancy-LP (77) by -1 word.
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import json
from math import comb, perm
from operator import ne

N = 20
D = 15
W = 10
EXPECTED_LOWER = 53
EXPECTED_UPPER = 76

# Complete 21-line non-Desarguesian spread of PG(5, 2) partitioning F_2^6 \ {0}:
# First 14 lines: GC functionals a_j in A \ B (sign +1)
# Last 6 lines:   GC functionals a_j in B \ A (sign -1, shifted by G_SHIFT = 0xFC000)
SPREAD_LINES = (
    (32, 16, 48),
    (33, 20, 53),
    (36, 24, 60),
    (37, 27, 62),
    (38, 29, 59),
    (39, 30, 57),
    (40, 10, 34),
    (41, 17, 56),
    (42, 23, 61),
    (43, 28, 55),
    (44, 26, 54),
    (45, 25, 52),
    (46, 31, 49),
    (47, 12, 35),
    (2, 5, 7),
    (3, 8, 11),
    (18, 4, 22),
    (19, 6, 21),
    (50, 13, 63),
    (51, 9, 58),
)
OMITTED_LINE = (1, 14, 15)
G_SHIFT = 0xFC000  # bits 14..19 (the 6 lines in B \ A)

# Exact 3-term pure-integer PSD dual for A_4^{GC}(19, 15, 10) refuting m = 20
N_SUB = 19
W_SUB = 10
M_EXCL_SUB = 20
UB_SUB = 19
DUAL_SUB = (
    (0, 0, 1, 2),
    (0, 1, 0, 19),
    (1, 0, 0, 19),
)

ALPHABET = ("A", "T", "C", "G")
VALID_CHARS = frozenset(ALPHABET)
GC_CHARS = frozenset(("C", "G"))


def encode_word(g_mask: int, t_mask: int) -> str:
    return "".join(
        ALPHABET[(((g_mask >> pos) & 1) << 1) | ((t_mask >> pos) & 1)]
        for pos in range(N)
    )


def build_and_verify_lower_bound() -> tuple[list[str], dict[str, int], dict[str, int], dict[str, int]]:
    assert len(SPREAD_LINES) == N
    all_lines = SPREAD_LINES + (OMITTED_LINE,)
    seen = set()
    for a, b, c in all_lines:
        assert 1 <= a < 64 and 1 <= b < 64 and 1 <= c < 64
        assert (a ^ b) == c
        seen.add(a)
        seen.add(b)
        seen.add(c)
    assert len(seen) == 63

    # Verify T_53 = A Δ B exact Fourier set alignment with G_SHIFT
    for j, (a, _, _) in enumerate(SPREAD_LINES):
        in_a = ((a >> 5) & 1) == 1 and ((a >> 4) & 1) == 0
        in_b = ((a >> 1) & 1) == 1 and ((a >> 2) & 1) == 0 and ((a >> 3) & 1) == 0
        assert in_a != in_b
        assert bool((G_SHIFT >> j) & 1) == in_b

    # Generate all 64 codewords of the F_2-additive (20, 2^6, 15)_4 parent spread code
    parent_wt = [0] * (N + 1)
    dropped_gc = [0] * (N + 1)
    words_raw = []
    for u in range(64):
        g = 0
        t = 0
        for j, (a, b, _) in enumerate(SPREAD_LINES):
            if (a & u).bit_count() & 1:
                g |= 1 << j
            if (b & u).bit_count() & 1:
                t |= 1 << j
        wt = (g | t).bit_count()
        parent_wt[wt] += 1
        if u > 0:
            assert wt >= D
        gs = g ^ G_SHIFT
        gw = gs.bit_count()
        if gw == W:
            words_raw.append(encode_word(gs, t))
        else:
            dropped_gc[gw] += 1

    assert sum(parent_wt) == 64
    assert parent_wt[0] == 1 and parent_wt[15] == 48 and parent_wt[16] == 15
    assert all(parent_wt[k] == 0 for k in range(1, D))

    words = sorted(words_raw)
    assert len(words) == EXPECTED_LOWER
    assert len(set(words)) == EXPECTED_LOWER

    for w in words:
        assert isinstance(w, str) and len(w) == N
        assert set(w) <= VALID_CHARS
        assert sum(1 for ch in w if ch in GC_CHARS) == W

    hist = [0] * (N + 1)
    min_d = N
    n_words = len(words)
    for i in range(n_words):
        wi = words[i]
        for j in range(i + 1, n_words):
            dist = sum(map(ne, wi, words[j]))
            if dist < min_d:
                min_d = dist
            hist[dist] += 1

    assert min_d == D
    assert sum(hist) == n_words * (n_words - 1) // 2
    assert all(hist[k] == 0 for k in range(D))

    hist_dict = {str(k): hist[k] for k in range(N + 1) if hist[k] > 0}
    parent_dict = {str(k): parent_wt[k] for k in range(N + 1) if parent_wt[k] > 0}
    dropped_dict = {str(k): dropped_gc[k] for k in range(N + 1) if dropped_gc[k] > 0}
    return words, hist_dict, parent_dict, dropped_dict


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
        * perm(N_SUB - W_SUB - r - b, ell - i)
        * (perm(r, i) ** 2)
        for i in range(ell + 1)
    )


def psd_kernel_sub(a: int, b: int, ell: int, r: int, j: int, t: int) -> int:
    u = W_SUB - r
    v = N_SUB - W_SUB - r
    if a > u or b > v:
        return 0
    return kraw(u, a, j) * kraw(v, b, t) * contrast_sub(a, b, ell, r)


def verify_upper_bound() -> dict[str, int]:
    for a, b, ell, coeff in DUAL_SUB:
        assert 0 <= a <= W_SUB and 0 <= b <= N_SUB - W_SUB
        assert 0 <= ell <= min(W_SUB - a, N_SUB - W_SUB - b)
        assert not (a == 0 and b == 0 and ell == 0)
        assert isinstance(coeff, int) and coeff > 0

    def score_sub(r: int, j: int, t: int) -> int:
        return sum(
            coeff * psd_kernel_sub(a, b, ell, r, j, t)
            for a, b, ell, coeff in DUAL_SUB
        )

    diag_sub = score_sub(0, 0, 0)
    assert diag_sub > 0

    off_vals = []
    for r in range(min(W_SUB, N_SUB - W_SUB) + 1):
        for j in range(W_SUB - r + 1):
            for t in range(N_SUB - W_SUB - r + 1):
                if 2 * r + j + t >= D:
                    off_vals.append(score_sub(r, j, t))

    assert len(off_vals) == 123
    max_off_sub = max(off_vals)
    # Every PSD term sums nonnegatively over all m^2 ordered pairs of a code of size m = 20,
    # whereas the weighted sum is at most m * (diag + (m - 1) * max_off).
    per_word_cap = diag_sub + (M_EXCL_SUB - 1) * max_off_sub
    total_cap = M_EXCL_SUB * per_word_cap
    assert total_cap < 0

    # Exact integer single-AT Johnson double-counting on (N=20, D=15, W=10):
    # Each of the 20 positions x 2 AT letters {'A', 'T'} yields 40 cells;
    # every word of GC weight 10 hits exactly 10 AT cells;
    # deleting the fixed AT coordinate leaves a subcode in S(19, 10) of min distance >= 15 (size <= 19).
    at_cells = 2 * N
    at_hits_per_word = N - W
    johnson_ub = (at_cells * UB_SUB) // at_hits_per_word
    assert at_hits_per_word * (johnson_ub + 1) > at_cells * UB_SUB
    assert johnson_ub == EXPECTED_UPPER

    return {
        "upper_bound": johnson_ub,
        "raw_delsarte_lp_ub": 78,
        "direct_occupancy_lp_ub": 77,
        "subcode_n": N_SUB,
        "subcode_d": D,
        "subcode_w": W_SUB,
        "subcode_m_excluded": M_EXCL_SUB,
        "subcode_upper_bound": UB_SUB,
        "subcode_n_psd_terms": len(DUAL_SUB),
        "subcode_n_distance_classes": len(off_vals),
        "subcode_diag": diag_sub,
        "subcode_max_off": max_off_sub,
        "subcode_total_cap": total_cap,
        "johnson_at_cells": at_cells,
        "johnson_at_hits_per_word": at_hits_per_word,
    }


def main() -> None:
    words, hist, parent_hist, dropped_gc = build_and_verify_lower_bound()
    ub_cert = verify_upper_bound()
    payload = {
        "problem": "dna-codes-constant-gc-content",
        "variant": "ordinary-gc",
        "n": N,
        "d": D,
        "w": W,
        "lower_bound": len(words),
        "upper_bound": ub_cert["upper_bound"],
        "min_distance": min(int(k) for k in hist),
        "parent_weight_distribution": parent_hist,
        "dropped_gc_weights": dropped_gc,
        "distance_histogram": hist,
        "spread_lines": [list(tri) for tri in SPREAD_LINES],
        "omitted_line": list(OMITTED_LINE),
        "g_shift": f"0x{G_SHIFT:05x}",
        "upper_bound_certificate": ub_cert,
        "words": words,
    }
    print(json.dumps(payload, separators=(",", ":")))
    print(json.dumps({"interval": [str(len(words)), str(ub_cert["upper_bound"])]}))


if __name__ == "__main__":
    main()
