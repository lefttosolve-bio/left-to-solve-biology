"""Exact determination: A_4^{GC,RC}(19, 15, 9) = 9.

Certifies both sides of the open Gaborit-King reverse-complement table cell
(n, d, w) = (19, 15, 9) (previously listed as lower bound 8^v, unmarked):

1. Lower bound A_4^{GC,RC}(19, 15, 9) >= 9:
   Verifies an explicit 9-word DNA code C over {A, C, G, T}^19 with exact GC
   weight 9, pairwise Hamming distance d_H(x, y) >= 15 (x != y), and
   reverse-complement Hamming distance d_H(x, rc(y)) >= 15 for ALL x, y in C
   including all 9 self-mate pairs x = y. In fact, the 18-word doubled code
   D = C U rc(C) is 100% equidistant (every one of its comb(18, 2) = 153
   unordered pairs has exact Hamming distance 15) and is generated as 3
   disjoint orbits under an order-6 twisted reverse-complement symmetry g
   satisfying g^3 = rc.

2. Upper bound A_4^{GC,RC}(19, 15, 9) <= 9:
   For any valid code C with |C| >= 10, take 10 words C_10. Because
   d_H(x, rc(y)) >= 15 > 0 for all x, y in C_10 (including x = y) and rc is a
   bijective GC-preserving Hamming isometry, D = C_10 U rc(C_10) has M = 20
   distinct words of length 19, exact GC weight 9, and pairwise Hamming
   distance >= 15.
   - Upper bound on total coordinate agreements S:
       S <= comb(20, 2) * (19 - 15) = 190 * 4 = 760.
   - Lower bound on S (exact column-histogram dual + exact DP cross-check):
       For every non-negative integer histogram h = (a, c, g, t) summing to 20,
       let P(h) = comb(a,2) + comb(c,2) + comb(g,2) + comb(t,2) and G(h) = c+g.
       Exhaustive enumeration over all comb(23, 3) = 1771 histograms confirms
       both the exact algebraic identity
           2 * (P(h) + G(h) - 50)
             = (a-5)(a-6) + (t-5)(t-6) + (c-4)(c-5) + (g-4)(g-5) >= 0
       and the exact minimum min_h (P(h) + G(h)) = 50. Summing over all 19
       columns with sum_j G(h_j) = 20 * 9 = 180 yields
           S >= 19 * 50 - 180 = 770 > 760,
       contradiction. Independently, exact integer dynamic programming over
       all 19-column GC allocations summing to 180 confirms min S = 770 > 760.

All arithmetic is 100% exact Python integer arithmetic (zero floats, zero
external packages, explicit ValueError checks unaffected by -O).
"""

import json
import sys
from itertools import combinations
from math import comb

N = 19
D = 15
W = 9
ALPHABET = ("A", "C", "G", "T")
GC_SET = frozenset(("C", "G"))
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

# Order-6 coordinate permutation with three 6-cycles and fixed center 9,
# satisfying pi^3(p) = 18 - p for all 0 <= p <= 18.
PERM_CYCLES = (
    (0, 1, 2, 18, 17, 16),
    (3, 4, 5, 15, 14, 13),
    (6, 7, 8, 12, 11, 10),
    (9,),
)

# 9 explicit 19-base witness codewords (grouped as 3 half-orbits {s, g(s), g^2(s)}).
CODE = (
    "GTTTTGCTTAAGTCGGCGA",
    "GCAGAATGATCAACCCCTA",
    "GCGGCTGACATTTGGTATT",
    "CGACGTAGCAACCATTCAA",
    "GGCTGCTTCTGGGAAATTT",
    "ACCTACCAAACCGTTGAAG",
    "TGCTTAGCTCTTCTCCCAT",
    "GACAAAACGGAGAGGTTAG",
    "ACTCTTTTGCCTCCATTCG",
)


def revcomp(word: str) -> str:
    return "".join(COMP[ch] for ch in reversed(word))


def hamming(u: str, v: str) -> int:
    if len(u) != len(v):
        raise ValueError(f"Length mismatch: {len(u)} vs {len(v)}")
    return sum(1 for a, b in zip(u, v) if a != b)


def gc_weight(word: str) -> int:
    return sum(1 for ch in word if ch in GC_SET)


def build_perm() -> tuple[int, ...]:
    perm = [-1] * N
    for cyc in PERM_CYCLES:
        k = len(cyc)
        for idx, pos in enumerate(cyc):
            if not (0 <= pos < N) or perm[pos] != -1:
                raise ValueError(f"Invalid cycle position {pos}")
            perm[pos] = cyc[(idx + 1) % k]
    if any(p == -1 for p in perm):
        raise ValueError("Incomplete permutation")
    for p in range(N):
        p3 = perm[perm[perm[p]]]
        if p3 != N - 1 - p:
            raise ValueError(f"pi^3({p}) = {p3} != {N - 1 - p}")
    return tuple(perm)


def apply_g(word: str, perm: tuple[int, ...]) -> str:
    out = [""] * N
    for p, ch in enumerate(word):
        out[perm[p]] = COMP[ch]
    return "".join(out)


def verify_complement_properties() -> None:
    """Verify Watson-Crick complementation is a fixed-point-free GC-preserving isometry."""
    if set(COMP.keys()) != set(ALPHABET) or set(COMP.values()) != set(ALPHABET):
        raise ValueError("COMP is not a bijection on {A, C, G, T}")
    for a in ALPHABET:
        ca = COMP[a]
        if ca == a:
            raise ValueError(f"COMP has fixed point {a}")
        if COMP[ca] != a:
            raise ValueError(f"COMP is not an involution at {a}")
        if (a in GC_SET) != (ca in GC_SET):
            raise ValueError(f"COMP does not preserve GC membership at {a}")
        for b in ALPHABET:
            if (a == b) != (ca == COMP[b]):
                raise ValueError(f"COMP is not a Hamming isometry on ({a}, {b})")
            if (a == COMP[b]) != (b == ca):
                raise ValueError(f"COMP symmetry failed on ({a}, {b})")


def verify_lower_bound() -> dict[str, int]:
    """Verify all A_4^{GC,RC}(19, 15, 9) constraints on the explicit 9-word code."""
    m = len(CODE)
    if m != 9:
        raise ValueError(f"Expected 9 codewords, got {m}")
    if len(set(CODE)) != m:
        raise ValueError("Duplicate codeword detected in CODE")

    alphabet_set = set(ALPHABET)
    for idx, w in enumerate(CODE):
        if len(w) != N:
            raise ValueError(f"Word {idx} has length {len(w)} != {N}")
        if set(w) - alphabet_set:
            raise ValueError(f"Word {idx} contains invalid symbols: {set(w) - alphabet_set}")
        gc = gc_weight(w)
        if gc != W:
            raise ValueError(f"Word {idx} has GC weight {gc} != {W}")
        rc_w = revcomp(w)
        if revcomp(rc_w) != w:
            raise ValueError(f"revcomp is not an involution on word {idx}")
        if gc_weight(rc_w) != W:
            raise ValueError(f"revcomp of word {idx} has wrong GC weight")

    min_hd = N + 1
    max_hd = -1
    min_self_rc = N + 1
    max_self_rc = -1
    min_cross_rc = N + 1
    max_cross_rc = -1

    for i in range(m):
        for j in range(m):
            if i != j:
                hd = hamming(CODE[i], CODE[j])
                if hd < D:
                    raise ValueError(f"Pair ({i}, {j}) has d_H = {hd} < {D}")
                if hd < min_hd:
                    min_hd = hd
                if hd > max_hd:
                    max_hd = hd

            rc_hd = hamming(CODE[i], revcomp(CODE[j]))
            if rc_hd < D:
                raise ValueError(f"RC pair ({i}, rc({j})) has d_H = {rc_hd} < {D}")
            if i == j:
                if rc_hd < min_self_rc:
                    min_self_rc = rc_hd
                if rc_hd > max_self_rc:
                    max_self_rc = rc_hd
            else:
                if rc_hd < min_cross_rc:
                    min_cross_rc = rc_hd
                if rc_hd > max_cross_rc:
                    max_cross_rc = rc_hd

    # Check the doubled code D = C U rc(C) (18 words, 153 unordered pairs).
    doubled = list(CODE) + [revcomp(w) for w in CODE]
    if len(set(doubled)) != 2 * m:
        raise ValueError("Code intersects its reverse-complement image")

    doubled_min = N + 1
    doubled_max = -1
    doubled_pairs = 0
    for u, v in combinations(doubled, 2):
        hd = hamming(u, v)
        if hd < D:
            raise ValueError(f"Doubled code pair has d_H = {hd} < {D}")
        if hd < doubled_min:
            doubled_min = hd
        if hd > doubled_max:
            doubled_max = hd
        doubled_pairs += 1

    if doubled_pairs != comb(2 * m, 2):
        raise ValueError("Unexpected pair count in doubled code")
    if doubled_min != D or doubled_max != D:
        raise ValueError(f"Expected equidistant doubled code at d={D}, got [{doubled_min}, {doubled_max}]")

    # Cross-check the order-6 symmetry g^3 = rc orbit generation (3 seeds).
    perm = build_perm()
    for orbit_idx in range(3):
        seed = CODE[3 * orbit_idx]
        w1 = apply_g(seed, perm)
        w2 = apply_g(w1, perm)
        w3 = apply_g(w2, perm)
        if w1 != CODE[3 * orbit_idx + 1] or w2 != CODE[3 * orbit_idx + 2]:
            raise ValueError(f"Orbit {orbit_idx} does not match order-6 generator g")
        if w3 != revcomp(seed):
            raise ValueError(f"g^3 != rc on seed {orbit_idx}")

    return {
        "lower_bound": m,
        "doubled_size": 2 * m,
        "doubled_pairs": doubled_pairs,
        "min_hd": min_hd,
        "max_hd": max_hd,
        "min_self_rc": min_self_rc,
        "max_self_rc": max_self_rc,
        "min_cross_rc": min_cross_rc,
        "max_cross_rc": max_cross_rc,
        "doubled_min_hd": doubled_min,
        "doubled_max_hd": doubled_max,
    }


def verify_upper_bound(k: int = 10) -> dict[str, int]:
    """Prove A_4^{GC,RC}(19, 15, 9) <= k - 1 = 9 in exact integer arithmetic.

    Suppose C has at least k = 10 codewords. Taking 10 words C_10 and adjoining
    their reverse complements yields D = C_10 U rc(C_10) with M = 2*k = 20
    distinct words (disjointness follows from d_H(x, rc(y)) >= 15 > 0 for all
    x, y in C_10 including x = y), length N = 19, exact GC weight W = 9, and
    pairwise Hamming distance >= D = 15 (since rc is a GC-preserving isometry).

    1. Pairwise agreement upper bound:
       Each of the comb(20, 2) = 190 unordered pairs in D agrees in at most
       N - D = 4 coordinates, so total agreements S <= 190 * 4 = 760.

    2. Column-histogram lower bound (LP dual + exact algebraic identity):
       For every column histogram h = (a, c, g, t) with a + c + g + t = 20,
       P(h) = comb(a,2) + comb(c,2) + comb(g,2) + comb(t,2) and G(h) = c + g
       satisfy
           2 * (P(h) + G(h) - 50)
             = (a - 5)(a - 6) + (t - 5)(t - 6) + (c - 4)(c - 5) + (g - 4)(g - 5) >= 0,
       so P(h) + G(h) >= 50. Summing over all 19 columns with
       sum_{j=0}^{18} G(h_j) = 20 * 9 = 180 gives
           S = sum_j P(h_j) >= 19 * 50 - 180 = 770 > 760.

    3. Independent exact integer DP cross-check:
       Computes the exact minimum of sum_{j=0}^{18} f(g_j) over all integer
       allocations 0 <= g_j <= 20 with sum g_j = 180, where f(gc) is the exact
       minimum of P(h) over histograms with G(h) = gc. Confirms min S = 770 > 760.
    """
    m = 2 * k
    if m != 20:
        raise ValueError(f"Expected doubled test size 20, got {m}")
    if D <= 0:
        raise ValueError("Minimum distance must be positive for disjointness")

    num_pairs = comb(m, 2)
    max_agree_per_pair = N - D
    allowed_agreements = num_pairs * max_agree_per_pair

    dual_rhs = 50
    hist_count = 0
    min_dual_val = None
    col_min_by_gc: list[int | None] = [None] * (m + 1)

    for a in range(m + 1):
        for c in range(m + 1 - a):
            for g in range(m + 1 - a - c):
                t = m - a - c - g
                hist_count += 1
                p_h = comb(a, 2) + comb(c, 2) + comb(g, 2) + comb(t, 2)
                g_h = c + g

                # Verify the exact algebraic sum-of-consecutive-products identity.
                lhs = 2 * (p_h + g_h - dual_rhs)
                rhs = (
                    (a - 5) * (a - 6)
                    + (t - 5) * (t - 6)
                    + (c - 4) * (c - 5)
                    + (g - 4) * (g - 5)
                )
                if lhs != rhs:
                    raise ValueError(f"Algebraic identity mismatch at {(a, c, g, t)}: {lhs} != {rhs}")
                if rhs < 0:
                    raise ValueError(f"Negative product sum at {(a, c, g, t)}: {rhs}")

                dual_val = p_h + g_h
                if dual_val < dual_rhs:
                    raise ValueError(f"Dual inequality failed at {(a, c, g, t)}: {dual_val} < {dual_rhs}")
                if min_dual_val is None or dual_val < min_dual_val:
                    min_dual_val = dual_val

                prev = col_min_by_gc[g_h]
                if prev is None or p_h < prev:
                    col_min_by_gc[g_h] = p_h

    expected_hists = comb(m + 3, 3)
    if hist_count != expected_hists:
        raise ValueError(f"Expected {expected_hists} histograms, checked {hist_count}")
    if min_dual_val != dual_rhs:
        raise ValueError(f"Expected exact dual minimum {dual_rhs}, got {min_dual_val}")
    if any(v is None for v in col_min_by_gc):
        raise ValueError("Missing column minimum for some GC count")

    total_gc = m * W
    required_dual = N * min_dual_val - total_gc

    # Independent exact integer DP over 19 columns summing to total_gc = 180.
    dp: dict[int, int] = {0: 0}
    for _ in range(N):
        nxt: dict[int, int] = {}
        for s, val in dp.items():
            for gc_col in range(m + 1):
                ns = s + gc_col
                if ns > total_gc:
                    break
                cand = val + col_min_by_gc[gc_col]  # type: ignore[operator]
                cur = nxt.get(ns)
                if cur is None or cand < cur:
                    nxt[ns] = cand
        dp = nxt

    if total_gc not in dp:
        raise ValueError("Target total GC sum unreachable in DP")
    required_dp = dp[total_gc]

    if required_dp != required_dual:
        raise ValueError(f"DP minimum {required_dp} != dual bound {required_dual}")
    if required_dual <= allowed_agreements:
        raise ValueError(
            f"Upper-bound contradiction failed: required {required_dual} <= allowed {allowed_agreements}"
        )

    return {
        "upper_bound": k - 1,
        "test_code_size": k,
        "doubled_test_size": m,
        "histograms_checked": hist_count,
        "dual_min": min_dual_val,
        "required_agreements_dual": required_dual,
        "required_agreements_dp": required_dp,
        "allowed_agreements": allowed_agreements,
    }


def main() -> None:
    verify_complement_properties()
    lb = verify_lower_bound()
    lo = lb["lower_bound"]
    ub = verify_upper_bound(k=lo + 1)
    hi = ub["upper_bound"]

    if lo != hi or lo != 9:
        raise ValueError(f"Bounds do not close at 9: [{lo}, {hi}]")

    diagnostics = {
        "problem": "dna-codes-constant-gc-content",
        "table": "A_4^{GC,RC}",
        "n": N,
        "d": D,
        "w": W,
        "lower_bound": lb,
        "upper_bound": ub,
        "exact_value": lo,
    }
    print(json.dumps(diagnostics, indent=2), file=sys.stderr)
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
