"""Exact certificate for A_4^GC(15, 12, 7) = 15 (ordinary constant GC content)."""

import json
from itertools import combinations
from math import comb

N, D, W = 15, 12, 7
SEED = "CGATCTTAAGTGGCA"
WORDS = [SEED[k:] + SEED[:k] for k in range(N)]


def verify_lower_bound() -> int:
    if len(WORDS) != N or len(set(WORDS)) != N:
        raise ValueError("Expected 15 distinct codewords")
    for w in WORDS:
        if len(w) != N:
            raise ValueError(f"Wrong length: {w}")
        if not set(w) <= {"A", "C", "G", "T"}:
            raise ValueError(f"Invalid alphabet in {w}")
        if sum(ch in ("C", "G") for ch in w) != W:
            raise ValueError(f"Wrong GC weight in {w}")
    min_dist = N
    for u, v in combinations(WORDS, 2):
        hd = sum(a != b for a, b in zip(u, v))
        if hd < D:
            raise ValueError(f"Distance {hd} < {D} between {u} and {v}")
        if hd < min_dist:
            min_dist = hd
    if min_dist != D:
        raise ValueError(f"Unexpected min distance {min_dist}")
    return len(WORDS)


def verify_upper_bound() -> int:
    # Rule out any code of size K = 16 (and hence any size >= 16).
    K = 16
    max_agree_per_pair = N - D  # 3
    max_total_agree = max_agree_per_pair * comb(K, 2)  # 3 * 120 = 360

    # Enumerate all C(16+3, 3) = 969 column histograms (a, c, g, t) summing to K = 16.
    # For each column, P(h) = C(a,2) + C(c,2) + C(g,2) + C(t,2) and G(h) = c + g.
    # Verify P(h) + G(h) >= 32 for every histogram, along with the algebraic identity
    # 2*(P(h) + G(h) - 32) = (a-4)(a-5) + (t-4)(t-5) + (c-3)(c-4) + (g-3)(g-4) >= 0.
    count = 0
    for a in range(K + 1):
        for c in range(K + 1 - a):
            for g in range(K + 1 - a - c):
                t = K - a - c - g
                p_val = comb(a, 2) + comb(c, 2) + comb(g, 2) + comb(t, 2)
                g_val = c + g
                lhs = 2 * (p_val + g_val - 32)
                rhs = (a - 4) * (a - 5) + (t - 4) * (t - 5) + (c - 3) * (c - 4) + (g - 3) * (g - 4)
                if lhs != rhs or lhs < 0 or p_val + g_val < 32:
                    raise ValueError(f"Dual inequality failed at {(a, c, g, t)}")
                count += 1
    if count != comb(K + 3, 3):
        raise ValueError(f"Unexpected histogram count {count}")

    # Summing over all N = 15 columns with sum_i G(h_i) = K * W = 112:
    min_total_agree = 32 * N - K * W  # 480 - 112 = 368
    if not (min_total_agree > max_total_agree):
        raise ValueError(f"No contradiction: {min_total_agree} <= {max_total_agree}")
    return K - 1


def main() -> None:
    lo = verify_lower_bound()
    hi = verify_upper_bound()
    if lo != 15 or hi != 15:
        raise ValueError(f"Unexpected interval [{lo}, {hi}]")
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
