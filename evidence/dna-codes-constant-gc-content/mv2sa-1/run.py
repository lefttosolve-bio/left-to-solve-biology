"""Exact determination A_4^{GC,RC}(16, 13, 8) = 5.

Lower bound (>= 5): explicit 5-word DNA code of length 16 with exact GC-content 8,
pairwise Hamming distance >= 13, and reverse-complement Hamming distance >= 13
(including self-reverse-complement).

Upper bound (<= 5): holds even without the GC-content constraint, i.e.,
A_4^{RC}(16, 13) <= 5. Plotkin + mate-parity equality (192 == 192) forces every
column of the 12-word closure D = C U rc(C) to have exact histogram (3, 3, 3, 3),
every mate pair to have 2 agreements, and every non-mate pair to have 3 agreements.
The 6 antisymmetric mirror-pair vectors W_i in Z^{32} then satisfy W_i . W_i = 14
and W_i . W_j = 0 (i != j), so ||sum W_i||^2 = 84 === 4 (mod 8), whereas every
coordinate of sum W_i is congruent mod 2 to the column count 3 (odd), forcing
||sum W_i||^2 === 32 * 1 === 0 (mod 8), a contradiction.
"""

import json
from itertools import combinations, product
from math import comb

N, D, W = 16, 13, 8
ALPHABET = "ACGT"
COMP_MAP = str.maketrans("ACGT", "TGCA")
COMP_IDX = (3, 2, 1, 0)

CODE = [
    "CACAACCAGCTCTACT",
    "TCGTCACTGTCATCTC",
    "ACCCCCAGACATGTTA",
    "AGGGTTTAGACCGGAA",
    "CTAGGACGAAGGAAAC",
]


def rc(word: str) -> str:
    return word[::-1].translate(COMP_MAP)


def hamming(x: str, y: str) -> int:
    return sum(a != b for a, b in zip(x, y))


def verify_lower_bound() -> int:
    if len(set(CODE)) != len(CODE):
        raise ValueError("duplicate codewords")
    for w in CODE:
        if len(w) != N:
            raise ValueError(f"wrong length: {w}")
        if set(w) - set(ALPHABET):
            raise ValueError(f"invalid symbol in {w}")
        gc = w.count("C") + w.count("G")
        if gc != W:
            raise ValueError(f"wrong GC count {gc} in {w}")
    closure = CODE + [rc(w) for w in CODE]
    if len(set(closure)) != 2 * len(CODE):
        raise ValueError("closure collision with reverse complements")
    min_dist = min(hamming(x, y) for x, y in combinations(closure, 2))
    if min_dist < D:
        raise ValueError(f"minimum distance {min_dist} < {D}")
    return len(CODE)


def verify_upper_bound() -> int:
    # Target: rule out M = 6 (so K = 12 words in D = C U rc(C)).
    M = 6
    K = 2 * M
    max_nonmate_agree = N - D  # 3

    # 1. Verify Watson-Crick complementation is a fixed-point-free involution,
    #    and mirror-pair mate agreements are always even (0 or 2 per mirror pair).
    for a in range(4):
        if COMP_IDX[a] == a or COMP_IDX[COMP_IDX[a]] != a:
            raise ValueError("complement is not a fixed-point-free involution")
    for a, b in product(range(4), repeat=2):
        # At mirror pair {p, N-1-p}, x has (a, b) and rc(x) has (comp(b), comp(a)).
        ag_pair = int(a == COMP_IDX[b]) + int(b == COMP_IDX[a])
        if ag_pair not in (0, 2):
            raise ValueError("mirror-pair mate agreement not in {0, 2}")
    max_mate_agree = max_nonmate_agree - (max_nonmate_agree % 2)  # 2

    # 2. Upper bound on total agreements over all C(12, 2) = 66 unordered pairs in D.
    n_pairs = comb(K, 2)
    n_nonmate = n_pairs - M
    max_total_agree = M * max_mate_agree + n_nonmate * max_nonmate_agree  # 6*2 + 60*3 = 192

    # 3. Exhaustively enumerate all C(12+3, 3) = 455 four-letter column histograms summing to 12.
    hist_count = 0
    min_col_agree = None
    minimizers = []
    for h in product(range(K + 1), repeat=4):
        if sum(h) != K:
            continue
        hist_count += 1
        ag = sum(comb(c, 2) for c in h)
        if min_col_agree is None or ag < min_col_agree:
            min_col_agree = ag
            minimizers = [h]
        elif ag == min_col_agree:
            minimizers.append(h)

    if hist_count != comb(K + 3, 3):
        raise ValueError("incomplete histogram enumeration")
    if min_col_agree != 12 or minimizers != [(3, 3, 3, 3)]:
        raise ValueError(f"unexpected column minimizer: {min_col_agree}, {minimizers}")

    min_total_agree = N * min_col_agree  # 16 * 12 = 192
    if min_total_agree != max_total_agree:
        raise ValueError("Plotkin + mate-parity equality check failed")

    # 4. Equality (192 == 192) forces:
    #    - Every column j in 0..15 has exact counts (3, 3, 3, 3).
    #    - Every mate pair (x_i, y_i) has exact agreement A(x_i, y_i) = 2.
    #    - Every non-mate pair (x_i, x_j), (x_i, y_j) (i != j) has exact agreement 3.
    #    Exhaustively verify the antisymmetric mirror-pair inner-product and mod-2 identities.
    #    Set a = x_i[p], c = y_i[p] = comp(x_i[15-p]); define w(a, c)[L] = [a==L] - [c==L].
    for a1, c1, a2, c2 in product(range(4), repeat=4):
        b1, b2 = COMP_IDX[c1], COMP_IDX[c2]
        # Mirror-pair agreements: same = [a1==a2] + [b1==b2], cross = [a1==c2] + [b1==comp(a2)]
        same = int(a1 == a2) + int(b1 == b2)
        cross = int(a1 == c2) + int(b1 == COMP_IDX[a2])
        dot = sum((int(a1 == L) - int(c1 == L)) * (int(a2 == L) - int(c2 == L)) for L in range(4))
        if dot != same - cross:
            raise ValueError("inner-product identity failed")
    for a, c, L in product(range(4), repeat=3):
        w_entry = int(a == L) - int(c == L)
        v_entry = int(a == L) + int(c == L)
        if (w_entry - v_entry) % 2 != 0:
            raise ValueError("parity identity failed")

    # 5. Verify every odd integer square is 1 (mod 8).
    for r in (1, 3, 5, 7):
        if (r * r) % 8 != 1:
            raise ValueError("odd square mod 8 check failed")

    # 6. Compute ||sum_{i=1}^6 W_i||^2 two ways modulo 8:
    #    - Orthogonality: W_i . W_i = N - max_mate_agree = 14,
    #                     W_i . W_j = max_nonmate_agree - max_nonmate_agree = 0 (i != j),
    #      so ||sum W_i||^2 = 6 * 14 = 84 === 4 (mod 8).
    #    - Coordinatewise: N/2 = 8 mirror pairs x 4 letters = 32 coordinates,
    #      each sum_i W_i(p, L) === n_{p, L} = 3 === 1 (mod 2),
    #      so sum_{p, L} S(p, L)^2 === 32 * 1 === 0 (mod 8).
    if N % 2 != 0:
        raise ValueError("expected even length")
    norm_sq = M * (N - max_mate_agree)  # 84
    n_coords = (N // 2) * 4             # 32
    if norm_sq % 8 == n_coords % 8:
        raise ValueError("no mod-8 contradiction")

    return M - 1


def main() -> None:
    lo = verify_lower_bound()
    hi = verify_upper_bound()
    if lo != hi:
        raise ValueError(f"bounds do not meet: [{lo}, {hi}]")
    print(
        json.dumps(
            {
                "table": "A4^GC,RC",
                "n": N,
                "d": D,
                "w": W,
                "lower_bound_words": CODE,
                "upper_bound_norm_sq": 84,
                "upper_bound_coords": 32,
                "exact_value": lo,
            }
        )
    )
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
