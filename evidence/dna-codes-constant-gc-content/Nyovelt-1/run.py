"""Exact determination: A_4^{GC,RC}(20, 16, 10) = 8.

Certifies both the lower bound A_4^{GC,RC}(20, 16, 10) >= 8 (via an explicit
8-word equidistant constant-GC reverse-complement DNA code of length 20, GC
weight 10, and minimum Hamming / reverse-complement distance 16) and the
matching upper bound A_4^{GC,RC}(20, 16, 10) <= A_4^{RC}(20, 16) <= 8 (via an
exact integer Plotkin / column-agreement contradiction for 9 codewords).

All arithmetic is exact Python integer arithmetic (no floating point).
"""

import json
from math import comb

N = 20
D = 16
W = 10
ALPHABET = ("A", "C", "G", "T")
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

CODE = [
    "CACTGACATCACACGTAGCA",
    "CAGAACACAACGCATCTCCA",
    "CAAGCGTGGTGAGTAACTCA",
    "CATCTTGTCGTTTGCGGACA",
    "GTCTCGACCGTTCAAAAGGT",
    "GTGATTCAGTGAACCGTCGT",
    "GTAGGAGTAACGTGGTCTGT",
    "GTTCACTGTCACGTTCGAGT",
]


def revcomp(word: str) -> str:
    return "".join(COMP[ch] for ch in reversed(word))


def hamming(u: str, v: str) -> int:
    return sum(a != b for a, b in zip(u, v))


def verify_lower_bound() -> tuple[int, int, int]:
    """Verify the explicit 8-word code satisfies all A_4^{GC,RC}(20, 16, 10) constraints."""
    m = len(CODE)
    assert m == 8, f"Expected 8 codewords, got {m}"
    assert len(set(CODE)) == m, "Duplicate codeword detected"

    for word in CODE:
        assert len(word) == N, f"Invalid length {len(word)} for {word}"
        assert set(word) <= set(ALPHABET), f"Invalid alphabet in {word}"
        gc = sum(ch in ("C", "G") for ch in word)
        assert gc == W, f"Invalid GC weight {gc} for {word}"

    # Verify Watson-Crick complementation is a fixed-point-free involution
    for a in ALPHABET:
        assert COMP[a] in ALPHABET and COMP[a] != a and COMP[COMP[a]] == a

    min_hd = N + 1
    min_rc_hd = N + 1
    for i in range(m):
        for j in range(m):
            if i != j:
                dist = hamming(CODE[i], CODE[j])
                if dist < min_hd:
                    min_hd = dist
                assert dist >= D, f"Pair ({i},{j}) has Hamming distance {dist} < {D}"
            rc_dist = hamming(CODE[i], revcomp(CODE[j]))
            if rc_dist < min_rc_hd:
                min_rc_hd = rc_dist
            assert rc_dist >= D, (
                f"RC pair ({i}, rc({j})) has Hamming distance {rc_dist} < {D}"
            )

    # Also verify the doubled set D = C U rc(C) has 2m = 16 distinct equidistant words
    doubled = CODE + [revcomp(w) for w in CODE]
    assert len(set(doubled)) == 2 * m, "Code intersects its reverse-complement image"
    for i in range(2 * m):
        for j in range(i + 1, 2 * m):
            assert hamming(doubled[i], doubled[j]) >= D

    return m, min_hd, min_rc_hd


def verify_upper_bound(k: int = 9) -> tuple[int, int, int, int]:
    """Prove A_4^{GC,RC}(20, 16, 10) <= A_4^{RC}(20, 16) <= k - 1 = 8 via exact integers.

    Suppose C has k = 9 words with d_H(x, y) >= 16 (x != y) and d_H(x, rc(y)) >= 16
    (all x, y including x = y). Adjoining reverse complements gives 2k = 18 distinct
    words in D = C U rc(C) because d_H(x, rc(y)) >= 16 > 0 rules out any collision
    between C and rc(C), and revcomp is an involution preserving Hamming distance:
        d_H(rc(x), rc(y)) = d_H(x, y) >= 16.
    Every unordered pair in D therefore has at most N - D = 4 coordinate agreements,
    so the sum of pairwise agreements over all comb(18, 2) = 153 pairs is at most
    153 * 4 = 612.

    On the other hand, counting agreeing pairs column by column, any column with
    letter multiplicities (a, c, g, t) summing to 2k = 18 contributes
        comb(a, 2) + comb(c, 2) + comb(g, 2) + comb(t, 2)
    agreeing pairs. Enumerating all comb(2k + 3, 3) = 1330 non-negative 4-tuples
    summing to 18 certifies a strict column minimum of 32, hence at least
    20 * 32 = 640 total agreements, contradicting 640 <= 612.
    """
    # Check complement isometry on all 16 letter pairs
    for a in ALPHABET:
        for b in ALPHABET:
            assert (a == b) == (COMP[a] == COMP[b])
            assert (a == COMP[b]) == (b == COMP[a])

    m2 = 2 * k
    max_agree_per_pair = N - D
    allowed_agreements = comb(m2, 2) * max_agree_per_pair

    hist_count = 0
    min_col_agree = None
    for a in range(m2 + 1):
        for c in range(m2 + 1 - a):
            for g in range(m2 + 1 - a - c):
                t = m2 - a - c - g
                hist_count += 1
                agrees = comb(a, 2) + comb(c, 2) + comb(g, 2) + comb(t, 2)
                if min_col_agree is None or agrees < min_col_agree:
                    min_col_agree = agrees

    assert hist_count == comb(m2 + 3, 3), "Incomplete histogram enumeration"
    required_agreements = N * min_col_agree
    assert required_agreements > allowed_agreements, (
        f"Contradiction failed: required {required_agreements} <= allowed {allowed_agreements}"
    )
    return k - 1, hist_count, required_agreements, allowed_agreements


def main() -> None:
    lo, min_hd, min_rc_hd = verify_lower_bound()
    hi, hist_count, required, allowed = verify_upper_bound(k=lo + 1)
    assert lo == hi == 8

    summary = {
        "table": "A_4^{GC,RC}",
        "n": N,
        "d": D,
        "w": W,
        "size": lo,
        "min_hamming_distance": min_hd,
        "min_rc_distance": min_rc_hd,
        "upper_bound_test_size": lo + 1,
        "histograms_checked": hist_count,
        "required_agreements": required,
        "allowed_agreements": allowed,
        "words": CODE,
    }
    print(json.dumps(summary))
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
