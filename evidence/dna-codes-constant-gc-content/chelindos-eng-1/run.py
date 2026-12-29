#!/usr/bin/env python3
"""Certified enclosure ["28", "30"] for A_4^{GC,RC}(16, 12, 8).

Lower bound 28: verifies the 28 explicit length-16 DNA codewords (exact GC weight 8,
no duplicates, pairwise Hamming distance >= 12, and reverse-complement Hamming distance
>= 12 for all pairs including self).

Upper bound 30: exact integer proof via the constant-GC Plotkin bound and King's
Johnson-type coordinate projection (O. D. King, Electron. J. Combin. 10 (2003), R33, Thm. 2):
  A_4^GC(15, 12, 8) <= 15, A_4^GC(15, 12, 7) <= 15  =>  A_4^GC(16, 12, 8) <= 60
  =>  A_4^{GC,RC}(16, 12, 8) <= floor(60 / 2) = 30.

Pure Python standard library; zero floats, zero network access.
"""
import json
import math
from functools import lru_cache

TABLE = "GCRC"
N = 16
D = 12
W = 8

CODEWORDS = [
    "AAACCGTCCCCAATGA",
    "AAGGTTCCAAGGTTCC",
    "AAGTGCGAGGACATAG",
    "ACCATGGTTGGTACCA",
    "ACCCGACGCAAATCAT",
    "ACTTCTATGTCCTCGC",
    "AGGAGAAGTCCTCTTC",
    "AGTAACCCCTGCCAAA",
    "ATAGAAGTGCGAGGAC",
    "ATCGGCTAATCGGCTA",
    "CAAATCATACCCGACG",
    "CAACGTTGGTTGCAAC",
    "CACACACAGTGTGTGT",
    "CAGGAGCGTGAAGATA",
    "CCCAATGAAAACCGTC",
    "CCTGTATCTTCACGCT",
    "CCTTGGAACCTTGGAA",
    "CGATTAGCCGATTAGC",
    "CGCGATATCGCGATAT",
    "CGCTCCTGTATCTTCA",
    "CTGCCAAAAGTAACCC",
    "CTTCTCCTGAAGAGGA",
    "GATACAGGAGCGTGAA",
    "GCAGCCCATACTAAAC",
    "GCGCTATAGCGCTATA",
    "GTGTGTGTCACACACA",
    "TACTAAACGCAGCCCA",
    "TCGCACTTCTATGTCC",
]

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def hamming(x, y):
    return sum(a != b for a, b in zip(x, y))


def revcomp(s):
    return "".join(COMP[c] for c in reversed(s))


def plotkin_gc_upper(n, d, w):
    """Exact integer upper bound from Cauchy-Schwarz on coordinate counts:
    M(M-1)*d <= M^2 * (n/2 + w*(n-w)/n), i.e., M*(2*n*d - n^2 - 2*w*(n-w)) <= 2*n*d.
    """
    denom = 2 * n * d - n * n - 2 * w * (n - w)
    if denom > 0:
        return (2 * n * d) // denom
    return None


@lru_cache(None)
def upper_gc(n, d, w):
    if w < 0 or w > n or d > n:
        return 0
    total = math.comb(n, w) * (1 << n)
    if d <= 1:
        return total
    if d == n:
        return min(total, 4)
    ub = math.comb(n, w) * (1 << (n - 1))
    pv = plotkin_gc_upper(n, d, w)
    if pv is not None and pv < ub:
        ub = pv
    if w < n:
        ub = min(ub, (2 * n * upper_gc(n - 1, d, w)) // (n - w))
    if w > 0:
        ub = min(ub, (2 * n * upper_gc(n - 1, d, w - 1)) // w)
    return ub


def main():
    assert len(CODEWORDS) == len(set(CODEWORDS)), "duplicate codeword"
    for x in CODEWORDS:
        assert len(x) == N, f"wrong length: {x}"
        assert all(c in "ACGT" for c in x), f"invalid symbol: {x}"
        assert sum(c in "CG" for c in x) == W, f"wrong GC count: {x}"

    m = len(CODEWORDS)
    rcs = [revcomp(x) for x in CODEWORDS]
    for i in range(m):
        xi = CODEWORDS[i]
        for j in range(i + 1, m):
            assert hamming(xi, CODEWORDS[j]) >= D, f"Hamming violation: {xi}, {CODEWORDS[j]}"
        for j in range(m):
            assert hamming(xi, rcs[j]) >= D, f"RC violation: {xi}, rc({CODEWORDS[j]})"

    # For d >= 1, C and revcomp(C) are disjoint and form an ordinary GC code of size 2*|C|.
    ub = upper_gc(N, D, W) // 2
    assert m <= ub, f"inconsistent bounds: {m} > {ub}"
    print(json.dumps({"interval": [str(m), str(ub)]}))


if __name__ == "__main__":
    main()
