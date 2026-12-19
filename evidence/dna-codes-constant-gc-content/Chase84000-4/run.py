"""Certified lower bound A_4^{GC,RC}(15, 10, 7) >= 40 (Gaborit-King Table 2).

Verifies an explicit 40-word reverse-complement constant-GC DNA code over
{A, C, G, T} of length 15, GC weight 7, pairwise Hamming distance >= 10, and
pairwise reverse-complement Hamming distance >= 10 (including self-RC). Also
recomputes King's (2003) exact integer Johnson/Plotkin upper bound <= 218.
Pure Python standard library, exact integer arithmetic only.
"""
from functools import lru_cache
import json
import sys

N = 15
D = 10
W = 7

WORDS = [
    "AAATGCCAGTTAGCC",
    "AAGCTCTGAATCAGG",
    "ACACACCCTTATCAG",
    "ACCAAGGATTGGGTT",
    "ACGTCCTTCAAGTTC",
    "ACTGCGAGCAGTAAA",
    "AGAACCCGATGCTTA",
    "AGCCCGGTATAAAAC",
    "AGGGACTAGAGACAT",
    "AGTTAGACGAACGTG",
    "ATAGTCCTCTCGAGT",
    "ATCTTGGGCTTTTCG",
    "ATGAGCTCTACTGCA",
    "ATTCGGAATATGCGC",
    "CACCACTAATCGTCA",
    "CCAGGGAACTAATTG",
    "CCTCTCCTTAGAGTA",
    "CGATTGATGTGGCAA",
    "CGTAGCCAAAAGAAG",
    "CTCACCTTTTTACGG",
    "CTGTAGGACACAAGA",
    "GAAGACAGTAAGGGA",
    "GACTAGTTTAGTCCC",
    "GAGACCGACTATACT",
    "GCAAGCATGATCCTT",
    "GCGGTCGCATTATAA",
    "GCTTTGCAATCCATC",
    "GGACTCAACACTTAC",
    "GGCATGTCCATGATA",
    "GGTGGGCTTTTTGAT",
    "GTATCCACAAGAACG",
    "GTCGCGTAAAACTGT",
    "GTTAAGCGGTAACCA",
    "TAACGGCTCAACACA",
    "TATGTCAATTGCCCG",
    "TCCGACGTAACTATG",
    "TCGCCGTAGTTTCTA",
    "TGCTCCGATATCGAA",
    "TGGAAGTTCTCCTAG",
    "TTAATGCAGAGTGGG",
]

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def hamming(a: str, b: str) -> int:
    return sum(1 for x, y in zip(a, b) if x != y)


def verify_lower_bound() -> int:
    if len(WORDS) != 40 or len(set(WORDS)) != 40:
        sys.exit("duplicate or wrong word count")
    alphabet = set("ACGT")
    for s in WORDS:
        if len(s) != N:
            sys.exit(f"wrong length: {s}")
        if not (set(s) <= alphabet):
            sys.exit(f"invalid alphabet: {s}")
        if sum(1 for c in s if c in "CG") != W:
            sys.exit(f"wrong GC weight: {s}")
    rcs = [revcomp(s) for s in WORDS]
    for i in range(len(WORDS)):
        wi = WORDS[i]
        if hamming(wi, rcs[i]) < D:
            sys.exit(f"self-RC violation: {wi}")
        for j in range(i + 1, len(WORDS)):
            if hamming(wi, WORDS[j]) < D:
                sys.exit(f"Hamming violation: {wi} vs {WORDS[j]}")
            if hamming(wi, rcs[j]) < D:
                sys.exit(f"RC violation: {wi} vs rc({WORDS[j]})")
    return len(WORDS)


def plotkin_ub_gc(n: int, d: int, w: int) -> int:
    if w < 0 or w > n:
        return 0
    if d > n:
        return 1
    for m in range(2, 2000):
        tot_gc = m * w
        q, r = divmod(tot_gc, n)
        def col_min(g: int) -> int:
            a, b = g // 2, (g + 1) // 2
            c, e = (m - g) // 2, (m - g + 1) // 2
            return a * (a - 1) // 2 + b * (b - 1) // 2 + c * (c - 1) // 2 + e * (e - 1) // 2
        if r * col_min(q + 1) + (n - r) * col_min(q) > (n - d) * m * (m - 1) // 2:
            return m - 1
    return 10**9


@lru_cache(None)
def johnson_ub_gc(n: int, d: int, w: int) -> int:
    if w < 0 or w > n:
        return 0
    if d > n:
        return 1
    best = plotkin_ub_gc(n, d, w)
    if w > 0:
        best = min(best, (2 * n * johnson_ub_gc(n - 1, d, w - 1)) // w)
    if w < n:
        best = min(best, (2 * n * johnson_ub_gc(n - 1, d, w)) // (n - w))
    return best


def main() -> None:
    lo = verify_lower_bound()
    hi = johnson_ub_gc(N, D, W) // 2
    if lo != 40 or hi != 218:
        sys.exit(f"unexpected interval [{lo}, {hi}]")
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
