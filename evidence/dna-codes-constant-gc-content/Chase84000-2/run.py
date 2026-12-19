"""Certified lower bound A_4^{GC,RC}(18, 12, 9) >= 56 (Gaborit-King Table 2).

Verifies an explicit 56-word reverse-complement constant-GC DNA code over
{A, C, G, T} of length 18, GC weight 9, pairwise Hamming distance >= 12, and
pairwise reverse-complement Hamming distance >= 12 (including self-RC). Also
recomputes King's (2003) exact integer Johnson/Plotkin upper bound <= 450.
Pure Python standard library, exact integer arithmetic only.
"""
from functools import lru_cache
import json
import sys

N = 18
D = 12
W = 9

WORDS = [
    "AACCATTGTCTCCGCTGT",
    "AACCCGCTTCAAGCTAAC",
    "AACCGCAATCGTATGGCA",
    "AACCTAGCTCCGTAACTG",
    "AATACTGACTTAGGGCCG",
    "AATATCCGCTGGTTCAGC",
    "ACGGATCTCTGAACGTGA",
    "AGCTCCATCTAGAGCTTG",
    "AGCTTTTCCTCACTGGAC",
    "AGTGACCCTCATTGGCAT",
    "AGTGCATATCTGACAGGC",
    "AGTGGTGTTCCCGTCATA",
    "AGTGTGAGTCGACATTCG",
    "ATACACTACTCGGCCCAA",
    "CAATCGTGCTTGCATCTC",
    "CCCCAGACCTGGTTTTAT",
    "CCCCGATTCTTAGGAGTA",
    "CCTAATTGTCCGTAGGCA",
    "CCTACGCTTCGTATACTG",
    "CCTAGCAATCAAGCCTGT",
    "CCTATAGCTCTCCGTAAC",
    "CGGACACCCTAATAATCC",
    "CTCTACCCTCGACACATA",
    "CTCTCATATCCCGTTTCG",
    "CTCTGTGTTCTGACGCAT",
    "CTCTTGAGTCATTGAGGC",
    "CTTGAAGGCTCACTACGT",
    "CTTGGGCACTAGAGTACA",
    "GAAAACCCTCTGACTTCG",
    "GAAAGTGTTCGACAAGGC",
    "GAAATGAGTCCCGTGCAT",
    "GAGCCCATCTTTTCACGT",
    "GAGCTTTCCTGCGATACA",
    "GCTTACTACTGTCGATCC",
    "GCTTGTAGCTTCATTGGG",
    "GGAGCTGACTACCCTTAT",
    "GGAGTCCGCTCTAAAGTA",
    "GGGTATTGTCAAGCACTG",
    "GGGTGCAATCCGTATAAC",
    "GGGTTAGCTCGTATCTGT",
    "GTCAATCTCTCCTGTCTC",
    "GTCAGCGCCTATGTAAAG",
    "TACGCACCCTTCATCCAA",
    "TACGTGGTCTGTCGGATT",
    "TCAAAAGGCTGCGACTTG",
    "TCAAGGCACTTTTCGGAC",
    "TCGCCATATCGACAGCAT",
    "TCGCGTGTTCATTGTTCG",
    "TCGCTGAGTCTGACCATA",
    "TGTCCGTGCTATGTGTGA",
    "TGTCTAAACTCCTGCGCT",
    "TTAGCGCTTCCGTACTGT",
    "TTAGGCAATCTCCGACTG",
    "TTAGTAGCTCAAGCGGCA",
    "TTGTAGACCTCTAAGCCG",
    "TTGTGATTCTACCCCAGC",
]

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def hamming(a: str, b: str) -> int:
    return sum(1 for x, y in zip(a, b) if x != y)


def verify_lower_bound() -> int:
    if len(WORDS) != 56 or len(set(WORDS)) != 56:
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
    if lo != 56 or hi != 450:
        sys.exit(f"unexpected interval [{lo}, {hi}]")
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
