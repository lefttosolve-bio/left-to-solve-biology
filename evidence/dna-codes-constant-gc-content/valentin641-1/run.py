"""Certified enclosure for A_4^{GC,RC}(17, 12, 8): 36 <= A_4^{GC,RC}(17, 12, 8) <= 112.

Lower bound: explicit 36-word constant-GC, reverse-complement DNA code of length 17,
GC weight 8, minimum pairwise Hamming distance 12, and minimum reverse-complement
Hamming distance 12, extracted from a symmetrically monomial-scaled coset of a
reverse-invariant [17, 4, 12]_4 elliptic quadric (ovoid) code over F_4.

Upper bound: exact integer King (2003, Thm. 2) Johnson recursion seeded by the
exact Cauchy-Schwarz/Plotkin column-agreement bound on A_4^{GC}(n, d, w), together
with A_4^{GC,RC}(n, d, w) <= floor(A_4^{GC}(n, d, w) / 2).

Pure Python standard library, exact integer arithmetic only, no floats, no randomness.
"""

from functools import lru_cache
import json

N = 17
D = 12
W = 8

WORDS = [
    "AACTTTGTAGCCGCTCT",
    "AGTGGTCACGGTAGTAT",
    "ATTCACGAACCTCTCGT",
    "CAAGGTCAATCAGTAGC",
    "CACCAGTCAAAACTTCG",
    "CAGTCCGGAGTATTCTA",
    "CCATGTAGAAGTCACCT",
    "CCCAAGGTATTTGAGGA",
    "CCTCTACCAGCTTATTC",
    "CGGTTTGTCTGGAAATC",
    "CGTACGAGCATGTATAG",
    "CGTGTAGAAATCCGACA",
    "CTACGTGCACTGACTAA",
    "CTCGAGAAAGGGTCATT",
    "CTGGTTTCCACCTTCAT",
    "CTTCCGCACTACATGTA",
    "CTTTTATGATAGGCCGG",
    "GACAGCAAACTTTGTCC",
    "GACGATGGCCTACAAAT",
    "GAGACATCCTAATAGGC",
    "GAGGTGCTATATCGCTT",
    "GCGCCAGTCATTATTCT",
    "GGTTCTCCACAGTTACT",
    "GTTGCTATAGTCAACGC",
    "TAATCTCCCATCCGTTC",
    "TACGCACGATGGAATCA",
    "TATCAAAGCGACTGCCT",
    "TATTGGGAAGAGCAGAC",
    "TCAATCGCATACATCCC",
    "TCAGCTATCTAGGCGAT",
    "TCTAAACACCTGACAGC",
    "TCTGGGTGACTCGTTTT",
    "TGCACATCAGTTCCCAT",
    "TGGGATGGAAATTCTGC",
    "TTCCCAGTACAAGGATC",
    "TTTAGGCCAAGATGCGA",
]

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def rc(word: str) -> str:
    return "".join(COMP[ch] for ch in reversed(word))


def hdist(a: str, b: str) -> int:
    return sum(1 for x, y in zip(a, b) if x != y)


def verify_lower_bound() -> int:
    if len(WORDS) != len(set(WORDS)):
        raise ValueError("duplicate codewords")
    rcs = []
    for w in WORDS:
        if len(w) != N:
            raise ValueError(f"wrong length: {w}")
        if any(ch not in COMP for ch in w):
            raise ValueError(f"invalid alphabet character: {w}")
        gc = sum(1 for ch in w if ch in ("C", "G"))
        if gc != W:
            raise ValueError(f"wrong GC weight {gc}: {w}")
        r = rc(w)
        if hdist(w, r) < D:
            raise ValueError(f"self-RC distance < {D}: {w}")
        rcs.append(r)

    m = len(WORDS)
    for i in range(m):
        for j in range(i + 1, m):
            if hdist(WORDS[i], WORDS[j]) < D:
                raise ValueError(f"pairwise distance < {D} for ({i}, {j})")
            if hdist(WORDS[i], rcs[j]) < D:
                raise ValueError(f"RC distance < {D} for ({i}, {j})")
            if hdist(WORDS[j], rcs[i]) < D:
                raise ValueError(f"RC distance < {D} for ({j}, {i})")
    return m


def plotkin_gc(n: int, d: int, w: int):
    """Exact Cauchy-Schwarz / Plotkin column-agreement upper bound for A_4^{GC}(n, d, w)."""
    den = 2 * n * d - n * n - 2 * n * w + 2 * w * w
    if den > 0:
        return (2 * n * d) // den
    return None


@lru_cache(maxsize=None)
def upper_gc(n: int, d: int, w: int) -> int:
    """Exact integer King (2003, Thm. 2) Johnson-Plotkin upper bound for A_4^{GC}(n, d, w)."""
    if w < 0 or w > n:
        return 0
    if d > n:
        return 1
    if d == n:
        return 2 if (w == 0 or w == n) else 4
    best = plotkin_gc(n, d, w)
    if best is None:
        best = 10**18
    if w > 0:
        best = min(best, (2 * n * upper_gc(n - 1, d, w - 1)) // w)
    if w < n:
        best = min(best, (2 * n * upper_gc(n - 1, d, w)) // (n - w))
    return best


def main() -> None:
    lo = verify_lower_bound()
    hi = upper_gc(N, D, W) // 2
    if lo > hi:
        raise ValueError(f"inconsistent enclosure [{lo}, {hi}]")
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
