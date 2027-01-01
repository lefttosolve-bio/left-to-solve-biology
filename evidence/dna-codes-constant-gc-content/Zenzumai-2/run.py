"""Exact certificate for 66 <= A_4^{GC}(8, 5, 4) <= 112.

Lower bound: the 66 words below are checked directly, letter by letter:
length 8, alphabet ACGT, exactly 4 letters C or G, no duplicate, and
d(x, y) >= 5 for x != y. No reverse-complement condition is claimed.

Upper bound: letter counting gives A_4^{GC}(6, 5, 2) <= 6, then two
Johnson-type shortening steps give <= 28 at (7, 5, 3) and <= 112 at (8, 5, 4).

Integer arithmetic only. Standard library only.
"""
import json

N, D, W = 8, 5, 4
WORDS = """
    AAACGGCA AACGGAGT AAGACTCG AAGTTGGC ACACACGT ACCCTTAG ACGGAACA ACTACCTC
    AGAGAGTG AGCATGCT AGCTCCAA AGGCGTTT AGTTGACC ATGAGCGA ATGGCGAT ATTGTCCG
    CAGGTAAG CATCGTAC CATGAGCT CCACTATC CCAGCTAA CCTATGGA CCTTACAG CGATGGAT
    CGGAAAGT CGGTTTCA CTAAGACG CTCCAGAA CTCTCTGT GAAACGGT GAAGTTCC GACTAACG
    GAGAGATC GAGCATGA GATCTGTG GCATGAGA GCGTAGTT GCTAGTCT GGAAACCA GGCGATAT
    GGTACAAG GGTTTCGT GTAGGCTT GTCATCAC GTGCTACT GTGTGTAG GTTGAAGC GTTTCGCA
    TACAGGAG TACCACTC TAGTGCCT TATGCCGA TCATTGCG TCGGTTGT TCGTCAAC TCTGGATG
    TGAAGTGC TGAGCACT TGCCTAGA TGGATCTG TGTCATCG TGTGTGAC TTACCCAG TTCGGTCA
    TTGAAGCC TTTCGGGT
""".split()


def require(condition, message):
    if not condition:
        raise SystemExit("FAILED: " + message)


def dist(x, y):
    return sum(a != b for a, b in zip(x, y))


def min_sum_of_squares(total, buckets):
    """Least sum of c_i^2 over nonnegative integers c_1..c_buckets with the given total."""
    q, r = divmod(total, buckets)
    return (buckets - r) * q * q + r * (q + 1) * (q + 1)


def lower_bound():
    for x in WORDS:
        require(len(x) == N and set(x) <= set("ACGT"), "length or alphabet: " + x)
        require(sum(c in "CG" for c in x) == W, "GC weight: " + x)
    require(len(set(WORDS)) == len(WORDS), "duplicate word")
    for i, x in enumerate(WORDS):
        for y in WORDS[:i]:
            require(dist(x, y) >= D, f"distance {x} {y}")
    return len(WORDS)


def upper_bound():
    # Suppose 7 words of length 6, GC weight 2, pairwise distance >= 5. Count the
    # agreements over all ordered pairs, equal pairs included: at most 7*6 + 7*6*1.
    # Per position and letter the count is a square; the 7*2 letters C/G fall into
    # 12 buckets and the 7*4 letters A/T into 12 others.
    at_most = 7 * 6 + 7 * 6 * (6 - 5)
    at_least = min_sum_of_squares(7 * 2, 12) + min_sum_of_squares(7 * 4, 12)
    require(at_least > at_most, "base case of the upper bound")
    b6 = 6                          # A(6, 5, 2) <= 6
    b7 = (2 * 7 * b6) // 3          # A(7, 5, 3): shorten at a C/G letter (3 per word)
    return (2 * 8 * b7) // 4        # A(8, 5, 4): shorten at a C/G letter (4 per word)


lo, hi = lower_bound(), upper_bound()
require(lo <= hi, "bounds cross")
print(json.dumps({"interval": [str(lo), str(hi)]}))
