"""Exact certificate for 81 <= A_4^{GC,RC}(13, 8, 6) <= 383.

Lower bound: the 81 words below are checked directly, letter by letter:
length 13, alphabet ACGT, exactly 6 letters C or G, no duplicate,
d(x, y) >= 8 for x != y, and d(x, revcomp(y)) >= 8 for all x, y (x = y included).

Upper bound: letter counting gives A_4^{GC}(10, 8, 4) <= 12, three Johnson-type
shortening steps give A_4^{GC}(13, 8, 6) <= 767, and a reverse-complement code C
is disjoint from revcomp(C), so 2|C| <= 767. Same proof as pull request #984.

Integer arithmetic only. Standard library only.
"""
import json

N, D, W = 13, 8, 6
WORDS = """
    AAACACTACACGG AAAGAGTCGCGAA AAAGGTGGGACTT AAATCAGCCAACC AACCCCAGTGTAA AACGCGTTATAGG
    AACGTTGAAGTCC AAGATTTGGCTGG AATTACCGTTCCC AATTGATCTGGGG ACAAGGTTTCCTG ACACTGGAGTATC
    ACATAACCACCGT ACATGCTGAAGCA ACCATGTCCTTCA ACCTCACTGTTAC ACGCCATCAATTG ACGGCTTATCACA
    ACTCAATTGGCCA ACTCACGATCGAT ACTGATAGCTGTG AGACAGCGCTTAT AGACGTACCGATA AGAGGATAGTTCG
    AGCCTTTTTAGCG AGCGTAAGACCTA AGGACCATGTGTA AGGATACAGGCAT AGGTTGTTCCAAC AGTAACACACACG
    AGTAGAGGAATGC ATATGTCACTGGC ATCACATACCGAG ATCATCCTCACTC ATCTCTTCGACGA ATGCTGAAAGGGA
    ATGGTCACTTCAG ATTCATCCGCTTC ATTCGGTGGAAAG ATTGGCTTCCTGA CAAATCTGCTGAC CACAACGTGATCA
    CACTATGGACATG CACTGGTCAATAC CAGCATAAGGAAC CATCGTTGATCGA CATGCATTTCCAC CCAGTACTAGGAA
    CCGAGAATATACC CCGTAGGCTTAAA CCTTTTTACACCC CGAATGCACAAGA CGCAATACTTCTC CGTCCAGAATAAG
    CGTCTCTTAGTTC CTACCCGTTCATA CTAGTTTCACAGC CTGAGTCCAAGTA CTGTACATTAGGC CTTACGAAGTTGC
    CTTTCACGACTCA GACCGAAAGAGTA GAGTACTCAGCTA GATACGTGCCATA GATTTACAGCAGC GCATCAAACGTGA
    GCCAATATACGGA GCTCTCACTAAGA GGACCGTTAACAA GGCGACTACTAAA GGGAGATCTCTAA GGTTTTTGGGGAA
    GTAATCAAGCCCA GTCAAAGCAGAAC GTCTGGATTGACA GTGCATTGCATCA TAATGGGGTCTGA TACCAACCTCACA
    TAGGCACAAACGA TGAAATCGAGCCA TTACGAGCGTCAA
""".split()
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def require(condition, message):
    if not condition:
        raise SystemExit("FAILED: " + message)


def revcomp(x):
    return x.translate(COMPLEMENT)[::-1]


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
        for j, y in enumerate(WORDS):
            require(i == j or dist(x, y) >= D, f"distance {x} {y}")
            require(dist(x, revcomp(y)) >= D, f"reverse-complement distance {x} {y}")
    return len(WORDS)


def upper_bound():
    # Suppose 13 words of length 10, GC weight 4, pairwise distance >= 8. Count the
    # agreements over all ordered pairs, equal pairs included: at most 13*10 + 13*12*2.
    # Per position and letter the count is a square; the 13*4 letters C/G fall into
    # 20 buckets and the 13*6 letters A/T into 20 others.
    at_most = 13 * 10 + 13 * 12 * (10 - 8)
    at_least = min_sum_of_squares(13 * 4, 20) + min_sum_of_squares(13 * 6, 20)
    require(at_least > at_most, "base case of the upper bound")
    b10 = 12                        # A(10, 8, 4) <= 12
    b11 = (2 * 11 * b10) // 7       # A(11, 8, 4): shorten at an A/T letter (7 per word)
    b12 = (2 * 12 * b11) // 5       # A(12, 8, 5): shorten at a C/G letter (5 per word)
    b13 = (2 * 13 * b12) // 6       # A(13, 8, 6): shorten at a C/G letter (6 per word)
    return b13 // 2                 # C and revcomp(C) are disjoint


lo, hi = lower_bound(), upper_bound()
require(lo <= hi, "bounds cross")
print(json.dumps({"interval": [str(lo), str(hi)]}))
