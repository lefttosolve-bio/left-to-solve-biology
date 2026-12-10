#!/usr/bin/env python3
"""Certified lower bound E_4(7,3) >= 365: an explicit 365-word code over {A,C,G,T} of length 7
with pairwise Levenshtein (insertion/deletion/substitution) distance at least 3.

Everything here is exact integer arithmetic.  The program re-derives the distance of every one
of the C(365,2) = 66430 pairs with the standard unit-cost dynamic program, checks that the words
are distinct and of length 7, and prints the resulting enclosure of E_4(7,3) as

    {"interval": ["365", "744"]}

lo = 365 is certified by the list below (exhaustive verification, no floating point).
hi = 744 is the Hamming sphere-packing bound 4^7 / (1 + 7*3), computed below: Levenshtein
     distance >= 3 forces Hamming distance >= 3, so radius-1 Hamming balls are disjoint.
     Both endpoints are computed here: the interval is self-contained, no external input.
     (The sharper published upper bound for this cell is 614, A. Yeung's edit-metric table of
     2026-12-05; it is cited in README.md and not needed for the certified content, E_4(7,3) >= 365.)
"""

N = 7            # word length
D = 3            # required minimum Levenshtein distance
ALPHABET = "ACGT"

WORDS = """\
AAAAAGG
AAACTTC
AAAGCCG
AAATGGT
AACACCT
AACCCAA
AACCTCG
AACGGTT
TCAGAGA
AACTACA
AACTGAG
AAGAGGC
AAGCAGA
AAGCTAT
AAGGCGT
AAGGGAA
AAGTCTG
AAGTTCC
AATATTG
AATCCGG
ATGGGCT
AATGATA
AATGCAC
AATTGTC
AATTTAA
ACAACGT
ACAATTA
CAGATCA
ACATCAA
ACATGCG
ACCAAGA
ACCCCGC
TTTTGGA
ACCGGGG
TTTTACC
ACCTGTA
ACGAGCA
ACGCCTA
CCTTGAA
ACGGTGA
CCCCTTA
ACTACCG
ACTAGAC
ACTCGGA
ACTCTAG
ACTGCTT
TAGGTTC
ACTTTGC
AGAACCA
AGAAGTC
AGACGAA
AGACTGT
GCTTCCC
GCATCGG
AGCATAG
AGCCAAC
AGCCCTG
GTAGATG
AGCGTTA
AGCTGCC
AGGAATA
AGGCTCA
TCGTGAG
AGGGTAC
AGGTCGC
AGGTTTT
AGTATGA
AGTCATT
AGTGGCA
AGTTCTA
TGGGGGT
ATAAGGA
ATAATCG
ATAGCTC
ATAGTAA
GCCATCA
ATCACTA
GACTTTA
ATCCTTT
ATCGACC
GGGATCC
ATGACAT
ATGATTC
ATGCTGG
ATGGAAG
TCTAAGT
ATGTCCA
ATGTGAC
ATTAACA
ATTCCCC
ATTCGTG
ATTGCGA
ATTTCAG
ATTTTCT
CAAAGCT
TTCAAGC
CAACCGA
CAAGAAC
CAATCTC
CACACAC
CACCGCC
CACGCTG
CACGTAA
CACTATT
GTAAGCC
CAGACGG
TTTACGG
CAGCCTT
CAGGGCG
CAGTAGC
CAGTGTA
CATCAGT
CATGGGA
CATGTCT
CATTCCG
CCAAACC
CCACCCT
CCACGAG
CCAGCTA
CCATTTT
TTTCCTA
CCCATGC
TTGTGTT
GTCGTGT
CCCGCGT
CCCGGCA
CCCTTCG
CCGAATG
CCGCCAC
CCGGACT
CCGGTAG
CCGTCGA
CCGTGCC
CCTACAT
CCTAGGG
CCTCCTG
CCTCTCC
CCTGATC
CCCAGTT
CGAACTT
CGACAGC
CGATATA
CGATGAC
ATCCGCA
CGCAATC
CGCCCCA
CGCTCAG
CGCTGGA
TCCTGGC
CGGATGT
CGGCTTG
CGGGAGG
CGGGCTC
CGGTCCT
CGTAAAG
CGTACCC
CGTCGCG
ACACATG
CGTGCAA
CGTGTGC
CGTTGTT
CGTTTCA
CTAACGC
CTACGGT
GGCGCGG
CTAGTCC
CTCATTG
GTGCTTA
CTCGATA
CTCGGGC
CTCTAAC
CTCTGCT
GGGGCCA
GAGGTGG
CTGCGTC
CTGGTTT
CTGTGGG
CTGTTAA
CTTAGTA
TTCCGAC
CTTGACG
CTTGGAT
CTTTCGT
CTTTTTC
TCATACT
GAAATGC
TACCCTC
GAAGGTA
GAATAAG
GACCGGT
GACGATC
GACTCGC
CTAGCAG
GAGAGAG
CAAATAG
CTTCAAA
GAGTCAA
GAGTGCT
GATAAAC
GATACGA
GATAGTT
GATCATG
GATCTCA
GATGGCC
GATTTGT
GCAAGTG
GCAGTTC
TTGATAG
GCATGAT
CCCCAGG
GCCCCCG
GCCCGTC
GCCGAAA
GCCTAGT
GCCTTAC
GCGACCT
GCGCAAG
GCGCTGC
GCGGGAC
GCGTACA
GCGTTTG
GCTAATA
GCTCCAA
GCTCTTT
TTCGCTT
GCTGTCG
TTATTTG
TCCCTGT
GGACCCC
GGAGGGC
GGAGTAT
GGATGCA
GGCAGAC
TAGCCCA
GGCCTAA
TTGTTGC
GGCGGCT
GGCTACG
GGGACTG
AGCAGGT
GGGCCGT
GGGGATT
TCGATTT
GGGTGTC
GGGTTGA
GGTAACT
GGTCGTA
GGTCTGG
GGTGGAG
GGTTAGC
GGTTCAT
TAACAAT
GTACACA
GTACCTT
GTACTAG
TTTAGCT
TTGCAGT
GTCAGGG
GTCCCGA
GTCCTCC
GTCGCAC
AGCGCAT
GTCTCTG
GTCTGAA
GTGAACG
GTGCGAT
ATATAGC
GGCATTT
GTTACTC
GTTATAA
GTTCGGC
GTTGCCT
GTTTATT
GTTTGCG
TAAACTG
TAAAGAC
TCAGGCC
TAAGTGT
TAATTCA
TTTCTCG
TACAGTA
TACATCC
CGTCTAT
TACGACT
CGGAGAA
TTGACCC
TTGGCAA
TAGCGTG
ATCTTGA
TAGTACG
TATATAT
TATCGAA
TATCTGC
TATGAGG
TATTCTT
TCAATGG
GAGCACC
TCAGCAT
GTCAAAT
GAACGCG
TCCACAA
TCCAGCG
TCCCACC
ACCCGAT
TCCGTTG
GCTGGGT
TCGAAAC
CTGAAGA
TCGCGCT
TACTTGG
TCGGCGG
TCGGGTA
TCGTCTC
TCTGCCA
GTGGGGA
ACCGTCT
TCTGTAC
TCTTTTA
CTCCCAT
TGACGTT
TGACTAC
TGATCCG
TGCAACA
TGCCGGG
TGCGCCC
TTCGTCA
TGCTCGT
TGCTTTC
TGGACGA
TGGCATC
TGGCCAG
CTGCCCG
TGGGTCG
TGGTAAA
TACGCGA
TGTCAGA
TGTCCCT
TGTGAAT
TGTGCTG
TGTTTAG
TTCCATG
TTACTGA
TTAGGGG
TTATCAC
GAAACAT
AGAGACT
GGAAAGA
TGCGGAA
TTCTTAT
AGGGGTG
AGTTGGG
ATAAATT
ACGGCCC
ACTTAAT
TTTGGTC
CAGAAAT
CGATTGG
TACAAAG
TGAATCT
TCGCTAA
AATCGCT
TGTAGGC
AACGTGC
ACGTAGG
TTAAAAA
""".split()

def lev(a, b):
    """Exact unit-cost Levenshtein distance (insertions, deletions, substitutions)."""
    n, m = len(a), len(b)
    prev = list(range(m + 1))
    for i in range(1, n + 1):
        cur = [i] + [0] * m
        ai = a[i - 1]
        for j in range(1, m + 1):
            cur[j] = min(prev[j] + 1,            # deletion from a
                         cur[j - 1] + 1,         # insertion into a
                         prev[j - 1] + (ai != b[j - 1]))   # match/substitution
        prev = cur
    return prev[m]

def main():
    assert len(WORDS) == len(set(WORDS)), "codewords are not distinct"
    for w in WORDS:
        assert len(w) == N and set(w) <= set(ALPHABET), "bad codeword: %r" % (w,)
    worst = 10 ** 9
    pairs = 0
    hist = {}
    for i in range(len(WORDS)):
        for j in range(i + 1, len(WORDS)):
            dij = lev(WORDS[i], WORDS[j])
            pairs += 1
            hist[dij] = hist.get(dij, 0) + 1
            if dij < worst:
                worst = dij
    assert worst >= D, "pairwise distance %d < %d" % (worst, D)
    # self-contained upper bound: Hamming radius-1 balls are disjoint for a code with
    # minimum Hamming distance 3, and Levenshtein distance 3 forces Hamming distance >= 3.
    ball = 1 + N * (len(ALPHABET) - 1)
    hamming_bound = len(ALPHABET) ** N // ball
    print("code size            : %d words, length %d, alphabet %s" % (len(WORDS), N, ALPHABET))
    print("pairs checked        : %d (exact DP, unit cost)" % pairs)
    print("minimum pair distance: %d" % worst)
    print("distance histogram   : %s" % sorted(hist.items()))
    print("Hamming sphere-packing bound (self-contained, weaker): E_4(7,3) <= %d" % hamming_bound)
    lo = len(WORDS)                        # certified by the explicit code above
    hi = hamming_bound                     # certified by the sphere-packing count above
    assert lo <= hi
    print("E_4(7,3) lies in [%d, %d]" % (lo, hi))
    print('{"interval": ["%d", "%d"]}' % (lo, hi))

if __name__ == "__main__":
    main()
