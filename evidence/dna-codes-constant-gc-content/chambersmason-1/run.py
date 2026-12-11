#!/usr/bin/env python3
"""A_4^GC(9,5,4) >= 168: an explicit DNA code of length 9, Hamming distance 5, GC-content 4.

Table A_4^GC of Gaborit-King (n=9, d=5, w=4). Previous record: 134 (King table, 2010), 158 (owhs/DNA_GC_codes_2026).
Everything is checked here from the definition, in integers, with the standard library only:
  * every word has length n over {A,C,G,T} and exactly w letters in {C,G};
  * the words are pairwise distinct;
  * every pair of distinct words is at Hamming distance >= d.
The lower endpoint printed is the number of words that passed. The upper endpoint is the elementary bound 4^(n-d+1):
deleting the first d-1 coordinates is injective on a code of minimum distance d (Singleton bound).
"""
import json
from itertools import combinations

TABLE, N, D, W = "A4GC", 9, 5, 4
CODE = """
AAAAGTGCG AAACTGTGG AAAGCCACT AAATCGCTC AACAAGCCT AACACCTTG
AACCATGTC AACTGAACC AAGGAATCG AATCCACAG AATCGCTCA AATGCTTGC
AATGGGATG AATTACGGG ACAATCCAG ACACAAGCT ACACCTATG ACAGACTTC
ACATTTGGC ACCCTATAC ACCGGTAAT ACCTAACTG ACGAATACC ACGTGGTTT
ACTAGAGTC ACTTCCAAC ACTTTGCCA AGAACATCC AGAGTAGTG AGATAGACG
AGCAGTTGA AGCATGATC AGCTCAGAA AGGAGAAAG AGGTCTAGT AGTCAAAGC
AGTGATGCA ATAAGCAGC ATAGATCGG ATCACTCAC ATCATCGCA ATCCACAAG
ATCTAGTGC ATGAAGGTG ATGCGTGAA ATGCTGACT ATGGCAATC ATTCCCGTT
ATTGGACCT ATTGTGGAC CAACGATTC CAAGAGGTA CAATCCTGA CAATTACCG
CACAAAGAG CACATTTCC CAGAGGTAA CAGCTTCAT CAGGTAAGA CAGTACATC
CATAGCCTT CATCATACG CATGTCTAG CATTGTGAC CCAAAGAGT CCAGCATAT
CCGATATTG CCTCGAAAA CCTGTTATC CCTTAATCC CGAAATCTC CGACTCATA
CGATTGTAC CGCTTTGTT CGTTCAATG CTAAACTCG CTATCTACC CTCAGTATG
CTCATACGT CTCTGCTAT CTGCAACTA CTGGATTAC CTTACGTTC CTTTAGCAG
GAAATCGTC GAATGCAAG GACCTAATG GACGTTGAA GAGACGATT GAGTATGCT
GAGTCATAC GATACTCCA GATAGATGG GATTTGAGC GCAAGTTAC GCGAAACAT
GCTAACATG GCTGAGTAA GCTTTAGAG GGAATTAGG GGACAATAG GGAGCTTTA
GGCTATAAC GGTCGTATT GGTTTCTCT GTAACACTG GTAGTATGC GTATCGGAT
GTCATGTAG GTCCATTCA GTCGAAGTT GTCTCCATA GTGTAAAGG GTGTTTCTC
GTTAATGGC GTTCTCCAA GTTGCTAAG TAACACCTG TAACCTGGT TAAGGGCAT
TACCGTTAG TACGACTGT TACGCACTA TACTTCCAC TAGATCACG TAGGTGTTC
TAGTAGCGA TAGTGAGTG TATCTAGCC TATTCGTCG TCACTACGA TCAGTTTCG
TCCAGATCT TCCCAGATA TCCTCTTTC TCGAGTCTA TCGTACTAG TCGTCAACA
TCTATCTGC TCTCATCAC TCTTGTAGG TGAAACGGA TGAAGGTTG TGATCTCAG
TGCACCAAT TGCTTATGG TGGATTGAC TGGCCATTT TGGGATATG TGTAAACCG
TGTCTGAAG TGTGGATAC TGTGTTCGT TGTTAGGTC TTAATGCCC TTACCCTAC
TTACGAACG TTAGCGAGA TTAGGTGTC TTCCTTAGC TTGACTTGG TTGGTACAG
TTGTGGAAC TTGTTCGGT TTTAGCGAG TTTCGGTGT TTTGACACC TTTTCACGC
""".split()


def hamming(a, b):
    return sum(1 for x, y in zip(a, b) if x != y)


def main():
    assert len(CODE) == len(set(CODE)), "duplicate codeword"
    for word in CODE:
        assert len(word) == N and set(word) <= set("ACGT"), word
        assert sum(1 for ch in word if ch in "CG") == W, word
    dmin = min(hamming(a, b) for a, b in combinations(CODE, 2))
    assert dmin >= D, dmin
    # Singleton-type upper bound, proved in README.md: puncturing D-1 coordinates is injective.
    punctured = {word[D - 1:] for word in CODE}
    assert len(punctured) == len(CODE)
    upper = 4 ** (N - D + 1)
    print("table", TABLE, "n", N, "d", D, "w", W, "size", len(CODE), "min distance", dmin)
    for word in CODE:
        print(word)
    print(json.dumps({"interval": [str(len(CODE)), str(upper)]}))


if __name__ == "__main__":
    main()
