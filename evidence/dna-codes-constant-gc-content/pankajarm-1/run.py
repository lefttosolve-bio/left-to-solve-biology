"""Exact verifier for an explicit DNA code with constant GC-content.

Problem: dna-codes-constant-gc-content (lefttosolve.com biology).
Table: A_4^{GC}(n=9, d=5, w=4).

The code below is DATA. This program checks, with integer arithmetic only:
  * every word has length n and letters in {A,C,G,T};
  * every word has exactly w letters in {C,G};
  * the words are pairwise distinct;
  * every pair of distinct words has Hamming distance >= d;
It then prints the table, n, d, w, the size M, the codewords, and the interval
[M, U], where U = 4^(n-d+1) is the Singleton bound (any code of minimum Hamming
distance d over a 4-letter alphabet injects into 4^(n-d+1) words after deleting
d-1 fixed coordinates).  So M <= A_4^{GC}(n,d,w) <= U is certified.
No search, no randomness, no floating point.
"""
import json
import sys

TABLE = "GC"
N, D, W = 9, 5, 4

CODE = """
AAAAGTGCG AAACTGTGG AAAGCCACA AACAAGCCA AACACCTTG AACCATGTC AACTGAACC AAGATACGC
AAGCACTCT AATCCACAG AATGCTTGC AATGGGATG AATTACGGG ACACAGGAT ACACCTATG ACAGACTTC
ACATTTGGC ACCCTATAC ACCTAACTG ACCTCGAAA ACGAATACC ACGGTCAAT ACGTGATGA ACTACAGGT
ACTGTACCA AGAACATCC AGACTCCAA AGAGTAGTG AGATAGACG AGCATGATC AGCTGCTAT AGGAGAAAG
AGGGAGTAA AGGTCTGTA AGTAGTCGA AGTCAAAGC AGTGATGCT ATAAGCAGC ATAGATCGG ATAGGGTCT
ATCACTCAC ATCATCGCT ATCCACAAG ATCTAGTGC ATGAAGGTG ATGCGTCTT ATGCTGACA ATGGCAATC
ATTGTGGAC CAACGATTC CAAGGTAGT CAATCGGTT CAATTACCG CACATTGGA CAGAGGTAT CAGTACATC
CATACTCCT CATCTGCTA CATGTCTAG CATTGTGAC CCAAAGAGA CCCGATTAT CCGATATTG CCGTTTCAA
CCTCGAAAT CCTGTTATC CCTTAATCC CGAAATCTC CGATTGTAC CGCGTAAAA CGGTAAGAT CGTCCTTAA
CGTTCAATG CTAAACTCG CTACTTGAG CTAGCATGA CTATCTACC CTATGCCTA CTCAAACGT CTCAGTATG
CTCTTAGTC CTGACCAAA CTTACGTTC CTTAGAGCA CTTCACGTT CTTTAGCAG GAAATCGTC GAATCTCGA
GAATGCAAG GACTGGTTA GAGAATCAG GAGTCATAC GAGTTTGCT GATACGGAA GATAGATGG GATCGTACA
GATGAACTC GATTTGAGC GCAAGTTAC GCAGGAATA GCGCATTTA GCTAACATG GCTTTAGAG GGAATTAGG
GGACAATAG GGAGCTTTT GGCAAAGTA GGCTATAAC GGGCTAATT GGTTTCTCA GTAACACTG GTACAGATC
GTAGACGAA GTATGAGGT GTCATGTAG GTCGTTCTA GTCTCCATT GTGTAACCA GTTAATGGC GTTAGCCAT
GTTCCATCT GTTGCTAAG TAACACCTG TAAGGGCAA TACCGTTAG TACGACTGA TACGCAGAT TACTTCCAC
TAGATCACG TAGGTGTTC TAGTAGCGT TAGTGAGTG TATCCCAGT TATCTAGCC TATTCGTCG TCACTACGT
TCAGTTTCG TCATCAGCA TCCAGATCT TCCCTCATA TCCTCTTTC TCGACGATT TCGTACTAG TCTATCTGC
TCTCATCAC TCTGAGGTA TCTTGTAGG TGAAACGGT TGATGTCCT TGCACTACA TGCCAGTTT TGCTTATGG
TGGAGCTTA TGGATTGAC TGGGATATG TGTAAACCG TGTCTGAAG TGTGGATAC TGTGTCCTT TTAATGCCC
TTACCCTAC TTACGAACG TTAGGTGTC TTCGTGAGT TTCTATGCG TTGACTTGG TTGGTACAG TTGTGGAAC
TTGTTCGGA TTTCGGTGA TTTGACACC TTTTCACGC
"""

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def hamming(x, y):
    return sum(1 for a, b in zip(x, y) if a != b)


def revcomp(x):
    return "".join(COMP[c] for c in reversed(x))


def main():
    words = CODE.split()
    M = len(words)
    assert M == len(set(words)), "duplicate codewords"
    for x in words:
        assert len(x) == N, ("bad length", x)
        assert set(x) <= set("ACGT"), ("bad letter", x)
        assert sum(1 for c in x if c in "CG") == W, ("bad GC content", x)
    # sanity checks of the distance routines
    assert hamming("ACGT", "ACGT") == 0 and hamming("ACGT", "TGCA") == 4
    assert revcomp("AACG") == "CGTT"
    pairs = 0
    for i in range(M):
        x = words[i]
        for j in range(i + 1, M):
            assert hamming(x, words[j]) >= D, ("distance too small", x, words[j])
            pairs += 1
    rc_checks = 0
    if TABLE == "GCRC":
        for x in words:
            for y in words:  # all ordered pairs, including x == y
                assert hamming(x, revcomp(y)) >= D, ("reverse-complement condition fails", x, y)
                rc_checks += 1
    U = 4 ** (N - D + 1)
    print("table", "A4^" + TABLE, "n", N, "d", D, "w", W)
    print("size", M, "pairs checked", pairs, "rc checks", rc_checks)
    for x in words:
        print(x)
    print(json.dumps({"interval": [str(M), str(U)]}))


if __name__ == "__main__":
    sys.exit(main())
