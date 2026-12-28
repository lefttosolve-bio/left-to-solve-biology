"""An explicit quaternary length-7 code with minimum edit distance 3.

The interval encloses the cardinality of this construction. It proves
E_4(7,3) >= 371. No optimality claim is made. Python standard library only.
"""
import json
import sys
from itertools import combinations

N = 7
D = 3
WORDS = """
AAAAAAA AAACACG AAAGAGT AAAGTTA AAATATC AACAAGG AACCCTG AACCGCC AACGTAC AACTGGT
AAGAATT AAGCAGA AAGCTTC AAGGGCT AAGGTGG AAGTCCA AATAACC AATCTAA AATGCCG AATTCTT
AATTTGC ACAAATG ACAGAAC ACAGCGG ACATCAT ACATGGC ACCACCA ACCATGT ACCCGGG ACCGACT
ACCTCTC ACCTGAA ACGATCG ACGCCTT ACGGATA ACGGCCC ACTAGTT ACTATAC ACTCCGC ACTGGAG
ACTGTCA ACTTAGA ACTTTTG AGAAACT AGACGAA AGACTTG AGATAAG AGATGTT AGATTCA AGCACAG
AGCATCC AGCCATA AGCCCCT AGCGGTG AGCTCGA AGCTTAT AGGACTC AGGAGGA AGGCGCG AGGGTTT
AGGTAGC AGTACGT AGTGGCC AGTTGGG ATAAAGC ATACAAT ATACCGA ATACTCC ATAGGCA ATAGTAG
ATCAGTC ATCCTTT ATCGCAT ATCTTGG ATGACGG ATGAGAT ATGCCAC ATGCGTA ATGGGGC ATGTTCT
ATTAGCG ATTATTA ATTCATG ATTGAAA ATTGTGT ATTTCCC CAAAGGC CAACAAC CAACCTT CAAGACA
CAATGAG CACACCG CACATTT CACCGTA CACCTGC CACGAAT CACGGGG CACTCAC CAGCTCT CAGGCGT
CAGGGAC CAGTATG CATATCA CATCGCG CATGCAA CATGGTT CATTAGT CCAAACC CCAATAA CCACGGT
CCACTTC CCAGATT CCAGTCG CCATAGG CCCAGAG CCCCACG CCCCTAT CCCGCTG CCCGGCA CCCTCGT
CCCTTTA CCGCCAA CCGCGCC CCGGAAG CCGGTGA CCGTGTT CCTACGA CCTCATA CCTCTGG CCTGCCT
CCTGGGC CCTTCAG CCTTTCC CGAAATA CGAATGT CGAGCAT CGATCTC CGATGGA CGCACGC CGCCAGT
CGCCTCA CGCGATC CGCGTAG CGCTGCG CGGAAAC CGGACCT CGGATTG CGGGGTA CGGGTCC CGGTACA
CGGTCGG CGTAACG CGTAGTC CGTCCAC CGTCTTT CGTTTAA CTAAGCT CTACCAG CTAGCGC CTAGGTG
CTATAAA CTATTTT CTCAATG CTCAGGA CTCCCTC CTCGTCT CTCTAGC CTCTCCA CTCTGAT CTGACTA
CTGATGC CTGCATT CTGCGGG CTGGCCG CTGTTAG CTTATAT CTTCACC CTTCCGT CTTCGAA CTTGAGG
CTTGTTC GAAATTG GAACTAT GAAGAAG GAAGGCC GAATAGA GACACGA GACCATC GACGTGT GACTTCC
GAGACCC GAGAGGT GAGCGAG GAGGCTG GAGGTCA GAGTAAC GAGTTTT GATCACT GATGATA GATGCGC
GATTGTC GATTTAG GCAATGC GCACAAA GCACCCC GCAGGAT GCATGTG GCATTCT GCCACAC GCCGAGG
GCCGGTC GCCGTAA GCCTATT GCCTCCG GCGAACT GCGATTA GCGCATG GCGCGGA GCGCTAC GCGGGCG
GCGTCGC GCTACTG GCTAGCA GCTCCAT GCTGACC GCTGTTT GCTTGGT GGAAAGG GGAACAA GGACATT
GGAGCCG GGAGTTC GGATACC GGATCGT GGCAGTA GGCCCGG GGCCGAT GGCGACA GGCGCTT GGCTGGC
GGCTTTG GGGATAT GGGCCCA GGGCGTC GGGGAGT GGGGCAC GGGTGCT GGGTTGA GGTCTCC GGTGGAA
GGTGTGG GGTTAAT GGTTCTA GTAAACA GTAACTC GTACGCG GTACTTA GTATGAC GTCAAGT GTCATCG
GTCCCAA GTCGCCC GTCGGAG GTGAGTG GTGCTGT GTGGATC GTGGCGA GTGTACG GTGTCAT GTTAAAG
GTTACCT GTTAGGC GTTCAGA GTTCGTT GTTTCGG GTTTTCA TAAACCT TAACATA TAAGCAC TAATAAT
TAATTGG TACCCAT TACCTCG TACGAGC TACGCTA TACTACA TACTGTG TAGAGTA TAGCCGG TAGGACG
TAGTCTC TATAGGG TATATTC TATCAAG TATCCCC TATGTAT TATTCGA TATTGCT TCAAAGA TCAAGCG
TCACTAG TCAGCCA TCAGTGT TCCAAAT TCCAGGC TCCATTG TCCCCGA TCCCGTT TCCGTCC TCGAATC
TCGACGT TCGGGAA TCGTGGG TCGTTAT TCTATCT TCTCAGT TCTCGAC TCTGCTC TCTTACG TCTTGTA
TGAACTG TGACCGC TGACTCT TGAGAAA TGAGGGG TGATTAC TGCAGCT TGCATGA TGCCTTC TGCGGAC
TGCTAGG TGCTCCC TGGAGAG TGGCACC TGGCGGT TGGTATT TGGTCAA TGGTTCG TGTAAGC TGTACCA
TGTCGTG TGTGACT TGTGCAG TGTGTTA TGTTTGT TTAAATT TTAAGAA TTACAGG TTACGTC TTAGACC
TTATCCG TTATGGT TTCCAAC TTCCGCA TTCGCGG TTCTCTT TTCTTAA TTGATCA TTGCCCT TTGCTTG
TTGGGTT TTGGTAC TTGTAGA TTGTGCC TTTACAC TTTCCTA TTTCTGC TTTGGGA TTTGTCG TTTTATC
TTTTGAG
""".split()


def levenshtein(x, y):
    # Table entry (i,j) is the cost of transforming x[:i] into y[:j].
    a = [[0] * (len(y) + 1) for _ in range(len(x) + 1)]
    for i in range(len(x) + 1):
        a[i][0] = i
    for j in range(len(y) + 1):
        a[0][j] = j
    for i, u in enumerate(x, start=1):
        for j, v in enumerate(y, start=1):
            a[i][j] = min(a[i - 1][j] + 1, a[i][j - 1] + 1,
                          a[i - 1][j - 1] + int(u != v))
    return a[-1][-1]


# Additional fully symmetric example, one representative per orbit.
SYMMETRIC = """
0000000 0001013 0001120 0010033 0010321 0011111 0011223 0011302 0012313 0100231
0102010 0102122 0103111 0103303 0110110 0111201 0112003 0112212 0112320 0113031
0113123 0120202 0121021 0121113 0123312 0130121 0132233 0132301 0133222 1000102
1001001 1002212 1002303 1003331 1011231 1012011 1012322 1013113 1020123 1020201
1021332 1022233 1031012 1032121 1100011 1101133 1101312 1103023 1110122 1113321
1122211 1123132 1130212 1131221 1132013 1200131 1200223 1203313 1211121 1212213
1220112 1222031 1223221 1230321 1311112 1312123 1313131 1332331
""".split()
REMOVE = "0012330 0031220 0102230 0201201 0302113".split()
INSERT = "0002330 0012301 0021020 0031300 0122030 0312103".split()


def reverse_pairs(reps):
    return set(reps) | {w[::-1] for w in reps}


def rotate(w):
    return w.translate(str.maketrans("0123", "0231"))


def symmetric_words(reps):
    expanded = set()
    for w in reps:
        for _ in range(3):
            expanded.update((w, w[::-1]))
            w = rotate(w)
    return expanded


def dna(words):
    return sorted(w.translate(str.maketrans("0123", "ACGT")) for w in words)


def verify(words, expected):
    size = len(words)
    if size != expected or len(set(words)) != size:
        raise ValueError("Wrong size or repeated word")
    if any(len(w) != N or any(c not in "ACGT" for c in w) for w in words):
        raise ValueError("Malformed word")
    counts = [0] * (N + 1)
    for x, y in combinations(words, 2):
        k = levenshtein(x, y)
        if k < D:
            raise ValueError(f"Too close: {x} and {y} at distance {k}")
        counts[k] += 1
    if sum(counts) != size * (size - 1) // 2 or counts[D] == 0:
        raise ValueError("Unexpected distance distribution")
    print("n", N, "d", D, "size", size, "counts", counts, file=sys.stderr)
    return counts


def enclosure():
    # The explicit 371-word witness is sufficient on its own.
    verify(WORDS, 371)

    # Reconstruct the symmetric starting set by undoing the exchange.
    target = {w.translate(str.maketrans("ACGT", "0123")) for w in WORDS}
    removed, added = reverse_pairs(REMOVE), reverse_pairs(INSERT)
    if len(removed) != 10 or len(added) != 11 or removed & target or not added <= target:
        raise ValueError("Exchange does not match the witness")
    base = (target - added) | removed
    if symmetric_words(base) != base or reverse_pairs(target) != target:
        raise ValueError("Symmetry check failed")
    first = verify(dna(base), 370)

    # A separate 370-word construction with the same prescribed symmetry.
    other = symmetric_words(SYMMETRIC)
    second = verify(dna(other), 370)
    if first[3] == second[3]:
        raise ValueError("Expected distinct distance distributions")

    print(" ".join(WORDS), file=sys.stderr)
    return len(WORDS), len(WORDS)


if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [str(lo), str(hi)]}))
