"""Exact lower and upper certificates for A_4^{GC,RC}(7,3,3)."""
if not __debug__:
    raise SystemExit(1)

import json
from math import comb

N, D, W, M = 7, 3, 3, 140
COMP = str.maketrans("ACGT", "TGCA")
WORDS = """
ACCACAA GGCAAAA CAAACAC TACCCAA AGAACCA CTAAACC ACAAACG CCCTAAA GTACAAC CATCTGA
ACGAAAC GCTAACA TCTCAAC CTGCAAA CTTACCA ATTCCAC ACCTATG TGTACAC CGGTATA GCAGAAA
TACTACC AAAAGCC CGATAAC TGAGCAA TTCTCAC AAGGACA ACTTCCA CATGAAC GATGCAA TAGTCCA
GAGTAAC CGTTCAA ATGGCAA CCAAGAA AACCTCA AACCAAC GAACGAA GCAATAC TACAGAC ATCCGAA
ATCATCC TCGGTAA TGACTAC ACGATCA ACCGAAT AGGCTAA CTTAGAC ACATTCC TCCTTCA TAAGGCA
CTCGTAA AGCTTAC AGTCAAG CAGTGAA AAGGTAC ACTTGAC CATTTCC AGAGACT GCATCTA GATTGCA
ATTGGCA CTGTTAC ACACATC AACACTC GACCATA GAAACGA TAACCTC AAGCCTA ACTCAGA CAGAATC
TCTACGA GATAAGC CGTAAGA CACTCTA CAAGAGA AGTAACC GAAGATC CTAGCTA ATCTCGA CTCTATC
AATTCGC AGTGCTA ATGTAGC CCCATTA TTCGACA TCAAGTC AGACGTA ATAGGAC CTACTTC AAGAGGA
AAACTGC CTTCGTA CTGATGA CGTATTC ATGAGTC AACGGTA ACAGTGA CAATGTC CTATGGA AGATCTC
ACGTGTA ACAAGGT ATAACGC AGTTGGA CCACAAT CTCACAT ATCCACT CATCCAT AGCTACA AAGACAG
ATGACCT AACAAGG CGATTCA AGCATGA CAATCCT CTAGAAG ATATCCG ACGTACT AATGCCT CCAATCT
ACACTAG AGAAGAG AAGCGAT CAAATGG CAAGGAT AACTGCT CACTTAG CCTGTAT AAGTTCG GCTCTAA
CAACATG TGACACA CACAACA CACGATT CCTGATA AAAGCTG ACTACTG CCTAAAG TCTATCC ACTGTTC
""".split()


def rc(x):
    return x[::-1].translate(COMP)


def verify_lower():
    assert len(WORDS) == M
    full = WORDS + [rc(x) for x in WORDS]
    assert len(set(full)) == 2 * M
    pairs = [0] * (N + 1)
    own = [0] * (N + 1)
    for i, x in enumerate(full):
        assert len(x) == N and set(x) <= set("ACGT")
        assert x.count("C") + x.count("G") == W
        assert rc(rc(x)) == x
        for j, y in enumerate(full[:i]):
            dist = sum(a != b for a, b in zip(x, y, strict=True))
            assert D <= dist <= N
            pairs[dist] += 1
            if i == j + M:
                assert x == rc(y)
                own[dist] += 1
    assert sum(pairs) == M * (2 * M - 1) and sum(own) == M
    assert pairs[D] > 0
    return own, pairs


def verify_upper():
    # Deleting D-1 = 2 coordinates from C union C^R (2|C| distinct words, GC=3, d_H>=3)
    # yields distinct length-5 words over {A,C,G,T} with GC weight in {1,2,3}.
    rem = N - (D - 1)
    w_min = max(0, W - (D - 1))
    w_max = min(rem, W)
    max_doubled = sum(comb(rem, k) for k in range(w_min, w_max + 1)) * (2 ** rem)
    hi = max_doubled // 2
    assert rem == 5 and (w_min, w_max) == (1, 3)
    assert max_doubled == 800 and hi == 400
    assert M <= hi
    return hi, max_doubled


def main():
    own, pairs = verify_lower()
    hi, max_doubled = verify_upper()
    result = dict(
        table="GC,RC",
        n=N,
        d=D,
        w=W,
        size=M,
        words=WORDS,
        self_distances=own,
        unordered_distances=pairs,
        upper_bound=hi,
        doubled_singleton_gc_bound=max_doubled,
    )
    first = json.dumps(result, separators=(",", ":"))
    last = json.dumps({"interval": [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == "__main__":
    main()
