"""Exact upper bounds for quaternary codes, with lower witnesses from Yeung."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement
import json
from math import comb


def require(condition, message):
    if not condition:
        raise ValueError(message)


def kernel(n, j, distance):
    """Coefficient of z^j in (1+3z)^(n-distance) (1-z)^distance."""
    return sum((-1)**i * comb(distance, i) * comb(n-distance, j-i) * 3**(j-i)
               for i in range(j+1))


def budget(n, size, weights):
    """Bound the weighted sum of energies on supports of size 1 through n-3."""
    def value(d):
        return sum(w * kernel(n, j, d) for j, w in enumerate(weights))

    require(len(weights) == n+1 and weights[0] == 0 and weights[n] == 1
            and weights[n-2:n] == (0, 0), "unexpected weights")
    off = value(3)
    require(all(value(d) == off for d in range(3, n+1)), "nonconstant kernel")
    # Ordered pairs. Each of the 3**n full-support sums has parity size % 2.
    limit = size * value(0) + size * (size-1) * off - 3**n * (size % 2)
    k = n-3
    # Each j-support occurs in comb(n-j,k-j) different k-sets.
    rates = tuple(Fraction(weights[j], comb(n-j, k-j)) for j in range(1, k+1))
    r = size % (4**k)
    return limit, rates, r * (4**k-r)


def length_six():
    limit, rates, variance = budget(6, 173, (0, 6, 3, 1, 0, 0, 1))
    needed = comb(6, 3) * min(rates) * variance
    require(needed > limit, "size 173 not excluded")
    print(f"n=6, M=173: required {needed}, available {limit}")
    return 172


def profiles(size, cap, v, t_min):
    """Generate the possible single-coordinate (e, f) pairs, ignoring order."""
    states = set()
    # Fixing a symbol and removing its coordinate leaves length six.
    counts = range(max(0, size-3*cap), cap+1)
    for a, b, c in combinations_with_replacement(counts, 3):
        d = size-a-b-c
        if not c <= d <= cap:
            continue
        gaps = [y-x for x, y in combinations((a, b, c, d), 2)]
        e = sum(x*x for x in gaps)
        f = sum((x % 64) * (64-x % 64) for x in gaps)
        # Sum the excess over the 20 four-sets containing this position.
        if e + 2*f <= 2*v - t_min:
            states.add((e, f))
    return states


def length_seven(cap):
    size = 586
    limit, rates, v = budget(7, size, (0, 10, 6, 3, 1, 0, 0, 1))
    half, base = rates[:2]
    require(half == Fraction(1, 2) and base == Fraction(3, 5),
            "unexpected first two rates")
    for j, rate in enumerate(rates[1:], 2):
        require(rate >= base and rate >= half + Fraction(j, 20),
                "insufficient rate")
    # T = sum e_i, F = sum f_i. The 35 four-sets give two inequalities.
    t_min = (35*base*v - limit) / 2
    f_max = limit - 35*half*v
    require(t_min > 0 and f_max >= 0, "unexpected budgets")
    states = profiles(size, cap, v, t_min)
    # Some coordinate i satisfies f_i / e_i <= F_max / T_min.
    # All e_i are positive because 586 is not divisible by four.
    require(size % 4 != 0, "possible zero denominator")
    candidates = sorted((e, f) for e, f in states if f*t_min <= e*f_max)
    print(f"n=7, M=586: T >= {t_min}, F <= {f_max}, {len(states)} profiles")
    for e, f in candidates:
        # The 10 four-sets containing i and another position bound that
        # position's energy g. This applies separately to all six others.
        possible = [g for g, h in states
                    if 2*t_min + 3*(e+g) + 5*max(f, h) <= 5*v]
        if possible:
            upper = e + 6*max(possible)
            require(upper < t_min, "size 586 not excluded")
            print(f"  (e,f) = ({e},{f}): T <= {e} + 6*{max(possible)} = {upper}")
    return size-1


def edit_distance(x, y):
    row = list(range(len(y)+1))
    for i, a in enumerate(x, 1):
        prev, row = row, [i]
        for j, b in enumerate(y, 1):
            row.append(min(prev[j]+1, row[-1]+1, prev[j-1]+(a != b)))
    return row[-1]


def witness(n, expected, data):
    words = data.split()
    require(len(words) == len(set(words)) == expected, "wrong witness size")
    require(all(len(x) == n and set(x) <= set("ACGT") for x in words),
            "invalid word")
    minimum = min(edit_distance(x, y) for x, y in combinations(words, 2))
    require(minimum >= 3, "invalid minimum edit distance")
    print(json.dumps({"n": n, "d": minimum, "codewords": words}))
    return len(words)


# Abraham Yeung's two published witnesses, with 0123 relabeled ACGT.
CODE_6 = """
AAATGT AACGTC AACTAG AAGACC AAGCAT AATAAA AATGGG ACAAGG ACACCA ACCGGT
ACCTCC ACGCTG ACGTAA ACTATT ACTGAC AGATCG AGCAGC AGCCCT AGGATA AGGGAG
AGTCTC AGTTAT ATAACT ATAGGA ATCATG ATCCAC ATGGTT ATGTGC ATTCCG ATTTTA
CAAGAA CAATTG CACAAC CACCTT CAGCGG CAGTCA CATAGT CATGCC CCAGCT CCATGA
CCCGTG CCGCCC CCGTTT CCTACG CCTCAA CGAACA CGACGT CGCCAG CGCTTC CGGAAT
CGGGGC CGTGTA CGTTGG CTAAAG CTACTA CTCGAT CTGAGA CTGGCG CTTCGC CTTTCT
GAAAGA GAAGCG GACCGC GACTCT GAGCTA GATGAT GATTTC GCAACC GCACAT GCCCCG
GCCTTA GCGAAG GCGGTC GCTGCA GCTTGT GGAGTT GGATGC GGCAAA GGCGGG GGGCAC
GGTACT GGTCGA GTACGG GTATCA GTCAGT GTCGCC GTGGAA GTGTTG GTTAAC GTTCTT
TAAAAT TAAGGC TACACG TACCAA TAGGTG TAGTAC TATCCT TATTGA TCAATA TCAGAG
TCCCTC TCCTAT TCGGGA TCGTCG TCTAGC TGACTG TGATAA TGCATT TGCGAC TGGAGG
TGGCCA TGTGGT TGTTCC TTACCC TTATTT TTCGTA TTCTGG TTGATC TTGCAG TTTACA
"""

CODE_7 = """
AAAAAAA AAACTTC AAAGCCG AAATGGT AACACCT AACCCAA AACCTCG AACGGTT AACGTGC AACTACA
AACTGAG AAGAGGC AAGCAGA AAGCTAT AAGGCGT AAGGGAA AAGTCTG AAGTTCC AATATTG AATCCGG
AATCGCT AATGATA AATGCAC AATTGTC AATTTAA ACAACGT ACAATTA ACACATG ACATCAA ACATGCG
ACCAAGA ACCCCGC ACCCGAT ACCGGGG ACCGTCT ACCTGTA ACGAGCA ACGCCTA ACGGCCC ACGGTGA
ACGTAGG ACTACCG ACTAGAC ACTCGGA ACTCTAG ACTGCTT ACTTAAT ACTTTGC AGAACCA AGAAGTC
AGACGAA AGACTGT AGAGACT AGCAGGT AGCATAG AGCCAAC AGCCCTG AGCGCAT AGCGTTA AGCTGCC
AGGAATA AGGCTCA AGGGGTG AGGGTAC AGGTCGC AGGTTTT AGTATGA AGTCATT AGTGGCA AGTTCTA
AGTTGGG ATAAGGA ATAATCG ATAGCTC ATAGTAA ATATAGC ATCACTA ATCCGCA ATCCTTT ATCGACC
ATCTTGA ATGACAT ATGATTC ATGCTGG ATGGAAG ATGGGCT ATGTCCA ATGTGAC ATTAACA ATTCCCC
ATTCGTG ATTGCGA ATTTCAG ATTTTCT CAAAGCT CAAATAG CAACCGA CAAGAAC CAATCTC CACACAC
CACCGCC CACGCTG CACGTAA CACTATT CAGAAAT CAGACGG CAGATCA CAGCCTT CAGGGCG CAGTAGC
CAGTGTA CATCAGT CATGGGA CATGTCT CATTCCG CCAAACC CCACCCT CCACGAG CCAGCTA CCATTTT
CCCAGTT CCCATGC CCCCAGG CCCCTTA CCCGCGT CCCGGCA CCCTTCG CCGAATG CCGCCAC CCGGACT
CCGGTAG CCGTCGA CCGTGCC CCTACAT CCTAGGG CCTCCTG CCTCTCC CCTGATC CCTTGAA CGAACTT
CGACAGC CGATATA CGATGAC CGATTGG CGCAATC CGCCCCA CGCTCAG CGCTGGA CGGAGAA CGGATGT
CGGCTTG CGGGAGG CGGGCTC CGGTCCT CGTAAAG CGTACCC CGTCGCG CGTCTAT CGTGCAA CGTGTGC
CGTTGTT CGTTTCA CTAACGC CTACGGT CTAGCAG CTAGTCC CTCATTG CTCCCAT CTCGATA CTCGGGC
CTCTAAC CTCTGCT CTGAAGA CTGCCCG CTGCGTC CTGGTTT CTGTGGG CTGTTAA CTTAGTA CTTCAAA
CTTGACG CTTGGAT CTTTCGT CTTTTTC GAAACAT GAAATGC GAACGCG GAAGGTA GAATAAG GACCGGT
GACGATC GACTCGC GACTTTA GAGAGAG GAGCACC GAGGTGG GAGTCAA GAGTGCT GATAAAC GATACGA
GATAGTT GATCATG GATCTCA GATGGCC GATTTGT GCAAGTG GCAGTTC GCATCGG GCATGAT GCCATCA
GCCCCCG GCCCGTC GCCGAAA GCCTAGT GCCTTAC GCGACCT GCGCAAG GCGCTGC GCGGGAC GCGTACA
GCGTTTG GCTAATA GCTCCAA GCTCTTT GCTGGGT GCTGTCG GCTTCCC GGAAAGG GGACCCC GGAGGGC
GGAGTAT GGATGCA GGCAGAC GGCATTT GGCCTAA GGCGCGG GGCGGCT GGCTACG GGGACTG GGGATCC
GGGCCGT GGGGATT GGGGCCA GGGTGTC GGGTTGA GGTAACT GGTCGTA GGTCTGG GGTGGAG GGTTAGC
GGTTCAT GTAAGCC GTACACA GTACCTT GTACTAG GTAGATG GTCAAAT GTCAGGG GTCCCGA GTCCTCC
GTCGCAC GTCGTGT GTCTCTG GTCTGAA GTGAACG GTGCGAT GTGCTTA GTGGGGA GTTACTC GTTATAA
GTTCGGC GTTGCCT GTTTATT GTTTGCG TAAACTG TAAAGAC TAACAAT TAAGTGT TAATTCA TACAAAG
TACAGTA TACATCC TACCCTC TACGACT TACGCGA TACTTGG TAGCCCA TAGCGTG TAGGTTC TAGTACG
TATATAT TATCGAA TATCTGC TATGAGG TATTCTT TCAATGG TCAGAGA TCAGCAT TCAGGCC TCATACT
TCCACAA TCCAGCG TCCCACC TCCCTGT TCCGTTG TCCTGGC TCGAAAC TCGATTT TCGCGCT TCGCTAA
TCGGCGG TCGGGTA TCGTCTC TCGTGAG TCTAAGT TCTGCCA TCTGTAC TCTTTTA TGAATCT TGACGTT
TGACTAC TGATCCG TGCAACA TGCCGGG TGCGCCC TGCGGAA TGCTCGT TGCTTTC TGGACGA TGGCATC
TGGCCAG TGGGGGT TGGGTCG TGGTAAA TGTAGGC TGTCAGA TGTCCCT TGTGAAT TGTGCTG TGTTTAG
TTAAATT TTACTGA TTAGGGG TTATCAC TTATTTG TTCAAGC TTCCATG TTCCGAC TTCGCTT TTCGTCA
TTCTTAT TTGACCC TTGATAG TTGCAGT TTGGCAA TTGTGTT TTGTTGC TTTACGG TTTAGCT TTTCCTA
TTTCTCG TTTGGTC TTTTACC TTTTGGA
"""


if __name__ == "__main__":
    hi6 = length_six()
    hi7 = length_seven(hi6)
    lo6 = witness(6, 120, CODE_6)
    lo7 = witness(7, 364, CODE_7)
    print(f"Additional result: {lo7} <= E_4(7,3) <= {hi7}")
    print(json.dumps({"interval": [str(lo6), str(hi6)]}))
