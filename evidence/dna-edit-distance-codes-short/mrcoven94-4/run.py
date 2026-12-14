"""Exact certificate for 368 <= E_4(7,3) <= 582."""

if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import comb, isqrt


N, D, M = 7, 3, 583
BONUS = 768
SIZES = range(140, 161)


def kernel(weights):
    n = len(weights) - 1
    return [sum(w * (-1)**i * 3**(j-i) * comb(h, i) * comb(n-h, j-i)
                for j, w in enumerate(weights) for i in range(j+1))
            for h in range(n+1)]


def profiles(total, low, high):
    for a, b, c in combinations_with_replacement(range(low, high+1), 3):
        d = total - a - b - c
        if c <= d <= high:
            yield a, b, c, d


def energy(p):
    return 4*sum(x*x for x in p) - sum(p)**2


def w(m):
    return (m-128)*(192-m)


def budget(m):
    return m*(1792-10*m)


class Box:
    """Bounds on singleton energy and on its difference penalty."""
    def __init__(self, rows):
        self.low = rows[0][0]
        self.high = rows[-1][0]
        self.penalty = min(f for e, f in rows)
        if self.low < self.high:
            mid = (self.low+self.high)//2
            self.left = Box([r for r in rows if r[0] <= mid])
            self.right = Box([r for r in rows if r[0] > mid])


def check_slice(m):
    # A letter count outside [32,48] already costs 10*128*3/5.
    assert BONUS == 10*128*3//5
    best = {}
    for p in profiles(m, 32, 48):
        e = energy(p)
        f = sum(((a-b) % 16)*((b-a) % 16) for a, b in combinations(p, 2))
        best[e] = min(best.get(e, f), f)
    root = Box(sorted(best.items()))
    v = w(m)

    @cache
    def local(t):
        # Lower bounds for 40 H on a triple, using the whole box.
        low = sum(x.low for x in t)
        high = sum(x.high for x in t)
        g = sum(x.penalty for x in t)
        return max(30*v - 6*high, 12*v + 12*low + 9*g, 24*v + 3*g)

    def check(boxes):
        if sum(local(t) for t in combinations(boxes, 3)) >= 40*(12*v+BONUS):
            return 1
        x = max(boxes, key=lambda r: r.high-r.low)
        assert x.low < x.high, ("unresolved slice", m)
        i, n = boxes.index(x), boxes.count(x)
        return sum(check(boxes[:i] + (x.left,)*j + (x.right,)*(n-j)
                         + boxes[i+n:]) for j in range(n+1))

    leaves = check((root,)*6)
    local.cache_clear()
    return leaves


def upper_norm(m):
    return budget(m) - 12*w(m) - (BONUS if m in SIZES else 0)


def reference_norm(m):
    # Before charging the remaining projection penalties and triple energy.
    return max(0, budget(m) - 15*w(m) - 96*20*max(0, 128-m))


@cache
def gap(a, b):
    # Floor of the positive-part squared difference of square roots.
    x, y = reference_norm(a), upper_norm(b)
    assert y >= 0
    if x <= y:
        return 0
    t = 4*x*y
    return x+y-isqrt(t)-int(isqrt(t)**2 != t)


def upper_bound():
    p = kernel((0, 6, 3, 1, 0, 0, 1))
    q = kernel((0, 10, 6, 3, 1, 0, 0, 1))
    assert p[0] == 1782 and p[3:] == [-10]*4
    assert q[0] == 9201 and q[3:] == [-15]*5
    assert M == 583 and M % 2 == 1
    v = (M-512)*(768-M)
    L = M*(q[0] + (M-1)*q[3])
    assert (v, L) == (13135, 274593)
    # Parity minima on triples and four-sets. The subtracted terms
    # count triples avoiding, and four-sets containing, the split position.
    c3, c4 = comb(7, 3)*27, comb(7, 4)*81
    constant = 21*v - L + (3*c3+2*c4)//5 - 3*(20*27+20*81)//16
    assert constant == 2538
    leaves = sum(check_slice(m) for m in SIZES)
    # A slice of a larger size would have negative squared norm.
    assert all(upper_norm(m) < 0 for m in range(174, M+1))
    assert M - 3*173 == 64
    assert all(upper_norm(m) >= 0 for m in range(64, 174))
    count = 0
    minimum = None
    for p in profiles(M, 64, 173):
        forced = 20*sum(max(0, 128-m) for m in p)
        lower = sum(gap(a, b) for a, b in combinations(p, 2))
        margin = lower + constant + 1536*forced//5 - 14*energy(p)
        assert margin > 0, ("unresolved profile", p)
        count += 1
        minimum = margin if minimum is None else min(minimum, margin)
    assert count > 0
    print(json.dumps(dict(excluded=M, profiles=count, slice_leaves=leaves,
                          minimum_margin=minimum)))
    return M-1


def require(condition, message):
    if not condition:
        raise ValueError(message)



# The construction from xor2k, PR #510, in the original order.
WORDS = """
AAAATGT AAACATC AAACGCG AAAGGAC AAATCTA AAATTCC AACAAGC AACACAA
AACCCTG AACCGGA AACCTAT AACGACT AACTGAG AAGAAAT AAGAGTC AAGCTCA
AAGGCCC AAGGTAG AAGTGCT AATATTG AATCCGC AATGATA AATGGGT AATTACG
AATTTAA ACAAGAT ACACCGT ACACTTG ACAGGGG ACATAAC ACCAGTA ACCCAGG
ACCCCCA ACCGCAC ACCGTGT ACCTCTT ACGATCG ACGCCTC ACGGGTT ACGTTAT
ACTACAG ACTATGC ACTCACT ACTCGAA ACTGTCA ACTTCCC ACTTGTG AGAACTG
AGAATAC AGACGGC AGAGAGA AGAGTTT AGATCAT AGATTGG AGCAAAG AGCACCC
AGCCGCT AGCGGTG AGCTAGT AGCTTTC AGGATTA AGGCACG AGGCCAA AGGGATC
AGGGCGG AGGTGGA AGTAGCG AGTCCTT AGTCTCC AGTGAAT ATAAGCC ATACGTT
ATAGTAA ATCAATT ATCACGG ATCCACC ATCGCTA ATCGGGC ATCTAAA ATCTTCG
ATGACCA ATGCGAC ATGCTGG ATGTATG ATGTCGT ATTACTC ATTAGGA ATTCAAG
ATTCTTA ATTGCCT ATTTAGC ATTTGAT CAAAAAC CAAACTT CAACTGC CAAGAGG
CAATACA CAATGTG CACAATG CACAGGT CACCTCG CACGCCA CACTTTT CAGACAG
CAGATCC CAGCACT CAGCGTA CAGGAAA CAGGTGT CAGTGAC CATAAGA CATCGAT
CATGGCG CATTTGG CCAAAGT CCAAGCG CCAATTC CCACACC CCACCTA CCAGTCT
CCATCAG CCCACGA CCCATAT CCCCGTG CCCGAGC CCCGGAA CCCTTCA CCGAATA
CCGCGGT CCGGCAT CCGGGCC CCGTCGC CCGTTTG CCTAGAC CCTCCCG CCTCTGA
CCTGTAG CCTTAAA CCTTGCT CGAACAA CGACATT CGACCGG CGAGCCC CGAGGAT
CGATAGC CGATTTA CGCATGG CGCCTAA CGCTGCC CGGACCT CGGAGGC CGGCAGA
CGGCTTC CGGGCTA CGGGTCG CGGTAAG CGTAGTT CGTATCA CGTCAAC CGTGATG
CGTGCGT CTAATAG CTACAAA CTACCCT CTAGCTG CTAGGGA CTATTGT CTCATTA
CTCCAGT CTCCGCA CTCGACG CTCGGTT CTCTCTC CTCTGGG CTGAAGG CTGAGAA
CTGCTAT CTGTCCG CTTAACC CTTACAT CTTCGGC CTTGTTC CTTTATT CTTTCGA
GAAACGA GAAAGCT GAACTTA GAAGCCG GAAGTAT GAATAAG GAATGGC GACAGAC
GACATCA GACGTTG GACTACC GACTCGT GAGCAGG GAGGCTT GAGTCAA GATAATC
GATAGGG GATCCCT GATCTAG GATGGAA GATGTCC GATTGTT GCACGGA GCAGCTC
GCATATT GCATTAA GCCACCG GCCCGAT GCCCTCC GCCGAAG GCCTGTC GCCTTGG
GCGAACC GCGATGA GCGCAAA GCGCGCG GCGGAGT GCGGTAC GCGTCCT GCTAAAT
GCTAGCA GCTCCAC GCTGGGC GCTGTTT GCTTCTA GGAAAGG GGAAGTC GGACCCA
GGACGAG GGAGAAC GGATTCT GGCACTA GGCCAGC GGCCTTT GGCGCAT GGCGGGA
GGCTATG GGGAATT GGGATAG GGGCCGT GGGGACA GGGTCTC GGGTGAT GGTACGC
GGTCGTA GGTGGCT GGTGTGG GGTTAGA GGTTCCG GGTTTAC GTAACAC GTAATTT
GTACATG GTAGACT GTAGTGC GTATCGG GTATGTA GTCAAGA GTCCCAA GTCGATC
GTCTTAT GTGAGGT GTGCCCC GTGGCGA GTGTAAC GTGTTCA GTTATAA GTTCACA
GTTCTGT GTTGCAG GTTTGCC GTTTTTG TAAAGAA TAAATCG TAACAAT TAAGGTT
TAAGTGA TAATCCT TACATTC TACGCGG TACGGCC TACTAGA TAGAACA TAGCCCG
TAGCTAC TAGGAGC TAGTGGG TAGTTTA TATACCC TATATAT TATCCAA TATCGTC
TATGAAG TATTCTG TATTGCA TCACGAC TCACTCA TCAGATG TCAGCAA TCATGGT
TCCAGGC TCCCATC TCCCTAG TCCGCCT TCCGTTA TCCTAAT TCCTGCG TCGAAAG
TCGAGCT TCGCCGA TCGCTTT TCGGTGG TCGTGAA TCGTTCC TCTACTT TCTGACC
TCTTAGG TGAAACC TGACCTC TGAGGCG TGATCGA TGCACGT TGCCACA TGCCGGG
TGCGATT TGCGTGC TGCTCAG TGCTGTA TGGACAC TGGAGTG TGGCGCC TGGGGGT
TGGGTAA TGGTACT TGTAAAA TGTCTTG TGTGCCA TGTGGAC TGTTATC TTAACTA
TTAAGGG TTACAGC TTAGCGT TTATACG TTATTTC TTCAAAC TTCATCT TTCCCTT
TTCCTGA TTCGGAG TTCTCCA TTGATGC TTGCATA TTGGAAT TTGGCTC TTGGGCA
TTGTGTT TTGTTAG TTTAATG TTTCCGG TTTCGCT TTTGAGA TTTGTCG TTTTCAC
""".split()


def distance(x, y):
    row = list(range(len(y)+1))
    for i, a in enumerate(x, 1):
        new = [i]
        for j, b in enumerate(y, 1):
            new.append(min(row[j]+1, new[-1]+1, row[j-1]+(a != b)))
        row = new
    return row[-1]


def lower_bound():
    size = len(WORDS)
    require(size == len(set(WORDS)) == 368, "size or duplicates")
    require(all(len(w) == N and set(w) <= set("ACGT") for w in WORDS), "word")
    counts = Counter()
    for x, y in combinations(WORDS, 2):
        h = distance(x, y)
        require(h >= D, "distance")
        counts[h] += 1
    require(sum(counts.values()) == comb(size, 2), "pair total")
    require(counts == {3: 7672, 4: 17532, 5: 24890, 6: 14916, 7: 2518},
            "distance histogram")
    print(json.dumps(dict(n=N, d=D, words=WORDS, histogram=counts)))
    return size


if __name__ == "__main__":
    lo = lower_bound()
    hi = upper_bound()
    print(json.dumps({"interval": [str(lo), str(hi)]}))
