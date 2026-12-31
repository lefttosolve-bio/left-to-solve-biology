"""Exact bounds for the GC,RC table at length 15, distance 7, weight 7."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N, D, W, M = 15, 7, 7, 1923
LIMIT = 41332
COMP = str.maketrans("ACGT", "TGCA")


def rc(word):
    return word[::-1].translate(COMP)


# Two 15-bit masks in each integer. The top mask selects the GC class.
# The two aligned blocks are interchanged by reversal. Bit 14 is central.
ORDER = (*range(7), 14, *range(13, 6, -1))
OFFSET = 595640192
ROWS = (473439417, 342405216, 414268794, 76098648, 287446572,
        219822192, 507274312, 8928288, 825759808, 154164752,
        1015568712, 1006636192, 610276424)


def decode(x):
    assert 0 <= x < 1 << 30
    return ''.join("ATCG"[2*((x >> (15+i)) & 1) + ((x >> i) & 1)]
                   for i in ORDER)


def lower():
    space = [OFFSET]
    for row in ROWS:
        space += [x ^ row for x in space]
    assert len(space) == len(set(space)) == 8192
    layer = {decode(x) for x in space if (x >> 15).bit_count() == W}
    assert len(layer) == 3776 and {rc(s) for s in layer} == layer
    base = {s for s in layer if s < rc(s)}
    removed, added = set(REMOVE.split()), set(ADD.split())
    assert len(base) == 1888 and removed <= base and not added & base
    assert len(removed) == 39 and len(added) == 74
    words = sorted((base - removed) | added)
    assert len(words) == M and all(x < rc(x) for x in words)
    mates = [rc(x) for x in words]
    full = words + mates
    assert len(set(full)) == 2*M
    own = [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        assert rc(y) == x
        distance = sum(a != b for a, b in zip(x, y, strict=True))
        assert distance >= D
        own[distance] += 1

    # A position differs iff either the class bit or the low bit differs.
    # Check every unordered pair, including the M own-mate pairs again.
    masks = []
    pairs = [0]*(N+1)
    for s in full:
        assert len(s) == N and set(s) <= set("ACGT")
        assert s.count("C") + s.count("G") == W
        g = sum(1 << i for i, c in enumerate(s) if c in "GC")
        t = sum(1 << i for i, c in enumerate(s) if c in "TG")
        for h, u in masks:
            distance = ((g ^ h) | (t ^ u)).bit_count()
            assert distance >= D
            pairs[distance] += 1
        masks.append((g, t))
    assert sum(own) == M and sum(pairs) == M*(2*M-1)
    assert pairs[D] > 0
    return words, own, pairs


REMOVE = """
AACACCGTTTACAGG AACTCCCAATTCACC AATACGAACATGGCC AATTCGTTGAAGGGG AGTCACTAGAAACGG
ATAAGCATCTTCCCG ATATGCTAGTACCGC ATCCTCCATACTTGG ATGAGGGATAAGTGC CAACAGATGGAAGTG
CAAGAGTACGTAGAC CACATCGTACAGTAC CAGCACGAACTTAAC CAGGACCTTCATATG CATAGTGCTCACATG
CATCTGTCGAGTAAC CATTTGTTCGACCAC CCATAGTAACTGACC CCCGTTGTTCCAAAA CCTCTATTGGCTGAA
CGGCAACTAGGTTTA CTAAACATGCTGGTC CTAACAGGTGAGTTC CTACACTGGTGATAG CTAGACACCTCATTC
CTATACTACCAGGAG CTCGTGCATGAATTC CTGTAGCTTGTCATC GAAAGACCAGACTTC GAAATCTACCTCGTC
GAGTTGGAAGTGATC GCAGTTTAGCGTCTA GCGCTAGATGGATTA GGGAATCTAGACAGA GGTCAAAACGCAGAA
GTGCTCCTTCTAAAC GTTCAGAGCAGAAAC TACGGGTCATGTAGA TGATGTAGTGGGCAA
"""

ADD = """
AAACTCCCTTGCAAG AAAGTCGGATCCATC AACAACGACGAAGAC AAGATGGCAGCAAAC AAGGAGGATCTGTAC
AATACGTGGAGAAGC AATTCGACCACAACG ACAAGCACTTTACCG ACATGCTGATAACGC ACGAACGGTCTAATG
ACGACTCTAGGATGA ACGTACCCACAAAAC ACTCCATAATCCGCA AGAAGCTAGACACCA AGAGGTAATAGGCGA
AGCATGGCTGTTTTC AGCTTGCGAGATTAG AGTACGAGTATTGCC AGTTCGTCAAATGGG ATAAGCTCGTGTTGG
ATATGCAGCTCTTCC ATCAACGGACCTTAG ATCCTCCAAGACATC ATCGTCGTTGTCAAG ATTCAGCGTAGGTAC
CAAATGGTCGTTCTG CAACTTTGCCTCCAA CAAGGTACGCACATA CAAGTTAAGGAGCAG CACAAAACCCTACAC
CACAAGCGTATTACG CACACCCGATAAAAG CACATCGTACATCAC CACTAATGGCAACTG CACTACATGGTTGAG
CACTAGGCAAATAGC CACTCCGCTTTAATC CAGTTCGAGGTATAC CATAAGTGGGATCCA CCAATAAGGGTACTC
CCATCAGCTGGTTTA CCATTATCCGAACAG CCCTTTACTCCAAGA CGGAAATCAGGTTCA CGTTATTGCCATGAC
CTATGGAGGGATGTA CTATTCAGCCTAGGA CTCTTGGATCTTGAC CTGAACTTGGAACAC CTGAGGCCAAATTAC
CTGATCCCTTTATCC CTGTTGCTGCTTCTA CTTATAAGCGCTGAC CTTCACTTGGTCGTA CTTCCATCCGTGTAA
CTTTAGGTGCAAGTC GAATACTCGCTTGGA GAATCGTCCGAAGTA GACAAGCAGGATATC GAGAACGGATTTTCC
GAGACGGGTAAATAC GAGTAGTTCCTTCAC GATAAATCGGCAGAC GATCGAAGGGTCTAA GATCTCAACGTGGTA
GCGATAAGTGGATCA GCTACTGGTCCTAAA GCTTTTACGCAAGAC GGATGACGAGGATTA GGTAGGTTACGAACA
GTAGAGTAGCACCAA GTAGCTTGCCAGATA GTTAGCACGCTTCAA GTTATGACCGAACCA
"""

COEFF = {
    (0, 0, 2): 94273145719,
    (0, 0, 3): 10802451438,
    (0, 0, 4): 780150763,
    (0, 0, 5): 43469981,
    (0, 0, 6): 1760305,
    (0, 1, 0): 13243644891812,
    (0, 1, 1): 2967794987519,
    (0, 1, 2): 326177698454,
    (0, 1, 3): 25356238701,
    (0, 1, 4): 1631491988,
    (0, 1, 5): 96076685,
    (0, 1, 6): 6211027,
    (0, 1, 7): 937516,
    (0, 2, 0): 15938688722959,
    (0, 2, 1): 2984427664618,
    (0, 2, 2): 285268989591,
    (0, 2, 3): 18294322752,
    (0, 2, 4): 757219655,
    (0, 2, 6): 118050,
    (0, 3, 0): 13020169198914,
    (0, 3, 1): 2353286188279,
    (0, 3, 2): 202634880581,
    (0, 3, 3): 9235488232,
    (0, 3, 5): 138486742,
    (0, 4, 1): 719145959229,
    (0, 4, 2): 79905106581,
    (0, 5, 0): 342696024762,
    (0, 5, 1): 1453797406997,
    (0, 5, 2): 190358225218,
    (0, 6, 0, 0): 1100687418931877,
    (0, 6, 1): 2031969055288,
    (0, 7, 0): 62368814719600,
    (1, 0, 0): 10803979290688,
    (1, 0, 1): 2763184673305,
    (1, 0, 2): 313440668884,
    (1, 0, 3): 23900030107,
    (1, 0, 4): 1444478149,
    (1, 0, 5): 86945258,
    (1, 0, 6): 16594433,
    (1, 1, 0): 34191681800598,
    (1, 1, 1): 5278722769117,
    (1, 1, 2): 443559804436,
    (1, 1, 3): 26031844487,
    (1, 1, 4): 1014637921,
    (1, 2, 0): 37348921948310,
    (1, 2, 1): 4982744655605,
    (1, 2, 2): 345867461459,
    (1, 2, 3): 13963569445,
    (1, 2, 6): 61389989,
    (1, 3, 0): 31193401792308,
    (1, 3, 1): 3450484499738,
    (1, 3, 2): 163086939519,
    (1, 3, 5): 705976743,
    (1, 4, 0): 16114449803613,
    (1, 4, 1): 1154283548275,
    (1, 4, 4): 4086956543,
    (1, 5, 0): 7793174020792,
    (1, 5, 0, 0): 296437267635843,
    (1, 5, 2): 5937176925,
    (1, 8, 0): 418120621821222,
    (2, 0, 0): 10242099209614,
    (2, 0, 1): 2629814888453,
    (2, 0, 2): 271366158419,
    (2, 0, 3): 14734219546,
    (2, 1, 0): 34172651898976,
    (2, 1, 1): 4852589006305,
    (2, 1, 2): 359743730197,
    (2, 1, 3): 15562461916,
    (2, 1, 5): 50733050,
    (2, 2, 0): 31813352460619,
    (2, 2, 1): 3437919451810,
    (2, 2, 2): 158214055827,
    (2, 2, 5): 635485312,
    (2, 3, 0): 22416486900640,
    (2, 3, 1): 1633197160282,
    (2, 3, 2): 19258819266,
    (2, 3, 4): 1793806967,
    (2, 3, 5): 1050062911,
    (2, 4, 0): 9184773786043,
    (2, 4, 3): 15945787823,
    (2, 5, 0): 4981470344328,
    (2, 5, 2): 212702065349,
    (2, 6, 0): 5658569625798,
    (3, 0, 0): 3040482773103,
    (3, 0, 1): 2025577523910,
    (3, 0, 2): 206651277078,
    (3, 0, 3): 675392864,
    (3, 1, 0): 22465337856936,
    (3, 1, 1): 2957463686048,
    (3, 1, 2): 172597785554,
    (3, 2, 0): 18243678754321,
    (3, 2, 1): 1259165756301,
    (3, 2, 4): 3303773171,
    (3, 3, 0): 9629519769058,
    (3, 3, 3): 16717916266,
    (3, 4, 0): 6152497802068,
    (3, 4, 2): 142595987968,
    (3, 4, 3): 46330416787,
    (3, 5, 0): 10115896422440,
    (3, 5, 2): 70079118735,
    (3, 6, 0): 32468672300491,
    (4, 0, 1): 1764510920133,
    (4, 0, 2, 0): 170448049365600,
    (4, 1, 0): 9261734541684,
    (4, 1, 1): 866359488328,
    (4, 2, 0): 8175275519967,
    (4, 2, 0, 0): 178787928802432,
    (4, 2, 2): 30171630185,
    (4, 3, 0): 4874316538319,
    (4, 3, 2): 215678559960,
    (4, 4, 0): 12055015594182,
    (4, 5, 0): 26695504184931,
    (4, 5, 3): 390465541335,
    (4, 6, 0): 64675484427296,
    (4, 6, 2): 1772309379670,
    (4, 7, 0): 24188179465008,
    (5, 0, 0): 6631839049713,
    (5, 0, 2): 1285354178181,
    (5, 1, 0, 0): 219086147168312,
    (5, 4, 0): 25466139960455,
    (5, 5, 0): 41960554386647,
    (5, 5, 2): 3098736645943,
    (5, 6, 0): 105392173524558,
    (5, 6, 2): 829707104068,
    (5, 7, 0): 175960788519142,
    (5, 8, 0): 159160173098294,
    (6, 0, 0): 75779336274116,
    (6, 5, 0): 23684546892929,
    (6, 6, 0): 172220386930546,
    (6, 7, 0): 387905710442931,
    (7, 1, 0): 47870600387481,
    (7, 8, 0): 1822785690987496,
}


@cache
def kraw(n, a, j):
    return sum((-1)**i * comb(j, i) * comb(n-j, a-i) for i in range(a+1))


@cache
def contrast(a, b, ell, r):
    return sum((-1)**i * comb(ell, i) * perm(W-r-a, ell-i)
               * perm(N-W-r-b, ell-i) * perm(r, i)**2 for i in range(ell+1))


def kernel(idx, r, j, t):
    a, b, *tail = idx
    u, v = W-r, N-W-r
    if a > u or b > v:
        return 0
    if len(tail) == 2:
        c, d = tail
        return comb(u-j, a)*comb(v-t, b)*comb(u-a, c)*comb(v-b, d)
    ell, = tail
    return kraw(u, a, j)*kraw(v, b, t)*contrast(a, b, ell, r)


def collisions(idx, m):
    a, b, c, d = idx
    cells = (comb(N, a)*comb(N-a, b)*comb(N-a-b, c)
             * comb(N-a-b-c, d)*2**(a+b))
    hits = m*comb(W, a)*comb(N-W, b)*comb(W-a, c)*comb(N-W-b, d)
    q, e = divmod(hits, cells)
    return (cells-e)*q*q + e*(q+1)**2


def upper_bound():
    m = LIMIT
    assert m == 41332 and len(COEFF) == 132
    assert sum(len(z) == 4 for z in COEFF) == 5
    for z, weight in COEFF.items():
        assert all(type(x) is int and x >= 0 for x in (*z, weight))
        assert weight > 0 and len(z) in (3, 4) and sum(z) > 0
        a, b, *rest = z
        assert a <= W and b <= N-W
        if len(rest) == 1:
            assert rest[0] <= min(W-a, N-W-b)
        else:
            c, d = rest
            assert c <= W-a and d <= N-W-b
        assert kernel(z, 0, 0, 0) > 0

    def score(r, j, t):
        return sum(w*kernel(z, r, j, t) for z, w in COEFF.items())

    diag = score(0, 0, 0)
    allowed = [score(r, j, t) for r in range(W+1)
               for j in range(W-r+1) for t in range(N-W-r+1)
               if 2*r+j+t >= D]
    off = max(allowed)
    floor = sum(w*collisions(z, m) for z, w in COEFF.items() if len(z) == 4)
    gap = floor - m*diag - m*(m-1)*off
    assert len(allowed) == 190
    assert diag == 2405827436106345990
    assert off == 9047017276322
    assert floor == 114893266899444449104752
    assert gap == 652003354884142848 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    words, own, pairs = lower()
    cert = upper_bound()
    hi = (cert['excluded'] - 1) // 2
    assert M <= hi == 20665
    result = dict(table='GC,RC', n=N, d=D, w=W, size=M, words=words,
                  self_distances=own, unordered_distances=pairs,
                  upper_bound=hi, upper_certificate=cert)
    first = json.dumps(result, separators=(',', ':'))
    last = json.dumps({'interval': [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == '__main__':
    main()
