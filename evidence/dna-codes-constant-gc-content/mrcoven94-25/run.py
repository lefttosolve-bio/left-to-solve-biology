"""Exact lower and upper certificates for A4^(GC,RC)(17,3,8)."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from functools import cache
from itertools import combinations, product
from math import comb, perm

N, D, W = 17, 3, 8
M = 38365184
LETTERS = "ATCG"
COMP = dict(zip("ATCG", "TAGC", strict=True))
KEYS = (0, 1, 2, 3, 16, 17, 18, 19)
FULL = 4095
A = (4, 5, 8, 9, 12, 13, 15, 14, 11, 10, 7, 6)
B = (28, 31, 20, 23, 24, 27, 26, 25, 22, 21, 30, 29)
# Each line holds one 5-letter center per selected RC pair, at one key.
CENTERS = (
    (0, "AATAT TAAAA"),
    (1, "ATAAA AATTA"),
    (2, "AAAAT TATAA"),
    (3, "AAATA ATTAA"),
    (16, "TTAAA ATTTA AAATT"),
    (17, "ATATA"),
    (18, "AATAA TAATA ATAAT"),
    (19, "AAAAA"),
    (0, "ATGAA ACATA ACTAT TGTAA GTAAT TGATT GTTTA CATTT TACTA CAAAA"),
    (1, "AACAT GTTAT CTATA TGTTA AAGTA ACTTT CATAA GAATT ACAAA TGAAT"),
    (2, "TCTAA AGTTT TCATT AGAAA ATCTA AAGAT"),
    (3, "AGTAT AAGAA TCTTA TTCAA TCAAT AGATA"),
    (16, "TCTAT TGATA AGAAT AACTT ACTTA ATCAA TAGAA"),
    (17, "ATGTA TACAA GAAAT ATCAT AGATT GTTTT CATTA TGTAT ACTAA TCATA CTAAA"),
    (18, "TCAAA TGTTT ACATT AGTAA AACTA"),
    (19, "GTTAA CATAT CTATT AACAA TGAAA ACAAT GAATA AGTTA TCTTT"),
    (0, "GTGAA GCTAT CATAG GAGTT CAAGT GCATA TCCTT ACCAA GAAAC CTTGA CGTTT AGTCA AGGAT TGGTA CGAAA"),
    (1, "GGAAA CCATA GATCA AGGTA CAGAA CTGTT CCTAT GTACT CTAAC GGTTT ACCTT ACTGA TGGAT TCCAA CATTC"),
    (2, "GAACA CACAA TCGAA TGCAT GGATT GTTCT ACGTT ACAGA CTTAC CAATC CCTTA AGCTA CCAAT CTCTT GGTAA"),
    (3, "CGATT AGACA GACTT CAAAG GCAAT GCTTA GATAC ACGAA TGCTA CTAGA CGTAA CATGT GTCAA TCGTT AGCAT"),
    (16, "GCTTT CAAAC ACGAT AGCAA CGTAT CATCA GCAAA CTTTC TGCTT CGATA GTCAT TCGTA CTACT GACTA"),
    (17, "TCCAT CACTT CTATC TGGAA CTCAA ACCTA ACTCT CATAC CGAAT AGGTT GCTAA GATGT GCATT TCACA CGTTA GTAGA"),
    (18, "GTTGA GTAAC TCTCA CCAAA AGCTT GGATA ACGTA CTCTA GAAGT GGTAT TGCAA CACAT TCGAT ACACT CAATG CCTTT"),
    (19, "TCCTA CTAAG CTTCT GTCTT GGAAT CCATT ACCAT CAACA AGGAA GACAA CCTAA GAATC TGGTT GGTTA"),
    (0, "TTGCG TCAGG GCCTA CGTGT GGAGA AAGCC TGCTG AGGAG TGACC TTCGC GGCAT GAGGT CGGTA GCTCT ACCAC CTCAG CCGAT CCACA GAACG AACGG CTTCC CCTTG AGCCA TCGTC GTTGG GTGAC CACCT CAAGC ACGGA GGTTC"),
    (1, "CATCC TTGGG GACAC CAGAG GTACG CCACT ACCGT CCCTA TCTGC AGCTC TGTCG CGTGA CTAGC CGCAT AACCG GGAGT GGGTA CGATG CTGCA GCTCA TGGAC GTCGA GATGG GCGAT ACGTG TCCAG GCATC AAGGC AGGCT TTCCC"),
    (16, "AACGC AGTCC CGGAT GCACA CCTCT TTCGG ACGAC TCCTC ACTGG AAGCG CCGTA CTCCA GCCAT CGAGA TGGTG GAGTC GGCTA GGTGT CTTGC TTGCC GAAGG GGAAC TCGGT AGCAG CAACC CACTG GTGGA GTTCG TGCCT CCAAG"),
    (17, "GTAGG AACCC CTGTG GTCTC CATGC GGTGA TGGCA GGGAT AGACG TCGAG ACAGC GCACT GATCG GCGTA TTGGC CCTCA CCCAT GCTAC GACGT CGAGT ACCTG CAGCT CTACC CGCTA TGCAC AGGTC CGTAG TTCCG TCCGA AAGGG"),
    (0, "CCCGA GCGTC CGCTC GGCCT GCCAG CCGCT CGGAG GGGGA"),
    (1, "GGCCA GCGCT CGGGA GGGAG GCCAC CCGTC CGCTG CCCGT"),
    (2, "GCGGA CGCAC CGGCA GCCTG GGCGT CCGAG GGGTC CCCCT"),
    (3, "GCGGT CGCGA GGCAC CCCTG CCGAC GGGTG CGGCT GCCCA"),
    (16, "GCACC CCCTC CCTCG GGGAC GCGTG CGAGC CGCAG"),
    (17, "GGGCT GCGAC CCGGA CCCAG CGGTC CCACC GGCTG CGCCA GCCGT"),
    (18, "GGCAG CGGAC GCCTC CCGTG CCTCC"),
    (19, "GGCTC GCGAG GCTCC GCCGA CCCAC CCACG CCGGT CGCCT GGGCA CGTGC CGGTG"),
    (0, "CGCCG CCCGC"),
    (1, "CCCCC"),
    (2, "GCCCC CGCGC"),
    (3, "CGCCC CCGCG GCCGC"),
    (16, "CGGCC"),
    (17, "CCGCC GGCCC"),
    (18, "CCCCG CCGGC"),
    (19, "CGGGC GCGCC CCCGG"),
)


def pack(data):
    encoded = base64.b64encode(zlib.compress(data, 9))
    assert zlib.decompress(base64.b64decode(encoded, validate=True)) == data
    return encoded.decode("ascii")


def rc(word):
    return "".join(COMP[a] for a in reversed(word))


def weight(word):
    return word.count("C") + word.count("G")


def distance(x, y):
    return sum(a != b for a, b in zip(x, y, strict=True))


def checks(labels):
    assert len(labels) == 12 and all(0 <= a < 32 for a in labels)
    out = bytearray([0])
    for a in labels:
        out += bytes(b ^ a for b in out)
    assert len(out) == 4096
    return out


def rev(x):
    return int(f"{x:012b}"[::-1], 2)


def alphabet():
    assert (N, D, W) == (17, 3, 8)
    assert set(LETTERS) == set("ACGT") and len(LETTERS) == 4
    for i in range(12):
        for g, t in product(range(2), repeat=2):
            x = LETTERS[2*g+t]
            j = 11-i
            a = (rev(g << i) >> j) & 1
            b = ((FULL ^ rev(t << i)) >> j) & 1
            assert LETTERS[2*a+b] == COMP[x] and weight(x) == g
            for h, u in product(range(2), repeat=2):
                assert (x != LETTERS[2*h+u]) == bool((g ^ h) | (t ^ u))


def rows(low):
    blocks = [[] for _ in range(32)]
    mates = [None]*32
    for t, key in enumerate(low):
        u = FULL ^ rev(t)
        assert 0 <= u <= FULL and FULL ^ rev(u) == t
        if mates[key] is None:
            mates[key] = low[u]
        assert mates[key] == low[u]
        blocks[key].append(t)
    assert sorted(mates) == list(range(32))
    data = bytearray()
    columns = []
    for key, row in enumerate(blocks):
        assert len(row) == 128 and mates[mates[key]] == key
        last = -1
        for t in row:
            assert last < t <= FULL and low[t] == key
            data.extend(t.to_bytes(2, "little"))
            last = t
        # Construct both possible columns of actual letters at every
        # position in the row. Store the verified class of each column.
        info = []
        for i in range(12):
            pair = []
            for g in (0, 1):
                col = "".join(LETTERS[2*g+((t >> i) & 1)] for t in row)
                assert len(col) == 128 and set(col) <= set("ACGT")
                assert weight(col) == 128*g
                pair.append(g)
            info.append(pair)
        columns.append(info)
    assert len(data) == 8192
    return blocks, mates, columns, pack(data)


def reflect(k, z):
    # Predicted key for the reflected center, verified on every block.
    return z ^ (z >> 4) ^ (2*(k & 1))


def outer_lists(high, low):
    blocks, mates, columns, packed = rows(low)
    lists = {}
    histograms = {}

    @cache
    def self_counts(delta, key):
        hist = [0]*13
        for t in blocks[key]:
            u = FULL ^ rev(t)
            hist[(delta | (t ^ u)).bit_count()] += 1
        assert sum(hist) == 128
        return hist

    for k in range(6):
        masks = [g for g in range(4096) if g.bit_count() == W-k]
        assert len(masks) == len(set(masks)) == comb(12, W-k)
        for z in KEYS:
            buf = bytearray()
            hist = [0]*13
            for g in masks:
                key = high[g] ^ z
                h = rev(g)
                assert 0 <= h <= FULL and rev(h) == g and h.bit_count() == W-k
                assert mates[key] == high[h] ^ reflect(k, z)
                classes = [p[(g >> i) & 1] for i, p in enumerate(columns[key])]
                assert len(classes) + 5 == N and sum(classes) + k == W
                for i, num in enumerate(self_counts(g ^ h, key)):
                    hist[i] += num
                buf.extend(g.to_bytes(2, "little"))
                buf.append(key)
            assert len(buf) == 3*len(masks) and sum(hist) == 128*len(masks)
            lists[k, z] = pack(buf)
            histograms[k, z] = hist
    return packed, lists, histograms


def centers(histograms):
    reps = []
    doubled = {}
    hist = [0]*(N+1)
    for z, words in CENTERS:
        for x in words.split():
            k = weight(x)
            y = rc(x)
            w = reflect(k, z)
            assert x != y and rc(y) == x and reflect(k, w) == z
            for mid, key in ((x, z), (y, w)):
                assert len(mid) == 5 and set(mid) <= set("ACGT")
                assert weight(mid) == k and key in KEYS
                assert mid not in doubled
                doubled[mid] = (k, key)
            d = distance(x, y)
            for e, count in enumerate(histograms[k, z]):
                if count:
                    assert d + e >= D
                    hist[d+e] += count
            reps.append([x, k, z])
    assert len(reps) == 400 and len(doubled) == 800
    assert hist == [0, 0, 0, 13440, 0, 99840, 0, 733568, 0, 2797056,
                    0, 7243136, 0, 11751936, 0, 11019904, 0, 4706304]
    assert sum(hist) == M and hist[D] > 0
    king_2010, aboluion_2012 = 26355520, 26355520
    assert M > king_2010 and M > aboluion_2012
    for k, size in enumerate((4, 16, 30, 30, 16, 4)):
        for z in KEYS:
            assert list(doubled.values()).count((k, z)) == size
    return reps, doubled, hist


def distances(high, low, doubled):
    # For each short outer difference record its syndrome at every
    # possible signed change of outer GC count, even unrealizable ones.
    bad = {(budget, change): set() for budget in range(D)
           for change in range(-5, 6)}
    tried = 0
    for size in range(1, D):
        for pos in combinations(range(12), size):
            for digits in product((1, 2, 3), repeat=size):
                u = sum(1 << i for i, a in zip(pos, digits, strict=True) if a & 2)
                v = sum(1 << i for i, a in zip(pos, digits, strict=True) if a & 1)
                assert (u | v).bit_count() == size
                r = u.bit_count()
                for change in range(-r, r+1, 2):
                    for budget in range(size, D):
                        bad[budget, change].add(high[u] ^ low[v])
                tried += 1
    assert tried == sum(comb(12, j)*3**j for j in range(1, D)) == 630
    # Distinct words with the very same center must differ outside.
    assert 0 not in bad[D-1, 0]
    sizes = {x: 128*comb(12, W-k) for x, (k, z) in doubled.items()}
    assert sum(sizes.values()) == 2*M
    total = sum(comb(n, 2) for n in sizes.values())
    # For different centers an identical outer word is also possible
    # in principle. Include its zero displacement explicitly.
    for budget in range(D):
        bad[budget, 0].add(0)
    for x, y in combinations(doubled, 2):
        d = distance(x, y)
        if d < D:
            k, z = doubled[x]
            l, w = doubled[y]
            assert z ^ w not in bad[D-1-d, k-l]
        total += sizes[x]*sizes[y]
    assert total == comb(2*M, 2) == 2943774648342528
    return total


DUAL = {
   (0, 0): [0, 416179814400, 42319065600, 3384115200, 244800000, 17547264, 1336608, 113152, 9724],
   (0, 1): [4034993356800, 738424512000, 78821683200, 6678144000, 518192640, 40543776, 3465280, 350064, 48620],
   (0, 2): [6964509081600, 1326573158400, 148055040000, 13160448000, 1069286400, 85542912, 6534528],
   (0, 3): [12969621504000, 2614405248000, 312149376000, 30073680000, 2682126720, 232792560, 12252240],
   (0, 4): [24873246720000, 5306292633600, 673650432000, 68434329600, 5881075200],
   (0, 5): [52454913638400, 12103252761600, 1674502502400, 178392614400, 4900896000],
   (0, 6): [116406794649600, 28742418432000, 3952082534400],
   (0, 7): [288502025011200, 73360532044800, 1235025792000],
   (0, 8): [711374856192000],
   (1, 0): [4545197193600, 845301744000, 92159121600, 8038008000, 650632500, 54448212, 5267535, 722007],
   (1, 1): [7116512256000, 1364573952000, 153871488000, 13914432000, 1167304320, 100245600, 9529520, 1069640],
   (1, 2): [11801837376000, 2361213504000, 279916560000, 26865820800, 2420931240, 226666440, 23993970, 3281850],
   (1, 3): [20067009984000, 4193659008000, 521945424000, 52715819520, 4943778840, 445164720, 19909890],
   (1, 4): [36629742240000, 8124705388800, 1084456900800, 118356638400, 11716204500, 689188500],
   (1, 5): [69924914841600, 16504435584000, 2340667929600, 255826771200, 7718911200],
   (1, 6): [145980048614400, 37156633113600, 5454697248000, 220540320000],
   (1, 7): [325429296192000, 84334618368000, 2977294320000],
   (1, 8): [753056976672000, 41682120480000],
   (1, 9): [355687428096000],
   (2, 0): [8883302400000, 1750339584000, 204315955200, 19329408000, 1722739200, 160392960, 16336320],
   (2, 1): [13354564608000, 2718660672000, 329792601600, 32680065600, 3087564480, 312432120, 38798760],
   (2, 2): [20209512960000, 4234374144000, 529296768000, 53892034560, 5145940800, 490089600, 36756720],
   (2, 3): [32720163840000, 7174911744000, 946960035840, 102918816000, 10618608000, 1102701600, 98017920],
   (2, 4): [53892034560000, 12318179328000, 1693749657600, 188194406400, 17643225600],
   (2, 5): [96967167897600, 23659565529600, 3499239744000, 407999592000, 22054032000],
   (2, 6): [179960901120000, 46107629568000, 6669139276800, 141145804800],
   (2, 7): [374742111744000, 100037089152000, 6351561216000],
   (2, 8): [762187345920000, 50812489728000],
   (2, 9): [622452999168000],
   (3, 0): [18810392832000, 3996992563200, 511823188800, 54333115200, 5574769200, 575855280],
   (3, 1): [25875085824000, 5606844364800, 731792880000, 78770764800, 8012964960, 710629920],
   (3, 2): [37247255136000, 8318780870400, 1124154158400, 125904018240, 13400887500, 1295674380],
   (3, 3): [54517567104000, 12526690176000, 1739622044160, 197751153600, 20032412400, 955674720],
   (3, 4): [84687482880000, 20324995891200, 2964061900800, 352864512000, 35286451200],
   (3, 5): [135499972608000, 33874993152000, 5081248972800, 564583219200],
   (3, 6): [235404737568000, 62430553785600, 9593503920000, 524885961600],
   (3, 7): [426613195008000, 113692945766400, 7039647014400],
   (3, 8): [837347486976000, 125972630784000],
   (3, 9): [844757641728000],
   (4, 0): [41787054489600, 9617655398400, 1347300864000, 153977241600, 11762150400],
   (4, 1): [54610595020800, 12844268236800, 1847726899200, 219560140800, 19603584000],
   (4, 2): [71137485619200, 16937496576000, 2446527283200, 282291609600, 17643225600],
   (4, 3): [98237480140800, 24135932620800, 3622742323200, 441080640000, 35286451200],
   (4, 4): [135499972608000, 33874993152000, 5081248972800, 564583219200],
   (4, 5): [203249958912000, 53353114214400, 8468748288000, 988020633600],
   (4, 6): [304874938368000, 81299983564800, 11856247603200],
   (4, 7): [521674894540800, 148203095040000, 17784371404800],
   (4, 8): [853649827430400, 142274971238400],
   (4, 9): [1422749712384000],
   (5, 0): [102159088012800, 25812039052800, 3877700299200, 262442980800],
   (5, 1): [121526537932800, 30875644800000, 4622525107200, 279351072000],
   (5, 2): [148573602777600, 38268156326400, 5814913104000, 374918544000],
   (5, 3): [182872033344000, 47401466112000, 7105809110400, 335221286400],
   (5, 4): [235404737568000, 62430553785600, 9593503920000, 524885961600],
   (5, 5): [304874938368000, 81299983564800, 11856247603200],
   (5, 6): [426824913715200, 118562476032000, 17784371404800],
   (5, 7): [597999488486400, 161541373593600, 12041501472000],
   (5, 8): [972582811200000, 261207955008000],
   (5, 9): [1289366926848000],
   (6, 0): [268382332108800, 70059644928000, 2964061900800],
   (6, 1): [298382231347200, 78918148108800, 4322590272000],
   (6, 2): [326046809088000, 84687482880000, 3175780608000],
   (6, 3): [374742111744000, 100037089152000, 6351561216000],
   (6, 4): [414968666112000, 106706228428800, 2964061900800],
   (6, 5): [503890523136000, 137087862912000, 11115232128000],
   (6, 6): [569099884953600, 142274971238400],
   (6, 7): [770656094208000, 222304642560000, 29640619008000],
   (6, 8): [889218570240000, 177843714048000],
   (6, 9): [1689515283456000],
   (7, 0): [733605320448000, 22230464256000],
   (7, 1): [750895681536000, 39520825344000],
   (7, 2): [753056976672000, 41682120480000],
   (7, 3): [759011565312000, 47636709120000],
   (7, 4): [785476403712000, 74101547520000],
   (7, 5): [773620156108800, 62245299916800],
   (7, 6): [850315257792000, 138940401600000],
   (7, 7): [807706867968000, 96332011776000],
   (7, 8): [1044831820032000, 333456963840000],
   (7, 9): [978140427264000],
   (8, 3): [177843714048000],
   (8, 5): [355687428096000],
   (8, 7): [533531142144000],
   (8, 9): [711374856192000],
}


@cache
def kraw(n, a, j):
    return sum((-1)**i * comb(j, i) * comb(n-j, a-i) for i in range(a+1))


@cache
def contrast(a, b, ell, r):
    return sum((-1)**i * comb(ell, i) * perm(W-r-a, ell-i)
               * perm(N-W-r-b, ell-i) * perm(r, i)**2 for i in range(ell+1))


def kernel(idx, r, j, t):
    a, b, ell = idx
    u, v = W-r, N-W-r
    if a > u or b > v:
        return 0
    return kraw(u, a, j)*kraw(v, b, t)*contrast(a, b, ell, r)


def upper_bound():
    coeff = {(a, b, ell): v for (a, b), row in DUAL.items()
             for ell, v in enumerate(row) if v}
    assert len(coeff) == 309 and (0, 0, 0) not in coeff
    for (a, b, ell), v in coeff.items():
        assert type(v) is int and v > 0
        assert 0 <= a <= W and 0 <= b <= N-W
        assert 0 <= ell <= min(W-a, N-W-b)

    def score(r, j, t):
        return sum(v*kernel(idx, r, j, t) for idx, v in coeff.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    assert len(values) == 323 and diag == 355482549767142604800
    assert max(values) == -2370274099200
    return (1 + diag // (-max(values))) // 2


def main():
    alphabet()
    high, low = checks(A), checks(B)
    packed, lists, histograms = outer_lists(high, low)
    reps, doubled, hist = centers(histograms)
    total = distances(high, low, doubled)
    upper = upper_bound()
    assert M <= upper == 74987646
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W,
                         "size": M, "self_distances": hist,
                         "doubled_pairs_checked": total,
                         "encoding": "ATCG, LE16 masks, byte keys, zlib/base64",
                         "words": {"centers": reps, "low": packed,
                                   "outer": {f"{k},{z}": v for (k,z),v in lists.items()}}},
                        separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(upper)]})
    assert len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
