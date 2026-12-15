"""Exact ordinary GC(19,5,9) certificate. Python 3.12, no input."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, perm

N, D, W = 19, 5, 9
M = 23648768
MUL = ("0000", "0123", "0231", "0312")
# Punctured Edel-Bierbrauer code, systematic on its last 13 columns.
ROWS = (
    "1021121000000000000",
    "3032120100000000000",
    "1322030010000000000",
    "1002130001000000000",
    "2120110000100000000",
    "1012300000010000000",
    "3123130000001000000",
    "3332330000000100000",
    "0323210000000010000",
    "2301230000000001000",
    "2122200000000000100",
    "0023330000000000010",
    "2010130000000000001",
)
LOW = ((1 << (2*N))-1)//3
HIGH = LOW << 1
SHIFT = 2  # Translate the first high bit.


def span(rows):
    values = [0]
    for r in rows:
        values += [x ^ r for x in values]
    return values


def parent():
    assert len(ROWS) == 13
    assert all(len(r) == N and set(r) <= set("0123") for r in ROWS)
    basis = [sum(int(mul[int(a)]) << (2*i) for i, a in enumerate(r))
             for r in ROWS for mul in MUL[1:3]]
    assert all(x >> 12 == 1 << i for i, x in enumerate(basis))
    assert all((x & HIGH).bit_count() % 2 == 0 for x in basis)

    # The syndrome of a vector is its first 12 bits XOR the check
    # bits predicted by its last 26 bits. Columns index single bits.
    cols = [1 << i for i in range(12)] + [x & 4095 for x in basis]
    single = [(i, x) for i in range(N)
              for x in (cols[2*i], cols[2*i+1], cols[2*i] ^ cols[2*i+1])]
    errors = {0} | {x for _, x in single}
    errors.update(x ^ y for i, x in single for j, y in single if i < j)
    # Any nonzero difference of weight <= 4 splits into two distinct
    # errors of weight <= 2 with equal syndrome.
    assert len(errors) == 1 + 3*N + 9*comb(N, 2) == 1597

    # Binary elimination on the GC plane, retaining both bits.
    pivots, free = {}, []
    for x in basis:
        while x & HIGH:
            p = (x & HIGH).bit_length()-1
            if p not in pivots:
                pivots[p] = x
                break
            x ^= pivots[p]
        else:
            free.append(x)
    assert len(pivots) == 18 and len(free) == 8
    for i in sorted(pivots):
        for j in sorted(pivots):
            if j < i and pivots[i] & (1 << j):
                pivots[i] ^= pivots[j]
    fiber = span(free)
    assert len(set(fiber)) == 256 and all(f & HIGH == 0 for f in fiber)
    return cols, pivots, fiber


def encode(pivots, fiber):
    # One block is 256 words with a common GC mask. Check every
    # possible column block, including the packing and alphabet.
    blocks = []
    alphabet = b"ATCG"
    for i in range(N):
        row = []
        for d in range(4):
            raw = [d ^ ((f >> (2*i)) & 3) for f in fiber]
            data = sum(x << (2*k) for k, x in enumerate(raw)).to_bytes(64, "little")
            letters = bytes(alphabet[(data[k//4] >> (2*(k%4))) & 3] for k in range(256))
            assert len(letters) == 256 and set(letters) <= set(b"ACGT")
            assert all(c == alphabet[x] and (c in b"CG") == bool(d >> 1)
                       for x, c in zip(raw, letters, strict=True))
            row.append(data)
        blocks.append(row)

    # Pivots in increasing order give strictly increasing parent masks.
    bases = []
    last = -1
    for x in span(pivots[i] for i in sorted(pivots)):
        g = x & HIGH
        assert last < g
        last = g
        y = x ^ SHIFT
        if (y & HIGH).bit_count() == W:
            bases.append(y)
    # Distinct masks separate blocks. Within a block XOR by the base
    # is bijective on the 256 distinct kernel elements.
    assert len(bases) == comb(N, W) and len(bases)*len(fiber) == M
    assert len(blocks) == N == 19 and W == 9
    result = []
    for i, row in enumerate(blocks):
        col = bytearray()
        for y in bases:
            col.extend(row[(y >> (2*i)) & 3])
        assert 4*len(col) == M
        data = base64.b64encode(zlib.compress(col, 9)).decode("ascii")
        assert zlib.decompress(base64.b64decode(data, validate=True)) == col
        result.append(data)
    assert len(result) == 19
    return result


def pair_counts(cols):
    # Character sum over the 12 syndrome bits. For a fixed character,
    # each coordinate contributes 1-X or 1+X +/- 2XY. X counts symbol
    # changes, Y class changes. Average to retain syndrome zero only.
    types = Counter()
    for z in range(4096):
        c = b = 0
        for i in range(N):
            if (cols[2*i] & z).bit_count() & 1:
                c += 1
            elif (cols[2*i+1] & z).bit_count() & 1:
                b += 1
        types[b, c] += 1
    hist = [0]*(N+1)
    total = 0
    for r in range(N+1):
        lifts = 0 if r % 2 else 256*comb(r, r//2)*comb(N-r, W-r//2)
        for h in range(r, N+1):
            s = sum(n*(1 << r)*kraw(N-c, r, b)*kraw(N-r, h-r, c)
                    for (b, c), n in types.items() if r <= N-c)
            count, rem = divmod(s, 4096)
            assert rem == 0 and count >= 0
            assert not count or (r % 2 == 0 and (h == 0 or h >= D))
            total += count
            hist[h] += lifts*count
    assert total == 1 << 26 and hist[0] == M and sum(hist) == M*M
    hist[0] = 0
    assert not any(hist[:D]) and hist[D] and all(x % 2 == 0 for x in hist)
    pairs = [x//2 for x in hist]
    assert sum(pairs) == comb(M, 2)
    return pairs


def maximality(cols):
    # Every potential insertion has even high parity after undoing
    # SHIFT. Try errors preserving classes, then swaps of two classes.
    lows = cols[::2]
    def sums(limit):
        return {sum_xor(t) for w in range(limit+1) for t in combinations(lows, w)}

    def sum_xor(t):
        x = 0
        for v in t:
            x ^= v
        return x

    fixed = sums(4)
    even = {s for s in range(4096) if (s & HIGH).bit_count() % 2 == 0}
    assert fixed <= even and len(fixed) == 1792
    missing = {s: list(range(N)) for s in even-fixed}
    small = sums(2)
    for i, j in combinations(range(N), 2):
        # Low bits on the two flipped positions cost no extra distance.
        variants = (0, lows[i], lows[j], lows[i] ^ lows[j])
        for v in {x ^ y for x in small for y in variants}:
            comp = missing.get(v ^ cols[2*i+1] ^ cols[2*j+1])
            if comp is not None and comp[i] != comp[j]:
                a, b = comp[i], comp[j]
                for k in range(N):
                    if comp[k] == a:
                        comp[k] = b
    for comp in missing.values():
        # An uncorrectable mask would be constant on each component.
        sizes = 1
        for n in Counter(comp).values():
            sizes |= sizes << n
        assert sizes & (1 << W) == 0
    return len(even)


# Check part of the systematic generator [I | CHECK] before puncturing.
CHECK = ("2023111", "2012220", "1113010", "3002231", "2210322",
         "2011301", "1322120", "2312131", "0111120", "3203220",
         "2213100", "0022321", "2030313")


def rank(equations):
    pivots = {}
    for x in equations:
        while x:
            i = x.bit_length()
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return len(pivots)


def family_max():
    # Verify the provenance of the 19-column example.
    scale = "1232311231313321212"
    assert len(CHECK) == 13 and all(len(r) == 7 for r in CHECK)
    for i, r in enumerate(CHECK):
        factor = (0, 1, 3, 2)[int(scale[i])]
        check = "".join(MUL[factor][int(MUL[int(s)][int(x)])]
                        for s, x in zip(scale[13:], r[:-1], strict=True))
        assert ROWS[i][:6] == check
    # Each pair of columns maps a syndrome character to its two
    # local coefficients. A deleted position must have both zero.
    cols = [sum(int(mul[int(x)]) << (2*j) for j, x in enumerate(r))
            for r in CHECK for mul in MUL[1:3]] + [1 << i for i in range(14)]
    local = list(zip(cols[::2], cols[1::2], strict=True))
    seen = [0]*20
    worst = 0
    for z in range(1, 1 << 14):
        eq, zeros = [], []
        for i, (l, h) in enumerate(local):
            a, b = (z & l).bit_count() & 1, (z & h).bit_count() & 1
            if a or b:
                # Any compatible character is locally zero or (a,b).
                eq.append((a*h) ^ (b*l))
            else:
                zeros.append(i)
        for i in zeros:
            seen[i] += 1
            dim = 14 - rank(eq + list(local[i]))
            assert dim >= 1
            cost = ((1 << dim)-1)*abs(kraw(N, W, len(eq)))
            if len(eq) == N:
                assert dim == 1
            else:
                worst = max(worst, cost)
    assert seen == [4095]*20 and worst < comb(N, W)
    assert M == (1 << (26-N))*2*comb(N, W)
    return dict(maximum=M, punctures=len(seen), partial_support_cap=worst)


# Normalized PSD and occupancy weights from #619.
DUAL = {
    (0, 0): [0, 0, 84, 132, 0, 0, 0, 1440, 1201],
    (0, 1): [96168282554845, 1332070623028238, 8570400342088330, 33953346314011404, 92548134224992784, 183542301588107072, 272302506113720896, 302699608151248896, 238160823007415424, 90150705294376640],
    (0, 2): [531421968339108, 6529121145932633, 36903738399836640, 127011007890710208, 296844411658819712, 497083837952182336, 611337365780601088, 547947850935314624, 317186948041271552],
    (0, 3): [1968884201633155, 21722690075768748, 109401005690688000, 332814399264029056, 681930519988567552, 992254523788066176, 1046341662208549120, 772652683464209408],
    (0, 4): [3089455974270634, 27936116232284796, 113116110705756112, 274355028621327104, 455473719928333312, 564481178292758976, 536132418782005312],
    (0, 5): [3993698205673411, 26064846058250888, 64621845271533032, 67638738758082472, 14829949406059542],
    (0, 6): [3191740015769206, 10639133385916966, 0, 0, 193632227623766880],
    (0, 7): [6876972353918890, 40216723111217792, 141399509656517552, 441393998212137856],
    (0, 8): [11694158533870802, 41509618704613384],
    (0, 9): [31782093409118380, 175824622007055808],
    (1, 0): [193189524195581, 2352398396911774, 13114812190414972, 44325537865405968, 101406539749073728, 166151376385254848, 201212081446196416, 182446217716678880, 120096199631229312],
    (1, 1): [3464419293796938, 39522719485420264, 205270573748953824, 641523388066698496, 1343290816202215680, 1985276059589560320, 2122930253249457664, 1642432167233854976, 837972026463196544],
    (1, 2): [22218290920099180, 228816987444582240, 1059243954027201024, 2904193526105187328, 5228512726629532672, 6471945535469838336, 5596832734480285696, 3318155224585799168, 1016303567548289152],
    (1, 3): [77206241899779536, 695454316091964544, 2755088844514413568, 6286274278037904384, 9083453925892350976, 8602668140522162176, 5333626687487264768, 2041696056428893184],
    (1, 4): [186146867781988512, 1433782180630758400, 4676326947836455936, 8280977586173819904, 8376549502561689600, 4429279590854691840, 590726896735533824],
    (1, 5): [301369504723478464, 1879080631137332224, 4596316020602609152, 5287966010694526976, 2461117380046236672],
    (1, 6): [362593974172606784, 1706689489656496640, 2614725272678110208, 973665028854974848],
    (1, 7): [319344335375863232, 998159024780426368, 570303214465369472, 343762547446639360],
    (1, 8): [204770744223189408, 372914804471265920, 448071496581324736],
    (1, 9): [118183757559409904, 119468356304253632],
    (2, 0): [1548583513674094, 16741511442597710, 81359467132627392, 234160112046293696, 442725733262906944, 576957255124651008, 529591848325424704, 343378805582872128],
    (2, 1): [25938099460071156, 263528774526431392, 1198461273024097536, 3208471330100973568, 5588373248950363136, 6594521733851691008, 5308842080565638144, 2838711003904337920],
    (2, 2): [143136273397514176, 1282248392692997376, 5041727751418477568, 11383596063523254272, 16201406359100583936, 14996718316905943040, 8966722672852976640, 3250653460614172672],
    (2, 3): [492053950834332736, 3833167160464065024, 12720120142004148224, 23177460944817553408, 24733574441379794944, 14887259577422544896, 3952139148485884416],
    (2, 4): [1053638345631099648, 6804228489490471936, 17682512280222130176, 22944474095852568576, 14612450552398262272, 3511057078685008384],
    (2, 5): [1644189410063640320, 8414027537519811584, 15400329895865171968, 10321448665847924736, 0, 392171512103177152],
    (2, 6): [1825311188516745728, 6768479484232450048, 6653440435323749376, 0, 4949293733325288448],
    (2, 7): [1394906568500519424, 2977225224278092288, 0, 4163351533345810432],
    (2, 8): [936521111052114816, 1053606450777014144, 317300883618753280],
    (2, 9): [335900738820661568, 124190343205629392],
    (2, 10): [116287529684827728],
    (3, 0): [6697956389009588, 64747432533702896, 276597959552193056, 684862535106625792, 1084692591612050176, 1148420780327890560, 831652245091637504],
    (3, 1): [93647289331175056, 829085562161587712, 3204225854148374016, 7044956275455486976, 9594181434404882432, 8191990733269030912, 4139788380174170112],
    (3, 2): [497092757834567680, 3839568772971037184, 12568925816386312192, 22360042606482972672, 22724673170871590912, 11999003709817724928, 1427857936282665728],
    (3, 3): [1476336713936947968, 9563290603795955712, 24977590221335592960, 32702665706460405760, 21212447447236730880, 5334621998664700928],
    (3, 4): [3011217383976741888, 15796252246398726144, 30415450257207545856, 23555349155331715072, 3628603664127618560, 0, 2296330096418538240],
    (3, 5): [4179492101314835456, 16342734499546245120, 18286500058745589760, 573133535637948032, 0, 14789879738226089984],
    (3, 6): [4253046124320245248, 11243309737350039552, 3958606341805849600, 0, 24885767457858449408],
    (3, 7): [3509426922093899776, 5948604275710104576, 0, 10702495684780019712],
    (3, 8): [1921316888777262592, 1013158202618685952],
    (3, 9): [1251120827190199296, 244787733657942816],
    (3, 10): [3566179899039563],
    (4, 0): [16586971396038660, 135902860047502512, 472930981708302720, 903786221598853248, 1039417076299553280, 797283205702809088],
    (4, 1): [230910354394460960, 1743275153114409728, 5486198498035490816, 9028613067256484864, 7530671964576027648, 1306555180968376064],
    (4, 2): [1034831556080185600, 6541004617672174592, 16364666197415327744, 19620950072747696128, 9975192814301468672],
    (4, 3): [2938995603103263232, 15247553930138853376, 28703329632961568768, 20867428047519965184, 1721891080806208512],
    (4, 4): [5182682687687874560, 20154877118786396160, 22170364830665043968, 0, 0, 19003169854855536640],
    (4, 5): [6769701827965180928, 18913160973818507264, 9351570125699737600, 0, 31476661564510928896, 28684772544357326848],
    (4, 6): [7005200453766507520, 13433019172850057216, 0, 5773817346826515456, 30253709116221317120],
    (4, 7): [5161173646264470528, 5981936011364841472, 0, 15720120394453198848],
    (4, 8): [4711078806684964864, 5839206437068992512],
    (4, 9): [2081018119171685632],
    (4, 10): [1154233908042235904],
    (5, 0): [30662359438163720, 207053058720123424, 558732386239632256, 770493141046873984, 702306623095991680],
    (5, 1): [364175117406347200, 2183374304134913280, 4926850181020352512, 4514340588061205504, 5085965302369537],
    (5, 2): [1569237861645172992, 7722352534775279616, 13080688228776755200, 7154927005936065536],
    (5, 3): [3744260463173689344, 13748002137767761920, 13171576492562259968, 0, 12195161618639095808],
    (5, 4): [6252997564235824128, 16200463589237196800, 4830407818062316544, 0, 39227225520458620928],
    (5, 5): [7991688976508882944, 14668692519380393984, 0, 13146854336355880960, 45010033867696570368],
    (5, 6): [7802101446387918848, 10104085440764176384, 0, 17396501819293071360, 19698485813670899712],
    (5, 7): [8144215652081226752, 10858954202775705600],
    (5, 8): [6128849115868408832, 7506905768022319104],
    (5, 9): [4053184492408881152, 1883266031466457600],
    (5, 10): [2196424284176045824],
    (6, 0): [30673769033141360, 128902568601994240, 119955023211801968],
    (6, 1): [427597114140897088, 1878650917405776896, 2383438299932341248],
    (6, 2): [1453214640988310528, 4397183564229824000, 1826805825580791808],
    (6, 3): [3352315437801825792, 7076988770006452224, 0, 11176208772956919808],
    (6, 4): [5331798102032500736, 7576110941781029888, 0, 30874852622835867648],
    (6, 5): [6434574348157174784, 6001504146072944640, 0, 28336718605137633280],
    (6, 6): [8803506107059656704, 10923582852316315648, 0, 2443275871289477632],
    (6, 7): [8305790989768688640, 11262892546994001920, 2957101557224221184],
    (6, 8): [8144594290346915840, 9841495203663986688],
    (6, 9): [5483554317457425408, 7559900599991588864],
    (6, 10): [2589964541019448832],
    (7, 0): [21041943222776304, 34217488152810252, 39754586025628408],
    (7, 1): [282393988080116064, 592088308687326080],
    (7, 2): [903854042085544704, 900677617649978112],
    (7, 3): [1891856951690453504, 1224955191265805824, 5627074871832367104],
    (7, 4): [2810099952140335104, 0, 5356425355011938304],
    (7, 5): [5004450308411621376, 3009540843598548480],
    (7, 6): [6648944734014901248, 6963499516413511680],
    (7, 7): [8373489337378198528, 9845495455370631168],
    (7, 8): [7136224601051036672, 9925042156450621440, 3467502193070610432],
    (7, 9): [4954894808882915328, 6054844466995148800],
    (7, 10): [2149446840393734656],
    (8, 0): [0, 1927637234336780],
    (8, 1): [119161804317631232, 143173493413309184],
    (8, 2): [270444950268688000, 341236108655654144],
    (8, 3): [541205846777185856, 497391113021781056],
    (8, 4): [1363337069364736768],
    (8, 5): [2477418057739539968],
    (8, 6): [4250968647804316160],
    (8, 7): [5567167578577225728, 6598215553606181888],
    (8, 8): [4964151166994600960, 5760052288331728896],
    (8, 9): [2750256351299828736, 2164067309488460032],
    (8, 10): [924417700367347712],
    (9, 1): [171819605394353568],
    (9, 2): [111448045575821984],
    (9, 3): [578668599948481920],
    (9, 4): [743754615247687936],
    (9, 6): [2072307046891579904],
    (9, 7): [2617891373514418176],
    (9, 8): [1831250672541093120],
    (9, 9): [1027164018210980992],
    (9, 10): [133031250852720736],
}
CELLS = {(1, 7, 0, 3): 324730961854231232, (1, 8, 0, 1): 24068291917973057536, (2, 8, 0, 0): 28758400248251580416, (5, 1, 0, 9): 7294898972814721024, (5, 2, 3, 0): 5307623044917196800, (6, 3, 1, 0): 2167777708671823104, (8, 0, 0, 0): 4133185749626235392}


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
    # Every larger ordinary code contains this many words.
    m = 81993441
    raw = {(a, b, ell): v for (a, b), row in DUAL.items()
           for ell, v in enumerate(row) if v}
    raw.update(CELLS)
    coeff = {}
    for idx, v in raw.items():
        a, b, *tail = idx
        assert 0 <= a <= W and 0 <= b <= N-W and v > 0
        if len(tail) == 1:
            assert 0 <= tail[0] <= min(W-a, N-W-b)
        else:
            c, d = tail
            assert 0 <= c <= W-a and 0 <= d <= N-W-b
        diag = kernel(idx, 0, 0, 0)
        assert diag > 0
        coeff[idx], rem = divmod(v*1316818944000, diag)
        assert rem == 0

    def score(r, j, t):
        return sum(c*kernel(idx, r, j, t) for idx, c in coeff.items())

    # r changes of class each way, j GC mismatches and t AT mismatches.
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    cap = m*score(0, 0, 0) + m*(m-1)*max(values)
    floor = sum(coeff[idx]*collisions(idx, m) for idx in CELLS)
    assert score(0, 0, 0) == 2633637888000001104771589447680000
    assert max(values) == 2597382350954496000
    assert len(values) == 418 and len(coeff) == 384 and len(CELLS) == 7
    assert floor - cap == 2311126712970074359311031492608000
    assert floor > cap
    return dict(excluded=m, types=len(values), diagonal=score(0, 0, 0),
                max_off=max(values), floor=floor, cap=cap, gap=floor-cap)


if __name__ == "__main__":
    cols, pivots, fiber = parent()
    words = encode(pivots, fiber)
    pairs = pair_counts(cols)
    covered = maximality(cols)
    family = family_max()
    upper = upper_bound()
    assert M > max(22404096, 2*1477796, 2*738772, 2*9698816)
    record = json.dumps(dict(table="GC", n=N, d=D, w=W, size=M,
                             encoding="columns, 2-bit ATCG low first, zlib, base64",
                             words=words, pairs=pairs, covered_syndromes=covered,
                             family=family, upper=upper), separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(upper["excluded"]-1)]})
    assert len(record.encode()) + len(claim.encode()) + 2 < 950000
    print(record)
    print(claim)
