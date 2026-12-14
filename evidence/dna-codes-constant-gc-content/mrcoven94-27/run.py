"""Exact integer verification for the reverse-complement cell (19,7,9)."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import sys
import zlib
from array import array
from functools import cache
from math import comb, perm

N, D, W = 19, 7, 9
M = 150325
SIZE = 1 << 20
LOW = ((1 << (2*N))-1)//3
COMP = bytes.maketrans(b"ATCG", b"TAGC")
TIMES = ("0000", "0123", "0231", "0312")
SCALE = "1111233231123223111"
ROWS = (
    "1000000000130332202",
    "0100000000203120123",
    "0010000000300133113",
    "0001000000310232210",
    "0000100000031023221",
    "0000010000133230120",
    "0000001000013323012",
    "0000000100211221002",
    "0000000010231031203",
    "0000000001303322021",
)

# Compressed indicator of the chosen digit-zero messages, low bit first.
PICKS = (
    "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"
    "5sE25A=="
)


def pack(digits):
    return sum(x << (2*j) for j, x in enumerate(digits))


def span(rows):
    out = [0]
    for x in rows:
        out += [y ^ x for y in out]
    return out


def lookup(rows):
    lo, hi = span(rows[:10]), span(rows[10:])
    assert len(lo) == len(hi) == 1024
    return lambda i: lo[i & 1023] ^ hi[i >> 10]


def parent():
    # The message is the first ten unscaled field elements.
    assert len(SCALE) == N and set(SCALE) <= set("123")
    basis = []
    for j, row in enumerate(ROWS):
        assert len(row) == N and row[:10] == "0"*j + "1" + "0"*(9-j)
        for k in (1, 2):
            basis.append(pack(int(TIMES[int(s)][int(TIMES[k][int(x)])])
                              for x, s in zip(row, SCALE, strict=True)))
    word = lookup(basis)
    # Reverse positions modulo 19 and square the digits.
    images = []
    for x in basis:
        y = pack((0, 1, 3, 2)[(x >> (2*(-j % N))) & 3] for j in range(N))
        i = pack(int(TIMES[int(TIMES[int(s)][int(s)])][(y >> (2*j)) & 3])
                 for j, s in enumerate(SCALE[:10]))
        assert word(i) == y
        images.append(i)
    reflect = lookup(images)
    weights = bytearray(SIZE)
    danger = []
    for i in range(1, SIZE):
        x = word(i)
        w = ((x | (x >> 1)) & LOW).bit_count()
        assert D <= w <= N and x >> (2*N) == 0
        weights[i] = w
        if w == D and x & 3 == 1:
            danger.append(i)
    assert len(danger) == 42
    return word, reflect, weights, danger


def choose(word, reflect, danger):
    raw = zlib.decompress(base64.b64decode(PICKS, validate=True))
    assert len(raw) == SIZE//8
    chosen = bytearray(SIZE)
    forbidden = bytearray(SIZE)
    for i in range(SIZE):
        if (raw[i >> 3] >> (i & 7)) & 1:
            assert i & 3 == 0
            chosen[i] = 1
            for e in danger:
                forbidden[i ^ e] = 1
    assert sum(chosen) == M - 97240 - 43758
    for i in range(1, SIZE, 4):
        x = word(i)
        if (x & (LOW << 1)).bit_count() != 8:
            continue
        j = reflect(i)
        assert j & 3 == 1 and j != i
        if i < j:
            k = j if forbidden[i] else i
            assert not forbidden[k]
            chosen[k] = 1
    for i in range(2, SIZE, 4):
        if (word(i) & (LOW << 1)).bit_count() == 10:
            chosen[i] = 1
    assert sum(chosen) == M
    return chosen


def letters(x, mate):
    # Physical columns are indexed by -9 through 9.
    center = b"GGAT" if mate else b"CCAT"
    return (bytes(b"ATCG"[(x >> k) & 3] for k in range(20, 38, 2))
            + bytes([center[x & 3]])
            + bytes(b"TACG"[(x >> k) & 3] for k in range(2, 20, 2)))


def verify_words(chosen, word, reflect, danger):
    seen = bytearray(SIZE)
    same_c = bytearray(SIZE//2)
    columns = [bytearray() for _ in range(N)]
    hist = [0]*(N+1)
    counts = [0]*4
    for i, take in enumerate(chosen):
        if not take:
            continue
        j = reflect(i)
        assert reflect(j) == i and i != j and not seen[i] and not seen[j]
        seen[i] = seen[j] = 1
        x, y = word(i), word(j)
        a, b = letters(x, False), letters(y, True)
        assert b == a[::-1].translate(COMP)
        for s in (a, b):
            assert len(s) == N and not s.strip(b"ACGT")
            assert s.count(b"C") + s.count(b"G") == W
        d = sum(u != v for u, v in zip(a, b, strict=True))
        assert d >= D
        hist[d] += 1
        counts[x & 3] += 1
        if a[9] == 67:  # C
            assert i & 3 < 2
            same_c[2*(i >> 2) + (i & 1)] = 1
        for col, v in zip(columns, a, strict=True):
            col.append(v)
    assert sum(seen) == 2*M and sum(hist) == M
    assert counts == [M-97240-43758, 43758, 97240, 0]
    # Every distinct pair starts at distance >= 7. Only a 0/1 pair
    # receiving the same center letter can lose one. Check both halves.
    for i in range(0, SIZE, 4):
        if seen[i]:
            for e in danger:
                j = i ^ e
                assert not seen[j] or chosen[i] != chosen[j]
    encoded = []
    for col in columns:
        assert len(col) == M
        s = base64.b64encode(zlib.compress(col, 4)).decode("ascii")
        assert zlib.decompress(base64.b64decode(s, validate=True)) == col
        encoded.append(s)
    return encoded, hist, seen, same_c


def walsh(data, width, fmt):
    # Each big integer holds 1024 independent, biased lanes.
    # Intermediate magnitudes <= 2^20 on pass one and 2^60 on pass two.
    size = 1024
    bits = 8*width
    offset = 1 << (bits-3)
    bias = offset * divmod((1 << (bits*size))-1, (1 << bits)-1)[0]
    assert array(fmt).itemsize == width
    rows = [int.from_bytes(array(fmt, (x+offset for x in data[i:i+size])), sys.byteorder)
            for i in range(0, len(data), size)]
    step = 1
    while step < size:
        shift = step*bits
        mask = divmod((1 << (size*bits))-1, (1 << shift)+1)[0]
        base = bias & mask
        for i, row in enumerate(rows):
            x, y = row & mask, (row >> shift) & mask
            rows[i] = (x+y-base) | ((x+base-y) << shift)
        step *= 2
    step = 1
    while step < len(rows):
        for start in range(0, len(rows), 2*step):
            for i in range(start, start+step):
                x, y = rows[i], rows[i+step]
                rows[i], rows[i+step] = x+y-bias, x+bias-y
        step *= 2
    for i, row in enumerate(rows):
        lane = memoryview(row.to_bytes(width*size, sys.byteorder)).cast(fmt)
        data[i*size:(i+1)*size] = [x-offset for x in lane]


def autocorrelation(a):
    assert all(-1 <= x <= 1 for x in a)
    walsh(a, 4, "I")
    for i, x in enumerate(a):
        assert abs(x) <= len(a)
        a[i] = x*x
    walsh(a, 8, "Q")
    for i, x in enumerate(a):
        a[i], r = divmod(x, len(a))
        assert r == 0
    return a


def distance_counts(seen, same_c, weights):
    counts = [0]*(N+1)
    for i, n in enumerate(autocorrelation(list(seen))):
        assert n >= 0
        counts[weights[i]] += n
    assert sum(counts) == (2*M)**2
    # Project away the second message bit for center digits 0 and 1.
    # Count all such pairs and, separately, C/C pairs. The reflected
    # G/G pairs have the same joint center-XOR and weight histogram.
    fixed = bytearray(SIZE//2)
    for k in range(len(fixed)):
        fixed[k] = seen[4*(k >> 1) + (k & 1)]
    assert sum(fixed) == 2*sum(same_c)

    def by_distance(flags):
        bins = [[0]*(N+1) for _ in range(2)]
        for k, n in enumerate(autocorrelation(list(flags))):
            d = weights[4*(k >> 1) + (k & 1)]
            assert n >= 0
            bins[k & 1][d] += n
        assert sum(map(sum, bins)) == sum(flags)**2
        return bins

    all_fixed = by_distance(fixed)
    cc = by_distance(same_c)
    for d in range(N+1):
        # Same digit but different letters, or different digits
        # assigned the same letter, respectively.
        gain = all_fixed[0][d] - 2*cc[0][d]
        loss = 2*cc[1][d]
        assert gain >= 0 and 0 <= loss <= all_fixed[1][d]
        if gain:
            assert D <= d < N
            counts[d] -= gain
            counts[d+1] += gain
        if loss:
            assert D < d <= N
            counts[d] -= loss
            counts[d-1] += loss
    assert counts[0] == 2*M and counts[1:D] == [0]*(D-1)
    assert counts[D] > 0 and all(x >= 0 and x % 2 == 0 for x in counts)
    assert sum(counts) == (2*M)**2
    assert counts == [
        300650, 0, 0, 0, 0, 0, 0, 35521888, 251337584, 724472320,
        1591552704, 4663063414, 9478053180, 13735125868, 18143783316,
        18341418642, 13360095528, 7268400644, 2402083696, 395213066
    ]
    return counts


COEFF = {
   (0, 0, 2): 1918322220873841431864172429180928,
   (0, 0, 3): 193105655466380470679555847225344,
   (0, 0, 4): 12630123127864245157520612524032,
   (0, 0, 5): 691240751639244297103839592448,
   (0, 0, 6): 35541623204620689487461089280,
   (0, 0, 7): 1842338519496645241567444992,
   (0, 0, 8): 95136719196396982521298944,
   (0, 1, 1): 35308119824814473133693487638642688,
   (0, 1, 2): 4883096288730908482385706708107264,
   (0, 1, 3): 388491652700465904240081506402304,
   (0, 1, 4): 24242447392170125321512907964416,
   (0, 1, 5): 1380354851794010138719192875008,
   (0, 1, 6): 81057954962799188097311440896,
   (0, 1, 7): 5745374792442199820487098368,
   (0, 1, 8): 648096564995008820859109376,
   (0, 1, 9): 171528518479977256578973696,
   (0, 2, 0): 127989870392901306986320269349486592,
   (0, 2, 1): 52712535710889850702666531243819008,
   (0, 2, 2): 6202164352685525201408851458392064,
   (0, 2, 3): 459686235725429148723480874713088,
   (0, 2, 4): 26913206743490619395165281845248,
   (0, 2, 5): 1389392170491082922636374704128,
   (0, 2, 6): 66808427413385331996010479616,
   (0, 2, 7): 2877156510271917998024425472,
   (0, 3, 0): 339845087265782624955682897619058688,
   (0, 3, 1): 85265935118473006001494682710835200,
   (0, 3, 2): 9006222014457819245472969843015680,
   (0, 3, 3): 638309256026965401666719666143232,
   (0, 3, 4): 36090163205909570856521283141632,
   (0, 3, 5): 1751749923541449984027232567296,
   (0, 3, 6): 72819571560334033071120580608,
   (0, 3, 7): 3542760367620871901813932032,
   (0, 4, 0): 342161150163159020539848552492302336,
   (0, 4, 1): 85687053795630908812813239222009856,
   (0, 4, 2): 8725994194141104227211605308342272,
   (0, 4, 3): 558442992554249560177528300109824,
   (0, 4, 4): 23362104027343755455434317627392,
   (0, 4, 5): 187059370003843312944637018112,
   (0, 5, 0): 439280621792458787240107428997496832,
   (0, 5, 1): 104529849465181660416856954146652160,
   (0, 5, 2): 10100415417576576326439359202983936,
   (0, 5, 3): 549013689197081127563012780064768,
   (0, 5, 4): 7656161730274452874054084853760,
   (0, 6, 0): 76570465452254111061600187749236736,
   (0, 6, 1): 47013376674533010589515464598093824,
   (0, 6, 2): 3821231019103183250087223542939648,
   (0, 6, 4): 67848220999429012819769229836288,
   (0, 7, 1): 41860192200470717262377218522218496,
   (0, 7, 2): 4198166875042711814880547364143104,
   (0, 8, 0): 1300995684431795020037833576138407936,
   (0, 8, 1): 725263186082434289141606535172980736,
   (0, 8, 2): 171028733732070729914014274387181568,
   (0, 9, 0): 13688444687895289006450241465831391232,
   (0, 9, 1): 1984976736438734705889660673537867776,
   (1, 0, 0): 268174084276369161339343307181916160,
   (1, 0, 1): 66983207277925224321102928731439104,
   (1, 0, 2): 6929159876280115177743317605548032,
   (1, 0, 3): 484805391825197833825355904843776,
   (1, 0, 4): 27914632088278188307949836828672,
   (1, 0, 5): 1497631690362943579725209010176,
   (1, 0, 6): 84728800589596835330685665280,
   (1, 0, 7): 6250475601561005584302473216,
   (1, 0, 8): 978868097147073517167050752,
   (1, 1, 0): 563749315146900340121726865649958912,
   (1, 1, 1): 103541818480161491525481631550799872,
   (1, 1, 2): 9536114581056020830120767108677632,
   (1, 1, 3): 627977953997585078740502859218944,
   (1, 1, 4): 34618165454669374113561903628288,
   (1, 1, 5): 1760377740807305491637990326272,
   (1, 1, 6): 89180140660004103776133709824,
   (1, 1, 7): 4957686720681215864334188544,
   (1, 1, 8): 404768948824819444574322688,
   (1, 2, 0): 791695489715858795899229028327882752,
   (1, 2, 1): 129763825352192033256452517311545344,
   (1, 2, 2): 11214137159126701312009773592346624,
   (1, 2, 3): 704308629955575676753812769472512,
   (1, 2, 4): 36894734381886378077825825505280,
   (1, 2, 5): 1735019405206958913755107295232,
   (1, 2, 6): 76734881952476003382293692416,
   (1, 2, 7): 4030206081560364599578984448,
   (1, 2, 8): 887726768904691411457146880,
   (1, 3, 0): 989423239747809756271563111349092352,
   (1, 3, 1): 150180003858756023804864300765413376,
   (1, 3, 2): 12180596019603001794788151514890240,
   (1, 3, 3): 707732129137009998274054800277504,
   (1, 3, 4): 32134654089805919771221412544512,
   (1, 3, 5): 1027293294251202042190329020416,
   (1, 3, 7): 2231202926609526781074472960,
   (1, 4, 0): 1037852074673021237871504821143470080,
   (1, 4, 1): 148296415544244097590553197846462464,
   (1, 4, 2): 11191344635260998681226830755659776,
   (1, 4, 3): 574147770286455387215765004353536,
   (1, 4, 4): 18750033642778357508692756135936,
   (1, 4, 6): 127955719918502081379627433984,
   (1, 5, 0): 1019894964752261123851449394406621184,
   (1, 5, 1): 133095483488498723114500593150853120,
   (1, 5, 2): 8669770922896375893909317223448576,
   (1, 5, 3): 313415466777499356808619774443520,
   (1, 5, 5): 2230594881899390633647242477568,
   (1, 6, 0): 614209763462601840672422145007026176,
   (1, 6, 1): 60795089846130491162511870617714688,
   (1, 6, 2): 2661031618870571539497254675021824,
   (1, 6, 3): 132743594823145456130412662226944,
   (1, 7, 0): 434197030313329621839209961745285120,
   (1, 7, 1): 53365143134499703240548402000297984,
   (1, 7, 2): 11850873490027301728860923209187328,
   (1, 8, 1): 234440361568578636778588412047261696,
   (1, 9, 0): 7726022865812936041051255178241507328,
   (1, 10, 0): 76912333815955916331158254093883932672,
   (2, 0, 0): 697017231825050875630727990253453312,
   (2, 0, 1): 121794753093687537211622346050240512,
   (2, 0, 2): 10760006257832244733664401633050624,
   (2, 0, 3): 674847129931948108236067593781248,
   (2, 0, 4): 34644402751214511861004054298624,
   (2, 0, 5): 1566228635843360671021123239936,
   (2, 0, 6): 67936334722810564799862145024,
   (2, 0, 7): 6833065292885662325163425792,
   (2, 1, 0): 1022449309237694468312909877287583744,
   (2, 1, 1): 159126193671032977238847310071332864,
   (2, 1, 2): 13246775829326653570436821514452992,
   (2, 1, 3): 805350928888073933034713839042560,
   (2, 1, 4): 40733500193953720364749490749440,
   (2, 1, 5): 1827672741155892347186997886976,
   (2, 1, 6): 78221172796357249741539508224,
   (2, 1, 7): 7820378348078437835330289664,
   (2, 2, 0): 1137019781342117745364761528682676224,
   (2, 2, 1): 161781218017184087797170280874377216,
   (2, 2, 2): 12376683296073643063546888509718528,
   (2, 2, 3): 675618707383721116421836135989248,
   (2, 2, 4): 28211280722064505070896692592640,
   (2, 2, 5): 763192149611105523758843035648,
   (2, 2, 7): 12075171947840448851427196928,
   (2, 3, 0): 1245065038796733533048598820907122688,
   (2, 3, 1): 164487550905684779144920797074685952,
   (2, 3, 2): 11616777999291137070756510679695360,
   (2, 3, 3): 563783576202231858914997437464576,
   (2, 3, 4): 17867649291284482210087762395136,
   (2, 3, 7): 55970059546628171612211380224,
   (2, 4, 0): 1117336414140336085451855418772946944,
   (2, 4, 1): 130363374563454650243283575231217664,
   (2, 4, 2): 7633596662603975324706577250779136,
   (2, 4, 3): 251203628893653540749287966638080,
   (2, 4, 6): 622762982000510977890381201408,
   (2, 5, 0): 913005017163894203945460104364556288,
   (2, 5, 1): 84787522382570214897850261667053568,
   (2, 5, 2): 3081079456463920123337932353306624,
   (2, 5, 5): 1788106957306408275913128017920,
   (2, 6, 0): 487434762661367202498590667333173248,
   (2, 6, 1): 15741678284414131753093468574973952,
   (2, 6, 3): 453922961629954642058088550498304,
   (2, 7, 0): 186291502677982358286521028482957312,
   (2, 7, 2): 12130851363453259504038411149246464,
   (2, 8, 0): 1259745445403866097895743245917356032,
   (2, 8, 1): 426405272387417602011364606294884352,
   (2, 9, 0): 4188203654642155720699861193822568448,
   (2, 10, 0): 69087894911750256744647356532444364800,
   (3, 0, 0): 1274874047244680964595670009748914176,
   (3, 0, 1): 201868971261858124523149190131351552,
   (3, 0, 2): 16861742357692970310936419794681856,
   (3, 0, 3): 1009340002653880483593466595508224,
   (3, 0, 4): 48273957315556446118206846795776,
   (3, 0, 5): 1883473017046112236528606380032,
   (3, 0, 6): 137778507745028830889330606080,
   (3, 1, 0): 1374898634361810793998805283251421184,
   (3, 1, 1): 198558567150832580363161473153761280,
   (3, 1, 2): 15301498465290013870349878019751936,
   (3, 1, 3): 828872149106625656514038680518656,
   (3, 1, 4): 32463229998807518373865785917440,
   (3, 1, 5): 520089692135222279541513781248,
   (3, 2, 0): 1351127923889848361270571597461192704,
   (3, 2, 1): 177015606298604148390794863562457088,
   (3, 2, 2): 12227950154316342285705455222128640,
   (3, 2, 3): 562165316977433783873890555002880,
   (3, 2, 4): 15054376120152110362367671402496,
   (3, 2, 6): 309437081941604527841338195968,
   (3, 3, 0): 1232858798641196733144524229808488448,
   (3, 3, 1): 143212103945297250825856083954761728,
   (3, 3, 2): 8355256671263660629183043471409152,
   (3, 3, 3): 274090349365730380877973440954368,
   (3, 3, 6): 675052025691998567544051990528,
   (3, 4, 0): 979072831445770281224678327862689792,
   (3, 4, 1): 90766338216370738221811911073202176,
   (3, 4, 2): 3346116581840971273031490130149376,
   (3, 4, 5): 3205547955420013411672480808960,
   (3, 4, 6): 1810892131127368369388128305152,
   (3, 5, 0): 726427160147496395870482068020396032,
   (3, 5, 1): 43397963759038794997075435732336640,
   (3, 5, 3): 37639024969922297670602703503360,
   (3, 5, 4): 34307112758347032871539811811328,
   (3, 6, 0): 447114189915225661702979510457073664,
   (3, 6, 3): 791223544869104413374072290803712,
   (3, 7, 0): 511729497667250218227881897673883648,
   (3, 7, 2): 4774656808323681880333827419668480,
   (3, 8, 0): 897160178133791928523389655515660288,
   (3, 10, 0): 10600781366880923350922530203637907456,
   (4, 0, 0): 1602079420937383749774306644926136320,
   (4, 0, 1): 229803065617602758956793747862454272,
   (4, 0, 2): 16376833059503672931777826835660800,
   (4, 0, 3): 668815556749662777990519967449088,
   (4, 1, 0): 1508135733088266543797853823436849152,
   (4, 1, 1): 199461252825333426228018153277882368,
   (4, 1, 2): 13295587916991050921418861970456576,
   (4, 1, 3): 511066549792039589160751214886912,
   (4, 2, 0): 1185357360647984742758873629942874112,
   (4, 2, 1): 132129639909676545049426392384536576,
   (4, 2, 2): 6770259967845216386661133362135040,
   (4, 2, 3): 135292213615586761412565358608384,
   (4, 2, 5): 7164470904726295925957614108672,
   (4, 3, 0): 901716953885439237682070798479654912,
   (4, 3, 1): 79766106213662364577662448837853184,
   (4, 3, 2): 2630235373193631582976799741575168,
   (4, 3, 4): 2801496679075226986196097826816,
   (4, 4, 0): 623130839757671777040917786194345984,
   (4, 4, 1): 32813661097485370137363082930814976,
   (4, 4, 3): 163103327530265782012458574020608,
   (4, 4, 4): 54471018526973393504696195350528,
   (4, 5, 0): 406914965932649339661816453190909952,
   (4, 5, 3): 791223544869050081948167693139968,
   (4, 5, 4): 169547902471938412848623894134784,
   (4, 6, 0): 520851156393827381221006773850210304,
   (4, 6, 3): 904255479850368850355991567400960,
   (4, 7, 0): 954013718413067954642059128993742848,
   (4, 7, 1): 5449902789203575106776377050791936,
   (4, 7, 3): 6148540292869681850386744134860800,
   (4, 8, 0): 2753901123845942925813182469731516416,
   (4, 9, 0): 2160935861789684643331808327653916672,
   (5, 0, 0): 2175824450431719280574888101848023040,
   (5, 0, 1): 281590937524276525112558179999285248,
   (5, 0, 2): 16709953232769384835205157298896896,
   (5, 0, 3): 365121137586082535423210439049216,
   (5, 1, 0): 1398815896626751749237042928924229632,
   (5, 1, 1): 148859254695668080438238052129701888,
   (5, 1, 2): 6206903741057428413138404816977920,
   (5, 2, 0): 881600311738427120240671306612211712,
   (5, 2, 1): 60665630344998660891491067360182272,
   (5, 2, 4): 61748176921101623036181758345216,
   (5, 3, 0): 504277206067199412035013619115622400,
   (5, 3, 1): 13836911193450828802261675520557056,
   (5, 3, 3): 537548678662294439804542853840896,
   (5, 4, 0): 429163312533881133796026434822602752,
   (5, 4, 2): 490767925875921828575343439511552,
   (5, 4, 3): 883242530970795030984049769316352,
   (5, 5, 0): 520851156393813287908534459752775680,
   (5, 5, 3): 904255479850364671015537367580672,
   (5, 6, 0): 1524140333492007420586529298468306944,
   (5, 6, 1): 101796522841510796008537750895591424,
   (5, 6, 4): 181604222173908233359998261919744,
   (5, 7, 0): 2135012660418757957168752924070772736,
   (5, 7, 3): 40316542156996541249254925805813760,
   (5, 8, 0): 5461792089709080017245538438866796544,
   (5, 9, 0): 4279734377500136481325512318397710336,
   (6, 0, 0): 1502478169191639829013420383257231360,
   (6, 0, 1): 86303629705594396380711735177248768,
   (6, 0, 3): 1170232196510693520383186854477824,
   (6, 1, 0): 699681504564563893108395657865986048,
   (6, 1, 1): 38191655359276578705273727494389760,
   (6, 1, 2): 9101681567660508470164657732059136,
   (6, 2, 0): 239489939852107778568094861211205632,
   (6, 2, 2): 12336866747632213277161242618757120,
   (6, 3, 0): 17285918257255056984162072549916672,
   (6, 3, 2): 18509200680822295013375984657235968,
   (6, 4, 0): 334391156149721060507552558713143296,
   (6, 4, 2): 9700721850476771852953403512586240,
   (6, 5, 0): 845822432498739855539500205467500544,
   (6, 5, 1): 1761704655657038591753471368626176,
   (6, 5, 3): 4065276328638101378919450185564160,
   (6, 6, 0): 2126860150136273852248916427477614592,
   (6, 6, 1): 3834719003751303516578917268848640,
   (6, 6, 3): 39131403787101641180281755272216576,
   (6, 7, 0): 4115407016869189269217424610374451200,
   (6, 7, 3): 95327496502838308061461853446864896,
   (6, 8, 0): 8683388179004714018305167234286223360,
   (6, 9, 0): 19531245825236811672941360190234558464,
   (7, 0, 0): 1022286996776106154339116981029961728,
   (7, 0, 1): 459348623834888873818765910054273024,
   (7, 0, 2): 89910757835218124250383140115185664,
   (7, 1, 0): 290742335030668087601774581908504576,
   (7, 1, 1): 441674457898778801101963534062845952,
   (7, 2, 1): 274192563564527275838690774998843392,
   (7, 3, 0): 646448114734374996198312687068774400,
   (7, 3, 1): 351897980394514363876588490625908736,
   (7, 4, 0): 891394276009044968551073387470913536,
   (7, 5, 0): 2518827175012199844618196036949639168,
   (7, 5, 2): 16077756291936141344839309744668672,
   (7, 6, 0): 5509029123579018262127402367282315264,
   (7, 7, 0): 8556890524506325771348685672819982336,
   (7, 8, 0): 22790384440923832811872485269816999936,
   (7, 8, 1): 2508562538118024877705842752623738880,
   (7, 9, 0): 39873668409346830995943822917384536064,
   (7, 10, 0): 114891333462338804330494992088347705344,
   (8, 0, 0): 6822596089948590277208971629224263680,
   (8, 0, 1): 442968318799027048156702510795456512,
   (8, 1, 0): 3619605341028394063735242511876096000,
   (8, 2, 0): 6285557284977901398204708883718471680,
   (8, 3, 1): 450015806633091130264027701039857664,
   (8, 6, 0): 4362966229882806091599600691126992896,
   (8, 7, 0): 15815538525870828009625145106969395200,
   (8, 8, 0): 35288801476710125915748936283131478016,
   (8, 9, 0): 102176896671630862230740735235614310400,
   (8, 9, 1): 24815235352691107581852335958071967744,
   (8, 10, 0): 127359486405835110240910996453969625088,
   (9, 0, 0): 38528484245901524999922724895878807552,
   (9, 1, 0): 10158747160706570664863359312286711808,
   (9, 2, 0): 14306141133486260315438672555704057856,
   (9, 3, 0): 23107570052583261676340745408287342592,
   (9, 8, 0): 110895589258683093528279799781736316928,
   (9, 9, 0): 149086431700002363506886226030412955648,
   (9, 10, 0): 638885039908329239671987779070949588992,
   (2, 7, 0, 0): 31034875394379473487311894258949029888,
   (3, 6, 0, 0): 4418852827838710065651791367271088128,
   (5, 0, 3, 0): 11798787943240545784151999168072646656,
   (5, 4, 0, 0): 4563867637333254065692452439359225856,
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
    m = 4876378
    floor = 0
    for idx, c in COEFF.items():
        a, b, *tail = idx
        assert type(c) is int and c > 0 and 0 <= a <= W and 0 <= b <= N-W
        if len(tail) == 1:
            assert 0 <= tail[0] <= min(W-a, N-W-b)
        else:
            p, q = tail
            assert 0 <= p <= W-a and 0 <= q <= N-W-b
            floor += c*collisions(idx, m)

    def score(r, j, t):
        return sum(c*kernel(idx, r, j, t) for idx, c in COEFF.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    cap = m*diag + m*(m-1)*max(values)
    assert len(COEFF) == 312 and len(values) == 390
    assert diag == 4881034253808302809771875313571223966842880
    assert max(values) == 244544011516757299901240173572128768
    assert floor - cap == 7133158014560466570319010005867115424251904
    assert floor > cap and m % 2 == 0
    return m//2 - 1


if __name__ == "__main__":
    word, reflect, weights, danger = parent()
    chosen = choose(word, reflect, danger)
    columns, hist, seen, same_c = verify_words(chosen, word, reflect, danger)
    pairs = distance_counts(seen, same_c, weights)
    upper = upper_bound()
    assert 46838 < 92252 < M <= upper == 2438188
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W, "size": M,
                         "encoding": "ASCII columns, zlib, base64", "words": columns,
                         "self_distances": hist, "ordered_distances": pairs},
                        separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(upper)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
