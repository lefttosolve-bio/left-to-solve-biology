"""Integer certificate for GC,RC(20,3,10)."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from functools import cache
from itertools import combinations
from math import comb, perm

N, D, W = 20, 3, 10
ALL = (1 << N) - 1
X = 0xf000f
Y = ALL ^ X
LETTERS = "ATCG"
COMP = dict(zip("ATCG", "TAGC", strict=True))
M = 2020671488
A = (0, 4, 16, 20, 1, 5, 5, 1, 25, 1, 3, 26, 3, 23, 23, 3, 6, 18, 22, 2)
B = (24, 15, 12, 11, 4, 28, 8, 31, 7, 27, 26, 23, 14, 9, 13, 20, 10, 29, 30, 25)
COLOR = (0, 1, 2, 1, 0, 2, 2, 0, 1, 2, 1, 0)


def pack(data):
    encoded = base64.b64encode(zlib.compress(data, 9))
    assert zlib.decompress(base64.b64decode(encoded, validate=True)) == data
    return encoded.decode("ascii")


def sums(labels):
    out = bytearray([0])
    for c in labels:
        out.extend(out.translate(bytes(i ^ c for i in range(256))))
    return out


def reverse(x):
    return int(f"{x:020b}"[::-1], 2)


def lower_bound():
    assert N == len(A) == len(B) == 20 and D == 3 and W == 10
    assert X.bit_count() == 8 and Y == 4095 << 4
    assert set(LETTERS) == set("ACGT") and len(LETTERS) == 4
    assert len(COLOR) == 12 and COLOR == COLOR[::-1]
    assert all(0 <= a < 32 for a in A)
    assert len(set(B)) == 20 and all(0 < b < 32 for b in B)

    def transform(v):
        return v ^ ((v & 8) >> 3) ^ ((v & 4) << 2)

    for i in range(N):
        assert A[19-i] == transform(A[i]) ^ 2
        assert B[19-i] == transform(B[i])
        # Both planes at this coordinate, and their actual mates.
        for gbit in range(2):
            for tbit in range(2):
                c = LETTERS[2*gbit+tbit]
                mate = LETTERS[2*gbit+(1-tbit)]
                assert COMP[c] == mate and COMP[mate] == c
                assert (c in "GC") == (mate in "GC") == bool(gbit)

    high = sums(A)
    checks = sums(B)
    assert checks[ALL] == 0
    assert len(checks) == len(high) == 1 << N
    choices = [sum(c for i, c in enumerate(COLOR) if y >> i & 1) % 3
               for y in range(4096)]

    # Exclude every class-preserving difference of weight one or two.
    for i in range(N):
        assert checks[1 << i] != 0
        for j in range(i):
            assert checks[(1 << i) | (1 << j)] != 0

    # Test both possible directions of every GC exchange and all four
    # low differences. A nonzero first four bits already rules it out.
    for i, j in combinations(range(N), 2):
        mask = (1 << i) | (1 << j)
        change = (mask & Y) >> 4
        for delta in (0, B[i], B[j], B[i] ^ B[j]):
            diff = high[mask] ^ delta
            if diff & 15:
                continue
            if change == 0:
                assert diff != 0
            else:
                for y, choice in enumerate(choices):
                    if choice == 2:
                        continue
                    if change.bit_count() == 2 and (y & change).bit_count() != 1:
                        continue
                    other = choices[y ^ change]
                    if other != 2:
                        assert diff != ((choice ^ other) << 4)

    # Each low block is checked in full, including the mate permutation.
    blocks = [[] for _ in range(32)]
    half = [[] for _ in range(32)]
    images = [-1]*32
    fixed = [0]*32
    for t, k in enumerate(checks):
        r = ALL ^ reverse(t)
        assert 0 <= r <= ALL and (ALL ^ reverse(r)) == t
        if images[k] == -1:
            images[k] = checks[r]
        assert images[k] == checks[r]
        blocks[k].append(t)
        if t < r:
            half[k].append(t)
        elif t == r:
            fixed[k] += 1
    assert sorted(images) == list(range(32))
    assert all(len(row) == 32768 for row in blocks)
    for k in range(32):
        if images[k] == k:
            assert 2*len(half[k]) + fixed[k] == len(blocks[k])
        else:
            half[k] = []

    def index(g):
        p = choices[(g & Y) >> 4]
        return None if p == 2 else 2 ^ high[g] ^ (p << 4)

    groups = bytearray()
    count = discarded = 0
    used = set()
    for g in range(1 << N):
        if g.bit_count() != W:
            continue
        k = index(g)
        if k is None:
            continue
        h = reverse(g)
        assert 0 <= h <= ALL and reverse(h) == g and h.bit_count() == W
        assert index(h) == images[k]
        if g > h:
            continue
        if g < h:
            # For every t, differing GC bits alone ensure self-distance.
            assert (g ^ h).bit_count() >= D
            row = blocks[k]
            code = k
        else:
            # For symmetric g the self-distance depends only on t.
            row = half[k]
            code = k + 32
            discarded += fixed[k]
        count += len(row)
        used.add(code)
        groups.extend(g.to_bytes(3, "little"))
        groups.append(code)
    assert discarded == 0
    assert count == M and M > 756760576
    assert len(groups) % 4 == 0
    encoded = []
    for code, row in enumerate(blocks + half):
        data = bytearray()
        last = 0
        if code in used:
            assert row
            for j, t in enumerate(row):
                assert 0 <= t <= ALL and checks[t] == code % 32
                assert j == 0 or t > last
                if code >= 32:
                    mate = ALL ^ reverse(t)
                    assert t < mate and (mate ^ t).bit_count() >= D
                data.extend((t-last).to_bytes(3, "little"))
                last = t
        encoded.append(pack(data))
    # Exhibit a pair attaining the minimum.
    k = groups[3]
    row = (blocks + half)[k]
    assert any((row[0] ^ t).bit_count() == D for t in row)
    return {"groups": pack(groups), "low_blocks": encoded}, discarded


def histogram():
    """Ordered distance enumerator for the full RC-closed set."""
    width = 66
    z = 1 << width
    assert (2*M)**2 < z
    colors = (0,)*4 + COLOR + (0,)*4
    total = 0
    for character in range(32):
        def sign(x):
            return 1 - 2*((character & x).bit_count() & 1)

        dp = {(0, 0, 0, 0): 1}
        for col, (a, b, c) in enumerate(zip(A, B, colors, strict=True)):
            same = 1 + sign(b)*z
            different = sign(a)*(1+sign(b))*z
            nxt = {}
            for (i, j, r, s), value in dp.items():
                for u, v in ((0, 0), (0, 1), (1, 0), (1, 1)):
                    factor = same if u == v else different
                    if not factor:
                        continue
                    if not W-(N-1-col) <= i+u <= W or not W-(N-1-col) <= j+v <= W:
                        continue
                    key = (i+u, j+v, (r+c*u) % 3, (s+c*v) % 3)
                    nxt[key] = nxt.get(key, 0) + value*factor
            dp = nxt
        for r in (0, 1):
            for s in (0, 1):
                total += dp.get((W, W, r, s), 0)*sign((r ^ s) << 4)
    # Character orthogonality and 32768 choices for the first low mask.
    total, remainder = divmod(total, 32)
    assert remainder == 0
    total *= 32768
    bins = []
    for _ in range(N+1):
        total, n = divmod(total, z)
        bins.append(n)
    assert total == 0 and sum(bins) == (2*M)**2
    assert bins[:D] == [2*M, 0, 0] and bins[D] > 0
    assert all(n % 2 == 0 for n in bins)
    return bins


DUAL = {
    (1, 0): [10899133504500463869, 167756892910762960840, 1201828129960144287198, 5314634826332168899463, 16219215564969356956034, 36163315637470434939617, 60728207125480751245002, 77560815847184321794233, 73553417588409297065626, 44847291893856710759167],
    (1, 1): [170238906190779046058, 2455540739098532507462, 16404442343584502084977, 67262245525436534882031, 189067012388435218123959, 385139855956474778528367, 584357448946303014363043, 661152671322981107825290, 526628180272108038061228, 200617009312630597936114],
    (2, 0): [138678073010374421206, 1974940333468479302779, 12982736240782258996941, 52154524004258112056164, 142855356443810423787095, 281779322429206131268483, 411394576972009548890304, 446254904060860303070113, 341945856052344078957784],
    (2, 1): [3282455956252137645133, 43784679582539545079065, 268327638749079178367945, 999540625626643727076670, 2523059624505503961653986, 4551091978488002061478941, 6004536912031979183945435, 5726827856190813625767971, 3468800383280533373056206],
    (2, 2): [13995889916986542253830, 172082381044754691042939, 963444971136035638459707, 3243282049800733498818084, 7300142110561183365115205, 11547276077184036621767571, 13051215620077527596669316, 10140070517344326807872739, 3773912433682118477003275],
    (3, 0): [855428014937623771017, 11201471635546240628940, 67000661329196872848350, 241668945815050757773165, 584345814184451513161834, 995777171737748186358252, 1222341679973514254439003, 1073862961520484414548120],
    (3, 1): [17443665420366593250382, 213481632324937030354294, 1187887666970821408821041, 3965864913458037163257371, 8827694157968517421888763, 13760036190476169430257314, 15273419800591969161550966, 11645137393155717765471481],
    (3, 2): [135562947825832024159784, 1522006412866181530646129, 7690167023979280483290422, 23015166053835865962519529, 45180312328850046006507920, 60801795016357595117254258, 56396603517508698425925047, 32604701868584534092019252],
    (3, 3): [303437300372291729341716, 3093059872384063400243631, 13996796771653443266126667, 36850631249026271725559800, 62139305338967553086076488, 69543853747338523741420892, 50808103033312483955049928, 17760097575556913169370477],
    (4, 0): [3312563254346066891294, 39275181101638019873401, 209134098175802171246441, 655706217968689702976534, 1331007614676079788619464, 1807159638540527952058109, 1634049264553147004803100],
    (4, 1): [60202747102951481973075, 665640312713457824044505, 3291869478531278294634236, 9553081948721928657971016, 17927285344290360491161581, 22594094808381333256702562, 19168559771771274623170502],
    (4, 2): [429102406900320638776019, 4324162184530294056093473, 19245025174412072457810929, 49419825404398324994135264, 80196190998727612709128509, 84635005384405541216231424, 57043285070580307760346315],
    (4, 3): [1778061794254301076748467, 16143224939682248688097846, 63638850712835927659812791, 141322123184642597716795878, 191501684684465096307879222, 160121108737515117474303463, 77244319674339083184436622],
    (4, 4): [2406915986989575865460833, 19251805858205211938507411, 64955033309315993500829201, 117815612042590392926306899, 120081646521124169384597526, 64669748254692999701309534, 14293570338058865815236283],
    (5, 0): [9255614541765018339242, 98005115622291044911755, 454123453209821108480196, 1187188372060507649288643, 1855323736822970626482872, 1615670283533258161334529],
    (5, 1): [150692666403026041680796, 1483397677900674541312069, 6371658474307701203500223, 15456320719738253349790239, 22747752756573332467772069, 20051438101296467574450035],
    (5, 2): [984755678820753650452228, 8767971308335417062249821, 33518150748212719847625677, 70668920344117182594279198, 87059534087604374294545252, 60179270095722675434483580],
    (5, 3): [3780933198533860689872037, 30103099991994207129407581, 100785905993924133120426586, 180212930858475430168824902, 178219240205942155275948497, 89092292695513183565360992],
    (5, 4): [9480830941778732621356717, 65834443559484761953769454, 185365634571843721261313806, 260597025421491353334700472, 173591544194967798053567806, 34567318266085007107582452],
    (5, 5): [8707516930207184064649456, 52245101581243104387896737, 121905237022900576905092387, 130612753953107760969741843, 52245101581243104387896737],
    (6, 0): [18931629507351942954445, 172815586539959230927571, 651483904454323305209912, 1210372614503814942631927, 771926049618319430028497],
    (6, 1): [276280223694879760860047, 2338088056930343430584371, 8185468266085047458541135, 14466202922573587470497346, 11024006950199910437979112],
    (6, 2): [1647139863383009718678699, 12474777523930672789489195, 38151703863140617764861277, 56127904896098302617342240, 29681389434145113938404901],
    (6, 3): [5843234107597228431021084, 39235875180453800922535669, 103530573570130183863526338, 124451172656696075945089668, 42703264768655488510070742],
    (6, 4): [13527109634375357960515102, 78263991456028856771551660, 169088870429691974506438772, 144933317511164549576947519],
    (6, 5): [23220045147219157505731883, 116100225736095787528659416, 208980406324972417551586949, 139320270883314945034391299],
    (6, 6): [14512528217011973441082427, 60952618511450288452546194, 87075169302071840646494562, 40635079007633525635030796],
    (7, 0): [29648097445084858844010, 221750934725034713021440, 586863987770679893793860, 269649945474372542860221],
    (7, 1): [386703584800331755217182, 2677069700585064538481286, 6691965989250651861558367, 4368911431600623391675878],
    (7, 2): [2099168543127171323263861, 12852383891571876276264344, 27249003579996842572615735, 11147398172093247736919439],
    (7, 3): [6920949463961146396305736, 37541558284056204125268666, 69004322997481329780320049, 24131471965203710893271021],
    (7, 4): [14943068145133348559346741, 69831183196215493210234578, 105182668129492639515125909, 21280203458482597145092673],
    (7, 5): [24423312531157463813024665, 101303052276444774173977002, 140165573414861913674515042, 56911531897491734109929759],
    (7, 6): [29247267401464357821309284, 105823468967128674410660052, 130821201853871119429547372, 61161066412213646912351723],
    (7, 7): [14320095521109185139053073, 46721857804953971224838347, 54245000288206802840196604, 21843238004362016754411330],
    (8, 0): [32633992022381421759048, 163169960111907108795239],
    (8, 1): [380527603468867881400098, 1783248293694065230499195, 566992624673278113590036],
    (8, 2): [1874474690934895265277610, 7627173889721907636332896, 904925881876286026557194],
    (8, 3): [5819710813546147474806575, 21744883162276145842497610, 8255371889187778084047588],
    (8, 4): [11900566356146448018196065, 39785576307884734287512846, 20419386197226951164623261],
    (8, 5): [19029816937996543568824818, 61933800046736157025052172, 57437030806979192411960505],
    (8, 6): [22201453094329300830295621, 67469680820610583828230825, 69200323895855946502918747],
    (8, 7): [21062371648621248358465167, 59370866793893038963433649, 55554618641922332851471798],
    (8, 8): [7228894373636848267310446, 17021941908299553338726271, 9793047534662705071415825],
    (9, 0): [23219013865087984427390, 1832547904658043621800],
    (9, 1): [246011341330424923617357, 140883755257828106687290],
    (9, 2): [1125721539570024762088350, 712899049696213273231128],
    (9, 3): [3537525198629064537956179, 5412638767720820510916681],
    (9, 4): [7338425445941724248715862, 15005496241626398610130317],
    (9, 5): [12186903598691366311095249, 31909461559432884673311392],
    (9, 6): [14121907360959629436572906, 37137591821155886491515055],
    (9, 7): [12598419292335235443328374, 29502384610141721506509448],
    (9, 8): [7565307514799801483878343, 13057396712883606761887767],
    (9, 9): [1566000652360178318313581, 1450821856987067417987530],
    (10, 1): [14777919068390692461870],
    (10, 2): [136129241314846341097488],
    (10, 3): [1000366416108426574008688],
    (10, 4): [2880609855507083925631871],
    (10, 5): [5761219711014167851263742],
    (10, 6): [6736020188113403001530775],
    (10, 7): [5406549653372791232178864],
    (10, 8): [2614607312276051461318213],
    (10, 9): [749141791945784802156899],
    (10, 10): [45897742054837131855939],
}
CELLS = {(8, 3, 2, 0): 27835612359142087560012793, (8, 4, 1, 0): 78628724308043707955917488, (9, 4, 1, 0): 298950490730642945155268664}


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
    # Exclude a doubled code of this size.
    m = 8066766156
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
        coeff[idx], rem = divmod(v*13168189440000, diag)
        assert rem == 0

    def score(r, j, t):
        return sum(c*(kernel(idx, r, j, t) + kernel(idx, r, t, j)) for idx, c in coeff.items())

    # r changes of class each way, j GC mismatches and t AT mismatches.
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    cap = m*score(0, 0, 0) + m*(m-1)*max(values)
    floor = 2*sum(coeff[idx]*collisions(idx, m) for idx in CELLS)
    assert score(0, 0, 0) == 212449409820103988219584439214869299200000
    assert max(values) == 158018273280000
    assert floor - cap == 1873293187370578562903569237803663360000
    assert len(values) == 499
    assert floor > cap
    assert m % 2 == 0
    return (m >> 1) - 1



if __name__ == "__main__":
    words, removed = lower_bound()
    upper = upper_bound()
    assert upper == 4033383077
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W,
                         "size": M, "fixed_words_removed": removed,
                         "doubled_ordered_histogram": histogram(),
                         "encoding": "ATCG bit planes, LE24 masks and deltas, zlib/base64",
                         "words": words}, separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(upper)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
