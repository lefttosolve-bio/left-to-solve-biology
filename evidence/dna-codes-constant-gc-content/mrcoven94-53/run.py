"""Integer certificates for the secondary GC,RC entry (13,3,6)."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
from collections import Counter
from functools import cache
from math import comb, perm

N, D, W, M = 13, 3, 6, 224768
F = (1 << N) - 1
LETTERS = b"ATCG"
COMP = bytes.maketrans(b"ACGT", b"TGCA")
A = (4, 8, 6, 12, 9, 14, 0, 13, 11, 15, 7, 10, 5)
B = (12, 13, 10, 5, 7, 9, 1, 11, 6, 4, 8, 14, 15)
DROP = (459, 543, 567, 663, 1146, 1209, 1326, 1671, 2583, 2865,
        2913, 4251, 4465, 4773)
ADD = {347: 8, 543: 10, 567: 10, 663: 10, 881: 10, 972: 13, 996: 13,
       1310: 14, 2417: 10, 2583: 10, 3095: 12, 4307: 8, 4313: 8,
       4427: 8, 4499: 8, 4505: 8, 4517: 11, 4805: 7, 5639: 7}


def reflect(x):
    return x ^ (x >> 2)


def checks(labels):
    assert len(labels) == N
    row = [0]
    for x, y in zip(labels, reversed(labels), strict=True):
        assert 0 <= x < 16 and reflect(x) == y
        row += [s ^ x for s in row]
    return row


def select(g):
    middle = (g >> 6) & 1
    parity = (g & (21 | (42 << 7))).bit_count() & 1
    flip = middle and not (g & 6147)
    return (parity ^ middle ^ flip) == 1


def pair_counts(groups, fibers):
    # Count the ordered group pairs for each GC XOR and low syndrome XOR.
    counts = Counter((g ^ h, z ^ y) for g, z in groups.items()
                     for h, y in groups.items())
    assert sum(counts.values()) == len(groups)**2
    hist = [0]*(N+1)
    # When the low columns inside u span four bits, every choice of
    # the bits outside u has exactly 2^(|u|-4) completions.
    full = set()
    for u, _ in counts:
        k = u.bit_count()
        if k < 4 or u in full:
            continue
        span = {0}
        for i, x in enumerate(B):
            if u >> i & 1:
                span.update([v ^ x for v in span])
        if len(span) == 16:
            full.add(u)
    for (u, s), number in counts.items():
        if u in full:
            k = u.bit_count()
            for j in range(N-k+1):
                assert D <= k+j <= N
                hist[k+j] += 512*number*(1 << (k-4))*comb(N-k, j)
            continue
        for v in fibers[s]:
            d = (u | v).bit_count()
            assert (u == v == 0) or D <= d <= N
            hist[d] += 512*number
    assert hist[0] == 2*M and sum(hist) == (2*M)**2
    hist[0] = 0
    assert all(v % 2 == 0 for v in hist)
    pairs = [v//2 for v in hist]
    assert sum(pairs) == comb(2*M, 2) and pairs[D] and not any(pairs[:D])
    return pairs


def check_coverage(masks, groups, low):
    # All same-weight displacements of distance at most two.
    short = [(0, s) for v, s in enumerate(low) if v.bit_count() <= 2]
    for u in range(F+1):
        if u.bit_count() == 2:
            i = u & -u
            short.extend((u, low[v]) for v in (0, i, u ^ i, u))
    assert len(short) == 1 + N + 5*comb(N, 2)
    outside = Counter()
    for g in masks:
        by_key = [0]*16
        for u, t in short:
            z = groups.get(g ^ u)
            if z is not None:
                by_key[z ^ t] += 1
        for s, hits in enumerate(by_key):
            if groups.get(g) == s:
                assert hits == 1
            else:
                outside[hits] += 512
    assert sum(outside.values()) == comb(N, W)*(1 << N) - 2*M
    assert min(outside) == 1
    return min(outside)


def lower_bound():
    assert (N, D, W, M) == (13, 3, 6, 224768) and M > 167263
    masks = [g for g in range(F+1) if g.bit_count() == W]
    assert len(masks) == 1716
    rev = [int(format(i, "013b")[::-1], 2) for i in range(F+1)]
    high, low = checks(A), checks(B)
    assert low[F] == 1 and len(set(B)) == N and 0 not in B
    fibers = [[] for _ in range(16)]
    for t, s in enumerate(low):
        fibers[s].append(t)
    assert all(len(row) == 512 for row in fibers)
    chosen = {g: 0 for g in masks if g < rev[g] and select(g)}
    assert len(chosen) == 434
    for g in DROP:
        del chosen[g]
    for g, s in ADD.items():
        assert g not in chosen and 0 < s < 16
        chosen[g] = s
    assert len(chosen) == 439

    # Build every literal word and its mate. The high mask is recoverable
    # by reading the letter classes. Different groups cannot intersect.
    def block(k):
        return [[bytes(LETTERS[2*((g >> i) & 1) + ((t >> i) & 1)]
                       for i in range(k)) for t in range(1 << k)]
                for g in range(1 << k)]

    left, right = block(6), block(7)

    def word(g, t):
        return left[g & 63][t & 63] + right[g >> 6][t >> 6]

    own = [0]*(N+1)
    groups = {}
    raw = bytearray()
    for rank, g in enumerate(masks):
        if g not in chosen:
            continue
        h = rev[g]
        assert g < h and g not in groups and h not in groups
        s = groups[g] = high[g] ^ 4 ^ chosen[g]
        y = groups[h] = high[h] ^ 4 ^ reflect(chosen[g])
        assert y == reflect(s) ^ 1
        seen = set()
        mates = set()
        for t in fibers[s]:
            v = rev[t] ^ F
            assert low[v] == y
            a, b = word(g, t), word(h, v)
            assert a.translate(COMP)[::-1] == b
            for x in (a, b):
                assert len(x) == N and not x.strip(LETTERS)
                assert x.count(b"C") + x.count(b"G") == W
                seen.add(x)
            mates.add(v)
            d = sum(i != j for i, j in zip(a, b, strict=True))
            assert D <= d <= N and d == ((g ^ h) | (t ^ v)).bit_count()
            own[d] += 1
            raw.extend(((rank << N) | t).to_bytes(3, "big"))
        assert len(seen) == 1024 and mates == set(fibers[y])
    assert len(groups)*512 == 2*M and sum(own) == M
    assert len(raw) == 3*M
    data = base64.b64encode(raw).decode("ascii")
    assert base64.b64decode(data, validate=True) == raw
    pairs = pair_counts(groups, fibers)
    minimum = check_coverage(masks, groups, low)
    assert own[D] == 608 and pairs[D] == 19916288
    return data, own, pairs, minimum


LIMIT = 823676
COEFF = {
    (0, 0, 2): 13299758824721809466516925805756416,
    (0, 0, 3): 2031235893230314917522221240942592,
    (0, 0, 4): 217229394137139299214267114323968,
    (0, 0, 5): 19210762746822516826400505200640,
    (0, 1, 1): 247148999860164442381676792078401536,
    (0, 1, 2): 41015027831952911017270843455569920,
    (0, 1, 3): 4979699588315485333530345086124032,
    (0, 1, 4): 551977966217937923298843147894784,
    (0, 1, 5): 63730269892408180641187791634432,
    (0, 1, 6): 8823096538882370081282496397312,
    (0, 2, 0): 662962276595676101572248004708007936,
    (0, 2, 1): 448848691264931546542256406336110592,
    (0, 2, 2): 73577463574581738793563971882319872,
    (0, 2, 3): 8859238255374982586814994392809472,
    (0, 2, 4): 861213891109066193595244642041856,
    (0, 3, 0): 2250543523205942978462101749117222912,
    (0, 3, 1): 942989942003762414462994256790290432,
    (0, 3, 2): 160096870322275834352247454597906432,
    (0, 3, 3): 20303479227431164756331033519980544,
    (0, 3, 4): 1427906511972816756254461252337664,
    (0, 4, 0): 5310682913753039094414653576664055808,
    (0, 4, 1): 1874951063748976943575871561721184256,
    (0, 4, 2): 293979177234656974978566277868552192,
    (0, 4, 3): 2165753076375887246381780136099840,
    (0, 5, 0): 12494078880934894146723066096654483456,
    (0, 5, 1): 3827714195521580440037158090094673920,
    (0, 6, 0): 27804935663023194578428020838377717760,
    (1, 0, 0): 1854930676256631490958646096752017408,
    (1, 0, 1): 412741299581361204794976847362260992,
    (1, 0, 2): 55406701114977069917687781238243328,
    (1, 0, 3): 6120563950149789557492333506723840,
    (1, 0, 4): 627321820038973990195486133321728,
    (1, 0, 5): 48505737551071126878265618202624,
    (1, 1, 0): 2788955392763335684005993195526684672,
    (1, 1, 1): 645923609327046084945143819172577280,
    (1, 1, 2): 91032120165017085044895989435990016,
    (1, 1, 3): 10689619543440296035310850728263680,
    (1, 1, 4): 1194653905335391042599154536677376,
    (1, 1, 5): 123201326808234491052099545071616,
    (1, 2, 0): 4341992301394982674178327990226649088,
    (1, 2, 1): 1052406489632876609755601926415712256,
    (1, 2, 2): 156488378116733655237218030646722560,
    (1, 2, 3): 19526125880545316142391541295480832,
    (1, 2, 4): 2311235410904372729361115790704640,
    (1, 2, 5): 251035975994885778666005542731776,
    (1, 3, 0): 6982375234026065116549609220045012992,
    (1, 3, 1): 1771528615871796687401542193839603712,
    (1, 3, 2): 274806474958612016056388994010710016,
    (1, 3, 3): 34136109351687645899673011268616192,
    (1, 3, 4): 2521439604955955245689992554479616,
    (1, 4, 0): 12066611104419262577681758207904579584,
    (1, 4, 1): 3247768400672147519774917797974376448,
    (1, 4, 2): 521528862367685041731890501289771008,
    (1, 4, 3): 44770403989070380086825151669207040,
    (1, 5, 0): 21634967013122875080833048599030923264,
    (1, 5, 1): 5831029863703098822368225580126568448,
    (1, 5, 2): 422288110422377100680911636840579072,
    (1, 6, 0): 42073641689452090052564654680960925696,
    (1, 6, 1): 6323889968600461815039810049090256896,
    (1, 7, 0): 50854743675135410571202298181125668864,
    (2, 0, 0): 3487038197417872700590999417131106304,
    (2, 0, 1): 819778502401021478658608313548144640,
    (2, 0, 2): 115271844108697163326667501955186688,
    (2, 0, 3): 12267150045298149209364453367218176,
    (2, 0, 4): 166928325412887010696842979573760,
    (2, 1, 0): 4975025521545475754672654459441512448,
    (2, 1, 1): 1227246146992892017575102900487585792,
    (2, 1, 2): 185768439143146633631129318079856640,
    (2, 1, 3): 23159885692470258033388189242097664,
    (2, 1, 4): 2170749570469672936992788243808256,
    (2, 2, 0): 6809476518257659713594702688040255488,
    (2, 2, 1): 1702369129564423192540020693889187840,
    (2, 2, 2): 255355369434663109946121629892345856,
    (2, 2, 3): 28372818826073570764485749079277568,
    (2, 3, 0): 10214214777386514953111899456403406848,
    (2, 3, 1): 2681231379063956825263149821651320832,
    (2, 3, 2): 425592282391104174821526687031754752,
    (2, 3, 3): 49652432945628736155713510213419008,
    (2, 4, 0): 15321322166079830868953074696464629760,
    (2, 4, 1): 4085685910954618613575101458862309376,
    (2, 4, 2): 595829195347547453306220589317357568,
    (2, 5, 0): 24889625511595217550749848565375303680,
    (2, 5, 1): 6618578014533755045013522200351735808,
    (2, 5, 2): 396171636634952059278609660933832704,
    (2, 6, 0): 40965088622342729335857066325502328832,
    (2, 6, 1): 5215336901490314234017013538997927936,
    (2, 7, 0): 39149538721964498777207549199443296256,
    (3, 0, 0): 7326951601676846843309849697629241344,
    (3, 0, 1): 1863345267831039772516915310495793152,
    (3, 0, 2): 272845672715123038968659695009529856,
    (3, 0, 3): 10535789137276758432913910411558912,
    (3, 1, 0): 9248030943821634597257076667100168192,
    (3, 1, 1): 2407866845467402928266811961100992512,
    (3, 1, 2): 365783163834593915638300438939303936,
    (3, 1, 3): 20706200907229263185880290670149632,
    (3, 2, 0): 11810185836353205912963713538719744000,
    (3, 2, 1): 3128103275574628003673913572921966592,
    (3, 2, 2): 478791317689994124358973225558867968,
    (3, 2, 3): 24826216472814713954308137160802304,
    (3, 3, 0): 15321322166079783645288246000012492800,
    (3, 3, 1): 4085685910954618613575101458862309376,
    (3, 3, 2): 595829195347554832003850073138003968,
    (3, 4, 0): 21449851032511767938900787444695695360,
    (3, 4, 1): 5958291953475490175901180398873346048,
    (3, 4, 2): 893743793021322877059785665254785024,
    (3, 5, 0): 28860415931563127783446987945405317120,
    (3, 5, 1): 7323693380757890743582656957731831808,
    (3, 5, 2): 108589397867096512189356880819126272,
    (3, 6, 0): 45528508411146964362143464576499318784,
    (3, 6, 1): 9778756690293941845914552681879306240,
    (3, 7, 0): 33908249789535972537922573998317633536,
    (4, 0, 0): 15888778542601399221882897021743923200,
    (4, 0, 1): 3972194635650392306769070082242904064,
    (4, 1, 0): 18555300478759314183721946265805651968,
    (4, 1, 1): 4865633325800872059191233033162194944,
    (4, 1, 2): 226808206111023443203194270718623744,
    (4, 2, 0): 20428429554773060601605937565500702720,
    (4, 2, 1): 5107107388693295255487812685363412992,
    (4, 3, 0): 24542139438420651681389175425262944256,
    (4, 3, 1): 6401399218799653147550532563898466304,
    (4, 3, 2): 265864359194493215575778648530092032,
    (4, 4, 0): 28599801376682199839651620938087137280,
    (4, 4, 1): 7149950344170555862871008821578301440,
    (4, 5, 0): 35749751720852471179942036863541313536,
    (4, 5, 1): 8937437930213093002561474150247956480,
    (4, 6, 0): 41217624152201971197354569932558303232,
    (4, 6, 1): 5467872431349167090575490759029424128,
    (4, 7, 0): 39301535224883650560532998086302105600,
    (5, 0, 0): 35749751720852933971857358088772255744,
    (5, 1, 0): 37659862308794408968376578567550533632,
    (5, 1, 1): 1910110587941707277920596629452226560,
    (5, 2, 0): 37532246446616090132595144428389138432,
    (5, 2, 1): 1782494725762747676037018115305897984,
    (5, 3, 0): 38232100238897068481982415501447397376,
    (5, 3, 1): 2482348518044507577077204114647023616,
    (5, 4, 0): 44724636103167436619507532465963008000,
    (5, 4, 1): 8974884382314335003640032504785666048,
    (5, 5, 0): 40440413470625148117593669133792182272,
    (5, 5, 1): 4690661749772495126542041788910141440,
    (5, 6, 0): 54210471056068664150071432526918844416,
    (5, 6, 1): 18460719335216407837804366232234754048,
    (5, 7, 0): 15408984960120905308707633911669194752,
    (6, 2, 0): 961507154379592603526733527441735680,
    (6, 3, 0): 21158638523313940289145794568667529216,
    (6, 4, 0): 30942215948968195203689203944602468352,
    (6, 5, 0): 49773084837796799006062620580666933248,
    (6, 6, 0): 31903723103349013408892194734653571072,
    (6, 7, 0): 27804935663031812897259257940892712960,
    # Occupancy indices (required GC, required AT, shared draw, draw bits)
    (2, 3, 0, 7): 52745535325851126154359467061280768,
    (0, 0, 1, 7): 619047262574304425171359379214041088,
    (2, 3, 1, 7): 36628843976284838910050193463312384,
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
        shared, _ = tail
        factor = (1 << v)*int(t == 0) if shared or not r else 1
        return comb(u, a)*comb(v, b)*factor
    ell, = tail
    return kraw(u, a, j)*kraw(v, b, t)*contrast(a, b, ell, r)


def guarantee(a, b, m):
    patterns = comb(N, a)*comb(N-a, b)
    incidences = m*comb(W, a)*comb(N-W, b)
    q = incidences // (128*patterns)
    return (2*q+1)*128*incidences - q*(q+1)*128**2*patterns


def upper_bound():
    m = LIMIT
    assert m == 823676 and len(COEFF) == 151
    floor = 0
    for idx, c in COEFF.items():
        a, b, *tail = idx
        assert all(type(x) is int and x >= 0 for x in idx)
        assert type(c) is int and c > 0 and a <= W and b <= N-W
        if len(tail) == 1:
            assert 0 < sum(idx) and tail[0] <= min(W-a, N-W-b)
        else:
            assert tail in ([0, 7], [1, 7])
            floor += c*guarantee(a, b, m)

    def score(r, j, t):
        return sum(c*kernel(idx, r, j, t) for idx, c in COEFF.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    cap = m*diag + m*(m-1)*max(values)
    assert len(values) == 161
    assert diag == 823675812751869946984895988691729888837632
    assert max(values) == 1533103414668651472007384204979470336
    assert floor - cap == 1416916762266436074678276329709923723116544
    assert floor > cap
    return m//2 - 1


if __name__ == "__main__":
    hi = upper_bound()
    assert hi == 411837
    words, own, pairs, minimum = lower_bound()
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W,
                         "size": M, "upper_bound": hi, "self_distances": own,
                         "unordered_distances": pairs, "min_external_neighbors": minimum,
                         "encoding": "base64-u24be-gc-rank-low13", "words": words},
                        separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
