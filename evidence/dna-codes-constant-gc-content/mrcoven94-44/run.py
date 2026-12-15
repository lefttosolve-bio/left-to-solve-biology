"""Exact certificates for the secondary GC,RC table entry (13,5,6)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N, D, W, M = 13, 5, 6, 7104
A = (317, 1490, 1787, 371, 831, 686, 32, 302, 1279, 1459, 59, 338, 1661)
B = (776, 1974, 1895, 721, 126, 805, 1280, 613, 2046, 1681, 1703, 566, 264)
TARGET = 1959
LETTERS = "ATCG"
COMP = str.maketrans("ACGT", "TGCA")


def rc(x):
    return x.translate(COMP)[::-1]


def reflect(s):
    return s ^ ((s & 31) << 6)


def sums(labels):
    assert len(labels) == N
    row = [0]
    for label in labels:
        assert type(label) is int and 0 <= label < 2048
        row += [x ^ label for x in row]
    assert len(row) == 1 << N
    assert all(reflect(x) == y for x, y in zip(labels, labels[::-1], strict=True))
    return row


def pair_counts(high, fibers, active):
    # For fixed ordered GC masks and a fixed low XOR, the first
    # low mask has 32 choices and determines the second uniquely.
    hist = [0]*(N+1)
    for g in active:
        for h in active:
            u = g ^ h
            vs = fibers[high[u]]
            assert len(vs) == 32
            for v in vs:
                d = (u | v).bit_count()
                assert (u == v == 0) or D <= d <= N
                hist[d] += 32
    assert hist[0] == 2*M and sum(hist) == (2*M)**2
    hist[0] = 0
    assert all(h % 2 == 0 for h in hist)
    pairs = [h//2 for h in hist]
    assert sum(pairs) == comb(2*M, 2) and pairs[D] and not any(pairs[:D])
    return pairs


def check_maximal(high, low, fibers, masks):
    # Each retained u occurs once for every suitable low displacement v.
    small = [x for x in range(1 << N) if x.bit_count() < D]
    bad = [[] for _ in range(2048)]
    valid = {}
    for u in small:
        if u.bit_count() % 2:
            continue
        valid[u] = int.from_bytes(bytes((g ^ u).bit_count() == W for g in masks),
                                  "little")
        for v in small:
            if 0 < (u | v).bit_count() < D:
                bad[high[u] ^ low[v]].append(u)
    assert not bad[0] and max(map(len, bad)) == 46  # no byte carries
    minimum = 256
    checked = 0
    for s in range(1, 2048):
        hits = sum(valid[u] for u in bad[s]).to_bytes(len(masks), "little")
        for g, n in zip(masks, hits, strict=True):
            if fibers[TARGET ^ high[g] ^ s]:
                checked += 32
                minimum = min(minimum, n)
    assert checked == comb(N, W)*(1 << N) - 2*M and minimum == 3


def lower_bound():
    assert (N, D, W, M) == (13, 5, 6, 7104) and M > 3974
    high, low = sums(A), sums(B)
    assert low[-1] == reflect(TARGET) ^ TARGET == 448
    # A nonzero syndrome functional gives a dual word on 13 positions.
    # Its support includes a position if it sees either of its labels.
    def dot(x, y):
        return (x & y).bit_count() & 1

    assert all(dot(49, a) == 1 for a in A)
    assert all(dot(49, b) == 0 for b in B) and dot(49, TARGET) == 0
    assert min(sum(dot(h, a) | dot(h, b) for a, b in zip(A, B, strict=True))
               for h in range(1, 2048)) == 5
    fibers = [[] for _ in range(2048)]
    for t, key in enumerate(low):
        fibers[key].append(t)
    assert sum(bool(row) for row in fibers) == 256
    assert all(len(row) in (0, 32) for row in fibers)
    masks = [g for g in range(1 << N) if g.bit_count() == W]
    active = [g for g in masks if fibers[TARGET ^ high[g]]]
    assert len(masks) == 1716 and len(active) == 444
    layer = set()
    for g in active:
        for t in fibers[high[g] ^ TARGET]:
            x = ''.join(LETTERS[2*((g >> i) & 1) + ((t >> i) & 1)]
                        for i in range(N))
            assert x not in layer
            layer.add(x)
    assert len(layer) == 2*M
    words = sorted(x for x in layer if x < rc(x))
    mates = [rc(x) for x in words]
    both = words + mates
    assert len(words) == M and len(set(both)) == len(both) == 2*M
    assert set(both) == layer
    for x in both:
        assert len(x) == 13 and set(x) <= set("ACGT")
        assert x.count("C") + x.count("G") == 6 and rc(rc(x)) == x
        g = sum((c in "CG") << i for i, c in enumerate(x))
        t = sum((c in "TG") << i for i, c in enumerate(x))
        assert high[g] ^ low[t] == TARGET
        assert all(LETTERS[2*((g >> i) & 1) + ((t >> i) & 1)] == c
                   for i, c in enumerate(x))
    own = [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        d = sum(a != b for a, b in zip(x, y, strict=True))
        assert D <= d <= N and d % 2 == 1
        own[d] += 1
    assert sum(own) == M and own[5]
    pairs = pair_counts(high, fibers, active)
    check_maximal(high, low, fibers, masks)
    return words, own, pairs


LIMIT = 45326
COEFF = {
    (0, 0, 2): 2288712038039906443988041728,
    (0, 0, 3): 416129461461801552714924032,
    (0, 0, 4): 51496020855897855132434432,
    (0, 0, 5): 5086026751199772598599680,
    (0, 1, 0): 301214368935210247678196711424,
    (0, 1, 1): 81908223187237966525696573440,
    (0, 1, 2): 12778369233256312930526298112,
    (0, 1, 3): 1614044735231713567599230976,
    (0, 1, 4): 199248392578536182990766080,
    (0, 1, 5): 29156431783087524135567360,
    (0, 1, 6): 7101265627672891103379456,
    (0, 2, 0): 324438299321601871535480504320,
    (0, 2, 1): 79650234450519034565150900224,
    (0, 2, 2): 11569859487217116720310255616,
    (0, 2, 3): 1338943223911719605800796160,
    (0, 2, 4): 129102039801160954334412800,
    (0, 3, 0): 406765978545117351881455173632,
    (0, 3, 1): 100553792507320451492814520320,
    (0, 3, 2): 15287749283240220752884006912,
    (0, 3, 3): 1928955783429243811831742464,
    (0, 3, 4): 193988430626149019630436352,
    (0, 5, 0): 281237502809052008449440743424,
    (0, 5, 1): 70309375702266458976917913600,
    (0, 6, 0): 623549004661114627619593125888,
    (0, 7, 0): 9237988356354857858421972008960,
    (1, 0, 0): 365240385638563618539406622720,
    (1, 0, 1): 96499556876101662459463467008,
    (1, 0, 2): 15053926444813108547520823296,
    (1, 0, 3): 1954580488139758603650203648,
    (1, 0, 4): 258970513161553802269032448,
    (1, 0, 5): 46319977353090914228109312,
    (1, 1, 0): 911342093504887225867921522688,
    (1, 1, 1): 192235456891024603166355226624,
    (1, 1, 2): 24650142103342749546935484416,
    (1, 1, 3): 2592684856522508383893323776,
    (1, 1, 4): 236406761799432553176760320,
    (1, 1, 5): 2507249930358930647547904,
    (1, 2, 0): 1068089234423541990599226818560,
    (1, 2, 1): 207258476678557896103549730816,
    (1, 2, 2): 24498851564262259324029501440,
    (1, 2, 3): 2405249327469248636746989568,
    (1, 2, 4): 206439558036444278492758016,
    (1, 3, 0): 1076644799278499537330760581120,
    (1, 3, 1): 183177745439570480787378667520,
    (1, 3, 2): 17445258804929247028053016576,
    (1, 3, 3): 1142218993324969560406753280,
    (1, 4, 0): 811596931221437682740013039616,
    (1, 4, 1): 82068162156236598057600286720,
    (1, 4, 3): 2027318661536236272416194560,
    (1, 5, 0): 764046991073432958357966159872,
    (1, 5, 2): 9616312451767001071747072000,
    (1, 6, 0): 1052638127993367722290776637440,
    (2, 0, 0): 448023940627091021421300678656,
    (2, 0, 1): 110224020209356234922880139264,
    (2, 0, 2): 15992760691134682773269250048,
    (2, 0, 3): 1714231175001362177839857664,
    (2, 1, 0): 1222665465091236141800741666816,
    (2, 1, 1): 245843390970686960620311412736,
    (2, 1, 2): 29774245850977113740385714176,
    (2, 1, 3): 2737261479341921210445332480,
    (2, 2, 0): 1167396564755193864791630282752,
    (2, 2, 1): 189563580354142017001160179712,
    (2, 2, 2): 16501221622411387582063575040,
    (2, 2, 3): 886380542910002148375789568,
    (2, 3, 0): 1006821872410057514193008984064,
    (2, 3, 1): 110961609397360505096864006144,
    (2, 3, 2): 1352073560291737934504132608,
    (2, 3, 4): 996293898030727985461460992,
    (2, 4, 0): 642009792704401991013675040768,
    (2, 4, 3): 17833605352900070210426372096,
    (2, 5, 0): 810267581044285339210304454656,
    (2, 5, 2): 64937185032428788166982369280,
    (2, 6, 0): 1617405888572504908472518705152,
    (2, 7, 0): 2665951923289571946132297220096,
    (3, 0, 0): 382507332061182647660491833344,
    (3, 0, 1): 106063651265059041746811355136,
    (3, 0, 2): 15890709147898824513430749184,
    (3, 1, 0): 1263943655389123769744966549504,
    (3, 1, 1): 234056995515548279026728566784,
    (3, 1, 2): 23404702895855856373792243712,
    (3, 2, 0): 1070096923370006632530469453824,
    (3, 2, 1): 118552861228321982132149813248,
    (3, 2, 3): 86699230975190022628573184,
    (3, 3, 0): 653292867550026628513688190976,
    (3, 3, 1): 2350640592838270432766328832,
    (3, 3, 3): 17559363950402338587024556032,
    (3, 4, 0): 683236205814745024402129158144,
    (3, 4, 2): 19879339177626251390904958976,
    (3, 4, 3): 38858122672480551059387842560,
    (3, 5, 0): 1044033526908156230942851072000,
    (3, 5, 2): 6495698566461425873659625472,
    (3, 6, 0): 4094710309457626546125827735552,
    (3, 7, 0): 6074302663881771750359251812352,
    (4, 0, 1): 20873636499527401778167414784,
    (4, 1, 0): 1258943059822025548158080122880,
    (4, 1, 1): 162582771379217332023265853440,
    (4, 2, 0): 837039354419249295574716907520,
    (4, 2, 2): 29406470009385821536901922816,
    (4, 3, 0): 588713813087217155555756867584,
    (4, 3, 2): 120325627021698323374944550912,
    (4, 4, 0): 1070016321174005101030977568768,
    (4, 5, 0): 3191784859150231034730471489536,
    (4, 5, 1): 530442134494053950150083084288,
    (4, 6, 0): 7367188297447773927014221742080,
    (4, 7, 0): 11104843073030696058161373118464,
    (5, 1, 0): 1111379980427261803336560541696,
    (5, 2, 0): 1222387241656216540459904794624,
    (5, 3, 0): 831993496309968166532906221568,
    (5, 4, 0): 3915147925619476404925439672320,
    (5, 5, 0): 6496901348353814746314882154496,
    (5, 6, 0): 12552202945743861849277815848960,
    (5, 7, 0): 40603335276206629443009876328448,
    (6, 0, 0): 7413298693367042427439003205632,
    (6, 4, 0): 1449793235014166871456413122560,
    (6, 5, 0): 6517961673812849722872739921920,
    (6, 6, 0): 42865576215492514114765097795584,
    (6, 7, 0): 58081809917058139347963074314240,
    (0, 5, 0, 1): 16173894413677252853628827336704,
    (0, 6, 0, 0): 42207675510922015969891066052608,
    (1, 1, 0, 6): 2154367392624628192745269231616,
    (1, 5, 0, 0): 17120261138784027573300112654336,
    (4, 2, 0, 0): 7382469549901538185359006892032,
    (5, 0, 0, 0): 143165468603329821540265832218624,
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
    assert m == 45326 and m % 2 == 0 and len(COEFF) == 123
    floor = 0
    for idx, c in COEFF.items():
        a, b, *tail = idx
        assert all(type(i) is int and i >= 0 for i in idx)
        assert type(c) is int and c > 0 and a <= W and b <= N-W
        assert sum(idx) > 0
        if len(tail) == 1:
            assert tail[0] <= min(W-a, N-W-b)
        else:
            p, q = tail
            assert p <= W-a and q <= N-W-b
            floor += c*collisions(idx, m)

    def score(r, j, t):
        return sum(c*kernel(idx, r, j, t) for idx, c in COEFF.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    cap = m*diag + m*(m-1)*max(values)
    assert len(values) == 146
    assert diag == 45324811895615144170367695414362112
    assert max(values) == 104864624294215521052991160320
    assert floor - cap == 58605101309269462864910089619243008
    assert floor > cap
    return m//2 - 1


if __name__ == "__main__":
    words, own, pairs = lower_bound()
    hi = upper_bound()
    assert hi == 22662
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W, "size": M, "upper_bound": hi,
                         "self_distances": own, "unordered_distances": pairs,
                         "words": words}, separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
