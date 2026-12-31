"""Integer certificates for A4^(GC,RC)(14,5,7)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N, D, W, M = 14, 5, 7, 27456
A = (1336, 2020, 869, 1644, 1377, 831, 877, 45, 1279, 1313, 1388, 549, 1764, 824)
B = (656, 1731, 1438, 966, 604, 1300, 591, 399, 20, 1372, 582, 542, 1539, 1680)
TARGET = 44
LETTERS = "ATCG"
COMP = str.maketrans("ACGT", "TGCA")


def checks(labels):
    assert len(labels) == N
    values = [0]
    for label in labels:
        assert 0 < label < 2048
        values += [x ^ label for x in values]
    assert len(values) == 1 << N
    return values


def transform(s):
    return s ^ ((s & 31) << 6)


def pair_counts(high, fibers):
    # Count ordered pairs by their exact two XOR differences.
    counts = [0]*(N+1)
    tested = 0
    for u, key in enumerate(high):
        if not fibers[key]:
            continue
        r, odd = divmod(u.bit_count(), 2)
        assert not odd
        # A starting GC mask must select half the bits in u.
        starts = comb(2*r, r)*comb(N-2*r, W-r)*16
        for v in fibers[key]:
            d = (u | v).bit_count()
            assert (u == v == 0) or D <= d <= N
            counts[d] += starts
            tested += 1
    assert tested == 1 << 17
    assert counts[0] == 2*M and sum(counts) == (2*M)**2
    counts[0] = 0
    assert all(c % 2 == 0 for c in counts)
    pairs = [c//2 for c in counts]
    assert sum(pairs) == comb(2*M, 2) and not any(pairs[:D]) and pairs[D]
    return pairs


def check_maximal(high, low, masks):
    # For every nonzero residual checksum and every GC mask, count
    # neighbors at distances 1..4. One byte per mask, without carries.
    small = [x for x in range(1 << N) if x.bit_count() < D]
    rows = {s: [] for s in set(low)}
    for u in small:
        if u.bit_count() % 2:
            continue
        for v in small:
            if 0 < (u | v).bit_count() < D:
                rows[high[u] ^ low[v]].append(u)
    assert not rows.pop(0) and len(rows) == 1023
    assert max(map(len, rows.values())) == 56 < 256
    valid = {u: int.from_bytes(bytes((g ^ u).bit_count() == W for g in masks),
                               "little")
             for u in small if u.bit_count() % 2 == 0}
    minimum = min(min(sum(valid[u] for u in row).to_bytes(len(masks), "little"))
                  for row in rows.values())
    assert minimum == 9
    return minimum


def lower_bound():
    assert (N, D, W, M) == (14, 5, 7, 27456) and M > 11878
    high, low = checks(A), checks(B)
    assert all(transform(x) == y for labels in (A, B)
               for x, y in zip(labels, reversed(labels), strict=True))
    assert low[-1] == transform(TARGET) ^ TARGET == 768
    assert all(x & 32 for x in A) and TARGET & 32
    fibers = [[] for _ in range(2048)]
    for t, key in enumerate(low):
        fibers[key].append(t)
    assert all(len(row) == (0 if k & 32 else 16)
               for k, row in enumerate(fibers))
    masks = [g for g in range(1 << N) if g.bit_count() == W]
    assert len(masks) == comb(N, W) == 3432

    layer = set()
    for g in masks:
        row = fibers[high[g] ^ TARGET]
        assert len(row) == 16
        for t in row:
            word = ''.join(LETTERS[2*((g >> i) & 1) + ((t >> i) & 1)]
                           for i in range(N))
            assert word not in layer
            layer.add(word)
    assert len(layer) == 2*M

    def rc(word):
        return word.translate(COMP)[::-1]

    words = sorted(x for x in layer if x < rc(x))
    mates = [rc(x) for x in words]
    both = words + mates
    assert len(words) == M and len(both) == len(set(both)) == 2*M
    assert set(both) == layer
    for x in both:
        assert len(x) == N and set(x) <= set("ACGT")
        assert x.count("C") + x.count("G") == W
        assert rc(rc(x)) == x
        g = sum((c in "CG") << i for i, c in enumerate(x))
        t = sum((c in "TG") << i for i, c in enumerate(x))
        assert high[g] ^ low[t] == TARGET
        assert all(LETTERS[2*((g >> i) & 1) + ((t >> i) & 1)] == c
                   for i, c in enumerate(x))
    own = [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        d = sum(c != e for c, e in zip(x, y, strict=True))
        assert D <= d <= N and d % 2 == 0
        own[d] += 1
    assert sum(own) == M
    return words, own, pair_counts(high, fibers), check_maximal(high, low, masks)


COEFF = {
    (0, 0, 2): 1122683750353120429107057560387584,
    (0, 0, 3): 194598516727873826287025536368640,
    (0, 0, 4): 23219141200484918979213169524736,
    (0, 0, 5): 2432481459098418043513215123456,
    (0, 0, 6): 225229764731334863291513044992,
    (1, 0, 0): 279568668878289289804179781560827904,
    (1, 0, 1): 75830441416914431766463618188574720,
    (1, 0, 2): 11551645148227294881728911518990336,
    (1, 0, 3): 1402110949886947876230121916465152,
    (1, 0, 4): 163591901239188904606957819658240,
    (1, 0, 5): 21955113909314275708847425323008,
    (1, 0, 6): 4676436954258775444172700647424,
    (1, 1, 0): 411145728470667005640592779204624384,
    (1, 1, 1): 83926349438506866611909000630894592,
    (1, 1, 2): 10406302722582100109058407573487616,
    (1, 1, 3): 1076263063179746763058310524436480,
    (1, 1, 4): 107815224488081529152320783253504,
    (1, 1, 5): 11381147234886518502417909153792,
    (1, 1, 6): 1292153054957270125002457350144,
    (2, 0, 0): 507840842510442101559541822906171392,
    (2, 0, 1): 117569813881897106229840663132766208,
    (2, 0, 2): 16100131250294861879210374500188160,
    (2, 0, 3): 1754681342726340471061342572249088,
    (2, 0, 4): 160292002655129683351390797168640,
    (2, 1, 0): 1267066460143450529278433596385787904,
    (2, 1, 1): 241080243046299959865259317287452672,
    (2, 1, 2): 27688351786457717442496141075677184,
    (2, 1, 3): 2604615983348884829754274428747776,
    (2, 1, 4): 212584475103260212154159205449728,
    (2, 2, 0): 852299056466803009674286789612797952,
    (2, 2, 1): 147020940093425510765991919156723712,
    (2, 2, 2): 14728623193453709602744841871032320,
    (2, 2, 3): 1154128007836377970319404841304064,
    (2, 2, 4): 75460833104049413624111086698496,
    (3, 0, 0): 726389670609829431426111079115128832,
    (3, 0, 1): 169072464205756386327861850756087808,
    (3, 0, 2): 23578531665350037990043268694409216,
    (3, 0, 3): 2492994515314353932468067837673472,
    (3, 0, 4): 33725759883560314839980593643520,
    (3, 1, 0): 1563264818804904440776532231163215872,
    (3, 1, 1): 279310682693048640274146376890187776,
    (3, 1, 2): 28989857953617091095693433361137664,
    (3, 1, 3): 2202835835133661477900172545490944,
    (3, 2, 0): 1855631847203792347961758795299815424,
    (3, 2, 1): 269646796165682505979758654120787968,
    (3, 2, 2): 17783216767404674511673408710770688,
    (3, 2, 3): 177198477533252105224740405248000,
    (3, 3, 0): 903509320851349685877227146497228800,
    (3, 3, 1): 94115554255348956356784617276047360,
    (3, 3, 4): 1045728380614987843516319896961024,
    (4, 0, 0): 645189539922605520838549411830169600,
    (4, 0, 1): 158407044845414566601268353837301760,
    (4, 0, 2): 21679829546836802155460860326182912,
    (4, 1, 0): 1568582473337117068686754626381283328,
    (4, 1, 1): 224412797432042842097098180865818624,
    (4, 1, 2): 12531463987535231269991340675432448,
    (4, 2, 0): 1718496692479583923923387912946712576,
    (4, 2, 1): 162766247114828289902188181260861440,
    (4, 2, 3): 7044457456836938221452670120493056,
    (4, 3, 0): 1568328830789260251242228636641656832,
    (4, 3, 1): 75288699385383321864201366644195328,
    (4, 3, 3): 24742514897800324005090154728390656,
    (4, 4, 0): 752924434042788994523130324032946176,
    (4, 4, 3): 20914567612299691730261387652366336,
    (5, 0, 0): 605991826920876636149772894540398592,
    (5, 0, 1): 144773951763528089012190266915815424,
    (5, 1, 0): 1213928182901220607990856566731440128,
    (5, 2, 0): 1432168783216454675670353485003489280,
    (5, 2, 2): 95233857344838947612297778115379200,
    (5, 3, 0): 1500972405527398520830131173360402432,
    (5, 3, 2): 126706521313344096570129006599340032,
    (5, 4, 0): 2200159608345947746933624120694276096,
    (5, 4, 1): 47146954695060271882207355731968000,
    (5, 5, 0): 2526126769865221495207916500923973632,
    (5, 5, 1): 380556881118707468172108060671606784,
    (6, 0, 1): 9443576962916152977060788493615104,
    (6, 2, 0): 198467576969920506093939249490427904,
    (6, 3, 0): 1812923812327186382538860835603742720,
    (6, 4, 0): 5037256903636502655936226591193956352,
    (6, 5, 0): 9588673304579703825180732817902927872,
    (6, 6, 0): 9882857339028480586034627917553598464,
    (6, 6, 1): 2056307697784188145900633215366856704,
    (7, 0, 0): 8961572321035336445036086748646473728,
    (7, 2, 0): 511170138424795990228433264885891072,
    (7, 4, 0): 2875795353562636290814689175855431680,
    (7, 5, 0): 971763834192539977397719757475545088,
    (7, 6, 0): 72372404048061900373030262797313769472,
    (7, 7, 0): 4197496708773409334360584512597917696,
    (5, 2, 0, 0): 25403849852145636040953918559470223360,
    (6, 0, 0, 0): 73355192284989572819420868224869203968,
}
LIMIT = 161954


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
    assert m % 2 == 0 and m == 161954 and len(COEFF) == 90
    floor = 0
    for idx, c in COEFF.items():
        a, b, *tail = idx
        assert all(type(i) is int for i in idx)
        assert type(c) is int and c > 0 and 0 <= b <= a <= W
        if len(tail) == 1:
            assert 0 <= tail[0] <= W-a and sum(idx) > 0
        else:
            p, q = tail
            assert 0 <= p <= W-a and 0 <= q <= W-b
            floor += 2*c*collisions(idx, m)

    def score(r, j, t):
        return sum(c*(kernel(idx, r, j, t) + kernel(idx, r, t, j))
                   for idx, c in COEFF.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(W-r+1) if 2*r+j+t >= D]
    cap = m*diag + m*(m-1)*max(values)
    assert len(values) == 182
    assert diag == 161953597871768555654389935662671784312832
    assert max(values) == 112023425872205126269592739344547840
    assert floor - cap == 83268424700793473486453542694080321945600
    assert floor > cap
    return m//2 - 1


if __name__ == "__main__":
    words, own, pairs, minimum = lower_bound()
    hi = upper_bound()
    assert hi == 80976
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W, "size": M,
                         "self_distances": own, "unordered_distances": pairs,
                         "min_external_neighbors": minimum, "words": words},
                        separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
