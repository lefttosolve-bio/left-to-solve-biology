"""Integer certificates for A4^(GC,RC)(18,9,9)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from functools import cache
from math import comb, perm

N, D, W, M = 18, 9, 9, 3200
L = (1 << 9) - 1
F = (1 << N) - 1
U, V = 438 * 513, 73 * 513
ORDER = (*range(9), *range(17, 8, -1))
COMP = str.maketrans("ACGT", "TGCA")


def rc(word):
    return word.translate(COMP)[::-1]


def rotate(x, i):
    return ((x << i) & L) | (x >> (9-i))


def generate():
    # Pack two 9-bit blocks in each plane. Rotate both blocks together.
    rows = []
    for a, b, c, d in [(9, 490, 0, 54), (0, 404, 9, 490)]:
        for i in range(6):
            rows.append((rotate(a, i) | (rotate(b, i) << 9),
                         rotate(c, i) | (rotate(d, i) << 9)))
    rows += [(F, 0), (0, F)]
    span = [(0, 0)]
    for a, b in rows:
        span += [(x ^ a, y ^ b) for x, y in span]

    def swap(x):
        return ((x & L) << 9) | (x >> 9)

    assert {(swap(x), swap(y)) for x, y in span} == set(span)
    assert len(set(span)) == len(span) == 1 << 14
    assert min((x | y).bit_count() for x, y in span[1:]) == D
    assert U ^ V == F and not U & V
    layer = set()
    masks = Counter()
    for x, y in span:
        # Exchange the planes in every third column, then flip a block.
        g = (x & U) ^ (y & V) ^ L
        t = (y & U) ^ (x & V)
        assert 0 <= g <= F and 0 <= t <= F and g.bit_count() % 2 == 1
        masks[g] += 1
        if g.bit_count() == W:
            layer.add(''.join("ATCG"[2*((g >> j) & 1) + ((t >> j) & 1)]
                              for j in ORDER))
    assert len(masks) == 4096 and set(masks.values()) == {4}
    assert sum(g.bit_count() == W for g in masks) == 1600
    return layer


def lower_bound():
    assert (N, D, W, M) == (18, 9, 9, 3200) and M > 2691 > 1459
    layer = generate()
    assert len(layer) == 2*M
    words = sorted(x for x in layer if x < rc(x))
    assert len(words) == M
    mates = list(map(rc, words))
    both = words + mates
    assert len(set(both)) == len(both) == 2*M and set(both) == layer
    own = [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        d = sum(a != b for a, b in zip(x, y, strict=True))
        assert D <= d <= N and d % 2 == 0
        own[d] += 1

    # Bit k in seen[j][c] records whether earlier word k has letter c at j.
    seen = [{c: 0 for c in "ACGT"} for _ in range(N)]
    hist = [0]*(N+1)
    for i, word in enumerate(both):
        assert len(word) == N and set(word) <= set("ACGT")
        assert word.count("C") + word.count("G") == W
        bit = 1 << i
        previous = bit - 1
        planes = [0]*N.bit_length()
        for j, c in enumerate(word):
            # Increment each earlier word's distance iff its letter differs.
            carry = previous ^ seen[j][c]
            seen[j][c] |= bit
            for k in range((j+1).bit_length()):
                old = planes[k]
                planes[k] = old ^ carry
                carry &= old
            assert not carry

        # Partition the i earlier words by their full binary distances.
        bins = [previous]
        for plane in planes:
            bins = [v & ~plane for v in bins] + [v & plane for v in bins]
        assert not any(bins[:D]) and not any(bins[N+1:])
        assert sum(v.bit_count() for v in bins) == i
        for d in range(D, N+1):
            hist[d] += bins[d].bit_count()
    assert sum(own) == M and sum(hist) == comb(2*M, 2)
    assert not any(hist[:D]) and hist[D] and own[D+1]
    return words, own, hist


COEFF = {
    (0, 0, 2): 813531145061876796230305398652928,
    (0, 0, 3): 69401821076198846365217916452864,
    (0, 0, 4): 3683243517614967265342949163008,
    (0, 0, 5): 152673892936577200527199174656,
    (0, 0, 6): 5209803872769443956042760192,
    (0, 0, 7): 125880609336507448835440640,
    (0, 0, 9): 1110669033231908241145856,
    (1, 0, 0): 108676352888930634609229987930177536,
    (1, 0, 1): 33628627912602915389515095557013504,
    (1, 0, 2): 3185222063318048135178168645451776,
    (1, 0, 3): 184058403292619848750036550680576,
    (1, 0, 4): 7922764467262919035855480815616,
    (1, 0, 5): 276597150655060500162126282752,
    (1, 0, 6): 8693296228922151646605082624,
    (1, 0, 7): 586777904409768697813532672,
    (1, 0, 8): 236438962299009376796540928,
    (1, 1, 0): 216696430497543037720325682704154624,
    (1, 1, 1): 28451527526695373777119032643682304,
    (1, 1, 2): 1905533462809658118501108595818496,
    (1, 1, 3): 86554277780834625479418461552640,
    (1, 1, 4): 2869097791776014478831620456448,
    (1, 1, 5): 61272548388513737081687638016,
    (1, 1, 7): 66349358830214669653770240,
    (1, 1, 8): 108982486408923992253530112,
    (2, 0, 0): 253379396366629691254547135397363712,
    (2, 0, 1): 43484854913772382783229414640451584,
    (2, 0, 2): 3290994260387243827887217550819328,
    (2, 0, 3): 156573350514133839355548654370816,
    (2, 0, 4): 5040750889912624765134469857280,
    (2, 0, 5): 87757973426808660687537045504,
    (2, 0, 7): 886015712172492703534153728,
    (2, 1, 0): 511134625457730694313286326594568192,
    (2, 1, 1): 56165092114623580316820494497087488,
    (2, 1, 2): 3150924747287774700167242142711808,
    (2, 1, 3): 113076677140180075851539057475584,
    (2, 1, 4): 2365936927189811182692154212352,
    (2, 2, 0): 244633310987121360249247369474867200,
    (2, 2, 1): 22374117904149818979084028287647744,
    (2, 2, 2): 990453529859038320414934427500544,
    (2, 2, 3): 23025205905730056210248460402688,
    (2, 2, 6): 4722144277823911526188187648,
    (3, 0, 0): 239798053442517528720927159830446080,
    (3, 0, 1): 36714781372392944117888183391223808,
    (3, 0, 2): 2409960509948908125907114522574848,
    (3, 0, 3): 86978668780234246281219096444928,
    (3, 0, 4): 1276716415470558593912177426432,
    (3, 1, 0): 391638554035078898078154559615664128,
    (3, 1, 1): 36774278538500418824223620513923072,
    (3, 1, 2): 1634809328351123310910304849756160,
    (3, 1, 3): 35884643890087515579517360930816,
    (3, 1, 5): 43121238711059847006570676224,
    (3, 2, 0): 338847432882663427170688366723203072,
    (3, 2, 1): 23955808942883923255961218124349440,
    (3, 2, 2): 653383990607534945936778559750144,
    (3, 2, 5): 124390243992330440083769393152,
    (3, 3, 0): 94687041363898339040387262022942720,
    (3, 3, 1): 3945293390162436942264160487473152,
    (3, 3, 4): 365304943533559940656490610688,
    (4, 0, 0): 71853576610562462474275252454031360,
    (4, 0, 1): 16363561235323510737347945240199168,
    (4, 0, 2): 843088635681311564339339151278080,
    (4, 1, 0): 180195251923477982300206507575214080,
    (4, 1, 1): 13409437433265715380437347265937408,
    (4, 1, 2): 331474213128602607399067275231232,
    (4, 1, 4): 1559097128939050770116298932224,
    (4, 2, 0): 120388980198416127419484209688870912,
    (4, 2, 1): 4815559207936645696298550783115264,
    (4, 3, 0): 60130152843015116351538093973569536,
    (4, 3, 3): 14618299073574684507971499589632,
    (4, 3, 5): 521130290149045531504361340928,
    (4, 4, 2): 82705989510040002310013542465536,
    (4, 4, 5): 2297388597501111175278153957376,
    (5, 0, 0): 862617229600895681868768827408384,
    (5, 0, 1): 6520932247311745820841210797883392,
    (5, 0, 3): 3161436698671550244926452137984,
    (5, 1, 0): 16558445885177470482390692355112960,
    (5, 1, 3): 1956481381125552622184045740032,
    (5, 2, 0): 16226126914501441283076382976376832,
    (5, 2, 2): 235082625252340181411642153631744,
    (5, 3, 2): 330611393675933102342974220533760,
    (5, 5, 3): 38007211098597274630516283277312,
    (6, 1, 1): 2682101793955535155093974588325888,
    (6, 2, 1): 5341649070665911921157736052555776,
    (6, 6, 1): 254899205715954972302828040617984,
    (6, 6, 3): 1447940039071600675463149154992128,
    (7, 0, 0): 41880287449072629920878413018562560,
    (7, 0, 1): 20070932136741542105072726542647296,
    (7, 1, 0): 12857373791205456572981793641201664,
    (7, 2, 0): 48523951610972889968818084527472640,
    (7, 6, 0): 41083118221305001167903991588192256,
    (8, 8, 0): 279586982738071585591604107649482752,
    (9, 0, 0): 6687468298452021777371303514847838208,
    (9, 9, 0): 16636258969606080391582161496726044672,
    (5, 2, 0, 0): 2620174726813185495313628749931479040,
}
LIMIT = 110144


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
    assert m % 2 == 0 and m == 110144 and len(COEFF) == 94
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
    assert len(values) == 290
    assert diag == 110143709766877719081680839275455314919424
    assert max(values) == 265394045160943801564389112283136000
    assert floor - cap == 61198953676651568379452317946952825176064
    assert floor > cap
    return m//2 - 1


if __name__ == "__main__":
    words, own, pairs = lower_bound()
    hi = upper_bound()
    assert hi == 55071
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W, "size": M,
                         "self_distances": own, "unordered_distances": pairs,
                         "words": words}, separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
