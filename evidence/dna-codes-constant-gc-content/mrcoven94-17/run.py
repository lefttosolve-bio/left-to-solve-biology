"""Certified bounds for A_4^(GC,RC)(16,5,8). Python 3.12, no inputs."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from functools import cache
from itertools import combinations, product
from math import comb, perm

N, D, W = 16, 5, 8
M = 211328
LIMIT = 1 << N
FULL = LIMIT - 1
LETTERS = b"ATCG"
COMP = bytes.maketrans(b"ACGT", b"TGCA")
A = (1276, 3339, 1207, 4066, 2963, 2973, 1159, 3743,
     287, 1799, 1309, 531, 3810, 3895, 2187, 2812)
B = (3224, 2598, 530, 3598, 682, 3892, 950, 432,
     2480, 2230, 1332, 1962, 2318, 2834, 2342, 152)
TARGET = 26


def checks(labels):
    result = [0]
    for label in labels:
        result.extend([x ^ label for x in result])
    assert len(result) == LIMIT
    return result


def short_errors(high, low):
    # All differences of support 1 through 4, including odd GC changes.
    tested = 0
    for weight in range(1, D):
        for pos in combinations(range(N), weight):
            for values in product((1, 2, 3), repeat=weight):
                u = v = 0
                for i, value in zip(pos, values, strict=True):
                    if value & 2:
                        u |= 1 << i
                    if value & 1:
                        v |= 1 << i
                assert (u | v).bit_count() == weight
                assert high[u] ^ low[v]
                tested += 1
    assert tested == sum(comb(N, i)*3**i for i in range(1, D)) == 163668


def histogram(masks, high, blocks):
    # Count every ordered GC pair directly, grouped by its XOR.
    counts = [0]*LIMIT
    for g in masks:
        for h in masks:
            counts[g ^ h] += 1
    assert sum(counts) == len(masks)**2
    bins = [0]*(N+1)
    for u, count in enumerate(counts):
        if not count:
            continue
        # For each v with B(v)=A(u), each of the 128 first low masks
        # determines exactly one second mask, by XOR with v.
        row = blocks[high[u]]
        assert len(row) == 128
        for v in row:
            bins[(u | v).bit_count()] += count*128
    assert sum(bins) == (2*M)**2
    assert all(n >= 0 and n % 2 == 0 for n in bins)
    assert bins[:D] == [2*M] + [0]*(D-1) and bins[D] > 0
    return bins


def lower_bound():
    assert (N, D, W) == (16, 5, 8) and len(A) == len(B) == N
    assert len(LETTERS) == 4 and set(LETTERS) == set(b"ACGT")
    assert all((x in b"GC") == bool(i & 2) and COMP[x] == LETTERS[i ^ 1]
               for i, x in enumerate(LETTERS))
    for x in LETTERS:
        for y in LETTERS:
            assert (x != y) == (COMP[x] != COMP[y])
    assert all(0 < x < 4096 for x in A + B) and 0 <= TARGET < 4096
    high, low = checks(A), checks(B)
    short_errors(high, low)
    blocks = [[] for _ in range(4096)]
    for t, k in enumerate(low):
        blocks[k].append(t)
    assert sum(bool(row) for row in blocks) == 512
    assert all(len(row) in (0, 128) for row in blocks)
    masks = [g for g in range(LIMIT)
             if g.bit_count() == W and blocks[high[g] ^ TARGET]]
    assert len(masks) == 3302
    rev = [int(f"{x:016b}"[::-1], 2) for x in range(LIMIT)]
    assert all(rev[rev[x]] == x for x in range(LIMIT))

    # Cache every eight-letter half to avoid repeated letter conversions.
    halves = [bytes(LETTERS[2*((g >> i) & 1) + ((t >> i) & 1)] for i in range(8))
              for g in range(256) for t in range(256)]

    def word(g, t):
        return halves[256*(g & 255) + (t & 255)] + halves[256*(g >> 8) + (t >> 8)]

    # Visit the doubled code in strictly increasing (g,t) order.
    columns = [bytearray() for _ in range(N)]
    self_bins = [0]*(N+1)
    previous = -1
    count = 0
    for g in masks:
        h = rev[g]
        for t in blocks[high[g] ^ TARGET]:
            key = (g << N) | t
            assert key > previous
            previous = key
            count += 1
            x = word(g, t)
            assert len(x) == N and not x.strip(LETTERS)
            assert x.count(b"G") + x.count(b"C") == W
            assert high[g] ^ low[t] == TARGET
            k = FULL ^ rev[t]
            assert h.bit_count() == W and high[h] ^ low[k] == TARGET
            assert FULL ^ rev[k] == t
            assert x.translate(COMP)[::-1] == word(h, k)
            dist = ((g ^ h) | (t ^ k)).bit_count()
            assert dist >= D
            if key < ((h << N) | k):
                self_bins[dist] += 1
                for column, c in zip(columns, x, strict=True):
                    column.append(c)
    assert count == 2*M and sum(self_bins) == M
    assert M > 55376  # Both comparison tables at length 16 and distance five.
    packed = []
    for column in columns:
        assert len(column) == M
        data = base64.b64encode(zlib.compress(column, 9))
        assert zlib.decompress(base64.b64decode(data, validate=True)) == column
        packed.append(data.decode("ascii"))
    return packed, self_bins, histogram(masks, high, blocks)


DUAL = {
    (0, 0): [0, 0, 52441166665803175257600, 6869678481878289595200, 617228602156826909568, 49474780967366291952, 3957808446471930872, 308087502431973446, 0],
    (1, 0): [7084615390818834871296000, 3038520628849330897574400, 451499228239478126630400, 46788557310897558134400, 4376422676503977806448, 445248799880865324384, 60963648979724529238, 15760284922295796672],
    (1, 1): [13880167815166837380403200, 3402829364974491389760000, 430744680415066090694400, 41779287844590808272384, 3791333168543321988444, 379534753889316702068, 51950775319945210776, 13743565296269139532],
    (2, 0): [22581543154790846590156800, 5656522325034889650585600, 712294083419451901401600, 68023303562631259199520, 6069390579238409632896, 606728391077164850724, 91549258557008048264],
    (2, 1): [47855023647576272521228800, 10242803612476485691315200, 1212630712294064649776640, 113125344582195209130336, 9968889014861513805744, 954604983133576316032, 118484633971689452262],
    (2, 2): [31632722057225379123072000, 6211900563287225596876800, 686035346220927322032384, 59518025289490697717760, 4732079317924664527744, 350412864220853246772, 0],
    (3, 0): [47859548507611469972582400, 9771817583049477368474880, 1108975053348185031302400, 100269389841937910172000, 9014237953502209689456, 1110371761812770220888],
    (3, 1): [75631971064293469014739200, 14658298390266233932143360, 1606643465773613038806240, 136850545207357761476736, 9779865633986465630592, 0],
    (3, 2): [80719771214474168113728000, 14267592262884692043060480, 1387925325947508336922752, 99199152743812232196960, 5410892698358599590456, 0],
    (3, 3): [41202345576680445267187200, 6070047997985603486940672, 404402163159661104716928, 7299767290274072677008, 0, 1731447822633204051612],
    (4, 0): [79178615436673244040192000, 13445083740206925345369600, 1198158875581567345608960, 65680575411081493932480, 0],
    (4, 1): [112982117947885137556039680, 19860388687525889398901760, 1925350185950514539976960, 127962124104201050591424, 0],
    (4, 2): [97131956240072070470983680, 14143500783633105304842240, 888362489849880626360064, 0, 0],
    (4, 3): [82665321532941731240816640, 8473175113239973825906176, 0, 0, 89697261318095565560160],
    (4, 4): [38094030401749585317568512, 2415215254120399601558784, 0, 269581472951929709166720, 269459050702518956044800],
    (5, 0): [105679682425683502695014400, 11742186936187055854598400, 0, 0],
    (5, 1): [154340283274334105238259200, 22439563781326324508908800, 1322660854377855981705600, 0],
    (5, 2): [112345392461266150959052800, 11081266064852505930316800, 0, 350388829933155488494080],
    (5, 3): [85747650061073070670041600, 4233124382408852693310720, 0, 1323598072760927678612160],
    (5, 4): [77498433778834568643978240, 0, 0, 2152734271634293573443840],
    (5, 5): [59473769254666003289894400, 2452721809532088419481600, 0, 1038868693579922430974400],
    (6, 0): [93633381499209475482316800, 0, 8882668699712034734188800],
    (6, 1): [183652151171260856146675200, 13622023718300810435270400, 0],
    (6, 2): [115511344850470265611776000, 0, 3413177861896837198886400],
    (6, 3): [99731394583672553372851200, 0, 7358165428596265258392960],
    (6, 4): [129164056298057614406215680, 0, 0],
    (6, 5): [303697811176312602796531200, 43633438719563747097388800, 0],
    (6, 6): [347154961856724865399219200, 70643233426924014548716800, 0],
    (7, 0): [305252372661712140123648000, 495159237396681838086758400],
    (7, 1): [183544744118757971886316800, 0],
    (7, 2): [122598213464707293916915200, 0],
    (7, 3): [190463163030411261365088000, 0],
    (7, 4): [388197321050778781200906240, 0],
    (7, 5): [714742959290900946452121600, 0],
    (7, 6): [1751020004258271310992422400, 579862198272584646908697600],
    (7, 7): [2343780784640559423800793600, 1465588718190445910227084800],
    (8, 1): [4456433136570136542984038400],
    (8, 2): [1279104292758533001739776000],
    (8, 4): [1239857759674804216504320],
    (8, 5): [2020857813431464309818163200],
    (8, 6): [4163232746150269355579904000],
    (8, 7): [16115215953465943934351155200],
    (8, 8): [4469284638971351672120524800],
}
CELLS = {
    (2, 1, 0, 7): 158067486335097625905561600,
    (4, 4, 0, 0): 158701793238374938994589696,
    (6, 0, 1, 0): 1114437494278379453714380800,
    (7, 0, 0, 0): 72226220539192563237030604800,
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
    # Exclude a doubled code of this size.
    m = 1893768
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
        coeff[idx] = v

    def score(r, j, t):
        return sum(c*(kernel(idx, r, j, t) + kernel(idx, r, t, j)) for idx, c in coeff.items())

    # r changes of class each way, j GC mismatches and t AT mismatches.
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    cap = m*score(0, 0, 0) + m*(m-1)*max(values)
    floor = 2*sum(coeff[idx]*collisions(idx, m) for idx in CELLS)
    assert score(0, 0, 0) == 61574054175778032832970273587200
    assert max(values) == 8912830186598022036172800
    assert floor - cap == 34826234699952269248383184896000
    assert len(values) == 263
    assert floor > cap
    assert m % 2 == 0
    return (m >> 1) - 1


if __name__ == "__main__":
    words, mates, distances = lower_bound()
    upper = upper_bound()
    assert upper == 946883
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W, "size": M,
                         "doubled_ordered_histogram": distances,
                         "self_distance_histogram": mates,
                         "encoding": "ASCII columns, zlib then base64",
                         "words": words}, separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(upper)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
