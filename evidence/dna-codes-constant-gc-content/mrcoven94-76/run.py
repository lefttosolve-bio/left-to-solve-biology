"""Integer verifier for ordinary constant-GC codes, n=16, d=5, w=8."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from functools import cache
from itertools import combinations, product
from math import comb, perm

N, D, W = 16, 5, 8
M = 430080
TARGET = 1536
A = (2070, 3544, 2304, 2213, 2538, 3039, 3849, 3509,
     3162, 3026, 2618, 3072, 2059, 2560, 3866, 2048)
B = (1, 2, 4, 8, 16, 32, 64, 128, 57, 114, 228, 241, 219, 143, 39, 78)


def syndromes(labels):
    values = [0]
    for x in labels:
        values += [y ^ x for y in values]
    assert len(values) == 1 << N
    return values


def check_small_errors():
    # A nonzero difference on <=4 coordinates can be split into
    # two different errors, each with at most two affected letters.
    seen = set()
    for weight in range(3):
        for pos in combinations(range(N), weight):
            for errors in product(*[(A[i], B[i], A[i] ^ B[i]) for i in pos]):
                s = 0
                for x in errors:
                    s ^= x
                assert s not in seen
                seen.add(s)
    assert len(seen) == 1 + 3*N + 9*comb(N, 2) == 1129


def all_distances(masks, high, blocks):
    counts = [0] * (1 << N)
    for g in masks:
        for h in masks:
            counts[g ^ h] += 1
    assert sum(counts) == len(masks)**2
    bins = [0] * (N+1)
    for u, multiplicity in enumerate(counts):
        if multiplicity:
            assert 0 <= high[u] < 256
            for v in blocks[high[u]]:
                # Each first low mask t pairs with exactly t XOR v.
                d = (u | v).bit_count()
                assert (u == v == 0) or D <= d <= N
                bins[d] += multiplicity * 256
    assert bins[0] == M and sum(bins) == M*M
    assert bins[1:D] == [0]*(D-1) and bins[D] > 0
    assert all(x % 2 == 0 for x in bins[1:])
    pairs = [0] + [x//2 for x in bins[1:]]
    assert sum(pairs) == comb(M, 2)
    return pairs


def lower_bound():
    assert (N, D, W) == (16, 5, 8) and len(A) == len(B) == N
    assert all(0 < x < 4096 for x in A) and all(0 < x < 256 for x in B)
    assert 0 <= TARGET < 4096
    check_small_errors()
    high, low = syndromes(A), syndromes(B)
    blocks = [[] for _ in range(256)]
    for t, s in enumerate(low):
        blocks[s].append(t)
    assert all(len(row) == 256 for row in blocks)
    masks = [g for g, s in enumerate(high) if g.bit_count() == W and (s ^ TARGET) < 256]
    assert len(masks) == 1680 and 256*len(masks) == M > max(414720, 2*211328, 2*55376)

    # Build and round-trip each literal ASCII column. One piece covers
    # the 256 low masks in a block, in increasing order.
    columns, packed = [], []
    for i in range(N):
        at = [bytes(b"AT"[(t >> i) & 1] for t in row) for row in blocks]
        gc = [row.translate(bytes.maketrans(b"AT", b"CG")) for row in at]
        column = b"".join((gc if (g >> i) & 1 else at)[high[g] ^ TARGET]
                          for g in masks)
        encoded = base64.b64encode(zlib.compress(column, 6)).decode("ascii")
        decoded = zlib.decompress(base64.b64decode(encoded, validate=True))
        assert column == decoded and len(decoded) == M
        columns.append(decoded)
        packed.append(encoded)

    # Decode the actual emitted rows back to (g,t) in two eight-letter
    # halves. Strictly increasing keys certify distinctness without a set.
    halves = {}
    for x in product(b"ATCG", repeat=8):
        g = sum((c in b"GC") << i for i, c in enumerate(x))
        t = sum((c in b"TG") << i for i, c in enumerate(x))
        halves[bytes(x)] = (g << 16) | t
    assert len(halves) == len(set(halves.values())) == 65536
    previous = -1
    rows = zip(*columns, strict=True)
    for g in masks:
        for t in blocks[high[g] ^ TARGET]:
            word = bytes(next(rows))
            assert len(word) == 16 and not word.strip(b"ACGT")
            assert word.count(b"C") + word.count(b"G") == 8
            key = halves[word[:8]] | (halves[word[8:]] << 8)
            assert key == ((g << 16) | t) and key > previous
            assert high[g] ^ low[t] == TARGET
            previous = key
    assert next(rows, None) is None
    return packed, all_distances(masks, high, blocks)


def projection_bound():
    # Keep B fixed. Let A vary, with three arbitrary binary labels per
    # position in addition to the overall GC parity check. Assume the
    # parent has distance >= 5. Positions of one label form a group.
    reserved = {0, *B, *(a ^ b for a, b in combinations(B, 2))}
    assert len(reserved) == 137
    used = sum(1 << s for s in reserved)
    groups = [[] for _ in range(6)]

    def extend(start, mask, columns, pairs):
        size = len(columns) // 2
        groups[size].append((mask, columns, pairs))
        if size == 5:
            return
        for i in range(start, N):
            # The two high-changing errors are interchangeable. Translate
            # the entire group to put its first pair at 0,B[first].
            first = (mask & -mask).bit_length() - 1
            for x in range(256 if size else 1):
                y = x ^ B[i]
                if x > y or (size == 1 and x > min(x ^ B[first], y ^ B[first])):
                    continue
                new = pairs
                for z in columns:
                    bits = (1 << (z ^ x)) | (1 << (z ^ y))
                    if bits & (used | new):
                        break
                    new |= bits
                else:
                    extend(i+1, mask | (1 << i), columns + (x, y), new)

    extend(0, 0, (), 0)
    sizes = list(map(len, groups))
    assert sizes == [1, 16, 408, 392, 2, 0]

    def compatible(x, y):
        return not (x[0] & y[0] or x[2] & y[2])

    assert not compatible(*groups[4])
    # Up to translation of all labels take a largest group at label 0.
    # Fourier inversion on the three label bits counts each weight-8 slice.
    best, exceptions = 0, []
    for rest in product(range(4), repeat=7):
        counts = (16 - sum(rest),) + rest
        if not max(rest) <= counts[0] <= 4:
            continue
        vals = []
        for j in range(8):
            n = sum(counts[i] for i in range(8) if (i & j).bit_count() & 1)
            vals.append(kraw(16, 8, n))
        if sum(map(abs, vals)) <= 8*1680:
            continue
        peak = max(sum(-v if (j & s).bit_count() & 1 else v
                       for j, v in enumerate(vals)) for s in range(8))
        best = max(best, peak)
        if peak > 8*1680:
            labels = [i for i, count in enumerate(counts) if count == 3]
            assert sorted(counts) == [1]*4 + [3]*4
            a, b, c, d = labels
            assert a ^ b ^ c ^ d == 0
            exceptions.append(counts)
    assert best == 8*1686 and len(exceptions) == 7

    # Four triples with labels summing to zero must avoid a four-error
    # cancellation after their arbitrary individual translations.
    tri = groups[3]
    adj = [{j for j in range(i) if compatible(x, tri[j])}
           for i, x in enumerate(tri)]
    cases = 0
    for i, row in enumerate(adj):
        for j in row:
            common = row & adj[j]
            for k in common:
                for h in common & adj[k]:
                    sums = {0}
                    for idx in (i, j, k, h):
                        sums = {v ^ x for v in sums for x in tri[idx][1]}
                    assert len(sums) == 256
                    cases += 1
    assert cases == 84
    return dict(group_counts=sizes, exceptional_patterns=len(exceptions),
                four_triples=cases, max_size=1680*256)


COEFF = {
    (0, 0, 2): 17033527308795240,
    (0, 0, 3): 2231354934748350,
    (0, 0, 4): 200483340075279,
    (0, 0, 5): 16070009236721,
    (0, 0, 6): 1285544211584,
    (0, 0, 7): 100070559445,
    (0, 1, 0): 1108696918990008320,
    (0, 1, 1): 483002284779890624,
    (0, 1, 2): 71723372060472008,
    (0, 1, 3): 7390969771796665,
    (0, 1, 4): 683746739314956,
    (0, 1, 5): 68259478049275,
    (0, 1, 6): 9075534739090,
    (0, 1, 7): 2264804556729,
    (0, 2, 0): 3624637166678394368,
    (0, 2, 1): 907077464916058368,
    (0, 2, 2): 113721851789547728,
    (0, 2, 3): 10757995187969772,
    (0, 2, 4): 940687760580326,
    (0, 2, 5): 89693531832777,
    (0, 2, 6): 11920541661599,
    (0, 3, 0): 7752734587141855232,
    (0, 3, 1): 1581018522403502848,
    (0, 3, 2): 178946669219265984,
    (0, 3, 3): 16078560288287664,
    (0, 3, 4): 1421521304691182,
    (0, 3, 5): 166182566977648,
    (0, 4, 0): 12859087564812496896,
    (0, 4, 1): 2183563177734459904,
    (0, 4, 2): 194588271248292608,
    (0, 4, 3): 10666923965015992,
    (0, 5, 0): 17163021639603005440,
    (0, 5, 1): 1907002404399312384,
    (0, 6, 0): 15206629277963137024,
    (0, 6, 2): 1442599292609791232,
    (0, 7, 0): 49574837445433090048,
    (0, 7, 1): 80416864542215208960,
    (1, 0, 0): 1192472132050384128,
    (1, 0, 1): 503946088044594048,
    (1, 0, 2): 74929056233621600,
    (1, 0, 3): 7806521423871051,
    (1, 0, 4): 737768454084614,
    (1, 0, 5): 76362735264720,
    (1, 0, 6): 10726198245939,
    (1, 0, 7): 2854327237746,
    (1, 1, 0): 4521536819821061632,
    (1, 1, 1): 1108753095740513664,
    (1, 1, 2): 140482482825020976,
    (1, 1, 3): 13651452257472140,
    (1, 1, 4): 1243288271234304,
    (1, 1, 5): 125340823116825,
    (1, 1, 6): 17390074594627,
    (1, 1, 7): 4685147792346,
    (1, 2, 0): 7773816184151782400,
    (1, 2, 1): 1664027735785584640,
    (1, 2, 2): 197035052686415072,
    (1, 2, 3): 18387677126176812,
    (1, 2, 4): 1621660914519441,
    (1, 2, 5): 155623164027509,
    (1, 2, 6): 19463694470376,
    (1, 3, 0): 12283090999397986304,
    (1, 3, 1): 2380596598109520896,
    (1, 3, 2): 260928647184269504,
    (1, 3, 3): 22225358885202396,
    (1, 3, 4): 1588309518497280,
    (1, 4, 0): 18348981476086472704,
    (1, 4, 1): 3225447626175511040,
    (1, 4, 2): 312688552300645376,
    (1, 4, 3): 20781825367370064,
    (1, 5, 0): 25065798466616258560,
    (1, 5, 1): 3644321310610802176,
    (1, 5, 2): 214808148022896320,
    (1, 6, 0): 29826223663465594880,
    (1, 6, 1): 2212299303765893632,
    (1, 7, 0): 29808780106461650944,
    (1, 8, 0): 723751780879637938176,
    (2, 0, 0): 3675928113450068992,
    (2, 0, 1): 920968762999842560,
    (2, 0, 2): 116072686849865392,
    (2, 0, 3): 11105277640061144,
    (2, 0, 4): 994709475349983,
    (2, 0, 5): 100304940091082,
    (2, 0, 6): 15457677747695,
    (2, 1, 0): 7773816184152171520,
    (2, 1, 1): 1664027735785595648,
    (2, 1, 2): 197035052686413152,
    (2, 1, 3): 18387677126176504,
    (2, 1, 4): 1621660914519391,
    (2, 1, 5): 155623164027493,
    (2, 1, 6): 19463694470368,
    (2, 2, 0): 10274691988584781824,
    (2, 2, 1): 2017700684627330560,
    (2, 2, 2): 222832605520004288,
    (2, 2, 3): 19332176867737372,
    (2, 2, 4): 1537036786441118,
    (2, 2, 5): 113818350573602,
    (2, 3, 0): 13109380614120724480,
    (2, 3, 1): 2317143552405121024,
    (2, 3, 2): 225407494199635552,
    (2, 3, 3): 16110544298515178,
    (2, 3, 4): 878761804917195,
    (2, 4, 0): 15774819043552065536,
    (2, 4, 1): 2296990343247221760,
    (2, 4, 2): 144275458509511232,
    (2, 5, 0): 18245573393715261440,
    (2, 5, 1): 1799664844744458496,
    (2, 5, 3): 56905271972637608,
    (2, 6, 0): 18759743271209619456,
    (2, 6, 2): 554320794299947136,
    (2, 7, 0): 19910693733881999360,
    (2, 8, 0): 207734298135950852096,
    (3, 0, 0): 7772681066442827776,
    (3, 0, 1): 1587002466193625344,
    (3, 0, 2): 180104277392930368,
    (3, 0, 3): 16284357296936822,
    (3, 0, 4): 1463966937724670,
    (3, 0, 5): 180331111322037,
    (3, 1, 0): 12283090999398727680,
    (3, 1, 1): 2380596598109446144,
    (3, 1, 2): 260928647184255104,
    (3, 1, 3): 22225358885202088,
    (3, 1, 4): 1588309518497406,
    (3, 2, 0): 13109380614120939520,
    (3, 2, 1): 2317143552405104640,
    (3, 2, 2): 225407494199632768,
    (3, 2, 3): 16110544298515312,
    (3, 2, 4): 878761804917258,
    (3, 3, 0): 13383021835482783744,
    (3, 3, 1): 1971625250030596352,
    (3, 3, 2): 131354730031321488,
    (3, 3, 3): 2371052998859948,
    (3, 3, 5): 562395263982674,
    (3, 4, 0): 13425349790507094016,
    (3, 4, 1): 1376095049556361728,
    (3, 4, 4): 14567379478056966,
    (3, 5, 0): 13925938645568602112,
    (3, 5, 1): 687485084273742720,
    (3, 5, 3): 214960357975193824,
    (3, 6, 0): 16196983602699649024,
    (3, 6, 2): 1195010711425530112,
    (3, 7, 0): 30932373315350536192,
    (4, 0, 0): 12859087564811436032,
    (4, 0, 1): 2183563177734806784,
    (4, 0, 2): 194588271248339552,
    (4, 0, 3): 10666923965016176,
    (4, 1, 0): 18348981476086065152,
    (4, 1, 1): 3225447626175409152,
    (4, 1, 2): 312688552300635584,
    (4, 1, 3): 20781825367369644,
    (4, 2, 0): 15774819043551936512,
    (4, 2, 1): 2296990343247025664,
    (4, 2, 2): 144275458509490240,
    (4, 3, 0): 13425349790507120640,
    (4, 3, 1): 1376095049556352256,
    (4, 3, 4): 14567379478056644,
    (4, 4, 0): 12373403347132057600,
    (4, 4, 1): 784491223275644672,
    (4, 4, 3): 87563333797170224,
    (4, 4, 4): 87523569564955680,
    (4, 5, 0): 12586215869041049600,
    (4, 5, 3): 349617107473347648,
    (4, 6, 0): 20977026448402001920,
    (4, 7, 0): 63045600333950590976,
    (4, 8, 0): 201360422910072064,
    (5, 0, 0): 17163021639601967104,
    (5, 0, 1): 1907002404399813632,
    (5, 1, 0): 25065798466629079040,
    (5, 1, 1): 3644321310607337984,
    (5, 1, 2): 214808148023185440,
    (5, 2, 0): 18245573393714614272,
    (5, 2, 1): 1799664844744457472,
    (5, 2, 3): 56905271972641616,
    (5, 3, 0): 13925938645568421888,
    (5, 3, 1): 687485084273299840,
    (5, 3, 3): 214960357975188352,
    (5, 4, 0): 12586215869041553408,
    (5, 4, 3): 349617107473329280,
    (5, 5, 0): 19317801970576773120,
    (5, 5, 1): 796673807616402688,
    (5, 5, 3): 337437158389528960,
    (5, 6, 0): 49322367227813298176,
    (5, 6, 1): 7086335194852811776,
    (5, 7, 0): 116078593306594279424,
    (5, 8, 0): 328199570497793884160,
    (6, 0, 0): 15206629277959278592,
    (6, 0, 2): 1442599292610761216,
    (6, 1, 0): 29826223663456067584,
    (6, 1, 1): 2212299303763953664,
    (6, 2, 0): 18759743271201857536,
    (6, 2, 2): 554320794299868480,
    (6, 3, 0): 16196983602699900928,
    (6, 3, 2): 1195010711425501952,
    (6, 4, 0): 20977026448401412096,
    (6, 5, 0): 49322367227816509440,
    (6, 5, 1): 7086335194854102016,
    (6, 6, 0): 112760144350969118720,
    (6, 6, 1): 22945779475647586304,
    (6, 7, 0): 284376273041795022848,
    (6, 7, 1): 94173139325402005504,
    (6, 8, 0): 676134258475489427456,
    (7, 0, 0): 49574837445473853440,
    (7, 0, 1): 80416864542214488064,
    (7, 1, 0): 29808780106402660352,
    (7, 2, 0): 19910693733895725056,
    (7, 3, 0): 30932373315356655616,
    (7, 4, 0): 63045600333949501440,
    (7, 5, 0): 116078593306594295808,
    (7, 6, 0): 284376273041940905984,
    (7, 6, 1): 94173139325484433408,
    (7, 7, 0): 761288440728455741440,
    (7, 7, 1): 476041000648326578176,
    (7, 8, 0): 2617208850249746481152,
    (8, 1, 0): 723751780880317415424,
    (8, 2, 0): 207734298135915986944,
    (8, 4, 0): 201360423148231456,
    (8, 5, 0): 328199570498027126784,
    (8, 6, 0): 676134258476486492160,
    (8, 7, 0): 2617208850251362336768,
    (8, 8, 0): 1451677885692146876416,
    (0, 3, 0, 5): 205368950868514013184,
    (0, 6, 0, 1): 180991410943632769024,
    (0, 7, 0, 0): 11729976449661520576512,
    (4, 4, 0, 0): 51548268296673968128,
    (6, 0, 1, 0): 180991410942758649856,
    (7, 0, 0, 0): 11729976449656372068352,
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
    m = 1893768
    floor = 0
    for idx, coef in COEFF.items():
        assert type(coef) is int and coef > 0
        assert len(idx) in (3, 4) and all(type(x) is int and x >= 0 for x in idx)
        a, b, *tail = idx
        assert a <= W and b <= N-W and sum(idx) > 0
        if len(tail) == 1:
            assert tail[0] <= min(W-a, N-W-b)
        else:
            c, d = tail
            assert c <= W-a and d <= N-W-b
            floor += coef * collisions(idx, m)

    def score(r, j, t):
        return sum(v * kernel(idx, r, j, t) for idx, v in COEFF.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    assert len(values) == 263
    cap = m * diag + m*(m-1)*max(values)
    assert floor > cap and floor - cap == 5597352010309228597646336
    return dict(excluded=m, upper=m-1, diagonal=diag, max_off_diagonal=max(values),
                pair_types=len(values), floor=floor, cap=cap, gap=floor-cap)


def main():
    packed, pairs = lower_bound()
    proof = upper_bound()
    restricted = projection_bound()
    assert restricted["max_size"] == M
    record = json.dumps({"problem": "dna-codes-constant-gc-content",
                         "table": "GC", "variant": "ordinary-gc",
                         "n": N, "d": D, "w": W, "size": M,
                         "encoding": "ASCII columns, zlib then base64",
                         "words": packed, "unordered_distances": pairs,
                         "projection_check": restricted, "upper_certificate": proof}, separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(proof["upper"])]})
    assert record.isascii() and len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
