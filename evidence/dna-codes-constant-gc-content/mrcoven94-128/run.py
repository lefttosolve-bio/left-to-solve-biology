"""Exact interval for the GC,RC entry (16,3,8)."""
if not __debug__:
    raise SystemExit(1)

from base64 import b64encode, b64decode
from collections import Counter
from functools import cache
from itertools import combinations
import json
from math import comb, perm
from zlib import compress, decompress

N, D, W, M = 16, 3, 8, 13178880
ALL = 65535
LETTERS = 'ATCG'
FLIP = bytes.maketrans(bytes((0, 1)), bytes((1, 0)))
COMP = str.maketrans('ATCG', 'TAGC')
A = (0, 2, 3, 1, 8, 10, 11, 9, 12, 14, 15, 13, 4, 6, 7, 5)
B = tuple(range(16, 32))


def sums(labels):
    out = [0]
    for x in labels:
        out += [v ^ x for v in out]
    return out


def rev(mask):
    return int(format(mask, '016b')[::-1], 2)


def target(g, a):
    # Switch the color on complete components of the swap graph.
    return 4 ^ a[g] ^ int((g & 15).bit_count() == (g >> 12).bit_count())


def pack(groups, rows):
    data = bytearray()
    for group in groups:
        for t in group:
            data.extend(t.to_bytes(2, 'little'))
    for g, index in rows:
        data.extend(g.to_bytes(2, 'little'))
        data.append(index)
    return b64encode(compress(data, 9)).decode('ascii')


def unpack(payload):
    data = decompress(b64decode(payload, validate=True))
    assert len(data) == 2*33792 + 3*6470

    def get(i):
        return data[i] | data[i+1] << 8

    groups = [tuple(get(i) for i in range(p, p+4096, 2))
              for p in range(0, 65536, 4096)]
    groups.append(tuple(get(i) for i in range(65536, 67584, 2)))
    rows = [(get(p), data[p+2]) for p in range(67584, len(data), 3)]
    return groups, rows


def lower():
    assert len(LETTERS) == 4 and set(LETTERS) == set('ACGT')
    for i, ch in enumerate(LETTERS):
        assert (i >> 1) == int(ch in 'GC')
        assert LETTERS[i ^ 1] == ch.translate(COMP)
    a, b = sums(A), sums(B)
    reverse = [rev(x) for x in range(65536)]
    assert all(reverse[reverse[x]] == x for x in reverse)
    masks = [g for g in range(65536) if g.bit_count() == W]
    colors = {g: target(g, a) for g in masks}
    full = [[] for _ in range(16)]
    for t, z in enumerate(b):
        if z < 16:
            full[z].append(t)
    half = [t for t in full[5] if t < (ALL ^ reverse[t])]
    payload = pack(full + [half], [(g, 16 if g == reverse[g] else colors[g])
                                   for g in masks if g <= reverse[g]])
    groups, rows = unpack(payload)

    # Validate the decoded list. Each distinct low table is checked once.
    sets = [set(v) for v in groups]
    for i, group in enumerate(groups):
        assert len(group) == len(sets[i]) == (2048 if i < 16 else 1024)
        assert all(0 <= t <= ALL and b[t] == (i if i < 16 else 5) for t in group)
    mates = [{ALL ^ reverse[t] for t in v} for v in groups]
    for i in range(16):
        assert mates[i] == sets[i]
    assert not sets[16] & mates[16] and sets[16] | mates[16] == sets[5]
    by_mask = {}
    count = 0
    for g, i in rows:
        h = reverse[g]
        assert g <= h and g not in by_mask and h not in by_mask
        assert g.bit_length() <= N and g.bit_count() == h.bit_count() == W
        assert colors[h] == colors[g]
        if h == g:
            assert i == 16 and colors[g] == 5
        else:
            assert i == colors[g] and mates[i] == sets[colors[h]]
        by_mask[g] = colors[g]
        by_mask[h] = colors[h]
        count += len(groups[i])
    assert by_mask == colors and count == M and len(by_mask)*2048 == 2*M

    # Expand all 2M literal strings columnwise. Check each column of
    # every representative and the corresponding reversed mate column.
    complement = bytes.maketrans(b'ATCG', b'TAGC')
    high = bytes.maketrans(b'ATCG', bytes((0, 0, 1, 1)))
    low = bytes.maketrans(b'ATCG', bytes((0, 1, 0, 1)))
    columns = {}
    alphabet = LETTERS.encode('ascii')
    for i, group in enumerate(groups):
        for pos in range(N):
            for bit in (0, 1):
                bits = bytes((t >> pos) & 1 for t in group)
                col = bytes(alphabet[2*bit + x] for x in bits)
                assert set(col) <= set(b'ACGT') and col.translate(low) == bits
                columns[i, pos, bit] = col
    for g, i in rows:
        width = len(groups[i])
        word = [columns[i, p, (g >> p) & 1] for p in range(N)]
        mate = [col.translate(complement) for col in reversed(word)]
        for mask, block in ((g, word), (reverse[g], mate)):
            assert len(block) == N and mask.bit_count() == W
            for p, col in enumerate(block):
                assert col.translate(high) == bytes([(mask >> p) & 1])*width
                if block is mate:
                    assert col.translate(low) == word[N-1-p].translate(low).translate(FLIP)

    # Check every pair in the doubled list, using low differences.
    within = Counter(v.bit_count() for v, z in enumerate(b) if not z and v)
    assert sum(within.values()) == 2047 and min(within) >= D
    swaps = Counter()
    far = 0
    for i, j in combinations(range(N), 2):
        x, y = 1 << i, 1 << j
        diff = x | y
        forbidden = {b[0], b[x], b[y], b[diff]}
        for g in masks:
            if g & diff == x:
                z = colors[g] ^ colors[g ^ diff]
                assert z not in forbidden
                swaps[diff, z] += 1
    assert sum(swaps.values()) == 411840
    for h in range(4, N+1, 2):
        far += len(masks) * comb(W, h//2)**2 // 2
    assert far + sum(swaps.values()) == comb(len(masks), 2)
    # Every actual self-RC difference is g XOR rev(g), t XOR rc(t).
    deriv = [Counter(t ^ (ALL ^ reverse[t]) for t in group)
             for group in groups[:16]]
    own = [0]*(N+1)
    for g, z in by_mask.items():
        u = g ^ reverse[g]
        for v, mult in deriv[z].items():
            d = (u | v).bit_count()
            assert D <= d <= N
            own[d] += mult
    assert sum(own) == 2*M and all(v % 2 == 0 for v in own)
    # Exact count of tight pairs. Within a mask all differences are even.
    assert not within[D]
    tight = 0
    for (diff, z), n in swaps.items():
        inside = [i for i in range(N) if diff >> i & 1]
        i, j = inside
        for v in (0, 1 << i, 1 << j, diff):
            tight += n*2048*sum(b[v ^ (1 << k)] == z
                                for k in range(N) if not diff >> k & 1)
    assert tight > 0
    bins = [len(masks)*comb(2048, 2), sum(swaps.values())*2048**2,
            far*2048**2]
    assert sum(bins) == comb(2*M, 2)
    return payload, [v//2 for v in own], bins, tight


LIMIT = 42161817
FAR = 123642243507468426270589398810624
COEFF = {
    (1, 0, 0): 7611587314474795000659968,
    (1, 0, 1): 1895370638494095057616896,
    (1, 0, 2): 289109378628201893330944,
    (1, 0, 3): 37367633616205529481216,
    (1, 0, 4): 4846144694875427176448,
    (1, 0, 5): 725562808788175683584,
    (1, 0, 6): 147602108537883983872,
    (1, 0, 7): 52672669574567321600,
    (1, 1, 0): 18437848768702585113673728,
    (1, 1, 1): 4877696952865713872175104,
    (1, 1, 2): 800555917719943140868096,
    (1, 1, 3): 113300431190341642616832,
    (1, 1, 4): 16495801639735935369216,
    (1, 1, 5): 2876660322048349306880,
    (1, 1, 6): 718571911866478886912,
    (1, 1, 7): 307832283233008484352,
    (2, 0, 0): 43626313786915961889095680,
    (2, 0, 1): 11796435447732872650162176,
    (2, 0, 2): 1993560241948301847429120,
    (2, 0, 3): 294163493699832663506944,
    (2, 0, 4): 45716488939525367660544,
    (2, 0, 5): 8973796342341159616512,
    (2, 0, 6): 2989881387273834987520,
    (2, 1, 0): 41807233629174522621984768,
    (2, 1, 1): 11884355982874367888457728,
    (2, 1, 2): 2136533066035376750067712,
    (2, 1, 3): 340633932342480802414592,
    (2, 1, 4): 58384522081108771209216,
    (2, 1, 5): 12948634265604266655744,
    (2, 1, 6): 4849954455307012800512,
    (2, 2, 0): 46085657691738669068582912,
    (2, 2, 1): 14021937339669366609805312,
    (2, 2, 2): 2743614557693247951470592,
    (2, 2, 3): 487628758415890551144448,
    (2, 2, 4): 96544128754972190834688,
    (2, 2, 5): 26029545139171529588736,
    (2, 2, 6): 11560382367482245021696,
    (3, 0, 0): 58410594456741015306895360,
    (3, 0, 1): 17477519450065644250202112,
    (3, 0, 2): 3373593825818208911753216,
    (3, 0, 3): 598662897124471610540032,
    (3, 0, 4): 123299830950098787893248,
    (3, 0, 5): 41058421844836706418688,
    (3, 1, 0): 108487145881581464263327744,
    (3, 1, 1): 33962710729631455506333696,
    (3, 1, 2): 6924205137102989946781696,
    (3, 1, 3): 1312999201997908621656064,
    (3, 1, 4): 292501839587936533741568,
    (3, 1, 5): 105161860788590684930048,
    (3, 2, 0): 64093895399503734566289408,
    (3, 2, 1): 21125466201937101784612864,
    (3, 2, 2): 4604552756803441021419520,
    (3, 2, 3): 952306161061938774147072,
    (3, 2, 4): 236830886109764118380544,
    (3, 2, 5): 94433397446533074386944,
    (3, 3, 0): 61105956100280173004324864,
    (3, 3, 1): 21782895157991658454253568,
    (3, 3, 2): 5252599704602016584040448,
    (3, 3, 3): 1243145052351916016664576,
    (3, 3, 4): 371448730718717765222400,
    (3, 3, 5): 172993957838471158562816,
    (4, 0, 0): 176158073402922114144534528,
    (4, 0, 1): 60428775793143185181507584,
    (4, 0, 2): 14101747210293544929460224,
    (4, 0, 3): 3346690715819940241211392,
    (4, 0, 4): 1194001030065577491693568,
    (4, 1, 0): 90693551532737712342695936,
    (4, 1, 1): 32057430607465894190776320,
    (4, 1, 2): 7769636112883430331514880,
    (4, 1, 3): 1929454225001071033450496,
    (4, 1, 4): 720075297798743279009792,
    (4, 2, 0): 146679919526190182154895360,
    (4, 2, 1): 54466847227044271900065792,
    (4, 2, 2): 14009423853917603635396608,
    (4, 2, 3): 3730102471782104110727168,
    (4, 2, 4): 1486061848765437375938560,
    (4, 3, 0): 5739974349524437821292544,
    (4, 3, 1): 1434993587381537878310912,
    (4, 3, 2): 215249038106351105998848,
    (4, 3, 3): 23916559789681404805120,
    (4, 4, 0): 4304980762134226793398272,
    (4, 4, 1): 1130057450059208935342080,
    (4, 4, 2): 179374198422495773589504,
    (4, 4, 3): 20926989815989649014784,
    (5, 0, 0): 180891378008382435250667520,
    (5, 0, 1): 74952867707016830284464128,
    (5, 0, 2): 23448991045990565453758464,
    (5, 0, 3): 9735534619467975661453312,
    (5, 1, 0): 256017205926888225648934912,
    (5, 1, 1): 108722289148819423826542592,
    (5, 1, 2): 34974979122723160542150656,
    (5, 1, 3): 14905995889041656340545536,
    (5, 2, 0): 7533716333832707520856064,
    (5, 2, 1): 1913324783171257537396736,
    (5, 2, 2): 269061297633810618253312,
    (5, 3, 0): 9916830684223588647567360,
    (5, 3, 1): 2618863296964912186654720,
    (5, 3, 2): 397185725077163658444800,
    (5, 3, 3): 17937419842252250808320,
    (5, 4, 0): 12914942286361303739006976,
    (5, 4, 1): 3443984609710222126088192,
    (5, 4, 2): 502247755580240608362496,
    (5, 5, 0): 9040459600469413022662656,
    (5, 5, 1): 2511238777912081388666880,
    (5, 5, 2): 376685816685832754429952,
    (6, 0, 0): 673313341142496365865074688,
    (6, 0, 1): 376855325308150354974605312,
    (6, 0, 2): 208526990022962048070057984,
    (6, 1, 0): 12436611090942102587047936,
    (6, 1, 1): 3109152772652560837246976,
    (6, 2, 0): 15451805949861120203292672,
    (6, 2, 1): 3991075914879280613425152,
    (6, 2, 2): 128124427438933300740096,
    (6, 3, 0): 17783670529228089837223936,
    (6, 3, 1): 4643229250574727455440896,
    (6, 3, 2): 197311618256440437768192,
    (6, 4, 0): 21596653490024224160481280,
    (6, 4, 1): 5964192097518891344855040,
    (6, 4, 2): 565028725024842825334784,
    (6, 5, 0): 3047990954333106359117021184,
    (6, 5, 1): 2021949014443719679365087232,
    (6, 5, 2): 1259951275860504249920126976,
    (6, 6, 0): 2539364652249747801348505600,
    (6, 6, 1): 1896989772853593060709236736,
    (6, 6, 2): 1262148609791163532075597824,
    (7, 0, 0): 15067432667899538003984384,
    (7, 1, 0): 30807518578874445058801664,
    (7, 1, 1): 2825143625119162305609728,
    (7, 2, 0): 32287355716012018656870400,
    (7, 2, 1): 2152490380986862738079744,
    (7, 3, 0): 35157342890586280134967296,
    (7, 3, 1): 5022477555707863652892672,
    (7, 4, 0): 6080914475998253770094936064,
    (7, 4, 1): 6050779610663847702304915456,
    (7, 5, 0): 7608676811332133137246322688,
    (7, 5, 1): 7578541945997143228781953024,
    (7, 6, 0): 30286544157431341418954096640,
    (7, 6, 1): 30256409292097189338350092288,
    (7, 7, 0): 22733742408908144412232515584,
    (7, 7, 1): 22718674976240520815139880960,
    (8, 2, 0): 22601148997438194130616320,
    (8, 3, 0): 30253898053317849828338696192,
    (8, 4, 0): 30321701500321889933441630208,
    (8, 5, 0): 90784295308958971709817356288,
    (8, 6, 0): 90897301053965803441360994304,
    (8, 7, 0): 181591191766911847160623398912,
    (8, 8, 0): 90874699904959796276373749760,
    (4, 3, 0, 5): 4270540916083692316957605888,
    (5, 2, 0, 6): 1239834459504276909370376192,
    (6, 3, 0, 5): 1653112612649118481483038720,
    (7, 0, 0, 8): 6474691066438387575579213824,
    (7, 1, 0, 0): 551037537534571382938009600,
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
    assert m > 1 and N == 16 and D == 3 and W == 8
    assert type(FAR) is int and FAR > 0 and N == 2*W and len(COEFF) == 152
    assert sum(len(z) == 4 for z in COEFF) == 5
    for z, weight in COEFF.items():
        assert all(type(x) is int and x >= 0 for x in (*z, weight))
        assert weight > 0 and len(z) in (3, 4) and sum(z) > 0
        a, b, *rest = z
        assert a <= W and b <= N-W
        if len(rest) == 1:
            assert rest[0] <= min(W-a, N-W-b)
        else:
            c, d = rest
            assert c <= W-a and d <= N-W-b
        assert kernel(z, 0, 0, 0) > 0

    def score(r, j, t):
        correction = FAR if r == 0 and j+t >= 15 else 0
        total = sum(w*(kernel(z, r, j, t) + kernel(z, r, t, j))
                    for z, w in COEFF.items())
        return total - correction

    diag = score(0, 0, 0)
    allowed = [score(r, j, t) for r in range(W+1)
               for j in range(W-r+1) for t in range(N-W-r+1)
               if 2*r+j+t >= D]
    off = max(allowed)
    floor = sum(2*w*collisions(z, m) for z, w in COEFF.items() if len(z) == 4)
    floor -= m*FAR
    gap = floor - m*diag - m*(m-1)*off
    assert len(allowed) == 278 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


# Additional dual in the binary Hamming scheme inside each GC mask.
# Each row is an integer multiplier and a basis in 17 bits.
PROJECTIONS = (
    (357, (5, 6, 40, 48, 320, 384)),
    (3434, (945, 6562, 83012, 106568)),
    (1122, (126913, 124402, 4644, 131032)),
    (2550, (57329, 98562, 73988, 74248)),
    (204, (126433, 29218, 21156, 12968, 4112)),
    (255, (1, 2, 5252, 9352, 13328)),
)


def binary_bound():
    # Extend by parity. Test a putative subset of 3273 extended words.
    m, n = 3273, 17
    assert n == N+1 and D == 3
    coef = (10, 6, 6, 3, 3, 1, 1)
    values = [sum(c*kraw(n, k, d) for k, c in enumerate(coef))
              for d in range(0, n+1, 2)]
    assert values == [28672, 4096, 0, 0, 0, 0, 0, 0, 4096]
    # At most one word at distance 16 per center, by the triangle
    # inequality about the center's antipode.
    ceiling = 5*m*(values[0]+values[8]-coef[0]*m)
    demand = [0]*9
    floor = 0
    for weight, basis in PROJECTIONS:
        assert type(weight) is int and weight > 0
        vectors = sums(basis)
        q = 1 << len(basis)
        assert len(set(vectors)) == q
        for v in vectors[1:]:
            assert 0 < v < (1 << n)-1
            k = v.bit_count()
            demand[min(k, n-k)] += weight
        r = m % q
        floor += weight*r*(q-r)
    for k in range(1, 9):
        c = coef[k] if k < len(coef) else 0
        assert demand[k] <= 5*c*comb(n, k)
    assert floor == 719406 > ceiling == 621870
    return dict(excluded_per_mask=m, floor=floor, ceiling=ceiling,
                gap=floor-ceiling, doubled_cap=(m-1)*comb(N, W))


def main():
    words, own, bins, tight = lower()
    cert = upper_bound()
    local = binary_bound()
    hi = min(cert['excluded'] - 1, local['doubled_cap']) // 2
    assert 13174400 < M <= hi == 21055320
    result = dict(table='GC,RC', n=N, d=D, w=W, size=M, words=words,
                  encoding='base64+zlib LE16 low tables and LE16,u8 rows',
                  self_distances=own, pair_counts_by_mask=bins,
                  pairs_at_three=tight, upper_bound=hi, upper_certificate=cert, binary_certificate=local)
    first = json.dumps(result, separators=(',', ':'))
    last = json.dumps({'interval': [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == '__main__':
    main()
