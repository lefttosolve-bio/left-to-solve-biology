"""An exact interval for the GC,RC cell (13, 7, 6)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from functools import cache
from math import comb, perm
from operator import ne

N, D, W, M = 13, 7, 6, 304
COMP = str.maketrans("ACGT", "TGCA")
ROWS = (170, 2720, 1868, 3035, 4024, 3008)
SLICES = (
    (1879, 64), (3110, 1152), (2577, 3024), (1283, 1920),
    (2045, 896), (2117, 3088), (2747, 2064), (352, 3856),
    (3212, 1856), (458, 3280), (3800, 128), (2287, 4048),
    (3698, 832), (926, 2832), (820, 2256), (1449, 1088),
)


def rc(x):
    return x[::-1].translate(COMP)


def block(x):
    assert 0 <= x < 4096
    return ''.join('ACTG'[x >> i & 3] for i in range(0, 12, 2))


def projections(parent):
    # Bit j of counts[k] indicates that word j has k GC positions
    # so far. Counts above six cannot contribute to the final layer.
    def matches(i, letters):
        return sum(1 << j for j, x in enumerate(parent) if x[i] in letters)

    def add(counts, bits):
        return [(cur & ~bits) | (prev & bits)
                for prev, cur in zip([0] + counts, counts)]

    choices = []
    for i in range(6):
        choices.append([(matches(i, s), matches(12-i, rc(s)))
                        for s in ('AC', 'AG', 'AT', 'CG', 'CT', 'GT')])
    middle = [matches(6, s) for s in ('AT', 'CG')]
    sizes = Counter()

    def visit(i, counts):
        if i == 6:
            for bits in middle:
                sizes[add(counts, bits)[6].bit_count()] += 1
            return
        for left, right in choices[i]:
            visit(i+1, add(add(counts, left), right))

    visit(0, [(1 << len(parent))-1] + [0]*6)
    assert sum(sizes.values()) == 2*6**6 and max(sizes) == 2*M
    return dict(tested=sum(sizes.values()), largest=max(sizes), ties=sizes[2*M])


def construct():
    space = [0]
    for r in ROWS:
        space += [x ^ r for x in space]
    assert len(set(space)) == 64
    parent = set()
    for v, p in SLICES:
        assert v in space[32:]
        parity = (v & 1365).bit_count() % 2
        for i, h in enumerate(space):
            mid = 'ACTG'[parity + 2*(i >> 5)]
            x = block(h ^ p) + mid + rc(block(h ^ p ^ v))
            parent.add(x)
    assert len(parent) == 1024 and {rc(x) for x in parent} == parent
    layer = {x for x in parent if x.count('C') + x.count('G') == W}
    assert len(layer) == 2*M and {rc(x) for x in layer} == layer
    return sorted(x for x in layer if x < rc(x)), projections(sorted(parent))


def lower():
    words, layers = construct()
    mates = [rc(x) for x in words]
    all_words = words + mates
    assert len(words) == M and len(set(all_words)) == 2*M
    for x in all_words:
        assert len(x) == N and set(x) <= set("ACGT")
        assert x.count('C') + x.count('G') == W and rc(rc(x)) == x
    own, hist = [0]*(N+1), [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        assert x < y
        d = sum(map(ne, x, y))
        assert d >= D
        own[d] += 1
    for i, x in enumerate(all_words):
        for y in all_words[:i]:
            d = sum(map(ne, x, y))
            assert D <= d <= N
            hist[d] += 1
    assert sum(hist) == comb(2*M, 2) and hist[D] and sum(own) == M
    return words, own, hist, layers


def masks(x):
    return tuple(sum(1 << i for i, c in enumerate(x) if c in letters)
                 for letters in ('CG', 'TG'))


def distance(x, y):
    return ((x[0] ^ y[0]) | (x[1] ^ y[1])).bit_count()


@cache
def reverse(z):
    return int(format(z, '013b')[::-1], 2)


def mate(x):
    return reverse(x[0]), reverse(x[1]) ^ 8191


@cache
def pattern(left, mask, v):
    # At bit t, record agreement on exactly k tested positions of
    # the left block or at least k tested positions of the right.
    out = [0]*8
    for t in range(64 if left else 128):
        k = (mask & ~(v ^ t)).bit_count()
        out[k] |= 1 << (t if left else 64*t)
    if left:
        repeat = ((1 << 8192)-1)//((1 << 64)-1)
        return [z*repeat for z in out]
    for k in range(6, -1, -1):
        out[k] |= out[k+1]
    return [z*((1 << 64)-1) for z in out[::-1]]


def hits(g, word):
    h, t = word
    mask = 8191 ^ g ^ h
    if mask.bit_count() < 7:
        return 0
    v = mask & t
    a = pattern(True, mask & 63, v & 63)
    b = pattern(False, mask >> 6, v >> 6)
    return ((a[0] & b[0]) | (a[1] & b[1]) | (a[2] & b[2])
            | (a[3] & b[3]) | (a[4] & b[4]) | (a[5] & b[5])
            | (a[6] & b[6]))


def coverage(words):
    code = [(masks(x), masks(rc(x))) for x in words]
    selected = set()
    for x, y in code:
        assert mate(x) == y
        selected.update((x, y))
    small = Counter()
    for g in range(8192):
        if g.bit_count() != W or g > reverse(g):
            continue
        # Three low count bits plus a sticky flag for at least eight.
        one = two = four = eight = 0
        for x, y in code:
            hit = hits(g, x) | hits(g, y)
            carry = one & hit
            high = two & carry
            eight |= four & high
            four ^= high
            two ^= carry
            one ^= hit
        rest = ((1 << 8192)-1) ^ eight
        while rest:
            bit = rest & -rest
            rest -= bit
            x = (g, bit.bit_length()-1)
            if x in selected or x > mate(x) or distance(x, mate(x)) < D:
                continue
            neighbors = sum(1 << i for i, (a, b) in enumerate(code)
                            if min(distance(x, a), distance(x, b)) < D)
            assert 1 <= neighbors.bit_count() <= 7
            small[neighbors] += 1
    return small


def local(small, limit):
    degrees = Counter()
    linked = defaultdict(list)
    unions = [set() for _ in range(limit+1)]
    for mask, count in small.items():
        size = mask.bit_count()
        degrees[size] += count
        unions[size].add(mask)
        if size < limit:
            rem = mask
            while rem:
                bit = rem & -rem
                linked[bit].append(mask)
                rem -= bit

    # Any exchange with nonnegative gain must have a connected
    # component freeing at least as many pairs as were removed.
    maxima = []
    for k in range(1, limit+1):
        best = 0
        for u in unions[k]:
            freed = 0
            v = u
            while v:
                freed += small.get(v, 0)
                v = (v-1) & u
            best = max(best, freed)
            assert freed < k
            if k < limit:
                v = u
                while v:
                    bit = v & -v
                    v -= bit
                    for mask in linked[bit]:
                        z = mask | u
                        j = z.bit_count()
                        if k < j <= limit:
                            unions[j].add(z)
        maxima.append(best)
    return dict(degrees=[degrees[k] for k in range(1, limit+1)],
                connected_unions=[len(u) for u in unions[1:]], max_freed=maxima)


LIMIT = 3683
COEFF = {
    (0, 0, 2): 2365107819097,
    (0, 0, 3): 254061262270,
    (0, 0, 4): 14504090865,
    (0, 0, 5): 237723941,
    (0, 1, 0): 33381746356629,
    (0, 1, 1): 35371420076253,
    (0, 1, 2): 5165763036814,
    (0, 1, 3): 421249278956,
    (0, 1, 4): 21785602924,
    (0, 1, 5): 321415661,
    (0, 2, 0): 82069191864810,
    (0, 2, 1): 31799034131956,
    (0, 2, 2): 3690250731609,
    (0, 2, 3): 206059223116,
    (0, 2, 5): 1484751944,
    (0, 3, 0): 136539843838729,
    (0, 3, 1): 28874855205141,
    (0, 3, 2): 2260123885024,
    (0, 4, 1): 593203740318,
    (0, 6, 0): 110365597647781,
    (0, 7, 0): 1579070385376670,
    (1, 0, 0): 310363114945116,
    (1, 0, 1): 60278992505210,
    (1, 0, 2): 5724727084978,
    (1, 0, 3): 327043903276,
    (1, 0, 4): 5838813576,
    (1, 1, 0): 409638026146165,
    (1, 1, 1): 64757453406377,
    (1, 1, 2): 5300983805930,
    (1, 1, 3): 253082003711,
    (1, 2, 0): 393888642359013,
    (1, 2, 1): 47534602971862,
    (1, 2, 2): 2489717128158,
    (1, 2, 5): 13986834675,
    (1, 3, 0): 236541961518296,
    (1, 3, 1): 16304516504697,
    (1, 3, 4): 42240108606,
    (1, 4, 0): 131718926362750,
    (1, 5, 1): 1713690850768,
    (2, 0, 0): 457734884905642,
    (2, 0, 1): 57384015629638,
    (2, 0, 2): 3197287258115,
    (2, 1, 0): 469910830788985,
    (2, 1, 1): 49936092077605,
    (2, 1, 2): 2224626948765,
    (2, 1, 4): 15139517067,
    (2, 2, 0): 283273160346418,
    (2, 2, 1): 17704572521651,
    (2, 3, 0): 144536673717218,
    (2, 3, 3): 250931725204,
    (2, 4, 2): 3708292710658,
    (2, 5, 0): 10145505727031,
    (3, 0, 0): 376067412859771,
    (3, 0, 1): 27948630773605,
    (3, 1, 0): 233656877109205,
    (3, 1, 1): 10189759645383,
    (3, 2, 0): 127000519119017,
    (3, 3, 2): 2213449232003,
    (3, 5, 0): 58227997616929,
    (4, 1, 0): 19859480300778,
    (4, 2, 1): 11325625435408,
    (4, 4, 0): 17053539509461,
    (4, 5, 2): 40873932376660,
    (5, 0, 1): 124754241146086,
    (5, 6, 0): 692052611091836,
    (6, 7, 0): 4968571860545811,
    (0, 5, 0, 0): 1727145107903452,
    (1, 4, 0, 0): 3294000487322099,
    (3, 0, 2, 0): 1262854780841631,
    (3, 2, 0, 0): 954367872673371,
    (4, 1, 0, 0): 605573334517466,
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
    assert m == 3683 and len(COEFF) == 71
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
        return sum(w*kernel(z, r, j, t) for z, w in COEFF.items())

    diag = score(0, 0, 0)
    allowed = [score(r, j, t) for r in range(W+1)
               for j in range(W-r+1) for t in range(N-W-r+1)
               if 2*r+j+t >= D]
    off = max(allowed)
    floor = sum(w*collisions(z, m) for z, w in COEFF.items() if len(z) == 4)
    gap = floor - m*diag - m*(m-1)*off
    assert len(allowed) == 118
    assert diag == 3682653823260998487
    assert off == 226608946230669
    assert floor == 16638323546676642048012
    assert gap == 2109557907851061177 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    words, own, pairs, layers = lower()
    exchange = local(coverage(words), 7)
    assert exchange == dict(degrees=[0, 0, 48, 380, 1372, 5104, 16292],
                            connected_unions=[0, 0, 48, 388, 1504, 6776, 31172],
                            max_freed=[0, 0, 1, 2, 2, 3, 4])
    assert pairs[D:] == [17440, 28640, 32872, 41760, 39152, 21648, 3016]
    assert own[D:] == [72, 0, 84, 0, 48, 0, 100]
    cert = upper_bound()
    hi = (cert['excluded'] - 1) // 2
    assert M <= hi == 1841
    result = dict(table='GC,RC', n=N, d=D, w=W, size=M, words=words,
                  self_distances=own, unordered_distances=pairs,
                  projections=layers, exchanges=exchange,
                  upper_bound=hi, upper_certificate=cert)
    first = json.dumps(result, separators=(',', ':'))
    last = json.dumps({'interval': [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == '__main__':
    main()
