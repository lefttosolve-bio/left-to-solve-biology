"""One constant-GC reverse-complement cell. Python 3.12, integer checks."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from functools import cache
from math import comb, perm
from operator import ne

N, D, W, M = 12, 7, 6, 124
ROWS = (170, 2720, 3575, 117, 754)
SLICES = ((3575, 4), (223, 3780), (1445, 964), (2570, 3652),
          (3421, 3712), (557, 2692), (3952, 3140), (1879, 192))
REMOVE = {'AGAAGCGGTATG', 'AGGCATAAGGTG', 'GTATCCGCAAGA', 'GTTAGGCGTTGA'}
ADD = {'AACAGCGGCATA', 'AAGCAGACGGTA', 'ATACCCGCACAA', 'ATTGGGCGTGAA',
       'CCAAAGACTAGC', 'CCTTTCTGATGC', 'CGACTTATACCC', 'CGTACAGATTCC'}
COMP = str.maketrans("ACGT", "TGCA")


def rc(x):
    return x[::-1].translate(COMP)


def construct():
    space = [0]
    for r in ROWS:
        space += [x ^ r for x in space]
    assert len(set(space)) == 32

    def display(a, b):
        # Digits 0,1,2,3 encode A,C,T,G before complementing the left.
        left = ''.join('ACTG'[a >> i & 3] for i in range(0, 12, 2))
        right = ''.join('ACTG'[b >> i & 3] for i in range(10, -1, -2))
        return left.translate(COMP) + right

    seed = set()
    for v, p in SLICES:
        assert v in space and v != 0
        for u in space:
            x = display(p ^ u, p ^ u ^ v)
            if x.count('G') + x.count('C') == W:
                assert x not in seed
                seed.add(x)
    assert len(seed) == 240 and {rc(x) for x in seed} == seed
    reps = {x for x in seed if x < rc(x)}
    assert len(reps) == 120 and REMOVE <= reps and not (ADD & reps)
    return sorted((reps - REMOVE) | ADD)


def lower():
    words = construct()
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
    return words, own, hist


def masks(x):
    return tuple(sum(1 << i for i, c in enumerate(x) if c in letters)
                 for letters in ('CG', 'TG'))


def distance(x, y):
    return ((x[0] ^ y[0]) | (x[1] ^ y[1])).bit_count()


def mate(x):
    def reverse(z):
        return int(format(z, '012b')[::-1], 2)
    return reverse(x[0]), reverse(x[1]) ^ 4095


def conflicts():
    # At each bit index t, record whether a candidate with low mask t
    # agrees at >= k positions in one half with a specified pattern.
    left, right = {}, {}
    for mask in range(64):
        v = mask
        while True:
            a, b = [0]*7, [0]*7
            for t in range(64):
                k = (mask & ~(v ^ t)).bit_count()
                a[k] |= 1 << t
                b[k] |= 1 << (64*t)
            for k in range(5, -1, -1):
                a[k] |= a[k+1]
                b[k] |= b[k+1]
            left[mask, v] = [z * (((1 << 4096)-1)//((1 << 64)-1)) for z in a]
            right[mask, v] = [z * ((1 << 64)-1) for z in b[::-1]]
            if not v:
                break
            v = (v-1) & mask

    def hits(g, word):
        h, t = word
        mask = 4095 ^ g ^ h
        if mask.bit_count() < 6:
            return 0
        v = mask & t
        a = left[mask & 63, v & 63]
        b = right[mask >> 6, v >> 6]
        return ((a[0] & b[0]) | (a[1] & b[1]) | (a[2] & b[2])
                | (a[3] & b[3]) | (a[4] & b[4]) | (a[5] & b[5])
                | (a[6] & b[6]))
    return hits


def coverage(words):
    code = [(masks(x), masks(rc(x))) for x in words]
    selected = set()
    for x, y in code:
        assert mate(x) == y
        selected.update((x, y))
    hits = conflicts()
    small = {}
    for g in range(4096):
        if g.bit_count() != W or g > mate((g, 0))[0]:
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
        rest = ((1 << 4096)-1) ^ eight
        while rest:
            bit = rest & -rest
            rest -= bit
            x = (g, bit.bit_length()-1)
            if x in selected or x > mate(x) or distance(x, mate(x)) < D:
                continue
            neighbors = sum(1 << i for i, (a, b) in enumerate(code)
                            if min(distance(x, a), distance(x, b)) < D)
            assert 1 <= neighbors.bit_count() <= 7
            small[x] = neighbors
    return small


def local(small, limit):
    by_set = defaultdict(list)
    linked = defaultdict(list)
    unions = [set() for _ in range(limit+1)]
    for x, mask in small.items():
        by_set[mask].append(x)
    for mask in by_set:
        size = mask.bit_count()
        unions[size].add(mask)
        if size < limit:
            rem = mask
            while rem:
                bit = rem & -rem
                linked[bit].append(mask)
                rem -= bit

    # Branch on including or excluding each possible first insertion.
    def test(words, k):
        if len(words) <= k:
            return True
        if not k:
            return False
        while len(words) > k:
            x = words.pop()
            compatible = [y for y in words if min(distance(x, y), distance(x, mate(y))) >= D]
            if not test(compatible, k-1):
                return False
        return True

    # Any improving exchange has a connected improving component.
    maxima = []
    for k in range(1, limit+1):
        best = 0
        for u in unions[k]:
            freed = []
            v = u
            while v:
                if v in by_set:
                    freed.extend(by_set[v])
                v = (v-1) & u
            best = max(best, len(freed))
            assert test(freed, k)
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
    degrees = Counter(m.bit_count() for m in small.values())
    return dict(degrees=[degrees[k] for k in range(1, limit+1)],
                connected_unions=[len(u) for u in unions[1:]], max_freed=maxima)


LIMIT = 1093
COEFF = {
    (0, 0, 2): 293326976,
    (0, 0, 3): 29998030,
    (0, 0, 4): 1598862,
    (0, 0, 5): 14872,
    (0, 1, 0): 17110386176,
    (0, 1, 1): 4481215195,
    (0, 1, 2): 432002751,
    (0, 1, 3): 22307274,
    (0, 1, 4): 168408,
    (0, 2, 0): 14797367896,
    (0, 2, 1): 2889432778,
    (0, 2, 2): 181337658,
    (0, 3, 0): 4059641233,
    (0, 3, 1): 613095593,
    (0, 4, 0, 0): 424032290896,
    (1, 0, 0): 17110386176,
    (1, 0, 1): 4481215195,
    (1, 0, 2): 432002751,
    (1, 0, 3): 22307274,
    (1, 0, 4): 168408,
    (1, 1, 0): 42019990916,
    (1, 1, 1): 5800238046,
    (1, 1, 2): 313853322,
    (1, 1, 5): 1566346,
    (1, 2, 0): 31600891305,
    (1, 2, 1): 2564899654,
    (1, 2, 4): 7146822,
    (1, 3, 0): 10742257295,
    (1, 3, 0, 0): 107065001334,
    (2, 0, 0): 14797367896,
    (2, 0, 1): 2889432778,
    (2, 0, 2): 181337658,
    (2, 1, 0): 31600891305,
    (2, 1, 1): 2564899654,
    (2, 1, 4): 7146822,
    (2, 2, 0): 14755915242,
    (2, 2, 3): 34855640,
    (2, 3, 2): 136207024,
    (3, 0, 0): 4059641233,
    (3, 0, 1): 613095593,
    (3, 1, 0): 10742257295,
    (3, 1, 0, 0): 107065001334,
    (3, 2, 2): 136207024,
    (4, 0, 0, 0): 424032290896,
    (4, 4, 2): 1209150000,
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
    assert m == 1093 and len(COEFF) == 45
    assert sum(len(z) == 4 for z in COEFF) == 4
    for z, weight in COEFF.items():
        assert all(type(x) is int and x >= 0 for x in (*z, weight))
        assert weight > 0 and len(z) in (3, 4) and sum(z) > 0
        a, b, *rest = z
        assert a <= W and b <= N-W
        if len(rest) == 1:
            assert rest[0] <= min(W-a, N-W-b)
        else:
            c, d = rest
            assert c == d == 0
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
    assert len(allowed) == 90
    assert diag == 99436683322198
    assert off == 31526305994
    assert floor == 146314915824612480
    assert gap == 2209276475402 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    words, own, pairs = lower()
    exchange = local(coverage(words), 7)
    assert exchange == dict(degrees=[0, 32, 55, 285, 530, 1874, 4410],
                            connected_unions=[0, 24, 59, 401, 1879, 10131, 59130],
                            max_freed=[0, 2, 3, 2, 5, 7, 8])
    assert pairs[D:] == [6624, 2478, 13632, 108, 6624, 1162]
    assert own[D:] == [0, 60, 0, 0, 0, 64]
    cert = upper_bound()
    hi = (cert['excluded'] - 1) // 2
    assert M <= hi == 546
    result = dict(table='GC,RC', n=N, d=D, w=W, size=M, words=words,
                  self_distances=own, unordered_distances=pairs,
                  exchanges=exchange, upper_bound=hi, upper_certificate=cert)
    first = json.dumps(result, separators=(',', ':'))
    last = json.dumps({'interval': [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == '__main__':
    main()
