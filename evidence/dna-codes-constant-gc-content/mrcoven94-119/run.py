"""Integer certificates for A_4^{GC,RC}(10,3,5)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from itertools import combinations
from math import comb, perm

N, D, W, M = 10, 3, 5, 5504
LIMIT = 17798
COMP = str.maketrans('ACGT', 'TGCA')

# Position zero is the first letter and the least significant bit.
LOW = (12, 10, 9, 14, 5, 4, 13, 11, 8, 15)
GC = (4, 6, 1, 2, 10, 8, 2, 1, 7, 5)


def reverse(x):
    return int(format(x, "010b")[::-1], 2)


def rc(word):
    return word[::-1].translate(COMP)


def syndromes(columns):
    values = [0]
    for col in columns:
        values += [x ^ col for x in values]
    assert len(values) == 1 << N
    return values


def construct():
    buckets = [[] for _ in range(16)]
    for t, value in enumerate(syndromes(LOW)):
        buckets[value].append(t)
    assert all(len(bucket) == 64 for bucket in buckets)
    rows = {}
    for g, value in enumerate(syndromes(GC)):
        if g.bit_count() == W:
            h = ((g & 28).bit_count() - (g & 224).bit_count()) % 3
            if h:
                rows[g] = value ^ (3 + h)
    assert len(rows) == 168
    for g in (346, 661):
        del rows[g], rows[reverse(g)]
    for g, value in ((110, 5), (173, 2), (299, 1), (551, 7)):
        assert g not in rows and reverse(g) not in rows
        rows[g] = value
        rows[reverse(g)] = value ^ (value >> 2)
    assert len(rows) == 172
    words = set()
    for g, z in rows.items():
        for t in buckets[z]:
            # Flip the low bit in the last five positions.
            u = t ^ 992
            words.add(''.join('ATCG'[2*((g >> i) & 1) + ((u >> i) & 1)]
                              for i in range(N)))
    assert len(words) == 2*M and {rc(x) for x in words} == words
    return sorted(x for x in words if x < rc(x))


def lower():
    words = construct()
    assert len(words) == M and all(x < rc(x) for x in words)
    mates = [rc(x) for x in words]
    full = words + mates
    assert len(set(full)) == 2*M
    own = [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        assert rc(y) == x
        distance = sum(a != b for a, b in zip(x, y, strict=True))
        assert distance >= D
        own[distance] += 1

    # A position differs iff either the class bit or the low bit differs.
    # Check every unordered pair, including the M own-mate pairs again.
    masks = []
    pairs = [0]*(N+1)
    for s in full:
        assert len(s) == N and set(s) <= set("ACGT")
        assert s.count("C") + s.count("G") == W
        g = sum(1 << i for i, c in enumerate(s) if c in "GC")
        t = sum(1 << i for i, c in enumerate(s) if c in "TG")
        for h, u in masks:
            distance = ((g ^ h) | (t ^ u)).bit_count()
            assert distance >= D
            pairs[distance] += 1
        masks.append((g, t))
    assert sum(own) == M and sum(pairs) == M*(2*M-1)
    assert pairs[D] > 0
    return words, own, pairs, masks


def exchanges(masks):
    # Orient each RC pair by its smaller GC mask. Such masks cannot
    # be palindromes, since their length is even and weight is odd.
    ids = {word: i % M for i, word in enumerate(masks)}
    rev = [reverse(i) for i in range(1024)]
    low = [i for i in range(1024) if i.bit_count() <= 2]
    small = set()
    hist = [0]*15
    for g in range(1024):
        if g.bit_count() != W or g >= rev[g]:
            continue
        # Short differences either preserve g or swap one GC with one AT.
        errors = [(g, v) for v in low]
        for i, j in combinations(range(N), 2):
            a, b = 1 << i, 1 << j
            h = g ^ a ^ b
            if h.bit_count() == W:
                errors.extend((h, v) for v in (0, a, b, a ^ b))
        assert len(errors) == 156
        for t in range(1024):
            if (g, t) in ids or ((g ^ rev[g]) | (t ^ rev[t] ^ 1023)).bit_count() < D:
                continue
            conflicts = {ids[h, t ^ v] for h, v in errors if (h, t ^ v) in ids}
            k = len(conflicts)
            assert 2 <= k <= 14
            hist[k] += 1
            if k <= 4:
                key = tuple(sorted(conflicts))
                assert key not in small
                small.add(key)
    assert sum(hist) == 121600 and hist[2:5] == [1792, 2976, 13280]
    neighbors = [set() for _ in range(M)]
    for key in small:
        if len(key) == 2:
            i, j = key
            neighbors[i].add(j)
            neighbors[j].add(i)
        else:
            # A triple contains no edge. A four-set contains at most
            # one smaller conflict set.
            assert sum(sub in small for k in range(2, len(key))
                       for sub in combinations(key, k)) <= len(key)-3
    # No triangles and no two distinct two-edge paths with the same ends.
    ends = set()
    for adj in neighbors:
        for pair in combinations(sorted(adj), 2):
            assert pair not in small and pair not in ends
            ends.add(pair)
    return hist


PSD = {
    (0, 0, 2): 98641981746,
    (0, 0, 3): 20550412864,
    (0, 0, 4): 2642195940,
    (1, 0, 0): 20179331122813,
    (1, 0, 1): 9086335689937,
    (1, 0, 2): 2185624481249,
    (1, 0, 3): 475360407269,
    (1, 0, 4): 146318939589,
    (1, 1, 0): 25317732869058,
    (1, 1, 1): 9300952458792,
    (1, 1, 2): 2036722061185,
    (1, 1, 3): 416926776178,
    (1, 1, 4): 122151654062,
    (2, 0, 0): 63687490928461,
    (2, 0, 1): 22618606414265,
    (2, 0, 2): 4696062916674,
    (2, 0, 3): 810508283343,
    (2, 1, 0): 115279220221043,
    (2, 1, 1): 39884053396314,
    (2, 1, 2): 8605526487486,
    (2, 1, 3): 1836713700103,
    (2, 2, 0): 85226672228196,
    (2, 2, 1): 26633335071311,
    (2, 2, 2): 4290926205933,
    (3, 0, 0): 195085656469434,
    (3, 0, 1): 67335835081880,
    (3, 0, 2): 12645902059785,
    (3, 1, 0): 228549526025278,
    (3, 1, 1): 71821226908969,
    (3, 1, 2): 8765326497914,
    (3, 2, 0): 269884462055953,
    (3, 2, 1): 73389634418724,
    (3, 3, 0): 183474086046810,
    (3, 3, 1): 48827780964070,
    (4, 0, 0): 390622247712563,
    (4, 1, 0): 416663730893400,
    (4, 1, 1): 26041483180837,
    (4, 2, 0): 390622247712563,
    (4, 3, 0): 390622247712564,
    (4, 4, 0): 260414831808376,
    (4, 4, 1): 65103707952094,
    (5, 2, 0): 130207415904189,
    (5, 3, 0): 651037079520939,
    (5, 4, 0): 781244495425128,
    (5, 5, 0): 781244495425128,
}
OCC = {
    (3, 1, 0, 4): 261361794833135,
    (3, 3, 0, 0): 757570419806179,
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
    assert m == 17798 and len(PSD) == 45 and len(OCC) == 2
    weights = PSD | OCC
    assert all(len(z) == 3 for z in PSD) and all(len(z) == 4 for z in OCC)
    for z, weight in weights.items():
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
        return sum(w*(kernel(z, r, j, t) + kernel(z, r, t, j)) for z, w in weights.items())

    diag = score(0, 0, 0)
    allowed = [score(r, j, t) for r in range(W+1)
               for j in range(W-r+1) for t in range(N-W-r+1)
               if 2*r+j+t >= D]
    off = max(allowed)
    floor = 2*sum(w*collisions(z, m) for z, w in OCC.items())
    gap = floor - m*diag - m*(m-1)*off
    assert gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    words, own, pairs, masks = lower()
    hist = exchanges(masks)
    cert = upper_bound()
    hi = (cert['excluded'] - 1) // 2
    assert M <= hi == 8898
    result = dict(table='GC,RC', n=N, d=D, w=W, size=M, words=words,
                  self_distances=own, unordered_distances=pairs,
                  outside_conflicts=hist, upper_bound=hi, upper_certificate=cert)
    first = json.dumps(result, separators=(',', ':'))
    last = json.dumps({'interval': [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == '__main__':
    main()
