"""Integer certificates for A_4^{GC,RC}(11,4,5)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N, D, W, M = 11, 4, 5, 3712
LIMIT = 17522
COMP = str.maketrans('ACGT', 'TGCA')

# The first column corresponds to bit zero, the leftmost letter.
LOW = (122, 80, 114, 98, 89, 1, 90, 102, 116, 82, 125)
GC = (145, 176, 173, 155, 175, 128, 170, 152, 168, 182, 147)


def rc(word):
    return word[::-1].translate(COMP)


def syndromes(columns):
    values = [0]
    for col in columns:
        values += [x ^ col for x in values]
    assert len(values) == 1 << N
    return values


def construct():
    buckets = [[] for _ in range(128)]
    for t, value in enumerate(syndromes(LOW)):
        buckets[value].append(t)
    assert all(len(bucket) == 16 for bucket in buckets)
    words = set()
    for g, value in enumerate(syndromes(GC)):
        if g.bit_count() != W:
            continue
        for target in ((168, 239) if g in (151, 1864) else (168,)):
            for t in buckets[target ^ value]:
                word = ''.join('ATCG'[2*((g >> i) & 1) + ((t >> i) & 1)]
                               for i in range(N))
                words.add(word)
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
    return words, own, pairs


COEFF = {
    (0, 0, 2): 20092000,
    (0, 0, 3): 3968790,
    (0, 0, 4): 488347,
    (0, 1, 0): 4019185538,
    (0, 1, 1): 1224925573,
    (0, 1, 2): 231121284,
    (0, 1, 3): 39879714,
    (0, 1, 4): 8468989,
    (0, 1, 5): 3071599,
    (0, 2, 0): 5799401292,
    (0, 2, 1): 1654525889,
    (0, 2, 2): 304188220,
    (0, 2, 3): 53544125,
    (0, 2, 4): 13387717,
    (0, 3, 0): 8118889972,
    (0, 3, 1): 2437413206,
    (0, 3, 2): 508522007,
    (0, 3, 3): 124693427,
    (0, 4, 0): 5293157000,
    (0, 4, 1): 1323289250,
    (1, 0, 0): 666715922,
    (1, 0, 1): 529626351,
    (1, 0, 2): 132794836,
    (1, 0, 3): 24895929,
    (1, 0, 4): 5251570,
    (1, 1, 0): 6422294225,
    (1, 1, 1): 1952451152,
    (1, 1, 2): 367393498,
    (1, 1, 3): 62953758,
    (1, 1, 4): 14190322,
    (1, 2, 0): 8399979834,
    (1, 2, 1): 2356105968,
    (1, 2, 2): 407904675,
    (1, 2, 3): 59077162,
    (1, 2, 4): 7965083,
    (1, 3, 0): 8596213109,
    (1, 3, 1): 2292323496,
    (1, 3, 2): 334297176,
    (1, 4, 0): 7196537225,
    (1, 4, 1): 1799134306,
    (1, 5, 0): 867068374,
    (1, 5, 1): 1080269502,
    (2, 0, 0): 319215344,
    (2, 0, 1): 675035005,
    (2, 0, 2): 180253878,
    (2, 0, 3): 20362220,
    (2, 1, 0): 8097486155,
    (2, 1, 1): 2551713961,
    (2, 1, 2): 465432122,
    (2, 1, 3): 52433803,
    (2, 2, 0): 7725052436,
    (2, 2, 1): 2185030873,
    (2, 2, 2): 331672928,
    (2, 3, 0): 6382410569,
    (2, 3, 1): 1772891825,
    (2, 3, 2): 265933774,
    (2, 4, 1): 123552006,
    (2, 4, 2): 123552006,
    (2, 5, 1): 9633680766,
    (2, 6, 0): 2581682612,
    (3, 0, 0): 4145545493,
    (3, 0, 1): 3161843102,
    (3, 0, 2): 1187830054,
    (3, 1, 0): 9351002232,
    (3, 1, 1): 2806563895,
    (3, 2, 0): 6713586861,
    (3, 2, 1): 1834667828,
    (3, 4, 1): 4631512375,
    (3, 4, 2): 4631512375,
    (3, 5, 1): 20271031716,
    (3, 6, 0): 30125790673,
    (4, 1, 0): 10850552077,
    (4, 2, 1): 157454889,
    (4, 3, 1): 9420479638,
    (4, 4, 1): 20428486604,
    (4, 5, 0): 3769433488,
    (4, 5, 1): 33460944842,
    (5, 3, 0): 19615874200,
    (5, 4, 0): 73974175708,
    (0, 5, 0, 0): 333572794271,
    (3, 1, 0, 5): 130556042883,
    (3, 2, 0, 0): 20002702386,
    (4, 0, 0, 0): 321817229231,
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
    assert m == 17522 and len(COEFF) == 83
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
    assert len(allowed) == 99
    assert diag == 99999999989884
    assert off == 781399859
    assert floor == 1992116927128524066
    assert gap == 24856086394260 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    words, own, pairs = lower()
    cert = upper_bound()
    hi = (cert['excluded'] - 1) // 2
    assert M <= hi == 8760
    result = dict(table='GC,RC', n=N, d=D, w=W, size=M, words=words,
                  self_distances=own, unordered_distances=pairs,
                  upper_bound=hi, upper_certificate=cert)
    first = json.dumps(result, separators=(',', ':'))
    last = json.dumps({'interval': [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == '__main__':
    main()
