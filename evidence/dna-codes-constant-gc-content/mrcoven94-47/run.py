"""Exact lower and upper certificates for GC,RC (14, 8, 7)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from functools import cache
from math import comb, perm

N, D, W, M = 14, 8, 7, 320
COMP = str.maketrans("ACGT", "TGCA")
DIAGONAL = (7425, 3650, 1732, 12168, 13200, 10400)
LIFTS = ((4931, 9344), (2182, 4608), (6960, 3712), (13652, 5952))
SHIFT = 12937
FORMS = (3, 2, 3, 2, 3, 1, 2)


def rc(word):
    return word[::-1].translate(COMP)


def block(x):
    letters = []
    for i, f in enumerate(FORMS):
        q = (x >> (2*i)) & 3
        g = ((q & f).bit_count() & 1) ^ ((5 >> i) & 1)
        t = (q >> (f == 1)) & 1
        letters.append("ATCG"[2*g + t])
    return "".join(letters)


def weight(x):
    return ((x | (x >> 1)) & 0x5555).bit_count()


def construct():
    rows = [(u, u) for u in DIAGONAL]
    rows += [(u ^ x, x) for u, x in LIFTS]
    span = [(0, 0)]
    for a, b in rows:
        assert 0 <= a < 2**14 and 0 <= b < 2**14
        span += [(x ^ a, y ^ b) for x, y in span]
    parent = set(span)
    assert len(parent) == len(span) == 1024
    assert (SHIFT, SHIFT) in parent
    assert all((u, u) in parent for u, _ in LIFTS)
    assert min(weight(x) + weight(y) for x, y in parent if x or y) == D

    words = set()
    for x, y in parent:
        assert (y ^ SHIFT, x ^ SHIFT) in parent
        words.add(block(x) + rc(block(y ^ SHIFT)))
    assert len(words) == 1024
    assert all(rc(x) in words for x in words)
    gc = {x: x.count("C") + x.count("G") for x in words}
    assert Counter(gc.values()) == {3: 64, 5: 128, 7: 640, 9: 128, 11: 64}
    return {x for x in words if gc[x] == W}


def lower_bound():
    assert (N, D, W, M) == (14, 8, 7, 320) and M > 208 > 180
    layer = construct()
    words = sorted(x for x in layer if x < rc(x))
    mates = [rc(x) for x in words]
    doubled = words + mates
    assert len(words) == M and len(set(doubled)) == len(doubled) == 2*M
    assert set(doubled) == layer
    own = [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        assert rc(y) == x
        h = sum(a != b for a, b in zip(x, y, strict=True))
        assert D <= h <= N and h % 2 == 0
        own[h] += 1

    # Compare every pair of literal words, without using linearity.
    pairs = [0]*(N+1)
    for i, x in enumerate(doubled):
        assert len(x) == N and set(x) <= set("ACGT")
        assert x.count("G") + x.count("C") == W
        for j in range(i):
            h = sum(a != b for a, b in zip(x, doubled[j], strict=True))
            assert D <= h <= N
            pairs[h] += 1
    assert sum(own) == M and sum(pairs) == comb(2*M, 2)
    assert own[D:] == [48, 0, 128, 0, 112, 0, 32]
    assert pairs[D:] == [39936, 11008, 52416, 29184, 54720, 11008, 6208]
    return words, own, pairs


# Nonnegative coefficients for symmetrized kernels. Three indices
# denote a PSD term and four indices an integer occupancy term.
LIMIT = 3262
COEFF = {
    (0, 0, 2): 149965200,
    (0, 0, 3): 14764464,
    (0, 0, 4): 875511,
    (0, 0, 5): 31603,
    (1, 0, 0): 8579390400,
    (1, 0, 1): 4542652800,
    (1, 0, 2): 483865200,
    (1, 0, 3): 29671200,
    (1, 0, 4): 948090,
    (1, 1, 0): 22207348800,
    (1, 1, 1): 3441438000,
    (1, 1, 2): 227144736,
    (1, 1, 3): 7963956,
    (2, 0, 0): 27256975200,
    (2, 0, 1): 4691887200,
    (2, 0, 2): 380343600,
    (2, 0, 3): 10618608,
    (2, 1, 0): 45806342400,
    (2, 1, 1): 4890412800,
    (2, 1, 2): 191134944,
    (2, 2, 0): 16735118400,
    (2, 2, 1): 1146809664,
    (3, 0, 0): 12204960768,
    (3, 0, 1): 2542700160,
    (3, 0, 2): 63711648,
    (3, 1, 0): 23382463104,
    (3, 1, 1): 1146809664,
    (3, 2, 0): 11468096640,
    (3, 2, 0, 0): 62685342720,
    (4, 1, 0, 0): 286442956800,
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
    assert m % 2 == 0 and m == 3262 and len(COEFF) == 30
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
    assert len(values) == 134
    assert diag == 514703501625600 and max(values) == 60989241600
    assert floor == 2328467820373094400
    assert floor - cap == 739137280896000 and floor > cap
    return m//2 - 1


if __name__ == "__main__":
    words, own, pairs = lower_bound()
    hi = upper_bound()
    assert hi == 1630
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W, "size": M,
                         "upper_bound": hi,
                         "self_distances": own, "unordered_distances": pairs,
                         "words": words}, separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
