"""Integer certificates for A_4^{GC,RC}(20,12,10)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from functools import cache
from math import comb, perm

N, D, W, M = 20, 12, 10, 382
COMP = str.maketrans("ACGT", "TGCA")
ROWS = (
    "10000023022123033101",
    "01000301003323221012",
    "00100120121121220002",
    "00010312321130203222",
    "00001000331331222210",
)
OMEGA = (0, 2, 3, 1)
ORDER = (*range(10), *range(19, 9, -1))


def rc(word):
    return word[::-1].translate(COMP)


def construct():
    # The five field rows and their omega multiples give ten XOR rows.
    span = [(0, 0)]
    for row in ROWS:
        assert len(row) == N and set(row) <= set("0123")
        for mapping in (range(4), OMEGA):
            digits = [mapping[int(c)] for c in row]
            a = sum((q >> 1) << i for i, q in enumerate(digits))
            b = sum((q & 1) << i for i, q in enumerate(digits))
            span += [(x ^ a, y ^ b) for x, y in span]
    assert len(set(span)) == len(span) == 1024
    assert min((x | y).bit_count() for x, y in span if x or y) == D

    # Translate just the first block. Complement is a low-bit flip.
    u, v = 421*1025, 602*1025
    assert u | v == (1 << N) - 1
    assert span[385] == (776*1025, 49*1025)
    parent, masks = set(), set()
    for x, y in span:
        x ^= 776
        y ^= 49
        g = (x & u) ^ (y & v)
        masks.add(g)
        t = (y & u) ^ (x & ~u) ^ 1023
        parent.add("".join("ATCG"[2*((g >> i) & 1) + ((t >> i) & 1)]
                           for i in ORDER))
    # An independent description of the GC masks, in raw coordinate order.
    blocks = ((0, 6), (1, 5), (2, 3), (4, 8), (7, 19),
              (9, 17), (10, 16), (11, 15), (12, 13), (14, 18))
    assert sorted(k for pair in blocks for k in pair) == list(range(N))
    assert len(masks) == len(parent) == 1024
    for g in masks:
        left = [(g >> i) & 1 for i, j in blocks]
        right = [(g >> j) & 1 for i, j in blocks]
        if left == right:
            assert sum(left) % 2 == 1
        else:
            assert all(x != y for x, y in zip(left, right, strict=True))
            assert sum(left) % 2 == 0
    assert (1 << 9) + comb(10, 5) == 2*M
    assert all(rc(s) in parent and rc(s) != s for s in parent)
    gc = {s: s.count("G") + s.count("C") for s in parent}
    assert Counter(gc.values()) == {2: 10, 6: 120, 10: 764, 14: 120, 18: 10}
    return {s for s in parent if gc[s] == W}


def lower():
    assert (N, D, W, M) == (20, 12, 10, 382) and M > 179
    layer = construct()
    words = sorted(s for s in layer if s < rc(s))
    mates = [rc(s) for s in words]
    doubled = words + mates
    assert len(words) == M and set(doubled) == layer
    assert len(set(doubled)) == len(doubled) == 2*M
    own, pairs = [0]*(N+1), [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        assert rc(y) == x
        h = sum(a != b for a, b in zip(x, y, strict=True))
        assert D <= h <= N and h % 2 == 0
        own[h] += 1
    assert sum(own) == M and own[D:] == [110, 0, 0, 0, 240, 0, 0, 0, 32]

    # Check every pair of literal strings independently of the field arithmetic.
    for i, x in enumerate(doubled):
        assert len(x) == N and set(x) <= set("ACGT")
        assert x.count("C") + x.count("G") == W
        for y in doubled[:i]:
            h = sum(a != b for a, b in zip(x, y, strict=True))
            assert D <= h <= N
            pairs[h] += 1
    assert sum(pairs) == comb(2*M, 2) == 291466
    assert pairs[D:] == [44450, 0, 101160, 0, 104570, 0, 35560, 0, 5726]
    return words, own, pairs


# Separate the degree-two quaternary character kernel from the
# symmetrized signed kernels (triples) and occupancy kernels (pairs).
LIMIT = 9084
CHAR = 34281806904957016
COEFF = {
    (0, 0, 2): 188109798186792,
    (0, 0, 3): 26098082884112,
    (0, 0, 4): 562030031626,
    (0, 0, 5): 7274818162,
    (1, 0, 0): 91218554567346640,
    (1, 0, 1): 10905143896891914,
    (1, 0, 2): 1333241176963053,
    (1, 0, 3): 32311255028763,
    (1, 0, 4): 436489089741,
    (1, 1, 0): 140291702103361808,
    (1, 1, 1): 15028742309103432,
    (1, 1, 2): 429868026143396,
    (1, 1, 3): 6254922318384,
    (2, 0, 1): 17755903999427296,
    (2, 0, 2): 626576821090303,
    (2, 0, 3): 10187588029757,
    (2, 1, 0): 283446500168017216,
    (2, 1, 1): 14059308062560344,
    (2, 1, 2): 262706737372141,
    (2, 2, 0): 69166370854396680,
    (2, 2, 1): 2161449089199890,
    (3, 0, 0): 50942388337613856,
    (3, 0, 1): 6280051839480797,
    (3, 0, 2): 165171959877629,
    (3, 1, 0): 105190522341061296,
    (3, 1, 1): 3558303942764442,
    (3, 2, 0): 34583185427198412,
    (4, 0, 0): 1352743647662211,
    (4, 0, 1): 1396854853564552,
    (4, 1, 0): 22349677657033104,
    (4, 1): 391472248645293504,
    (5, 0): 1106661933670327296,
}


@cache
def kraw(u, a, j):
    return sum((-1)**i * comb(j, i) * comb(u-j, a-i) for i in range(a+1))


@cache
def contrast(r, a, b, ell):
    u = W-r
    return sum((-1)**i * comb(ell, i) * perm(u-a, ell-i)
               * perm(u-b, ell-i) * perm(r, i)**2 for i in range(ell+1))


def kernel(idx, r, j, t):
    a, b = idx[:2]
    u = W-r
    if a > u or b > u:
        return 0
    if len(idx) == 2:
        return comb(u-j, a) * comb(u-t, b)
    return kraw(u, a, j) * kraw(u, b, t) * contrast(r, a, b, idx[2])


def character(h):
    a = N-h
    return 9*comb(a, 2) - 3*a*h + comb(h, 2)


def upper():
    m = LIMIT
    assert N == 2*W and m == 9084 and m % 2 == 0
    assert len(COEFF) == 32
    assert type(CHAR) is int and CHAR > 0
    size = comb(N, 2)
    # Sum of the GC-only pair characters on a balanced word is -10.
    assert kraw(N, 2, W) == -10
    floor = CHAR*((100*m*m + size-1)//size)
    for idx, c in COEFF.items():
        assert type(c) is int and c > 0
        assert all(type(i) is int and i >= 0 for i in idx)
        a, b = idx[:2]
        assert b <= a <= W and sum(idx) > 0
        if len(idx) == 3:
            assert idx[2] <= W-a
        else:
            assert len(idx) == 2
            patterns = comb(N, a)*comb(N-a, b)*2**(a+b)
            hits = m*comb(W, a)*comb(W, b)
            q, e = divmod(hits, patterns)
            floor += 2*c*((patterns-e)*q*q + e*(q+1)**2)

    def score(r, j, t):
        signs = sum(c*(kernel(idx, r, j, t) + kernel(idx, r, t, j))
                    for idx, c in COEFF.items())
        return signs + CHAR*character(2*r+j+t)

    diagonal = score(0, 0, 0)
    off = [score(r, j, t) for r in range(W+1)
           for j in range(W-r+1) for t in range(W-r+1) if 2*r+j+t >= D]
    assert len(off) == 305
    assert floor == 140400132271944411646229192
    assert diagonal == 9084182578352036053404 and max(off) == 701426786589957324
    gap = floor - m*diagonal - m*(m-1)*max(off)
    assert gap == 4713208607161852672328 and gap > 0
    return m//2 - 1


if __name__ == "__main__":
    words, own, pairs = lower()
    hi = upper()
    assert hi == 4541
    record = json.dumps(dict(table="GC,RC", n=N, d=D, w=W, size=M, upper_bound=hi,
                             self_distances=own, unordered_distances=pairs,
                             words=words), separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
