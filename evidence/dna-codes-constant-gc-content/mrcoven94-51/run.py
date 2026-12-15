"""Exact certificates for the GC,RC table entry (17, 10, 8)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from functools import cache
from math import comb, perm

N, D, W, M = 17, 10, 8, 288
COMP = str.maketrans("ACGT", "TGCA")
DIAGONAL = (41345, 59458, 10180, 21768, 48784, 11616)
CHECK = 7
LIFTS = ((3, 4672, 1), (13, 44096, 0), (32, 55744, 0), (21, 1536, 2))
FORMS = (1, 3, 1, 1, 1, 1, 2, 1)
SHIFT = 1
TOGGLE = 1


def rc(word):
    return word[::-1].translate(COMP)


def project(x):
    # Input is eight adjacent 2-bit digits, least significant digit first.
    g = t = 0
    for i, f in enumerate(FORMS):
        digit = (x >> (2*i)) & 3
        g |= ((digit & f).bit_count() & 1) << i
        t |= ((digit >> (f == 1)) & 1) << i
    return g, t


def block(x, offset, flip):
    g, t = project(x)
    g ^= offset
    t ^= flip
    return "".join("ATCG"[2*((g >> i) & 1) + ((t >> i) & 1)] for i in range(8))


def weight(x):
    return ((x | (x >> 1)) & 0x5555).bit_count()


def construct():
    blocks = [0]
    for u in DIAGONAL:
        assert 0 < u < 65536
        blocks += [x ^ u for x in blocks]
    assert len(set(blocks)) == len(blocks) == 64
    assert min(map(weight, blocks[1:])) == 5
    assert all(f in (1, 2, 3) for f in FORMS) and len(FORMS) == 8
    assert 0 <= SHIFT < 256 and 0 < CHECK < 64
    span = [(x, x, (i & CHECK).bit_count() & 1) for i, x in enumerate(blocks)]
    for i, x, c in LIFTS:
        assert 0 < i < 64 and 0 <= x < 65536 and 0 <= c < 4
        assert (blocks[i], blocks[i], 0) in span
        span += [(u ^ x ^ blocks[i], v ^ x, z ^ c) for u, v, z in span]
    parent = set(span)
    assert len(parent) == len(span) == 1024
    assert min(weight(x) + weight(y) + (z != 0)
               for x, y, z in parent if x or y or z) == D

    t = blocks[TOGGLE]
    assert (t, t, 1) in parent
    g, low = project(t)
    center = (g.bit_count() & 1) << 1
    words = set()
    for x, y, z in span:
        assert (y ^ t, x ^ t, z ^ 1) in parent
        words.add(block(x, SHIFT, 0) + "ATCG"[z ^ center]
                  + block(y, SHIFT ^ g, 255 ^ low)[::-1])
    assert len(words) == 1024 and all(rc(x) in words for x in words)
    counts = {x: x.count("C") + x.count("G") for x in words}
    assert Counter(counts.values()) == {4: 64, 6: 80, 8: 576, 10: 160, 12: 128, 14: 16}
    return {x for x in words if counts[x] == W}


def lower_bound():
    assert (N, D, W, M) == (17, 10, 8, 288) and M > 175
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
        assert D <= h <= N and h % 2 == 1
        own[h] += 1

    # Compare every unordered pair of literal strings, including mates.
    pairs = [0]*(N+1)
    for i, x in enumerate(doubled):
        assert len(x) == N and set(x) <= set("ACGT")
        assert x.count("C") + x.count("G") == W
        for j in range(i):
            h = sum(a != b for a, b in zip(x, doubled[j], strict=True))
            assert D <= h <= N
            pairs[h] += 1
    assert sum(own) == M and sum(pairs) == comb(2*M, 2)
    assert own[D:] == [0, 108, 0, 48, 0, 68, 0, 64]
    assert pairs[D:] == [24112, 20320, 31616, 28992, 32784, 19456, 7200, 1120]
    return words, own, pairs


# Three indices for a PSD kernel, four for a pattern occupancy.
COEFF = {
    (0, 0, 2): 1613227158270,
    (0, 0, 3): 88291239192,
    (0, 0, 4): 2556242455,
    (0, 0, 5): 38184874,
    (0, 1, 0): 88616006519040,
    (0, 1, 1): 32070814873020,
    (0, 1, 2): 2055258085140,
    (0, 1, 3): 66814577775,
    (0, 1, 4): 1084794984,
    (0, 2, 0): 299211619779072,
    (0, 2, 1): 32180307317928,
    (0, 2, 2): 1342951214760,
    (0, 2, 3): 24942292830,
    (0, 3, 0): 231550975244160,
    (0, 3, 1): 17079846472260,
    (0, 3, 2): 405569864700,
    (0, 4, 0): 83249611885440,
    (0, 4, 1): 3437795481120,
    (1, 0, 1): 21599549959680,
    (1, 0, 2): 1530110369970,
    (1, 0, 3): 47146007106,
    (1, 0, 4): 633524346,
    (1, 1, 0): 296010013178880,
    (1, 1, 1): 29593061550360,
    (1, 1, 2): 1141305559560,
    (1, 1, 3): 18449506530,
    (1, 2, 0): 298295386028640,
    (1, 2, 1): 19433550450600,
    (1, 2, 2): 417525798690,
    (1, 3, 0): 167689324202400,
    (1, 3, 1): 6295881271680,
    (1, 4, 0): 44691341254560,
    (2, 0, 0): 38108993674752,
    (2, 0, 1): 12189126483072,
    (2, 0, 2): 520785727560,
    (2, 0, 3): 6891467310,
    (2, 1, 0): 155152242685440,
    (2, 1, 1): 10353921537960,
    (2, 1, 2): 191307916800,
    (2, 2, 0): 111473639877600,
    (2, 2, 1): 3724737896880,
    (2, 3, 0): 37155115277280,
    (3, 0, 1): 2311072283520,
    (3, 0, 2): 36110504430,
    (3, 1, 0): 27732867402240,
    (3, 1, 1): 866652106320,
    (3, 2, 0): 11266477382160,
    (0, 5, 0, 0): 2188308782499840,
    (1, 4, 0, 0): 237843052102656,
    (3, 2, 0, 0): 390774656143872,
    (4, 1, 0, 0): 354980702748672,
}
LIMIT = 5428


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
    assert m == 5428 and m % 2 == 0 and len(COEFF) == 51
    guarantee = 0
    for idx, c in COEFF.items():
        a, b, *tail = idx
        assert all(type(i) is int and i >= 0 for i in idx)
        assert type(c) is int and c > 0 and a <= W and b <= N-W
        if len(tail) == 1:
            assert tail[0] <= min(W-a, N-W-b) and sum(idx) > 0
        else:
            p, q = tail
            assert p <= W-a and q <= N-W-b
            guarantee += c*collisions(idx, m)

    def score(r, j, t):
        return sum(c*kernel(idx, r, j, t) for idx, c in COEFF.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    cap = m*diag + m*(m-1)*max(values)
    assert len(values) == 206
    assert diag == 4328409551017039488
    assert max(values) == 581723519465088
    assert guarantee - cap == 39687292872235008
    assert guarantee == 40630916226077175398400 and guarantee > cap
    return m//2 - 1


if __name__ == "__main__":
    words, own, pairs = lower_bound()
    hi = upper_bound()
    assert hi == 2713
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W, "size": M,
                         "upper_bound": hi,
                         "self_distances": own, "unordered_distances": pairs,
                         "words": words}, separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
