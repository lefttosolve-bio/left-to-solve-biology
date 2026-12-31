"""Integer certificates for A_4^{GC,RC}(20,11,10)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from functools import cache
from math import comb, perm

N, D, W, M = 20, 11, 10, 1062
COMP = str.maketrans("ACGT", "TGCA")
ROWS = (
    "00000131313330233203",
    "10000212222212132030",
    "01000110130221121213",
    "00100311212332023110",
    "00010033011003312222",
    "00001123012322100330",
)
OMEGA = (0, 2, 3, 1)
ORDER = (*range(10), *range(19, 9, -1))


def rc(word):
    return word[::-1].translate(COMP)


def construct():
    # The six field rows and their omega multiples give twelve XOR rows.
    span = [(0, 0)]
    for row in ROWS:
        assert len(row) == N and set(row) <= set("0123")
        for mapping in (range(4), OMEGA):
            digits = [mapping[int(c)] for c in row]
            a = sum((q >> 1) << i for i, q in enumerate(digits))
            b = sum((q & 1) << i for i, q in enumerate(digits))
            span += [(x ^ a, y ^ b) for x, y in span]
    assert len(set(span)) == len(span) == 4096
    assert min((x | y).bit_count() for x, y in span if x or y) == D

    u, v, shift = 139 * 1025, 885 * 1025, 15 * 1025
    assert u | v == (1 << N) - 1
    parent = set()
    for x, y in span:
        g = (x & u) ^ (y & v) ^ shift
        t = (y & u) ^ (x & ~u) ^ 1023
        parent.add("".join("ATCG"[2*((g >> i) & 1) + ((t >> i) & 1)]
                           for i in ORDER))
    assert len(parent) == 4096 and all(rc(x) in parent for x in parent)
    assert sum(rc(x) == x for x in parent) == 64
    gc = {x: x.count("G") + x.count("C") for x in parent}
    assert Counter(gc.values()) == {
        2: 2, 4: 16, 6: 472, 8: 496, 10: 2124, 12: 496, 14: 472, 16: 16, 18: 2
    }
    return {x for x in parent if gc[x] == W}


def lower():
    assert (N, D, W, M) == (20, 11, 10, 1062) and M > 766
    layer = construct()
    words = sorted(x for x in layer if x < rc(x))
    mates = [rc(x) for x in words]
    doubled = words + mates
    assert len(words) == M and set(doubled) == layer
    assert len(set(doubled)) == len(doubled) == 2*M

    own = [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        assert rc(y) == x
        h = sum(a != b for a, b in zip(x, y, strict=True))
        assert D <= h <= N and h % 2 == 0
        own[h] += 1
    assert sum(own) == M and own[D:] == [0, 350, 0, 0, 0, 560, 0, 0, 0, 152]

    # Re-encode the literal strings independently of the construction.
    # The two membership bits distinguish A, C, G and T.
    pairs = [0]*(N+1)
    previous = []
    for x in doubled:
        assert len(x) == N and set(x) <= set("ACGT")
        assert x.count("C") + x.count("G") == W
        a = sum(1 << i for i, c in enumerate(x) if c in "AG")
        b = sum(1 << i for i, c in enumerate(x) if c in "AC")
        for p, q in previous:
            h = ((a ^ p) | (b ^ q)).bit_count()
            assert D <= h <= N
            pairs[h] += 1
        previous.append((a, b))
    assert sum(pairs) == comb(2*M, 2) == 2254626
    assert pairs[D:] == [114352, 122478, 310848, 227096, 599824, 313596,
                         417632, 71208, 61088, 16504]
    return words, own, pairs


# Exclude LIMIT doubled words. A triple denotes a signed Gram kernel,
# a pair an exact-letter occupancy kernel. Symmetrize in the two classes.
LIMIT = 47860
COEFF = {
    (0, 0, 2): 86311961077,
    (0, 0, 3): 4785685009,
    (0, 0, 4): 146229466,
    (0, 0, 5): 3072943,
    (0, 0, 6): 40015,
    (1, 0, 0): 14041458136519,
    (1, 0, 1): 3884747441067,
    (1, 0, 2): 250592494665,
    (1, 0, 3): 8536938999,
    (1, 0, 4): 187975335,
    (1, 0, 5): 2400916,
    (1, 1, 0): 31522821621322,
    (1, 1, 1): 2825452179757,
    (1, 1, 2): 113127425502,
    (1, 1, 3): 2678383429,
    (1, 1, 4): 34809784,
    (2, 0, 0): 25085510141830,
    (2, 0, 1): 3554320338295,
    (2, 0, 2): 172470718369,
    (2, 0, 3): 4573896311,
    (2, 0, 4): 62430831,
    (2, 1, 0): 54626819931931,
    (2, 1, 1): 3782895450876,
    (2, 1, 2): 115076284277,
    (2, 1, 3): 1670869654,
    (2, 2, 0): 18900262499804,
    (2, 2, 1): 978527939432,
    (2, 2, 2): 17991175769,
    (3, 0, 0): 13416285706335,
    (3, 0, 1): 1841103366263,
    (3, 0, 2): 77401071404,
    (3, 0, 3): 1325810217,
    (3, 1, 0): 28854626828196,
    (3, 1, 1): 1561682999276,
    (3, 1, 2): 29181564973,
    (3, 2, 0): 15797532043694,
    (3, 2, 1): 503752921531,
    (3, 3, 0): 1904220238138,
    (4, 0, 0): 2151292585054,
    (4, 0, 1): 703508494751,
    (4, 0, 2): 22525033479,
    (4, 1, 0): 9828670770278,
    (4, 1, 1): 313330897717,
    (4, 2, 0): 3747853346685,
    (5, 0, 1): 317370039690,
    (5, 1, 0): 952110119069,
    (6, 0, 0): 3808440476274,
    (4, 2): 3877576293806,
    (5, 1): 182805142861218,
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


def upper():
    m = LIMIT
    assert N == 2*W and m == 47860 and m % 2 == 0
    assert len(COEFF) == 49
    floor = 0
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
        return sum(c*(kernel(idx, r, j, t) + kernel(idx, r, t, j))
                   for idx, c in COEFF.items())

    diagonal = score(0, 0, 0)
    off = [score(r, j, t) for r in range(W+1)
           for j in range(W-r+1) for t in range(W-r+1) if 2*r+j+t >= D]
    assert len(off) == 345
    assert floor == 400488251902464788269920
    assert diagonal == 4785913464920545120 and max(off) == 74841733928116
    gap = floor - m*diagonal - m*(m-1)*max(off)
    assert gap == 7066432382922424880 and gap > 0
    return m//2 - 1


if __name__ == "__main__":
    words, own, pairs = lower()
    hi = upper()
    assert hi == 23929
    record = json.dumps(dict(table="GC,RC", n=N, d=D, w=W, size=M, upper_bound=hi,
                             self_distances=own, unordered_distances=pairs,
                             words=words), separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
