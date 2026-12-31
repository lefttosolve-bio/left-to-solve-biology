"""A_4^{GC,RC}(18,11,9). Self-contained lower and upper certificates."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from functools import cache
from math import comb, perm

N, D, W, M = 18, 11, 9, 198
F = (1 << N) - 1
P = (1, 0, 3, 2, 5, 4, 6, 7, 8)
ORDER = (*range(9), *(9+i for i in reversed(P)))
B = (420, 381, 235, 280, 213, 458, 110, 5, 380)
COMP = str.maketrans("ACGT", "TGCA")


def rc(word):
    return word[::-1].translate(COMP)


def permute(x):
    return sum(((x >> i) & 1) << P[i] for i in range(9))


def literal(g, t):
    assert 0 <= g <= F and 0 <= t <= F
    t ^= 221
    return "".join("ATCG"[2*((g >> i) & 1) + ((t >> i) & 1)] for i in ORDER)


def construct():
    assert sorted(ORDER) == list(range(N))
    H = [0]
    for i in range(9):
        row = B[i] | (permute(B[P[i]]) << 9)
        H += [x ^ row for x in H]
    assert len(H) == 512 and H[511] == 140066
    base = [(513*i, h) for i, h in enumerate(H) if (i & 255).bit_count() % 2 == 0]
    parent = base + [(g ^ 255, t ^ 12920) for g, t in base]
    assert len(set(parent)) == len(parent) == 512
    assert min((g | t).bit_count() for g, t in parent if g or t) == D
    words = {literal(g ^ 511, t) for g, t in parent}
    assert len(words) == 512 and set(map(rc, words)) == words
    assert Counter(x.count("C") + x.count("G") for x in words) == {
        1: 2, 5: 56, 9: 396, 13: 56, 17: 2
    }
    return {x for x in words if x.count("C") + x.count("G") == W}


def lower():
    assert (N, D, W, M) == (18, 11, 9, 198) and M > 133
    layer = construct()
    reps = sorted(x for x in layer if x < rc(x))
    mates = [rc(x) for x in reps]
    doubled = reps + mates
    assert len(reps) == M and set(doubled) == layer
    assert len(set(doubled)) == len(doubled) == 2*M
    own, pairs = [0]*(N+1), [0]*(N+1)
    for x, y in zip(reps, mates, strict=True):
        assert rc(y) == x
        h = sum(a != b for a, b in zip(x, y, strict=True))
        assert D <= h <= N and h % 2 == 0
        own[h] += 1
    assert sum(own) == M and own[D:] == [0, 70, 0, 64, 0, 16, 0, 48]

    # Compare the literal strings, including every pair of mates.
    for i, x in enumerate(doubled):
        assert len(x) == N and set(x) <= set("ACGT")
        assert x.count("C") + x.count("G") == W
        for y in doubled[:i]:
            h = sum(a != b for a, b in zip(x, y, strict=True))
            assert D <= h <= N
            pairs[h] += 1
    assert sum(pairs) == comb(2*M, 2) == 78210
    assert pairs[D:] == [11472, 15630, 12888, 13932, 11904, 8274, 2904, 1206]
    return reps, own, pairs


LIMIT = 3606
COEFF = {
    (0, 0, 2): 948451588,
    (0, 0, 3): 51830092,
    (0, 0, 4): 994271,
    (1, 0, 0): 423494206469,
    (1, 0, 1): 49622251616,
    (1, 0, 2): 2528138969,
    (1, 0, 3): 49686009,
    (1, 1, 0): 442106534628,
    (1, 1, 1): 28444354250,
    (1, 1, 2): 619196827,
    (2, 0, 0): 219563324948,
    (2, 0, 1): 27988249444,
    (2, 0, 2): 775838882,
    (2, 1, 0): 459444045790,
    (2, 1, 1): 17337511162,
    (2, 2, 0): 65015666857,
    (3, 0, 0): 104953862212,
    (3, 0, 1): 6527366554,
    (3, 1, 0): 130031333714,
    (3, 0, 1, 0): 256966683292,
    (4, 0, 0, 0): 2080501339425,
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




def upper():
    m = LIMIT
    assert m == 3606 and N == 2*W and len(COEFF) == 21
    floor = 0
    for idx, c in COEFF.items():
        assert type(c) is int and c > 0
        assert all(type(i) is int and i >= 0 for i in idx) and sum(idx) > 0
        if len(idx) == 3:
            a, b, ell = idx
            assert max(a, b)+ell <= W
        else:
            a, b, p, q = idx
            assert a+p <= W and b+q <= W
            floor += 2*c*collisions(idx, m)

    def score(r, j, t):
        return sum(c*(kernel(idx, r, j, t) + kernel(idx, r, t, j))
                   for idx, c in COEFF.items())

    diagonal = score(0, 0, 0)
    off = [score(r, j, t) for r in range(W+1)
           for j in range(W-r+1) for t in range(W-r+1) if 2*r+j+t >= D]
    assert len(off) == 226
    assert floor == 34934271317006301432
    assert diagonal == 3606155144755134 and max(off) == 1686583080558
    gap = floor - m*diagonal - m*(m-1)*max(off)
    assert gap == 5519853505094688 and gap > 0
    return m//2 - 1


if __name__ == "__main__":
    words, own, pairs = lower()
    hi = upper()
    assert hi == 1802
    record = json.dumps(dict(table="GC,RC", n=N, d=D, w=W, size=M, upper_bound=hi,
                             self_distances=own, unordered_distances=pairs,
                             words=words), separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
