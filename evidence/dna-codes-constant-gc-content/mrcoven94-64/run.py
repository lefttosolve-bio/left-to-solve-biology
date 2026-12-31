"""Integer certificates for ordinary A_4^GC(18,11,9)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb, perm
from operator import ne

N, D, W = 18, 11, 9
ROWS = (80074, 156564, 54625, 49714, 70700, 141337, 206477, 183571, 105062)
SHIFT = 233471
OFFSET = 1022


def lower():
    assert (N, D, W) == (18, 11, 9)
    assert len(ROWS) == 9 and all(0 <= x < 1 << N for x in (*ROWS, SHIFT))
    low = [0]
    for row in ROWS:
        low += [x ^ row for x in low]
    parent = [(513*i ^ (63*v), t ^ (SHIFT*v))
              for i, t in enumerate(low) if (i & 63).bit_count() % 2 == 0
              for v in (0, 1)]
    assert len(parent) == len(set(parent)) == 512
    assert min((g | t).bit_count() for g, t in parent if g or t) == D
    strings = []
    for g, t in parent:
        g ^= OFFSET
        assert 0 <= g < 1 << N and 0 <= t < 1 << N
        strings.append("".join("ATCG"[2*((g >> j) & 1) + ((t >> j) & 1)]
                               for j in range(N)))
    assert len(set(strings)) == 512
    weights = [s.count("G") + s.count("C") for s in strings]
    assert Counter(weights) == {5: 48, 9: 416, 13: 48}
    words = sorted(s for s, w in zip(strings, weights, strict=True) if w == W)
    assert len(set(words)) == len(words) == 416 > max(282, 2*133, 2*198)
    for s in words:
        assert len(s) == 18 and set(s) <= set("ACGT")
        assert sum(c in "GC" for c in s) == 9
    hist = [0]*(N+1)
    for x, y in combinations(words, 2):
        h = sum(map(ne, x, y))
        assert 11 <= h <= 18
        hist[h] += 1
    assert sum(hist) == comb(len(words), 2) == 86320
    assert hist[D:] == [15888, 12752, 15888, 13392, 16016, 4992, 6864, 528]
    return words, hist


# Triples index Gram kernels. Quadruples index integer occupancy cuts.
COEFF = {
    (0, 0, 2): 8189370,
    (0, 0, 3): 447525,
    (0, 0, 4): 8585,
    (1, 0, 0): 3656644992,
    (1, 0, 1): 428461488,
    (1, 0, 2): 21829122,
    (1, 0, 3): 429012,
    (1, 1, 0): 3817352448,
    (1, 1, 1): 245601720,
    (1, 1, 2): 5346432,
    (2, 0, 0): 1895811372,
    (2, 0, 1): 241663500,
    (2, 0, 2): 6698952,
    (2, 1, 0): 3967052544,
    (2, 1, 1): 149700096,
    (2, 2, 0): 561375360,
    (3, 0, 0): 906220224,
    (3, 0, 1): 56360304,
    (3, 1, 0): 1122750720,
    (3, 0, 1, 0): 2218769280,
    (4, 0, 0, 0): 17964011520,
}


@cache
def sign_sum(u, j, a):
    return sum((-1)**i * comb(j, i) * comb(u-j, a-i) for i in range(a+1))


@cache
def contrast(u, r, a, b, ell):
    return sum((-1)**i * comb(ell, i) * perm(u-a, ell-i)
               * perm(u-b, ell-i) * perm(r, i)**2 for i in range(ell+1))


def kernel(key, r, j, t):
    a, b = key[:2]
    u = W-r
    if u < max(a, b):
        return 0
    if len(key) == 4:
        # Only exact GC letters and further GC positions occur before exchange.
        return comb(u-j, a)*comb(u-a, key[2])
    return sign_sum(u, j, a)*sign_sum(u, t, b)*contrast(u, r, a, b, key[2])


def score(r, j, t):
    return sum(c*(kernel(key, r, j, t) + kernel(key, r, t, j))
               for key, c in COEFF.items())


def guaranteed(m):
    total = 0
    assert N == 2*W and len(COEFF) == 21
    for key, c in COEFF.items():
        assert type(c) is int and c > 0
        assert all(type(i) is int and i >= 0 for i in key) and sum(key) > 0
        if len(key) == 3:
            a, b, ell = key
            assert max(a, b) + ell <= W
        else:
            a, b, p, q = key
            assert b == q == 0 and a+p <= W
            cells = comb(N, a)*comb(N-a, p)*2**a
            hits = m*comb(W, a)*comb(W-a, p)
            k, e = divmod(hits, cells)
            total += 2*c*((cells-e)*k*k + e*(k+1)**2)
    return total


def binary_rank():
    # Each term (a,b) represents the product of x-bits in a and y-bits in b.
    # One letter is encoded with bits 1 and 2. Over F_2 the mismatch is
    # (x1+y1) + (x2+y2) + (x1+y1)(x2+y2).
    terms = ((1, 0), (2, 0), (3, 0), (0, 1), (0, 2), (0, 3), (1, 2), (2, 1))
    for x, y in product(range(4), repeat=2):
        assert sum((x & a) == a and (y & b) == b for a, b in terms) % 2 == (x != y)

    # Coefficient matrix of 1 + sum_{i<j} mismatch_i mismatch_j.
    # Index only the column monomials that occur.
    columns = {0: 0}
    rows = {0: 1}
    for i, j in combinations(range(N), 2):
        for (a, b), (c, d) in product(terms, repeat=2):
            left = (a << (2*i)) | (c << (2*j))
            right = (b << (2*i)) | (d << (2*j))
            bit = columns.setdefault(right, len(columns))
            rows[left] = rows.get(left, 0) ^ (1 << bit)
    pivots = {}
    for row in rows.values():
        while row:
            k = row.bit_length() - 1
            if k not in pivots:
                pivots[k] = row
                break
            row ^= pivots[k]
    return len(pivots)


def upper():
    m = 3598
    floor = guaranteed(m)
    diagonal = score(0, 0, 0)
    off = [(2*r+j+t, score(r, j, t)) for r in range(W+1)
           for j in range(W-r+1) for t in range(W-r+1) if 2*r+j+t >= D]
    assert len(off) == 226
    peak = max(s for h, s in off)
    # The binary matrix has ones on the diagonal and on the following exceptions.
    exceptional = {h for h in range(D, N+1) if comb(h, 2) % 2 == 0}
    assert exceptional == {12, 13, 16, 17}
    penalty = peak - max(s for h, s in off if h in exceptional)
    assert diagonal == 31137212695680 and peak == 14562737280
    assert penalty == 14970009600
    for h, s in off:
        assert s <= peak - penalty*(h in exceptional)
    # A random ordering gives an identity submatrix of expected order
    # at least m*m/(m+B), with B the ordered exceptional pair count.
    rank = binary_rank()
    assert rank == 704
    required = (m*m + rank-1)//rank - m
    assert required == 14791 and (m+required-1)*rank < m*m <= (m+required)*rank
    cap = m*diagonal + m*(m-1)*peak - required*penalty
    assert floor == 300288564550840320
    assert floor - cap == 7261429593600 > 0
    return m-1, dict(excluded=m, rank=rank, required_pairs=required,
                     diagonal=diagonal, peak=peak, penalty=penalty,
                     floor=floor, cap=cap, gap=floor-cap)


if __name__ == "__main__":
    words, hist = lower()
    hi, proof = upper()
    assert hi == 3597
    record = json.dumps(dict(table="GC", n=N, d=D, w=W, size=len(words),
                             lower_bound=len(words), upper_bound=hi, min_distance=D,
                             unordered_distances=hist, certificate=proof, words=words),
                        separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(hi)]})
    assert record.isascii() and len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
