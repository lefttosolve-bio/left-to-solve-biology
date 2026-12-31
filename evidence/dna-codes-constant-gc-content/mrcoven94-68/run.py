"""Ordinary constant-GC (18,13,9). Run in Python 3.12 without optimization."""
if not __debug__:
    raise SystemExit(1)

import json
from itertools import combinations
from math import comb, perm
from operator import ne

N, D, W = 18, 13, 9
SEEDS = ((6751, 99874), (6124, 69753))


def translate(mask, p, q):
    # Two copies of the affine plane of order three, in row-major order.
    assert 0 <= mask < 1 << 18
    result = 0
    for j in range(18):
        plane, k = divmod(j, 9)
        row, col = divmod(k, 3)
        dest = 9*plane + 3*((row+p) % 3) + (col+q) % 3
        result |= ((mask >> j) & 1) << dest
    return result


def lower():
    assert (N, D, W) == (18, 13, 9)
    words = []
    for g, t in SEEDS:
        for p in range(3):
            for q in range(3):
                a, b = translate(g, p, q), translate(t, p, q)
                digits = [2*((a >> i) & 1) + ((b >> i) & 1) for i in range(N)]
                for shift in range(4):
                    words.append("".join("ATCG"[v ^ shift] for v in digits))
    words.sort()
    assert len(words) == len(set(words)) == 72 > max(46, 2*21)
    for word in words:
        assert len(word) == 18 and set(word) <= set("ACGT")
        assert sum(ch in "CG" for ch in word) == 9
    hist = [0]*(N+1)
    for x, y in combinations(words, 2):
        h = sum(map(ne, x, y))
        assert 13 <= h <= 18
        hist[h] += 1
    assert sum(hist) == comb(72, 2) == 2556
    assert hist[13:] == [1512, 648, 288, 0, 0, 108]
    return words, hist

# Weighted sum of Gram matrices. A quadruple indicates an occupancy kernel.
COEFF = {
    (0, 0, 2): 11,
    (1, 0, 0): 768,
    (1, 0, 1): 352,
    (1, 1, 0): 2176,
    (2, 0, 0): 1632,
    (2, 0, 0, 0): 10880,
}


def signs(u, j, a):
    return sum((-1)**i * comb(j, i) * comb(u-j, a-i) for i in range(a+1))


def kernel(key, r, j, t):
    u = W-r
    a, b, ell = key[:3]
    if u < max(a, b):
        return 0
    if len(key) == 4:
        assert key == (2, 0, 0, 0)
        return comb(u-j, 2)
    contrast = sum((-1)**i * comb(ell, i) * perm(u-a, ell-i)
                   * perm(u-b, ell-i) * perm(r, i)**2 for i in range(ell+1))
    return signs(u, j, a)*signs(u, t, b)*contrast


def score(r, j, t):
    return sum(c*(kernel(k, r, j, t)+kernel(k, r, t, j)) for k, c in COEFF.items())


def balanced(hits, bins):
    # Least number of unordered collisions in these bins.
    q, e = divmod(hits, bins)
    return bins*comb(q, 2)+e*q


def forbidden(a, b):
    # Choose a neighbors at distance 18 and b at distance 17 from one word.
    # Repeat each of them x and y times respectively.
    for x, y in ((1, 1), (2, 1), (3, 2)):
        size = a*x + b*y
        hits = b*y
        floor = balanced(hits, N) + balanced(N*size-hits, 3*N)
        cap = 5*comb(size, 2) + 13*(a*comb(x, 2)+b*comb(y, 2))
        if floor > cap:
            return True

    # Weighted pairs for the two remaining cases. Ignore the center's
    # symbol in each coordinate, so there are 54 bins.
    for A, B, C, U, V, L in ((9, 6, 4, 39, 27, 105), (4, 3, 2, 16, 12, 40)):
        assert min(A, B, C) >= 0

        def pairs(i, j):
            return A*comb(i, 2) + B*i*j + C*comb(j, 2)

        floor = N*a*U + (N-1)*b*V - 3*N*L
        if floor > 5*pairs(a, b):
            if all(pairs(i, j) >= U*i + V*j - L
                   for i in range(a+1) for j in range(b+1)):
                return True
    return False


def local_bound(m):
    # Every violating row would contain one of the following subsets.
    frontier = [(a, max(0, (62-5*a)//2 + 1)) for a in range(14)]
    assert all(forbidden(a, b) for a, b in frontier)
    for x in range(m):
        for y in range(m-x):
            assert 5*x+2*y <= 62 or any(a <= x and b <= y for a, b in frontier)
    return 62


def upper():
    m = 151
    assert N == 2*W == 18 and D == 13
    for key, value in COEFF.items():
        assert type(value) is int and value > 0
        assert all(type(i) is int and i >= 0 for i in key)
        if len(key) == 3:
            a, b, ell = key
            assert max(a, b)+ell <= W
        else:
            assert key == (2, 0, 0, 0)

    # Ordered sum of the occupancy kernels for exact GC and exact AT pairs.
    bins = 4*comb(N, 2)
    hits = m*comb(W, 2)
    occupancy = 2*COEFF[2, 0, 0, 0]*(hits+2*balanced(hits, bins))
    # Each coordinate pair has an odd number of words in at least one
    # class pattern. Mixed-class features count twice after symmetrizing.
    assert m % 2 == 1
    odd = comb(N, 2)*min(COEFF[2, 0, 0], 2*COEFF[1, 1, 0])
    floor = occupancy + odd
    assert (occupancy, odd, floor) == (1052052480, 249696, 1052302176)

    diagonal = score(0, 0, 0)
    off = [(2*r+j+t, score(r, j, t)) for r in range(W+1)
           for j in range(W-r+1) for t in range(W-r+1) if 2*r+j+t >= D]
    assert len(off) == 153 and diagonal == 1837440
    assert set(off) == {(13, 27008), (14, 9600), (15, 9600),
                        (16, 27008), (17, 61824), (18, 114048)}
    base, unit = 27008, 17408
    for h, value in off:
        assert value <= base + unit*(5*(h == 18) + 2*(h == 17))
    limit = local_bound(m)
    cap = m*(diagonal + (m-1)*base + unit*limit)
    assert cap == 1052158336 and floor-cap == 143840 > 0
    return m-1, dict(excluded=m, diagonal=diagonal, local_limit=limit,
                     occupancy=occupancy, parity=odd, floor=floor, cap=cap,
                     gap=floor-cap)


if __name__ == "__main__":
    words, histogram = lower()
    hi, proof = upper()
    assert hi == 150
    record = json.dumps(dict(table="GC", n=N, d=D, w=W, size=len(words),
                             lower_bound=len(words), upper_bound=hi, min_distance=D,
                             unordered_distances=histogram, certificate=proof,
                             words=words), separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(hi)]})
    assert record.isascii() and len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)
