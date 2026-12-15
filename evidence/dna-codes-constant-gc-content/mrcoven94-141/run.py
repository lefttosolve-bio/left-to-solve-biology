"""Ordinary A_4^GC(10,5,5). Exact lower, affine-family and upper certificates."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from itertools import combinations
from math import comb, perm

N, D, W = 10, 5, 5
LOWER, UPPER = 528, 1234
ROWS = (17776, 149792, 168752, 74352, 33347, 82773, 49705, 394080, 524752, 901488)


def witness():
    assert (N, D, W) == (10, 5, 5)
    assert len(ROWS) == 10 and all(0 < x < 2**20 for x in ROWS)
    parent = span(ROWS)
    assert len(set(parent)) == 1024
    assert min(((x | (x >> 10)) & 1023).bit_count() for x in parent[1:]) == 5
    counts = Counter((x ^ 16) & 1023 for x in parent)
    masks = {g for g in range(1024) if (g & 15).bit_count() % 2 == 0
             and (g >> 4).bit_count() % 2 == 1}
    assert counts == {g: 4 for g in masks}
    words = []
    for x in parent:
        g, s = (x ^ 16) & 1023, x >> 10
        if g.bit_count() == W:
            words.append(''.join('ACTG'[((g >> i) & 1) + 2*((s >> i) & 1)]
                                 for i in range(N)))
    words.sort()
    assert len(words) == len(set(words)) == LOWER
    for word in words:
        assert len(word) == N and set(word) <= set('ACGT')
        assert word.count('G') + word.count('C') == W
    hist = [0] * (N + 1)
    for x, y in combinations(words, 2):
        d = sum(a != b for a, b in zip(x, y, strict=True))
        assert D <= d <= N
        hist[d] += 1
    assert sum(hist) == comb(LOWER, 2) and hist[D] > 0
    return words, hist


def span(rows):
    values = [0]
    for row in rows:
        values += [row ^ x for x in values]
    return values


def additive_bound():
    # Six-symbol tails, in two six-bit planes. The eight-word kernel
    # has six different one-dimensional coordinate kernels.
    tail = span([1070, 2581, 3520])

    def weight(x):
        return ((x | x >> 6) & 63).bit_count()

    assert len(set(tail)) == 8 and min(map(weight, tail[1:])) == 5
    assert {next(i for i in range(1, 8) if not tail[i] & (65 << j))
            for j in range(6)} == set(range(1, 7))
    # Low nine bits give linear quotient representatives.
    assert {x >> 9 for x in tail} == set(range(8))
    reps = range(512)
    dist = [min(weight(x ^ t) for t in tail) for x in reps]
    assert max(dist) == 4
    far = [x for x in reps if dist[x] == 4]

    # A relation on at most three coordinates would leave a free
    # fourth position, with three choices
    # for its nonzero letter and a single change elsewhere.
    free = 0
    for x, y in combinations(far, 2):
        if dist[x ^ y] == 4:
            free += 1
            assert not any(min(dist[z ^ x], dist[z ^ y], dist[z ^ x ^ y]) >= 3
                           for z in far)

    # Only the case of a four-position check and total parity remains.
    # Each mask is a choice of one nonzero GC functional per tail symbol.
    def orth(m, vs):
        return all((m & v).bit_count() % 2 == 0 for v in vs)

    masks = [m for m in range(4096) if weight(m) == 6 and orth(m, tail)]
    quads = tested = exceptional = 0
    pairs = list(combinations(range(4), 2))
    for q in combinations(far, 4):
        if any(dist[q[i] ^ q[j]] < 3 for i, j in pairs):
            continue
        sums = span(q)
        if not sums[15] or any(dist[sums[15 ^ (1 << i)]] < 2 for i in range(4)):
            continue
        quads += 1
        for m in masks:
            if not orth(m, q):
                continue
            tested += 1
            # Additional even checks would have to restrict on the tail
            # to a nonempty proper submask of m. Take one per complement.
            parts = span([m & (65 << i) for i in range(6)])
            extra = [s for s in parts[1:32] if orth(s, tail) and orth(s, q)]
            if not extra:
                continue
            exceptional += 1
            assert len(extra) == 1 and weight(extra[0]) == 3
            sub = extra[0]
            # A weight-four check must take one of the four positions.
            # Precompute allowable tail cosets for each pair of GC bits.
            choices = {}
            for i, j in pairs:
                bits = (1 << i) | (1 << j)
                req = [(x, 3 - (k & ~bits).bit_count()) for k, x in enumerate(sums)]
                options = [z for z in reps if (z & m).bit_count() % 2 == 0
                           and all(dist[z ^ x] >= d for x, d in req)]
                for h in (0, 1):
                    choices[i, j, h] = {z for z in options if (z & sub).bit_count() % 2 == h}
            for k in range(4):
                def allowed(i, j):
                    return choices[i, j, int(k in (i, j))]
                for x in allowed(0, 1):
                    for y in allowed(0, 2):
                        if x ^ y not in allowed(1, 2):
                            continue
                        for z in allowed(0, 3):
                            if x ^ z in allowed(1, 3) and y ^ z in allowed(2, 3):
                                assert x ^ y ^ z in sums  # forbidden zero tail

    assert (len(far), free, quads, tested, exceptional) == (45, 24, 1434, 7560, 246)
    # The sign sum on weight-five masks for a check of each weight.
    coeff = [kraw(10, 5, j) for j in range(11)]
    assert coeff == [252, 0, -28, 0, 12, 0, -12, 0, 28, 0, -252]
    assert 252 + 7 * 28 < LOWER == 2 * (252 + 12)
    return dict(free=free, quads=quads, tested=tested, exceptional=exceptional,
                maximum=LOWER)


PSD = {
    (0, 0, 2): 1344,
    (0, 0, 3): 350,
    (0, 0, 4): 81,
    (0, 0, 5): 28,
    (0, 1, 0): 28800,
    (0, 1, 1): 11520,
    (0, 1, 2): 2232,
    (0, 1, 3): 288,
    (0, 2, 0): 64800,
    (0, 2, 1): 16800,
    (0, 2, 2): 2400,
    (0, 4, 0): 100800,
    (0, 5, 0): 1209600,
    (1, 0, 0): 13440,
    (1, 0, 1): 7680,
    (1, 0, 2): 1656,
    (1, 0, 3): 224,
    (1, 1, 0): 138240,
    (1, 1, 1): 30240,
    (1, 1, 2): 4080,
    (1, 1, 3): 420,
    (1, 2, 0): 103680,
    (1, 2, 1): 11520,
    (1, 3, 0): 80640,
    (2, 0, 0): 51840,
    (2, 0, 1): 13440,
    (2, 0, 2): 1920,
    (2, 1, 0): 103680,
    (2, 1, 1): 11520,
    (2, 2, 0): 90720,
    (2, 2, 3): 2520,
    (2, 3, 2): 30240,
    (3, 1, 0): 80640,
    (3, 2, 2): 30240,
    (3, 3, 2): 30240,
    (4, 0, 0): 141120,
    (4, 4, 0): 302400,
    (5, 0, 0): 1209600,
    (5, 5, 0): 2419200,
}
OCC = {
    (0, 4, 0, 0): 3225600,
    (1, 3, 0, 0): 645120,
    (3, 0, 1, 0): 322560,
    (3, 1, 0, 0): 645120,
    (4, 0, 0, 0): 2580480,
}
BALL = 19353600


def kraw(n, a, j):
    return sum((-1)**i * comb(j, i) * comb(n-j, a-i) for i in range(a+1))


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


def parity_floor(m):
    # h GC masks occur an odd number of times. Use only sign features.
    assert m % 2 == 1
    one = sum(w * comb(W, a) * comb(N-W, b)
              for (a, b, ell), w in PSD.items() if ell == 0)
    full = PSD[5, 5, 0] + PSD[5, 0, 0] + PSD[0, 5, 0]
    return min([one] + [h * full + max(0, 25*h - h*(h-1)) * PSD[4, 4, 0]
                        for h in range(3, comb(N, W)+1, 2)])


def upper_bound():
    m = UPPER + 1
    assert all(len(z) == 3 and z[0]+z[2] <= W and z[1]+z[2] <= N-W for z in PSD)
    assert all(len(z) == 4 and z[0]+z[2] <= W and z[1]+z[3] <= N-W for z in OCC)
    weights = PSD | OCC
    for z, weight in weights.items():
        assert all(type(x) is int and x >= 0 for x in (*z, weight))
        assert weight > 0 and sum(z) > 0
    assert type(BALL) is int and BALL > 0 and 2*2 < D

    def score(r, j, t):
        return sum(w * kernel(z, r, j, t) for z, w in weights.items())

    diag = score(0, 0, 0)
    allowed = []
    for r in range(W + 1):
        for j in range(W - r + 1):
            for t in range(N - W - r + 1):
                if 2*r+j+t >= D:
                    # Complement each letter of x without reversing it.
                    near = N - j - t <= 2
                    allowed.append(score(r, j, t) - BALL * near)
    off = max(allowed)
    floor = sum(w * collisions(z, m) for z, w in OCC.items())
    parity = parity_floor(m)
    gap = floor + parity - m*(diag + BALL) - m*(m-1)*off
    assert len(allowed) == 69 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, budget=BALL,
                max_off=off, occupancy=floor, parity=parity, gap=gap)


def main():
    words, hist = witness()
    result = dict(problem='dna-codes-constant-gc-content', table='GC',
                  variant='ordinary-gc', n=N, d=D, w=W, size=len(words),
                  words=words, unordered_distances=hist,
                  affine=additive_bound(), dual=upper_bound())
    print(json.dumps(result, separators=(',', ':')))
    print(json.dumps({'interval': [str(LOWER), str(UPPER)]}))


if __name__ == '__main__':
    main()
