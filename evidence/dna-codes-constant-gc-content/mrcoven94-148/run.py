"""An ordinary constant-GC code and an exact upper certificate."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import defaultdict
from itertools import combinations
from math import comb, perm

N, D, W = 9, 4, 4
LOWER, UPPER = 736, 1397
ROWS = (
    (27, 0), (39, 45), (45, 10), (53, 5), (54, 10),
    (58, 23), (78, 36), (86, 51), (92, 15), (99, 54),
    (105, 17), (113, 30), (135, 0), (141, 39), (149, 40),
    (154, 58), (170, 63), (172, 57), (180, 54), (195, 27),
    (201, 60), (209, 51), (216, 0), (226, 5), (228, 3),
    (240, 45), (269, 20), (270, 3), (277, 27), (278, 20),
    (284, 40), (291, 17), (325, 46), (330, 24), (338, 15),
    (344, 51), (356, 48), (360, 6), (387, 60), (390, 58),
    (393, 27), (401, 20), (418, 34), (424, 5), (432, 10),
    (452, 29),
)
DUAL = {
    (0, 1, 0): 2917728,
    (0, 1, 1): 928746,
    (0, 1, 2): 212040,
    (0, 1, 3): 54894,
    (0, 1, 4): 22617,
    (0, 2, 0): 2980800,
    (0, 2, 1): 794880,
    (0, 2, 2): 115920,
    (0, 3, 0): 4167072,
    (0, 3, 1): 1735020,
    (0, 3, 2): 693252,
    (1, 0, 0): 4987800,
    (1, 0, 1): 1494360,
    (1, 0, 2): 310500,
    (1, 0, 3): 75460,
    (1, 1, 0): 6998400,
    (1, 1, 1): 1866240,
    (1, 1, 2): 272160,
    (1, 2, 0): 7922880,
    (1, 2, 1): 2200800,
    (1, 2, 2): 330120,
    (1, 3, 0): 5281920,
    (1, 3, 1): 1320480,
    (2, 0, 0): 6120000,
    (2, 0, 1): 1555200,
    (2, 0, 2): 25200,
    (2, 1, 0): 8568000,
    (2, 1, 1): 2142000,
    (2, 2, 0): 6531840,
    (2, 2, 1): 1632960,
    (2, 3, 0): 201600,
    (2, 3, 1): 151200,
    (2, 3, 2): 100800,
    (2, 4, 1): 8164800,
    (3, 0, 0): 2419200,
    (3, 1, 0): 4687200,
    (3, 3, 1): 8164800,
    (3, 4, 1): 16329600,
    (3, 5, 0): 8316000,
    (4, 1, 0): 181440,
    (4, 3, 0): 15815520,
    (0, 3, 0, 2): 8870400,
    (0, 4, 0, 0): 130636800,
    (1, 3, 0, 1): 24998400,
    (3, 1, 0, 0): 55641600,
}


def syndrome(s):
    return sum(((s & mask).bit_count() & 1) << i
               for i, mask in enumerate((7, 56, 448, 73, 146, 292)))


def distance(x, y):
    v = x ^ y
    return ((v & 511) | (v >> 9)).bit_count()


def witness(fibers):
    assert len(ROWS) == len(dict(ROWS)) == 46
    assert len(fibers) == 32 and all(len(v) == 16 for v in fibers.values())
    code = [g | (s << 9) for g, z in ROWS for s in fibers[z]]
    words = [''.join('ACTG'[((x >> i) & 1) + 2*((x >> (9+i)) & 1)]
                     for i in range(N)) for x in code]
    assert len(set(code)) == len(set(words)) == len(words) == LOWER
    for word in words:
        assert len(word) == N and set(word) <= set('ACGT')
        assert sum(c in 'GC' for c in word) == W
    hist = [0]*(N+1)
    for x, y in combinations(words, 2):
        hist[sum(a != b for a, b in zip(x, y))] += 1
    assert not any(hist[:D]) and hist[D] > 0 and sum(hist) == comb(LOWER, 2)
    return code, words, hist


def assignments(fibers):
    # Encode each edge by all affine parity tests on the first five bits.
    constraints = {}
    for p, q in combinations(range(N), 2):
        h = (1 << p) | (1 << q)
        good = {z & 31 for z, signs in fibers.items()
                if all((h | s).bit_count() >= D for s in signs)}
        tests = [v for v in range(1, 32)
                 if all((v & z).bit_count() % 2 for z in good)]
        assert good == {z for z in range(32)
                        if all((v & z).bit_count() % 2 for v in tests)}
        constraints[h] = tests
    basis = {}
    equations = 0
    for i, j in combinations(range(len(ROWS)), 2):
        for v in constraints.get(ROWS[i][0] ^ ROWS[j][0], ()):
            equations += 1
            row = (v << (5*i+1)) | (v << (5*j+1)) | 1
            while row:
                k = row.bit_length()
                assert k > 1
                if k not in basis:
                    basis[k] = row
                    break
                row ^= basis[k]
    assert equations == 388 and len(basis) == 215
    return dict(equations=equations, rank=len(basis),
                assignments=1 << (5*len(ROWS)-len(basis)))


def bits(h):
    while h:
        yield h & -h
        h &= h-1


def exchanges(code, fibers):
    limit = 9
    index = {x: i for i, x in enumerate(code)}
    pool = []
    hist = [0]*(len(code)+1)
    for g in range(512):
        if g.bit_count() != W:
            continue
        for z, signs in sorted(fibers.items()):
            x = g | (signs[0] << 9)
            if x in index:
                continue
            hits = [y for y in code if distance(x, y) < D]
            hist[len(hits)] += 16
            if len(hits) <= limit:
                for h in fibers[0]:
                    mask = sum(1 << index[y ^ (h << 9)] for y in hits)
                    pool.append((mask, x ^ (h << 9)))
    assert not hist[0] and sum(hist) == comb(N, W)*512 - LOWER
    pool.sort(key=lambda item: item[0].bit_count())  # stable, keeps blocks together
    incident = defaultdict(list)
    for i, (hit, x) in enumerate(pool):
        for b in bits(hit):
            incident[b].append(i)
    counts = [0]*(limit+1)
    seen = set()

    def visit(chosen, hit, single):
        if chosen in seen:
            return
        seen.add(chosen)
        assert len(chosen) <= hit.bit_count() <= limit
        counts[len(chosen)] += 1
        if single:
            candidates = incident[single & -single]
        else:
            candidates = {i for b in bits(hit) for i in incident[b]}
        for i in candidates:
            if i <= seed or i in chosen:
                continue
            neighbor, x = pool[i]
            merged = hit | neighbor
            if merged.bit_count() > limit:
                continue
            if all(distance(x, pool[j][1]) >= D for j in chosen):
                visit(chosen | {i}, merged, (single & ~neighbor) | (neighbor & ~hit))

    # Translate one word in the first occupied outside block to its first index.
    for seed in range(0, len(pool), 16):
        seen.clear()
        hit = pool[seed][0]
        visit(frozenset((seed,)), hit, hit)
    assert counts == [0, 2487, 11612, 9840, 1907, 267, 8, 0, 0, 0]
    return dict(limit=limit, visits=counts, conflicts=hist[:1+max(i for i,x in enumerate(hist) if x)])


def kraw(u, a, j):
    return sum((-1)**i * comb(j, i) * comb(u-j, a-i) for i in range(a+1))


def kernel(key, r, j, t):
    u, v = W-r, N-W-r
    a, b, ell = key[:3]
    if a > u or b > v:
        return 0
    if len(key) == 4:
        return comb(u-j, a)*comb(v-t, b)*comb(u-a, ell)*comb(v-b, key[3])
    contrast = sum((-1)**i * comb(ell, i) * perm(u-a, ell-i)
                   * perm(v-b, ell-i) * perm(r, i)**2 for i in range(ell+1))
    return kraw(u, a, j)*kraw(v, b, t)*contrast


def upper():
    m = UPPER+1
    floor = 0
    for key, weight in DUAL.items():
        assert all(type(i) is int and i >= 0 for i in (*key, weight)) and weight > 0
        assert len(key) in (3, 4) and kernel(key, 0, 0, 0) > 0
        if len(key) == 4:
            a, b, c, e = key
            bins = (comb(N, a)*comb(N-a, b)*comb(N-a-b, c)
                    * comb(N-a-b-c, e)*2**(a+b))
            q, s = divmod(m*kernel(key, 0, 0, 0), bins)
            floor += weight*((bins-s)*q*q + s*(q+1)**2)

    def score(r, j, t):
        return sum(c*kernel(key, r, j, t) for key, c in DUAL.items())

    diagonal = score(0, 0, 0)
    allowed = [score(r, j, t) for r in range(W+1)
               for j in range(W-r+1) for t in range(N-W-r+1)
               if 2*r+j+t >= D]
    peak = max(allowed)
    ceiling = m*diagonal + m*(m-1)*peak
    assert len(allowed) == 57 and floor > ceiling
    return dict(excluded=m, diagonal=diagonal, maximum=peak, floor=floor,
                ceiling=ceiling, gap=floor-ceiling)


def main():
    fibers = defaultdict(list)
    for s in range(512):
        fibers[syndrome(s)].append(s)
    code, words, hist = witness(fibers)
    print(json.dumps(dict(table="GC", n=N, d=D, w=W, size=len(words), words=words,
                          distances=hist, grid=assignments(fibers),
                          exchanges=exchanges(code, fibers), dual=upper())))
    print(json.dumps({"interval": [str(len(words)), str(UPPER)]}))


if __name__ == '__main__':
    main()
