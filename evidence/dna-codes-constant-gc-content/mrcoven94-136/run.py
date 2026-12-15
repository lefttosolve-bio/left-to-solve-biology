"""Ordinary constant-GC code at (9,3,4), with an integer upper certificate."""

if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import comb, perm, factorial

N, D, W = 9, 3, 4
LOWER, UPPER = 3200, 4824
B = (1, 2, 3, 4, 5, 8, 9, 14, 15)
S = (0, 1, 4, 5, 8, 9, 12, 13, 14, 15, 10, 11, 6, 7, 2, 3)
SEEDS = (
    (15, 15), (23, 9), (27, 4), (30, 1), (39, 2),
    (43, 8), (45, 12), (46, 0), (51, 3), (54, 14),
    (58, 15), (71, 8), (75, 7), (77, 1), (78, 10),
    (85, 6), (86, 3), (92, 9), (106, 5), (108, 14),
    (114, 12), (116, 8), (172, 10), (180, 13), (212, 11),
)


def rotate(x):
    return (x & 1) | ((x << 2) & 504) | ((x >> 6) & 6)


def step(g, z):
    return rotate(g), S[z ^ (g & 1)] ^ 2


def witness():
    assert (N, D, W) == (9, 3, 4)
    low = [0]
    for b in B:
        low += [z ^ b for z in low]
    assert len(low) == 512 and low[1] == 1 and low[2] == 2
    rows = [[] for _ in range(16)]
    for t, z in enumerate(low):
        assert low[rotate(t)] == S[z]
        assert t == 0 or z or t.bit_count() >= D
        rows[z].append(t)
    assert all(len(row) == 32 for row in rows)
    masks = [g for g in range(512) if g.bit_count() == W]
    groups = {}
    for seed in SEEDS:
        g, z = seed
        for _ in range(4):
            assert g in masks and g not in groups and 0 <= z < 16
            groups[g] = z
            g, z = step(g, z)
        assert (g, z) == seed
    assert len(groups) == 100

    words = []
    for g, z in groups.items():
        for t in rows[z]:
            word = ''.join('ATCG'[2*((g >> i) & 1) + ((t >> i) & 1)] for i in range(N))
            assert len(word) == N and set(word) <= set('ACGT')
            assert word.count('C') + word.count('G') == W
            assert sum(1 << i for i, c in enumerate(word) if c in 'CG') == g
            assert sum(1 << i for i, c in enumerate(word) if c in 'TG') == t
            words.append(word)
    assert len(words) == len(set(words)) == LOWER
    return sorted(words), groups, masks, low, rows


def check_pairs(words):
    # Count every unordered pair, one bit per partner, directly on strings.
    bits = (1 << len(words)) - 1
    same = [{c: 0 for c in 'ACGT'} for _ in range(N)]
    for i, word in enumerate(words):
        for j, c in enumerate(word):
            same[j][c] |= 1 << i
    hist = [0] * (N + 1)
    for i, word in enumerate(words):
        counts = [(1 << i) - 1] + [0] * N
        for j, c in enumerate(word):
            equal = same[j][c]
            unequal = bits ^ equal
            for k in range(j + 1, 0, -1):
                counts[k] = (counts[k] & equal) | (counts[k - 1] & unequal)
            counts[0] &= equal
        assert not any(counts[:D])
        for k, group in enumerate(counts):
            hist[k] += group.bit_count()
    assert sum(hist) == comb(LOWER, 2) and hist[D] > 0
    return hist


def exchange(groups, masks, low, rows):
    # An outside row is indexed by (high mask, low syndrome).
    # Its neighbors have the same relative offsets at every low mask.
    limit = 11
    neighbors = {}
    inverse = defaultdict(list)
    counts = Counter()
    for g in masks:
        swaps = []
        for h, t in groups.items():
            u = g ^ h
            if u.bit_count() == 2:
                b = u & -u
                swaps.extend((h, v, t ^ low[v]) for v in (0, b, u ^ b, u))
        for s in range(16):
            if groups.get(g) == s:
                continue
            offsets = [(h, v) for h, v, y in swaps if y == s]
            if g in groups:
                offsets.extend((g, v) for v in rows[s ^ groups[g]] if v.bit_count() < D)
            d = len(offsets)
            assert d == len(set(offsets)) and d >= 2
            counts[d] += 32
            if d <= limit:
                neighbors[g, s] = offsets
                for h, v in offsets:
                    inverse[h].append((g, s, v))
    assert sum(counts.values()) == 126*512 - LOWER

    def extend(g, s, offsets):
        # Test a connected component containing the chosen outsider.
        def visit(taken, deleted, pending, forbidden):
            if len(taken) > len(deleted):
                return True
            if pending:
                target = next(iter(pending))
                choices = (target,)
            else:
                choices = deleted
            skip = forbidden.copy()
            for h, t in choices:
                for a, b, u in inverse[h]:
                    if (a, b) not in neighbors:
                        continue
                    x = (a, u ^ t)
                    if x in skip:
                        continue
                    skip.add(x)
                    new = {(p, q ^ x[1]) for p, q in neighbors[a, b]}
                    if len(deleted | new) > limit:
                        continue
                    if all(((p ^ a) | (q ^ x[1])).bit_count() >= D for p, q in taken):
                        if visit(taken + [x], deleted | new, (pending - new) | (new - deleted), skip):
                            return True
            return False

        return visit([(g, 0)], set(offsets), set(offsets), {(g, 0)})


    seen = set()
    for x in sorted(neighbors, key=lambda x: -len(neighbors[x])):
        if x in seen:
            continue
        orbit = {x}
        p = x
        for _ in range(4):
            p = step(*p)
            orbit.add(p)
        assert p == x and orbit.issubset(neighbors)
        seen.update(orbit)
        if not extend(*x, neighbors[x]):
            for p in orbit:
                del neighbors[p]
    assert not neighbors
    return dict(limit=limit, tested_rows=len(seen), outside_degrees=dict(sorted(counts.items())))


PSD = {
    (0, 1, 0): 118368,
    (0, 1, 1): 31626,
    (0, 1, 2): 5240,
    (0, 1, 3): 714,
    (0, 1, 4): 77,
    (0, 2, 0): 207360,
    (0, 2, 1): 55296,
    (0, 2, 2): 8064,
    (0, 3, 0): 370944,
    (0, 3, 1): 100800,
    (0, 3, 2): 8064,
    (0, 4, 0): 524160,
    (0, 5, 0): 302400,
    (1, 0, 0): 7200,
    (1, 0, 1): 3360,
    (1, 0, 2): 1200,
    (1, 0, 3): 560,
    (1, 1, 0): 177984,
    (1, 1, 1): 48672,
    (1, 1, 2): 7728,
    (1, 1, 3): 504,
    (1, 2, 0): 292320,
    (1, 2, 1): 81760,
    (1, 2, 2): 12600,
    (1, 2, 3): 280,
    (1, 3, 0): 419328,
    (1, 3, 1): 104832,
    (1, 4, 0): 594720,
    (1, 4, 1): 70560,
    (1, 5, 0): 262080,
    (2, 0, 0): 11520,
    (2, 0, 1): 6912,
    (2, 0, 2): 4032,
    (2, 1, 0): 299712,
    (2, 1, 1): 86520,
    (2, 1, 2): 11592,
    (2, 2, 0): 387072,
    (2, 2, 1): 96768,
    (2, 3, 0): 524160,
    (2, 3, 1): 131040,
    (2, 4, 0): 524160,
    (2, 5, 0): 544320,
    (3, 0, 0): 60480,
    (3, 0, 1): 60480,
    (3, 1, 0): 447552,
    (3, 1, 1): 44352,
    (3, 2, 0): 544320,
    (3, 2, 1): 60480,
    (3, 3, 0): 524160,
    (3, 4, 0): 524160,
    (3, 5, 0): 302400,
    (4, 1, 0): 221760,
    (4, 3, 0): 241920,
    (4, 4, 0): 40320,
    (4, 5, 0): 302400,
}


OCC = {
    (3, 0, 0, 0): 2257920,
    (3, 2, 0, 0): 1290240,
}


def entry(key, r, j, t):
    a, b, ell = key[:3]
    u, v = W - r, N - W - r
    if a > u or b > v:
        return 0
    if len(key) == 4:
        return comb(u-j, a) * comb(v-t, b) * comb(u-a, ell) * comb(v-b, key[3])

    def signs(x, y, z):
        return sum((-1)**i * comb(z, i) * comb(x-z, y-i) for i in range(y+1))

    return signs(u, a, j) * signs(v, b, t) * sum(
        (-1)**i * comb(ell, i) * perm(r, i)**2
        * perm(u-a, ell-i) * perm(v-b, ell-i) for i in range(ell+1)
    )


def parity_floor(m):
    # Count feature columns with odd sums. Scale all costs by N!.
    assert m % 2 == 1
    scale = factorial(N)

    @cache
    def bound(a, b, h):
        if h == 0:
            return 0
        u, v = W-a, N-W-b
        n = u + v
        assert 1 <= h <= comb(n, u)
        if h == 1:
            # One residual mask. Every feature hitting it is odd.
            total = 0
            for (i, j, ell), weight in PSD.items():
                if i >= a and j >= b:
                    total += (weight * (scale // perm(i+j, a+b))
                              * comb(u, i-a) * comb(v, j-b)
                              * perm(W-i, ell) * perm(N-W-j, ell))
            return total
        # Keep the constant residual feature. Drop pure contrasts.
        total = PSD.get((a, b, 0), 0) * (scale // factorial(a+b)) * (h % 2)
        lo = max(0, h - comb(n-1, u))
        hi = min(h, comb(n-1, v))
        costs = {r: bound(a+1, b, r) + bound(a, b+1, h-r) for r in range(lo, hi+1)}
        q = max(2, (h-1).bit_length())
        assert q <= n
        return (total + q * min(x for r, x in costs.items() if 0 < r < h)
                + (n-q) * min(costs.values()))

    return min(bound(0, 0, h) for h in range(1, comb(N, W)+1, 2)) // scale


def upper():
    m = UPPER + 1
    for key, weight in (PSD | OCC).items():
        assert all(type(i) is int and i >= 0 for i in key)
        assert type(weight) is int and weight > 0
    for a, b, ell in PSD:
        assert a + ell <= W and b + ell <= N-W
    occupancy = 0
    bins = []
    for (a, b, p, q), weight in OCC.items():
        assert a+p <= W and b+q <= N-W
        count = (comb(N, a) * comb(N-a, b) * comb(N-a-b, p)
                 * comb(N-a-b-p, q) * 2**(a+b))
        hits = comb(W, a) * comb(N-W, b) * comb(W-a, p) * comb(N-W-b, q)
        k, s = divmod(m*hits, count)
        minimum = (count-s)*k*k + s*(k+1)**2
        occupancy += weight * minimum
        bins.append([[a, b, p, q], count, hits, k, s, minimum])

    def score(r, j, t):
        return sum(weight * entry(key, r, j, t) for key, weight in (PSD | OCC).items())

    diag = score(0, 0, 0)
    scores = [score(r, j, t) for r in range(W+1) for j in range(W-r+1)
              for t in range(N-W-r+1) if 2*r+j+t >= D]
    assert len(scores) == 63 and max(scores) == 0 and diag == 508354560
    cap = m * diag + m * (m-1) * max(scores)
    odd = parity_floor(m)
    gap = occupancy + odd - cap
    assert gap > 0
    return dict(excluded=m, diagonal=diag, max_off=max(scores), types=len(scores),
                patterns=bins, occupancy=occupancy, parity=odd, ceiling=cap, gap=gap)


def main():
    words, groups, masks, low, rows = witness()
    result = dict(problem="dna-codes-constant-gc-content", table="GC", variant="ordinary-gc",
                  n=N, d=D, w=W, size=len(words), words=words,
                  unordered_distances=check_pairs(words),
                  exchange=exchange(groups, masks, low, rows), dual=upper())
    line = json.dumps(result, separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(UPPER)]})
    assert line.isascii() and len(line) + len(claim) + 2 < 950000
    print(line)
    print(claim)


if __name__ == "__main__":
    main()
