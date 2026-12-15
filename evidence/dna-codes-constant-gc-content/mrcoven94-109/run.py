"""Exact certificates for ordinary A4^GC(13,6,6)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb, perm

N, W, D = 13, 6, 6
LOWER, UPPER = 3472, 13825
GC = (459, 2, 4, 3672, 7328, 6465, 4803, 128, 2574, 512, 2105, 2048, 4096)
LOW = (1, 916, 1832, 8, 16, 32, 64, 1287, 256, 5148, 1024, 4210, 229)
SHIFT = 3


def encode(m, columns):
    return sum(((m & c).bit_count() & 1) << i for i, c in enumerate(columns))


def lower_bound():
    assert (N, W, D, LOWER, UPPER) == (13, 6, 6, 3472, 13825)
    assert len(GC) == len(LOW) == N
    fibers = defaultdict(list)
    words = []
    packed = []
    hist = [0] * (N+1)
    for m in range(1 << N):
        g, t = encode(m, GC), encode(m, LOW)
        assert m == 0 or (g | t).bit_count() >= D
        g ^= SHIFT
        fibers[g].append(t)
        if g.bit_count() != W:
            continue
        word = ''.join('ATCG'[2*((g >> i) & 1) + ((t >> i) & 1)] for i in range(N))
        assert len(word) == 13 and set(word) <= set('ACGT')
        assert word.count('C') + word.count('G') == 6
        # Re-encode the actual letters, one hot bit per four-bit block.
        x = sum(1 << (4*i + 'ACGT'.index(c)) for i, c in enumerate(word))
        for y in packed:
            d = (x ^ y).bit_count() // 2
            assert 6 <= d <= 13
            hist[d] += 1
        packed.append(x)
        words.append(word)
    assert len(set(words)) == len(words) == LOWER
    assert sum(hist) == comb(LOWER, 2) == 6025656
    assert hist[D:] == [197584, 366904, 696856, 1187800, 1594224, 1278584, 526720, 176984]
    return dict(fibers), sorted(words), hist


def projection_max():
    def halves(first, end):
        groups = {}
        choices = [(a, b, a ^ b) for a, b in zip(GC, LOW)]
        for columns in product(*choices[first:end]):
            key = 0
            row = [0]
            for c in columns:
                key ^= c
                row += [x ^ c for x in row]
            groups.setdefault(key, []).append(row)
        return groups

    # At weight six the binary character sum depends only on weight.
    K = [sum((-1)**i * comb(j, i) * comb(13-j, 6-i)
             for i in range(7)) for j in range(14)]
    # Binary checks of the full parent. A dependency in any choice
    # of GC forms lifts to one of these with exactly the same support.
    def sums(cols):
        row = [0]
        for c in cols:
            row += [x ^ c for x in row]
        return row

    by_xor = defaultdict(list)
    for i, key in enumerate(sums(GC)):
        by_xor[key].append(i)
    supports = [i | j for j, key in enumerate(sums(LOW)) for i in by_xor[key]]
    assert len(supports) == 8192
    assert min(x.bit_count() for x in supports if x) >= 6
    # Without the all-ones dependency, at most one has weight 11 or
    # 12. The dependence space has size at most 32 (see README).
    assert K[0] + max(map(abs, K[11:13])) + 30*max(map(abs, K[6:11])) < LOWER

    left, right = halves(0, 6), halves(6, 13)
    best = 0
    tested = 0
    for key, rows in left.items():
        for a in rows:
            for b in right.get(key, ()):
                tested += 1
                # One 13-bit dependence mask for each element of the dual.
                index = {}
                for i, h in enumerate(a):
                    index.setdefault(h, []).append(i)
                checks = [i | (j << 6) for j, h in enumerate(b)
                          for i in index.get(h, ())]
                # Put the dual space in binary subset order.
                span = [0]
                for x in checks:
                    if x not in span:
                        span += [y ^ x for y in span]
                assert len(span) == len(checks)
                vals = [K[x.bit_count()] for x in span]
                step = 1
                while step < len(vals):
                    for i in range(0, len(vals), step*2):
                        for j in range(i, i+step):
                            u, v = vals[j], vals[j+step]
                            vals[j], vals[j+step] = u+v, u-v
                    step *= 2
                best = max(best, max(vals))
    return tested, best


def coverage(fibers):
    # Quotient by the linear parent. For a given high mask, the
    # possible low masks in one coset are a translate of the low kernel.
    kernel = fibers[SHIFT]
    assert len(kernel) == 4 and 0 in kernel
    assert len(fibers) == 2048 and all(g.bit_count() % 2 == 0 for g in fibers)
    assert all({v ^ row[0] for v in row} == set(kernel) for row in fibers.values())
    weights = [g for g in range(8192) if g.bit_count() == W]
    coset = [min(t ^ k for k in kernel) for t in range(8192)]
    shift = {}
    for a in range(8192):
        if a.bit_count() % 2 == 0 and a not in shift:
            for h in fibers:
                shift[a ^ h ^ SHIFT] = a
    assert len(shift) == 4096 and len(set(shift.values())) == 2
    offsets = {a: [g for g in weights if shift[g ^ SHIFT] == a] for a in set(shift.values())}
    assert sorted(map(len, offsets.values())) == [848, 868]
    buckets = defaultdict(list)
    for h in range(8192):
        if h.bit_count() not in (0, 2, 4):
            continue
        a = shift[h]
        base = fibers[SHIFT ^ h ^ a][0]
        inside = [0]
        for i in range(N):
            if h >> i & 1:
                inside += [b | (1 << i) for b in inside]
        for r in range(D - h.bit_count()):
            for extra in combinations([i for i in range(N) if not (h >> i) & 1], r):
                v = sum(1 << i for i in extra)
                for b in inside:
                    t = v | b
                    buckets[a, coset[t ^ base]].append((h, t))
    assert len(buckets) == 4096 and len(set(coset)) == 2048
    index = {(g,t): i for i, (g,t) in enumerate(
        (g,t) for g in weights if g in fibers for t in fibers[g])}
    assert len(index) == LOWER
    hist = Counter()
    small = [[] for _ in range(14)]
    patterns = {}
    for (a, s), errors in buckets.items():
        if (a, s) == (0, 0):
            assert errors == [(0, 0)]
            continue
        masks = offsets[a]
        assert len(errors) < 256
        # One byte per mask. No carry can reach the next byte.
        total = 0
        for h, t in errors:
            if h not in patterns:
                patterns[h] = int.from_bytes(bytes((g ^ h).bit_count() == W for g in masks), 'little')
            total += patterns[h]
        for g, degree in zip(masks, total.to_bytes(len(masks), 'little'), strict=True):
            hist[degree] += 4
            if degree >= len(small):
                continue
            for v in fibers[g ^ a]:
                t = v ^ s
                neighbors = tuple(index[g ^ u, t ^ b] for u, b in errors if (g ^ u).bit_count() == W)
                assert len(set(neighbors)) == len(neighbors) == degree
                small[degree].append(neighbors)
    assert sum(hist.values()) == comb(N, W) * 8192 - LOWER
    assert min(hist) == 7 and max(hist) == 42
    return hist, small


def local(small):
    # If two candidates fit in 13 deletions they share at least one
    # neighbor. The least shared index is in both prefixes of length
    # 14-k if the smaller neighborhood has size k. Overcounting
    # collisions is harmless, since we need an upper bound only.
    lists = [defaultdict(list) for _ in range(14)]
    maxima = []
    for h in range(7, 14):
        largest = 0
        for row in small[h]:
            row = sorted(row)
            mask = sum(1 << i for i in row)
            sketch = 0
            for i in row:
                sketch |= 1 << (i % 128)
            possible = 0
            for k in range(7, h+1):
                for i in row[:14-k]:
                    for bits, prev in lists[k][i]:
                        if (bits | sketch).bit_count() <= 13 and (prev | mask).bit_count() <= 13:
                            possible += 1
            entry = sketch, mask
            for i in row[:14-h]:
                lists[h][i].append(entry)
            largest = max(largest, possible)
        maxima.append(largest)
    return maxima


PSD = {
    (0, 0, 2): 2213365536, (0, 0, 3): 333030214,
    (0, 0, 4): 34532750, (0, 0, 5): 2939408,
    (0, 1, 1): 25053431800, (0, 1, 2): 4874338701,
    (0, 1, 3): 588404201, (0, 1, 4): 62722639,
    (0, 1, 5): 7501224, (0, 1, 6): 1442553,
    (0, 2, 0): 59558394853, (0, 2, 1): 29432775788,
    (0, 2, 2): 4523381450, (0, 2, 3): 453660684,
    (0, 2, 4): 34728256, (0, 3, 0): 179642473640,
    (0, 3, 1): 44171835464, (0, 3, 2): 5202093497,
    (0, 3, 3): 385407239, (0, 4, 0): 42329272860,
    (0, 4, 1): 7656558928, (0, 5, 0): 10813939068,
    (0, 5, 1): 32065696799, (0, 6, 0): 101107158247,
    (1, 0, 0): 52738554471, (1, 0, 1): 38773811239,
    (1, 0, 2): 6591186451, (1, 0, 3): 751581976,
    (1, 0, 4): 80425944, (1, 0, 5): 11965718,
    (1, 1, 0): 165096203026, (1, 1, 1): 49759790959,
    (1, 1, 2): 6516957261, (1, 1, 3): 583210105,
    (1, 1, 4): 41023493, (1, 1, 5): 1324046,
    (1, 2, 0): 192464123807, (1, 2, 1): 43334032460,
    (1, 2, 2): 4323499271, (1, 2, 3): 224986296,
    (1, 2, 5): 1983497, (1, 3, 0): 245023223599,
    (1, 3, 1): 40087022625, (1, 3, 2): 2425020638,
    (1, 3, 4): 81885706, (1, 4, 0): 123654711605,
    (1, 4, 1): 11460549385, (1, 4, 3): 1061933485,
    (1, 5, 1): 8983527697, (2, 0, 0): 204781656391,
    (2, 0, 1): 62907464499, (2, 0, 2): 7718948395,
    (2, 0, 3): 537831238, (2, 1, 0): 259690128369,
    (2, 1, 1): 60110454437, (2, 1, 2): 5903772432,
    (2, 1, 3): 257059180, (2, 2, 0): 188232108882,
    (2, 2, 1): 35175383419, (2, 2, 2): 2132282075,
    (2, 2, 4): 117231609, (2, 3, 0): 152703058167,
    (2, 3, 1): 19725366685, (2, 3, 3): 62271130,
    (2, 3, 4): 345088506, (2, 4, 3): 246108866,
    (2, 5, 1): 49542776008, (2, 6, 0): 290058601210,
    (3, 0, 0): 442563708543, (3, 0, 1): 89236474983,
    (3, 0, 2): 5410217987, (3, 1, 0): 286197133954,
    (3, 1, 1): 45308217713, (3, 1, 3): 76964267,
    (3, 2, 0): 102869230110, (3, 2, 1): 14608108229,
    (3, 2, 3): 1508183762, (3, 3, 1): 1889540718,
    (3, 3, 3): 678980923, (3, 4, 1): 54429395030,
    (3, 4, 2): 13607348757, (3, 5, 1): 107663804023,
    (4, 0, 0): 509347588345, (4, 0, 1): 6181682962,
    (4, 1, 0): 271683220525, (4, 3, 1): 53234408993,
    (4, 4, 1): 121155214124, (4, 5, 1): 174389623117,
    (4, 6, 1): 497572355374, (4, 7, 0): 184316968867,
    (5, 1, 0): 76685743498, (5, 2, 0): 43903310999,
    (5, 3, 0): 223972332556, (5, 5, 1): 665233751428,
    (5, 6, 1): 2189763930695, (6, 0, 0): 5325550244836,
    (6, 1, 0): 4519665624735, (6, 5, 0): 2428642715680,
    (6, 7, 0): 166823746054,
}


OCC = {
    (1, 5, 0, 0): 6698642120516, (2, 4, 0, 0): 567034826487,
    (3, 3, 0, 0): 2652747500113, (4, 0, 1, 0): 564493437430,
    (5, 0, 0, 0): 5141820659565,
}


def kraw(u, a, j):
    return sum((-1)**i * comb(j, i) * comb(u-j, a-i) for i in range(a+1))


def score(r, j, t):
    u, v = W-r, N-W-r
    value = 0
    for (a, b, ell), weight in PSD.items():
        if a > u or b > v:
            continue
        contrast = sum((-1)**i * comb(ell, i) * perm(u-a, ell-i)
                       * perm(v-b, ell-i) * perm(r, i)**2 for i in range(ell+1))
        value += weight * kraw(u, a, j) * kraw(v, b, t) * contrast
    for (a, b, x, y), weight in OCC.items():
        if a <= u and b <= v:
            value += (weight * comb(u-j, a) * comb(v-t, b)
                      * comb(u-a, x) * comb(v-b, y))
    return value


def upper_bound():
    m = UPPER + 1
    for (a, b, ell), weight in PSD.items():
        assert type(weight) is int and weight > 0
        assert a >= 0 and b >= 0 and 0 <= ell <= min(W-a, N-W-b)
    floor = 0
    for (a, b, x, y), weight in OCC.items():
        assert type(weight) is int and weight > 0
        assert min(a, b, x, y) >= 0 and a+x <= W and b+y <= N-W
        cells = (comb(N, a) * comb(N-a, b) * comb(N-a-b, x)
                 * comb(N-a-b-x, y) * 2**(a+b))
        hits = m * comb(W, a) * comb(N-W, b) * comb(W-a, x) * comb(N-W-b, y)
        q, s = divmod(hits, cells)
        floor += weight * ((cells-s)*q*q + s*(q+1)**2)
    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1) for j in range(W-r+1)
              for t in range(N-W-r+1) if 2*r+j+t >= D]
    off = max(values)
    cap = m*diag + m*(m-1)*off
    assert len(values) == 134 and floor > cap
    return dict(excluded=m, types=len(values), diagonal=diag, max_off=off,
                floor=floor, ceiling=cap, gap=floor-cap)


def main():
    fibers, words, hist = lower_bound()
    tested, best = projection_max()
    assert (tested, best) == (235, LOWER)
    dual = upper_bound()
    counts, small = coverage(fibers)
    maxima = local(small)
    assert maxima == [1, 2, 0, 3, 3, 0, 0]
    result = dict(problem="dna-codes-constant-gc-content", table="GC",
                  variant="ordinary-gc", n=N, d=D, w=W, size=len(words),
                  projections=tested, best_layer=best, unordered_distances=hist,
                  outside_counts=[counts[i] for i in range(max(counts)+1)],
                  exchange_checks=maxima, dual=dual, words=words)
    record = json.dumps(result, separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(dual["excluded"]-1)]})
    assert record.isascii() and len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
