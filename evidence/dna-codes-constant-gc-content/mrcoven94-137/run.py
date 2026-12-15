"""An ordinary constant-GC witness and an integer two-point bound."""

if not __debug__:
    raise SystemExit(1)

from collections import Counter
from itertools import combinations
from math import comb, perm
import json

N, D, W = 8, 5, 4
LOWER, UPPER = 64, 118
SEEDS = (
    "GACTAACG", "CGTTTACC", "TTCGCCTA", "TGCTAGGA", "ATGAGCGA",
    "TGGCGAAA", "ATTGTCCG", "GGTACAAG", "GGAAACCA", "TGGATCTC",
    "TCTCTCGA", "CACACATC",
)


def step(x):
    return (x[5] + x[:5] + x[6].translate(str.maketrans("CG", "GC"))
            + x[7].translate(str.maketrans("AT", "TA")))


def witness():
    assert (N, D, W) == (8, 5, 4)
    words = []
    for i, seed in enumerate(SEEDS):
        word = seed
        for _ in range(6 if i < 10 else 2):
            assert len(word) == N and set(word) <= set("ACGT")
            assert word.count("C") + word.count("G") == W
            words.append(word)
            word = step(word)
        assert word == seed
    assert len(words) == len(set(words)) == LOWER
    hist = [0] * (N + 1)
    for x, y in combinations(words, 2):
        distance = sum(a != b for a, b in zip(x, y, strict=True))
        assert distance >= D
        hist[distance] += 1
    assert sum(hist) == comb(LOWER, 2) and hist[D]
    return words, hist


def pack(word):
    return sum("ACTG".index(c) // 2 * (256 << i) + "ACTG".index(c) % 2 * (1 << i)
               for i, c in enumerate(word))


def distance(x, y):
    z = x ^ y
    return ((z | (z >> 8)) & 255).bit_count()


def exchanges(words):
    # Enumerate inclusion-minimal improvements by individual words.
    limit = 9
    code = list(map(pack, words))
    inside = set(code)
    assert len(inside) == LOWER
    bins = Counter()
    rows = []
    for g in range(256):
        if g.bit_count() != W:
            continue
        for t in range(256):
            x = g | (t << 8)
            if x in inside:
                continue
            mask = sum(1 << i for i, y in enumerate(code) if distance(x, y) < D)
            degree = mask.bit_count()
            assert degree >= 2
            bins[degree] += 1
            if degree <= limit:
                rows.append((degree, x, mask))
    assert sum(bins.values()) == comb(N, W) * 2**N - LOWER
    rows.sort()
    inverse = [[] for _ in code]
    for _, x, mask in rows:
        for i in range(LOWER):
            if (mask >> i) & 1:
                inverse[i].append((x, mask))

    def possible(chosen, removed, pending, blocked):
        if len(chosen) > removed.bit_count():
            return True
        targets = pending & -pending if pending else removed
        blocked = blocked.copy()
        while targets:
            bit = targets & -targets
            targets ^= bit
            for x, mask in inverse[bit.bit_length() - 1]:
                union = removed | mask
                if union.bit_count() > limit or x in blocked:
                    continue
                blocked.add(x)
                if all(distance(x, y) >= D for y in chosen):
                    once = (pending & ~mask) | (mask & ~removed)
                    if possible(chosen + [x], union, once, blocked):
                        return True
        return False

    # The signed rotation preserves the code. Rule out all rotations
    # of each failed root, even if the exchange itself has no symmetry.
    ruled_out = set()
    for _, x, mask in reversed(rows):
        if x not in ruled_out:
            assert not possible([x], mask, mask, {x})
            y = ''.join("ACTG"[((x >> i) & 1) + 2*((x >> (i+8)) & 1)] for i in range(N))
            assert pack(y) == x
            for _ in range(6):
                ruled_out.add(pack(y))
                y = step(y)
            assert pack(y) == x
        for i in range(LOWER):
            if (mask >> i) & 1:
                assert inverse[i].pop() == (x, mask)
    assert len(ruled_out) == len(rows) and not any(inverse)
    return dict(limit=limit, roots=len(rows), outside_degrees=dict(sorted(bins.items())))


PSD = {
    (0, 0, 2): 180,   (0, 0, 3): 35,
    (0, 1, 0): 21600, (0, 1, 1): 6768,  (0, 1, 2): 1092,
    (0, 3, 0): 70560, (1, 0, 0): 60480, (1, 0, 1): 11088,
    (1, 0, 2): 1092,  (1, 1, 0): 45360, (1, 1, 1): 5040,
    (1, 2, 0): 35280, (2, 0, 0): 60480, (2, 1, 0): 65520,
    (2, 2, 2): 17640, (3, 0, 0): 40320,
}
OCC = {(0, 3): 564480, (1, 2): 282240, (2, 1): 40320, (3, 0): 806400}


def signs(u, j, a):
    return sum((-1)**k * comb(j, k) * comb(u-j, a-k) for k in range(a+1))


def score(r, j, t):
    u, v = W-r, N-W-r
    total = 0
    for (a, b, ell), weight in PSD.items():
        if a > u or b > v:
            continue
        contrast = sum((-1)**k * comb(ell, k) * perm(r, k)**2
                       * perm(u-a, ell-k) * perm(v-b, ell-k) for k in range(ell+1))
        total += weight * signs(u, j, a) * signs(v, t, b) * contrast
    for (a, b), weight in OCC.items():
        total += weight * comb(u-j, a) * comb(v-t, b)
    return total


def upper():
    m = UPPER + 1
    for key, weight in (PSD | OCC).items():
        assert type(weight) is int and weight > 0
        assert all(type(k) is int and k >= 0 for k in key)
    for a, b, ell in PSD:
        assert a + ell <= W and b + ell <= N-W
    floor = 0
    patterns = []
    for (a, b), weight in OCC.items():
        assert a + b == 3 and a <= W and b <= N-W
        cells = comb(N, a) * comb(N-a, b) * 2**(a+b)
        hits = comb(W, a) * comb(N-W, b)
        q, s = divmod(m*hits, cells)
        minimum = (cells-s)*q*q + s*(q+1)**2
        floor += weight * minimum
        patterns.append([a, b, cells, hits, q, s, minimum])
    # Each position triple has eight class assignments. Their counts
    # sum to odd m, so at least one signed column has odd sum.
    assert m % 2
    parity = comb(N, 3) * min(PSD[a, 3-a, 0] for a in range(4))
    diag = score(0, 0, 0)
    off = [score(r, j, t) for r in range(min(W, N-W)+1)
           for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    assert len(off) == 33
    ceiling = m * diag + m * (m-1) * max(off)
    gap = floor + parity - ceiling
    assert gap > 0
    return dict(excluded=m, diagonal=diag, max_off=max(off), types=len(off),
                patterns=patterns, occupancy=floor, parity=parity, ceiling=ceiling, gap=gap)


def main():
    words, hist = witness()
    result = dict(problem="dna-codes-constant-gc-content", table="GC", variant="ordinary-gc",
                  n=N, d=D, w=W, size=len(words), words=sorted(words),
                  unordered_distances=hist, exchange=exchanges(words), dual=upper())
    line = json.dumps(result, separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(UPPER)]})
    assert line.isascii() and len(line) + len(claim) + 2 < 950000
    print(line)
    print(claim)


if __name__ == "__main__":
    main()
