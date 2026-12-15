"""Ordinary constant GC at (19, 14, 9). Standalone integer certificate."""
if not __debug__:
    raise SystemExit(1)

import json
from math import comb
from operator import ne

N, D, W = 19, 14, 9
# Each column is (GC linear form, within-class linear form).
HIGH = tuple(range(1, 16)) + (16, 16, 32, 32)
LOW = (34, 61, 49, 42, 49, 41, 27, 21, 23, 39, 20, 22, 51, 38, 53,
       43, 44, 24, 25)
SHIFT = (1,) * 15 + (0, 1, 0, 1)


def encode(x):
    assert 0 <= x < 64
    return ''.join('ATCG'[2 * (((x & a).bit_count() & 1) ^ s)
                          + ((x & b).bit_count() & 1)]
                   for a, b, s in zip(HIGH, LOW, SHIFT, strict=True))


def distance(x, y):
    return sum(map(ne, x, y))


def lower_bound():
    assert len(HIGH) == len(LOW) == len(SHIFT) == N
    assert all(0 < a < 64 and 0 < b < 64 and a != b
               for a, b in zip(HIGH, LOW))
    parent = [encode(x) for x in range(64)]
    assert len(set(parent)) == 64
    assert all(distance(x, y) >= D for k, x in enumerate(parent) for y in parent[:k])
    words = []
    for i, x in enumerate(parent):
        weight = x.count('G') + x.count('C')
        assert weight == (9 if i & 15 else 17)
        if weight == W:
            words.append(x)
    words.sort()
    assert len(words) == len(set(words)) == 60
    hist = [0] * (N + 1)
    for k, x in enumerate(words):
        assert len(x) == 19 and set(x) <= set('ACGT')
        assert sum(c in 'GC' for c in x) == 9
        for y in words[:k]:
            d = distance(x, y)
            assert d >= 14
            hist[d] += 1
    assert hist[D] == 1350 and hist[16] == 420
    assert sum(hist) == comb(len(words), 2)
    return words, hist


def occupancy(hits, bins):
    q, e = divmod(hits, bins)
    return (bins - e) * q**2 + e * (q + 1)**2


def upper_bound():
    # Fix a coordinate and a specified C or G. Delete that common letter.
    n, w, m = N - 1, W - 1, 25
    assert (n, w, n - w) == (18, 8, 10)

    def score(r, j, t):
        u, v = w - r, n - w - r
        gc_matches = u - j
        at_sign = v - 2*t
        contrast = u*v - r*r
        assert contrast == n*v - (n - w)**2
        value = 36*gc_matches + 18*at_sign + contrast
        assert value == 36*(n - 2*r - j - t) - 100
        return value

    diagonal = score(0, 0, 0)
    off = [score(r, j, t) for r in range(min(w, n-w) + 1)
           for j in range(w-r + 1) for t in range(n-w-r + 1)
           if 2*r + j + t >= D]
    floor = 36 * occupancy(m*w, 2*n)
    ceiling = m*diagonal + m*(m-1)*max(off)
    gap = floor - ceiling
    assert (diagonal, max(off), floor, ceiling, gap) == (548, 44, 40320, 40100, 220)
    assert gap > 0
    # Thus each of the 2*N GC bins contains at most m-1 words.
    capacity = 2*N*(m-1)
    high = capacity // W
    assert high*W <= capacity < (high+1)*W
    # Full length dual. The centered GC letter kernel is PSD.
    # At most m-1 hits per bin bounds each row sum of GC agreements.
    size = high + 1
    bins = 2*N
    hits = W*size
    full_floor = occupancy(hits, bins)
    full_ceiling = (bins + 1)*(m-1)*hits - W**2*size**2
    assert full_floor > full_ceiling
    return high, dict(shortened_length=n, shortened_gc=w, excluded_in_bin=m,
                      classes=len(off), diagonal=diagonal, max_off=max(off),
                      floor=floor, ceiling=ceiling, gap=gap, capacity=capacity,
                      excluded=size, full_floor=full_floor, full_ceiling=full_ceiling)


def main():
    words, hist = lower_bound()
    high, certificate = upper_bound()
    assert len(words) <= high == 101
    print(json.dumps(dict(problem="dna-codes-constant-gc-content",
                          table="GC", variant="ordinary-gc", n=N, d=D, w=W,
                          size=len(words), lower_bound=len(words), upper_bound=high,
                          min_distance=D, unordered_distances=hist,
                          upper_certificate=certificate, words=words),
                     separators=(',', ':')))
    print(json.dumps({"interval": [str(len(words)), str(high)]}))


if __name__ == "__main__":
    main()
