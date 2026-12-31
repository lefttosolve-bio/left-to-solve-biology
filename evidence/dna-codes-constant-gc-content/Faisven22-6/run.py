"""Exact certificate for the ordinary constant-GC table, (20, 12, 10)."""
import json
from collections import Counter
from itertools import combinations
from math import comb

if not __debug__:
    raise SystemExit(1)

N, D, W = 20, 12, 10
BASES = "ATCG"
MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
# Reversible [20, 5, 12]_4 linear code from shortening the Hermitian self-dual
# extended quadratic-residue [30, 15, 12]_4 code over F_4 at
# {0, 29, 1, 28, 2, 27, 3, 26, 4, 25} (same parent code as Faisven22-5 / #1552).
ROWS = (
    "10000110133121201122",
    "01000202330030212223",
    "00100301302130132330",
    "00010030130213013233",
    "00001322122112212231",
)
SCALE = "23323312111121332332"
OFFSET = "22022222222200220020"


def construct():
    cw = [(0,) * N]
    for rstr in ROWS:
        row = tuple(int(c) for c in rstr)
        cw = [tuple(x ^ MUL[a][y] for x, y in zip(v, row, strict=True))
              for v in cw for a in range(4)]
    assert len(cw) == len(set(cw)) == 1024
    assert min(N - v.count(0) for v in cw[1:]) == D

    sc = tuple(int(c) for c in SCALE)
    og = tuple(int(c) for c in OFFSET)
    words = []
    for v in cw:
        word = "".join(BASES[MUL[a][x] ^ b]
                       for x, a, b in zip(v, sc, og, strict=True))
        if word.count("G") + word.count("C") == W:
            words.append(word)
    return words


def verify(words):
    assert len(words) == len(set(words)) == 736 > 520
    for x in words:
        assert len(x) == N and set(x) <= set(BASES)
        assert sum(c in "GC" for c in x) == W
    counts = Counter()
    for x, y in combinations(words, 2):
        d = sum(a != b for a, b in zip(x, y, strict=True))
        assert d >= D
        counts[d] += 1
    assert sum(counts.values()) == comb(len(words), 2)
    assert dict(sorted(counts.items())) == {12: 60704, 14: 47232, 16: 130128, 18: 28928, 20: 3488}
    return dict(sorted(counts.items()))


def main():
    words = construct()
    dist = verify(words)
    # Elementary Singleton upper bound: projection onto the first N - D + 1 = 9
    # coordinates is injective since agreeing on 9 positions gives d_H <= 11 < 12.
    upper = 4 ** (N - D + 1)
    assert upper == 262144
    print(f"A_4^GC({N},{D},{W}) >= {len(words)} (GK 2010: 520, gain: +{len(words) - 520})")
    print(f"Exact distance distribution: {dist}")
    print(f"Elementary Singleton upper bound: {upper}")
    print(json.dumps({"interval": [str(len(words)), str(upper)]}))


if __name__ == "__main__":
    main()
