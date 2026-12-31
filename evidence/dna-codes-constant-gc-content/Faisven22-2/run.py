"""Certificate for the ordinary GC table, length 17, distance 10, weight 8."""
import json
from collections import Counter
from itertools import combinations
from math import comb

if not __debug__:
    raise SystemExit(1)

N, D, W = 17, 10, 8
DROP, COSET = 0, 2
BASES = "ATCG"
MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
# Gulliver's [18, 6, 10]_4 quasi-cyclic generator polynomials (as in mrcoven94-7).
GEN = ("200101", "012222", "331111")
ROWS = tuple(tuple(int(g[(j - i) % 6]) for g in GEN for j in range(6))
             for i in range(6))
SCALE = tuple(map(int, "12233132132311223"))
OFFSET = tuple(map(int, "00000000001011101"))


def construct():
    parent = [(0,) * 18]
    for row in ROWS:
        parent = [tuple(x ^ MUL[a][y] for x, y in zip(v, row, strict=True))
                  for v in parent for a in range(4)]
    assert len(parent) == len(set(parent)) == 4096
    assert min(18 - v.count(0) for v in parent[1:]) == D
    shortened = [tuple(v[i] for i in range(18) if i != DROP)
                 for v in parent if v[DROP] == COSET]
    assert len(shortened) == len(set(shortened)) == 1024
    words = []
    for v in shortened:
        word = "".join(BASES[MUL[a][x] ^ (b << 1)]
                       for x, a, b in zip(v, SCALE, OFFSET, strict=True))
        if word.count("G") + word.count("C") == W:
            words.append(word)
    return words


def verify_words(words):
    assert len(words) == len(set(words)) == 464 > 380
    for x in words:
        assert len(x) == N and set(x) <= set(BASES)
        assert sum(a in "GC" for a in x) == W
    counts = Counter()
    for x, y in combinations(words, 2):
        d = sum(a != b for a, b in zip(x, y, strict=True))
        assert d >= D
        counts[d] += 1
    assert sum(counts.values()) == comb(len(words), 2)
    assert dict(sorted(counts.items())) == {10: 17480, 12: 41836, 14: 37808, 16: 10292}
    return dict(sorted(counts.items()))


def main():
    words = construct()
    dist = verify_words(words)
    # Elementary Singleton upper bound: projection onto first N - D + 1 = 8
    # coordinates is injective since any two words agreeing on 8 positions
    # have Hamming distance at most 9 < 10.
    upper = 4 ** (N - D + 1)
    assert upper == 65536
    print(f"A_4^GC({N},{D},{W}) >= {len(words)} (GK 2010: 380, gain: +{len(words) - 380})")
    print(f"Exact distance distribution: {dist}")
    print(f"Elementary Singleton upper bound: {upper}")
    print(json.dumps({"interval": [str(len(words)), str(upper)]}))


if __name__ == "__main__":
    main()
