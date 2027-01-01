"""Exact certificate for the ordinary constant-GC table, (20, 15, 10)."""
import json
from collections import Counter
from itertools import combinations
from math import comb

if not __debug__:
    raise SystemExit(1)

N, D, W = 20, 15, 10
BASES = "ATCG"
MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
INV = (0, 1, 3, 2)
SCALE = "12223311311233321332"
OFFSET = "20020202220202220000"


def construct():
    # All 21 projective points of PG(2, 4); drop the last point to form the
    # punctured Simplex [20, 3, 15]_4 linear code over F_4 (64 codewords).
    pts = []
    for a in range(4):
        for b in range(4):
            for c in range(4):
                if (a, b, c) == (0, 0, 0):
                    continue
                for x in (a, b, c):
                    if x:
                        inv = INV[x]
                        pt = (MUL[inv][a], MUL[inv][b], MUL[inv][c])
                        if pt not in pts:
                            pts.append(pt)
                        break
    assert len(pts) == 21
    rows = [[pts[j][r] for j in range(N)] for r in range(3)]
    cw = [(0,) * N]
    for r in rows:
        cw = [tuple(x ^ MUL[a][y] for x, y in zip(v, r, strict=True))
              for v in cw for a in range(4)]
    assert len(cw) == len(set(cw)) == 64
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
    assert len(words) == len(set(words)) == 40 > 33
    for x in words:
        assert len(x) == N and set(x) <= set(BASES)
        assert sum(c in "GC" for c in x) == W
    counts = Counter()
    for x, y in combinations(words, 2):
        d = sum(a != b for a, b in zip(x, y, strict=True))
        assert d >= D
        counts[d] += 1
    assert sum(counts.values()) == comb(len(words), 2)
    assert dict(sorted(counts.items())) == {15: 528, 16: 252}
    return dict(sorted(counts.items()))


def main():
    words = construct()
    dist = verify(words)
    # Elementary Singleton upper bound: 4^(20 - 15 + 1) = 4^6 = 4,096.
    upper = 4 ** (N - D + 1)
    assert upper == 4096
    print(f"A_4^GC({N},{D},{W}) >= {len(words)} (GK 2010: 33, gain: +{len(words) - 33})")
    print(f"Exact distance distribution: {dist}")
    print(f"Elementary Singleton upper bound: {upper}")
    print(json.dumps({"interval": [str(len(words)), str(upper)]}))


if __name__ == "__main__":
    main()
