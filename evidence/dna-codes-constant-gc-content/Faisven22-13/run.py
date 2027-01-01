"""Exact certificate for the ordinary constant-GC table, (14, 9, 7)."""
import json
from collections import Counter
from itertools import combinations
from math import comb

if not __debug__:
    raise SystemExit(1)

N, D, W = 14, 9, 7
BASES = "ATCG"
MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
COORDS = tuple(range(2, 16))
SCALE = "33333232231333"
OFFSET = "22220222222002"
EXPECTED_DIST = {9: 2077, 10: 3372, 11: 1126, 12: 157, 13: 1349, 14: 304}


def mul256(x, y):
    r = 0
    for _ in range(8):
        if y & 1:
            r ^= x
        x <<= 1
        if x & 256:
            x ^= 0x11D
        y >>= 1
    return r


def pow256(x, e):
    r = 1
    while e:
        if e & 1:
            r = mul256(r, x)
        x = mul256(x, x)
        e >>= 1
    return r


def construct():
    # Cyclic [17, 4, 12]_4 BCH code over F_4 via Trace_{F_256/F_4}(c * beta^j)
    # where F_256 = F_2[a]/(a^8 + a^4 + a^3 + a^2 + 1), w = a^85, beta = a^15.
    f4_w = pow256(2, 85)
    f4_w2 = mul256(f4_w, f4_w)
    f4_map = {0: 0, 1: 1, f4_w: 2, f4_w2: 3}
    beta = pow256(2, 15)
    bpow = [pow256(beta, j) for j in range(17)]

    parent17 = []
    for c in range(256):
        cw = []
        for j in range(17):
            x = mul256(c, bpow[j])
            tr = x ^ pow256(x, 4) ^ pow256(x, 16) ^ pow256(x, 64)
            cw.append(f4_map[tr])
        parent17.append(tuple(cw))
    assert len(parent17) == len(set(parent17)) == 256
    assert min(17 - cw.count(0) for cw in parent17[1:]) == 12

    sc = tuple(int(ch) for ch in SCALE)
    og = tuple(int(ch) for ch in OFFSET)
    assert len(COORDS) == len(sc) == len(og) == N

    words = []
    for cw in parent17:
        p = tuple(cw[j] for j in COORDS)
        word = "".join(BASES[MUL[a][x] ^ b] for x, a, b in zip(p, sc, og, strict=True))
        if word.count("G") + word.count("C") == W:
            words.append(word)
    return words


def verify(words):
    assert len(words) == len(set(words)) == 130 > 112
    for x in words:
        assert len(x) == N and set(x) <= set(BASES)
        assert x.count("G") + x.count("C") == W
    counts = Counter()
    for x, y in combinations(words, 2):
        dist = sum(a != b for a, b in zip(x, y, strict=True))
        assert dist >= D
        counts[dist] += 1
    assert sum(counts.values()) == comb(len(words), 2)
    ordered = dict(sorted(counts.items()))
    if EXPECTED_DIST is not None:
        assert ordered == EXPECTED_DIST
    return ordered


def main():
    words = construct()
    dist = verify(words)
    upper = 4 ** (N - D + 1)
    assert upper == 4096
    print(f"A_4^GC({N},{D},{W}) >= {len(words)} (GK 2010: 112, gain: +{len(words) - 112})")
    print(f"Exact distance distribution: {dist}")
    print(f"Elementary Singleton upper bound: {upper}")
    print(json.dumps({"interval": [str(len(words)), str(upper)]}))


if __name__ == "__main__":
    main()
