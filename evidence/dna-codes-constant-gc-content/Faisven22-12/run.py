"""Exact certificate for the reverse-complement constant-GC table, (16, 11, 8)."""
import json
from collections import Counter
from itertools import combinations
from math import comb

if not __debug__:
    raise SystemExit(1)

N, D, W = 16, 11, 8
BASES = "ATCG"
COMP = str.maketrans("ATCG", "TAGC")
MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
COORDS = tuple(range(1, 17))
SCALE = "2232311221132322"
OFFSET = "2110312233021003"
EXPECTED_DIST = {11: 1364, 12: 800, 15: 364, 16: 28}
EXPECTED_RC_DIST = {11: 2456, 12: 1600, 15: 1000, 16: 128}


def rc(word):
    return word[::-1].translate(COMP)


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

    punct = [tuple(cw[j] for j in COORDS) for cw in parent17]
    pset = set(punct)
    assert all(p[::-1] in pset for p in punct)

    sc = tuple(int(ch) for ch in SCALE)
    og = tuple(int(ch) for ch in OFFSET)
    assert len(COORDS) == len(sc) == len(og) == N
    assert sc == sc[::-1]
    assert all(og[N - 1 - i] == (og[i] ^ 1) for i in range(N))

    words = []
    for p in punct:
        word = "".join(BASES[MUL[a][x] ^ b] for x, a, b in zip(p, sc, og, strict=True))
        if word.count("G") + word.count("C") == W:
            rw = rc(word)
            if sum(a != b for a, b in zip(word, rw, strict=True)) >= D and word < rw:
                words.append(word)
    return words


def verify(words):
    assert len(words) == len(set(words)) == 72 > 68
    rcs = [rc(x) for x in words]
    assert not (set(words) & set(rcs))
    for x in words:
        assert len(x) == N and set(x) <= set(BASES)
        assert x.count("G") + x.count("C") == W

    counts = Counter()
    for x, y in combinations(words, 2):
        dist = sum(a != b for a, b in zip(x, y, strict=True))
        assert dist >= D
        counts[dist] += 1
    assert sum(counts.values()) == comb(len(words), 2)

    rc_counts = Counter()
    for x in words:
        for ry in rcs:
            dist = sum(a != b for a, b in zip(x, ry, strict=True))
            assert dist >= D
            rc_counts[dist] += 1
    assert sum(rc_counts.values()) == len(words) * len(words)

    ordered = dict(sorted(counts.items()))
    ordered_rc = dict(sorted(rc_counts.items()))
    if EXPECTED_DIST is not None:
        assert ordered == EXPECTED_DIST
    if EXPECTED_RC_DIST is not None:
        assert ordered_rc == EXPECTED_RC_DIST
    return ordered, ordered_rc


def main():
    words = construct()
    dist, rc_dist = verify(words)
    upper = (4 ** (N - D + 1)) // 2
    assert upper == 2048
    print(f"A_4^(GC,RC)({N},{D},{W}) >= {len(words)} (ASP 2012: 68, gain: +{len(words) - 68})")
    print(f"Exact pairwise distance distribution: {dist}")
    print(f"Exact cross-RC distance distribution: {rc_dist}")
    print(f"Elementary Singleton upper bound: {upper}")
    print(json.dumps({"interval": [str(len(words)), str(upper)]}))


if __name__ == "__main__":
    main()
