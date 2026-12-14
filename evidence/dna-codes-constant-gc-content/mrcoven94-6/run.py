"""GC,RC (18,12,9). Also check the separate length-13 bound."""
import json
from collections import Counter
from itertools import combinations, product
from math import comb

if not __debug__:
    raise SystemExit(1)

BASES = "ATCG"
COMP = str.maketrans(BASES, "TAGC")
F = range(4)


def rc(word):
    return word.translate(COMP)[::-1]


def distance(x, y):
    return sum(a != b for a, b in zip(x, y, strict=True))


def verify(code, size, n, d, weight):
    assert len(code) == len(set(code)) == size
    mates = [rc(x) for x in code]
    rows = code + mates
    assert len(rows) == len(set(rows)) == 2 * size
    for x in rows:
        assert len(x) == n and set(x) <= set(BASES)
        assert sum(c in "GC" for c in x) == weight
        assert rc(rc(x)) == x and distance(x, rc(x)) >= d
    for x, y in product(code, mates):
        assert distance(x, y) >= d
    counts = Counter(distance(x, y) for x, y in combinations(rows, 2))
    assert sum(counts.values()) == comb(2 * size, 2) and min(counts) >= d
    return counts


def mul(x, y):
    # Binary polynomial multiplication modulo t^2 + t + 1.
    z = (x if y & 1 else 0) ^ (x << 1 if y & 2 else 0)
    return z ^ 7 if z & 4 else z


def shift(p):
    a, b, c, d = p
    return a, b, c ^ a, d ^ a ^ b


def half(p):
    a, b, c, d = p
    chars = []
    for y in F:
        for x in (0, 2):
            q = mul(x, x) ^ mul(x, y) ^ mul(2, mul(y, y))
            v = mul(a, q) ^ mul(b, x) ^ mul(c, y) ^ d
            chars.append(BASES[mul(2 if y < 2 else 1, v)])
    return "".join(chars)


def construct():
    tags = {0: "AC", 1: "AG", 3: "TC"}
    code = []
    by_class = Counter()
    for p in product(F, repeat=4):
        t = shift(p)
        assert shift(t) == p
        outside = half(p) + rc(half(t))
        if sum(c in "GC" for c in outside) != 8 or p >= t:
            continue
        by_class[p[0]] += 1
        code.append(outside[:8] + tags[p[0]] + outside[8:])
    assert by_class == {0: 24, 1: 24, 3: 24}
    return code


def sign(s, x):
    return 1 - 2 * ((s & x).bit_count() & 1)


def krawtchouk(k, a):
    # Degree k character sum for 18 positions with a agreements.
    return sum(comb(a, i) * 3**i * comb(18 - a, k - i) * (-1)**(k - i)
               for i in range(k + 1))


def upper18():
    # Exclude any set of 602 rows, with no symmetry assumption.
    m = 602
    for x, y in product(F, repeat=2):
        assert sum(sign(s, x) * sign(s, y) for s in F) == 4 * (x == y)
        assert sign(2, x) == (1 if BASES[x] in "AT" else -1)
    diagonal = 32 * (18 - 6) * (18 - 3) * (18 - 2)
    for a in range(19):
        f = (a - 6) * (a - 3) * (a - 2)
        assert 32 * f == sum(c * krawtchouk(i, a)
                             for i, c in enumerate((144, 72, 16, 3)))
        if a <= 6:
            assert f <= 0
    assert comb(18, 2) == 9 * 17
    # Multiplicities in the sum over triples, with L scaled by 51.
    assert comb(17, 2) * 3 * 9 == 72 * 51
    assert comb(16, 1) * 3 * 17 == 16 * 51

    # Fourier transform of the integral reference histogram on three letters.
    triples = list(product(F, repeat=3))
    gc_pairs = {(2, 2, 0), (2, 0, 2), (0, 2, 2)}

    def reference(z):
        return 8 if len({x >> 1 for x in z}) == 1 else 10

    for s in triples:
        v = sum(reference(z) * sign(s[0], z[0]) * sign(s[1], z[1])
                * sign(s[2], z[2]) for z in triples)
        assert v == (608 if not any(s) else -32 if s in gc_pairs else 0)

    # Parities of the negative sign counts at a position add modulo two.
    parity = [(u, v, u ^ v) for u, v in product(range(2), repeat=2)]
    minimum = min(sum((i ^ j ^ k) == 0 for i, j, k in product(u, v, w))
                  for u, v, w in product(parity, repeat=3))
    assert minimum == 9 and m % 4 == 2
    w_min = 4 * minimum

    # 51 L = 9 U + 17 V + 51 W, with V centered as in the proof.
    # The following comparisons clear all denominators.
    offset = 608 - m
    assert offset == 6
    u_max = 4 * (3 * offset + 4 * comb(offset, 2)) - 3 * offset**2
    assert u_max == 204
    bound = 108
    for error in (6, 8):  # exact minimum, then the entire remaining tail
        norm = 64 * error - offset**2
        if error == 6:
            # 51 L = 17 (U+V+W) - 8 U + 34 W.
            assert 17 * norm + 34 * w_min - 8 * u_max >= 51 * bound
        else:
            # 17 L >= 3 (U+V+W) + 14 W.
            assert 3 * norm + 14 * w_min >= 17 * bound
    # Undo the GC pair shift after summing over all triples.
    correction = 2 * 32 * 9 * m - comb(18, 2) * 32**2
    lower = 144 * m**2 + 16 * correction + 3 * comb(18, 3) * bound
    assert lower > m * diagonal
    assert m == 2 * (300 + 1)
    return 300


def rank2(rows):
    pivots = {}
    for x in rows:
        while x:
            h = x.bit_length()
            if h not in pivots:
                pivots[h] = x
                break
            x ^= pivots[h]
    return len(pivots)


def auxiliary13():
    code = """GGTCTGATCAAGA GTGTGCAATCAAG TGGGCTACATGAA ATCGGAATGTTGC
              TCAGAGATTGCTG CATAGGAGTTGCT TATACTCACGTGG ATTCTACGACGTG
              TTATACCCGAGGT AAACCCAAAACCC""".split()
    assert verify(code, 10, 13, 10, 6) == {10: 156, 11: 33, 13: 1}
    # A supporting line for the column agreement cost on all histograms.
    for a in range(33):
        for t in range(33 - a):
            for c in range(33 - a - t):
                g = 32 - a - t - c
                assert sum(comb(v, 2) for v in (a, t, c, g)) >= 112 + 16 - c - g
    lower = 13 * (112 + 16) - 32 * 6
    assert lower == 3 * comb(32, 2) - 16 == 1472
    # Local matrices for direct plus crossed agreements, reduced modulo 2.
    def local_rank(states, entry):
        return rank2(sum((entry(x, y) & 1) << j for j, y in enumerate(states))
                     for x in states)

    def mirror(x, y):
        return sum(a == b for a, b in product(x, y))

    def center(x, y):
        return (x == y) + (x == (y ^ 1))

    r = local_rank(list(product(F, repeat=2)), mirror)
    s = local_rank(F, center)
    assert r == s == 2
    assert (13 + 2) % 2 == 1 and (3 + 3) % 2 == 0
    assert 6 * r + s < rank2(1 << j for j in range(16))


if __name__ == "__main__":
    words = construct()
    assert verify(words, 72, 18, 12, 9) == {
        12: 3248, 13: 3456, 14: 1680, 16: 712, 17: 1152, 18: 48
    }
    upper = upper18()
    auxiliary13()
    print(json.dumps({"table": "GC,RC", "n": 18, "d": 12, "w": 9, "words": words}))
    print(json.dumps({"interval": [str(len(words)), str(upper)]}))
