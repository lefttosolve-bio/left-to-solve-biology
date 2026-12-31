"""Exact certificate for the reverse-complement GC table, (20, 12, 10)."""
import json
from collections import Counter
from itertools import combinations, product
from math import comb

if not __debug__:
    raise SystemExit(1)

N, D, W = 20, 12, 10
BASES = "ATCG"
COMP = str.maketrans(BASES, "TAGC")
MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
# Reversible [20, 5, 12]_4 linear code obtained by symmetrically shortening
# the Hermitian self-dual extended quadratic-residue [30, 15, 12]_4 code over F_4
# at coordinates {0, 29, 1, 28, 2, 27, 3, 26, 4, 25} (keeping 5..24).
ROWS = (
    "10000110133121201122",
    "01000202330030212223",
    "00100301302130132330",
    "00010030130213013233",
    "00001322122112212231",
)
# Palindromic scaling and RC-equivariant affine shift:
#   rev(OFFSET) ^ 1^20 == OFFSET, ensuring RC(C_aff) == C_aff identically.
SCALE = "13321221322312212331"
OFFSET = "20022222023133333113"


def rc(word):
    return word.translate(COMP)[::-1]


def distance(x, y):
    return sum(a != b for a, b in zip(x, y, strict=True))


def construct():
    cw = [(0,) * N]
    for rstr in ROWS:
        row = tuple(int(c) for c in rstr)
        cw = [tuple(x ^ MUL[a][y] for x, y in zip(v, row, strict=True))
              for v in cw for a in range(4)]
    cw_set = set(cw)
    assert len(cw) == len(cw_set) == 1024
    assert min(N - v.count(0) for v in cw[1:]) == D
    assert all(v[::-1] in cw_set for v in cw)

    sc = tuple(int(c) for c in SCALE)
    og = tuple(int(c) for c in OFFSET)
    assert sc == sc[::-1]
    assert tuple(x ^ 1 for x in og[::-1]) == og

    mapped = ["".join(BASES[MUL[a][x] ^ b]
                      for x, a, b in zip(v, sc, og, strict=True))
              for v in cw]
    mapped_set = set(mapped)
    assert len(mapped) == len(mapped_set) == 1024
    assert all(rc(w) in mapped_set for w in mapped)

    code = sorted({min(w, rc(w)) for w in mapped
                   if w.count("G") + w.count("C") == W and distance(w, rc(w)) >= D})
    return code


def verify(code):
    size = len(code)
    assert size == len(set(code)) == 328 > 179
    mates = [rc(x) for x in code]
    rows = code + mates
    assert len(rows) == len(set(rows)) == 2 * size
    for x in rows:
        assert len(x) == N and set(x) <= set(BASES)
        assert sum(c in "GC" for c in x) == W
        assert rc(rc(x)) == x and distance(x, rc(x)) >= D
    for x, y in product(code, mates):
        assert distance(x, y) >= D
    counts = Counter(distance(x, y) for x, y in combinations(rows, 2))
    assert sum(counts.values()) == comb(2 * size, 2) and min(counts) >= D
    assert dict(sorted(counts.items())) == {12: 48432, 14: 37216, 16: 103320, 18: 22944, 20: 2928}
    return dict(sorted(counts.items()))


def main():
    code = construct()
    dist = verify(code)
    # Elementary Singleton upper bound: code + mates has 2*|C| distinct words
    # of length 20 with minimum distance 12, so projection onto the first
    # N - D + 1 = 9 coordinates is injective: 2*|C| <= 4^9 = 262,144.
    upper = (4 ** (N - D + 1)) // 2
    assert upper == 131072
    print(f"A_4^GC,RC({N},{D},{W}) >= {len(code)} (GK 2010: 179, gain: +{len(code) - 179})")
    print(f"Exact distance distribution over code + mates ({2*len(code)} words): {dist}")
    print(f"Elementary Singleton upper bound: {upper}")
    print(json.dumps({"interval": [str(len(code)), str(upper)]}))


if __name__ == "__main__":
    main()
