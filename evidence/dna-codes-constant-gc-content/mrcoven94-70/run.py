"""Certified ordinary constant-GC bounds at length 14, distance 10, weight 7."""
if not __debug__:
    raise SystemExit(1)

import json
from math import comb
from operator import ne

N, D, W = 14, 10, 7
LOWER, UPPER = 64, 132

# Each row gives two binary linear forms on a seven-bit even message.
CUTS = ((14, 22), (25, 41), (49, 81), (37, 67),
        (13, 73), (19, 69), (7, 35))


def lower_bound():
    assert len(CUTS) == 7
    for i, row in enumerate(CUTS):
        assert len(row) == 2 and row[0] != row[1]
        for mask in row:
            assert 0 < mask < 128 and mask.bit_count() == 3
            assert not (mask >> i) & 1

    words = []
    for x in range(128):
        if x.bit_count() % 2:
            continue
        letters = []
        for i, row in enumerate(CUTS):
            for j, mask in enumerate(row):
                gc = ((x >> i) & 1) ^ j
                low = (x & mask).bit_count() & 1
                letters.append("ATCG"[2 * gc + low])
        words.append("".join(letters))

    words.sort()
    assert len(words) == len(set(words)) == LOWER
    hist = [0] * (N + 1)
    for i, word in enumerate(words):
        assert len(word) == 14 and set(word) <= set("ACGT")
        assert word.count("C") + word.count("G") == 7
        for j in range(i):
            distance = sum(map(ne, word, words[j]))
            assert 10 <= distance <= 14
            hist[distance] += 1
    assert sum(hist) == comb(LOWER, 2) == 2016
    assert hist == [0] * 10 + [1568, 0, 224, 0, 224]
    return words, hist


def squares(hits, cells):
    # Minimum sum of squared integer occupancies, including self-pairs.
    q, e = divmod(hits, cells)
    return (cells - e) * q**2 + e * (q + 1)**2


def score(r, j, t):
    # Common class size u, with j GC and t AT within-class disagreements.
    u = W - r
    x, y = u - 2*j, u - 2*t
    a, b = u - j, u - t
    # Association-scheme Gram terms in order 002, 101+011, 200+020, 110.
    contrast = (u*(u-1))**2 - 2*(u*r)**2 + (r*(r-1))**2
    mixed = (x+y) * (u*(u-1) - r*r)
    two_signs = (x*x + y*y - 2*u) // 2
    psd = 97*contrast + 1248*mixed + 15288*two_signs + 936*x*y
    # Two AT classes, or three exact letters split between the classes.
    return psd + 2184*comb(u, 2) + 57408*(a*comb(b, 2) + b*comb(a, 2))


def certificate(m, diagonal, values, guarantee):
    largest = max(values)
    ceiling = m*diagonal + m*(m-1)*largest
    assert guarantee > ceiling
    return dict(excluded=m, pair_types=len(values), diagonal=diagonal,
                max_off_diagonal=largest, guarantee=guarantee,
                ceiling=ceiling, gap=guarantee-ceiling)


def direct_dual():
    m = 137
    values = [score(r, j, t) for r in range(8)
              for j in range(8-r) for t in range(8-r) if 2*r+j+t >= D]
    assert len(values) == 87
    classes = squares(m*comb(7, 2), comb(14, 2))
    letters = squares(m*7*comb(7, 2), 14*comb(13, 2)*2**3)
    proof = certificate(m, score(0, 0, 0), values, 2184*classes + 2*57408*letters)
    assert proof["gap"] == 17026548
    return proof


def shortened_dual():
    # A 133-word code gives 34 words sharing one first letter.
    # After exchanging classes if needed and deleting it, n=13 and w=6.
    m = 34
    assert 4*(m-1) == UPPER and UPPER + 1 > 4*(m-1)

    def local_score(a, b):
        # Exact GC and AT agreements, respectively.
        return 2*comb(b, 2) + 2*a + a*b

    values = [local_score(6-r-j, 7-r-t) for r in range(7)
              for j in range(7-r) for t in range(8-r) if 2*r+j+t >= D]
    assert len(values) == 57
    aa = squares(m*comb(7, 2), 4*comb(13, 2))
    g = squares(m*6, 2*13)
    ga = squares(m*6*7, 4*13*12)
    proof = certificate(m, local_score(6, 7), values, 2*aa + 2*g + ga)
    assert proof["gap"] == 4
    return proof


def main():
    assert (N, D, W, LOWER, UPPER) == (14, 10, 7, 64, 132)
    words, hist = lower_bound()
    direct = direct_dual()
    shortened = shortened_dual()
    hi = min(direct["excluded"] - 1, 4*(shortened["excluded"] - 1))
    assert hi == UPPER
    result = dict(problem="dna-codes-constant-gc-content", table="GC",
                  variant="ordinary-gc", n=N, d=D, w=W, size=len(words),
                  unordered_distances=hist, direct_dual=direct,
                  shortened_dual=shortened, words=words)
    record = json.dumps(result, separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(hi)]})
    assert record.isascii() and len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
