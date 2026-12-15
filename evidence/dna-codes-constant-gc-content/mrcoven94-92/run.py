"""Ordinary constant-GC certificate at (19, 13, 9)."""
if not __debug__:
    raise SystemExit(1)

import json
from itertools import combinations
from math import comb, perm
from operator import ne

N, D, W = 19, 13, 9
ALPHABET = "ATCG"
# Digit i has its high and low bits given by the two binary forms.
HIGH = (1, 2, 4, 6, 3, 5, 7, 104, 112, 120, 104, 112, 120,
        119, 123, 109, 119, 123, 109)
LOW = (32, 84, 94, 74, 10, 20, 30, 101, 103, 99, 58, 44, 54,
       67, 69, 71, 40, 48, 56)
SHIFT = (1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 1, 1)


def lower_bound():
    assert len(HIGH) == len(LOW) == len(SHIFT) == N
    assert set(HIGH[:7]) == set(range(1, 8))
    assert all(0 < a < 128 for a in HIGH + LOW)
    assert SHIFT[:7] == (1,) * 7
    for j in (7, 13):
        assert HIGH[j:j+3] == HIGH[j+3:j+6]
        assert SHIFT[j:j+6] == (0, 0, 0, 1, 1, 1)

    weights = [0] * (N+1)
    words = []
    for x in range(128):
        chars = []
        distance = 0
        for a, b, s in zip(HIGH, LOW, SHIFT, strict=True):
            h = (x & a).bit_count() & 1
            t = (x & b).bit_count() & 1
            distance += h | t
            chars.append(ALPHABET[2*(h ^ s) + t])
        assert (x == 0 and distance == 0) or (x != 0 and distance >= D)
        weights[distance] += 1
        word = "".join(chars)
        gc = word.count("C") + word.count("G")
        assert gc == (9 if x & 7 else 13)
        if gc == W:
            words.append(word)
    assert weights == [1] + [0]*12 + [55, 36, 1, 13, 15, 6, 1]

    words.sort()
    assert len(words) == len(set(words)) == 112
    for word in words:
        assert len(word) == 19 and set(word) <= set("ACGT")
        assert sum(c in "GC" for c in word) == 9
    pairs = [0] * (N+1)
    for x, y in combinations(words, 2):
        distance = sum(map(ne, x, y))
        assert distance >= 13
        pairs[distance] += 1
    assert sum(pairs) == comb(len(words), 2) == 6216
    assert pairs == [0]*13 + [2728, 1752, 56, 624, 720, 288, 48]
    assert len(words) > 83 > 2 * 39
    return words, pairs


# (number of GC signs, number of AT signs, number of contrasts) -> weight
PSD = {
    (0, 0, 2): 2845528,   (0, 0, 3): 77359,
    (0, 1, 0): 25528608,  (0, 1, 1): 52379040,  (0, 1, 2): 1820595,
    (0, 2, 0): 451894464, (0, 2, 1): 29129520,  (0, 3, 0): 301199472,
    (1, 0, 1): 46961208,  (1, 0, 2): 1660560,
    (1, 1, 0): 451894464, (1, 1, 1): 29129520,  (1, 2, 0): 194002368,
    (2, 0, 0): 473612832, (2, 0, 1): 24008400,  (2, 1, 0): 301199472,
    (3, 0, 0): 106943328,
}
# (number of exact GC letters, number of exact AT letters) -> weight
OCC = {(1, 2): 857576832, (3, 0): 1554049152}


def signs(n, j, a):
    return sum((-1)**i * comb(j, i) * comb(n-j, a-i) for i in range(a+1))


def score(r, j, t):
    u, v = W-r, N-W-r
    total = 0
    for (a, b, ell), weight in PSD.items():
        if a > u or b > v:
            continue
        contrast = sum((-1)**i * comb(ell, i) * perm(r, i)**2
                       * perm(u-a, ell-i) * perm(v-b, ell-i)
                       for i in range(ell+1))
        total += weight * signs(u, j, a) * signs(v, t, b) * contrast
    for (a, b), weight in OCC.items():
        total += weight * comb(u-j, a) * comb(v-t, b)
    return total


def upper_bound():
    # Take a subset of exactly m words from any putative larger code.
    m = 452
    for (a, b, ell), weight in PSD.items():
        assert 0 <= a <= W and 0 <= b <= N-W and weight > 0
        assert 0 <= ell <= min(W-a, N-W-b)
    floor = 0
    for (a, b), weight in OCC.items():
        assert 0 <= a <= W and 0 <= b <= N-W and weight > 0
        bins = comb(N, a) * comb(N-a, b) * 2**(a+b)
        hits = m * comb(W, a) * comb(N-W, b)
        q, e = divmod(hits, bins)
        floor += weight * ((bins-e)*q*q + e*(q+1)**2)

    diag = score(0, 0, 0)
    off = [score(r, j, t) for r in range(min(W, N-W)+1)
           for j in range(W-r+1) for t in range(N-W-r+1)
           if 2*r + j + t >= D]
    assert len(off) == 202
    assert (diag, max(off)) == (1424392687872, 4337577216)
    cap = m*diag + m*(m-1)*max(off)
    assert (floor, cap) == (1528064505211392, 1528049285554176)
    assert floor - cap == 15219657216 > 0
    return m-1, dict(excluded=m, types=len(off), diagonal=diag,
                     max_off=max(off), floor=floor, cap=cap, gap=floor-cap)


if __name__ == "__main__":
    words, pairs = lower_bound()
    upper, proof = upper_bound()
    record = json.dumps(dict(table="GC", n=N, d=D, w=W, size=len(words),
                             words=words, pairs=pairs, upper=proof),
                        separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(upper)]})
    assert len(record.encode()) + len(claim.encode()) + 2 < 950000
    print(record)
    print(claim)
