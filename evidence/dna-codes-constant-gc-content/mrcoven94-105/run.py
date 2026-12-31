"""Exact certificates for the single GC,RC cell (16, 10, 8)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm
from operator import ne

N, D, W, M = 16, 10, 8, 196
P = (1, 0, 3, 2, 4, 5, 6, 7)
ORDER = (*range(8), *(8+i for i in reversed(P)))
ROWS = (22541, 3668, 17282, 33091, 50231, 60133, 24735, 37521)
SWITCH = {83, 92, 163, 172}
COMP = str.maketrans('ACGT', 'TGCA')


def rc(word):
    return word[::-1].translate(COMP)


def display(g, t):
    # Flipping one half conjugates raw reversal to reverse complement.
    t ^= 255
    return ''.join('ATCG'[2*((g >> j) & 1) + ((t >> j) & 1)] for j in ORDER)


def construct():
    full = set()
    for x in range(256):
        if x.bit_count() % 2:
            continue
        h = 0
        for i, row in enumerate(ROWS):
            if (x >> i) & 1:
                h ^= row
        for k in (0, 65535):
            full.add(display((257*x) ^ 255, h ^ 839 ^ k))
            if x.bit_count() == 4 and x not in (15, 240):
                switch = 255 if x in SWITCH else 0
                full.add(display(257*x, h ^ switch ^ k))
    assert len(full) == 2*M
    assert all(rc(w) in full and w != rc(w) for w in full)
    return sorted(w for w in full if w < rc(w))


def lower():
    words = construct()
    assert len(words) == M
    mates = [rc(w) for w in words]
    both = words + mates
    assert len(set(both)) == len(both) == 2*M
    for w in both:
        assert len(w) == N and set(w) <= set('ACGT')
        assert w.count('G') + w.count('C') == W and rc(rc(w)) == w
    own, pairs = [0]*(N+1), [0]*(N+1)
    for i, x in enumerate(both):
        for j in range(i):
            dist = sum(map(ne, x, both[j]))
            assert D <= dist <= N
            pairs[dist] += 1
            if i == M+j:
                own[dist] += 1
    assert sum(own) == M and sum(pairs) == comb(2*M, 2)
    assert pairs[D] > 0
    return words, own, pairs


# Symmetrized ordinary dual from PR #734. Each row is indexed by ell.
LIMIT = 1435
PSD = {
    (0, 0): (0, 0, 234065857, 11260158, 225912),
    (1, 0): (17676652790, 7444046429, 422670712, 9036497),
    (1, 1): (43730815292, 3489812594, 87962928),
    (2, 0): (36641874226, 4384755645, 122278542),
    (2, 1): (50893026632, 2111110281),
    (2, 2): (8368981166,),
    (3, 0): (10863876086, 823574717),
    (3, 1): (10706471326,),
}
OCC = {(3, 1): 96503856079, (4, 0): 267807397302}


@cache
def signs(u, a, j):
    return sum((-1)**i * comb(j, i) * comb(u-j, a-i) for i in range(a+1))


@cache
def contrast(x, y, r, ell):
    return sum((-1)**i * comb(ell, i) * perm(x, ell-i) * perm(y, ell-i)
               * perm(r, i)**2 for i in range(ell+1))


def score(r, j, t):
    u = W - r
    total = 0
    for (a, b), row in PSD.items():
        if a > u or b > u:
            continue
        low = (signs(u, a, j) * signs(u, b, t)
               + signs(u, a, t) * signs(u, b, j))
        total += low * sum(w * contrast(u-a, u-b, r, ell)
                           for ell, w in enumerate(row))
    for (a, b), w in OCC.items():
        total += w * (comb(u-j, a) * comb(u-t, b)
                      + comb(u-t, a) * comb(u-j, b))
    return total


def upper():
    m = LIMIT
    assert N == 2*W and m > 1
    for (a, b), row in PSD.items():
        assert 0 <= b <= a <= W and 1 <= len(row) <= W-a+1
        assert all(type(w) is int and w >= 0 for w in row)
    floor = 0
    for (a, b), w in OCC.items():
        assert 0 <= b <= a <= W and type(w) is int and w > 0
        cells = comb(N, a) * comb(N-a, b) * 2**(a+b)
        hits = m * comb(W, a) * comb(W, b)
        q, e = divmod(hits, cells)
        floor += 2*w*((cells-e)*q*q + e*(q+1)**2)
    diag = score(0, 0, 0)
    allowed = [score(r, j, t) for r in range(W+1)
               for j in range(W-r+1) for t in range(W-r+1)
               if 2*r+j+t >= D]
    off = max(allowed)
    gap = floor - m*diag - m*(m-1)*off
    assert len(allowed) == 162 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    words, own, pairs = lower()
    cert = upper()
    hi = (cert['excluded'] - 1) // 2
    assert M <= hi == 717
    result = dict(table='GC,RC', n=N, d=D, w=W, size=M, words=words,
                  self_distances=own, unordered_distances=pairs,
                  upper_bound=hi, upper_certificate=cert)
    first = json.dumps(result, separators=(',', ':'))
    last = json.dumps({'interval': [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == '__main__':
    main()
