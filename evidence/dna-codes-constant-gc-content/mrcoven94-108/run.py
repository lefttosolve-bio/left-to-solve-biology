"""Exact certificates for the single GC,RC cell (16, 9, 8)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm
from operator import ne

N, D, W, M = 16, 9, 8, 382
COMP = str.maketrans('ACGT', 'TGCA')
COLUMNS = (551, 1007, 676, 617, 727, 936, 25, 874)


def rc(word):
    return word[::-1].translate(COMP)


def half(x, y):
    # Values of an affine binary function on the eight points of F_2^3.
    g = (255*(x & 1) ^ 170*((x >> 1) & 1)
         ^ 204*((x >> 2) & 1) ^ 240*((x >> 3) & 1))
    z = x + 32*y
    return ''.join('ATCG'[2*((g >> i) & 1) + ((col & z).bit_count() & 1)]
                   for i, col in enumerate(COLUMNS))


def construct():
    def word(x, y):
        return half(x, y) + rc(half(y, x))

    words = []
    for x in range(32):
        for y in range(x):
            w = word(x, y)
            assert rc(w) == word(y, x)
            if w.count('C') + w.count('G') == W:
                words.append(w)
    return sorted(words)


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
    # All word-word, word-mate (including self), and mate-mate pairs.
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


# Symmetrized ordinary dual from PR #725.
LIMIT = 7941
PSD = {
    (0, 0): (0, 0, 577461102, 45214630, 1624101, 45306),
    (1, 0): (57147141260, 20091620165, 1749608824, 67450426, 1812232),
    (1, 1): (127467811836, 14700555788, 648074028, 17730168),
    (2, 0): (105782039374, 19126385217, 995356887, 29780000),
    (2, 1): (223128309427, 16279561745, 531905041),
    (2, 2): (66159213629, 3445792377),
    (3, 0): (49831458983, 7446381422, 361494946),
    (3, 1): (87178547126, 4810326158),
    (3, 2): (41349508518,),
    (4, 0): (0, 3142562647),
    (4, 1): (16374405373,),
    (5, 0): (21336346395,),
}
OCC = {(4, 1): 799203300640, (5, 0): 640421187930}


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
    assert len(allowed) == 190 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    words, own, pairs = lower()
    cert = upper()
    hi = (cert['excluded'] - 1) // 2
    assert M <= hi == 3970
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
