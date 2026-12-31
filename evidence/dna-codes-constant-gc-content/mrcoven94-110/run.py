"""Exact certificates for the single GC,RC cell (16, 11, 8)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm
from operator import ne

N, D, W, M = 16, 11, 8, 72
COMP = str.maketrans('ACGT', 'TGCA')
MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))


def rc(word):
    return word[::-1].translate(COMP)


def construct():
    # GF(4) elements 0, 1, omega, omega+1. Addition is bitwise XOR.
    full = set()
    fixed = balanced = 0
    for k in range(256):
        a, b, u, v = (k >> i & 3 for i in (0, 2, 4, 6))

        def block(h):
            letters = []
            for x in (h, h+2):
                for y in range(4):
                    q = MUL[x][x] ^ MUL[x][y] ^ MUL[2][MUL[y][y]]
                    z = a ^ MUL[b][q] ^ MUL[u][x] ^ MUL[v][y]
                    # Select the high bit for y=0,1 and low bit for y=2,3.
                    letters.append(('ATCG' if y < 2 else 'ACTG')[z])
            return ''.join(letters)

        word = block(0) + rc(block(1))
        if word.count('C') + word.count('G') == W:
            balanced += 1
            if word == rc(word):
                fixed += 1
                continue
            full.add(word)
    assert balanced == 150 and fixed == 6 and len(full) == 2*M
    assert all(rc(w) in full for w in full)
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


# Symmetrized ordinary dual from PR #742. Each row is indexed by ell.
LIMIT = 286
PSD = {
    (0, 0): (0, 0, 675629208, 20507509),
    (1, 0): (65480849301, 20755090627, 738270326),
    (1, 1): (138123666494, 6398342828),
    (2, 0): (58703676851, 6398342828),
    (2, 1): (89576799586,),
}
OCC = {(2, 1): 125282237183, (3, 0): 841896633868}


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
    assert len(allowed) == 132 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    words, own, pairs = lower()
    cert = upper()
    hi = (cert['excluded'] - 1) // 2
    assert M <= hi == 142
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
