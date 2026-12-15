"""Exact ordinary constant-GC bounds for length 19, distance 11, weight 9."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from itertools import combinations
from math import comb, perm

N, D, W = 19, 11, 9
M = 764
ROWS = (40102, 76557, 149075, 58162, 87148, 145561, 201620, 173409, 116938)


def construct():
    # XOR table on the nine input bits. Bit zero is the first column.
    h = [0]
    for row in ROWS:
        assert 0 <= row < 1 << 18
        h += [x ^ row for x in h]
    assert len(h) == 512
    parent = []
    words = []
    for i in range(512):
        if i.bit_count() % 2:
            continue
        for v in (0, 1):
            for u in (0, 1):
                g = (513 * i) ^ (511 * v) ^ (v << 18)
                t = h[i] ^ (515 * v) ^ (524287 * u)
                assert 0 <= g < 1 << N and 0 <= t < 1 << N
                parent.append((g, t))
                g ^= 511
                if g.bit_count() == W:
                    words.append(''.join('ATCG'[2*((g >> j) & 1) + ((t >> j) & 1)]
                                         for j in range(N)))
    assert len(parent) == len(set(parent)) == 1024
    assert parent[0] == (0, 0)
    assert min((g | t).bit_count() for g, t in parent[1:]) == D
    return sorted(words)


def verify(words):
    assert (N, D, W) == (19, 11, 9)
    assert len(words) == len(set(words)) == M == 764
    assert M > max(615, 2*285)
    for word in words:
        assert type(word) is str and len(word) == 19
        assert set(word) <= set('ACGT')
        assert word.count('C') + word.count('G') == 9
    assert [sum(w[-1] == c for w in words) for c in 'ATCG'] == [256, 256, 126, 126]
    counts = [0] * (N+1)
    for x, y in combinations(words, 2):
        dist = sum(a != b for a, b in zip(x, y, strict=True))
        assert dist >= 11
        counts[dist] += 1
    assert counts[D] > 0 and sum(counts) == comb(M, 2) == 291466
    return counts


# Positive integer multipliers, with no diagonal normalization.
# Triples index the signed Gram kernels. Quadruples index occupancies.
COEFF = {
    (0, 0, 2): 18406772763811,
    (0, 0, 3): 973053918535,
    (0, 0, 4): 24608189211,
    (0, 0, 5): 399056510,
    (0, 1, 0): 2350068214197506,
    (0, 1, 1): 434218391762839,
    (0, 1, 2): 24721838327792,
    (0, 1, 3): 672688692776,
    (0, 1, 4): 11221646168,
    (0, 2, 0): 3313879666071917,
    (0, 2, 1): 364144820629111,
    (0, 2, 2): 13375984694534,
    (0, 2, 3): 258191573562,
    (0, 3, 0): 1892724615632741,
    (0, 3, 1): 150766793467691,
    (0, 3, 2): 4194389616751,
    (0, 4, 0): 504048281478761,
    (0, 4, 1): 37565287749369,
    (1, 0, 0): 215515238464039,
    (1, 0, 1): 313851094031296,
    (1, 0, 2): 21610144592730,
    (1, 0, 3): 636213635914,
    (1, 0, 4): 10726461891,
    (1, 1, 0): 5816063438001963,
    (1, 1, 1): 481575718766270,
    (1, 1, 2): 15775854683862,
    (1, 1, 3): 280447442483,
    (1, 2, 0): 4696894209924327,
    (1, 2, 1): 262098445611435,
    (1, 2, 2): 5875081752154,
    (1, 3, 0): 2009948434799501,
    (1, 3, 1): 79877621519671,
    (1, 4, 0): 563479316240070,
    (2, 0, 0): 577127787822556,
    (2, 0, 1): 230139983469273,
    (2, 0, 2): 11086645146553,
    (2, 0, 3): 234422728306,
    (2, 1, 0): 3886652308890352,
    (2, 1, 1): 222706435335773,
    (2, 1, 2): 5062368504664,
    (2, 2, 0): 2242553689827152,
    (2, 2, 1): 84624667540648,
    (2, 3, 0): 634685006554816,
    (3, 0, 1): 102002947482066,
    (3, 0, 2): 4080117899283,
    (3, 1, 0): 1421694414682915,
    (3, 1, 1): 57121650589938,
    (3, 2, 0): 634685006554843,
    (4, 0, 1): 57121650589942,
    (4, 1, 0): 222139752294288,
    (5, 0, 0): 634685006554981,
    (0, 5, 0, 0): 20309920209744076,
    (1, 4, 0, 0): 2278582090065921,
    (4, 1, 0, 0): 13201448136343398,
}
LIMIT = 11964


@cache
def kraw(n, a, j):
    return sum((-1)**i * comb(j, i) * comb(n-j, a-i) for i in range(a+1))


@cache
def contrast(a, b, ell, r):
    return sum((-1)**i * comb(ell, i) * perm(W-r-a, ell-i)
               * perm(N-W-r-b, ell-i) * perm(r, i)**2 for i in range(ell+1))


def kernel(idx, r, j, t):
    a, b, *tail = idx
    u, v = W-r, N-W-r
    if a > u or b > v:
        return 0
    if len(tail) == 2:
        c, d = tail
        return comb(u-j, a)*comb(v-t, b)*comb(u-a, c)*comb(v-b, d)
    ell, = tail
    return kraw(u, a, j)*kraw(v, b, t)*contrast(a, b, ell, r)


def collisions(idx, m):
    a, b, c, d = idx
    cells = (comb(N, a)*comb(N-a, b)*comb(N-a-b, c)
             * comb(N-a-b-c, d)*2**(a+b))
    hits = m*comb(W, a)*comb(N-W, b)*comb(W-a, c)*comb(N-W-b, d)
    q, e = divmod(hits, cells)
    return (cells-e)*q*q + e*(q+1)**2



def upper_bound():
    m = LIMIT
    assert m == 11964 and len(COEFF) == 54
    assert sum(len(z) == 4 for z in COEFF) == 3
    for z, weight in COEFF.items():
        assert all(type(x) is int and x >= 0 for x in (*z, weight))
        assert weight > 0 and len(z) in (3, 4) and sum(z) > 0
        a, b, *rest = z
        assert a <= W and b <= N-W
        if len(rest) == 1:
            assert rest[0] <= min(W-a, N-W-b)
        else:
            c, d = rest
            assert c <= W-a and d <= N-W-b
        assert kernel(z, 0, 0, 0) > 0

    def score(r, j, t):
        return sum(w*kernel(z, r, j, t) for z, w in COEFF.items())

    diag = score(0, 0, 0)
    allowed = [score(r, j, t) for r in range(W+1)
               for j in range(W-r+1) for t in range(N-W-r+1)
               if 2*r+j+t >= D]
    off = max(allowed)
    floor = sum(w*collisions(z, m) for z, w in COEFF.items() if len(z) == 4)
    gap = floor - m*diag - m*(m-1)*off
    assert len(allowed) == 280
    assert diag == 119644715726779074905
    assert off == 9130731316512827
    assert floor == 2738321145205674120707544
    assert gap == 52815171793821910560 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    words = construct()
    counts = verify(words)
    cert = upper_bound()
    hi = cert['excluded'] - 1
    result = dict(problem='dna-codes-constant-gc-content', table='GC',
                  variant='ordinary-gc', n=N, d=D, w=W, size=M,
                  min_distance=D, lower_bound=M, upper_bound=hi, words=words,
                  unordered_pairs=counts, upper_certificate=cert)
    first = json.dumps(result, separators=(',', ':'))
    last = json.dumps({'interval': [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == '__main__':
    main()
