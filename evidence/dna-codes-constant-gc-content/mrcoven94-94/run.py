"""Integer lower and upper certificates for the GC,RC cell (19, 11, 9)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm
from operator import ne

N, D, W, M = 19, 11, 9, 352
P = (1, 0, 3, 2, 5, 4, 7, 6, 8)
B = (275, 455, 429, 324, 510, 107, 157, 39, 217)
COMP = str.maketrans("ACGT", "TGCA")
# Outside GC and low masks for the C-centered representatives.
EXTRA = (
    (3615, 58332), (14905, 50475), (15418, 71167), (15879, 225638),
    (18339, 186966), (20007, 72730), (29213, 12013), (29726, 130617),
    (30243, 236192), (31269, 183498), (35421, 168582), (35934, 213586),
    (36451, 75467), (45657, 229949), (47224, 222373), (48198, 53480),
    (49785, 162112), (50298, 240020), (50759, 118029), (54350, 59226),
    (55404, 114244), (58454, 226784), (59452, 134065), (59572, 46931),
    (62049, 125946), (62562, 15150), (68766, 239848), (69283, 117873),
    (72874, 58918), (75411, 146683), (75539, 258093), (75989, 25481),
    (76438, 202648), (78490, 174917), (80517, 125574), (81030, 14930),
    (82617, 168954), (83130, 213806), (83591, 75703), (86697, 28909),
    (87182, 3552), (95394, 53652), (99033, 89868), (101089, 245035),
    (101602, 159231), (104652, 79071), (110808, 119587), (111297, 183734),
    (115397, 218861), (115910, 165433), (127200, 172238), (133917, 223426),
    (134430, 178198), (138025, 9740), (138540, 104859), (141138, 191975),
    (146181, 64120), (146694, 76460), (148281, 230148), (148794, 152528),
    (149255, 14153), (150309, 87221), (150694, 719), (156437, 221040),
    (160028, 161063), (160545, 4542), (161058, 115050), (165210, 106278),
    (166236, 51532), (167266, 228609), (167491, 252871), (177474, 134556),
    (178500, 220150), (180600, 8842), (181061, 149011), (182724, 118859),
    (184652, 240521), (192864, 241712), (199585, 149359), (200098, 235451),
    (201995, 259787), (203176, 224568), (205266, 21566), (209304, 124927),
    (211332, 241996), (213432, 51248), (213893, 175273), (214406, 228477),
    (223284, 119399), (225696, 219786), (231298, 64440), (231904, 124641),
    (233896, 132852), (237905, 15062), (238738, 133251), (246212, 68903),
)


def rc(s):
    return s[::-1].translate(COMP)


def p(x):
    return sum(((x >> i) & 1) << P[i] for i in range(9))


def literal(g, t, center):
    assert 0 <= g < 1 << 18 and 0 <= t < 1 << 18
    t ^= 52
    s = ''.join('ATCG'[2*((g >> j) & 1) + ((t >> j) & 1)] for j in range(18))
    return s[:9] + center + ''.join(s[9+j] for j in reversed(P))


def representatives():
    h = [0]
    for j in range(9):
        row = B[j] | (p(B[P[j]]) << 9)
        h += [v ^ row for v in h]
    assert len(h) == 512 and h[511] == 233419
    parent = [literal(513*i ^ 511, v, 'AT'[i.bit_count() % 2])
              for i, v in enumerate(h)]
    for i, s in enumerate(parent):
        assert rc(s) == parent[p(i) ^ 511]
        if i:
            assert (513*i | h[i]).bit_count() + i.bit_count() % 2 >= D
    result = [s for s in parent if s[9] == 'A']
    assert len(result) == 256 and len(EXTRA) == M - 256
    return result + [literal(g, t, 'C') for g, t in EXTRA]


def lower():
    assert (N, D, W) == (19, 11, 9) and M > 285
    words = representatives()
    mates = [rc(x) for x in words]
    doubled = words + mates
    assert len(words) == M and len(doubled) == len(set(doubled)) == 2*M
    for x in doubled:
        assert type(x) is str and len(x) == N and set(x) <= set("ACGT")
        assert x.count("G") + x.count("C") == W
    own, pairs = [0]*(N+1), [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        assert rc(y) == x
        d = sum(map(ne, x, y))
        assert d >= D and d % 2 == 1
        own[d] += 1
    # This includes every word against every mate, in particular its own.
    for i, x in enumerate(doubled):
        for j in range(i):
            d = sum(map(ne, x, doubled[j]))
            assert D <= d <= N
            pairs[d] += 1
    assert sum(own) == M and sum(pairs) == comb(2*M, 2) and pairs[D]
    return words, own, pairs


# The ordinary dual multipliers and kernel evaluation are adapted from #772.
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
    words, own, pairs = lower()
    cert = upper_bound()
    hi = (cert['excluded'] - 1) // 2
    assert M <= hi == 5981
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
