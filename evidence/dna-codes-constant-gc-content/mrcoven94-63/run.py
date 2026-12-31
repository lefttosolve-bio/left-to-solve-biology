"""Integer certificates for the secondary GC,RC entry (12,3,6)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, product
from math import comb, perm

N, D, W, M = 12, 3, 6, 65256
F = 4095
LETTERS = "ATCG"
COMP = str.maketrans("ACGT", "TGCA")
B = (4, 6, 8, 9, 12, 13, 14, 15, 11, 10, 7, 5)
ROWS = (
    (119, 4), (123, 2), (125, 14), (126, 11), (159, 4), (175, 15),
    (187, 14), (189, 10), (215, 1), (219, 6), (221, 5), (222, 15),
    (238, 13), (243, 10), (303, 3), (311, 12), (317, 6), (318, 9),
    (335, 6), (343, 11), (347, 7), (359, 1), (363, 12), (366, 14),
    (380, 3), (413, 3), (414, 8), (435, 0), (438, 13), (441, 7),
    (442, 11), (459, 0), (461, 4), (462, 5), (469, 9), (470, 2),
    (485, 12), (486, 11), (489, 8), (492, 10), (497, 11), (498, 6),
    (504, 1), (543, 13), (559, 7), (573, 9), (591, 0), (599, 6),
    (603, 10), (605, 1), (615, 12), (619, 3), (630, 13), (634, 0),
    (655, 11), (667, 1), (669, 12), (683, 10), (686, 4), (693, 7),
    (694, 10), (698, 9), (717, 10), (718, 2), (729, 11), (730, 3),
    (732, 0), (739, 7), (741, 0), (742, 5), (745, 13), (746, 1),
    (748, 6), (753, 3), (756, 1), (798, 11), (807, 4), (811, 0),
    (814, 2), (825, 15), (828, 10), (843, 2), (845, 9), (853, 4),
    (854, 14), (857, 3), (858, 4), (860, 6), (869, 14), (870, 9),
    (873, 11), (876, 1), (881, 0), (903, 12), (915, 6), (917, 2),
    (918, 5), (921, 8), (924, 1), (931, 13), (933, 9), (934, 3),
    (937, 14), (938, 6), (963, 5), (966, 10), (977, 7), (978, 15),
    (994, 4), (1079, 8), (1086, 0), (1103, 5), (1115, 3), (1118, 2),
    (1127, 14), (1133, 10), (1134, 4), (1139, 1), (1141, 11), (1145, 0),
    (1167, 0), (1175, 14), (1179, 10), (1181, 9), (1182, 5), (1203, 5),
    (1205, 15), (1206, 2), (1210, 6), (1223, 4), (1229, 1), (1230, 12),
    (1237, 10), (1241, 8), (1251, 3), (1257, 6), (1258, 15), (1266, 0),
    (1295, 10), (1303, 13), (1307, 11), (1309, 14), (1323, 8), (1325, 11),
    (1326, 6), (1331, 9), (1337, 12), (1338, 7), (1351, 9), (1357, 13),
    (1363, 15), (1366, 6), (1369, 10), (1386, 3), (1393, 6), (1419, 15),
    (1422, 13), (1429, 12), (1434, 2), (1443, 4), (1445, 6), (1446, 7),
    (1449, 10), (1457, 13), (1475, 13), (1481, 14), (1551, 2), (1559, 0),
    (1566, 1), (1579, 1), (1587, 6), (1589, 3), (1590, 11), (1593, 5),
    (1611, 11), (1613, 8), (1621, 2), (1638, 3), (1641, 14), (1675, 9),
    (1677, 14), (1686, 3), (1689, 13), (1699, 12), (1701, 1), (1713, 14),
    (1731, 8), (1733, 5), (1745, 15), (1761, 11), (1799, 15), (1803, 4),
    (1806, 3), (1811, 12), (1829, 13), (1859, 6), (1861, 12), (1889, 8),
    (1925, 8), (1929, 12), (1937, 11), (1953, 15), (2079, 3), (2103, 5),
    (2109, 1), (2135, 7), (2151, 0), (2155, 4), (2157, 5), (2169, 12),
    (2191, 6), (2199, 2), (2215, 13), (2219, 1), (2227, 3), (2229, 0),
    (2233, 4), (2247, 10), (2251, 13), (2259, 11), (2275, 12), (2277, 8),
    (2281, 14), (2289, 1), (2319, 0), (2331, 1), (2333, 2), (2349, 4),
    (2355, 2), (2357, 7), (2387, 9), (2393, 11), (2409, 3), (2439, 7),
    (2445, 5), (2451, 4), (2457, 0), (2467, 11), (2499, 14), (2587, 12),
    (2589, 0), (2603, 9), (2605, 8), (2611, 11), (2631, 2), (2635, 1),
    (2645, 12), (2661, 3), (2695, 1), (2699, 5), (2707, 7), (2823, 11),
    (2829, 1), (2835, 10), (2851, 15), (3095, 12), (3099, 2), (3111, 15),
    (3115, 0), (3147, 7), (3155, 13), (3171, 2), (3219, 1), (3339, 3),
    (3591, 3),
)


def rc(x):
    return x.translate(COMP)[::-1]


def distances(rows, fibers, removed):
    # The full rows form a disjoint union of translates of one binary code.
    # Count all ordered pairs, then exclude either endpoint in removed.
    mult = Counter((g ^ h, z ^ w) for g, z in rows.items() for h, w in rows.items())
    assert sum(mult.values()) == len(rows)**2
    hist = [0]*13
    for (u, key), count in mult.items():
        for v in fibers[key]:
            d = (u | v).bit_count()
            assert (u == v == 0) or D <= d <= N
            hist[d] += count*256
    assert hist[0] == len(rows)*256 and sum(hist) == hist[0]**2
    # For one removed word and one full row, the low differences
    # still run once through the fiber of their checksum difference.
    for g, n in Counter(g for g, t in removed).items():
        for h, w in rows.items():
            u = g ^ h
            for v in fibers[rows[g] ^ w]:
                hist[(u | v).bit_count()] -= 2*n
    for g, t in removed:
        for h, v in removed:
            hist[((g ^ h) | (t ^ v)).bit_count()] += 1
    assert hist[0] == 2*M and sum(hist) == (2*M)**2
    hist[0] = 0
    assert all(x >= 0 and x % 2 == 0 for x in hist)
    pairs = [x//2 for x in hist]
    assert not any(pairs[:D]) and pairs[D] and sum(pairs) == comb(2*M, 2)
    return pairs


def maximal(rows, check, rev, removed):
    # Test every potential extra word against the doubled code.
    small = [(0, v) for v in range(4096) if v.bit_count() <= 2]
    for u in range(4096):
        if u.bit_count() == 2:
            i = u & -u
            small.extend((u, v) for v in (0, i, u ^ i, u))
    assert len(small) == 343
    hits = {}
    for g in range(4096):
        if g.bit_count() == W:
            h = [0]*16
            for u, v in small:
                if g ^ u in rows:
                    h[rows[g ^ u] ^ check[v]] += 1
            assert min(h) >= 1
            hits[g] = h
    assert len(hits) == 924
    lost = Counter((g ^ u, t ^ v) for g, t in removed for u, v in small
                   if g ^ u in hits)
    for (g, t), count in lost.items():
        left = hits[g][check[t]] - count
        assert left >= 0
        if not left:
            assert ((g ^ rev[g]) | (t ^ rev[t] ^ F)).bit_count() < D


def lower_bound():
    assert (N, D, W, M) == (12, 3, 6, 65256) and M > 59136
    rev = [int(format(i, "012b")[::-1], 2) for i in range(4096)]
    assert len(B) == len(set(B)) == N and all(0 < b < 16 for b in B)
    check = [0]
    for b in B:
        check += [s ^ b for s in check]
    fibers = [[] for _ in range(16)]
    for t, s in enumerate(check):
        assert check[rev[t] ^ F] == s ^ (s >> 2)
        fibers[s].append(t)
    assert all(len(row) == 256 for row in fibers)
    rows = {}
    for g, z in ROWS:
        assert 0 <= g <= rev[g] and g.bit_count() == W and 0 <= z < 16
        assert g not in rows and rev[g] not in rows
        rows[g] = z
        rows[rev[g]] = z ^ (z >> 2)
        assert rows[g] == z
    assert len(ROWS) == 265 and len(rows) == 511

    layer = set()
    removed = set()
    for g, z in rows.items():
        for t in fibers[z]:
            x = ''.join(LETTERS[2*((g >> i) & 1) + ((t >> i) & 1)]
                        for i in range(N))
            assert len(x) == 12 and set(x) <= set("ACGT")
            assert x.count("G") + x.count("C") == 6
            assert sum((c in "GC") << i for i, c in enumerate(x)) == g
            assert sum((c in "TG") << i for i, c in enumerate(x)) == t
            assert (x == rc(x)) == (g == rev[g] and t == rev[t] ^ F)
            if x == rc(x):
                removed.add((g, t))
            else:
                layer.add(x)
    assert len(removed) == 304 and len(layer) == 2*M == len(rows)*256-304
    words = sorted(x for x in layer if x < rc(x))
    mates = [rc(x) for x in words]
    both = words + mates
    assert len(words) == M and len(both) == len(set(both)) == 2*M
    assert set(both) == layer
    own = [0]*13
    for x, y in zip(words, mates, strict=True):
        assert rc(y) == x
        d = sum(a != b for a, b in zip(x, y, strict=True))
        assert D <= d <= N and d % 2 == 0
        own[d] += 1
    assert sum(own) == M and own[4]
    pairs = distances(rows, fibers, removed)
    maximal(rows, check, rev, removed)
    return words, own, pairs


SCALE = 6812467200
PSD = {
    (0, 0, 2): 36106560,
    (0, 0, 3): 11318076,
    (0, 0, 4): 2941400,
    (0, 0, 5): 915453,
    (0, 0, 6): 433290,
    (1, 0, 1): 617760000,
    (1, 0, 2): 237980160,
    (1, 0, 3): 64936080,
    (1, 0, 4): 18817920,
    (1, 0, 5): 8121960,
    (1, 1, 0): 1929100800,
    (1, 1, 1): 961918848,
    (1, 1, 2): 277819080,
    (1, 1, 3): 72899200,
    (1, 1, 4): 23061720,
    (1, 1, 5): 11018084,
    (2, 0, 0): 2942058240,
    (2, 0, 1): 1754771040,
    (2, 0, 2): 568777440,
    (2, 0, 3): 171893700,
    (2, 0, 4): 73335240,
    (2, 1, 0): 10148160000,
    (2, 1, 1): 3947496960,
    (2, 1, 2): 1053851040,
    (2, 1, 3): 295250560,
    (2, 1, 4): 123822160,
    (2, 2, 0): 10054851840,
    (2, 2, 1): 3267356400,
    (2, 2, 2): 741206400,
    (2, 2, 3): 185908800,
    (2, 2, 4): 73910760,
    (3, 0, 0): 13232419200,
    (3, 0, 1): 5603558400,
    (3, 0, 2): 1754485920,
    (3, 0, 3): 721163520,
    (3, 1, 0): 27120614400,
    (3, 1, 1): 9574709760,
    (3, 1, 2): 2514283200,
    (3, 1, 3): 873956160,
    (3, 2, 0): 43632483840,
    (3, 2, 1): 13058496000,
    (3, 2, 2): 2539152000,
    (3, 2, 3): 486541440,
    (3, 3, 0): 39541582080,
    (3, 3, 1): 11143440000,
    (3, 3, 2): 1687482720,
    (4, 0, 0): 39731472000,
    (4, 0, 1): 14993748000,
    (4, 0, 2): 4741545600,
    (4, 1, 0): 64301529600,
    (4, 1, 1): 20682224640,
    (4, 1, 2): 4287507840,
    (4, 2, 0): 88083072000,
    (4, 2, 1): 22340102400,
    (4, 3, 0): 139293665280,
    (4, 3, 1): 35142750720,
    (4, 4, 0): 108533779200,
    (4, 4, 1): 27293112000,
    (5, 0, 0): 93325478400,
    (5, 1, 0): 138728620800,
    (5, 1, 1): 5007340800,
    (5, 2, 0): 175075084800,
    (5, 3, 0): 268181020800,
    (5, 3, 1): 50794128000,
    (5, 4, 0): 395939174400,
    (5, 4, 1): 135282470400,
    (5, 5, 0): 346304851200,
    (5, 5, 1): 193862592000,
    (6, 1, 0): 153679680000,
    (6, 2, 0): 301052505600,
    (6, 3, 0): 655274188800,
    (6, 4, 0): 1006142860800,
    (6, 5, 0): 1544620492800,
    (6, 6, 0): 1036559462400,
}
LINEAR = (168, 168, 162, 162, 72, -48)
QUAD = (0, 0, 24, 29, 24, -24, 0, 29, 24, 24, -24,
        15, 20, 15, -18, 15, 15, -18, 12, -12, 12)
TYPES = ((0, 1, 0), (0, 0, 1), (0, 2, 0), (0, 0, 2), (0, 1, 1), (1, 0, 0))
Q = dict(zip(combinations_with_replacement(range(6), 2), QUAD, strict=True))


def check_local():
    count = 0
    for g, a in ((0, 0), (1, 0), (0, 1)):
        for i, j, b, s in product(range(4), range(4), range(7), range(13)):
            if 2*i+b+g > 6 or 2*j+b+a > 6 or s > 12-2*(a+g):
                continue
            c = g, a, i, j, b, s
            f = 72 + sum(v*n for v, n in zip(LINEAR, c, strict=True))
            for (p, q), v in Q.items():
                f += v*c[p]*(c[q]-(p == q))*(1+(p != q))
            assert f >= 0
            count += 1
    assert count == 1320


def relation(g, t, h, v):
    return ((g ^ h).bit_count()//2, (g & h & (t ^ v)).bit_count(),
            ((t ^ v) & ~(g | h)).bit_count())


def centers():
    # Centers in the six near relations to x=(63,0).
    out = {}
    for g in range(4096):
        if g.bit_count() != 6 or (g ^ 63).bit_count() > 2:
            continue
        for t in range(4096):
            if 0 < ((63 ^ g) | t).bit_count() <= 2:
                out[g, t] = TYPES.index(relation(63, 0, g, t))
    assert len(out) == 222
    return out


@cache
def kraw(n, a, j):
    return sum((-1)**i * comb(j, i) * comb(n-j, a-i) for i in range(a+1))


@cache
def contrast(a, b, ell, r):
    return sum((-1)**i * comb(ell, i) * perm(6-r-a, ell-i)
               * perm(6-r-b, ell-i) * perm(r, i)**2 for i in range(ell+1))


def kernel(a, b, ell, r, j, t):
    u = 6-r
    if a > u or b > u:
        return 0
    return kraw(u, a, j)*kraw(u, b, t)*contrast(a, b, ell, r)


def upper_bound():
    m = 228746
    assert m % 2 == 0 and SCALE == 6812467200 and len(PSD) == 74
    for (a, b, ell), c in PSD.items():
        assert all(type(x) is int for x in (a, b, ell, c))
        assert 0 <= b <= a <= 6 and 0 <= ell <= 6-a and a+b+ell and c > 0
    check_local()
    near = centers()

    def gram(r, j, t):
        return sum(c*(kernel(a, b, l, r, j, t) + kernel(b, a, l, r, j, t))
                   for (a, b, l), c in PSD.items())

    diag = gram(0, 0, 0) + SCALE*(sum(LINEAR[i] for i in near.values())
                                 - 72 - 156*6288)
    scores = []
    for r in range(7):
        for j, t in product(range(7-r), repeat=2):
            if 2*r+j+t < D:
                continue
            h = (63 >> r) | (((1 << r)-1) << 6)
            v = ((1 << j)-1) | (((1 << t)-1) << (6+r))
            assert h.bit_count() == 6 and relation(63, 0, h, v) == (r, j, t)
            cost = 3144 if r == 1 and j+t == 1 else 0
            for (g, z), i in near.items():
                rel = relation(g, z, h, v)
                if rel in TYPES:
                    k = TYPES.index(rel)
                    cost += Q[min(i, k), max(i, k)]
            scores.append(gram(r, j, t) + SCALE*cost)
    const = SCALE*(72*comb(12, 6) + 44016*comb(12, 5))*4096
    assert len(scores) == 133 and max(scores) == 1535500800
    assert diag == -4611902509555200
    gap = -(const + m*diag + m*(m-1)*max(scores))
    assert gap == 6037679683123200 and gap > 0
    return m//2-1


if __name__ == "__main__":
    words, own, pairs = lower_bound()
    hi = upper_bound()
    assert hi == 114372
    data = " ".join(words)
    assert data.split(" ") == words
    result = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W,
                         "size": M, "upper_bound": hi, "self_distances": own,
                         "unordered_distances": pairs, "separator": " ", "words": data},
                        separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert result.isascii() and len(result)+len(claim)+2 < 950000
    print(result)
    print(claim)
