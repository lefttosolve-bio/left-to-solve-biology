"""Integer certificate for the GC,RC table at (12,4,6)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from functools import cache
from math import comb, perm

N, D, W, M = 12, 4, 6, 15744
COMP = str.maketrans('ATCG', 'TAGC')
S = (11, 4, 7, 8, 1, 6, 5, 2, 3, 10, 9, 0)
A = (12, 15, 20, 6, 9, 4, 18, 2, 0, 26, 21, 3)
B = (33, 37, 59, 60, 51, 61, 50, 52, 42, 55, 49, 39)
# Each entry specifies (GC mask, key). Indices precede the display permutation.
ROWS = (
    (63, 0), (119, 6), (123, 22), (126, 15), (159, 22), (183, 6),
    (190, 15), (207, 0), (219, 0), (221, 0), (231, 22), (235, 0),
    (237, 22), (238, 25), (249, 0), (252, 25), (303, 0), (318, 15),
    (343, 0), (347, 0), (349, 0), (350, 15), (363, 22), (365, 6),
    (366, 15), (399, 22), (411, 0), (429, 6), (430, 15), (435, 0),
    (441, 0), (442, 15), (455, 0), (459, 0), (469, 0), (470, 15),
    (474, 15), (476, 15), (483, 0), (486, 25), (497, 0), (498, 15),
    (500, 25), (504, 15), (559, 15), (573, 0), (591, 0), (603, 0),
    (605, 0), (606, 0), (622, 0), (627, 16), (629, 0), (636, 0),
    (663, 16), (667, 0), (683, 0), (686, 0), (693, 0), (697, 0),
    (698, 0), (700, 0), (711, 0), (715, 0), (717, 0), (726, 6),
    (729, 0), (739, 0), (741, 16), (745, 0), (754, 6), (756, 22),
    (791, 0), (795, 22), (797, 0), (798, 0), (807, 0), (819, 0),
    (821, 0), (822, 0), (825, 0), (826, 0), (828, 0), (839, 0),
    (843, 0), (846, 0), (853, 0), (869, 0), (870, 0), (873, 16),
    (882, 22), (884, 0), (888, 22), (907, 0), (909, 16), (918, 22),
    (924, 22), (931, 0), (933, 0), (934, 0), (938, 0), (945, 0),
    (948, 0), (963, 0), (972, 6), (977, 15), (978, 0), (984, 0),
    (996, 22), (1000, 6), (1055, 0), (1079, 6), (1083, 0), (1085, 6),
    (1086, 0), (1103, 22), (1117, 0), (1127, 0), (1131, 22), (1133, 0),
    (1139, 16), (1142, 6), (1146, 22), (1167, 22), (1175, 16), (1182, 22),
    (1191, 0), (1195, 22), (1197, 0), (1206, 6), (1209, 0), (1230, 0),
    (1235, 0), (1237, 0), (1241, 0), (1242, 0), (1244, 0), (1253, 16),
    (1254, 22), (1258, 0), (1260, 22), (1265, 0), (1272, 0), (1295, 0),
    (1307, 22), (1319, 6), (1323, 0), (1325, 6), (1326, 0), (1333, 38),
    (1333, 57), (1351, 0), (1363, 0), (1365, 0), (1366, 0), (1369, 0),
    (1370, 0), (1372, 0), (1385, 16), (1386, 22), (1388, 6), (1393, 0),
    (1421, 16), (1422, 22), (1427, 0), (1429, 0), (1433, 0), (1434, 0),
    (1443, 0), (1452, 6), (1457, 0), (1458, 0), (1464, 0), (1475, 0),
    (1477, 0), (1478, 0), (1481, 0), (1482, 0), (1492, 0), (1505, 0),
    (1506, 0), (1520, 0), (1559, 6), (1566, 15), (1575, 0), (1581, 0),
    (1582, 15), (1587, 6), (1590, 9), (1594, 15), (1611, 0), (1621, 0),
    (1622, 9), (1625, 0), (1635, 22), (1638, 15), (1641, 22), (1642, 25),
    (1644, 15), (1656, 25), (1671, 22), (1675, 0), (1677, 22), (1678, 25),
    (1689, 0), (1692, 25), (1701, 6), (1702, 15), (1708, 15), (1713, 0),
    (1714, 9), (1731, 0), (1733, 6), (1737, 0), (1738, 0), (1746, 9),
    (1748, 15), (1776, 15), (1805, 6), (1806, 15), (1811, 22), (1817, 22),
    (1833, 6), (1834, 15), (1836, 9), (1844, 0), (1859, 0), (1861, 0),
    (1868, 9), (1873, 0), (1874, 15), (1880, 15), (1890, 25), (1904, 25),
    (1923, 0), (1926, 25), (1937, 0), (1938, 15), (1940, 25), (1944, 15),
    (1953, 0), (1960, 9), (1988, 15), (1992, 9), (2000, 15), (2016, 15),
    (2079, 15), (2095, 15), (2103, 9), (2107, 15), (2135, 9), (2142, 0),
    (2151, 15), (2155, 25), (2157, 15), (2158, 0), (2169, 25), (2172, 0),
    (2191, 25), (2205, 25), (2215, 15), (2221, 15), (2222, 0), (2227, 9),
    (2234, 0), (2236, 0), (2251, 0), (2259, 9), (2261, 15), (2262, 6),
    (2289, 15), (2290, 6), (2292, 22), (2319, 15), (2334, 0), (2347, 15),
    (2349, 9), (2357, 0), (2358, 0), (2362, 0), (2364, 0), (2381, 9),
    (2382, 0), (2387, 15), (2393, 15), (2403, 25), (2406, 0), (2417, 25),
    (2418, 22), (2420, 0), (2424, 22), (2439, 25), (2451, 15), (2453, 25),
    (2454, 22), (2457, 15), (2460, 22), (2470, 0), (2473, 9), (2474, 0),
    (2484, 0), (2501, 15), (2505, 9), (2508, 6), (2513, 15), (2514, 0),
    (2520, 0), (2529, 15), (2532, 22), (2536, 6), (2575, 0), (2587, 22),
    (2589, 0), (2590, 0), (2603, 0), (2613, 0), (2614, 0), (2617, 0),
    (2618, 0), (2620, 0), (2631, 0), (2637, 0), (2638, 0), (2643, 6),
    (2652, 0), (2661, 6), (2662, 0), (2666, 0), (2668, 0), (2673, 22),
    (2674, 16), (2702, 0), (2707, 6), (2709, 22), (2710, 16), (2723, 0),
    (2726, 0), (2729, 0), (2730, 0), (2732, 0), (2744, 0), (2762, 38),
    (2762, 57), (2769, 0), (2770, 6), (2772, 0), (2776, 6), (2785, 6),
    (2788, 16), (2800, 0), (2823, 0), (2827, 22), (2830, 0), (2837, 0),
    (2842, 22), (2851, 0), (2853, 0), (2854, 0), (2858, 0), (2860, 0),
    (2865, 0), (2886, 0), (2889, 6), (2898, 0), (2900, 22), (2904, 0),
    (2913, 22), (2920, 16), (2928, 22), (2949, 22), (2953, 6), (2956, 16),
    (2962, 0), (2964, 22), (2968, 0), (2978, 0), (2992, 22), (3009, 0),
    (3010, 6), (3012, 0), (3016, 6), (3040, 0), (3095, 6), (3111, 0),
    (3117, 0), (3118, 15), (3123, 6), (3132, 0), (3147, 0), (3150, 0),
    (3157, 0), (3161, 0), (3162, 0), (3164, 0), (3171, 22), (3173, 6),
    (3177, 22), (3186, 16), (3188, 0), (3207, 22), (3211, 0), (3213, 22),
    (3222, 16), (3225, 0), (3226, 0), (3242, 0), (3249, 0), (3252, 0),
    (3256, 0), (3267, 0), (3270, 0), (3273, 0), (3274, 0), (3276, 0),
    (3288, 0), (3297, 6), (3298, 0), (3300, 16), (3304, 0), (3341, 6),
    (3347, 22), (3350, 0), (3353, 22), (3354, 22), (3356, 0), (3366, 0),
    (3369, 6), (3378, 0), (3380, 0), (3384, 0), (3395, 0), (3397, 0),
    (3398, 0), (3402, 0), (3409, 0), (3412, 0), (3428, 0), (3432, 16),
    (3459, 0), (3466, 0), (3468, 16), (3473, 0), (3489, 0), (3490, 0),
    (3492, 0), (3504, 0), (3522, 0), (3536, 15), (3595, 22), (3597, 0),
    (3598, 0), (3609, 22), (3610, 22), (3612, 0), (3619, 0), (3621, 6),
    (3626, 0), (3633, 0), (3636, 0), (3640, 0), (3651, 0), (3653, 6),
    (3654, 0), (3660, 0), (3665, 0), (3666, 6), (3696, 22), (3721, 0),
    (3730, 6), (3732, 22), (3745, 6), (3746, 0), (3748, 6), (3752, 0),
    (3777, 6), (3780, 6), (3792, 0), (3843, 22), (3845, 0), (3846, 0),
    (3850, 22), (3857, 22), (3860, 0), (3874, 0), (3876, 0), (3888, 0),
    (3912, 6), (3936, 22), (3969, 0), (3972, 22), (3976, 6), (4032, 0),
)


def checksums(labels):
    values = [0]
    for a in labels:
        values += [s ^ a for s in values]
    return values


def rc(word):
    return word[::-1].translate(COMP)


def lower(high, low, swap):
    assert sorted(S) == list(range(N))
    assert all(S[S[i]] == i != S[i] for i in range(N))
    left = [i for i in range(N) if i < S[i]]
    fibers = defaultdict(list)
    for t, k in enumerate(low):
        fibers[k].append(t)
    assert len(fibers) == 64 and all(len(f) == 64 for f in fibers.values())
    assert len(set(ROWS)) == len(ROWS) == 492
    raw = {}
    for g, z in ROWS:
        assert 0 <= g < 4096 and g.bit_count() == W and 0 <= z < 64
        for t in fibers[high[g] ^ z]:
            line = ''.join('ATCG'[2*(g >> i & 1)+(t >> i & 1)] for i in range(N))
            word = ''.join(line[i] for i in left) + rc(''.join(line[S[i]] for i in left))
            raw[g, t] = word
    assert len(raw) == len(set(raw.values())) == 492*64
    assert all(raw[swap[g], swap[t]] == rc(x) for (g, t), x in raw.items())
    assert all(x != rc(x) for x in raw.values())
    words = sorted(x for x in raw.values() if x < rc(x))
    mates = [rc(x) for x in words]
    doubled = words + mates
    assert len(words) == M and len(set(doubled)) == 2*M
    for x in doubled:
        assert len(x) == N and set(x) <= set('ACGT')
        assert x.count('G') + x.count('C') == W
    own = [0]*(N+1)
    for x, y in zip(words, mates):
        d = sum(a != b for a, b in zip(x, y))
        assert d >= D and rc(y) == x
        own[d] += 1
    return words, own, distances(doubled)


def distances(words):
    # In each bit plane, bit j belongs to comparison partner j.
    size = len(words)
    full = (1 << size) - 1
    mismatch = []
    for column in zip(*words):
        bits = dict.fromkeys('ACGT', 0)
        for j, c in enumerate(column):
            bits[c] |= 1 << j
        mismatch.append({c: full ^ mask for c, mask in bits.items()})

    hist = [0]*13
    later = full
    for i, word in enumerate(words):
        later ^= 1 << i
        ones = twos = fours = eights = 0
        for masks, c in zip(mismatch, word):
            v = masks[c]
            ones, v = ones ^ v, ones & v
            twos, v = twos ^ v, twos & v
            fours, v = fours ^ v, fours & v
            eights ^= v
        # Counts fit in four bits. Only the diagonal may be below four.
        assert (fours | eights) == full ^ (1 << i)
        bins = [later]
        for plane in (ones, twos, fours, eights):
            right = [m & plane for m in bins]
            bins = [m ^ r for m, r in zip(bins, right)] + right
        assert not any(bins[:4] + bins[13:])
        for d in range(4, 13):
            hist[d] += bins[d].bit_count()
    assert hist[4] > 0 and sum(hist) == comb(size, 2)
    return hist


def exchange(high, low, swap):
    # A short difference (u,v) from a selected row changes its key
    # by high[u] XOR low[v]. Keep v to identify the actual neighbor.
    short = defaultdict(list)
    for u in range(4096):
        if u.bit_count() in (0, 2):
            for v in range(4096):
                if (u | v).bit_count() < D:
                    short[u].append((high[u] ^ low[v], v))
    fibers = defaultdict(list)
    for t, z in enumerate(low):
        fibers[z].append(t)
    chosen = set(ROWS)
    degree = Counter()
    multiplicity = Counter()
    for g, h in enumerate(swap):
        if g.bit_count() != W or g > h:
            continue
        buckets = [[] for _ in range(64)]
        for p, k in ROWS:
            for delta, v in short[g ^ p]:
                buckets[k ^ delta].append((p, v))
        for z, hits in enumerate(buckets):
            if (g, z) in chosen:
                continue
            # At most two hits per neighbor.
            if len(hits) > 14:
                continue
            for t in fibers[high[g] ^ z]:
                if g == h and t >= swap[t]:
                    continue
                if ((g ^ h) | (t ^ swap[t])).bit_count() < D:
                    continue
                neighbors = set()
                for p, v in hits:
                    q = t ^ v
                    x = (p << 12) | q
                    y = (swap[p] << 12) | swap[q]
                    assert x != y
                    neighbors.add(min(x, y))
                    if len(neighbors) > 7:
                        break
                else:
                    degree[len(neighbors)] += 1
                    multiplicity[frozenset(neighbors)] += 1
    assert degree == {2: 1168, 3: 2176, 4: 704, 5: 3264, 6: 5440, 7: 4672}

    # Enumerate connected unions. Count every outside pair freed,
    # even if not all of them can coexist.
    inverse = defaultdict(list)
    for group in multiplicity:
        for x in group:
            inverse[x].append(group)
    pending = list(multiplicity)
    seen = set(pending)
    totals = Counter()
    while pending:
        union = pending.pop()
        totals[len(union)] += 1
        adjacent = {group for x in union for group in inverse[x]}
        freed = 0
        for group in adjacent:
            if group <= union:
                freed += multiplicity[group]
            elif len(union) < 7:
                expanded = group | union
                if len(expanded) <= 7 and expanded not in seen:
                    pending.append(expanded)
                    seen.add(expanded)
        assert freed <= len(union)
    assert totals == {2: 840, 3: 2176, 4: 1328, 5: 3392, 6: 7488, 7: 13888}
    return dict(limit=7, outside_by_degree=dict(sorted(degree.items())),
                connected_unions=dict(sorted(totals.items())))


COEFF = {
    (1, 0, 0): 142131418642388,
    (1, 0, 1): 35982215464019,
    (1, 0, 2): 5865001067064,
    (1, 0, 3): 889523269871,
    (1, 0, 4): 163032254533,
    (1, 0, 5): 50969246709,
    (1, 1, 0): 150085380626026,
    (1, 1, 1): 38642339839977,
    (1, 1, 2): 6400047036168,
    (1, 1, 3): 989501376182,
    (1, 1, 4): 189986543512,
    (1, 1, 5): 63725484125,
    (2, 0, 0): 282863410559461,
    (2, 0, 1): 72825383082435,
    (2, 0, 2): 11984691283846,
    (2, 0, 3): 1824835337093,
    (2, 0, 4): 360507513978,
    (2, 1, 0): 466153290396007,
    (2, 1, 1): 123932804716691,
    (2, 1, 2): 21177989448695,
    (2, 1, 3): 3380121343979,
    (2, 1, 4): 718907983664,
    (2, 2, 0): 260340202645129,
    (2, 2, 1): 68339303194348,
    (2, 2, 2): 10847508443547,
    (2, 2, 3): 1265542651747,
    (3, 0, 0): 545766547986296,
    (3, 0, 1): 152663603214393,
    (3, 0, 2): 27925397996903,
    (3, 0, 3): 4919679081813,
    (3, 1, 0): 587469607671875,
    (3, 1, 1): 156724706637237,
    (3, 1, 2): 24519240689289,
    (3, 1, 3): 1656664243087,
    (3, 2, 0): 543154916117914,
    (3, 2, 1): 144841310964778,
    (3, 2, 2): 21122691182364,
    (3, 3, 0): 157012121400544,
    (3, 3, 1): 43614478166818,
    (3, 3, 2): 6542171725022,
    (4, 0, 0): 864544250580012,
    (4, 0, 1): 235799074932873,
    (4, 0, 2): 19663012287871,
    (4, 1, 0): 714895678708923,
    (4, 1, 1): 178723919677239,
    (4, 2, 0): 347193435767054,
    (4, 2, 1): 88189217004103,
    (4, 2, 2): 1390858062335,
    (4, 3, 1): 66082156495064,
    (4, 3, 2): 66082156495067,
    (4, 4, 1): 250799741699128,
    (4, 4, 2): 250799741699134,
    (5, 0, 0): 1283655504142946,
    (5, 1, 0): 523373738001817,
    (5, 2, 1): 287587931825610,
    (5, 3, 1): 1137211160307147,
    (5, 4, 1): 1858831367794167,
    (5, 5, 0): 467599981116071,
    (5, 5, 1): 1866498010424105,
    (6, 2, 0): 2213399533544144,
    (6, 3, 0): 2070114952951365,
    (6, 4, 0): 6067060278261279,
    (4, 1, 0, 5): 6200947880396027,
    (4, 2, 1, 0): 3380335857329660,
    (5, 0, 0, 6): 10270863271244136,
}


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
    m = 66084
    assert len(COEFF) == 65 and sum(len(z) == 4 for z in COEFF) == 3
    for z, weight in COEFF.items():
        assert all(type(x) is int and x >= 0 for x in (*z, weight))
        assert weight > 0 and sum(z) > 0 and len(z) in (3, 4)
        a, b, *rest = z
        assert a <= W and b <= N-W
        if len(rest) == 1:
            assert rest[0] <= min(W-a, N-W-b)
        else:
            assert a+rest[0] <= W and b+rest[1] <= N-W
        assert kernel(z, 0, 0, 0) > 0

    def score(r, j, t):
        return sum(w*(kernel(z, r, j, t) + kernel(z, r, t, j))
                   for z, w in COEFF.items())

    diag = score(0, 0, 0)
    allowed = [score(r, j, t) for r in range(W+1)
               for j in range(W-r+1) for t in range(N-W-r+1)
               if 2*r+j+t >= D]
    off = max(allowed)
    floor = sum(2*w*collisions(z, m) for z, w in COEFF.items() if len(z) == 4)
    gap = floor - m*diag - m*(m-1)*off
    assert len(allowed) == 127 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    high, low = checksums(A), checksums(B)
    swap = checksums([1 << i for i in S])
    words, own, hist = lower(high, low, swap)
    local = exchange(high, low, swap)
    cert = upper_bound()
    hi = (cert['excluded'] - 1) // 2
    assert M > 14784 and M <= hi == 33041
    result = dict(table='GC,RC', n=N, d=D, w=W, size=M, words=words,
                  self_distances=own, unordered_distances=hist,
                  exchanges=local, upper_bound=hi, upper_certificate=cert)
    first = json.dumps(result, separators=(',', ':'))
    last = json.dumps({'interval': [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == '__main__':
    main()
