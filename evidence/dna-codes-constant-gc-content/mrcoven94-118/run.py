"""Ordinary constant-GC code and integer dual at (12, 4, 6)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from math import comb, perm

N, D, W = 12, 4, 6
M, UPPER = 31744, 66083
A = (12, 15, 20, 6, 9, 4, 18, 2, 0, 26, 21, 3)
B = (33, 37, 59, 60, 51, 61, 50, 52, 42, 55, 49, 39)
# Each entry specifies (GC mask, key). Bit zero is on the left.
ROWS = (
    (119, 6), (123, 22), (126, 15), (159, 22), (183, 6), (190, 15),
    (207, 0), (219, 0), (221, 0), (235, 0), (237, 22), (238, 25),
    (249, 0), (252, 25), (311, 0), (317, 0), (318, 9), (343, 0),
    (347, 6), (349, 0), (350, 9), (363, 22), (365, 6), (366, 15),
    (373, 0), (399, 22), (411, 6), (429, 6), (430, 15), (435, 0),
    (437, 0), (441, 0), (442, 9), (455, 0), (459, 0), (470, 15),
    (474, 9), (476, 15), (483, 0), (485, 22), (486, 25), (498, 15),
    (500, 25), (504, 15), (559, 15), (567, 6), (574, 0), (599, 6),
    (603, 0), (606, 0), (619, 22), (622, 0), (629, 0), (633, 22),
    (636, 0), (655, 22), (667, 0), (669, 22), (686, 0), (691, 6),
    (693, 0), (698, 0), (700, 0), (711, 0), (715, 0), (717, 0),
    (723, 6), (726, 6), (739, 0), (741, 16), (742, 22), (745, 0),
    (754, 6), (756, 22), (791, 0), (797, 0), (798, 6), (813, 6),
    (814, 0), (819, 0), (821, 0), (825, 0), (826, 6), (843, 0),
    (845, 6), (846, 0), (867, 22), (869, 0), (870, 0), (881, 22),
    (882, 22), (888, 22), (903, 22), (907, 0), (917, 22), (918, 22),
    (924, 22), (933, 0), (934, 0), (937, 6), (938, 0), (969, 6),
    (972, 6), (977, 15), (978, 0), (980, 0), (984, 0), (1000, 6),
    (1008, 0), (1071, 41), (1071, 54), (1079, 6), (1085, 6), (1103, 22),
    (1111, 6), (1115, 0), (1131, 22), (1141, 0), (1142, 6), (1145, 22),
    (1146, 22), (1167, 22), (1179, 0), (1181, 22), (1182, 22), (1195, 22),
    (1203, 6), (1205, 0), (1206, 6), (1223, 0), (1229, 0), (1230, 0),
    (1235, 0), (1241, 0), (1242, 0), (1244, 0), (1251, 0), (1253, 16),
    (1254, 22), (1257, 0), (1258, 0), (1260, 22), (1272, 0), (1303, 0),
    (1307, 16), (1309, 0), (1319, 6), (1325, 6), (1331, 0), (1334, 0),
    (1337, 0), (1340, 0), (1355, 0), (1357, 6), (1365, 0), (1366, 0),
    (1370, 6), (1372, 0), (1379, 22), (1381, 0), (1386, 22), (1388, 6),
    (1393, 0), (1396, 0), (1415, 22), (1419, 0), (1422, 22), (1429, 0),
    (1434, 6), (1445, 0), (1449, 6), (1452, 6), (1457, 0), (1458, 0),
    (1460, 0), (1464, 0), (1475, 0), (1478, 0), (1481, 0), (1482, 0),
    (1489, 38), (1489, 57), (1506, 0), (1559, 6), (1563, 22), (1566, 15),
    (1582, 15), (1587, 6), (1589, 0), (1594, 15), (1596, 15), (1611, 0),
    (1614, 15), (1621, 0), (1625, 0), (1628, 15), (1635, 22), (1638, 15),
    (1641, 22), (1644, 15), (1650, 31), (1671, 22), (1675, 0), (1677, 22),
    (1686, 31), (1689, 0), (1702, 15), (1706, 15), (1708, 15), (1713, 0),
    (1720, 15), (1731, 0), (1733, 6), (1737, 0), (1738, 0), (1748, 15),
    (1752, 15), (1761, 6), (1776, 15), (1805, 6), (1806, 15), (1811, 22),
    (1813, 0), (1818, 31), (1829, 0), (1830, 15), (1833, 6), (1834, 15),
    (1841, 0), (1844, 0), (1859, 0), (1861, 0), (1862, 15), (1874, 15),
    (1876, 15), (1880, 15), (1896, 31), (1923, 0), (1932, 31), (1938, 15),
    (1944, 15), (1953, 0), (1954, 15), (1968, 15), (1986, 15), (1988, 15),
    (2000, 15), (2016, 15), (2079, 15), (2095, 15), (2107, 15), (2109, 15),
    (2110, 0), (2127, 15), (2141, 15), (2142, 0), (2151, 15), (2157, 15),
    (2158, 0), (2163, 31), (2172, 0), (2199, 31), (2215, 15), (2219, 15),
    (2221, 15), (2222, 0), (2233, 15), (2234, 0), (2236, 0), (2251, 0),
    (2261, 15), (2262, 6), (2265, 15), (2289, 15), (2290, 6), (2292, 22),
    (2319, 15), (2331, 31), (2334, 6), (2343, 15), (2347, 15), (2350, 0),
    (2357, 0), (2362, 6), (2375, 15), (2382, 0), (2387, 15), (2389, 15),
    (2393, 15), (2406, 0), (2409, 31), (2418, 22), (2424, 22), (2445, 31),
    (2451, 15), (2454, 22), (2457, 15), (2460, 22), (2467, 15), (2470, 0),
    (2474, 0), (2481, 15), (2499, 15), (2501, 15), (2508, 6), (2513, 15),
    (2514, 0), (2516, 0), (2520, 0), (2529, 15), (2532, 22), (2536, 6),
    (2544, 0), (2575, 0), (2589, 0), (2590, 0), (2599, 0), (2603, 0),
    (2605, 0), (2614, 0), (2617, 0), (2618, 0), (2620, 0), (2631, 0),
    (2637, 0), (2638, 0), (2643, 6), (2646, 6), (2661, 6), (2662, 0),
    (2666, 0), (2668, 0), (2673, 22), (2680, 22), (2702, 0), (2707, 6),
    (2709, 22), (2716, 22), (2723, 0), (2725, 6), (2726, 0), (2729, 0),
    (2730, 0), (2732, 0), (2738, 6), (2762, 47), (2762, 48), (2769, 0),
    (2770, 6), (2772, 0), (2776, 6), (2788, 16), (2800, 0), (2823, 0),
    (2827, 22), (2830, 0), (2841, 22), (2842, 16), (2851, 0), (2854, 0),
    (2858, 0), (2860, 0), (2868, 38), (2868, 57), (2889, 6), (2892, 6),
    (2897, 0), (2898, 0), (2900, 22), (2904, 0), (2913, 22), (2914, 22),
    (2928, 22), (2949, 22), (2950, 22), (2953, 6), (2961, 0), (2962, 0),
    (2964, 22), (2968, 0), (2984, 6), (2992, 22), (3009, 0), (3010, 6),
    (3012, 0), (3016, 6), (3040, 0), (3095, 6), (3118, 15), (3123, 6),
    (3125, 0), (3126, 6), (3147, 0), (3157, 0), (3158, 6), (3161, 0),
    (3162, 0), (3171, 22), (3173, 6), (3177, 22), (3178, 22), (3188, 0),
    (3192, 22), (3207, 22), (3211, 0), (3213, 22), (3214, 22), (3225, 0),
    (3226, 0), (3228, 22), (3237, 6), (3249, 0), (3250, 6), (3252, 0),
    (3267, 0), (3270, 0), (3273, 0), (3274, 0), (3276, 0), (3282, 6),
    (3298, 0), (3300, 16), (3304, 0), (3339, 22), (3341, 6), (3349, 0),
    (3350, 0), (3353, 22), (3356, 0), (3365, 0), (3369, 6), (3372, 6),
    (3377, 0), (3378, 0), (3380, 0), (3384, 0), (3395, 0), (3397, 0),
    (3402, 0), (3404, 6), (3426, 22), (3428, 0), (3440, 22), (3459, 0),
    (3462, 22), (3466, 0), (3476, 22), (3489, 0), (3492, 0), (3496, 6),
    (3528, 6), (3536, 15), (3591, 15), (3595, 25), (3597, 15), (3598, 0),
    (3609, 25), (3610, 22), (3612, 0), (3619, 15), (3621, 9), (3622, 0),
    (3625, 15), (3626, 0), (3628, 0), (3640, 0), (3654, 0), (3660, 0),
    (3665, 15), (3666, 6), (3681, 31), (3696, 22), (3717, 31), (3729, 15),
    (3730, 6), (3732, 22), (3746, 0), (3752, 0), (3777, 9), (3780, 6),
    (3792, 0), (3808, 6), (3843, 25), (3846, 0), (3857, 25), (3858, 22),
    (3874, 0), (3905, 15), (3912, 6), (3920, 0), (3936, 22), (3969, 15),
    (3972, 22), (3976, 6), (3984, 0), (4032, 0),
)


def checksums(labels):
    values = [0]
    for a in labels:
        values += [s ^ a for s in values]
    return values


def witness(high, low):
    assert (N, D, W) == (12, 4, 6)
    assert len(set(ROWS)) == len(ROWS) == M//64
    assert len(high) == len(low) == 4096
    fibers = defaultdict(list)
    for t, x in enumerate(low):
        fibers[x].append(t)
    assert set(fibers) == set(range(64))
    assert all(len(v) == 64 for v in fibers.values())
    words = []
    for g, z in ROWS:
        assert 0 <= g < 4096 and g.bit_count() == W and 0 <= z < 64
        for t in fibers[high[g] ^ z]:
            word = ''.join('ATCG'[2*((g >> i) & 1) + ((t >> i) & 1)]
                           for i in range(N))
            assert len(word) == 12 and set(word) <= set('ACGT')
            assert word.count('G') + word.count('C') == 6
            assert g == sum(1 << i for i, c in enumerate(word) if c in 'CG')
            assert t == sum(1 << i for i, c in enumerate(word) if c in 'TG')
            words.append(word)
    assert len(set(words)) == len(words) == M
    return sorted(words)


def distances(words):
    # In each bit plane, bit j belongs to comparison partner j.
    full = (1 << M) - 1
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
    assert hist[4] > 0 and sum(hist) == comb(M, 2)
    return hist


def outside(high, low):
    # Each short XOR (u,v) leads to a unique neighbor for a given word.
    short = defaultdict(list)
    for u in range(4096):
        if u.bit_count() in (0, 2):
            for v in range(4096):
                if (u | v).bit_count() < D:
                    short[u].append((high[u] ^ low[v], v))
    chosen = set(ROWS)
    counts, small = Counter(), {}
    for g in range(4096):
        if g.bit_count() != W:
            continue
        groups = [[] for _ in range(64)]
        for h, x in ROWS:
            for dz, v in short[g ^ h]:
                groups[x ^ dz].append((h, v))
        for z, hits in enumerate(groups):
            if (g, z) in chosen:
                assert hits == [(g, 0)]
            else:
                counts[len(hits)] += 64
                if len(hits) <= 9:
                    small[g, z] = hits
    assert sum(counts.values()) == 924*4096 - M and min(counts) >= 2
    return dict(sorted(counts.items())), exchanges(small, low, high, 9)


def exchanges(small, low, high, limit):
    # For each root row use one low mask. XOR by ker(B) acts transitively.
    representative = {z: t for t, z in enumerate(low)}
    inverse = defaultdict(list)
    for (g, z), hits in small.items():
        required = frozenset(h for h, v in hits)
        for h, v in hits:
            inverse[h, high[h] ^ low[v] ^ z ^ high[g]].append(((g, z), v, required))

    def improves(options, k):
        if len(options) <= k:
            return False
        g, t = options[-1]
        rest = options[:-1]
        keep = [(h, u) for h, u in rest if ((g ^ h) | (t ^ u)).bit_count() >= D]
        return k == 0 or improves(keep, k-1) or improves(rest, k)

    totals = Counter()
    largest = 0
    for root, offsets in sorted(small.items()):
        t = representative[high[root[0]] ^ root[1]]
        start = frozenset((h, t ^ v) for h, v in offsets)
        pending, seen = [start], {start}
        while pending:
            removed = pending.pop()
            size = len(removed)
            totals[size] += 1
            free = set()
            present = {h for h, u in removed}
            room = limit - size
            for h, u in removed:
                for row, v, required in inverse[h, high[h] ^ low[u]]:
                    if row < root:
                        continue
                    # Each absent GC mask needs at least one more deletion.
                    if not room:
                        if not required <= present:
                            continue
                    elif len(required - present) > room:
                        continue
                    t = u ^ v
                    more = removed.union((j, t ^ w) for j, w in small[row])
                    if len(more) == size:
                        free.add((row[0], t))
                    elif len(more) <= limit and more not in seen:
                        seen.add(more)
                        pending.append(more)
            largest = max(largest, len(free))
            assert not improves(sorted(free), size)
    return dict(limit=limit, rows=len(small), unions=dict(sorted(totals.items())),
                largest=largest)


PSD = {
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
}

OCC = {
    (4, 1, 0, 5): 6200947880396027,
    (4, 2, 1, 0): 3380335857329660,
    (5, 0, 0, 6): 10270863271244136,
}


def kraw(u, a, j):
    return sum((-1)**i * comb(j, i) * comb(u-j, a-i) for i in range(a+1))


def score(r, j, t):
    u, v = W-r, N-W-r
    value = 0
    for (a, b, ell), weight in PSD.items():
        if a > u or b > v:
            continue
        contrast = sum((-1)**i * comb(ell, i) * perm(u-a, ell-i)
                       * perm(v-b, ell-i) * perm(r, i)**2 for i in range(ell+1))
        value += weight * kraw(u, a, j) * kraw(v, b, t) * contrast
    for (a, b, x, y), weight in OCC.items():
        if a <= u and b <= v:
            value += (weight * comb(u-j, a) * comb(v-t, b)
                      * comb(u-a, x) * comb(v-b, y))
    return value


def upper_bound():
    m = UPPER + 1
    for (a, b, ell), weight in PSD.items():
        assert type(weight) is int and weight > 0
        assert a >= 0 and b >= 0 and 0 <= ell <= min(W-a, N-W-b)
    floor = 0
    for (a, b, x, y), weight in OCC.items():
        assert type(weight) is int and weight > 0
        assert min(a, b, x, y) >= 0 and a+x <= W and b+y <= N-W
        cells = (comb(N, a) * comb(N-a, b) * comb(N-a-b, x)
                 * comb(N-a-b-x, y) * 2**(a+b))
        hits = m * comb(W, a) * comb(N-W, b) * comb(W-a, x) * comb(N-W-b, y)
        q, s = divmod(hits, cells)
        floor += weight * ((cells-s)*q*q + s*(q+1)**2)
    # Add the same kernels with the two classes exchanged.
    diag = 2*score(0, 0, 0)
    floor *= 2
    values = [score(r, j, t) + score(r, t, j) for r in range(W+1) for j in range(W-r+1)
              for t in range(N-W-r+1) if 2*r+j+t >= D]
    off = max(values)
    cap = m*diag + m*(m-1)*off
    assert len(values) == 127 and floor > cap
    return dict(excluded=m, types=len(values), diagonal=diag, max_off=off,
                floor=floor, ceiling=cap, gap=floor-cap)


def main():
    high, low = checksums(A), checksums(B)
    words = witness(high, low)
    counts, checks = outside(high, low)
    result = dict(problem="dna-codes-constant-gc-content", table="GC",
                  variant="ordinary-gc", n=N, d=D, w=W, size=M, words=words,
                  unordered_distances=distances(words), outside_counts=counts,
                  exchanges=checks,
                  dual=upper_bound())
    record = json.dumps(result, separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(UPPER)]})
    assert record.isascii() and len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
