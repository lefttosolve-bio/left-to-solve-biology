"""Ordinary A4^GC(11,4,5). Independent integer checks of both endpoints."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from math import comb, perm

N, D, W = 11, 4, 5
M, UPPER = 7936, 17521
A = (15, 20, 6, 9, 4, 18, 2, 0, 26, 21, 3)
B = (37, 59, 60, 51, 61, 50, 52, 42, 55, 49, 39)
ROWS = (
    (31, 0), (55, 0), (59, 6), (61, 22), (79, 22), (87, 0),
    (91, 6), (110, 0), (118, 22), (124, 0), (151, 0), (157, 6),
    (171, 0), (173, 6), (174, 0), (181, 22), (182, 6), (199, 22),
    (214, 6), (217, 0), (220, 0), (227, 0), (233, 0), (234, 0),
    (236, 0), (241, 0), (242, 22), (248, 0), (279, 15), (283, 6),
    (299, 6), (301, 0), (309, 22), (314, 0), (316, 22), (327, 22),
    (333, 0), (334, 22), (345, 6), (346, 0), (355, 0), (357, 0),
    (358, 0), (361, 6), (369, 0), (372, 0), (395, 0), (397, 16),
    (398, 0), (406, 6), (409, 0), (410, 0), (412, 0), (421, 0),
    (422, 6), (433, 22), (434, 0), (440, 22), (451, 22), (453, 0),
    (458, 22), (466, 0), (468, 6), (484, 6), (488, 15), (527, 0),
    (539, 6), (541, 0), (542, 6), (551, 22), (555, 6), (563, 0),
    (565, 22), (566, 0), (572, 22), (583, 22), (590, 22), (595, 0),
    (597, 22), (598, 0), (601, 6), (613, 38), (613, 57), (617, 0),
    (618, 0), (620, 0), (626, 16), (632, 0), (647, 0), (653, 16),
    (659, 6), (661, 0), (662, 6), (666, 47), (666, 48), (678, 6),
    (681, 0), (682, 0), (684, 0), (689, 22), (696, 0), (707, 22),
    (713, 0), (714, 0), (716, 0), (724, 6), (728, 0), (737, 0),
    (738, 0), (740, 0), (752, 0), (775, 0), (779, 6), (781, 22),
    (787, 0), (789, 0), (790, 0), (793, 6), (810, 0), (812, 0),
    (817, 22), (820, 22), (835, 22), (838, 22), (844, 0), (856, 0),
    (866, 6), (872, 0), (880, 6), (901, 22), (902, 6), (916, 6),
    (929, 0), (930, 0), (936, 0), (961, 0), (968, 0), (976, 0),
    (992, 0), (1039, 15), (1047, 15), (1053, 15), (1054, 15), (1063, 15),
    (1070, 15), (1075, 15), (1078, 15), (1081, 31), (1099, 31), (1107, 15),
    (1109, 15), (1110, 15), (1116, 15), (1125, 0), (1130, 15), (1132, 15),
    (1138, 31), (1144, 15), (1159, 15), (1171, 15), (1173, 15), (1178, 55),
    (1187, 15), (1193, 15), (1194, 15), (1196, 15), (1204, 31), (1222, 31),
    (1225, 15), (1228, 15), (1233, 15), (1240, 15), (1249, 15), (1250, 15),
    (1256, 15), (1264, 15), (1294, 0), (1306, 0), (1308, 0), (1315, 0),
    (1317, 0), (1318, 0), (1321, 6), (1330, 6), (1336, 22), (1349, 0),
    (1353, 6), (1354, 22), (1361, 0), (1362, 6), (1364, 0), (1377, 0),
    (1380, 0), (1411, 0), (1417, 22), (1418, 0), (1420, 22), (1425, 0),
    (1426, 0), (1432, 0), (1444, 6), (1456, 22), (1474, 22), (1476, 6),
    (1543, 0), (1547, 6), (1549, 22), (1555, 0), (1557, 0), (1558, 0),
    (1561, 6), (1578, 0), (1580, 0), (1585, 22), (1586, 6), (1588, 22),
    (1603, 22), (1606, 22), (1612, 0), (1618, 6), (1624, 0), (1640, 0),
    (1669, 22), (1670, 6), (1684, 6), (1697, 0), (1698, 0), (1704, 0),
    (1729, 0), (1736, 0), (1744, 0), (1760, 0), (1795, 15), (1797, 25),
    (1798, 15), (1804, 25), (1809, 15), (1810, 9), (1812, 15), (1826, 9),
    (1832, 15), (1864, 15), (1872, 9), (1888, 9), (1921, 25), (1928, 25),
    (1952, 15), (1984, 15),
)


def checksums(labels):
    values = [0]
    for a in labels:
        values += [s ^ a for s in values]
    return values


def witness(high, low):
    assert (N, D, W) == (11, 4, 5)
    assert (M, UPPER) == (7936, 17521)
    assert len(set(ROWS)) == len(ROWS) == M//32
    assert len(high) == len(low) == 2048
    fibers = defaultdict(list)
    for t, x in enumerate(low):
        fibers[x].append(t)
    assert set(fibers) == set(range(64))
    assert all(len(v) == 32 for v in fibers.values())
    words = []
    for g, z in ROWS:
        assert 0 <= g < 2048 and g.bit_count() == W and 0 <= z < 64
        for t in fibers[high[g] ^ z]:
            word = ''.join('ATCG'[2*((g >> i) & 1) + ((t >> i) & 1)]
                           for i in range(N))
            assert len(word) == 11 and set(word) <= set('ACGT')
            assert word.count('G') + word.count('C') == 5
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

    hist = [0]*12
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
        assert not any(bins[:4] + bins[12:])
        for d in range(4, 12):
            hist[d] += bins[d].bit_count()
    assert hist[4] > 0 and sum(hist) == comb(M, 2)
    return hist


def outside(high, low):
    # Each short XOR (u,v) leads to a unique neighbor for a given word.
    short = defaultdict(list)
    for u in range(2048):
        if u.bit_count() in (0, 2):
            for v in range(2048):
                if (u | v).bit_count() < D:
                    short[u].append((high[u] ^ low[v], v))
    chosen = set(ROWS)
    counts, small = Counter(), {}
    for g in range(2048):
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
                counts[len(hits)] += 32
                if len(hits) <= 9:
                    small[g, z] = hits
    assert sum(counts.values()) == 462*2048 - M and min(counts) == 1
    return dict(sorted(counts.items())), prune(small, low, high, 9)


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


def prune(neighbors, low, high, limit):
    # List every short offset pointing to a selected word. The second
    # component of an offset gives the low XOR relative to its source.
    inverse = defaultdict(list)
    supports = {row: frozenset(h for h, v in offsets)
                for row, offsets in neighbors.items()}
    for row, offsets in neighbors.items():
        g, s = row
        for h, v in offsets:
            inverse[h, s ^ high[g] ^ low[v]].append((row, v))

    def fit(options, need, room):
        if not need:
            return True
        while len(options) >= need:
            p, v, extra = options.pop()
            follow = [(q, w, e - extra) for q, w, e in options
                      if ((p ^ q) | (v ^ w)).bit_count() >= D
                      and len(e | extra) <= room]
            if fit(follow, need-1, room-len(extra)):
                return True
        return False

    def viable(row, offsets):
        g, s = row
        room = limit - len(offsets)
        present = supports[row]
        options = {}
        for h, v in offsets:
            shared = False
            for other, w in inverse[h, s ^ high[g] ^ low[v]]:
                p, z = other
                t = v ^ w
                if other not in neighbors or ((p ^ g) | t).bit_count() < D:
                    continue
                if not room:
                    if not supports[other] <= present:
                        continue
                elif len(supports[other] - present) > room:
                    continue
                assert s ^ z == high[p ^ g] ^ low[t]
                extra = frozenset((j, t ^ u) for j, u in neighbors[other]
                                  if (j, t ^ u) not in offsets)
                if len(extra) <= room:
                    options[p, t] = extra
                    shared = True
            if not shared:
                return False
        return fit([(p, v, e) for (p, v), e in options.items()],
                   len(offsets), room)

    rounds = [len(neighbors)]
    while neighbors:
        drop = [row for row, hits in neighbors.items() if not viable(row, hits)]
        if not drop:
            break
        for row in drop:
            del neighbors[row]
        rounds.append(len(neighbors))
    info = exchanges(neighbors, low, high, limit)
    assert rounds == [6211, 126, 92, 82, 80, 78, 77, 76]
    info["pruning"] = rounds
    return info


PSD = {
    (0, 0, 2): 3520470513017,
    (0, 0, 3): 695401582818,
    (0, 0, 4): 85566991636,
    (0, 1, 0): 704231736902810,
    (0, 1, 1): 214628425507460,
    (0, 1, 2): 40496498977797,
    (0, 1, 3): 6987624772748,
    (0, 1, 4): 1483915300159,
    (0, 1, 5): 538198043801,
    (0, 2, 0): 1009913814254926,
    (0, 2, 1): 287404761620158,
    (0, 2, 2): 52596778330426,
    (0, 2, 3): 9173771637692,
    (0, 2, 4): 2254720061452,
    (0, 3, 0): 1422571795221619,
    (0, 3, 1): 427077505897302,
    (0, 3, 2): 89101966783111,
    (0, 3, 3): 21848473509386,
    (0, 4, 0): 927453861548795,
    (0, 4, 1): 231863465387199,
    (1, 0, 0): 113074561744163,
    (1, 0, 1): 91395160950808,
    (1, 0, 2): 22903812045332,
    (1, 0, 3): 4264657430678,
    (1, 0, 4): 881148887173,
    (1, 1, 0): 1125298489895780,
    (1, 1, 1): 342103655853739,
    (1, 1, 2): 64373778863948,
    (1, 1, 3): 11030601622609,
    (1, 1, 4): 2486393024268,
    (1, 2, 0): 1471823664824712,
    (1, 2, 1): 412831053107714,
    (1, 2, 2): 71472047086689,
    (1, 2, 3): 10351353978049,
    (1, 2, 4): 1395622041270,
    (1, 3, 0): 1506207173307676,
    (1, 3, 1): 401655246215380,
    (1, 3, 2): 58574723406410,
    (1, 4, 0): 1260959431116116,
    (1, 4, 1): 315239857779029,
    (1, 5, 0): 151925573332343,
    (1, 5, 1): 189282147039628,
    (2, 0, 0): 65296499828938,
    (2, 0, 1): 122439907557750,
    (2, 0, 2): 32988294766444,
    (2, 0, 3): 4192109538921,
    (2, 1, 0): 1418821471552370,
    (2, 1, 1): 447105001175676,
    (2, 1, 2): 81551863798149,
    (2, 1, 3): 9187321047351,
    (2, 2, 0): 1353564557505407,
    (2, 2, 1): 382855698526884,
    (2, 2, 2): 58114909145460,
    (2, 3, 0): 1118310174610312,
    (2, 3, 1): 310641715169530,
    (2, 3, 2): 46596257275430,
    (2, 4, 1): 21648476454750,
    (2, 4, 2): 21648476454751,
    (2, 5, 1): 1687989687074649,
    (2, 6, 0): 452356033963471,
    (3, 0, 0): 726372215275387,
    (3, 0, 1): 554010318295400,
    (3, 0, 2): 208128640535737,
    (3, 1, 0): 1638459454288628,
    (3, 1, 1): 491759175542565,
    (3, 2, 0): 1176338064293751,
    (3, 2, 1): 321465953396907,
    (3, 4, 1): 811522128855200,
    (3, 4, 2): 811522128855200,
    (3, 5, 1): 3551839978091842,
    (3, 6, 0): 4491958713728067,
    (4, 1, 0): 1901206864724451,
    (4, 2, 1): 27588855656988,
    (4, 3, 1): 1650633113367396,
    (4, 4, 1): 3579428833748840,
    (4, 5, 0): 660470801238034,
    (4, 5, 1): 5862943892697275,
    (4, 6, 0): 786607724601442,
    (5, 3, 0): 3437044900701573,
    (5, 4, 0): 13748179602804898,
}


OCC = {
    (0, 5, 0, 0): 58447798953918240,
    (3, 1, 0, 5): 22875706525474308,
    (3, 2, 0, 0): 3504823977404098,
    (4, 0, 0, 0): 56388017958957536,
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
    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1) for j in range(W-r+1)
              for t in range(N-W-r+1) if 2*r+j+t >= D]
    off = max(values)
    cap = m*diag + m*(m-1)*off
    assert len(values) == 99 and floor - cap == 6738004349759820500 > 0
    return dict(excluded=m, types=len(values), diagonal=diag, max_off=off,
                floor=floor, ceiling=cap, gap=floor-cap)


def main():
    high, low = checksums(A), checksums(B)
    words = witness(high, low)
    hist = distances(words)
    counts, local = outside(high, low)
    dual = upper_bound()
    data = dict(problem="dna-codes-constant-gc-content", table="GC",
                variant="ordinary-gc", n=N, d=D, w=W, size=len(words),
                words=words, unordered_distances=hist, dual=dual,
                outside_degrees=counts, exchange=local)
    record = json.dumps(data, separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(dual["excluded"]-1)]})
    assert record.isascii() and len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
