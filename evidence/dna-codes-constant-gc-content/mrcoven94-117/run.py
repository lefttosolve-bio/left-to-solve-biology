"""Integer certificates for A_4^{GC,RC}(11,3,5)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N, D, W, M = 11, 3, 5, 18048
LIMIT = 61256
COMP = str.maketrans('ACGT', 'TGCA')

# Bit zero is the leftmost position. Each entry is a four-bit column.
COLS = (4, 6, 8, 9, 12, 1, 15, 11, 10, 7, 5)
# One (GC mask, binary syndrome) per reversal orbit of masks.
SEEDS = (
    (31, 9), (47, 14), (61, 13), (62, 4), (91, 5), (94, 7),
    (110, 12), (115, 2), (117, 3), (118, 8), (121, 6), (124, 5),
    (143, 1), (155, 12), (157, 0), (171, 4), (174, 13), (179, 11),
    (181, 14), (182, 2), (199, 0), (205, 10), (211, 1), (213, 5),
    (214, 11), (218, 0), (227, 3), (229, 12), (233, 0), (234, 9),
    (236, 6), (242, 14), (244, 9), (248, 11), (271, 7), (279, 12),
    (283, 8), (285, 4), (286, 10), (299, 10), (307, 14), (309, 2),
    (310, 15), (314, 1), (327, 9), (333, 3), (334, 15), (341, 7),
    (345, 10), (346, 4), (358, 1), (362, 11), (364, 4), (370, 3),
    (372, 10), (391, 4), (398, 2), (406, 13), (409, 13), (412, 3),
    (419, 15), (421, 13), (422, 6), (425, 3), (428, 10), (433, 0),
    (451, 6), (454, 3), (457, 4), (458, 14), (465, 9), (466, 12),
    (481, 11), (482, 5), (535, 4), (551, 15), (555, 5), (557, 12),
    (558, 7), (563, 6), (566, 12), (569, 7), (570, 10), (583, 6),
    (587, 13), (589, 7), (590, 14), (597, 15), (598, 5), (601, 12),
    (611, 11), (617, 9), (625, 10), (647, 10), (653, 9), (654, 4),
    (661, 1), (665, 4), (666, 3), (675, 9), (677, 6), (678, 8),
    (681, 10), (682, 11), (710, 15), (721, 8), (779, 1), (781, 14),
    (805, 4), (809, 2), (817, 1), (835, 15), (837, 2), (865, 5),
    (899, 13), (901, 8), (905, 15), (913, 5), (1039, 3), (1047, 8),
    (1051, 6), (1063, 1), (1067, 12), (1077, 10), (1081, 4), (1095, 13),
    (1099, 1), (1101, 14), (1109, 12), (1129, 13), (1137, 9), (1159, 12),
    (1165, 6), (1171, 7), (1173, 2), (1193, 11), (1219, 15), (1221, 4),
    (1299, 3), (1315, 0), (1317, 9), (1411, 2), (1547, 15), (1555, 13),
    (1571, 8),
)


def rc(x):
    return x[::-1].translate(COMP)


def construct():
    values = [0]
    for col in COLS:
        values += [x ^ col for x in values]
    buckets = [[] for _ in range(16)]
    for t, value in enumerate(values):
        buckets[value].append(t)
    assert all(len(row) == 128 for row in buckets)
    labels = {}
    for g, y in SEEDS:
        h = int(format(g, '011b')[::-1], 2)
        assert 0 <= g <= h < 1 << N and g.bit_count() == W
        assert g not in labels and h not in labels and 0 <= y < 16
        z = y ^ (y >> 2) ^ values[-1]
        assert h != g or y == z
        labels[g], labels[h] = y, z
    assert len(labels)*128 == 2*M
    full = set()
    for g, y in labels.items():
        for t in buckets[y]:
            x = ''.join('ATCG'[2*((g >> i) & 1) + ((t >> i) & 1)]
                        for i in range(N))
            full.add(x)
    assert len(full) == 2*M and all(rc(x) in full for x in full)
    return sorted(x for x in full if x < rc(x))


def add3(x, y, z):
    # For every bit position independently, return sum bit and carry.
    a = x ^ y
    return a ^ z, (x & y) | (a & z)


def distances(full):
    # Bit i of each vector refers to full[i]. Count disagreements with
    # each target word in parallel, including within and across both halves.
    all_bits = (1 << len(full)) - 1
    mismatch = [dict.fromkeys('ACGT', all_bits) for _ in range(N)]
    for i, word in enumerate(full):
        bit = 1 << i
        for column, c in zip(mismatch, word, strict=True):
            column[c] ^= bit

    counts = [0]*(N+1)
    for i, word in enumerate(full):
        v = [column[c] for column, c in zip(mismatch, word, strict=True)]
        a, p = add3(v[0], v[1], v[2])
        b, q = add3(v[3], v[4], v[5])
        c, r = add3(v[6], v[7], v[8])
        d, s = add3(a, b, c)
        ones, t = add3(d, v[9], v[10])
        u, j = add3(p, q, r)
        twos, k = add3(u, s, t)
        fours, eights = j ^ k, j & k

        # The only word at distance below three must be word i itself.
        low = all_bits ^ (fours | eights)
        assert (low & ~(ones & twos)) == (1 << i)
        for base, block in ((0, low), (4, fours), (8, eights)):
            even = block & ~ones
            odd = block & ones
            counts[base] += (even & ~twos).bit_count()
            counts[base+1] += (odd & ~twos).bit_count()
            counts[base+2] += (even & twos).bit_count()
            counts[base+3] += (odd & twos).bit_count()
    assert counts[:3] == [2*M, 0, 0] and counts[D] > 0
    counts[0] = 0
    assert sum(counts) == 2*M*(2*M-1) and all(x % 2 == 0 for x in counts)
    return [x//2 for x in counts]


def lower():
    words = construct()
    mates = [rc(x) for x in words]
    full = words + mates
    assert len(words) == M and len(set(full)) == 2*M
    for x in full:
        assert len(x) == N and set(x) <= set('ACGT')
        assert x.count('C') + x.count('G') == W
    own = [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        assert rc(y) == x
        distance = sum(a != b for a, b in zip(x, y, strict=True))
        assert distance >= D
        own[distance] += 1
    return words, own, distances(full)


def exchanges(words):
    # Check that removing at most four RC pairs cannot increase the size.
    # Pack each actual word into two 11-bit masks. ID i refers to both mates.
    def pack(x):
        g = sum(1 << i for i, c in enumerate(x) if c in 'CG')
        t = sum(1 << i for i, c in enumerate(x) if c in 'TG')
        return (g << N) | t

    index = {pack(x): i for i, w in enumerate(words) for x in (w, rc(w))}
    assert len(index) == 2*M
    mask = (1 << N)-1
    rev = [int(format(i, '011b')[::-1], 2) for i in range(mask+1)]
    flips = [t for t in range(mask+1) if t.bit_count() <= 2]
    values = [0]
    for a in COLS:
        values += [x ^ a for x in values]
    labels = {}
    for x in index:
        f, y = x >> N, values[x & mask]
        assert labels.setdefault(f, y) == y
    assert len(labels)*128 == len(index)
    small = set()
    tested = 0
    for g, h in enumerate(rev):
        if g > h or g.bit_count() != W:
            continue
        # Candidates at distance <= 2 have equal or two differing class bits.
        # Precompute the hits for each low-bit syndrome using linearity.
        rows = [[] for _ in range(16)]
        for f in range(mask+1):
            delta = f ^ g
            if f.bit_count() != W or delta.bit_count() > 2:
                continue
            if delta:
                bit = delta & -delta
                changes = (0, bit, delta ^ bit, delta)
            else:
                changes = flips
            if f not in labels:
                continue
            y = labels[f]
            for z in changes:
                rows[y ^ values[z]].append((f << N) | z)
        for t, y in enumerate(values):
            x = (g << N) | t
            other = (h << N) | (mask ^ rev[t])
            if x >= other or x in index or ((g ^ h) | (t ^ mask ^ rev[t])).bit_count() < D:
                continue
            tested += 1
            hits = tuple(sorted({index[b ^ t] for b in rows[y]}))
            assert hits
            if len(hits) <= 4:
                assert hits not in small
                small.add(hits)

    # Each tuple occurs once. Expand connected unions of size at most four.
    by_member = [[] for _ in words]
    degree = [0]*5
    for hits in small:
        degree[len(hits)] += 1
        for i in hits:
            by_member[i].append(hits)
    unions = [0]*5
    seen = set(small)
    todo = list(small)
    while todo:
        part = todo.pop()
        unions[len(part)] += 1
        nearby = {hits for i in part for hits in by_member[i]}
        members = set(part)
        assert sum(members.issuperset(hits) for hits in nearby) <= len(part)
        if len(part) < 4:
            for hits in nearby:
                merged = tuple(sorted(members.union(hits)))
                if len(merged) <= 4 and merged not in seen:
                    seen.add(merged)
                    todo.append(merged)
    return dict(outside=tested, degree=degree, connected_unions=unions)


COEFF = {
    (0, 0, 2): 39873494,
    (0, 0, 3): 7876246,
    (0, 0, 4): 969147,
    (0, 1, 0): 4274146824,
    (0, 1, 1): 1614004020,
    (0, 1, 2): 313898329,
    (0, 1, 3): 47816747,
    (0, 1, 4): 7114839,
    (0, 1, 5): 1374776,
    (0, 2, 0): 15027351372,
    (0, 2, 1): 4559969379,
    (0, 2, 2): 779015139,
    (0, 2, 3): 94727559,
    (0, 2, 4): 550439,
    (0, 3, 0): 40390667100,
    (0, 3, 1): 11979603959,
    (0, 3, 2): 1973228323,
    (0, 3, 3): 100290309,
    (0, 4, 0): 91886795382,
    (0, 4, 1): 24832461900,
    (0, 5, 0): 196156389950,
    (1, 0, 0): 4543349534,
    (1, 0, 1): 1869895634,
    (1, 0, 2): 395195462,
    (1, 0, 3): 68474527,
    (1, 0, 4): 13729447,
    (1, 1, 0): 14564797097,
    (1, 1, 1): 4700589358,
    (1, 1, 2): 889798627,
    (1, 1, 3): 142628301,
    (1, 1, 4): 25464464,
    (1, 2, 0): 31501854176,
    (1, 2, 1): 9568174906,
    (1, 2, 2): 1724082407,
    (1, 2, 3): 245273178,
    (1, 2, 4): 25344493,
    (1, 3, 0): 60708169285,
    (1, 3, 1): 17817107946,
    (1, 3, 2): 2826127434,
    (1, 3, 3): 58188483,
    (1, 4, 0): 118625661489,
    (1, 4, 1): 33475374687,
    (1, 4, 2): 1958196261,
    (1, 5, 0): 196156389950,
    (1, 6, 0): 163160380551,
    (2, 0, 0): 20315776236,
    (2, 0, 1): 6814039770,
    (2, 0, 2): 1346097357,
    (2, 0, 3): 206914532,
    (2, 1, 0): 38389449867,
    (2, 1, 1): 12312086928,
    (2, 1, 2): 2431182333,
    (2, 1, 3): 419534209,
    (2, 2, 0): 58575907691,
    (2, 2, 1): 17510807756,
    (2, 2, 2): 2918074751,
    (2, 2, 3): 167481359,
    (2, 3, 0): 95318101164,
    (2, 3, 1): 28338013378,
    (2, 3, 2): 4436778312,
    (2, 4, 0): 143527617969,
    (2, 4, 1): 37742667547,
    (2, 5, 0): 221690511188,
    (2, 5, 1): 25534121237,
    (2, 6, 0): 226602126550,
    (3, 0, 0): 65780257114,
    (3, 0, 1): 21314821986,
    (3, 0, 2): 3008994653,
    (3, 1, 0): 88204408900,
    (3, 1, 1): 27182013651,
    (3, 1, 2): 3270148371,
    (3, 2, 0): 113100450948,
    (3, 2, 1): 32871482874,
    (3, 2, 2): 2735607083,
    (3, 3, 0): 140488295543,
    (3, 3, 1): 36982836940,
    (3, 4, 0): 188713337733,
    (3, 4, 1): 49039097488,
    (3, 5, 0): 220053306067,
    (3, 5, 1): 23896916116,
    (3, 6, 0): 392312779901,
    (4, 0, 0): 167525753508,
    (4, 0, 1): 9360893893,
    (4, 1, 0): 198655291991,
    (4, 1, 1): 25293820242,
    (4, 2, 0): 184758930850,
    (4, 3, 0): 209167461675,
    (4, 3, 1): 16810224758,
    (4, 4, 0): 205671776645,
    (4, 4, 1): 9515386694,
    (4, 5, 0): 242150342992,
    (4, 5, 1): 45993953041,
    (4, 6, 0): 373915198684,
    (5, 4, 0): 124465641601,
    (5, 5, 0): 124465641601,
    (5, 6, 0): 373396924803,
    (3, 4, 0, 0): 952710683798,
    (4, 3, 0, 0): 486291588295,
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
    m = LIMIT
    assert m == 61256 and len(COEFF) == 98
    assert sum(len(z) == 4 for z in COEFF) == 2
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
    assert len(allowed) == 105
    assert diag == 1000000000058443
    assert off == 1550686243
    assert floor == 67074835160823715200
    assert gap == 293977362234752 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    words, own, pairs = lower()
    cert = upper_bound()
    hi = (cert['excluded'] - 1) // 2
    assert M <= hi == 30627
    result = dict(table='GC,RC', n=N, d=D, w=W, size=M, words=words,
                  exchanges=exchanges(words), self_distances=own, unordered_distances=pairs,
                  upper_bound=hi, upper_certificate=cert)
    first = json.dumps(result, separators=(',', ':'))
    last = json.dumps({'interval': [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == '__main__':
    main()
