"""Integer certificates for A_4^{GC,RC}(10,4,5)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from collections import defaultdict, Counter
from math import comb, perm

N, D, W, M = 10, 4, 5, 1216
LIMIT = 5522
COMP = str.maketrans('ACGT', 'TGCA')

COLUMNS = (42, 25, 12, 32, 29, 30, 36, 13, 26, 47)
ROWS = (
    (47, 37), (55, 19), (59, 8), (61, 27), (79, 21), (91, 28),
    (93, 43), (94, 57), (103, 34), (109, 42), (115, 11), (117, 28),
    (122, 20), (143, 45), (151, 27), (157, 19), (171, 30), (174, 6),
    (182, 48), (185, 36), (186, 43), (188, 56), (199, 42), (206, 54),
    (213, 20), (218, 63), (220, 8), (227, 29), (230, 1), (233, 44),
    (241, 39), (242, 40), (271, 28), (279, 42), (283, 49), (285, 34),
    (295, 43), (302, 19), (309, 21), (314, 58), (327, 27), (333, 19),
    (339, 50), (341, 37), (346, 45), (358, 16), (361, 29), (395, 39),
    (398, 63), (406, 9), (409, 29), (419, 23), (421, 30), (425, 37),
    (433, 45), (451, 36), (457, 21), (465, 30), (481, 34), (535, 62),
    (555, 2), (557, 18), (563, 52), (569, 60), (587, 50), (601, 12),
    (611, 5), (613, 21), (647, 53), (651, 41), (653, 29), (659, 60),
    (661, 11), (707, 46), (779, 59), (787, 13),
)


def rc(word):
    return word[::-1].translate(COMP)


def reverse(x):
    return int(format(x, '010b')[::-1], 2)


def lower():
    syndrome = [0]
    for col in COLUMNS:
        syndrome += [v ^ col for v in syndrome]
    assert len(syndrome) == 1024
    assert Counter(syndrome) == {z: 16 for z in range(64)}
    assert len(ROWS) == 76
    words = []
    for g, key in ROWS:
        assert 0 <= g < reverse(g) < 1024 and g.bit_count() == W
        assert 0 <= key < 64
        for t, z in enumerate(syndrome):
            if key == z:
                words.append(''.join('ATCG'[2*((g >> i) & 1) + ((t >> i) & 1)]
                                     for i in range(N)))
    words.sort()
    assert len(words) == M
    full = words + [rc(x) for x in words]
    assert len(set(full)) == 2*M
    own, pairs = [0]*(N+1), [0]*(N+1)
    masks = []
    for i, x in enumerate(full):
        assert len(x) == N and set(x) <= set('ACGT')
        assert x.count('C') + x.count('G') == W and rc(rc(x)) == x
        g = sum((c in 'GC') << j for j, c in enumerate(x))
        t = sum((c in 'TG') << j for j, c in enumerate(x))
        if i >= M:
            a, b = masks[i-M]
            assert (g, t) == (reverse(a), 1023 ^ reverse(b))
            assert x == rc(words[i-M])
        for j, (h, u) in enumerate(masks):
            d = ((g ^ h) | (t ^ u)).bit_count()
            assert D <= d <= N
            pairs[d] += 1
            if i == j + M:
                own[d] += 1
        masks.append((g, t))
    assert sum(own) == M and sum(pairs) == M*(2*M-1) and pairs[D]
    return words, own, pairs, masks


def bits(x):
    while x:
        low = x & -x
        yield low
        x ^= low


def exchanges(masks):
    # Each bit denotes a selected RC pair. For a potential replacement
    # (g,t), accumulate both orientations of every selected pair.
    groups = defaultdict(list)
    for i, (g, t) in enumerate(masks):
        groups[g].append((t, 1 << (i % M)))
    short = {u: [v for v in range(1024) if (u | v).bit_count() < D]
             for u in range(1024) if u.bit_count() in (0, 2)}
    rev = [reverse(i) for i in range(1024)]
    counts = Counter()
    pool = []
    k = 8
    for g in range(1024):
        if g.bit_count() != W or g >= rev[g]:
            continue
        hits = [0]*1024
        for u, offsets in short.items():
            for t, bit in groups.get(g ^ u, ()):
                for v in offsets:
                    hits[t ^ v] |= bit
        for t, bit in groups.get(g, ()):
            assert hits[t] == bit
            hits[t] = None
        for t, mask in enumerate(hits):
            if mask is None:
                continue
            h, s = rev[g], 1023 ^ rev[t]
            if ((g ^ h) | (t ^ s)).bit_count() < D:
                continue
            n = mask.bit_count()
            counts[n] += 1
            if n <= k:
                pool.append((mask, g, t, h, s))
    assert min(counts) == 3 and sum(counts.values()) == 125888

    # In a smallest improving family, every hit has a second,
    # mutually compatible witness within the same deletion budget.
    def supported(x):
        mask, g, t, _, _ = x
        for bit in bits(mask):
            for v, a, b, c, d in incident[bit]:
                if ((mask | v).bit_count() <= k
                        and ((g ^ a) | (t ^ b)).bit_count() >= D
                        and ((g ^ c) | (t ^ d)).bit_count() >= D):
                    break
            else:
                return False
        return True

    sizes = [len(pool)]
    while True:
        incident = defaultdict(list)
        for x in pool:
            for bit in bits(x[0]):
                incident[bit].append(x)
        smaller = [x for x in pool if supported(x)]
        if len(smaller) == len(pool):
            break
        pool = smaller
        sizes.append(len(pool))
    assert len(pool) == 400
    # Such a family must be connected through shared hits. Generate
    # all connected unions, ignoring incompatibilities for an upper bound.
    sets = [x[0] for x in pool]
    frontier = set(sets)
    seen = set(frontier)
    while frontier:
        frontier = {a | b for a in frontier for b in sets
                    if a & b and (a | b).bit_count() <= k} - seen
        seen.update(frontier)
    assert len(seen) == 2760
    for a in seen:
        assert sum((a | b) == a for b in sets) <= a.bit_count()
    return dict(budget=k, conflicts=[counts[i] for i in range(max(counts)+1)],
                remaining=sizes, connected_unions=len(seen))


PSD = {(0, 1, 0): 624504763,
 (0, 1, 1): 178156500,
 (0, 1, 2): 34434083,
 (0, 1, 3): 6885774,
 (0, 1, 4): 2141836,
 (0, 2, 0): 1434380948,
 (0, 2, 1): 407015505,
 (0, 2, 2): 75087072,
 (0, 2, 3): 13177111,
 (0, 3, 0): 2948145170,
 (0, 3, 1): 901033573,
 (0, 3, 2): 163997281,
 (0, 4, 0): 3774822919,
 (1, 1, 0): 552225254,
 (1, 1, 1): 154619514,
 (1, 1, 2): 28376266,
 (1, 1, 3): 5099524,
 (1, 1, 4): 1341720,
 (1, 2, 0): 1612586282,
 (1, 2, 1): 443593925,
 (1, 2, 2): 71758966,
 (1, 2, 3): 5654549,
 (1, 3, 0): 2061707704,
 (1, 3, 1): 536863704,
 (1, 3, 2): 21436778,
 (1, 4, 0): 1674361245,
 (2, 2, 0): 825243486,
 (2, 2, 1): 229234302,
 (2, 2, 2): 34385145,
 (2, 3, 0): 1090100346,
 (2, 3, 1): 272525086,
 (2, 4, 1): 481833418,
 (3, 3, 1): 134391601,
 (3, 3, 2): 134391601,
 (3, 4, 1): 2638028080,
 (3, 5, 0): 5431001771,
 (4, 4, 1): 2369244877}
OCC = {(1, 3, 0, 2): 5156421283, (2, 3, 0, 1): 8192090395}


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
    assert m == 5522 and len(PSD) == 37 and len(OCC) == 2
    weights = PSD | OCC
    assert all(len(z) == 3 for z in PSD) and all(len(z) == 4 for z in OCC)
    for z, weight in weights.items():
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
        return sum(w*(kernel(z, r, j, t) + kernel(z, r, t, j)) for z, w in weights.items())

    diag = score(0, 0, 0)
    allowed = [score(r, j, t) for r in range(W+1)
               for j in range(W-r+1) for t in range(N-W-r+1)
               if 2*r+j+t >= D]
    off = max(allowed)
    floor = 2*sum(w*collisions(z, m) for z, w in OCC.items())
    gap = floor - m*diag - m*(m-1)*off
    assert gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    words, own, pairs, masks = lower()
    hist = exchanges(masks)
    cert = upper_bound()
    hi = (cert['excluded'] - 1) // 2
    assert M <= hi == 2760
    result = dict(table='GC,RC', n=N, d=D, w=W, size=M, words=words,
                  self_distances=own, unordered_distances=pairs,
                  exchanges=hist, upper_bound=hi, upper_certificate=cert)
    first = json.dumps(result, separators=(',', ':'))
    last = json.dumps({'interval': [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == '__main__':
    main()
