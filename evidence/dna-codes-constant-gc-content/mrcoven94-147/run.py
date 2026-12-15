"""Certificates for the reverse-complement entry (10, 5, 5)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import defaultdict
from itertools import combinations
from math import comb, perm

N, D, W = 10, 5, 5
COMP = str.maketrans('ACTG', 'TGAC')
GENERATORS = (944, 891, 252)
SEEDS = (
    (488, 0), (690, 0), (551, 2), (115, 3), (299, 4),
    (539, 7), (203, 8), (143, 18), (583, 24), (428, 26),
    (410, 65), (930, 69), (453, 75), (230, 78), (369, 85),
    (744, 85), (405, 86), (628, 91), (790, 94), (62, 262),
    (541, 266), (333, 273), (856, 274), (283, 281), (805, 286),
    (173, 322), (451, 341),
)
M = 8 * len(SEEDS)


def rc(x):
    return x[::-1].translate(COMP)


def spell(g, t):
    return ''.join('ACTG'[((g >> i) & 1) + 2*((t >> i) & 1)] for i in range(N))


def pack(x):
    return sum(((c in 'CG') + 1024*(c in 'TG')) << i for i, c in enumerate(x))


def verify():
    shifts = [0]
    for h in GENERATORS:
        shifts += [h ^ x for x in shifts]
    assert len(set(shifts)) == 8
    assert {int(f'{h:010b}'[::-1], 2) for h in shifts} == set(shifts)
    assert all(0 <= x < 1024 for seed in SEEDS for x in seed)
    words = sorted(spell(g, t ^ h) for g, t in SEEDS for h in shifts)
    full = words + [rc(x) for x in words]
    assert len(words) == M and len(set(full)) == 2*M
    for x in full:
        assert len(x) == N and set(x) <= set('ACGT')
        assert x.count('G') + x.count('C') == W
        assert rc(rc(x)) == x and spell(pack(x) & 1023, pack(x) >> N) == x
    pairs, own = [0]*(N+1), [0]*(N+1)
    for i, x in enumerate(full):
        for j in range(i):
            d = sum(a != b for a, b in zip(x, full[j], strict=True))
            assert D <= d <= N
            pairs[d] += 1
            if i == M+j:
                own[d] += 1
    assert sum(pairs) == M*(2*M-1) and sum(own) == M and pairs[D] > 0
    return words, own, pairs


def bits(a):
    while a:
        yield a & -a
        a &= a-1


def blocks(full, start, width):
    # For each possible block and radius 0..4, a bit per word within radius.
    masks = [[0]*4 for _ in range(width)]
    for i, word in enumerate(full):
        for j in range(width):
            masks[j]['ACTG'.index(word[start+j])] |= 1 << i
    table = [[(1 << len(full))-1]*D]
    for column in masks:
        table = [[(prev[h] & match) | (prev[h-1] if h else 0)
                  for h in range(D)] for match in column for prev in table]
    return table


def exchanges(words):
    k = 7
    full = words + list(map(rc, words))
    left, right = blocks(full, 0, 5), blocks(full, 5, 5)
    spread = [sum(((v >> i) & 1) << (2*i) for i in range(N)) for v in range(1024)]
    rev = [int(format(v, '010b')[::-1], 2) for v in range(1024)]

    def mate(x):
        return rev[x & 1023] | ((rev[x >> 10] ^ 1023) << 10)

    selected = set(map(pack, full))
    assert all(mate(pack(w)) == pack(rc(w)) for w in words)
    hist = [0]*(M+1)
    pool = []
    low = (1 << M)-1
    for g in range(1024):
        if g.bit_count() != W or g > rev[g]:
            continue
        for t in range(1024):
            x = g | (t << 10)
            y = mate(x)
            if (g == rev[g] and x >= y) or x in selected:
                continue
            if ((g ^ rev[g]) | (t ^ (y >> 10))).bit_count() < D:
                continue
            code = spread[g] | (spread[t] << 1)
            a, b = left[code & 1023], right[code >> 10]
            z = (a[0] & b[4]) | (a[1] & b[3]) | (a[2] & b[2]) | (a[3] & b[1]) | (a[4] & b[0])
            hit = (z & low) | (z >> M)
            n = hit.bit_count()
            hist[n] += 1
            if n <= k:
                pool.append((hit, x, y))
    assert sum(hist) + M == 119424 and hist[0] == 0
    pool.sort(key=lambda u: u[0].bit_count())

    def compatible(u, v):
        a, b = u[1] ^ v[1], u[1] ^ v[2]
        return (((a | (a >> 10)) & 1023).bit_count() >= D and
                ((b | (b >> 10)) & 1023).bit_count() >= D)

    # In a smallest improvement, each displaced pair is hit at least twice.
    def supported(u):
        for bit in bits(u[0]):
            for j in incident[bit]:
                v = pool[j]
                if (u[0] | v[0]).bit_count() <= k and compatible(u, v):
                    break
            else:
                return False
        return True

    sizes = [len(pool)]
    while True:
        incident = defaultdict(list)
        for i, u in enumerate(pool):
            for bit in bits(u[0]):
                incident[bit].append(i)
        reduced = [u for u in pool if supported(u)]
        if len(pool) == len(reduced):
            break
        pool = reduced
        sizes.append(len(pool))

    seen = set()
    counts = [0]*(k+1)

    def visit(seed, chosen, hit, single):
        if chosen in seen:
            return
        seen.add(chosen)
        assert len(chosen) <= hit.bit_count() <= k
        counts[len(chosen)] += 1
        if single:
            candidates = incident[single & -single]
        else:
            candidates = {i for bit in bits(hit) for i in incident[bit]}
        for i in candidates:
            if i <= seed or i in chosen:
                continue
            v = pool[i]
            merged = hit | v[0]
            if merged.bit_count() <= k and all(compatible(pool[j], v) for j in chosen):
                visit(seed, chosen | {i}, merged, (single & ~v[0]) | (v[0] & ~hit))

    for i, u in enumerate(pool):
        seen.clear()
        visit(i, frozenset((i,)), u[0], u[0])
    return dict(budget=k, conflicts=hist[:max(i for i,v in enumerate(hist) if v)+1],
                remaining=sizes, visited=counts)


PSD = {
    (0, 0, 2): 1344,
    (0, 0, 3): 350,
    (0, 0, 4): 81,
    (0, 0, 5): 28,
    (0, 1, 0): 28800,
    (0, 1, 1): 11520,
    (0, 1, 2): 2232,
    (0, 1, 3): 288,
    (0, 2, 0): 64800,
    (0, 2, 1): 16800,
    (0, 2, 2): 2400,
    (0, 4, 0): 100800,
    (0, 5, 0): 1209600,
    (1, 0, 0): 13440,
    (1, 0, 1): 7680,
    (1, 0, 2): 1656,
    (1, 0, 3): 224,
    (1, 1, 0): 138240,
    (1, 1, 1): 30240,
    (1, 1, 2): 4080,
    (1, 1, 3): 420,
    (1, 2, 0): 103680,
    (1, 2, 1): 11520,
    (1, 3, 0): 80640,
    (2, 0, 0): 51840,
    (2, 0, 1): 13440,
    (2, 0, 2): 1920,
    (2, 1, 0): 103680,
    (2, 1, 1): 11520,
    (2, 2, 0): 90720,
    (2, 2, 3): 2520,
    (2, 3, 2): 30240,
    (3, 1, 0): 80640,
    (3, 2, 2): 30240,
    (3, 3, 2): 30240,
    (4, 0, 0): 141120,
    (4, 4, 0): 302400,
    (5, 0, 0): 1209600,
    (5, 5, 0): 2419200,
}
OCC = {
    (0, 4, 0, 0): 3225600,
    (1, 3, 0, 0): 645120,
    (3, 0, 1, 0): 322560,
    (3, 1, 0, 0): 645120,
    (4, 0, 0, 0): 2580480,
}
BALL = 19353600


def kraw(n, a, j):
    return sum((-1)**i * comb(j, i) * comb(n-j, a-i) for i in range(a+1))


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
    m = 1236
    assert all(len(z) == 3 and z[0]+z[2] <= W and z[1]+z[2] <= N-W for z in PSD)
    assert all(len(z) == 4 and z[0]+z[2] <= W and z[1]+z[3] <= N-W for z in OCC)
    weights = PSD | OCC
    for z, weight in weights.items():
        assert all(type(x) is int and x >= 0 for x in (*z, weight))
        assert weight > 0 and sum(z) > 0
    assert type(BALL) is int and BALL > 0 and 2*2 < D

    def score(r, j, t):
        return sum(w * kernel(z, r, j, t) for z, w in weights.items())

    diag = score(0, 0, 0)
    allowed = []
    for r in range(W + 1):
        for j in range(W - r + 1):
            for t in range(N - W - r + 1):
                if 2*r+j+t >= D:
                    # Complement each letter of x without reversing it.
                    near = N - j - t <= 2
                    allowed.append(score(r, j, t) - BALL * near)
    off = max(allowed)
    floor = sum(w * collisions(z, m) for z, w in OCC.items())
    gap = floor - m*(diag + BALL) - m*(m-1)*off
    assert len(allowed) == 69 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, budget=BALL,
                max_off=off, occupancy=floor, gap=gap)


def main():
    words, own, pairs = verify()
    proof = upper_bound()
    local = exchanges(words)
    hi = (proof['excluded'] - 1) // 2
    assert 210 < M <= hi == 617
    record = dict(table='GC,RC', n=N, d=D, w=W, size=M, words=words,
                  self_distances=own, unordered_distances=pairs, exchanges=local,
                  upper_bound=hi, upper_certificate=proof)
    print(json.dumps(record, separators=(',', ':')))
    print(json.dumps({'interval': [str(M), str(hi)]}))


if __name__ == '__main__':
    main()
