"""Integer certificates for A_4^{GC,RC}(10,6,5)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from collections import defaultdict
from math import comb, perm

N, D, W, M = 10, 6, 5, 73
LIMIT = 402
COMP = str.maketrans('ACGT', 'TGCA')

EXTRA = """
AAACCCCTTG AACGAAGGTG AACTGCCCAA AAGCCGTGAA AAGGAGCAGT AATCGAGCGT
ACCATAGCCA ACGTTTTCGG ACTACCAAGG ACTCGCTTCA AGAGGACGAT AGCCCTGTAT
AGCGATACGA AGGTTCAGCA AGTGTTGACG AGTTCGCTGA ATCAGGAGAG CAAACTTGGG
CACTTCATGG CAGGATAGAC CCAAATGACC CGGATCTAAG CGTATAGTGC CGTTCTACAG
CTACCGTATC CTCGTAACTC CTTTGCCTTC GACACCAGTA GAGAGATAGC GATCGGCATA
GATTAGACGC GCAAGGATGA GCCTAATGGA GGAAAGTGAC GGAGAAGTCA GTATCCCACA
GTCGTTGGAA TAAGTCCGGA TACCAGGTGA TGGGCTCAAA TGTCTCGCAA
""".split()


def rc(x):
    return x[::-1].translate(COMP)


def lower():
    space = [0]
    for b in (83, 423, 55, 997, 261, 287):
        space += [x ^ b for x in space]
    assert len(set(space)) == 64 and 1023 in space
    core = set()
    for x in space:
        u = 13 ^ x
        first = ''.join('ACTG'[(u >> i) & 3] for i in range(0, 10, 2))
        word = first + first[::-1].translate(str.maketrans('ACTG', 'CAGT'))
        core.add(min(word, rc(word)))
    assert len(core) == 32 and len(EXTRA) == 41
    words = sorted(list(core) + EXTRA)
    assert len(words) == M and all(x < rc(x) for x in words)
    full = words + list(map(rc, words))
    assert len(set(full)) == 2*M
    pairs, own = [0]*(N+1), [0]*(N+1)
    for i, x in enumerate(full):
        assert len(x) == N and set(x) <= set("ACGT")
        assert x.count("C") + x.count("G") == W and rc(rc(x)) == x
        for j, y in enumerate(full[:i]):
            distance = sum(a != b for a, b in zip(x, y, strict=True))
            assert D <= distance <= N
            pairs[distance] += 1
            if i == M+j:
                own[distance] += 1
    assert sum(pairs) == M*(2*M-1) and sum(own) == M and pairs[D]
    return words, own, pairs


def bits(a):
    while a:
        yield a & -a
        a &= a-1


def exchanges(words):
    # Low ten bits mark GC, high ten bits mark TG.
    def pack(x):
        return sum(((c in 'CG') + 1024*(c in 'TG')) << i for i, c in enumerate(x))

    rev = [int(format(t, '010b')[::-1], 2) for t in range(1024)]

    def mate(x):
        return rev[x & 1023] | ((rev[x >> 10] ^ 1023) << 10)

    pairs = [(pack(w), pack(rc(w)), 1 << i) for i, w in enumerate(words)]
    assert all(mate(x) == y for x, y, _ in pairs)
    selected = {z for x, y, _ in pairs for z in (x, y)}
    k = 8
    hist = [0]*(M+1)
    pool = []
    for g in range(1024):
        if g.bit_count() != W or g >= rev[g]:
            continue
        for t in range(1024):
            x = g | (t << 10)
            y = mate(x)
            if x in selected or ((g ^ rev[g]) | (t ^ (y >> 10))).bit_count() < D:
                continue
            hit = 0
            for p, q, bit in pairs:
                a, b = x ^ p, x ^ q
                if (((a | (a >> 10)) & 1023).bit_count() < D or
                        ((b | (b >> 10)) & 1023).bit_count() < D):
                    hit |= bit
            n = hit.bit_count()
            hist[n] += 1
            if n <= k:
                pool.append((hit, x, y))
    assert hist[0] == 0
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
        visit(i, frozenset((i,)), u[0], u[0])
    return dict(budget=k, conflicts=hist, remaining=sizes, visited=counts)


PSD = {
    (0, 0, 2): 193, (0, 0, 3): 16, (0, 1, 0): 58950,
    (0, 1, 1): 12671, (0, 1, 2): 1197, (0, 1, 3): 50,
    (0, 2, 0): 65699, (0, 2, 1): 8292, (0, 2, 2): 248,
    (1, 1, 0): 53551, (1, 1, 1): 7809, (1, 1, 2): 496,
    (1, 2, 0): 74376, (1, 2, 1): 5950, (2, 2, 0): 20825,
}
OCC = {(0, 2, 0, 1): 40108, (0, 2, 0, 2): 83301, (1, 3, 0, 0): 499807}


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
    assert m == 402 and len(PSD) == 15 and len(OCC) == 3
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
    words, own, pairs = lower()
    hist = exchanges(words)
    cert = upper_bound()
    hi = (cert['excluded'] - 1) // 2
    assert M <= hi == 200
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
