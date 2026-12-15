"""Integer certificates for A_4^{GC,RC}(11,7,5)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N, D, W, M = 11, 7, 5, 41
LIMIT = 276
COMP = str.maketrans("ACGT", "TGCA")
ROWS = ((281, 832), (893, 536), (732, 456))
EXTRA = """
ATATGCCGACA ACGGTAAGTCT GAGTGTCTTAC TCGCATTCTCA ACGTACATCGA
AGTGCCGTTAA CTTATCACTCC AATGAGGAAGC CCTAGGAGATA ATGTCGAAGAC
CAGCTCAAGTA ACATTGCCTTC CTCAAGCTCAA CAACCGTTTGA CGACACTAAAC
CAGACAGATAG AACAACTCCTC
""".split()


def rc(x):
    return x[::-1].translate(COMP)


def block(x):
    return ''.join('ACTG'[(x >> i) & 3] for i in range(0, 10, 2))


def lower():
    space = [0]
    for b in (612, 417, 570):
        space += [u ^ b for u in space]
    assert len(set(space)) == 8
    core = []
    for v, p in ROWS:
        center = 'AC'[1 - (v & 341).bit_count() % 2]
        for u in space:
            s = block(p ^ u) + center + rc(block(p ^ u ^ v))
            core.append(min(s, rc(s)))
    assert len(set(core)) == 24 and len(EXTRA) == 17
    words = sorted(core + EXTRA)
    assert len(words) == M and all(x < rc(x) for x in words)
    full = words + list(map(rc, words))
    assert len(set(full)) == 2*M
    pairs, own = [0]*(N+1), [0]*(N+1)
    for i, x in enumerate(full):
        assert len(x) == N and set(x) <= set("ACGT")
        assert x.count("C") + x.count("G") == W and rc(rc(x)) == x
        for j, y in enumerate(full[:i]):
            distance = sum(a != b for a, b in zip(x, y, strict=True))
            assert distance >= D
            pairs[distance] += 1
            if i == j + M:
                assert x == rc(y)
                own[distance] += 1
    assert sum(own) == M and sum(pairs) == M*(2*M-1) and pairs[D]
    return words, own, pairs


def exchanges(words):
    # At most five selected pairs may be replaced. Pack each letter
    # as its GC bit in the upper plane and its T/G bit in the lower.
    k = 5
    mask = (1 << N) - 1
    rev = [int(format(i, '011b')[::-1], 2) for i in range(mask+1)]

    def pack(s):
        return sum(('ATCG'.index(c) & 1) << i for i, c in enumerate(s)) | sum(
            (c in 'GC') << (N+i) for i, c in enumerate(s))

    selected = [(pack(s), pack(rc(s))) for s in words]
    old = {min(x, y) for x, y in selected}
    assert len(old) == M
    avoid = [0]*M
    candidates = []
    counts = [0]*(k+2)
    for g in range(mask+1):
        if g.bit_count() != W or g > rev[g]:
            continue
        for t in range(mask+1):
            x = (g << N) | t
            y = (rev[g] << N) | (mask ^ rev[t])
            if x >= y or x in old:
                continue
            z = x ^ y
            if ((z | (z >> N)) & mask).bit_count() < D:
                continue
            hits = []
            for i, (a, b) in enumerate(selected):
                h, j = x ^ a, x ^ b
                if (((h | (h >> N)) & mask).bit_count() < D or
                        ((j | (j >> N)) & mask).bit_count() < D):
                    hits.append(i)
                    if len(hits) > k:
                        break
            counts[len(hits)] += 1
            if len(hits) <= k:
                bit = 1 << len(candidates)
                candidates.append((x, y))
                for i in hits:
                    avoid[i] |= bit
    assert counts == [0, 1, 12, 178, 1267, 6031, 425878]

    def compatible(i, j):
        x = candidates[i][0]
        for a in candidates[j]:
            z = x ^ a
            if ((z | (z >> N)) & mask).bit_count() < D:
                return False
        return True

    def clique(ids, need):
        if need == 0:
            return True
        while len(ids) >= need:
            i = ids.pop()
            if clique([j for j in ids if compatible(i, j)], need-1):
                return True
        return False

    # A bit in keep[i] permits retaining selected pair i.
    all_bits = (1 << len(candidates)) - 1
    keep = [all_bits ^ s for s in avoid]
    suffix = [all_bits]*(M+1)
    for i in reversed(range(M)):
        suffix[i] = suffix[i+1] & keep[i]
    visited, tests = [0]*(k+1), [0]*(k+1)

    def visit(start, removed, bits):
        visited[removed] += 1
        pool = bits & suffix[start]
        if pool.bit_count() > removed:
            tests[removed] += 1
            ids = []
            while pool:
                bit = pool & -pool
                ids.append(bit.bit_length()-1)
                pool ^= bit
            assert not clique(ids, removed+1)
        if removed < k:
            for i in range(start, M):
                visit(i+1, removed+1, bits)
                bits &= keep[i]

    visit(0, 0, all_bits)
    assert visited == [comb(M, i) for i in range(k+1)]
    return dict(conflicts=counts, deletion_sets=visited, clique_tests=tests)


COEFF = {
    (0, 0, 2): 36,
    (0, 0, 3): 7,
    (0, 1, 0): 840,
    (0, 1, 1): 360,
    (0, 1, 2): 78,
    (0, 2, 0): 80,
    (0, 2, 1): 464,
    (1, 0, 0): 2448,
    (1, 0, 1): 513,
    (1, 0, 2): 69,
    (1, 1, 0): 5200,
    (1, 1, 1): 784,
    (1, 2, 0): 4176,
    (2, 0, 1): 320,
    (2, 1, 0): 2880,
    (0, 3, 0, 0): 34560,
    (1, 2, 0, 0): 1152,
    (2, 1, 0, 0): 11520,
    (3, 0, 0, 0): 34560,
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
    assert m == 276 and len(COEFF) == 19
    assert sum(len(z) == 4 for z in COEFF) == 4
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
    assert len(allowed) == 63
    assert diag == 3641040
    assert off == 12240
    assert floor == 1937779200
    assert gap == 3836160 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    words, own, pairs = lower()
    cert = upper_bound()
    hi = (cert['excluded'] - 1) // 2
    assert M <= hi == 137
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
