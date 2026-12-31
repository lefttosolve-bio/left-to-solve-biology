"""A single GC,RC cell. Run with python -I run.py."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N, D, W, M = 9, 4, 4, 356
LIMIT = 1398
COMP = str.maketrans("ACGT", "TGCA")
SEEDS = """
AAAACCCTG AAAAGCACC AAACACGAG AAACAGCGT AAACCAGCT AAACGACAC AAAGACTGC AAAGCTGGA
AAAGGGTCT AAAGTGGTG AAATCGAGG AACAAGGCT AACACTAGC AACCAGATG AACCCGTAT AACCGAACA
AACCTCCAA AACGAACGA AACGCTCTT AACGGATAG AACGTTGAC AACTCCGTA AACTGTGGT AACTTGTCG
AAGAAGCTC AAGACGTGA AAGATTGGG AAGCATTCG AAGCTAGTC AAGGAGGAA AAGGCTAAG AAGGTGAGT
AAGGTTCCA AAGTCAACC AAGTCCCAT AAGTGCAGA AAGTGGTAC AAGTGTCTG AATACGGAG AATAGACGG
AATCATGGC AATCCGCTA AATCTCTGG AATGACACG AATGCTTCC AATGGGATC AATTGGGCA AATTTGCGC
ACAAACGGT ACAAGGATG ACACAATGG ACACCTAGT ACACTCACA ACAGATCTG ACAGCATAC ACAGGAGTA
ACAGTGCAT ACATAGGTC ACATCCTGA ACATTTGCG ACCAATGAG ACCAGAAAC ACCATACCA ACCGAGTTA
ACCTACTCT ACGAAAACG ACGACTTCT ACGATATGC ACGCATGTA ACGGACAAT ACGGTTATC ACGTCACTA
ACGTGAGAT ACGTTCTAG ACTACTCGA ACTATCGTG ACTCCAAAG ACTCTAGGA ACTGAAAGC ACTGCCATA
ACTGTATCG ACTTAGCAG ACTTCGACT ACTTCTGAC ACTTGCTTC ACTTGTAGG AGAAATGCC AGAACGGTA
AGAATGTGG AGAGAGAGA AGAGCAATG AGAGTCCTA AGATAACCG AGATCTCTC AGATGATGC AGATGCAAG
AGATTGACC AGCAACTTG AGCACCAAT AGCCATTGA AGCGAAACT AGCGGTATA AGCGTATTC AGCTAAGAC
AGCTTTCAG AGGAAAGGA AGGACATAG AGGATGGAT AGGCAACAT AGGCGATTA AGGCTTTAC AGGTACATC
AGGTGTACT AGGTTAAGG AGTAGAGTC AGTAGTTCG AGTATCAGC AGTCAGTTC AGTCTACTG AGTGATCAC
AGTGGCTAT AGTGTGAAG ATAACAGGG ATAACGCAC ATACTTCGG ATAGGCTTG ATAGGTAGC ATATTCGGC
ATCAAGTGC ATCATGCTG ATCCCTTTG ATCGGGAAT ATCGTTACG ATCTACAGG ATCTCGATC ATCTGAGTG
ATCTGTTCC ATGAACCAG ATGACCTTC ATGAGTGAC ATGCAGAAC ATGCTCATG ATGGAATCC ATGGTAGAG
ATGTATCGC ATTATGGCC ATTCAAGCG ATTCCATGC ATTCGGTAG ATTCGTCTC ATTGACGTC ATTTCTCCG
CAAAAGAGC CAACCTATG CAACTCAAC CAAGAATCG CAATCGTTC CAATGTTGG CACAAACAC CACACTTAG
CAGAACATG CAGCTATAG CAGTTTAGC CATACTGTC CATCAAAGG CATGTATGC CATTACCTC CATTATGCG
CATTCCAAG CCAATAACC CCATAAGAG CCCTAATTC CCTCATATC CCTGATTAG CCTTTTTCC CGAAATCAG
CGGAATTTC CGTTCAATC CGTTGATAG CTAGTAGTC CTCAAGAAG CTCTTTCTC CTGTGTAAG CTTCTCTTC
""".split()


def rc(word):
    return word[::-1].translate(COMP)


def lower():
    words = []
    assert len(SEEDS) == 184
    for x in SEEDS:
        orbit = {x, x[::-1], x.translate(COMP), rc(x)}
        assert x == min(orbit) and len(orbit) in (2, 4)
        words.extend(y for y in orbit if y < rc(y))
    words.sort()
    assert len(words) == M
    mates = [rc(x) for x in words]
    full = words + mates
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
    assert sum(own) == M and sum(pairs) == comb(2*M, 2) and pairs[D]
    return words, own, pairs


def indices(bits):
    while bits:
        bit = bits & -bits
        yield bit.bit_length()-1
        bits ^= bit


def exchanges(words):
    # Check connected unions of neighborhoods of outside mate pairs.
    k = 7
    mask = (1 << N) - 1
    rev = [int(format(i, '09b')[::-1], 2) for i in range(mask+1)]
    def pack(s):
        return sum(('ATCG'.index(c) & 1) << i for i, c in enumerate(s)) | sum(
            (c in 'GC') << (N+i) for i, c in enumerate(s))

    selected = [(pack(s), pack(rc(s))) for s in words]
    old = {min(x, y) for x, y in selected}
    assert len(old) == M
    buckets = {}
    incident = [[] for _ in words]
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
                h = sum(1 << i for i in hits)
                assert h
                if h not in buckets:
                    buckets[h] = 0
                    for i in hits:
                        incident[i].append(h)
                buckets[h] |= bit
    assert counts == [0, 2, 16, 148, 214, 1024, 2338, 4452, 22458]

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

    seen = set(buckets)
    todo = list(seen)
    unions, tests = [0]*(k+1), [0]*(k+1)
    while todo:
        h = todo.pop()
        size = h.bit_count()
        unions[size] += 1
        if size < k:
            for i in indices(h):
                for g in incident[i]:
                    z = h | g
                    if z.bit_count() <= k and z not in seen:
                        seen.add(z)
                        todo.append(z)
        pool = 0
        t = h
        while t:
            pool |= buckets.get(t, 0)
            t = (t-1) & h
        if pool.bit_count() > size:
            tests[size] += 1
            assert not clique(list(indices(pool)), size+1)
    assert unions == [0, 2, 16, 110, 365, 1580, 5344, 20776]
    assert tests == [0, 0, 0, 0, 0, 32, 172, 514]
    return dict(conflicts=counts, connected_unions=unions, clique_tests=tests)


COEFF = {
    (0, 1, 0): 137359733472,
    (0, 1, 1): 43737696198,
    (0, 1, 2): 9990414540,
    (0, 1, 3): 2587912467,
    (0, 1, 4): 1066773078,
    (0, 2, 0): 140204461680,
    (0, 2, 1): 37387856448,
    (0, 2, 2): 5452395732,
    (0, 3, 0): 196286246352,
    (0, 3, 1): 81785935980,
    (0, 3, 2): 32714374392,
    (1, 0, 0): 234605412630,
    (1, 0, 1): 70288492806,
    (1, 0, 2): 14604631425,
    (1, 0, 3): 3549325241,
    (1, 1, 0): 329175692640,
    (1, 1, 1): 87780184704,
    (1, 1, 2): 12801276936,
    (1, 2, 0): 372659395248,
    (1, 2, 1): 103516498680,
    (1, 2, 2): 15527474802,
    (1, 3, 0): 248439596832,
    (1, 3, 1): 62109899208,
    (2, 0, 0): 287859402000,
    (2, 0, 1): 73150153920,
    (2, 0, 2): 1185303420,
    (2, 1, 0): 403003162800,
    (2, 1, 1): 100750790700,
    (2, 2, 0): 307230646464,
    (2, 2, 1): 76807661616,
    (2, 3, 0): 9482427360,
    (2, 3, 1): 7111820520,
    (2, 3, 2): 4741213680,
    (2, 4, 1): 384038308080,
    (3, 0, 0): 113789128320,
    (3, 1, 0): 220466436120,
    (3, 3, 1): 384038308080,
    (3, 4, 1): 768076616160,
    (3, 5, 0): 391150128600,
    (4, 3, 0): 739629334080,
    (0, 3, 0, 2): 417226803840,
    (0, 4, 0, 0): 6144612929280,
    (1, 3, 0, 1): 1175820992640,
    (3, 1, 0, 0): 2617149951360,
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
    assert m == 1398 and len(COEFF) == 44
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
    assert len(allowed) == 57
    assert diag == 567238804675200
    assert off == 0
    assert floor == 793129340963957760
    assert gap == 129492028028160 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    words, own, pairs = lower()
    cert = upper_bound()
    hi = (cert['excluded'] - 1) // 2
    assert M <= hi == 698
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
