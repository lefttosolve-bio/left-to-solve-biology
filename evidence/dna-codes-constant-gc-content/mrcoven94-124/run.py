"""Exact GC,RC certificate for length 12, distance 5 and GC weight 6."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import defaultdict
from functools import cache
from itertools import combinations
from math import comb, perm

N, D, W, M = 12, 5, 6, 2046
COMP = str.maketrans('ATCG', 'TAGC')
A = (0, 157, 98, 195, 0, 212, 46, 201, 0, 70, 142, 248)
B = (1, 2, 4, 8, 16, 32, 64, 79, 128, 179, 23, 43)
SHIFT = 340
REMOVE = {
    'AAAACCCCTAGC', 'AAAAGGCGCGAA', 'AAATCCGCGGAA', 'AAATGGGGAAGC',
    'AACAGGCCGATA', 'AACCAATAGGCC', 'AACCACGAGCTA', 'AACCCGCCATAA',
    'AACCTGACGCTT', 'AACGGCGGTTAA', 'AACGTGCTCCTA', 'AACGTTATCGCC',
    'AACTCCGGCATA', 'AAGACGGGGAAA', 'AAGCGGGGATTA', 'AAGCTAATGGGC',
    'AAGCTCCTGCAA', 'AAGGAGGACCAA', 'AAGGATTACGGC', 'AAGGCCCCTTTA',
    'AAGTGCCCCAAA', 'AATACGGCCGTA', 'AATAGCGGTACC', 'AATCGGGCTCAA',
    'AATGCCCGACAA', 'AATTCGCCAACC', 'AATTGCCGGGTA', 'ACGTTAGCTCTC',
    'AGAGCCTTAGCA', 'AGTGGCAAAGGA', 'ATAACCCCCCAA', 'ATAAGGCGTTGC',
    'ATATCCGCATGC', 'ATATGGGGGCAA', 'ATCCGCCGAAAA', 'ATCCTGGTGGTA',
    'ATCCTTTTGCCC', 'ATCGAAAACCCC', 'ATCGACCACGTA', 'ATCGCGGCTAAA',
    'ATGCAGCAGGAA', 'ATGCATAAGCGC', 'ATGCCCGCAATA', 'ATGGGGCGTATA',
    'ATGGTATTCCGC', 'ATGGTCGTCGAA', 'ATTACGGCTTCC', 'ATTAGCGGCCTA',
    'ATTCCCGGTGAA', 'ATTGGGCCAGAA', 'ATTTCGCCGCTA', 'ATTTGCCGATCC',
    'CAGTAACGCTAC', 'CCAAAAAACCGC', 'CCAACGGCTATA', 'CCAACTTCTTCC',
    'CCATGAAGATCC', 'CCATGCCGAATA', 'CCATTTTTGCGC', 'CCCCATAAGGAA',
    'CCCCTAATAAGC', 'CCCGATTATAGC', 'CCCGTATTCGAA', 'CCGATATAGTGC',
    'CCGCAATAAACC', 'CCGCTTTTGGTA', 'CCGGAAAACGTA', 'CCGGTTATTACC',
    'CCGTATATCTGC', 'CCTAGGCGTAAA', 'CCTAGTAGTTGC', 'CCTATATTCCCC',
    'CCTTCATCATGC', 'CCTTCCGCAAAA', 'CGAACTCTTACG', 'CGAAGATGTACC',
    'CGAAGCGGTTTA', 'CGAATTATCGGC', 'CGACATATTCCC', 'CGAGTATAACCC',
    'CGATAATAGGGC', 'CGATCGCCATTA', 'CGATCTACAACC', 'CGCCATAAATGC',
    'CGCCTAATGCAA', 'CGCGATTACCAA', 'CGCGTATTTTGC', 'CGGAATTTGAGC',
    'CGGCAATAGCTA', 'CGGCTTTTATCC', 'CGGGAAAATTCC', 'CGGGTTATCCTA',
    'CGGTTAAACAGC', 'CGTAATTACGCC', 'CGTACAACTAGC', 'CGTACCCCTTAA',
    'CGTCTTTATCGC', 'CGTGAAATACGC', 'CGTTGGGGATAA', 'CGTTGTTGAAGC',
    'CGTTTAATGGCC', 'CTCAAGAGACTC', 'CTTGCCTTGACA', 'GCATCTCTAAGC',
}
ADD = {
    'AAACCGGCGTAA', 'AAAGGCCGTTGT', 'AAATCGGCTACG', 'AACAGGGTCCTT',
    'AACCACAAGCAC', 'AACCAGCCAGAT', 'AACCCGAGCATT', 'AACCGCGGTTTA',
    'AACCTATTCGGG', 'AACGCGCCATTA', 'AACGGTATGCGT', 'AACGTCGGTGAT',
    'AACGTGTTCCAC', 'AACTCCCAGCTT', 'AACTGGCCGAAA', 'AAGACGCACCAT',
    'AAGAGCCCCATA', 'AAGAGGGGTCAA', 'AAGCAAAACGCG', 'AAGCTCTTGCTC',
    'AAGGAGAACCTC', 'AAGGCTTAGCCT', 'AAGTCCCCACAA', 'AAGTCGGGGATA',
    'AAGTGCGTGCAT', 'AATAGCGGACGT', 'AATCCCGGAGAA', 'AATCGGCGATCT',
    'AATGCCGCTTCT', 'AATTGGCGTAGG', 'ACAAGGTGTACC', 'ACATCCACAACC',
    'ACCCTTTGCGAT', 'ACTACGACTAGC', 'ACTTGCTGAAGC', 'AGAACCTCTTCC',
    'AGAGTTTTGGCG', 'AGATGGAGATCC', 'AGCCAATCCCAT', 'AGTACCCCCAAT',
    'AGTAGCAGTTGC', 'AGTGATAAGGGG', 'AGTTCGTCATGC', 'ATAACGCCACTG',
    'ATATCCGCCGAA', 'ATATGCGGTTCG', 'ATCAGGCGAATC', 'ATCCATTACCGG',
    'ATCCTCCGACAT', 'ATCCTGATGGAC', 'ATCGACTACGAC', 'ATCGAGGCTCAT',
    'ATGCAGTAGGTC', 'ATGCCGCCTAAT', 'ATGCTTATCCCG', 'ATGGTCATCGTC',
    'ATTCGGGCACAA', 'ATTGCCCGTCAA', 'ATTGCCGCGATA', 'ATTTCCCCTTGG',
    'CAAAGCGTAAGG', 'CACCAATAACCG', 'CACCTAGTGGTA', 'CACGATCACGTA',
    'CAGCAACAGGAA', 'CAGGATTATCGG', 'CAGGTTGTCGAA', 'CATACCCAAACG',
    'CCAACAAACAGG', 'CCAACTCCTTGA', 'CCACTATGATCG', 'CCAGATACTTCG',
    'CCATGAGGATGA', 'CCATGTTTGAGG', 'CCATTCCGTTAG', 'CCCCATAATTGC',
    'CCCTTTATGCAG', 'CCGAATTTCAGC', 'CCGGTATTAAGG', 'CCGTTAAAGAGC',
    'CCGTTATTTCCC', 'CCTAGATTCACG', 'CCTAGTGGTTCA', 'CCTTCACCATCA',
    'CGAAAATAGGCC', 'CGAAGACGTAGA', 'CGAATTCAACCG', 'CGACATTCAACG',
    'CGACTATAACGC', 'CGAGATATTCGC', 'CGAGTAAGTACG', 'CGATAGCCTAAG',
    'CGATATAACGCG', 'CGATCTGCAAGA', 'CGCATTTTCGAG', 'CGCTAAAAAGGC',
    'CGGCAATACAAG', 'CGTACAGCTACA', 'CGTCAAATACCC', 'CGTCATTAGAGC',
    'CGTGTAATCAGC', 'CGTGTTTATCCC', 'CGTTGTCGAACA', 'CTCCATGAGCTA',
    'CTCGTACTCCTA', 'CTGCTTCTGCAA', 'CTGGAAGACCAA', 'GAAAGCCTATCC',
    'GACGTTTTTGGC', 'GAGCTATTAGCC', 'GAGGATAATGCC', 'GATACCGAATGC',
    'GCAACATACTCC', 'GCAAGGCGATTA', 'GCACTAAGAAGC', 'GCAGATTCTAGC',
    'GCATGTATGTCC', 'GCATTATTCGGC', 'GCATTTCATCGC', 'GCCGAAAAGCAA',
    'GCGGTATTGCTA', 'GCTACGGCATAA', 'GCTCAATCAACC', 'GCTGTTAGTACC',
    'GCTTACCCTAAC', 'GGAACCCCAATA', 'GGAAGTTTCACC', 'GGATCAAAGACC',
    'GGCGTTATGGAA', 'GGGGATTAGGTA', 'GGGTTAATGCAC', 'GGTAGCGGAAAA',
    'GGTTTGCGTTAC', 'TAACCGCCAACA', 'TACAGGCTCGAA', 'TACCAGGCACTA',
    'TACGGTTTGGCA', 'TACGTCCGTCTA', 'TACTCCGAGGAA', 'TAGCTGCGACAA',
    'TAGGACGCTCAA', 'TAGGCTAAGGGA', 'TATGCCCCTAGA', 'TCATGCGGGAAA',
    'TCGCATTCCCAA', 'TGAAGCCGCTAA', 'TGGCTATGCGAA', 'TTAACGCCGGAA',
    'TTCACCCACCAA', 'TTCTGGGTGCAA',
}



def rc(x):
    return x[::-1].translate(COMP)


def display(g, t):
    def letter(i):
        return "ATCG"[2*((g >> i) & 1) + ((t >> i) & 1)]
    left = ''.join(letter(i) for i in range(0, N, 2))
    right = ''.join(letter(i) for i in range(1, N, 2))
    return left + rc(right)


def sums(columns):
    values = [0]
    for c in columns:
        values += [x ^ c for x in values]
    return values


def construct():
    groups = defaultdict(list)
    for t, z in enumerate(sums(B)):
        groups[z].append(t ^ SHIFT)
    assert len(groups) == 256 and all(len(v) == 16 for v in groups.values())
    seed = set()
    for g, z in enumerate(sums(A)):
        if g.bit_count() == W and all((g & m).bit_count() % 2 == 0
                                      for m in (15, 240, 3840)):
            seed.update(display(g, t) for t in groups[z])
    assert len(seed) == 4032 and set(map(rc, seed)) == seed
    assert sum(x == rc(x) for x in seed) == 32
    reps = {x for x in seed if x < rc(x)}
    assert len(reps) == 2000 and REMOVE <= reps and ADD.isdisjoint(reps)
    return sorted((reps - REMOVE) | ADD)


def pack(word):
    g = sum(1 << i for i, x in enumerate(word) if x in 'GC')
    t = sum(1 << i for i, x in enumerate(word) if x in 'TG')
    return g | (t << N)


def distance(x, y):
    u = x ^ y
    return ((u | (u >> N)) & 4095).bit_count()


def lower():
    words = construct()
    mates = list(map(rc, words))
    doubled = words + mates
    assert len(words) == M and len(set(doubled)) == 2*M
    for word in doubled:
        assert len(word) == N and set(word) <= set('ACGT')
        assert word.count('G') + word.count('C') == W and rc(rc(word)) == word
    own, hist = [0]*(N+1), [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        assert x < y
        d = sum(a != b for a, b in zip(x, y, strict=True))
        assert d >= D
        own[d] += 1
    packed = list(map(pack, doubled))
    assert len(set(packed)) == 2*M
    for i, x in enumerate(packed):
        for y in packed[:i]:
            u = x ^ y
            d = ((u | (u >> N)) & 4095).bit_count()
            assert D <= d <= N
            hist[d] += 1
    assert sum(hist) == comb(2*M, 2) and hist[D] and sum(own) == M
    return words, own, hist, list(zip(packed[:M], packed[M:], strict=True))


def small_neighborhoods(pairs):
    # Bit t represents the low mask t at the current class mask g.
    full = (1 << 4096) - 1
    left, right = [], []
    for u in range(64):
        for v in range(64):
            row = [0]*5
            for i in range(64):
                d = ((i ^ v) & ~u).bit_count()
                if d <= 4:
                    row[d] |= 1 << i
            left.append([x * (full // ((1 << 64)-1)) for x in row])
            acc = 0
            r = []
            for x in row:
                while x:
                    bit = x & -x
                    acc |= ((1 << 64)-1) << (64*(bit.bit_length()-1))
                    x -= bit
                r.append(acc)
            right.append(r)

    def hits(g, x):
        u = (g ^ x) & 4095
        d = u.bit_count()
        if d > 4:
            return 0
        a = left[((u & 63) << 6) | ((x >> 12) & 63)]
        b = right[(u & 4032) | (x >> 18)]
        if d == 4:
            return a[0] & b[0]
        if d == 2:
            return (a[0] & b[2]) | (a[1] & b[1]) | (a[2] & b[0])
        assert d == 0
        return (a[0] & b[4]) | (a[1] & b[3]) | (a[2] & b[2]) | (a[3] & b[1]) | (a[4] & b[0])

    def reverse(x):
        return int(format(x, '012b')[::-1], 2)

    selected = {x for pair in pairs for x in pair}
    outside = defaultdict(list)
    for g in range(4096):
        if g.bit_count() != W or g > reverse(g):
            continue
        one = two = four = 0
        for x, y in pairs:
            inc = hits(g, x) | hits(g, y)
            if inc:
                carry = one & inc
                four |= two & carry
                two ^= carry
                one ^= inc
        remaining = full ^ four
        while remaining:
            bit = remaining & -remaining
            remaining ^= bit
            t = bit.bit_length()-1
            x = g | (t << N)
            y = reverse(g) | ((4095 ^ reverse(t)) << N)
            if (g == reverse(g) and x >= y) or x in selected or distance(x, y) < D:
                continue
            neighbors = tuple(i for i, (a, b) in enumerate(pairs)
                              if min(distance(x, a), distance(x, b)) < D)
            assert 1 <= len(neighbors) <= 3
            assert len(neighbors) == int(bool(one & bit)) + 2*int(bool(two & bit))
            outside[neighbors].append((x, y))
    return outside


def exchanges(pairs):
    outside = small_neighborhoods(pairs)
    # For a connected union of size three we need a triple or two overlapping edges.
    unions = set(outside)
    adj = defaultdict(set)
    for v in outside:
        if len(v) == 2:
            i, j = v
            adj[i].add(j)
            adj[j].add(i)
    for i, neighbors in adj.items():
        for j, k in combinations(neighbors, 2):
            unions.add(tuple(sorted((i, j, k))))
    degrees, counts, maxima = [0]*4, [0]*4, [0]*4
    for v in unions:
        k = len(v)
        degrees[k] += len(outside.get(v, ()))
        counts[k] += 1
        freed = [p for size in range(1, k+1) for sub in combinations(v, size)
                 for p in outside.get(sub, ())]
        maxima[k] = max(maxima[k], len(freed))
        for subset in combinations(freed, k+1):
            assert any(min(distance(a, b), distance(a, c)) < D
                       for (a, _), (b, c) in combinations(subset, 2))
    return dict(degrees=degrees, connected=counts, max_freed=maxima)


COEFF = {
    (0, 0, 2): 1923622435622,
    (0, 0, 3): 399020855175,
    (0, 0, 4): 62279060313,
    (0, 0, 5): 10528681377,
    (0, 0, 6): 2849557174,
    (1, 0, 0): 195171786471383,
    (1, 0, 1): 71532206179226,
    (1, 0, 2): 13554744282882,
    (1, 0, 3): 2036306884425,
    (1, 0, 4): 310312123963,
    (1, 0, 5): 67121815714,
    (1, 1, 0): 328063979508464,
    (1, 1, 1): 75341775200224,
    (1, 1, 2): 10683084121210,
    (1, 1, 3): 1276456062537,
    (1, 1, 4): 143111645272,
    (1, 1, 5): 12730494082,
    (2, 0, 0): 409909040163435,
    (2, 0, 1): 105495700976759,
    (2, 0, 2): 15964375063509,
    (2, 0, 3): 1772305266807,
    (2, 1, 0): 957333586786402,
    (2, 1, 1): 186268342785505,
    (2, 1, 2): 21749328461531,
    (2, 1, 3): 1925248959512,
    (2, 2, 0): 566268368872109,
    (2, 2, 1): 82580803793849,
    (2, 2, 2): 5243225637705,
    (3, 0, 0): 519167553192651,
    (3, 0, 1): 116182681876633,
    (3, 0, 2): 14624349547140,
    (3, 1, 0): 1032751375394578,
    (3, 1, 1): 153072377947283,
    (3, 1, 2): 9580556281416,
    (3, 2, 0): 1064483725963841,
    (3, 2, 1): 87560450102907,
    (3, 2, 3): 7678879862158,
    (3, 3, 0): 456238232234367,
    (3, 3, 2): 3113418237932,
    (3, 3, 3): 15786702466665,
    (4, 0, 0): 272872305407276,
    (4, 0, 1): 40796634883635,
    (4, 1, 0): 688067871818973,
    (4, 2, 0): 740113183291669,
    (4, 2, 2): 83385689789535,
    (4, 3, 0): 840733196723399,
    (4, 3, 2): 106429195260456,
    (4, 4, 0): 703257010257874,
    (4, 4, 1): 17508005343816,
    (5, 1, 0): 180414263502579,
    (5, 2, 0): 238932778809723,
    (5, 3, 0): 1306525563139336,
    (5, 4, 0): 3383192616491431,
    (5, 5, 0): 3222520330492531,
    (6, 0, 0): 4010903191439958,
    (6, 5, 0): 19020582564361300,
    (6, 6, 0): 14624784970173130,
    (4, 2, 0, 0): 12338818260186708,
    (5, 0, 0, 0): 35426455658782220,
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
    m = 14466
    assert len(COEFF) == 59 and sum(len(z) == 4 for z in COEFF) == 2
    for z, weight in COEFF.items():
        assert all(type(x) is int and x >= 0 for x in (*z, weight))
        assert weight > 0 and sum(z) > 0 and len(z) in (3, 4)
        a, b, *rest = z
        assert a <= W and b <= N-W
        if len(rest) == 1:
            assert rest[0] <= min(W-a, N-W-b)
        else:
            assert rest == [0, 0]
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
    assert len(allowed) == 118
    assert diag == 20000000000000274890
    assert off == 151736215120102
    assert floor == 321073319031824496260880
    assert gap == 2411319950743331760 and gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    words, own, hist, pairs = lower()
    exchange = exchanges(pairs)
    cert = upper_bound()
    hi = (cert['excluded'] - 1) // 2
    assert M <= hi == 7232
    result = dict(table='GC,RC', n=N, d=D, w=W, size=M, words=words,
                  self_distances=own, unordered_distances=hist,
                  exchanges=exchange, upper_bound=hi, upper_certificate=cert)
    first = json.dumps(result, separators=(',', ':'))
    last = json.dumps({'interval': [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == '__main__':
    main()
