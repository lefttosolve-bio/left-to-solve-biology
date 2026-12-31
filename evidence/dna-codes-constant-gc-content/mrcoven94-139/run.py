"""Exact certificates for A_4^{GC,RC}(11,5,5)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import defaultdict
from functools import cache
from itertools import combinations
from math import comb, perm

N, D, W, M = 11, 5, 5, 750
COMP = str.maketrans('ACGT', 'TGCA')
G = (1, 6, 26, 104, 419, 330, 573, 244, 976, 832, 256)
S = (2, 11, 47, 212, 753, 655, 299, 88, 688, 704, 768)
EXTRA = """
CGGGACTTTAA GCCGTGTATAA GGCTGGTATTT CCGACGATAAA GCTCCGATTTA CACCGGATTAA TGCGCGTTTAT
CGGTTGCTTAT GCCTACCATAT GGTCTCGTTAA GAGCTGGATTA TCCCTGGTAAA GCTTGGCTAAA TGCTGCCTTAA
ACGTCGCATAA GAAGCGCTTAA AGACGGGTTAT AACGGGCAAAA CGCAAGTCAAA CCTGTGAGAAT GGACAGTCTTA
GACCACTGTAA CTGCTGTCTAA AGCGTCAGTAT GCAACGTCTAT CGTTGGAGATA GATCGGTCAAT CTAGCGAGTTA
GATGGCACTTA AGTCCCTCTTT AAGCCGTGTAT TTCGGGACATA GGATTGGCAAA GACATGCGTAT AGCTAGGGTAA
GTTGAGGCTAA ACTCTGCCTAT ATGGTGGGAAA GATTCGGCTTT TCATCGGGAAT AGTAGGCCTTA TTCACGCCTAA
TATGGGGGTAT GGCATCTTCAT GGCTTGATGTA CGAGTGATCAA CACCTGTAGAT ACGCTGTTCTT GGTACGTAGAA
GAGTCGATCAT GAGACCTTGTA TCCTCGAAGTT AGGAGGTTCAA CATCCCTTCAA GTACGGTACAA TGTCGGTTGTA
ATCCCGTTGAA GCTTTGGACAT GTGATGCTGAA TGCATGCACTA CTTCTGCTCTA AGACTGCAGAA AACGTGGTCAT
CATAGGCTCAT TGTTCGGTCAA TAGACGCAGAT AATCCGCACTT CGTTTGTCCTT GTCTAGTCCAT CAGATGAGGTA
ACCTTCTCGTT GATCTGAGCAA AGTGAGTGCAT TTCGTGTGCTT CAATCGTCGAA ACTTCGTGCTA TACTGGTGCAA
ATGTCCTCCAA AAAGGGTGGTA GATTAGCGGTA AGTTTCCGCAA TCATAGCCCAA AAGTTGCCCTA AAAACGGGCAA
GCCTTGTTAGT CGGAAGAATCA GGTCAGAAAGA GAGGAGTTTGT AGGCTGATTGA CGATGGTTTGA GTGTCGTTTCA
ACGTGCTTAGA CTTGCGTTAGA AGAGCGTATCA AACCCGATACT AACGCCTTTGA GGTTTGCATCA GAGATGGTACT
GAGTTCCTTGA CTCTAGCATGA AGGTAGCTACA CATCTGGTTGT TGTGAGCTTGA ACAGTCCATGA ATCGTGCTTCA
CTTAGGGTTCA TCTTCGCTTCT AACTGGCTTGT GACTAGACTCA AGCATGTCTCT TCGTAGAGAGA CAAGAGACAGA
TGACTGTCAGT TACGTGAGTGA GATAGGTGTGA CTAACCTCTGA AGTTCGAGTGT AAGACGTCAGA TATCCGTCTCA
CAAATGCCTCA ACTATGCGAGA ATGTTGGCTGT TTTGTGGCACT AAACAGCGTGA TATTGGGCAGA GCTAAGTTCCA
CACATGTTCGA TGCTAGATCGT GAAGTCATCGT GAACTGTTGCA AGACACTTCGA TTGGTGATGGT AACCAGTACCA
CATTCGAACCA ACATCGATGGA ATCACGTACGT AATCGCTTGCT AATGGGATCGA GAATAGGTCGA AGAATGCTCGT
TCTTAGGAGCA ATTCAGCTGGT TAAGTGGACCA AATTCCGTCGT AATACGCTGCA GATATGACGGT GATTTCTCCCA
AGTTAGTCGGA TTCTTGTCGCA TATCAGAGGCT ATAGTGTCCGA AAATGGTCCCT GGGATGTTTTG GGGTTCATAAC
CCCTAGAAAAC CGTCTGTTAAG CAGGTGAATAC ACCCTCTTTAG TGGCAGTATAG GACACGTTAAC AGCTGGATAAG
CAACCGTTTTC ACTCCGTAAAC ATGGCGATTAG GCAATGCAAAC GTCTTGGTTAG ACCAAGCTTAC CTAGTGGTATG
CTACTCCTTAC GATCAGCATAC AGTGTGGATAG AAGGTCGTTTG AAGCTGCTAAC CAATGGGTAAC ACTTGGGATTC
TACTCGGATAC TTTCGGCTTAG GCTTAGTGTAG ACGTTGTCAAG CTTCAGACTTC AGACAGAGAAC AACGAGTCTAG
ACATCCTGTAC TGTTGGTCTAC ATCTCGTCTTC AATCGGAGTTG CTTTTGCCAAC AGATTGCGTTC AACATGGCATG
AACTTCCCTAC AATTCGCGAAG GGATAGTTGAC GACAAGAACAG AGCTTGTACAC CAACAGAAGTG ACTCAGATCAG
GATTGGTTCTG AGTTCCTTGAG AAGTCGTAGTG TATGCGTACAG GTTTACCTCAG CAATTGCACAG ACTTTGCTGTG
TACTAGCTGAG AAAGAGCTCTG TTTCTGGAGAC TATAGGGAGTG ATATCGCTCAC CATAAGTGGAC TGTTTGAGGAG
TAGATGTCCAC AATCTGTCGTC ATTAGGTCGAG AATAACCCGTG AATTAGGCCAC CGTATGTATGC CAGTTGATAGG
ACCTTGAATCG GATGTGATTCG GATCTCTTAGC TCAGTGAAAGG AGTCAGTTTCC TTCCTGTTTGC CAAACGTAACG
ACTACGTTTGG TACAGGTTTCG AAACGGTTAGG GATAAGCTAGG CTATTGGATCC AGTATCCTTCG AGTTTGGTAGC
AAGATGCATGG AAATCGGTTCG GAATTGTCTGC AGAAAGACTGG AACTAGTGAGC TTATCGTGTGG AATTGCTCTGG
AATAGGACACC ATTTAGCCTCG CAATACTTGGG ACTTACTACCG ATGTAGTTCGG AAACTGAACGC TATTCGTTGGC
AATATGTGCCG
""".split()


def rc(word):
    return word[::-1].translate(COMP)


def masks(columns):
    values = [0]
    for c in columns:
        values += [v ^ c for v in values]
    return values


def pack(x):
    return sum(((c in 'CG') + 2048*(c in 'TG')) << i for i, c in enumerate(x))


def lower():
    # On positions 6 through 10 the sign convention is reversed.
    def decode(g, s):
        s ^= 1984
        return ''.join('ACTG'[((g >> i) & 1) + 2*((s >> i) & 1)] for i in range(N))

    signs = defaultdict(list)
    for s, value in enumerate(masks(S)):
        signs[value].append(s)
    core, candidates = set(), set()
    for g, value in enumerate(masks(G)):
        if g.bit_count() != W:
            continue
        for s in signs[value ^ 15]:
            x = decode(g, s)
            if g & 32:
                candidates.add(x)
            else:
                core.add(x)
    assert len(core) == 1008 and all(rc(x) in core for x in core)
    assert len(candidates) == 840 and len(EXTRA) == 246
    assert set(EXTRA) <= candidates
    words = sorted([x for x in core if x < rc(x)] + [min(x, rc(x)) for x in EXTRA])
    assert len(words) == M
    full = words + list(map(rc, words))
    assert len(set(full)) == 2*M
    pairs, own = [0]*(N+1), [0]*(N+1)
    packed = list(map(pack, full))
    for i, x in enumerate(full):
        assert len(x) == N and set(x) <= set('ACGT')
        assert x.count('C') + x.count('G') == W and rc(rc(x)) == x
        for j, y in enumerate(packed[:i]):
            z = packed[i] ^ y
            distance = ((z | (z >> N)) & 2047).bit_count()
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
    left, right = blocks(full, 0, 5), blocks(full, 5, 6)
    spread = [sum(((v >> i) & 1) << (2*i) for i in range(N)) for v in range(2048)]
    rev = [int(format(v, '011b')[::-1], 2) for v in range(2048)]

    def mate(x):
        return rev[x & 2047] | ((rev[x >> 11] ^ 2047) << 11)

    selected = set(map(pack, full))
    assert all(mate(pack(w)) == pack(rc(w)) for w in words)
    hist = [0]*(M+1)
    pool = []
    low = (1 << M)-1
    for g in range(2048):
        if g.bit_count() != W or g > rev[g]:
            continue
        for t in range(2048):
            x = g | (t << 11)
            y = mate(x)
            if (g == rev[g] and x >= y) or x in selected:
                continue
            if ((g ^ rev[g]) | (t ^ (y >> 11))).bit_count() < D:
                continue
            code = spread[g] | (spread[t] << 1)
            a, b = left[code & 1023], right[code >> 10]
            z = (a[0] & b[4]) | (a[1] & b[3]) | (a[2] & b[2]) | (a[3] & b[1]) | (a[4] & b[0])
            hit = (z & low) | (z >> M)
            n = hit.bit_count()
            hist[n] += 1
            if n <= k:
                pool.append((hit, x, y))
    assert hist[:9] == [0, 44, 62, 94, 391, 1257, 3718, 8814, 16392]
    pool.sort(key=lambda u: u[0].bit_count())

    def compatible(u, v):
        a, b = u[1] ^ v[1], u[1] ^ v[2]
        return (((a | (a >> 11)) & 2047).bit_count() >= D and
                ((b | (b >> 11)) & 2047).bit_count() >= D)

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
    (0, 0, 2): 105201956978208,
    (0, 0, 3): 18056013666176,
    (0, 0, 4): 1982267518504,
    (0, 1, 1): 1102012420396032,
    (0, 1, 2): 241256996905176,
    (0, 1, 3): 34564690926280,
    (0, 1, 4): 4846178786834,
    (0, 1, 5): 993373294998,
    (0, 2, 0): 6998842850175360,
    (0, 2, 1): 2080314278697600,
    (0, 2, 2): 277052822958888,
    (0, 2, 3): 23627466835232,
    (0, 3, 0): 12253124639624400,
    (0, 3, 1): 1729281967776720,
    (0, 4, 0): 20455081882945920,
    (1, 0, 0): 5509359442346688,
    (1, 0, 1): 2285271684700488,
    (1, 0, 2): 390354537328392,
    (1, 0, 3): 48255625898745,
    (1, 0, 4): 4581900443142,
    (1, 1, 0): 11565064450611840,
    (1, 1, 1): 3221869678806720,
    (1, 1, 2): 448286132975256,
    (1, 1, 3): 42653390170384,
    (1, 2, 0): 17270785272735360,
    (1, 2, 1): 3782608000907400,
    (1, 2, 2): 419056486302240,
    (1, 2, 3): 29675679315520,
    (1, 3, 0): 18732732545808000,
    (1, 3, 1): 2449238401797120,
    (1, 4, 0): 20455081882945920,
    (1, 5, 0): 2273928075901440,
    (2, 0, 0): 23808562308382320,
    (2, 0, 1): 5383952730370560,
    (2, 0, 2): 592683310960740,
    (2, 1, 0): 21452054165735760,
    (2, 1, 1): 4114189622694480,
    (2, 1, 2): 340701093559680,
    (2, 2, 0): 18732732545808000,
    (2, 2, 1): 2449238401797120,
    (2, 3, 0): 12030898341843360,
    (2, 3, 3): 426147539228040,
    (2, 4, 0): 16379814759104160,
    (2, 4, 2): 1018816780960440,
    (2, 5, 0): 17252997272864640,
    (3, 0, 0): 29499015583406880,
    (3, 0, 1): 2260983425115240,
    (3, 1, 0): 20987189157755520,
    (3, 1, 1): 133026818702400,
    (3, 2, 0): 18393933711767040,
    (3, 2, 2): 515287042794720,
    (3, 3, 0): 11999209522860000,
    (3, 3, 2): 2113968090021480,
    (3, 4, 0): 20455081882945920,
    (3, 5, 0): 32804255535488640,
    (4, 0, 0): 16613450566030080,
    (4, 3, 0): 3353467306855680,
    (4, 4, 0): 39145172367369600,
    (4, 5, 0): 77954812503966720,
    (4, 6, 0): 224698096806624000,
    (5, 0, 0): 75601300135737600,
    (5, 6, 0): 206236090937721600,
}
OCC = {
    (0, 4, 0, 1): 128296996549263360,
    (0, 5, 0, 0): 448533064745256960,
    (1, 0, 0, 6): 117682140664327680,
    (2, 3, 0, 0): 105933218251714560,
    (3, 1, 1, 0): 12883950440524800,
    (4, 0, 0, 0): 428334503764608000,
}
BALL = {
    (0, 4): 180506424454917120,
    (0, 6): 1971798563581056000,
    (3, 5): 2341849035294720,
    (4, 5): 5140243151769600,
    (4, 6): 122008346716354560,
    (5, 2): 373420482622709760,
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


def centers(r, j, t):
    # Keep the class mask. Count centers near y by the numbers of flips in x.
    y = 'G'*j + 'C'*(W-r-j) + 'A'*r + 'C'*r + 'T'*t + 'A'*(N-W-r-t)
    count = 0
    for (p, q), weight in BALL.items():
        for g in combinations(range(W), p):
            for a in combinations(range(W, N), q):
                x = ''.join(('G' if i in g else 'C') if i < W else
                            ('T' if i in a else 'A') for i in range(N))
                if sum(c != b for c, b in zip(x, y, strict=True)) <= 2:
                    count += weight
    return count


def upper_bound():
    m = 4114
    weights = PSD | OCC
    for z, weight in weights.items():
        assert all(type(x) is int and x >= 0 for x in (*z, weight))
        assert weight > 0 and sum(z) > 0
        a, b, *rest = z
        if z in PSD:
            ell, = rest
            assert ell <= min(W-a, N-W-b)
        else:
            c, h = rest
            assert a+c <= W and b+h <= N-W
    assert all(len(z) == 4 for z in OCC)
    assert all(0 <= p <= W and 0 <= q <= N-W and p+q > 2 and weight > 0
               for (p, q), weight in BALL.items())

    def score(r, j, t):
        return sum(w*kernel(z, r, j, t) for z, w in weights.items())

    diag = score(0, 0, 0)
    budget = sum(w*comb(W, p)*comb(N-W, q) for (p, q), w in BALL.items())
    allowed = [score(r, j, t) - centers(r, j, t) for r in range(W+1)
               for j in range(W-r+1) for t in range(N-W-r+1)
               if 2*r+j+t >= D]
    off = max(allowed)
    floor = sum(w*collisions(z, m) for z, w in OCC.items())
    gap = floor - m*(diag+budget) - m*(m-1)*off
    assert gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, budget=budget,
                max_off=off, floor=floor, gap=gap)


def main():
    words, own, pairs = lower()
    proof = upper_bound()
    local = exchanges(words)
    hi = (proof['excluded']-1)//2
    assert M <= hi == 2056
    result = dict(table='GC,RC', n=N, d=D, w=W, size=M, words=words,
                  self_distances=own, unordered_distances=pairs, exchanges=local,
                  upper_bound=hi, upper_certificate=proof)
    first = json.dumps(result, separators=(',', ':'))
    last = json.dumps({'interval': [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == '__main__':
    main()
