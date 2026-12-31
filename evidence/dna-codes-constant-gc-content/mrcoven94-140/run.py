"""Exact certificates for A_4^{GC,RC}(11,6,5)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import defaultdict
from functools import cache
from itertools import combinations, product
from math import comb, perm

N, D, W, M = 11, 6, 5, 148
COMP = str.maketrans('ACGT', 'TGCA')
CORE = """
CCGTACAACAA GATCTCCACAA GTATAGCCACA CTAAGGCACAA CGACCCTAAAA TAGAACTACCC GTCTGCGAAAA AAGTGCTCAAC
TTCGTGTCAAC CAGGTGGAAAA TCATCAAGCAC TACGAACTACC GCAGATCTCAA GACTCTAGACA TGGCAATGAAC TTTACAGTCCC
ACCACTTGAAC AAACATGTCCC AAAGACCAGAC TCCATCAAGAC ATTATGCCTCC ATGACCGATAC CACTTCTAGCA TACCAGGATAC
TTCCTAAGTCC CCTAGAAGGAA CAGCTACTTCA ACTCTTCTGAC AAGAGTAGTCC CGCGTATGTAA CTATGAGTGCA TCGGTAGTTAC
TATTGATGGCC AGCTGTGTTAC ATAGTTTGGCC GCGTGTTGTAA GATGTTGTGCA CCGACACAATA CATCAAACCGA AGCTTAAACGC
ACGCATACATC AATACTCACGC CGAGAAGACTA CTCTCATCAGA TAGTCAGAAGC AGATCTTCCTC ATCGATGAAGC AACGTCAGATC
GCACCGATATA ATGAAGATCGC CAATACGGAGA GAAAGCGTCTA ATTAGCTGCTC TAACTGTGCTC CTTCTGGTCTA TCCTGACATTC
CGGTGAACTTA CTTGTACAGGA CCACTATCGTA CACAGAGATGA ACAAGTGAGTC AACCTTTCTGC CTCACGAGTTA ACTGGGATTTC
AGCATGTTGTC AGGGTAACAAG ATTTGACACCG ACAAGATCCAG AACCTAGAACG CACAGTTCACT CTCACCCTAAT AAGTTCATCCG
ATCCAGAGAAG CATGACGTCAT AATTCGTGCAG CTAATGGGACT ACGCAACATAG AATACAACGCG CCGACTACTAT CATCATCAGCT
ATCGAATCTCG AACGTGCTTAG ACCTACTTGAG CAATCCCACTT AAAGAGACCTG CCAGGGTAATT AAGAGACTAGG ACCACAGTTTG
""".split()
EXTRA = """
ATACTCACCAC TCGATGACACA TATAGGACCAC AGTTAAGCACC ACTGTGTACCA CGTTCACTCAA
CTGGAAAGACA GTGCGAATCAA AGTGATAGCAC ATGTCTCTACC CGTCGTATACA AGATTGCGAAC
CCCCAAGTAAA CAAACATGCCA TTACGCTTACC TAAGGTGGAAC CAATCGACGAA GACACCTCTAA
GGAATAGCTCA CTGCAGTCTAA ATCGCAATGAC TGAAGACTGAC CTCTATCGGAA CTTGCCTTTCA
CATCCTGGTAA CCGAATTTGCA GCATTGTTTCC ATAGGACCATC AAACGGAAAGC TCTGAATCCTC
GCTCGATAAGA TCATTCGCATC AAGTAACGCTC CAGGCTATCTA CACTGGCTATA AGGATCTGAGA
TAAGTAACGGC AGGGTTCATTC ATTTGTACGGC CCTAACGCTTA ACAGCATATGC ATCCACCTTTC
GACATACGGTA CCAATTCGTGA AATTCCGTGTC CATGAGTGGTA ATAGCCAAACG AAACCTCCAAG
ACCAATAACCG CTGGCATACAT CCACTTGACAT ACGTAGTGACT AGATCAGAGAG AGACGTTATCG
CACTGCAGTAT ACTATTGCAGG ACAAACCGATG ACTCTAAGCTG CACTAAGCGTT AAACAATGGGG
""".split()
# Color of each possible addition in increasing packed order.
COLORS = (
    14, 55, 9, 55, 0, 0, 10, 10, 47, 1, 1, 3, 16, 1, 2, 1, 1,
    2, 10, 55, 17, 39, 3, 3, 7, 55, 55, 40, 31, 3, 23, 23, 5, 4,
    3, 51, 56, 35, 9, 5, 5, 6, 4, 7, 35, 51, 10, 3, 6, 8, 3,
    9, 9, 10, 11, 12, 25, 13, 35, 23, 12, 23, 13, 14, 10, 10, 35, 34,
    26, 4, 25, 4, 15, 26, 26, 26, 40, 46, 46, 46, 14, 10, 48, 48, 16,
    18, 31, 6, 11, 2, 28, 27, 39, 17, 39, 39, 39, 3, 22, 18, 40, 31,
    31, 18, 39, 19, 19, 19, 29, 20, 36, 20, 56, 56, 56, 53, 21, 11, 20,
    18, 11, 21, 11, 28, 11, 53, 25, 22, 18, 18, 13, 23, 23, 23, 23, 53,
    22, 25, 53, 13, 24, 25, 26, 39, 25, 56, 26, 26, 26, 46, 28, 27, 55,
    28, 10, 29, 32, 51, 30, 31, 23, 44, 55, 33, 55, 36, 55, 55, 56, 32,
    30, 51, 5, 35, 33, 5, 34, 15, 51, 34, 8, 10, 24, 23, 44, 51, 35,
    48, 1, 39, 55, 45, 51, 35, 43, 26, 26, 31, 28, 36, 31, 28, 37, 38,
    39, 26, 58, 40, 58, 40, 39, 14, 46, 46, 41, 53, 50, 42, 50, 28, 37,
    56, 41, 11, 33, 43, 11, 14, 17, 23, 47, 44, 52, 56, 59, 48, 48, 39,
    45, 45, 30, 56, 41, 41, 48, 46, 46, 55, 51, 38, 47, 48, 48, 39, 49,
    4, 55, 50, 56, 49, 54, 51, 51, 55, 53, 51, 51, 15, 26, 58, 46, 11,
    48, 39, 52, 46, 50, 53, 56, 54, 28, 28, 59, 57, 53, 23, 11, 26, 46,
    31, 55, 56, 57, 58, 42, 43, 59,
)


def rc(x):
    return x[::-1].translate(COMP)


def pack(x):
    return sum(((c in 'CG') + 2048*(c in 'TG')) << i for i, c in enumerate(x))


def lower():
    assert len(CORE) == 88 and len(EXTRA) == 60
    words = CORE + EXTRA
    assert len(words) == M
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


def blocks(full, start, width):
    # For each possible block and radius 0..5, a bit per word within radius.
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
    fixed_words = {pack(u) for w in CORE for u in (w, rc(w))}
    hist = [0]*(M+1)
    pool = []
    fixed = (1 << len(CORE))-1
    extensions = []
    low = (1 << M)-1
    for g in range(2048):
        if g.bit_count() != W or g > rev[g]:
            continue
        for t in range(2048):
            x = g | (t << 11)
            y = mate(x)
            if (g == rev[g] and x >= y) or x in fixed_words:
                continue
            if ((g ^ rev[g]) | (t ^ (y >> 11))).bit_count() < D:
                continue
            code = spread[g] | (spread[t] << 1)
            a, b = left[code & 1023], right[code >> 10]
            z = ((a[0] & b[5]) | (a[1] & b[4]) | (a[2] & b[3])
                 | (a[3] & b[2]) | (a[4] & b[1]) | (a[5] & b[0]))
            hit = (z & low) | (z >> M)
            if not hit & fixed:
                extensions.append(min(x, y))
            if x in selected:
                continue
            n = hit.bit_count()
            hist[n] += 1
            if n <= k:
                pool.append((hit, x, y))
    assert sum(hist) == 433260 and hist[:8] == [0, 4, 33, 158, 970, 3468, 10462, 21658]
    pool.sort(key=lambda u: u[0].bit_count())

    def compatible(u, v):
        a, b = u[1] ^ v[1], u[1] ^ v[2]
        return (((a | (a >> 11)) & 2047).bit_count() >= D and
                ((b | (b >> 11)) & 2047).bit_count() >= D)

    # A proper coloring of the compatibility graph bounds each clique.
    groups = [[] for _ in EXTRA]
    assert len(extensions) == len(COLORS) == 297
    for x, c in zip(sorted(extensions), COLORS, strict=True):
        assert 0 <= c < len(groups)
        item = (0, x, mate(x))
        assert all(not compatible(item, old) for old in groups[c])
        groups[c].append(item)
    for word, group in zip(EXTRA, groups, strict=True):
        assert min(pack(word), pack(rc(word))) in {item[1] for item in group}

    # A maximum completion takes exactly one vertex per color.
    items = [item for group in groups for item in group]
    parts = []
    start = 0
    for group in groups:
        parts.append(((1 << len(group))-1) << start)
        start += len(group)
    neighbors = [sum(1 << j for j, y in enumerate(items) if compatible(x, y))
                 for x in items]

    def count(parts, available):
        if not parts:
            return 1
        i = min(range(len(parts)), key=lambda j: (parts[j] & available).bit_count())
        rest = parts[:i] + parts[i+1:]
        return sum(count(rest, available & neighbors[b.bit_length()-1])
                   for b in bits(parts[i] & available))

    completions = count(parts, (1 << len(items))-1)
    assert completions == 576

    # In a smallest improvement, each displaced pair is hit at least twice.
    # Candidate i is bit i. At least |u|+|v|-k common hits are needed.
    def supported(u):
        size = u[0].bit_count()
        at_least = [all_bits] + [0]*size
        for step, bit in enumerate(bits(u[0]), 1):
            mask = incidence[bit]
            for j in range(step, 0, -1):
                at_least[j] |= at_least[j-1] & mask
        possible = 0
        for j in range(1, k+1):
            possible |= by_size[j] & at_least[max(1, size+j-k)]
        for bit in bits(u[0]):
            for b in bits(incidence[bit] & possible):
                if compatible(u, pool[b.bit_length()-1]):
                    break
            else:
                return False
        return True

    sizes = [len(pool)]
    while True:
        incident = defaultdict(list)
        incidence = defaultdict(int)
        all_bits = (1 << len(pool))-1
        by_size = [0]*(k+1)
        for i, u in enumerate(pool):
            by_size[u[0].bit_count()] |= 1 << i
            for bit in bits(u[0]):
                incidence[bit] |= 1 << i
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
            candidates = incident[min(bits(single), key=lambda b: len(incident[b]))]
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
    return dict(core=len(CORE), completions=completions,
                colors=list(map(len, groups)), budget=k,
                conflicts=hist[:max(i for i,v in enumerate(hist) if v)+1],
                remaining=sizes, visited=counts)


PSD = {
    (0, 0, 2): 26869790196831,
    (0, 0, 3): 4138902801712,
    (0, 0, 4): 406560396597,
    (0, 1, 0): 699760729043904,
    (0, 1, 1): 433181854858094,
    (0, 1, 2): 72102870500497,
    (0, 1, 3): 8311263888444,
    (0, 1, 4): 1007903720338,
    (0, 1, 5): 229487925851,
    (0, 2, 0): 385616765927119,
    (0, 2, 1): 257942787012333,
    (0, 2, 2): 25982415460210,
    (0, 3, 0): 325917819750727,
    (0, 3, 1): 193988951434435,
    (0, 5, 0): 3614564756605864,
    (1, 0, 0): 1906321429108988,
    (1, 0, 1): 495103145821631,
    (1, 0, 2): 64923729208845,
    (1, 0, 3): 6787033864771,
    (1, 0, 4): 999380909847,
    (1, 1, 0): 3009404430551016,
    (1, 1, 1): 531342257447230,
    (1, 1, 2): 38139386726421,
    (1, 2, 0): 2276618666431725,
    (1, 2, 1): 296313725384938,
    (1, 2, 4): 4278473853693,
    (1, 3, 0): 530874803408955,
    (1, 3, 3): 34468504860793,
    (1, 5, 0): 854321562935438,
    (2, 0, 0): 1734092728911786,
    (2, 0, 1): 192676969879089,
    (2, 1, 0): 3277678942452603,
    (2, 1, 1): 364186549161399,
    (2, 2, 0): 1174062662441384,
    (2, 2, 3): 32612851734483,
    (2, 4, 1): 481971355079826,
    (3, 1, 0): 985606972971898,
    (3, 3, 1): 481971355079825,
    (3, 4, 1): 915494537307771,
    (3, 6, 0): 4895385316385578,
    (4, 3, 0): 1140925733046158,
    (4, 5, 1): 11738173895749794,
    (5, 0, 0): 31912937541356356,
    (5, 1, 0): 730640742047211,
}

OCC = {
    (0, 4, 0, 0): 27745483662588432,
    (1, 3, 0, 0): 11359861945273606,
    (3, 0, 1, 0): 12669127970523494,
    (3, 1, 0, 0): 17320053098810600,
}

BALL = {
    (4, 0, 0, 0, 0): 2400409814026754,
    (5, 0, 4, 0, 0): 6574171839649667,
    (2, 0, 6, 0, 1): 662566783869813,
    (3, 0, 6, 0, 1): 730700647401836,
    (4, 0, 1, 0, 1): 2352946688658317,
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


@cache
def nearby(g, a, b, p, q):
    # Letter labels 0..3 mean C,G,A,T. The reference is C^g A^(10-g).
    y = [1]*a + [2]*b + [0]*(g-a-b) + [3]*p + [0]*q + [2]*(10-g-p-q)
    z = W-g
    total = 0
    for k in range(3):
        for positions in combinations(range(10), k):
            for changes in product((1, 2, 3), repeat=k):
                c = y.copy()
                for pos, change in zip(positions, changes):
                    c[pos] ^= change
                left, right = c[:g], c[g:]
                i, j = left.count(1), right.count(3)
                key = (i, g-i-left.count(0), j, 10-g-j-right.count(2), z)
                total += BALL.get(key, 0)
    return total


def centers(r, j, t):
    # Group deletions by class and type of difference.
    total = 0
    freq = (W-r-j, j, r, N-W-r-t, t, r)
    for i, count in enumerate(freq):
        if count:
            total += count*nearby(W-(i < 3), j-(i == 1), r-(i == 2),
                                  t-(i == 4), r-(i == 5))
    return total


def capacity():
    total = 0
    for (a, b, p, q, z), weight in BALL.items():
        assert all(type(x) is int and x >= 0 for x in (a, b, p, q, z, weight))
        g, h = W-z, N-W-1+z
        assert z in (0, 1) and a+b <= g and p+q <= h and a+b+p+q > 2
        count = comb(g, a)*comb(g-a, b)*comb(h, p)*comb(h-p, q)*2**(b+q)
        total += weight*count*(W if z else N-W)
    return total


def upper_bound():
    m = 1186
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

    def score(r, j, t):
        return sum(w*kernel(z, r, j, t) for z, w in weights.items())

    diag = score(0, 0, 0)
    budget = capacity()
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
    assert M <= hi == 592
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
