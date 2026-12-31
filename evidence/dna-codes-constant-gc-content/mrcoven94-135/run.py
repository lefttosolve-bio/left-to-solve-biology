"""Integer certificates for A_4^{GC,RC}(9,5,4)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from collections import defaultdict
from math import comb, perm
from itertools import product

N, D, W, M = 9, 5, 4, 83
COMP = str.maketrans("ACGT", "TGCA")
WORDS = """
AAATAGGGG AAATCACCC AACACCATC AACCCTGAT AACGTATGC AACTGGTCA AAGCATAGC AAGCTGGTA
AAGTGTCTG AATCTCCCT AATGCTTCG AATTGCGAC ACAACCCAT ACACCTTGA ACAGAACTG ACATGGATC
ACCGTTACT ACCTCAGTA ACGAGCTTA ACGTTCAAG ACTCCAAAC ACTGGTCAA ACTTGATGG AGACACTTC
AGACTTCAG AGATGTGCT AGCCGTATA AGGTCTTAC AGTAGACTC AGTCGGTAT AGTTCCACA ATAATCGCG
ATAGCTGTC ATATGCCGA ATCTAGCAC ATCTCTAGG ATGACTCCA ATGCCATTG ATGGACGAA ATTACGTGC
ATTCGAGCA ATTGGCATG CAAACCTCA CAACCTATG CAAGAAGAC CACGTTCTA CACTCATAG CAGATGAAC
CAGCGTTAA CATTCTGGA CCCACTAAA CCTTTTTCC CGATTCGAA CGCTAAATC CGTAAGCAA CGTGCATTA
CGTTGTAAG CTAATTCGC CTACCACAA CTAGGTACA CTCAGATGA CTGTCGATA CTTCTCAGA GAACATGCA
GAATGTTGC GACTACAGA GATACTCAC GCGCAAATA GCTTCGTAA GGATCTCTA GGGGTTAAA GGTAGTTCA
GTACGGTTA GTATCCAAC GTCATGACA GTCTGTGAA GTTACCGTA TACCCAACA TAGTCCCAA TATGGCTGA
TCATAGCCA TCCCACTAA TCGTGTAGA
""".split()


def rc(word):
    return word[::-1].translate(COMP)


def lower():
    words = WORDS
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
    # Low nine bits mark GC, high nine bits mark TG.
    def pack(x):
        return sum(((c in 'CG') + 512*(c in 'TG')) << i for i, c in enumerate(x))

    rev = [int(format(t, '09b')[::-1], 2) for t in range(512)]

    def mate(x):
        return rev[x & 511] | ((rev[x >> 9] ^ 511) << 9)

    pairs = [(pack(w), pack(rc(w)), 1 << i) for i, w in enumerate(words)]
    assert all(mate(x) == y for x, y, _ in pairs)
    selected = {z for x, y, _ in pairs for z in (x, y)}
    k = 7
    hist = [0]*(M+1)
    pool = []
    for g in range(512):
        if g.bit_count() != W or g > rev[g]:
            continue
        for t in range(512):
            x = g | (t << 9)
            y = mate(x)
            if (g == rev[g] and x >= y) or x in selected or ((g ^ rev[g]) | (t ^ (y >> 9))).bit_count() < D:
                continue
            hit = 0
            for p, q, bit in pairs:
                a, b = x ^ p, x ^ q
                if (((a | (a >> 9)) & 511).bit_count() < D or
                        ((b | (b >> 9)) & 511).bit_count() < D):
                    hit |= bit
            n = hit.bit_count()
            hist[n] += 1
            if n <= k:
                pool.append((hit, x, y))
    assert hist[0] == 0
    pool.sort(key=lambda u: u[0].bit_count())

    def compatible(u, v):
        a, b = u[1] ^ v[1], u[1] ^ v[2]
        return (((a | (a >> 9)) & 511).bit_count() >= D and
                ((b | (b >> 9)) & 511).bit_count() >= D)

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
    assert sum(hist) == 30925
    assert sizes == [9498, 2544, 2540]
    assert counts == [0, 2540, 36262, 23966, 4272, 314, 2, 0]
    return dict(budget=k, conflicts=hist, remaining=sizes, visited=counts)


# The AT sign degree is always zero. Keys give (GC sign degree, contrasts).
PSD = {(0, 1): 60, (0, 2): 9, (0, 3): 1,
       (1, 0): 405, (1, 1): 105, (1, 2): 15,
       (2, 0): 720, (2, 1): 180, (3, 0): 1260}


@cache
def kernel(a, ell, r, j):
    u, v = W-r, N-W-r
    if a > u:
        return 0
    signs = sum((-1)**i * comb(j, i) * comb(u-j, a-i) for i in range(a+1))
    contrast = sum((-1)**i * comb(ell, i) * perm(u-a, ell-i)
                   * perm(v, ell-i) * perm(r, i)**2 for i in range(ell+1))
    return signs * contrast


def upper_bound():
    # Any larger RC family contains 184 pairs.
    m = 2*184
    for (a, ell), c in PSD.items():
        assert 0 <= a <= W and 0 <= ell <= min(W-a, N-W)
        assert a + ell > 0 and type(c) is int and c > 0
    x = "C"*W + "A"*(N-W)
    centers = [x[:W] + "".join("A" if i == h else "T" for i in range(N-W))
               for h in range(N-W)]
    assert len(set(centers)) == 5
    allowed = []
    for r, j, t in product(range(5), range(5), range(6)):
        u, v = W-r, N-W-r
        if j > u or t > v:
            continue
        shared = comb(u-j, 3)
        psd = sum(c*kernel(a, ell, r, j) for (a, ell), c in PSD.items())
        assert psd == 10080*shared - 240
        if 2*r+j+t < D:
            continue
        y = "A"*r + "G"*j + "C"*(u-j) + "C"*r + "T"*t + "A"*(v-t)
        assert len(y) == N and sum(a != b for a, b in zip(x, y)) == 2*r+j+t
        balls = sum(sum(a != b for a, b in zip(z, y)) <= 2 for z in centers)
        assert shared <= balls
        allowed.append(psd + 6*10080*shared - 7*10080*balls)
    assert len(allowed) == 48 and max(allowed) == -240
    patterns = comb(N, 3)*2**3
    hits = m*comb(W, 3)
    q, rem = divmod(hits, patterns)
    floor = (patterns-rem)*q**2 + rem*(q+1)**2
    # Ordered distinct pairs. Subtract the known diagonal from both lower bounds.
    diag = comb(W, 3)
    low = -m*(10080*diag - 240) + 6*10080*(floor - hits) - 7*10080*len(centers)*m
    high = max(allowed)*m*(m-1)
    assert low > high
    return dict(excluded=m, classes=len(allowed), patterns=patterns, hits=hits,
                occupancy_floor=floor, lower_score=low, upper_score=high,
                contradiction=low-high)


def main():
    words, own, pairs = lower()
    proof = upper_bound()
    local = exchanges(words)
    print(json.dumps(dict(table="GC,RC", n=N, d=D, w=W, size=M, words=words,
                          unordered_distances=pairs, self_distances=own,
                          upper_certificate=proof, exchanges=local)))
    print(json.dumps({"interval": [str(M), str(proof["excluded"]//2-1)]}))


if __name__ == "__main__":
    main()
