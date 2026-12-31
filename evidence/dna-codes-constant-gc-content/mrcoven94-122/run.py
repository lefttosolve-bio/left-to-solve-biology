"""Ordinary GC(12,3,6). Both certificates use only integers."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, perm

N, D, W, M = 12, 3, 6, 158208
LETTERS = "ATCG"
B = (5, 14, 3, 2, 13, 8, 11, 4, 12, 7, 10, 1)
A = (11, 4, 6, 8)
# Prefix offsets in order of increasing 8-bit mask. -1 skips the mask.
C = (
    -1, -1, -1,  0, -1, -1,  7,  2, -1, -1,  8, 13, -1,  6, 10, -1,
    -1,  2, 14, -1,  5,  0, -1, 15, 10, 15, -1,  0,  8, -1,  7,  2,
    -1, 13,  1, -1, 10, 15, -1,  0,  5,  0, -1, 15,  7, -1,  8, 13,
     3, -1,  3,  9, -1,  2, 14, -1, -1, 13,  1, -1, 10, 15, -1, 15,
    -1,  1, 13, -1,  6,  3, -1, 12,  9, 12, -1,  3, 11, -1,  4,  1,
    15, -1, 15,  5, -1, 14,  2, -1, -1,  1, 13, -1,  6,  3, -1,  3,
     0, -1,  0, 10, -1,  1, 13, -1, -1, 14,  2, -1,  9, 12, -1, 12,
     2,  8, -1,  7, 15, -1,  0, 10,  0, -1, 15,  5, -1, 14,  2, -1,
    -1, -1, 11, 14, -1,  5,  9, -1, -1, 10,  6, -1, 13,  8, -1,  8,
     9, 12, -1,  3, 11, -1,  4,  1,  4, -1, 11, 14, -1, 10,  9, -1,
     6,  3, -1, 12,  4, -1, 11, 14, 11, -1,  4,  1, -1,  5,  6, -1,
    -1, 14,  2, -1,  9, 12, -1, 12,  6,  3, -1,  3,  4, -1,  4, -1,
    10, 15, -1,  0,  8, -1,  7,  2,  7, -1,  8, 13, -1,  9, 10, -1,
    -1,  2, 14, -1,  5,  0, -1,  0, 10, 15, -1, 15,  8, -1,  8, -1,
    -1, 13,  1, -1, 10, 15, -1, 15,  5,  0, -1,  0,  7, -1,  7, -1,
     3, -1, 12,  6, -1, 13,  1, -1, -1,  2, 14, -1,  5, -1, -1, -1,
)


def checksums(labels):
    v = [0]
    for b in labels:
        v += [x ^ b for x in v]
    return v


def construct():
    assert (N, D, W) == (12, 3, 6)
    assert len(C) == 256 and all(-1 <= x < 16 for x in C)
    assert len(set(B)) == N and min(B) > 0
    low, tail = checksums(B), checksums(A)
    fibers = [[] for _ in range(16)]
    for t, v in enumerate(low):
        fibers[v].append(t)
    assert len(low) == 4096 and all(len(f) == 256 for f in fibers)
    rows = {g: C[g & 255] ^ tail[g >> 8] for g in range(4096)
            if g.bit_count() == W and C[g & 255] >= 0}
    assert len(rows) == 618
    words = []
    for g, z in rows.items():
        for t in fibers[z]:
            word = ''.join(LETTERS[2*((g >> i) & 1) + ((t >> i) & 1)] for i in range(N))
            assert len(word) == N and set(word) <= set("ACGT")
            assert word.count('C') + word.count('G') == W
            assert sum((c in "CG") << i for i, c in enumerate(word)) == g
            assert sum((c in "TG") << i for i, c in enumerate(word)) == t
            words.append(word)
    assert len(words) == len(set(words)) == M
    return rows, fibers, sorted(words)


def distances(rows, fibers):
    # For each pair of rows and each first low mask t, the second
    # masks t^delta run bijectively over the entire second row.
    counts = Counter((g ^ h, z ^ y) for (g, z), (h, y) in combinations(rows.items(), 2))
    assert sum(counts.values()) == comb(len(rows), 2)
    hist = [0]*13
    for (diff, v), multiplicity in counts.items():
        for delta in fibers[v]:
            d = (diff | delta).bit_count()
            assert D <= d <= N
            hist[d] += 256*multiplicity
    # Same-row ordered pairs with a nonzero difference are counted twice.
    for delta in fibers[0]:
        if delta:
            d = delta.bit_count()
            assert D <= d <= N
            hist[d] += 128*len(rows)
    assert hist[D] and sum(hist) == comb(M, 2)
    return hist


def outside(rows, limit):
    # A neighbor is (chosen GC mask, XOR offset from outside low mask).
    low = checksums(B)
    same = [v for v in range(4096) if v.bit_count() <= 2]
    out, small = Counter(), {}
    for g in range(4096):
        if g.bit_count() != W:
            continue
        hits = [[] for _ in range(16)]
        if g in rows:
            for v in same:
                hits[rows[g] ^ low[v]].append((g, v))
        for i in range(N):
            if g >> i & 1:
                continue
            for j in range(N):
                if not (g >> j & 1):
                    continue
                h = g ^ (1 << i) ^ (1 << j)
                if h in rows:
                    for v in (0, 1 << i, 1 << j, g ^ h):
                        hits[rows[h] ^ low[v]].append((h, v))
        for z, neighbors in enumerate(hits):
            if z == rows.get(g):
                assert neighbors == [(g, 0)]
            else:
                k = len(neighbors)
                assert k == len(set(neighbors))
                out[k] += 256
                if k <= limit:
                    small[g, z] = neighbors
    assert sum(out.values()) == comb(N, W)*4096 - M
    assert sum(k*v for k, v in out.items()) == 222*M
    assert min(out) == 4
    return dict(sorted(out.items())), small


def exchange(small, limit):
    # A minimal failing set has at least two outside words at each
    # of its touched codewords. Branch on the first such singleton.
    by_mask = defaultdict(list)
    for row, neighbors in sorted(small.items(), reverse=True):
        for h, v in neighbors:
            by_mask[h].append((row, v))
    totals = Counter()

    def visit(single, multi, chosen):
        size = len(single) + len(multi)
        totals[size] += 1
        assert single
        h, u = min(single)
        for row, v in by_mask[h]:
            if row < root:
                break
            t = u ^ v
            x = row[0], t
            if size == limit:
                # A further neighborhood must lie wholly in the union.
                j, w = small[row][int(small[row][0] == (h, v))]
                if (j, t ^ w) not in single and (j, t ^ w) not in multi:
                    continue
            new = set()
            paired = set()
            for j, w in small[row]:
                p = j, t ^ w
                if p in single:
                    paired.add(p)
                elif p not in multi:
                    new.add(p)
                    if size + len(new) > limit:
                        break
            else:
                if any(((x[0] ^ g) | (t ^ s)).bit_count() < D for g, s in chosen):
                    continue
                visit((single - paired) | new, multi | paired, chosen + [x])

    for root, offsets in sorted(small.items()):
        visit(set(offsets), set(), [(root[0], 0)])
    return dict(limit=limit, rows=len(small), nodes=dict(sorted(totals.items())))


def pack(words):
    # Each space-delimited block gives a literal seven-letter prefix
    # and a nonempty list of literal five-letter suffixes, fixed width.
    groups = defaultdict(list)
    for x in words:
        groups[x[:7]].append(x[7:])
    data = ' '.join(p + ''.join(s) for p, s in groups.items())
    index = 0
    for block in data.split(' '):
        assert len(block) >= 12 and (len(block)-7) % 5 == 0
        for i in range(7, len(block), 5):
            assert block[:7] + block[i:i+5] == words[index]
            index += 1
    assert index == M
    return data


# Association-scheme and local counting coefficients credited to #745.
SCALE = 6812467200
PSD = {
    (0, 0, 2): 36106560,
    (0, 0, 3): 11318076,
    (0, 0, 4): 2941400,
    (0, 0, 5): 915453,
    (0, 0, 6): 433290,
    (1, 0, 1): 617760000,
    (1, 0, 2): 237980160,
    (1, 0, 3): 64936080,
    (1, 0, 4): 18817920,
    (1, 0, 5): 8121960,
    (1, 1, 0): 1929100800,
    (1, 1, 1): 961918848,
    (1, 1, 2): 277819080,
    (1, 1, 3): 72899200,
    (1, 1, 4): 23061720,
    (1, 1, 5): 11018084,
    (2, 0, 0): 2942058240,
    (2, 0, 1): 1754771040,
    (2, 0, 2): 568777440,
    (2, 0, 3): 171893700,
    (2, 0, 4): 73335240,
    (2, 1, 0): 10148160000,
    (2, 1, 1): 3947496960,
    (2, 1, 2): 1053851040,
    (2, 1, 3): 295250560,
    (2, 1, 4): 123822160,
    (2, 2, 0): 10054851840,
    (2, 2, 1): 3267356400,
    (2, 2, 2): 741206400,
    (2, 2, 3): 185908800,
    (2, 2, 4): 73910760,
    (3, 0, 0): 13232419200,
    (3, 0, 1): 5603558400,
    (3, 0, 2): 1754485920,
    (3, 0, 3): 721163520,
    (3, 1, 0): 27120614400,
    (3, 1, 1): 9574709760,
    (3, 1, 2): 2514283200,
    (3, 1, 3): 873956160,
    (3, 2, 0): 43632483840,
    (3, 2, 1): 13058496000,
    (3, 2, 2): 2539152000,
    (3, 2, 3): 486541440,
    (3, 3, 0): 39541582080,
    (3, 3, 1): 11143440000,
    (3, 3, 2): 1687482720,
    (4, 0, 0): 39731472000,
    (4, 0, 1): 14993748000,
    (4, 0, 2): 4741545600,
    (4, 1, 0): 64301529600,
    (4, 1, 1): 20682224640,
    (4, 1, 2): 4287507840,
    (4, 2, 0): 88083072000,
    (4, 2, 1): 22340102400,
    (4, 3, 0): 139293665280,
    (4, 3, 1): 35142750720,
    (4, 4, 0): 108533779200,
    (4, 4, 1): 27293112000,
    (5, 0, 0): 93325478400,
    (5, 1, 0): 138728620800,
    (5, 1, 1): 5007340800,
    (5, 2, 0): 175075084800,
    (5, 3, 0): 268181020800,
    (5, 3, 1): 50794128000,
    (5, 4, 0): 395939174400,
    (5, 4, 1): 135282470400,
    (5, 5, 0): 346304851200,
    (5, 5, 1): 193862592000,
    (6, 1, 0): 153679680000,
    (6, 2, 0): 301052505600,
    (6, 3, 0): 655274188800,
    (6, 4, 0): 1006142860800,
    (6, 5, 0): 1544620492800,
    (6, 6, 0): 1036559462400,
}
LINEAR = (168, 168, 162, 162, 72, -48)
QUAD = (0, 0, 24, 29, 24, -24, 0, 29, 24, 24, -24,
        15, 20, 15, -18, 15, 15, -18, 12, -12, 12)
TYPES = ((0, 1, 0), (0, 0, 1), (0, 2, 0), (0, 0, 2), (0, 1, 1), (1, 0, 0))
Q = dict(zip(combinations_with_replacement(range(6), 2), QUAD, strict=True))


def check_local():
    count = 0
    for g, a in ((0, 0), (1, 0), (0, 1)):
        for i, j, b, s in product(range(4), range(4), range(7), range(13)):
            if 2*i+b+g > 6 or 2*j+b+a > 6 or s > 12-2*(a+g):
                continue
            c = g, a, i, j, b, s
            f = 72 + sum(v*n for v, n in zip(LINEAR, c, strict=True))
            for (p, q), v in Q.items():
                f += v*c[p]*(c[q]-(p == q))*(1+(p != q))
            assert f >= 0
            count += 1
    assert count == 1320


def relation(g, t, h, v):
    return ((g ^ h).bit_count()//2, (g & h & (t ^ v)).bit_count(),
            ((t ^ v) & ~(g | h)).bit_count())


def centers():
    # Centers in the six near relations to x=(63,0).
    out = {}
    for g in range(4096):
        if g.bit_count() != 6 or (g ^ 63).bit_count() > 2:
            continue
        for t in range(4096):
            if 0 < ((63 ^ g) | t).bit_count() <= 2:
                out[g, t] = TYPES.index(relation(63, 0, g, t))
    assert len(out) == 222
    return out


@cache
def kraw(n, a, j):
    return sum((-1)**i * comb(j, i) * comb(n-j, a-i) for i in range(a+1))


@cache
def contrast(a, b, ell, r):
    return sum((-1)**i * comb(ell, i) * perm(6-r-a, ell-i)
               * perm(6-r-b, ell-i) * perm(r, i)**2 for i in range(ell+1))


def kernel(a, b, ell, r, j, t):
    u = 6-r
    if a > u or b > u:
        return 0
    return kraw(u, a, j)*kraw(u, b, t)*contrast(a, b, ell, r)


def upper_bound():
    m = 228745
    assert m % 2 == 1 and SCALE == 6812467200 and len(PSD) == 74
    for (a, b, ell), c in PSD.items():
        assert all(type(x) is int for x in (a, b, ell, c))
        assert 0 <= b <= a <= 6 and 0 <= ell <= 6-a and a+b+ell and c > 0
    check_local()
    near = centers()

    def gram(r, j, t):
        return sum(c*(kernel(a, b, l, r, j, t) + kernel(b, a, l, r, j, t))
                   for (a, b, l), c in PSD.items())

    diag = gram(0, 0, 0) + SCALE*(sum(LINEAR[i] for i in near.values())
                                 - 72 - 156*6288)
    scores = []
    for r in range(7):
        for j, t in product(range(7-r), repeat=2):
            if 2*r+j+t < D:
                continue
            h = (63 >> r) | (((1 << r)-1) << 6)
            v = ((1 << j)-1) | (((1 << t)-1) << (6+r))
            assert h.bit_count() == 6 and relation(63, 0, h, v) == (r, j, t)
            cost = 3144 if r == 1 and j+t == 1 else 0
            for (g, z), i in near.items():
                rel = relation(g, z, h, v)
                if rel in TYPES:
                    k = TYPES.index(rel)
                    cost += Q[min(i, k), max(i, k)]
            scores.append(gram(r, j, t) + SCALE*cost)
    const = SCALE*(72*comb(12, 6) + 44016*comb(12, 5))*4096
    assert len(scores) == 133 and max(scores) == 1535500800
    assert diag == -4611902509555200
    # For the (6,6,0) kernel, split each GC mask by low parity.
    # At fixed population k the least sum of the two squared bin
    # sizes has balanced bins. Twice this sum minus k^2 is k mod 2.
    for k in range(4097):
        a, b = divmod(k, 2)
        squares = (2-b)*a*a + b*(a+1)**2
        assert 2*squares - k*k == b
    occupancy = 2*PSD[6, 6, 0]*(m % 2)
    cap = const + m*diag + m*(m-1)*max(scores)
    assert occupancy > cap
    return dict(excluded=m, types=len(scores), constant=const, diagonal=diag,
                max_off=max(scores), occupancy=occupancy, ceiling=cap, gap=occupancy-cap)


def main():
    rows, fibers, words = construct()
    hist = distances(rows, fibers)
    out, small = outside(rows, 12)
    exchanges = exchange(small, 12)
    dual = upper_bound()
    data = pack(words)
    result = dict(problem="dna-codes-constant-gc-content", table="GC",
                  variant="ordinary-gc", n=N, d=D, w=W, size=M,
                  prefix_length=7, suffix_length=5, block_separator=" ",
                  words=data, unordered_distances=hist, outside_counts=out,
                  exchanges=exchanges, dual=dual)
    record = json.dumps(result, separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(dual["excluded"]-1)]})
    assert record.isascii() and len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
