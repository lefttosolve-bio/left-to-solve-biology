"""Integer certificates for A_4^{GC,RC}(11,8,5)."""

if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from itertools import combinations

N, D, W, M = 11, 8, 5, 15
COMP = str.maketrans("ACGT", "TGCA")
WORDS = [
    "ATATCTCGGAC",
    "CGGTCATATGA",
    "CATATTGGACC",
    "CCGGTAATGAT",
    "TCCGGATGATA",
    "AGTGGTGTCAA",
    "CTTGAACACTC",
    "ACTTGAACTCC",
    "GACTTACTCCA",
    "TGACTATCCAC",
    "GCAATGGCTTA",
    "ATGCAGTTAGC",
    "CTAAGCTTGCA",
    "AATGCGTAGCT",
    "CAATGGAGCTT",
]


def rc(s):
    return s[::-1].translate(COMP)


def distance(s, t):
    return sum(a != b for a, b in zip(s, t, strict=True))


def lower():
    full = WORDS + list(map(rc, WORDS))
    assert len(full) == len(set(full)) == 2 * M
    for x in full:
        assert len(x) == N and set(x) <= set("ACGT")
        assert sum(c in "GC" for c in x) == W
        assert rc(rc(x)) == x and distance(x, rc(x)) >= D
        # Rotate both halves, read from the ends towards the middle.
        assert x[4] + x[:4] + x[5] + x[7:] + x[6] in full
    for x in WORDS:
        for y in WORDS:
            assert x == y or distance(x, y) >= D
            assert distance(x, rc(y)) >= D
    hist = [0] * (N + 1)
    own = [0] * (N + 1)
    for x in WORDS:
        own[distance(x, rc(x))] += 1
    for x, y in combinations(full, 2):
        h = distance(x, y)
        assert h >= D
        hist[h] += 1
    assert sum(hist) == 435 and hist[D:] == [280, 110, 40, 5]
    assert own[9] == 10 and own[11] == 5
    return hist, own


def occupancy(hits, cells):
    q, s = divmod(hits, cells)
    return (cells - s) * q * q + s * (q + 1) ** 2


def dual():
    # Shorten at a fixed literal C or G. Exclude 13 words in that cell.
    assert (N, D, W) == (11, 8, 5)
    h = 13

    def score(r, j, t):
        u, v = 4 - r, 6 - r
        signed_at = v - 2 * t
        at_class = v
        exact_gc = u - j
        return signed_at + at_class + 2 * exact_gc

    diag = score(0, 0, 0)
    allowed = []
    for r in range(5):
        for j in range(5 - r):
            for t in range(7 - r):
                delta = 2 * r + j + t
                assert score(r, j, t) == 2 * (10 - delta)
                if delta >= D:
                    allowed.append(score(r, j, t))
    off = max(allowed)
    floor = occupancy(6 * h, 10) + 2 * occupancy(4 * h, 20)
    ceiling = h * diag + h * (h - 1) * off
    assert (diag, off, floor, ceiling) == (20, 4, 890, 884)
    assert floor > ceiling
    cap = 2 * N * (h - 1)
    upper = cap // (2 * W)
    assert 2 * (upper + 1) * W > cap
    return {
        "shortened_size": h,
        "classes": len(allowed),
        "diagonal": diag,
        "max_off": off,
        "floor": floor,
        "ceiling": ceiling,
        "gap": floor - ceiling,
        "gc_capacity": cap,
        "upper": upper,
    }


# Reduction to a rotation normalized by reversal. The bit attached to
# a permutation records whether it also complements every letter.


def pairings(a, p):
    if not a:
        yield tuple(p)
        return
    for j in range(1, len(a)):
        x, y = a[0], a[j]
        p[x] = y
        p[y] = x
        yield from pairings(a[1:j] + a[j + 1 :], p)


I = tuple(range(11))
P = tuple((i + 1) % 5 + i // 5 * 5 for i in range(10)) + (10,)


def mul(p, q):
    return tuple(p[i] for i in q)


P4 = mul(mul(P, P), mul(P, P))


def reversal_case(r):
    if mul(mul(r, P), r) in [P, P4]:
        return "normal"
    seen = {I: 0}
    Q = [I]
    for a in Q:
        for b in [P, r]:
            w = mul(a, b)
            v = seen[a] ^ (b == r)
            if w in seen:
                assert seen[w] == v
                continue
            if not v and sum(x != y for x, y in enumerate(w)) < 8:
                return "small"
            Q.append(w)
            seen[w] = v
    for q, v in seen.items():
        if v or q == I:
            continue
        q4 = mul(mul(q, q), mul(q, q))
        if mul(q4, q) == I and mul(mul(r, q), r) in (q, q4):
            assert sum(x != y for x, y in enumerate(q)) == 10
            return str(len(Q))
    raise AssertionError()


def reduce_symmetries():
    # Two identical columns in 32 words give eight words with both fixed.
    # On the other nine columns their ordered distance sum is impossible.
    assert 9 * (8**2 - occupancy(8, 4)) < D * 8 * 7
    out = []
    for i in (10, 0):
        counts = Counter(
            reversal_case(r) for r in pairings([x for x in I if x != i], list(I))
        )
        assert sum(counts.values()) == 945
        out.append(dict(counts))
    assert out == [{"normal": 10, "small": 785, "720": 150}, {"small": 925, "110": 20}]
    return out


# Store the left half, the reverse complement of the right half, then
# the central symbol. GC bits are low and TG bits are high.
def rot(x, k):
    return ((x << k) | (x >> (5 - k))) & 31


def act(x, k, z):
    return rot(x & 31, k) | (rot(x >> 5 & 31, z * k % 5) << 5) | (x & 1024)


def mate(x):
    left = 31 | (31 << 11)
    middle = (1 << 10) | (1 << 21)
    return ((x & left) << 5) | ((x & (left << 5)) >> 5) | ((x & middle) ^ (1 << 21))


def dist(x, y):
    u = x ^ y
    return ((u | (u >> 11)) & 2047).bit_count()


def cycles(z):
    # Keep the orientation with middle letter A or C. Compare GC masks
    # first, breaking ties between rotations with the sign mask.
    A = []
    signs = [[act(s, k, z) << 11 for k in range(5)] for s in range(1024)]
    for g in range(2048):
        if g.bit_count() != 5:
            continue
        masks = [act(g, k, z) for k in range(5)]
        if g != min(masks):
            continue
        fixed = masks[1] == g
        for row in signs:
            if fixed and row[0] != min(row):
                continue
            x = g | row[0]
            if dist(x, mate(x)) < D:
                continue
            v = [g0 | s0 for g0, s0 in zip(masks, row, strict=True)]
            if v[1] == x:
                v = [x]
            elif dist(x, v[1]) < D or dist(x, v[2]) < D:
                # Shifts by 3 and 4 are inverses of 2 and 1.
                continue
            other = [mate(t) for t in v]
            if all(dist(x, t) >= D for t in other):
                A.append(v + other)
    assert len(A) == (10296 if z == 1 else 728) and sum(len(v) == 2 for v in A) == 8
    return A


def perm(x, k):
    return sum(((x >> i) & 1) << ((i // 5) * 5 + (k * i) % 5) for i in range(10)) | (
        x & 1024
    )


def count_codes(z):
    A = cycles(z)
    n = len(A)
    ix = {x: i for i, a in enumerate(A) for x in a}
    assert len(ix) == sum(map(len, A))
    H = []
    for k in range(1, 5):
        tab = [perm(x, k) for x in range(2048)]
        for b in range(4):
            t = []
            for a in A:
                x = a[0]
                g = tab[x & 2047]
                s = tab[x >> 11]
                if b & 1:
                    s ^= g & 1023
                if b & 2:
                    s ^= (~g) & 1023
                t.append(g | (s << 11))
            H += [[ix[x] for x in t], [ix[x ^ 2097152] for x in t]]
    # Transport a complete neighbor list by each of the 32 isometries.
    assert all(len(set(p)) == n for p in H)
    adj = [None] * n
    seeds = 0
    for i, a in enumerate(A):
        if adj[i] is not None:
            continue
        seeds += 1
        x = a[0]
        nbr = []
        for j, v in enumerate(A):
            for y in v:
                u = x ^ y
                if ((u | (u >> 11)) & 2047).bit_count() < 8:
                    break
            else:
                nbr.append(j)
        for p in H:
            mask = sum(1 << p[j] for j in nbr)
            assert adj[p[i]] in (None, mask)
            adj[p[i]] = mask
    # Strictly increasing vertex indices enumerate each clique once.
    counts = Counter()

    def go(mask, s):
        while mask:
            bit = mask & -mask
            i = bit.bit_length() - 1
            mask ^= bit
            t = s + len(A[i]) // 2
            counts[t] += 1
            go(mask & adj[i], t)

    go((1 << n) - 1, 0)
    edges = sum(v.bit_count() for v in adj) // 2
    assert (seeds, edges, max(counts), counts[max(counts)]) == (
        (329, 300232, 15, 64) if z == 1 else (27, 2568, 11, 640)
    )
    return {
        "direction": z,
        "vertices": n,
        "seeds": seeds,
        "edges": edges,
        "counts": dict(sorted(counts.items())),
    }


def main():
    hist, own = lower()
    cert = dual()
    hi = cert["upper"]
    assert M <= hi == 26
    record = {
        "table": "GC,RC",
        "n": N,
        "d": D,
        "w": W,
        "size": M,
        "words": WORDS,
        "self_distances": own,
        "unordered_distances": hist,
        "upper_bound": hi,
        "upper_certificate": cert,
        "reversal_cases": reduce_symmetries(),
        "rotation_graphs": [count_codes(1), count_codes(-1)],
    }
    first = json.dumps(record, separators=(",", ":"))
    last = json.dumps({"interval": [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == "__main__":
    main()
