"""One GC,RC cell. The second line is the certified interval."""

if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from itertools import combinations
from math import comb

N, D, W, M = 9, 6, 4, 22
COMP = str.maketrans("ACGT", "TGCA")
WORDS = [
    "CGGGTATAA",
    "CCCCTTATA",
    "ATTTTGCGC",
    "AAAATCGCC",
    "ATCACGGTA",
    "AAGTCCCAA",
    "CCATAGGAA",
    "CGTAACCTA",
    "ATCGAAACC",
    "AAGCATTGC",
    "ACAGGTTCA",
    "AGTCGAAGA",
    "GACTTGTCA",
    "TCTGATCAC",
    "CACTACAGT",
    "AGACTTCAG",
    "GAAGAACGA",
    "TGCATGAAC",
    "CATCTACCT",
    "ACCAACTAG",
    "CTTAGAGAC",
    "CAATGTCTC",
]


def mate(x):
    return x[::-1].translate(COMP)


def hamming(x, y):
    return sum(a != b for a, b in zip(x, y, strict=True))


def pack(x):
    return sum(((a in "CG") + 512 * (a in "TG")) << i for i, a in enumerate(x))


def verify():
    mates = [mate(x) for x in WORDS]
    full = WORDS + mates
    assert len(WORDS) == M and len(set(full)) == 2 * M
    for x in full:
        assert len(x) == N and set(x) <= set("ACGT")
        assert x.count("C") + x.count("G") == W and mate(mate(x)) == x
    own = [0] * (N + 1)
    hist = [0] * (N + 1)
    for x, y in zip(WORDS, mates, strict=True):
        d = hamming(x, y)
        assert d >= D
        own[d] += 1
    for x, y in combinations(full, 2):
        d = hamming(x, y)
        assert d >= D
        hist[d] += 1
    assert sum(hist) == comb(2 * M, 2) and sum(own) == M

    # The symmetry is descriptive. No distance is inferred from it.
    def flip(x):
        return "".join(
            mate(c) if i in (2, 3, 4, 6, 7, 8) else c for i, c in enumerate(x, 1)
        )

    assert {flip(x) for x in full} == set(full)
    assert len({min(x, flip(x), mate(x), flip(mate(x))) for x in full}) == 11
    return hist, own


def rc(x):
    return int(f"{x & 511:09b}"[::-1], 2) + 512 * (511 ^ int(f"{x >> 9:09b}"[::-1], 2))


def dist(x, y):
    z = x ^ y
    return ((z | z >> 9) & 511).bit_count()


def exchanges(X, k):
    V = []
    W = []
    H = []
    ct = Counter()
    for g in range(512):
        if g.bit_count() != 4:
            continue
        for s in range(512):
            x = g + 512 * s
            y = rc(x)
            if x >= y or dist(x, y) < 6 or x in X or y in X:
                continue
            m = sum(1 << i for i, a in enumerate(X) if dist(a, x) < 6 or dist(a, y) < 6)
            ct[m.bit_count()] += 1
            if m.bit_count() <= k:
                V.append(x)
                W.append(y)
                H.append(m)
    assert ct[0] == 0
    # Place the least constrained candidates at low bit indices.
    order = sorted(range(len(V)), key=lambda i: H[i].bit_count())
    V = [V[i] for i in order]
    W = [W[i] for i in order]
    H = [H[i] for i in order]
    A = [
        sum(1 << j for j, m in enumerate(H) if not (m >> i & 1)) for i in range(len(X))
    ]
    counts = [0] * (k + 1)

    # The class and sign bits for one letter are nine places apart.
    def symbol(x, i):
        return (x >> i) & 513

    def symbols(U):
        out = []
        for i in range(9):
            out.append(
                {
                    a: sum(1 << j for j, x in enumerate(U) if symbol(x, i) == a)
                    for a in (0, 1, 512, 513)
                }
            )
        return out

    def bad(x, Q):
        # At least 1, 2, 3 or 4 matches among positions seen so far.
        a = b = c = d = 0
        for i, Z in enumerate(Q):
            u = Z[symbol(x, i)]
            d |= c & u
            c |= b & u
            b |= a & u
            a |= u
        return d

    p = symbols(V)
    q = symbols(W)
    adj = [((1 << i) - 1) & ~(bad(x, p) | bad(x, q)) for i, x in enumerate(V)]

    def clique(t, n):
        if n == 1:
            return bool(t)
        while t.bit_count() >= n:
            i = t.bit_length() - 1
            if clique(t & adj[i], n - 1):
                return True
            t ^= 1 << i
        return False

    def walk(i, h, t):
        # For each selected pair, retain it or spend one deletion.
        if t.bit_count() <= h:
            return
        if i == len(X):
            counts[h] += 1
            assert not clique(t, h + 1)
            return
        walk(i + 1, h, t & A[i])
        if h < k:
            walk(i + 1, h + 1, t)

    walk(0, 0, (1 << len(V)) - 1)
    return {
        "limit_pairs": k,
        "outsiders_by_conflicts": dict(sorted(ct.items())),
        "clique_tests": counts,
    }


def balanced(hits, bins):
    q, s = divmod(hits, bins)
    return (bins - s) * q * q + s * (q + 1) ** 2


def block(w, closed, m):
    # Fix the two endpoints. For a closed block we take whole pairs.
    assert 0 <= w <= 7 and (not closed or m % 2 == 0)
    v = 7 - w

    def score(r, j, t):
        u, z = w - r, v - r
        # Gram terms from the two letter signs and the class contrasts.
        psd = 7 * (u - 2 * j + z - 2 * t) + 2 * (u * z - r * r)
        hits = u - j + z - t
        assert psd == 14 * hits - w * w - v * v
        return psd + 28 * hits

    front = [
        (2 * r + j + t, score(r, j, t))
        for r in range(min(w, v) + 1)
        for j in range(w - r + 1)
        for t in range(v - r + 1)
        if 2 * r + j + t >= D
    ]
    off = max(s for _, s in front)
    own = max(s for d, s in front if d % 2)
    # Exactly m ordered own-mate incidences in a closed block.
    p = m if closed else 0
    ceiling = m * score(0, 0, 0) + (m * (m - 1) - p) * off + p * own
    floor = 28 * (balanced(m * w, 14) + balanced(m * v, 14))
    assert floor > ceiling
    return {
        "weight": w,
        "closed": closed,
        "excluded": m,
        "types": len(front),
        "diagonal": score(0, 0, 0),
        "off": off,
        "own": own,
        "floor": floor,
        "ceiling": ceiling,
        "gap": floor - ceiling,
        "cap": m - (2 if closed else 1),
    }


def upper():
    assert (N, D, W) == (9, 6, 4)
    cases = {}
    caps = {}
    for a in "ACGT":
        for b in "ACGT":
            w = W - (a in "CG") - (b in "CG")
            closed = mate(a + b) == a + b
            m = {
                (4, False): 8,
                (4, True): 6,
                (3, False): 8,
                (2, False): 5,
                (2, True): 4,
            }[w, closed]
            cases[w, closed] = block(w, closed, m)
            caps[a + b] = cases[w, closed]["cap"]
    assert len(caps) == 16 and sum(caps.values()) == 90
    return {
        "blocks": list(cases.values()),
        "caps": caps,
        "upper": sum(caps.values()) // 2,
    }


def main():
    hist, own = verify()
    cert = upper()
    assert M <= cert["upper"] == 45
    X = list(map(pack, WORDS))
    assert all(rc(x) == pack(mate(y)) for x, y in zip(X, WORDS, strict=True))
    stats = exchanges(X, 7)
    result = {
        "table": "GC,RC",
        "n": N,
        "d": D,
        "w": W,
        "size": M,
        "words": WORDS,
        "unordered_distances": hist,
        "self_distances": own,
        "upper_bound": cert["upper"],
        "upper_certificate": cert,
        "exchange": stats,
    }
    first = json.dumps(result, separators=(",", ":"))
    last = json.dumps({"interval": [str(M), str(cert["upper"])]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == "__main__":
    main()
