"""Exact lower and upper certificates for the GC,RC cell (9,3,4)."""

if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from itertools import combinations
from math import comb, perm

N, D, W, M = 9, 3, 4, 1664
COMP = str.maketrans("ACTG", "TGAC")
B = (1, 2, 3, 4, 5, 8, 9, 14, 15)
S = (0, 1, 4, 5, 2, 3, 6, 7, 14, 15, 10, 11, 12, 13, 8, 9)
P = (0, 3, 4, 1, 2, 7, 8, 5, 6)
ORDER = (1, 2, 5, 6, 0, 8, 7, 4, 3)
SEEDS = [
    (15, 14),
    (23, 2),
    (39, 8),
    (43, 3),
    (45, 9),
    (46, 5),
    (51, 15),
    (53, 3),
    (54, 6),
    (57, 2),
    (58, 13),
    (71, 4),
    (75, 15),
    (77, 3),
    (78, 10),
    (83, 5),
    (85, 15),
    (86, 8),
    (89, 14),
    (92, 1),
    (99, 9),
    (101, 5),
    (105, 4),
    (106, 0),
    (108, 15),
    (113, 8),
    (114, 2),
    (116, 12),
    (163, 2),
    (165, 14),
    (166, 10),
    (172, 3),
    (195, 8),
    (197, 2),
    (198, 15),
    (201, 9),
    (202, 3),
    (209, 3),
    (212, 9),
    (216, 5),
    (225, 15),
    (226, 5),
    (228, 0),
    (232, 6),
    (323, 2),
    (325, 14),
    (326, 6),
    (332, 9),
    (353, 3),
    (354, 12),
    (356, 8),
    (368, 10),
]


def reflect(mask):
    return sum(((mask >> i) & 1) << p for i, p in enumerate(P))


def partner(g, z):
    return reflect(g), S[z] ^ 1


def rc(x):
    return x[::-1].translate(COMP)


def spell(g, t):
    # Toggle the sign on the right half, so reflection plus a
    # central sign change becomes the usual reverse complement.
    return "".join(
        "ACTG"[(g >> i & 1) + 2 * ((t >> i & 1) ^ (k > 4))] for k, i in enumerate(ORDER)
    )


def construct():
    check = [0]
    for b in B:
        check += [x ^ b for x in check]
    assert all(check[reflect(x) ^ 1] == S[check[x]] ^ 1 for x in range(512))
    rows = [[t for t, z in enumerate(check) if z == s] for s in range(16)]
    assert all(len(row) == 32 for row in rows)
    groups = {}
    reps = []
    for g, z in SEEDS:
        h, y = partner(g, z)
        assert g < h and partner(h, y) == (g, z)
        assert g not in groups and h not in groups
        groups[g] = z
        groups[h] = y
        for t in rows[z]:
            x = spell(g, t)
            assert spell(h, reflect(t) ^ 1) == rc(x)
            reps.append(x)
    assert len(groups) == 104
    return sorted(reps), groups, check, rows


def verify(reps):
    mates = [rc(x) for x in reps]
    all_words = reps + mates
    assert len(reps) == M and len(set(all_words)) == 2 * M
    packed = []
    for x in all_words:
        assert len(x) == N and set(x) <= set("ACGT")
        assert x.count("C") + x.count("G") == W
        assert rc(rc(x)) == x
        g = t = 0
        for c in x:
            g = (g << 1) | (c in "CG")
            t = (t << 1) | (c in "TG")
        packed.append((g, t))
    own = [0] * (N + 1)
    for x, y in zip(reps, mates, strict=True):
        d = sum(a != b for a, b in zip(x, y, strict=True))
        assert d >= D
        own[d] += 1
    # Includes both orientations, all cross comparisons and own mates.
    hist = [0] * (N + 1)
    for (a, b), (c, e) in combinations(packed, 2):
        d = ((a ^ c) | (b ^ e)).bit_count()
        assert d >= D
        hist[d] += 1
    assert sum(hist) == comb(2 * M, 2) and sum(own) == M
    return hist, own


# Independent exchange test adapted from PR 846.
def exchange(groups, low, rows):
    limit = 11
    masks = [g for g in range(512) if g.bit_count() == W]
    neighbors = {}
    inverse = defaultdict(list)
    counts = Counter()
    for g in masks:
        swaps = []
        for h, t in groups.items():
            u = g ^ h
            if u.bit_count() == 2:
                b = u & -u
                swaps.extend((h, v, t ^ low[v]) for v in (0, b, u ^ b, u))
        for s in range(16):
            if groups.get(g) == s:
                continue
            offsets = [(h, v) for h, v, y in swaps if y == s]
            if g in groups:
                offsets.extend((g, v) for v in rows[s ^ groups[g]] if v.bit_count() < D)
            d = len(offsets)
            assert d == len(set(offsets)) and d >= 1
            counts[d] += 32
            if d <= limit:
                neighbors[g, s] = offsets
                for h, v in offsets:
                    inverse[h].append((g, s, v))
    assert sum(counts.values()) == 126 * 512 - 2 * M

    def extend(g, s, offsets):
        # Test a connected component containing the chosen outsider.
        def visit(taken, deleted, pending, forbidden):
            if len(taken) > len(deleted):
                return True
            if pending:
                target = next(iter(pending))
                choices = (target,)
            else:
                choices = deleted
            skip = forbidden.copy()
            for h, t in choices:
                for a, b, u in inverse[h]:
                    if (a, b) not in neighbors:
                        continue
                    x = (a, u ^ t)
                    if x in skip:
                        continue
                    skip.add(x)
                    new = {(p, q ^ x[1]) for p, q in neighbors[a, b]}
                    if len(deleted | new) > limit:
                        continue
                    if all(((p ^ a) | (q ^ x[1])).bit_count() >= D for p, q in taken):
                        if visit(
                            taken + [x],
                            deleted | new,
                            (pending - new) | (new - deleted),
                            skip,
                        ):
                            return True
            return False

        return visit([(g, 0)], set(offsets), set(offsets), {(g, 0)})

    seen = set()
    for x in sorted(neighbors, key=lambda x: -len(neighbors[x])):
        if x in seen:
            continue
        orbit = {x, partner(*x)}
        assert orbit.issubset(neighbors)
        seen.update(orbit)
        assert not extend(*x, neighbors[x])
        for p in orbit:
            del neighbors[p]
    assert not neighbors
    return dict(limit_words=limit, outside_by_hits=dict(sorted(counts.items())))


# Multipliers from the ordinary length-nine certificate in PR 846.
PSD = {
    (0, 1, 0): 118368,
    (0, 1, 1): 31626,
    (0, 1, 2): 5240,
    (0, 1, 3): 714,
    (0, 1, 4): 77,
    (0, 2, 0): 207360,
    (0, 2, 1): 55296,
    (0, 2, 2): 8064,
    (0, 3, 0): 370944,
    (0, 3, 1): 100800,
    (0, 3, 2): 8064,
    (0, 4, 0): 524160,
    (0, 5, 0): 302400,
    (1, 0, 0): 7200,
    (1, 0, 1): 3360,
    (1, 0, 2): 1200,
    (1, 0, 3): 560,
    (1, 1, 0): 177984,
    (1, 1, 1): 48672,
    (1, 1, 2): 7728,
    (1, 1, 3): 504,
    (1, 2, 0): 292320,
    (1, 2, 1): 81760,
    (1, 2, 2): 12600,
    (1, 2, 3): 280,
    (1, 3, 0): 419328,
    (1, 3, 1): 104832,
    (1, 4, 0): 594720,
    (1, 4, 1): 70560,
    (1, 5, 0): 262080,
    (2, 0, 0): 11520,
    (2, 0, 1): 6912,
    (2, 0, 2): 4032,
    (2, 1, 0): 299712,
    (2, 1, 1): 86520,
    (2, 1, 2): 11592,
    (2, 2, 0): 387072,
    (2, 2, 1): 96768,
    (2, 3, 0): 524160,
    (2, 3, 1): 131040,
    (2, 4, 0): 524160,
    (2, 5, 0): 544320,
    (3, 0, 0): 60480,
    (3, 0, 1): 60480,
    (3, 1, 0): 447552,
    (3, 1, 1): 44352,
    (3, 2, 0): 544320,
    (3, 2, 1): 60480,
    (3, 3, 0): 524160,
    (3, 4, 0): 524160,
    (3, 5, 0): 302400,
    (4, 1, 0): 221760,
    (4, 3, 0): 241920,
    (4, 4, 0): 40320,
    (4, 5, 0): 302400,
}
OCC = {(3, 0): 2257920, (3, 2): 1290240}


def kraw(u, j, a):
    return sum((-1) ** i * comb(j, i) * comb(u - j, a - i) for i in range(a + 1))


def score(r, j, t):
    u, v = W - r, N - W - r
    total = 0
    for (a, b, l), weight in PSD.items():
        if a > u or b > v:
            continue
        contrast = sum(
            (-1) ** i
            * comb(l, i)
            * perm(r, i) ** 2
            * perm(u - a, l - i)
            * perm(v - b, l - i)
            for i in range(l + 1)
        )
        total += weight * kraw(u, j, a) * kraw(v, t, b) * contrast
    for (a, b), weight in OCC.items():
        total += weight * comb(u - j, a) * comb(v - t, b)
    return total


def upper():
    # If there were 2413 or more representatives, take exactly 2413.
    m = 2 * 2413
    assert (N, D, W) == (9, 3, 4)
    assert all(type(c) is int and c > 0 for c in (*PSD.values(), *OCC.values()))
    assert all(
        0 <= a <= W and 0 <= b <= N - W and 0 <= l <= min(W - a, N - W - b)
        for a, b, l in PSD
    )
    assert all(0 <= a <= W and 0 <= b <= N - W for a, b in OCC)
    floor = 0
    for (a, b), weight in OCC.items():
        bins = comb(N, a) * comb(N - a, b) * 2 ** (a + b)
        hits = m * comb(W, a) * comb(N - W, b)
        q, s = divmod(hits, bins)
        floor += weight * ((bins - s) * q * q + s * (q + 1) ** 2)
    diag = score(0, 0, 0)
    outside = [
        score(r, j, t)
        for r in range(min(W, N - W) + 1)
        for j in range(W - r + 1)
        for t in range(N - W - r + 1)
        if 2 * r + j + t >= D
    ]
    off = max(outside)
    ceiling = m * diag + m * (m - 1) * off
    assert floor > ceiling
    return dict(
        excluded_words=m,
        types=len(outside),
        diagonal=diag,
        max_off=off,
        floor=floor,
        ceiling=ceiling,
        gap=floor - ceiling,
        upper=m // 2 - 1,
    )


def main():
    reps, groups, check, rows = construct()
    hist, own = verify(reps)
    cert = upper()
    assert M <= cert["upper"] == 2412
    stats = exchange(groups, check, rows)
    result = dict(
        table="GC,RC",
        n=N,
        d=D,
        w=W,
        size=M,
        words=reps,
        unordered_distances=hist,
        self_distances=own,
        upper_bound=cert["upper"],
        upper_certificate=cert,
        exchange=stats,
    )
    first = json.dumps(result, separators=(",", ":"))
    last = json.dumps({"interval": [str(M), str(cert["upper"])]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == "__main__":
    main()
