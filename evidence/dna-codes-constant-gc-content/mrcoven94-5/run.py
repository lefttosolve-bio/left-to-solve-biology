"""Certified bounds on A_4^{GC,RC}(18,14,9) and a symmetry restriction."""
import json
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, groupby, permutations, product
from math import comb

if not __debug__:
    raise SystemExit(1)

N, D, W = 18, 14, 9
BASES = "ACGT"
COMP = str.maketrans(BASES, "TGCA")
SEEDS = (
    "ACCGGTTAGGCTTTGGTT",
    "GGCAAGGATGAGATAAGC",
    "TGACCGTTCCGTCTCATA",
    "GTCCCTACAACCAGACTA",
)


def rc(x):
    return x[::-1].translate(COMP)


def rotate(x):
    left = "".join(x[i+1:i+3] + x[i] for i in (0, 3, 6))
    right = "".join(x[i+2] + x[i:i+2] for i in (9, 12, 15))
    return left + right


def distance(x, y):
    return sum(a != b for a, b in zip(x, y))


def witness():
    words = []
    for seed in SEEDS:
        x = seed
        for _ in range(3):
            words.append(x)
            x = rotate(x)
        assert x == seed
    doubled = words + [rc(x) for x in words]
    assert len(set(words)) == len(words) == 12
    assert len(set(doubled)) == len(doubled) == 24
    for x in doubled:
        assert len(x) == N and set(x) <= set(BASES)
        assert sum(a in "CG" for a in x) == W
        assert rc(rc(x)) == x and rotate(x) in doubled
    distances = Counter(distance(x, y) for x, y in combinations(doubled, 2))
    assert min(distances) >= D and distances == {14: 264, 16: 12}
    assert all(distance(x, rc(y)) >= D for x, y in product(words, repeat=2))
    assert all(Counter(c) == dict.fromkeys(BASES, 6) for c in zip(*doubled))
    assert N * 6 > len(doubled) * (N - D)
    return words


def column_slack(m, expected):
    costs = {}
    for a in range(m + 1):
        for c in range(m - a + 1):
            for g in range(m - a - c + 1):
                h = (a, c, g, m - a - c - g)
                costs[h] = sum(comb(v, 2) for v in h)
    assert len(costs) == comb(m + 3, 3)
    least = min(costs.values())
    assert {tuple(sorted(h)) for h in costs if costs[h] == least} == {expected}
    return comb(m, 2) * (N - D) - N * least


def upper_bound():
    # Any larger code contains a 15-word subset whose doubling has 30 rows.
    assert D > 0 and N - D == 4
    assert column_slack(30, (7, 7, 8, 8)) == -24
    assert column_slack(28, (7, 7, 7, 7)) == 0
    assert column_slack(26, (6, 6, 7, 7)) == 4
    return 14


# Additional result only. The unrestricted upper bound does not rely on it.
def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


def standard(v):
    # Sort within the two pairs of symbols and then sort the three blocks.
    blocks = [tuple(sorted(v[i:i+2]) + sorted(v[i+2:i+4])) for i in (0, 4, 8)]
    return sum(sorted(blocks), ())


def profiles():
    ref = (1, 1, 0, 0) * 3
    hist = [v for v in product(range(7), repeat=4) if sum(v) == 6]
    assert min(dot(v, v) for v in hist) == 10
    levels = [v for v in hist if dot(v, v) <= 38 - 2 * 10]
    rows = set()
    for a, b, c in product(levels, repeat=3):
        v = a + b + c
        if dot(v, v) == 38 and dot(v, ref) == 8:
            rows.add(v)

    # The fixed pair contributes ref to the column histograms.
    extras = set(permutations((0, 0, 1, 1)))
    totals = [tuple(6 + i - p for i, p in zip(a + b + c, ref))
              for a, b, c in product(extras, repeat=3)]
    totals = [h for h in totals if dot(h, ref) == 32]
    assert len(rows) == 2661 and len(totals) == 51
    for x in sorted(set(map(standard, rows))):
        rest = sorted(y for y in rows if standard(y) >= x and dot(x, y) == 24)
        for h in totals:
            if dot(h, x) != 110:
                continue
            opts = [y for y in rest if dot(y, h) == 110]
            for y, z in combinations(opts, 2):
                if dot(y, z) != 24:
                    continue
                w = tuple(i-j-k-l for i, j, k, l in zip(h, x, y, z))
                if w > z and w in rows and standard(w) >= x:
                    assert all(dot(w, t) == 24 for t in (x, y, z))
                    yield x, y, z, w


@cache
def blocks(h, first):
    # One bit per (position, symbol). A bit intersection counts agreements.
    letters = tuple(i for i, n in enumerate(h) for _ in range(n))
    groups = defaultdict(list)
    for b in sorted(set(permutations(letters))):
        orb = tuple(sum(1 << (4*i + b[(i+j) % 6]) for i in range(6)) for j in range(6))
        v = orb[0]
        if first and v > min(orb[::2]):
            continue
        # Fixed word 010101, followed by self comparisons at offsets 1, 2, 3.
        key = tuple((v & t).bit_count() for t in (0x212121, *orb[1:4]))
        groups[key].append(orb)
    return groups


@cache
def seeds(h, first):
    a, b, c = (blocks(h[i:i+4], first) for i in (0, 4, 8))
    result = []
    for u, left in a.items():
        for v, middle in b.items():
            need = tuple(4-i-j for i, j in zip(u, v))
            for p, q, r in product(left, middle, c.get(need, ())):
                if not first and r[0] > min(r):
                    continue
                s = tuple(i + (j << 24) + (k << 48) for i, j, k in zip(p, q, r))
                if first or s[0] == min(s):
                    result.append(s)
    return result


def minimal(group):
    # Choose a small first domain, then deduplicate equivalent profiles.
    x = min(group, key=lambda v: (len(seeds(standard(v), True)), standard(v)))
    target = standard(x)
    others = []
    for base in permutations((0, 4, 8)):
        for flips in product(range(4), repeat=3):
            order = []
            for i, f in zip(base, flips):
                a, b = f & 1, f >> 1
                order.extend((i+a, i+1-a, i+2+b, i+3-b))
            if tuple(x[i] for i in order) == target:
                others.append(tuple(sorted(tuple(y[i] for i in order)
                                           for y in group if y != x)))
    return (target, *min(others))


def canonical(a):
    # Reflect all blocks about position zero or choose an odd shift of the
    # first representative. Restore independent even-shift minima afterwards.
    def reflect(v):
        return sum(((v >> (4*i)) & 15) << (4*((-i) % 6)) for i in range(6))

    def norm(s):
        return sum(min((v >> k) & 0xffffff for v in s) << k for k in (0, 24, 48))

    rev = [sum(reflect(t >> k) << k for k in (0, 24, 48)) for t in a]
    return a[0] <= min(norm(a[1::2]), norm(rev[::2]), norm(rev[1::2]))


def neighbors(a, pool):
    u, v, w, x, y, z = a
    return [b for b in pool
            if ((t := b[0]) & u).bit_count() == 4 and (t & v).bit_count() == 4
            and (t & w).bit_count() == 4 and (t & x).bit_count() == 4
            and (t & y).bit_count() == 4 and (t & z).bit_count() == 4]


def exclude_four_orbits():
    raw = list(profiles())
    cases = sorted(set(map(minimal, raw)))
    assert len(raw) == 1914 and len(cases) == 710
    for x, group in groupby(cases, key=lambda t: t[0]):
        seeds.cache_clear()
        anchors = [a for a in seeds(x, True) if canonical(a)]

        @cache
        def pairs(y):
            pool = seeds(y, False)
            return [neighbors(a, pool) for a in anchors]

        for _, y, z, w in group:
            for left, middle, right in zip(pairs(y), pairs(z), pairs(w)):
                if not left or not middle or not right:
                    continue
                for b in left:
                    for c in neighbors(b, middle):
                        assert not neighbors(c, neighbors(b, right))


def symmetry_bound():
    # Odd prime order actions commuting with reversal permute nine pairs.
    # Each nontrivial cycle on pairs gives two position cycles of length p.
    # If every word were fixed, the symbols on two cycles would
    # distinguish all rows since agreeing on both costs at least six.
    assert len(BASES)**2 < 26 and 2*3 > N - D
    possible = []
    for p in (3, 5, 7):
        for k in range(1, 10):
            fixed = N - 2*p*k
            if fixed < 0:
                continue
            # The minimum total agreements of p shifts at a moving column.
            q, r = divmod(p, 4)
            repeats = 4*comb(q, 2) + r*q
            if fixed*comb(p, 2) + (N-fixed)*repeats <= 4*comb(p, 2):
                possible.append((p, k))
    assert possible == [(3, 3)]
    # For a fixed word its mate agrees in a multiple of six positions.
    assert [m for m in range(0, 5) if m % 6 == 0] == [0]
    for size, slack, required in ((28, 0, []), (26, 4, [1])):
        pairs = [k for k in range(size + 1)
                 if 2*k <= size and (size - 2*k) % 6 == 0 and 4*k <= slack]
        assert pairs == required
    exclude_four_orbits()


if __name__ == "__main__":
    code = witness()
    upper = upper_bound()
    symmetry_bound()
    print(json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W, "words": code}))
    print(json.dumps({"interval": [str(len(code)), str(upper)]}))
