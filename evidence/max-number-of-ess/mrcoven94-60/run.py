"""Exact finite ESS bounds for 58 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial

comb = cache(comb)
N = 58
L = 10**15
E = 10**42
M = 19 * L * E**2
BITS = (1, 2, 4, 8, 16)
D = (252434, 252434, -460066, 35283, -80085)
# Column mask: multiplicity, pair corrections in row order, cell bonuses.
DATA = {
    7: (2, (17310349, 15172849, 16095717), (1000000, 1000000, 820000, 0, 0)),
    13: (3, (15770000, 16550349, 16692849), (1000000, 0, 1000000, 1000000, 0)),
    14: (2, (14250000, 15030349, 15552849), (0, 1000000, 917143, 977143, 0)),
    21: (2, (14898033, 15447684, 18321434), (1000000, 0, 834464, 0, 838750)),
    22: (3, (18077151, 18294283, 19000000), (0, 881429, 1000000, 0, 968571)),
    25: (3, (17256066, 17371434, 17154283), (962857, 0, 0, 1000000, 1000000)),
    26: (3, (17717500, 17371434, 17154283), (0, 961429, 0, 1000000, 1000000)),
    27: (1, (17283217, 17256066, 17371434, 17717500, 17371434, 17154283), (962857, 961429, 0, 1000000, 1000000)),
}
COLS = tuple(z for z, (count, _, _) in DATA.items() for _ in range(count))
ROWS = {z: tuple(i for i in range(5) if z & BITS[i]) for z in DATA}
P = {}
J = {}
for z, (_, hs, bonuses) in DATA.items():
    J[z] = bonuses
    for (i, j), h in zip(combinations(ROWS[z], 2), hs, strict=True):
        P[z, i, j] = P[z, j, i] = L + 5 * h


def matrix():
    cells = [(i, c) for c, z in enumerate(COLS) for i in ROWS[z]]
    u = [(M // (19 * L)) * (3 * L - 4 * d) for d in D]
    v = [u[i] + J[COLS[c]][i] for i, c in cells]
    return tuple(
        tuple(v[a] + v[b] - M * (i == j) - M * (c == k)
              - (P[COLS[c], i, j] if c == k and i != j else 0)
              for b, (j, k) in enumerate(cells))
        for a, (i, c) in enumerate(cells)
    )


def trees():
    # Orient each tree away from row zero. Attach the exact target
    # mass on its child side in units of 1/(19L).
    for edges in combinations(combinations(range(5), 2), 4):
        seen = {0}
        order = []
        for _ in range(4):
            for i, j in edges:
                if (i in seen) != (j in seen):
                    if j in seen:
                        i, j = j, i
                    order.append((i, j))
                    seen.add(j)
        if len(seen) != 5:
            continue
        rem = [4 * (L // 5 - d) for d in D]
        tree = []
        for i, j in reversed(order):
            x = rem[j]
            assert L // 6 < x < L - L // 6
            tree.append((i, j, x))
            rem[i] -= L - x
        assert rem[0] == 0
        yield tuple(reversed(tree))


@cache
def fill(cols, quotas):
    if not cols:
        return int(not any(quotas))
    return sum(fill(cols[:-1], quotas[:i] + (quotas[i] - 1,) + quotas[i + 1:])
               for i in ROWS[cols[-1]] if quotas[i])


@cache
def placements(sorted_types):
    cols = list(COLS)
    ways = 1
    for z in sorted_types:
        ways *= cols.count(z)
        if not ways:
            return 0
        cols.remove(z)
    return ways * fill(tuple(cols), (3,) * 5)


def check(tree, types):
    # Center the row terms at row zero. Compute their estimates
    # and all payoff gaps in units of 1/(19L).
    w = [0] * 5
    for (i, j, x), z in zip(tree, types):
        w[j] = w[i] + 19 * L * (J[z][i] - J[z][j]) + P[z, i, j] * (L - 2 * x)
    good = True
    for (i, j, x), z in zip(tree, types):
        active = w[i] + 19 * L * J[z][i] - P[z, i, j] * x
        assert active == w[j] + 19 * L * J[z][j] - P[z, i, j] * (L - x)
        for k in ROWS[z]:
            if k != i and k != j:
                gap = (active - w[k] - 19 * L * J[z][k]
                       + P[z, i, k] * (L - x) + P[z, j, k] * x)
                assert gap != 0
                if gap < 0:
                    good = False
    # Check even the singleton types that cannot occur in this placement.
    for z, rows in ROWS.items():
        for i in rows:
            for k in rows:
                if i != k:
                    assert w[i] - w[k] + 19 * L * (J[z][i] - J[z][k]) + L * P[z, i, k] > 0
    return good


def lower():
    assert len(COLS) == 19 and len(D) == 5 and sum(D) == 0 and L % 5 == 0
    assert all(0 < p < 2 * L for p in P.values())
    assert all(abs(x) < L for row in J.values() for x in row)
    A = matrix()
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(a) is int for row in A for a in row)
    # Bounds for the comparison point, component test, leaf quotas,
    # face curvature, edge positivity and the scaled gap error.
    assert M >= 6 * L * E**2 and M % (19 * L) == 0
    assert 19 * L > 20000 * 4 * max(map(abs, D)) and E > 20000
    assert 2 * 24 * 95 < 20000 and 4 * (20000 - 19) * 5 > 19 * 20000 + 190
    assert M > 2 * L * 23**2 * 24 and E > 24 * 19 * 6
    assert 19 * L * 11 * 2 * L * 24 < E
    nt = reps = accepted = raw = total = 0
    for tree in trees():
        nt += 1
        choices = [[z for z in DATA if i in ROWS[z] and j in ROWS[z]]
                   for i, j, _ in tree]
        for types in product(*choices):
            count = placements(tuple(sorted(types)))
            if not count:
                continue
            reps += 1
            raw += count
            if check(tree, types):
                accepted += 1
                total += count
    assert (nt, reps, accepted) == (125, 5216, 4844)
    assert (raw, total) == (15441783200, 14595339056)
    fill.cache_clear()
    placements.cache_clear()
    return total


@cache
def weight(p, s):
    assert 0 < s < N - p
    return factorial(N) // factorial(p + s) * factorial(s)


def allocation(m, e, f, forest, scores):
    # Each rational slope gives an independent incidence bound.
    low = max(0, 2 * e - m)
    high = e - int(forest and e > 0)
    if e == 1:
        high = 0
    elif e == 2:
        high = 1
    if not f:
        a, b, c = (row[0] for row in scores)
        slope = a - 2 * b + c
        return (m - 2 * e) * a + 2 * e * b + max(low * slope, high * slope)
    best = None
    prices = set()
    for row in scores:
        prices.add((row[-1] - row[0], len(row) - 1))
    for num, den in prices:
        a, b, c = [max(den * y - num * j for j, y in enumerate(row)) for row in scores]
        slope = a - 2 * b + c
        val = (
            (m - 2 * e) * a + 2 * e * b + max(low * slope, high * slope) + 2 * f * num
        ) // den
        if best is None or val < best:
            best = val
    return best


@cache
def units(s, a, r):
    # First r-subsets containing one side, last ones containing the other.
    return (comb(s - a, r - a) if r >= a else 0) + (
        comb(a, r - (s - a)) if r >= s - a else 0
    )


@cache
def prices(p, cap):
    # Nonnegative prices in doubled weight units.
    cost = {}
    for r in range(cap // 2, 0, -1):
        t = 0
        for s in (2 * r, 2 * r + 1):
            if 3 <= s <= cap:
                for a in range(r + 1):
                    c = units(s, a, r)
                    v = 2 * weight(p, s) - sum(
                        y * units(s, a, i) for i, y in cost.items()
                    )
                    t = max(t, (v + c - 1) // c)
                    assert t * c >= v
        assert t >= 0
        if t:
            cost[r] = t
    excess = min(
        sum(t * units(s, 0, r) for r, t in cost.items()) - 2 * weight(p, s)
        for s in range(3, cap + 1)
    )
    assert excess >= 0
    return cost, excess


@cache
def occurrences(p, m, h):
    cap = min(N - p - 1, m - h)
    extra = 0
    if cap >= 3:
        cost, excess = prices(p, cap)
        # First and last have equal capacities, cancelling the
        # factor of two in the price constraints.
        k = m - h
        extra = sum(
            t * (comb(k, r) + h * comb(k - 1, r - 1) if r > 1 else k)
            for r, t in cost.items()
        )
        # At least ceil(h/2) pair occurrences are unused per direction.
        loss = ((h + 1) // 2) * cost.get(2, 0)
        extra = max(weight(p, 3), extra - excess - loss)
    return extra


@cache
def ordered(p, m, b):
    if m < 2 or p >= N - 2:
        return (0,)
    rows = [ordered(p + 1, m - 1 - j, j) for j in range(3)]
    scores = tuple([max(row)] for row in rows)
    out = []
    for e in range(min(m - int(b > 0), comb(m, 2)) + 1):
        h = max(0, e + b - 2)
        best = allocation(m, e, 0, b > 0, scores)
        # At shallow depths the vertex bound alone suffices.
        if p >= 20:
            best = min(best, occurrences(p, m, h))
        out.append(e * weight(p, 2) + best)
    return tuple(out)


def cycle_charge(m, e, two):
    # With no leaves, use n_l = l+1 unless the prefix saturates.
    # Each saturation changes only two ranks. Optimize the gains
    # with no consecutive saturations, forcing the last one if h=pos.
    c = m - e
    best = 0
    for h in range(e // 2 + 1):
        pos = e - h

        def cap(r):
            return max(0, c - 1 + min(h, max(0, r - 2)))

        base = sum(two[cap(r)] for r in range(1, pos + 1))
        prev = curr = 0
        for l in range(1, h + 1):
            neg = m - 3 - l
            assert neg >= 0
            base += two[neg]
            take = 0
            if l != 1 and l != pos - 1:
                take = prev + two[neg + 1] - two[neg]
                if l < pos:
                    r = l + 1
                    new = max(0, c - 1 + l)
                    take += two[new] - two[cap(r)]
            else:
                assert l < pos
            prev, curr = curr, take if l == pos else max(curr, take)
        best = max(best, base + curr)
    return best


@cache
def leaf_caps(m, e, a):
    cases = []
    b = e - a // 2
    c = m - a - b
    for h in range(a + b + 1):
        pos = a + b - h
        if min(2 * pos, pos + b) < e:
            continue
        # Split the h negative coordinates by their pair degrees.
        for d in range(max(0, h - b), min(a, h) + 1):
            high = b - (h - d)
            needs = []
            for k in range(1, h + 1):
                edges = k + max(0, k - d)
                needs.append(max(1 + int(k > d), (edges + 1) // 2, edges - high))
            if needs and needs[-1] > pos:
                continue
            neg = [max(0, m - 2 - n) for n in needs]
            nonneg = [max(0, bisect_left(needs, r) + c - 1) for r in range(1, pos + 1)]
            cases.append((neg, d, nonneg))
    return cases


def adjusted(p, j, k, x):
    # When expanding an isolate at 26, move one third of the next
    # link contributions at old nonisolates to their depth-26 links.
    # Only residual sizes >= 4 at depth 26 are affected.
    if p == 27 and j:
        return x - x // 3
    if p == 26:
        return x + (x - k * weight(p + 1, 2) + 2) // 3
    return x


@cache
def ranked(p, m, width, i, t):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        rows = [ordered(p + 1, m - 1 - g - j, g) for j in range(width)]
        # Maximize over j first, then sweep the prefix and suffix of k.
        peak = [
            max(adjusted(p, j, k, row[k]) + w * j
                for j, row in enumerate(rows) if k < len(row))
            for k in range(len(rows[0]))
        ]
        prefix = [max(peak[:r + 1]) for r in range(m)]
        for r in reversed(range(len(peak) - 1)):
            prefix[r] = max(prefix[r], prefix[r + 1] - t)
        scores.append(prefix)
    return scores


@cache
def charge_at(p, m, e, width, a, i):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = z if not a else 3 * z // 4
    one, two = ranked(p, m, width, i, t)

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted((one[r] - two[r] for r in caps), reverse=True)
        return sum(two[r] for r in caps) + sum(gains[:leaves])

    if a:
        cases = leaf_caps(m, e, a)
        charge = max(part(n, d) + part(u, a - d) for n, d, u in cases)
    else:
        charge = cycle_charge(m, e, two)
    iso = max(child_max(p, m, 0, j) + 4 * t + w * j for j in range(width))
    return charge + 3 * a * t, iso, w


@cache
def child_max(p, m, g, j):
    row = ordered(p + 1, m - 1 - g - j, g)
    return max(adjusted(p, j, k, x) for k, x in enumerate(row))


def sharp(p, m, e, f, free, width, scores, floor):
    # Include the case of at most one positive direction.
    best = max(ordered(p, m, 0)[e], floor)
    slopes = (85, 90, 80, 75, 95, 100, 105, 110) if p == 27 else (14, 12, 15, 10, 13, 11)
    if width == 1:
        slopes = (0,)
    for b in reversed(range(max(0, 2 * e - m), e + 1)):
        a = 2 * (e - b)
        c = m - a - b
        # Ignore forbidden degrees to skip cases already covered.
        coarse = a * max(scores[1]) + b * max(scores[2]) + c * max(scores[0])
        if e * weight(p, 2) + coarse <= best:
            continue
        val = coarse
        for i in slopes:
            charge, iso, w = charge_at(p, m, e, width, a, i)
            val = min(val, charge + c * max(iso, free) - 2 * f * w)
            if e * weight(p, 2) + val <= best:
                break
        best = max(best, e * weight(p, 2) + val)
    return best


@cache
def general(p, f=0):
    # Only a vertex incident to neither graph needs general recursion.
    # Keep the union of all forbidden layers since depth 26.
    m = N - p
    if m <= 2:
        return 0
    if f and not 27 <= p <= 30:
        return general(p)
    width = 1 + min(f, max(0, 2 * (p - 26)))
    best = 0
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e + f)
        scores = [
            [child_max(p, m, g, j) if g or j else free
             for j in range(width)]
            for g in range(3)
        ]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 26 <= p <= 30 and e >= 3:
            value = min(value, sharp(p, m, e, f, free, width, scores, best))
        best = max(best, value)
    return best


def upper():
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert 583947 * total == 1958871676299810900421 * factorial(N)
    assert cases == (3354536758130122, 329012470884826, 211149055895052)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo**24 > 15120**N and 14500000000 <= lo <= hi
    assert comb(N, 29) == 30067266499541040
    assert 10000 * hi <= 1116 * comb(N, 29)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
