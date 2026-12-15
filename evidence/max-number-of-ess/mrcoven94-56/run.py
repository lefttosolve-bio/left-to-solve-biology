"""Exact finite ESS bounds for 55 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations
from math import comb, factorial

comb = cache(comb)

N = 55
BITS = (1, 2, 4, 8, 16)
Q = (2, 3, 3, 3, 3)
COLUMNS = (7, 7, 13, 13, 14, 14, 21, 21, 22, 22, 25, 25, 26, 26, 26, 26, 27, 28)
D = (25, 30, -51, -1, -3)
H = (11, -66, -11, -11, -64, -4, 5, 274, 47, -25)
L = 1000000
M = 18 * L * 1000000000


def matrix(cells):
    dist = [[0] * 5 for _ in BITS]
    for (i, j), h in zip(combinations(range(5), 2), H):
        dist[i][j] = dist[j][i] = L + 5 * h
    reward = [M // (18 * L) * (L * q - 4 * d) for q, d in zip(Q, D)]
    return tuple(
        tuple(reward[i % 5] + reward[j % 5] - M * (i % 5 == j % 5)
              - (M + dist[i % 5][j % 5]) * (i // 5 == j // 5)
              for j in cells)
        for i in cells
    )


def trees():
    edges = [u | v for u, v in combinations(BITS, 2)]
    for tree in combinations(edges, 4):
        reached = 1
        for _ in range(4):
            for edge in tree:
                if reached & edge:
                    reached |= edge
        if reached == 31:
            yield tree


def lower():
    assert len(COLUMNS) == 18 and sum(Q) == 14 and len(D) == len(Q) == 5
    keep = [i for i in range(90) if COLUMNS[i // 5] & BITS[i % 5]]
    A = matrix(keep)
    full = matrix(range(90))
    assert len(A) == N and A == tuple(zip(*A))
    assert full == tuple(zip(*full))
    assert all(type(x) is int for row in A for x in row)
    assert all(
        A[i][j] == full[u][v] for i, u in enumerate(keep) for j, v in enumerate(keep)
    )
    # Strict curvature on cycles and quantitative margin bounds.
    assert len(H) == 10 and sum(D) == 0 and max(map(abs, D)) <= 300
    assert all(abs(5 * h) <= 3250 for h in H)
    assert M % (18 * L) == 0 and 2 * L * 20000**2 <= M
    # Target row masses in units of 1/(18 L), with nominal values in 1/90.
    target = tuple(L * q + 4 * (L // 5 - d) for q, d in zip(Q, D))
    assert L % 5 == 0 and sum(target) == 18 * L
    for q, t in zip(Q, target):
        assert abs(5 * t - (5 * q + 4) * L) * 20000 <= 90 * L
        assert (q + 1) * 5 * (20000 - 18) > (5 * q + 4) * 20000 + 180
    assert 2 * 23 * 90 < 20000
    # Feasible comparison point. Four split columns form a star about row 0.
    leaves = (0, 0, 2, 2, 1, 1, 2, 2, 1, 4, 3, 4, 3, 3, 3, 4, 1, 4)
    y = [[0] * 5 for _ in COLUMNS]
    for j, r in enumerate(leaves):
        y[j][r] = L
    for j in (2, 10, 11, 16):
        r = leaves[j]
        y[j][r] = target[r] - Q[r] * L
        y[j][0] = L - y[j][r]
    assert tuple(map(sum, zip(*y))) == target
    for col, mask in zip(y, COLUMNS):
        assert min(col) >= 0 and sum(col) == L
        assert all(not x or b & mask for b, x in zip(BITS, col))
    for c in range(17):
        perm = [i + 5 * ((i // 5 == c) - (i // 5 == c + 1)) for i in range(90)]
        assert sorted(perm) == list(range(90))
        assert all(
            full[i][j] == full[perm[i]][perm[j]] for i in range(90) for j in range(90)
        )
    singles = tuple(b for b, q in zip(BITS, Q) for _ in range(q))
    table = singleton_table()
    assert len(table) == comb(18, 4)
    counts = [0, 0]
    totals = [0, 0]
    candidates = [0, 0]
    for tree in trees():
        masks = singles + tree
        forbidden = verify(full, masks)
        assert not any(forbidden[:14])
        bad = sum(f.bit_count() for f in forbidden)
        assert bad <= 1
        counts[bad] += 1
        totals[bad] += count(masks, forbidden, table)
        candidates[bad] += count(masks, [0] * 18, table)
    assert candidates == [3567782816, 1032759104]
    assert counts == [86, 39] and totals == [3567782816, 739856912]
    return sum(totals)


def verify(A, masks):
    n = len(A)
    s = [i for i in range(n) if masks[i // 5] & BITS[i % 5]]
    assert len(s) == 22
    support = s
    groups = [support[:2], support[2:5], support[5:8], support[8:11], support[11:14]]
    groups.extend([i] for i in support[14:])
    # Within each group every contrast has eigenvalue -M on the face.
    for group in groups:
        for i in group[1:]:
            j = group[0]
            assert all(A[i][k] - A[j][k] == M * ((k == j) - (k == i))
                       for k in support)
    full = A
    A = [[sum(full[i][j] for i in g for j in h) * (36 // (len(g) * len(h)))
          for h in groups] for g in groups]
    s = list(range(len(groups)))
    b = s.pop()
    # Tangent coordinates relative to e_b. Augment -E' A E by E' A e_b.
    rows = [
        [A[i][b] - A[b][b] + A[b][j] - A[i][j] for j in s] + [A[i][b] - A[b][b]]
        for i in s
    ]
    size = len(s)
    # Bareiss elimination. The current diagonal pivot is a leading minor.
    det = 1
    for k, pivot_row in enumerate(rows):
        pivot = pivot_row[k]
        assert pivot > 0
        # Symmetry supplies the multiplier from the upper triangle.
        # Update that triangle and the augmented column only.
        for i in range(k + 1, size):
            row = rows[i]
            factor = pivot_row[i]
            for j in range(i, size + 1):
                row[j], rem = divmod(pivot * row[j] - factor * pivot_row[j], det)
                assert rem == 0
        det = pivot

    # Recover det times the stationary distribution.
    z = [0] * len(groups)
    for k in reversed(range(size)):
        row = rows[k]
        rhs = det * row[-1] - sum(row[j] * z[s[j]] for j in range(k + 1, size))
        z[s[k]], rem = divmod(rhs, row[k])
        assert rem == 0
    z[b] = det - sum(z)
    assert sum(z) == det and min(z) >= 0
    active = [0] * n
    for val, group in zip(z, groups):
        for i in group:
            active[i] = val * (6 // len(group))
    z = active
    assert sum(z) == 6 * det and all((z[i] > 0) == (i in support) for i in range(n))
    b = support[-1]
    pay = [sum(row[j] * z[j] for j in support) for row in full]
    forbidden = [0] * 18
    for i, value in enumerate(pay):
        if z[i]:
            assert value == pay[b]
        else:
            assert value != pay[b]
        if value > pay[b]:
            forbidden[i // 5] |= BITS[i % 5]
    return forbidden


def singleton_table():
    # Group columns of the same mask, retaining their labeling factors.
    types = sorted(set(COLUMNS))
    start = tuple(COLUMNS.count(t) for t in types)
    dp = {start: 1}
    for b, q in zip(BITS, Q):
        eligible = [i for i, t in enumerate(types) if t & b]
        nxt = {}
        for state, ways in dp.items():
            pool = [i for i in eligible for _ in range(state[i])]
            for choice in combinations(pool, q):
                left = list(state)
                for i in choice:
                    left[i] -= 1
                key = tuple(left)
                nxt[key] = nxt.get(key, 0) + ways
        dp = nxt
    table = {}
    for free in combinations(range(18), 4):
        masks = [COLUMNS[i] for i in free]
        key = tuple(masks.count(t) for t in types)
        copies = 1
        for n, k in zip(start, key):
            copies *= comb(n, k)
        ways, rem = divmod(dp.get(key, 0), copies)
        assert ways > 0 and rem == 0
        table[sum(1 << i for i in free)] = ways
    return table


def count(masks, forbidden, table):
    choices = [[1 << j for j, col in enumerate(COLUMNS)
                if t & col == t and not f & col]
               for t, f in zip(masks[14:], forbidden[14:])]
    # Every table key has four bits, so collisions contribute zero.
    a, b, c, d = choices
    return sum(table.get(i | j | k | l, 0)
               for i in a for j in b for k in c for l in d)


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
    prices = {(0, 1)}
    for row in scores:
        assert len(row) > 1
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
        assert t >= 0
        cost[r] = t
    for s in range(3, cap + 1):
        for a in range(s // 2 + 1):
            assert sum(t * units(s, a, i) for i, t in cost.items()) >= 2 * weight(p, s)
    excess = min(
        sum(t * units(s, 0, r) for r, t in cost.items()) - 2 * weight(p, s)
        for s in range(3, cap + 1)
    )
    assert excess >= 0
    return cost, excess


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
        cap = min(N - p - 1, m - h)
        extra = 0
        if p < 18:
            extra = best
        elif cap >= 3:
            cost, excess = prices(p, N - p - 1)
            # First and last have equal capacities, cancelling the
            # factor of two in the price constraints.
            k = m - h
            extra = sum(
                t * (comb(k, r) + h * comb(k - 1, r - 1) if r > 1 else k)
                for r, t in cost.items()
            )
            # First and last have separate, equal savings.
            saving = h
            extra = max(weight(p, 3), extra - excess - saving * cost.get(2, 0))
            if k == cap == 4:
                extra = min(extra, 4 * weight(p, 3) + h * weight(p, 4))
        out.append(e * weight(p, 2) + min(extra, best))
    return tuple(out)


def cycle_charge(m, e, two):
    # Baseline n_l = l+1. Saturation at l raises two caps by one
    # (unless the nonnegative cap was clipped). Optimize independent
    # gains subject to no consecutive saturations.
    best = 0
    c = m - e
    for h in range(e // 2 + 1):
        pos = e - h
        base = sum(two[max(0, c - 1 + min(h, max(0, r - 2)))]
                   for r in range(1, pos + 1))
        prev = curr = 0
        for l in range(1, h + 1):
            neg = m - 3 - l
            assert neg >= 0
            base += two[neg]
            skip = curr
            if l != 1 and l != pos - 1:
                gain = two[neg + 1] - two[neg]
                if l < pos:
                    r = c + l - 2
                    gain += two[r + 1] - two[r]
                take = prev + gain
                curr = take if l == pos else max(skip, take)
            else:
                assert l < pos
            prev = skip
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


# Move part of the weight of four-element members across links.
# Rates are in fortieths per incident edge.
RATE = {24: 6, 25: 10}


@cache
def adjusted(p, m, g, j, limit):
    available = m - 1 - g - j
    base = ordered(p + 1, available, g)
    if j:
        # Incoming discount for triples at depth p. Each one is a pair
        # in exactly three vertex links, charged by degree in the old graph.
        unit, rem = divmod(weight(p + 1, 2) * RATE.get(p - 1, 0), 40)
        assert rem == 0
        base = tuple(x - k * unit * j for k, x in enumerate(base))
    if not (g and limit):
        return base
    # Outgoing compensation. A child triple can have at most 'limit'
    # other vertices whose links use the discount at the next depth.
    unit, rem = divmod(weight(p + 1, 3) * RATE[p] * g * limit, 120)
    assert rem == 0
    out = []
    for k, x in enumerate(base):
        slots = available - max(0, k + g - 2)
        out.append(x + max(0, 2 * slots - 4) * unit)
    return tuple(out)


@cache
def ranked(p, m, width, i, t, limit):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        rows = [adjusted(p, m, g, j, limit) for j in range(width)]
        # For each k, maximize over j, then apply the capped linear
        # penalty by a backward pass and take prefix maxima.
        vals = [0] * m
        for j, row in enumerate(rows):
            for k, val in enumerate(row):
                vals[k] = max(vals[k], val + w * j)
        for k in reversed(range(m - 1)):
            vals[k] = max(vals[k], vals[k + 1] - t)
        for k in range(1, m):
            vals[k] = max(vals[k], vals[k - 1])
        scores.append(vals)
    return scores


@cache
def charge_at(p, m, e, width, a, i, limit):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = z if not a else 3 * z // 4
    one, two = ranked(p, m, width, i, t, limit)

    diff = [x - y for x, y in zip(one, two)]

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        value = sum(map(two.__getitem__, caps))
        if not leaves:
            return value
        gains = sorted(map(diff.__getitem__, caps), reverse=True)
        return value + sum(gains[:leaves])

    if a:
        cases = leaf_caps(m, e, a)
        charge = max(part(n, d) + part(u, a - d) for n, d, u in cases)
    else:
        charge = cycle_charge(m, e, two)
    iso = max(max(adjusted(p, m, 0, j, limit)) + 4 * t + w * j for j in range(width))
    return charge + 3 * a * t, iso, 2 * w


def sharp(p, m, e, f, free, width, scores, floor, limit):
    # Include the case of at most one positive direction.
    best = max(floor, ordered(p, m, 0)[e])
    for b in reversed(range(max(0, 2 * e - m), e + 1)):
        a = 2 * (e - b)
        c = m - a - b
        # Ignore forbidden degrees to skip cases already covered.
        coarse = a * max(scores[1]) + b * max(scores[2]) + c * max(scores[0])
        if e * weight(p, 2) + coarse <= best:
            continue
        val = coarse
        if not f:
            prices_to_try = (0,)
        elif p in (25, 26):
            prices_to_try = range(20, 201, 10)
        else:
            prices_to_try = (12, 15, 10, 13, 11, 14)
        for price in prices_to_try:
            charge, iso, edge = charge_at(p, m, e, width, a, price, limit)
            val = min(val, charge + c * max(iso, free) - f * edge)
            if e * weight(p, 2) + val <= best:
                break
        best = max(best, e * weight(p, 2) + val)
    return best


@cache
def general(p, f=0):
    # Only a vertex incident to neither graph needs general recursion.
    # Retain just the preceding pair graph at depths 25 through 28.
    m = N - p
    if m <= 2:
        return 0
    if f and not 25 <= p <= 28:
        return general(p)
    width = 1 + min(f, 2)
    best = 0
    edges = range(min(m, comb(m, 2) - f) + 1)
    start = {24: 3, 25: 14, 26: 20, 27: 22, 28: 24}.get(p, m)
    for e in sorted(edges, key=lambda e: abs(e - start)):
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        limit = min(3, m - e) if p in RATE else 0
        free = general(p + 1, e)
        scores = [
            [max(adjusted(p, m, g, j, limit)) if g or j else free
             for j in range(width)]
            for g in range(3)
        ]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 24 <= p <= 29 and e >= 3:
            value = min(value, sharp(p, m, e, f, free, width, scores, best, limit))
        best = max(best, value)
    return best


def upper():
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )

    assert 17298645 * total == 7749656727619645285058 * factorial(N)
    assert cases == (447992124679108, 29973550078498, 19510565138167)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo**24 > 15120**N and 4200000000 <= lo <= hi
    assert comb(N, 27) == 3824345300380220
    assert 1000000 * hi <= 117143 * comb(N, 27)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
