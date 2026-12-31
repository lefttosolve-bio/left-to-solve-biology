"""Exact finite ESS bounds for 131 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd

comb = cache(comb)

N = 131
T = 10**9
M = 10**42

Q49 = (3, 3, 2, 2, 2)
C49 = (7, 7, 11, 11, 19, 19, 13, 13, 21, 21, 25, 14, 22, 26, 26, 30)
DELTA49 = (796, 324, -248, -921, 49)
# For each mask, linear offsets in row order, then pair offsets
# in lexicographic order on the retained rows.
DATA49 = {
    7: ((0, -2802, 0), (207860, 209255, 208325)),
    11: ((0, -4563, 0), (216585, 217140, 214345)),
    19: ((0, -3105, 469), (204305, 206860, 205520)),
    13: ((0, -6007, -3635), (234760, 235315, 229980)),
    21: ((0, 469, 469), (206910, 206860, 205980)),
    25: ((0, -600, -1547), (217500, 216945, 214050)),
    14: ((0, -2072, 0), (236055, 234840, 231480)),
    22: ((0, 502, 785), (217075, 221185, 216145)),
    26: ((0, 2182, 1257), (217610, 218825, 214160)),
    30: ((0, -11691, -10436, -16785), (250000, 248300, 246500, 235560, 231450, 229215)),
}

Q54 = (2, 3, 3, 3, 3)
C54 = (7, 7, 13, 13, 14, 14, 14, 21, 21, 22, 22, 25, 25, 26, 26, 26, 26, 28)
DELTA54 = (-1084, -264, 476, 916, -44)
DATA54 = {
    7: ((72380, 75660, 80000), (391100, 398975, 400000)),
    13: ((80000, 80000, 80000), (381275, 384250, 383625)),
    14: ((78330, 80000, 78060), (369950, 369850, 373925)),
    21: ((77665, 80000, 76173), (390200, 385925, 391775)),
    22: ((80000, 80000, 79073), (378300, 376350, 377275)),
    25: ((79880, 80000, 78378), (390150, 385875, 389525)),
    26: ((79152, 78367, 80000), (372425, 371225, 373250)),
    28: ((80000, 78060, 80000), (373925, 372640, 371715)),
}


def trees():
    # Orient away from row zero. Reverse order accumulates subtree totals.
    for edges in combinations(combinations(range(5), 2), 4):
        seen = {0}
        order = []
        for _ in range(4):
            for a, b in edges:
                if (a in seen) != (b in seen):
                    if b in seen:
                        a, b = b, a
                    order.append((a, b))
                    seen.add(b)
        if len(seen) == 5:
            yield order


def verify(A, s, size):
    n = len(A)
    assert len(set(s)) == len(s) == size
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
    z = [0] * n
    for k in reversed(range(size)):
        row = rows[k]
        rhs = det * row[-1] - sum(row[j] * z[s[j]] for j in range(k + 1, size))
        z[s[k]], rem = divmod(rhs, row[k])
        assert rem == 0
    z[b] = det - sum(z)
    assert sum(z) == det and min(z) >= 0
    assert all((z[i] > 0) == (i in s or i == b) for i in range(n))
    s.append(b)
    pay = [sum(row[j] * z[j] for j in s) for row in A]
    for i, value in enumerate(pay):
        if z[i]:
            assert value == pay[b]
        else:
            assert value < pay[b]
    assert pay[b] < 0
    d = gcd(*z, pay[b])
    return [v // d for v in z], -pay[b] // d


def block(n, QUOTA, COLUMNS, DELTA, DATA, expected):
    width = len(COLUMNS)
    Q = width * T
    assert width in (16, 18) and len(QUOTA) == len(DELTA) == 5
    assert sum(QUOTA) == width - 4 and set(DATA) == set(COLUMNS)
    assert all(0 < c < 32 for c in COLUMNS)
    for mask in DATA:
        copies = [i for i, x in enumerate(COLUMNS) if x == mask]
        assert max(copies) - min(copies) + 1 == len(copies)
    ROWS = tuple(tuple(i for i in range(5) if c >> i & 1) for c in COLUMNS)
    CELLS = tuple((c, i) for c, rows in enumerate(ROWS) for i in rows)
    X = tuple((q + 1) * T - T // 5 - d for q, d in zip(QUOTA, DELTA))
    L = {}
    D = {}
    for col, allowed in enumerate(ROWS):
        linear, pairs = DATA[COLUMNS[col]]
        assert len(linear) == len(allowed) and len(pairs) == comb(len(allowed), 2)
        for i, y in zip(allowed, linear):
            L[col, i] = y
            D[col, i, i] = 0
        for (i, j), y in zip(combinations(allowed, 2), pairs):
            D[col, i, j] = D[col, j, i] = T + y

    def entry(c, i, b, j):
        penalty = M * ((c == b) + (i == j))
        cost = D[c, i, j] if c == b else 0
        return (M // T) * (X[i] + X[j]) + L[c, i] + L[b, j] - width * (penalty + cost) - 10 * M

    @cache
    def leaves(mask, q):
        if not mask:
            return int(not any(q))
        c = mask.bit_length() - 1
        return sum(
            leaves(mask ^ (1 << c), q[:i] + (q[i] - 1,) + q[i + 1:])
            for i in ROWS[c] if q[i]
        )

    def representative(A, placement, mask):
        support = [(c, i) for c, a, b, _, _ in placement for i in (a, b)]
        q = QUOTA
        while mask:
            c = mask.bit_length() - 1
            mask ^= 1 << c
            for i in ROWS[c]:
                if q[i]:
                    left = q[:i] + (q[i] - 1,) + q[i + 1:]
                    if leaves(mask, left):
                        support.append((c, i))
                        q = left
                        break
        assert not any(q)
        return verify(A, sorted(CELLS.index(x) for x in support), width + 4)

    def options(tree):
        need = [x - T * q for x, q in zip(X, QUOTA)]
        choices = []
        for a, b in reversed(tree):
            y = need[b]
            assert T // 10 < y < T - T // 10
            need[a] -= T - y
            row = []
            for c, allowed in enumerate(ROWS):
                if c and COLUMNS[c] == COLUMNS[c - 1]:
                    continue
                if a in allowed and b in allowed:
                    # Scaled residual payoffs at the exact target margins.
                    g = {i: T * L[c, i] - (T - y) * D[c, i, a] - y * D[c, i, b]
                         for i in allowed}
                    gaps = tuple((i, g[a] - g[i]) for i in allowed if i != a and i != b)
                    row.append((c, a, b, g[b] - g[a], gaps))
            choices.append(row)
        assert need[0] == 0
        return reversed(choices)

    A = tuple(tuple(entry(c, i, b, j) for b, j in CELLS) for c, i in CELLS)
    assert len(A) == n and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert sum(X) == Q and all(T // 10 < (q + 1) * T - x < T // 3
                               for q, x in zip(QUOTA, X))
    assert max(map(abs, L.values())) < T and max(map(abs, D.values())) < 2 * T
    assert all(d > 0 for (c, i, j), d in D.items() if i != j)
    assert 50 * max(map(abs, DELTA)) < T
    assert M % T == 0 and T % 5 == 0 and 6 * T * 10**30 < M
    assert 23 * 10 * Q < T * 10**15
    assert M > 2 * T * (22 * 23)**2
    assert 10 * 23 * 4 * T * Q < T * 10**15
    # Minimum within-column gap for any singleton choice.
    single = min(T * (L[c, i] - L[c, j] + D[c, i, j])
                 for c, i in CELLS for j in ROWS[c] if j != i)
    total = candidates = checked = 0
    groups = [sum(1 << i for i, x in enumerate(COLUMNS) if x == mask)
              for mask in COLUMNS]
    samples = {}
    patterns = accepted = 0
    for tree in trees():
        witnessed = False
        for pattern in product(*options(tree)):
            # Assign repeated masks in column order. Each edge can
            # choose any unused copy, with identical target gaps.
            placement = []
            mask = (1 << len(COLUMNS)) - 1
            mult = 1
            for c, a, b, diff, gaps in pattern:
                copies = groups[c] & mask
                if not copies:
                    break
                mult *= copies.bit_count()
                bit = copies & -copies
                mask -= bit
                placement.append((bit.bit_length() - 1, a, b, diff, gaps))
            if len(placement) < 4:
                continue
            ways = mult * leaves(mask, QUOTA)
            if not ways:
                continue
            candidates += ways
            patterns += 1
            u = [0] * 5
            for c, a, b, diff, gaps in placement:
                u[b] = u[a] + diff
            assert single - max(u) + min(u) > T
            worst = min(gap + u[i] - u[a]
                        for c, a, b, diff, gaps in placement for i, gap in gaps)
            assert abs(worst) > T
            if worst > 0:
                total += ways
                accepted += 1
                if not witnessed:
                    # Supplement the uniform gap checks with independent
                    # face solves stratified by degrees on the two quotas.
                    deg = [sum(i in e for e in tree) for i in range(5)]
                    key = tuple(
                        tuple(sorted(d for d, q in zip(deg, QUOTA) if q == quota))
                        for quota in (3, 2)
                    )
                    if key not in samples:
                        samples[key] = representative(A, placement, mask)
                    witnessed = True
        assert witnessed
        checked += 1
    assert max(map(max, A)) < 0
    assert checked == 125 and (patterns, accepted, candidates, total) == expected
    leaves.cache_clear()
    return A, tuple(samples.values()), total


def four():
    # Seven full columns. The four singleton labels and three edges
    # of each row tree are distinct, giving 7! supports per tree.
    scale = 14000000
    grid = range(28)
    A = tuple(tuple(int(i == j) - scale * ((i % 4 == j % 4) + (i // 4 == j // 4) + 1)
                    for j in grid) for i in grid)
    assert max(map(max, A)) < 0
    assert scale >= 2000**2 and 11 * 28 < 2000
    assert 2 * (2000 - 7) * 4 > 2000 * 7 + 28
    for c in range(6):
        perm = [i + 4 * ((i // 4 == c) - (i // 4 == c + 1)) for i in grid]
        assert sorted(perm) == list(grid)
        assert all(A[i][j] == A[perm[i]][perm[j]] for i in grid for j in grid)
    reps = []
    for tree in combinations(combinations(range(4), 2), 3):
        seen = {0}
        for _ in range(3):
            for a, b in tree:
                if a in seen or b in seen:
                    seen.update((a, b))
        if len(seen) == 4:
            support = [5 * i for i in range(4)]
            support.extend(4 * c + i for c, edge in enumerate(tree, 4) for i in edge)
            reps.append(verify(A, support, 10))
    assert len(reps) == 16
    return A, reps, len(reps) * factorial(7)


def lower():
    left, xs, a = block(49, Q49, C49, DELTA49, DATA49, (11151, 10383, 408653704, 385472392))
    mid, ys, b = block(54, Q54, C54, DELTA54, DATA54, (3672, 3426, 3133606384, 3002782560))
    right, zs, c = four()
    A = (tuple(row + (0,) * 82 for row in left)
         + tuple((0,) * 49 + row + (0,) * 28 for row in mid)
         + tuple((0,) * 103 + row for row in right))
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert (len(xs), len(ys), len(zs)) == (9, 7, 16)

    def products(reps, offset):
        for vec, cost in reps:
            entries = [(i + offset, v) for i, v in enumerate(vec) if v]
            yield vec, cost, [sum(row[i] * v for i, v in entries) for row in A]

    for (x, u, px), (y, v, py), (z, w, pz) in product(
        products(xs, 0), products(ys, 49), products(zs, 103)
    ):
        l, m, r = v * w, u * w, u * v
        vec = [l * t for t in x] + [m * t for t in y] + [r * t for t in z]
        assert min(vec) == 0 and sum(t > 0 for t in vec) == 52
        for t, h, k, d in zip(vec, px, py, pz):
            pay = l * h + m * k + r * d
            assert pay == -r * w if t else pay < -r * w
    return a * b * c


@cache
def weight(p, s):
    assert 0 < s < N - p
    return factorial(N) // factorial(p + s) * factorial(s)


@cache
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
        val = ((m - 2 * e) * a + 2 * e * b + max(low * slope, high * slope) + 2 * f * num) // den
        if best is None or val < best:
            best = val
    return best


@cache
def units(s, a, r):
    # First r-subsets containing one side, last ones containing the other.
    return (comb(s - a, r - a) if r >= a else 0) + (comb(a, r - (s - a)) if r >= s - a else 0)


@cache
def prices(p, cap):
    # Nonnegative prices in doubled weight units.
    cost = {}
    for r in range(cap // 2, 0, -1):
        t = 0
        for s in (2 * r, 2 * r + 1):
            if 3 <= s <= cap:
                # Each occurrence count is minimal at a balanced split.
                a = r
                c = units(s, a, r)
                v = 2 * weight(p, s) - sum(y * units(s, a, i) for i, y in cost.items())
                t = max(t, (v + c - 1) // c)
                assert t * c >= v
        assert t >= 0
        if t:
            cost[r] = t
    excess = min(
        sum(t * units(s, 0, r) for r, t in cost.items()) - 2 * weight(p, s) for s in range(3, cap + 1)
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
            t * (comb(k, r) + h * comb(k - 1, r - 1) if r > 1 else k) for r, t in cost.items()
        )
        # At least ceil(h/2) pair occurrences are unused per direction.
        loss = ((h + 1) // 2) * cost.get(2, 0)
        extra = max(weight(p, 3), extra - excess - loss)
    return extra


@cache
def ordered(p, m, b):
    if m < 2 or p >= N - 2:
        return (0,)
    if 57 <= p <= 72:
        return tuple(e * weight(p, 2) + occurrences(p, m, max(0, e + b - 2))
                     for e in range(min(m - int(b > 0), comb(m, 2)) + 1))
    rows = [ordered(p + 1, m - 1 - j, j) for j in range(3)]
    # Specialize allocation to f = 0 once for the whole row.
    a, y, z = map(max, rows)
    slope = a - 2 * y + z
    base = m * a
    step = weight(p, 2) + 2 * (y - a)
    delta = int(b > 0)
    out = []
    for e in range(min(m - int(b > 0), comb(m, 2)) + 1):
        if slope <= 0:
            two = max(0, 2 * e - m)
        else:
            two = max(0, e - (1 if e <= 2 else delta))
        best = base + e * step + two * slope
        out.append(best)
    return tuple(out)


def cycle_charge(m, e, two):
    # With no leaves, use n_l = l+1 unless the prefix saturates.
    # Each saturation changes only two ranks. Optimize the gains
    # with no consecutive saturations, forcing the last one if h=pos.
    c = m - e
    best = base_neg = prev = curr = 0
    # Prefix of the nonnegative values with no truncation by h.
    prefix = [0]
    for r in range(1, e + 1):
        prefix.append(prefix[-1] + two[max(0, c - 1 + max(0, r - 2))])
    for h in range(e // 2 + 1):
        pos = e - h
        end = min(pos, h + 2)
        base_pos = prefix[end] + (pos - end) * two[max(0, c - 1 + h)]
        if h:
            neg = m - 3 - h
            assert neg >= 0
            base_neg += two[neg]
            gain = two[neg + 1] - two[neg]
            if h < pos:
                gain += two[max(0, c - 1 + h)] - two[max(0, c - 2 + h)]
            # Before h, rank pos-1 can be in the prefix only if h=pos.
            # In that case saturation at h is required and excludes h-1.
            if h == pos:
                curr = prev + gain
            elif h == 1 or h == pos - 1:
                prev = curr
            else:
                prev, curr = curr, max(curr, prev + gain)
        best = max(best, base_neg + base_pos + curr)
    return best


@cache
def leaf_caps(m, e, a):
    b = e - a // 2
    c = m - a - b
    # Relax the assignment of leaves to signs. Each additional negative
    # replaces the last nonnegative by a rank with at least its cap.
    needs = []
    for k in range(1, a + b + 1):
        edges = k + max(0, k - a)
        n = max(1 + int(k > a), (edges + 1) // 2)
        pos = a + b - k
        if n > pos or min(2 * pos, pos + b) < e:
            break
        assert m - 2 - n >= c + k - 2
        needs.append(n)
    neg = [max(0, m - 2 - n) for n in needs]
    pos = a + b - len(needs)
    return neg + [max(0, bisect_left(needs, r) + c - 1) for r in range(1, pos + 1)]


# Numerators of the link transfers in units of 1/32.
TRANSFER = {61: 18, 62: 32, 63: 32, 64: 32, 65: 24}
LOW = 21
EXTRA = 26


@cache
def limited(p, c, slots):
    # At most slots isolates in any large member. Charge positive excess
    # over d/6 using only the two separating sides.
    m = N - p - 2
    assert 1 <= slots <= c <= m
    best = []

    def capacity(a, b):
        if a == 0:
            return comb(m - c, b)
        if (a, b) == (1, 0):
            return slots
        subsets = comb(slots, a) + (c - slots) * comb(slots - 1, a - 1)
        return subsets * comb(m - c, b)

    for d in (4,) if slots >= 6 else (2, 3, 4):
        cap = min(m - c, (6 - d) * slots // d)
        types = sorted((capacity(a, b), a, b) for a in range(slots + 1) for b in range(cap + 1))
        total = 0
        costs = {}
        for i in reversed(range(len(types))):
            n, a, b = types[i]
            y = 0
            for _, u, v in types[i:]:
                r = a + u
                size = r + b + v
                if size < 3 or 6 * r <= d * size or r > slots or b + v > m - c:
                    continue
                need = ((6 * r - d * size) * weight(p + 1, size) + size - 1) // size
                if (a, b) == (u, v):
                    y = max(y, (need + 1) // 2)
                    assert 2 * y >= need
                else:
                    y = max(y, need - costs[u, v])
                    assert y + costs[u, v] >= need
            costs[a, b] = y
            total += 2 * y * n
        best.append((d, total))
    return best


@cache
def isolate_cap(p, g, j):
    return 6 * max(ordered(p + 2, N - p - 2 - g - j, 0))


@cache
def intercept(p, n, slope):
    # Price the remaining weight per available vertex in the second link.
    return max(
        (4 * x - slope * i * weight(p, 2) + m - 1) // m
        for m in range(1, n + 1)
        for i, x in enumerate(ordered(p, m, 0))
    )


@cache
def higher(p, cap, h):
    return sum(
        t * (comb(cap, r) + h * comb(cap - 1, r - 1))
        for r, t in prices(p + 1, cap)[0].items()
        if r >= 3
    )


def adjusted(p, g, j, k, x, units, c, joint, path, mode):
    a = TRANSFER.get(p, 0) if g else 0
    b = TRANSFER.get(p - 1, 0) if j else 0
    if p == 62:
        a = 44
    if p == 64 and a and mode % 10 == 1:
        a = LOW
    if p == 65 and j:
        b = LOW if mode else TRANSFER[64]
    y = x - k * weight(p + 1, 2)
    bonus = 2 * min(3, units) * y
    if p >= 62 and a and 1 <= c <= 60 and (units < 6 or c <= 26):
        for d, v in limited(p, c, c if units == 6 else units):
            bonus = min(bonus, d * y + v)
    if a and 1 <= c <= 16:
        bonus = min(bonus, c * isolate_cap(p, g, j))
    if 63 <= p <= 65 and a and 1 <= c <= 16 and y:
        # At most two triples per pair of coexisting isolates.
        n = N - p - 2 - g - j
        h = max(0, k + g - 2)
        slots = n + 1 - h
        d = c if units >= 6 else min(c, units)
        pairs = comb(d, 2) + (c - d) * (d - 1)
        # Sum the sizes of the second links. Each isolate sees at
        # most slots-1 vertices on arrival. At least c-d departures
        # are isolates, reducing the number of continuing isolates.
        capacity = c * (slots - 1) + h * d - (c - d)
        cap = min(max(1, 2 * slots - 4) + 2 * pairs, capacity)
        assert capacity >= 0
        z = weight(p + 2, 2)
        for slope in (0, 3, 4):
            bound = slope * cap * z + capacity * intercept(p + 2, n, slope)
            bonus = min(bonus, (6 * bound + 3) // 4)
    if g == 2 and path and 0 < c <= 12 and a and y:
        bonus = min(bonus, 6 * c * (N - p - 4 - k) * weight(p + 2, 2))
    if a and units == 1 and c:
        m = N - p - 1 - g - j
        h = max(0, k + g - 2)
        slots = m - h
        # At most one isolate per large member. In 30ths, pay six
        # across the board, plus singleton and isolate-pair charges.
        pair = (3 * weight(p + 1, 4) + 1) // 2
        single = 4 * weight(p + 1, 3) - 2 * pair
        assert single >= pair >= 0 and slots >= 1
        capacity = c * (slots - 1) + h
        extra = 2 * (slots * single + capacity * pair)
        if slots >= 3:
            surplus = 3 * single - 4 * weight(p + 1, 3)
            extra = max(4 * weight(p + 1, 3), extra - 2 * surplus)
            bonus = min(bonus, (6 * y + extra + 4) // 5)
    # A direct estimate in twentieths of the sixfold compensation.
    if a and 1 <= c <= 24 and y and units <= 5:
        n = N - p - 1 - g - j
        h = max(0, k + g - 2)
        K = n - h
        if K >= 3:
            t3, t4, t5 = weight(p + 1, 3), weight(p + 1, 4), weight(p + 1, 5)
            S = 40 * t3 - 60 * t4
            price = 24 * units * t5
            assert S >= 120 * t4 and 30 * t4 >= price
            both = comb(units, 2) + (c - units) * (units - 1)
            pairs = comb(K, 2) + h * (K - 1)
            meet = min(c * (K - 1) + units * h, pairs)
            cost = (2 * K - 4) * S + 80 * both * t3 + 2 * (pairs * price + meet * (30 * t4 - price))
            cost += 20 * units * higher(p, K, h)
            bonus = min(bonus, (cost + 19) // 20)
    # Pay the part of the outgoing compensation left after the
    # incoming discount in excess of one full ordinary weight.
    if p == 63 and j:
        u = min(units, 3)
        rate = 58 if mode == 2 else 56 if mode else 32
        bonus = 0 if not u else max(0, ((rate * u - 3 * 12) * bonus + rate * u - 1) // (rate * u))
    if p == 64 and j and mode >= 10 and a:
        if joint and mode == 11:
            return 4 * c * weight(p + 1, 4)
        u = min(units, 3)
        bonus = 0 if not u else max(0, ((a * u - 3 * 24) * bonus + a * u - 1) // (a * u))
    # Special joint calculation. Include outgoing compensation
    # in the occurrence prices for the links with j=0.
    if p == 64 and mode == 11 and joint and not j:
        assert c <= 6
        h = max(0, k + g - 2)
        K = N - p - 1 - g - j - h
        d = min(units, c)
        I = c * (K - 1) + d * h - (c - d)
        both = comb(d, 2) + (c - d) * max(0, d - 1)
        t3 = weight(p + 1, 3)
        if K >= 4:
            D = comb(K, 2) + h * (K - 1)
            w4 = weight(p + 1, 4)
            t2 = prices(p + 1, K)[0][2]
            q = prices(p + 1, K)[0].get(3, 0)
            pure = (5 * w4 + 8) // 9 - q
            delta = t2 - pure
            loss = max(0, N - p - c - 2 * (g + j) - 2 * h - 2)
            shift = (
                delta * (3 * K - 3 - D)
                + (((7 if d <= 1 else 21) * I + 40 * both) * w4 + 35) // 36
                + (h + 1) // 2 * t2
                - loss * pure
            )
            x = (
                max(k * weight(p + 1, 2) + weight(p + 1, 3), x + shift)
                + (min(6, d) * higher(p, K, h) * a + 191) // 192
            )
        if K >= 3:
            x += (a * t3 * (6 * d + 4 * both) + 95) // 96
        return x
    # Ordinary joint prices. Keep the compensation bound based on
    # the original x, since the new prices work only in aggregate.
    if g and joint:
        n = N - p - 1 - g - j
        h = max(0, k + g - 2)
        K = n - h
        if K >= 4:
            w4 = weight(p + 1, 4)
            t2 = prices(p + 1, K)[0][2]
            delta = t2 - (4 * w4 + 6) // 7
            D = comb(K, 2) + h * (K - 1)
            if not j:
                d = c if units >= 6 else min(c, units)
                I = c * (K - 1) + h * d - (c - d)
                loss = max(0, N - p - c - 2 * (g + j) - 2 * h - 2)
                shift = (
                    delta * (3 * K - D)
                    + (3 * w4 * I + 6) // 7
                    + (h + 1) // 2 * t2
                    - loss * ((4 * w4 + 6) // 7)
                )
                x = max(k * weight(p + 1, 2) + weight(p + 1, 3), x + shift)
            else:
                return (
                    (32 - b) * 6 * x
                    + a * bonus
                    + 192 * w4 * ((18 * K + 6) // 7 + (D if j == 1 else 0))
                    + 191
                ) // 192
    if p == 63 and a and mode:
        K = N - p - 1 - g - j - max(0, k + g - 2)
        bonus4 = min(bonus, max(1, 2 * K - 4) * min(units, 3) * 2 * weight(p + 1, 3)) if K >= 3 else 0
        return (
            x
            + (
                a * bonus
                + ((24 * bonus + 2 * bonus4) if mode == 2 else 24 * bonus4)
                - 6 * b * x
                + 191
            )
            // 192
        )
    return x + (a * bonus - 6 * b * x + 191) // 192


cached_adjusted = cache(adjusted)


@cache
def adjmax(p, m, g, j, small=False):
    row = ordered(p + 1, m - 1 - g - j, g)
    a = (59 if p == 63 else 44 if p == 62 else TRANSFER.get(p, 0)) if g else 0
    b = (LOW if small else TRANSFER.get(p - 1, 0)) if j else 0
    return max(((32 - b) * x + a * (x - k * weight(p + 1, 2)) + 31) // 32 for k, x in enumerate(row))


@cache
def by_degree(p, m, g, j, params, constrained):
    limit, joint, mode, u = params
    if u and j:
        return by_degree(p, m, g, j, (limit, joint, mode, 0), constrained)
    if g == 1 and constrained:
        return by_degree(p, m, g, j, params, False)

    # Incidences of marked vertices forced in the pair graph of this link.
    def charge(k):
        if not u or j:
            return 0
        return (EXTRA if u <= 25 else 24) * max(0, k - m + 1 + u) * weight(p + 1, 2) // 32

    # Form maxima for a fixed forbidden degree before adding its price.
    row = ordered(p + 1, m - 1 - g - j, g)
    prefix = []
    value = 0
    ceiling = min(limit, 6)
    score = cached_adjusted if p == 64 else adjusted
    sweep = max(2, ceiling)
    loose = [
        score(p, g, j, k, x, ceiling, limit, joint, False, mode) - charge(k)
        for k, x in enumerate(row)
    ]
    for x in loose:
        value = max(value, x)
        prefix.append(value)
    prefix.extend([value] * (m + 3 - len(prefix)))
    if p in TRANSFER:
        for r in reversed(range(m + 3)):
            end = max(0, r + 4 - g - sweep)
            value = prefix[end - 1] if end else 0
            for k in reversed(range(end, min(r + 1, len(row)))):
                if constrained and k == r:
                    continue
                if loose[k] > value:
                    y = score(
                        p, g, j, k, row[k], min(ceiling, r + 3 - g - k), limit, joint, k == r, mode
                    ) - charge(k)
                    value = max(value, min(loose[k], y))
            prefix[r] = value
    return prefix


@cache
def prefixes(p, m, width, i, limit, direct=False):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        best = by_degree(p, m, g, 0, limit, direct).copy()
        for j in range(1, width):
            price = j * w
            for r, x in enumerate(by_degree(p, m, g, j, limit, direct)):
                best[r] = max(best[r], x + price)
        scores.append(best)
    return scores


@cache
def ranked(p, m, width, i, t, limit, cut):
    scores = []
    for base in prefixes(p, m, width, i, limit):
        prefix = base.copy()
        for r in reversed(range(m + 2)):
            prefix[r] = max(prefix[r], prefix[r + 1] - t)
        if cut < m + 2 and len(scores) == 1:
            smaller = prefixes(p, m, width, i, limit, True)[1].copy()
            for r in reversed(range(cut + 1, m + 2)):
                smaller[r] = max(smaller[r], smaller[r + 1] - t)
            for r in range(cut + 1, m + 3):
                prefix[r] = max(prefix[r - 1], smaller[r])
        assert all(x <= y for x, y in zip(prefix, prefix[1:]))
        scores.append(prefix)
    return scores


@cache
def charge_at(p, m, e, width, a, i, params, cut):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = 9 * z // 10 if a else 7 * z // 5
    one, two = ranked(p, m, width, i, t, params, cut)
    c = m - e - a // 2
    if 1 <= c <= 12 and p in TRANSFER:
        t += (2 if p in (62, 63) else 1) * c * weight(p + 2, 2)

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted((one[r] - two[r] for r in caps), reverse=True)
        return sum(two[r] for r in caps) + sum(gains[:leaves])

    if a == 2:
        charge = min(path_charge(m, e, one, two), part(leaf_caps(m, e, a), a))
    elif a:
        charge = part(leaf_caps(m, e, a), a)
    else:
        charge = cycle_charge(m, e, two)
    iso = max(adjmax(p, m, 0, j, p == 65 and params[2] == 1) + 4 * t + w * j for j in range(width))
    return charge + 3 * a * t, iso, w


def sharp(p, m, e, f, free, width, scores, floor):
    # Include the case of at most one positive direction.
    best = max(ordered(p, m, 0)[e], floor)
    s0, s1, s2 = map(max, scores)
    for b in reversed(range(max(0, 2 * e - m), e + 1)):
        a = 2 * (e - b)
        c = m - a - b
        # Ignore forbidden degrees to skip cases already covered.
        coarse = a * s1 + b * s2 + c * s0
        if e * weight(p, 2) + coarse <= best:
            continue
        val = coarse
        v = LOW if p == 65 and f >= 61 else TRANSFER.get(p - 1, 0)
        indices = (
            (5 * v, 7 * v, 17 * v // 2, 10 * v, 13 * v, 6 * v, 4 * v, 11 * v // 2, 9 * v // 2)
            if v
            else (11,)
        )
        if p == 64 and 3 <= f <= 25:
            indices = tuple(range(120, 361, 16))
        mode = 0
        u = 0
        if p == 63:
            mode = 2 if e <= 25 else 1 if e <= 46 else 0
        if p == 64:
            mode = (10 if 3 <= f <= 25 else 0) + int(e >= 61)
            if 3 <= f <= 46:
                u = f
        if p == 65:
            mode = int(f >= 61)
        joint = 62 <= p <= 64 and c <= (14 if p == 64 else 17) and f <= 25 and not (p == 63 and mode)
        limit = c
        if (
            p == 61
            or p == 62
            and c > 60
            or p == 63
            and c >= 54
            or p == 64
            and c >= 54
            or p == 65
            and c >= 24
            or p not in TRANSFER
        ):
            limit = m - 2
        if p == 64 and u and c >= 14:
            u = 0
        params = (limit, joint, mode, u)
        cut = m + 2 * c - e // 2 if not a and p == 64 and mode == 11 else m + 2
        for i in indices if width > 1 else (0,):
            charge, iso, w = charge_at(p, m, e, width, a, i, params, cut)
            add = 0
            if joint:
                # Shared fees for two marked vertices and extra leaves.
                if mode != 11:
                    add = (m - c) * comb(f, 2) * ((3 * weight(p + 1, 4) + 6) // 7)
                add += (m - c) * max(0, a // 2 - 2) * weight(p + 1, 4)
            val = min(val, charge + c * max(iso, free) - 2 * f * w + add)
            if e * weight(p, 2) + val <= best:
                break
        best = max(best, e * weight(p, 2) + val)
    return best


@cache
def general(p, f=0):
    # Only a vertex incident to neither graph needs general recursion.
    # At each transfer the child retains just the current pair graph.
    m = N - p
    if m <= 2:
        return 0
    if f and not 61 <= p <= 67:
        return general(p)
    width = 1 + min(f, {61: 2, 62: 2, 63: 2, 64: 2, 65: 2, 66: 2, 67: 4}.get(p, 0))
    best = 0
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, (e if p <= 65 else e + f) if 60 <= p <= 66 else 0)
        scores = tuple(
            tuple(adjmax(p, m, g, j, p == 65 and f >= 61) if g or j else free for j in range(width))
            for g in range(3)
        )
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 60 <= p <= 67 and e >= 3:
            value = min(value, sharp(p, m, e, f, free, width, scores, best))
        best = max(best, value)
    return best


def path_charge(m, e, one, two):
    # Two leaves. A saturated prefix of length l has only l-1 neighbors.
    c = m - e - 1
    best = 0
    for h in range((e + 1) // 2, (e + 2) // 2 + 1):
        pos = e + 1 - h
        non = [max(0, c - 1 + min(h, r)) for r in range(pos)]
        base = sum(two[r] for r in non)
        prev = curr = 0
        for l in range(1, h + 1):
            r = m - 2 - l
            base += two[r]
            gain = two[r + 1] - two[r]
            if l <= pos:
                gain += two[non[l - 1] + 1] - two[non[l - 1]]
            if l > 1:
                prev, curr = curr, max(curr, prev + gain)
        best = max(best, base + curr)
    return best + 2 * max(x - y for x, y in zip(one, two))


def check_fives():
    X = set(range(5))

    # All possible separating sides for a link on four vertices
    def choices(i):
        for j in X - {i}:
            if j == min(X - {i}):
                continue
            pair = {min(X - {i}), j}
            yield ({frozenset(pair | {i}), frozenset(X - pair)}, 0)
        if i not in H:
            for j in X - {i}:
                yield ({frozenset((i, j, k)) for k in X - {i, j}}, 1)

    def certificates():
        if n <= 3:
            for assignment in product(*(choices(i) for i in range(n))):
                yield set.union(*(x for x, u in assignment)), sum(u for x, u in assignment), 0
            return
        for color in product(range(3), repeat=5):

            def same(i, j):
                return len({color[k] for k in X - {i, j}}) == 1 and color[min(X - {i, j})] != 0

            if any(same(i, j) for i in H for j in X - {i}):
                continue
            sides = [X - {i, j} for i, j in combinations(X, 2) if color[i] * color[j] != 2]
            yield (
                sides,
                sum(same(i, j) for i in D for j in X - {i}),
                sum(same(i, j) for i in D for j in I),
            )

    for n in range(1, 6):
        for h in range(1, n + 1):
            H = set(range(h))
            D = set(range(h, n))
            I = X - H - D
            for sides, u, v in certificates():
                base = 9 * u
                mixed = 72 * v
                for T in sides:
                    count = len(T & H)
                    r = len(T & I)
                    base += count * (4 + 3 * r + 3 * (len(T & D) == 2))
                    mixed += count * (20 + (7 if n >= 4 else 21) * r + 40 * (r == 2))
                assert base >= 14 * h
                # units 1/36, q/W4 bounded by 1/100
                for q in (0, 1):
                    assert 32 * (
                        100 * mixed - 36 * q * sum(max(0, sum(i in t for t in sides) - 4) for i in H)
                    ) >= 100 * (72 * h * 32 + 18 * n * (5 - n) * 21 - 72 * (n - h) * 24)


def check_joint_prices():
    # All prices in the three child layers used for joint counting.
    for p in range(63, 66):
        w3, w4, w5 = (weight(p, i) for i in (3, 4, 5))
        for K in range(3, N - p):
            costs, E = prices(p, K)
            q = costs.get(3, 0)
            assert 100 * q <= w4
            t = costs.get(2, 0)
            assert costs[1] + 3 * t + 2 * q == 2 * w3
            assert 3 * costs[1] + 3 * t + 2 * q >= 2 * w3 + E
            for P in [(4 * w4 + 6) // 7, (5 * w4 + 8) // 9 - q] if K >= 4 else [0]:
                delta = t - P
                S = costs[1] + 3 * delta
                assert delta >= 0 and t <= w4
                assert K == 3 or P >= 4 * w5
                assert S >= 10 * w4 and 32 * S >= 42 * w3
                assert 4 * S >= E + 6 * delta + 10 * w4


def upper():
    check_fives()
    check_joint_prices()
    assert tuple(TRANSFER) == tuple(range(61, 66))
    assert all(0 < x <= 32 for x in TRANSFER.values())
    for p in TRANSFER:
        assert all(weight(p + 2, s) % 32 == 0 for s in range(2, N - p - 2))
    for p in (62, 63, 64, 65):
        for n in range(N - p - 2):
            assert max(ordered(p + 2, n, 0)) <= n * weight(p + 2, 2)
    # Discard the auxiliary tables when each retained layer is complete.
    for p in reversed(range(61, 68)):
        last = N - p + 1
        if p == 67:
            last += N - p + 2
        for f in range(last + 1):
            general(p, f)
            if p == 64 and f in (12, 25, 34):
                for fn in (by_degree, ranked, prefixes, charge_at):
                    fn.cache_clear()
        for fn in (by_degree, ranked, charge_at, prefixes, limited, allocation, cached_adjusted):
            fn.cache_clear()
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert total * 11797457228740008 == factorial(N) * 105689598739544055851080497817152976875456792382503055
    assert cases == (
        8958676152863824888329745126429193174,
        4284510969103086556260108142798634877,
        2431397850414784976469528612095721901,
    )
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 92 * 10**21 <= lo == 93339975541404495052800 <= hi
    assert lo**24 > 15120**N
    sperner = comb(N, N // 2)
    assert sperner == 188694833082770476622296176145946360850
    assert 47477061276 * sperner < 10**12 * hi < 47477061277 * sperner
    assert 10000 * hi < 475 * sperner
    print(json.dumps({"interval": [str(lo), str(hi)]}))
