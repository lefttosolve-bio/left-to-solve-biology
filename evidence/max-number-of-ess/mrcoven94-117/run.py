"""Exact finite ESS bounds for 113 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd

comb = cache(comb)
N = 113

T = 10**12
Q28 = (1,) * 4
C28 = (15,) * 7
DELTA28 = (0,) * 4
DATA28 = {15: ((0,) * 4, (0,) * 6)}

Q57 = (3,) * 5
C57 = (7, 13, 13, 13, 13, 14, 14, 19, 19, 19, 21, 21, 22, 25, 26, 26, 26, 26, 28)
DELTA57 = (6264, -2796, -16836, 10824, 2544)
DATA57 = {
    7: ((22020, -38265, -42000), (165750, 146175, 75525)),
    13: ((-42000, -42000, -33540), (-90825, -40800, -42825)),
    14: ((-42000, -33495, 42000), (14325, 138825, 136350)),
    19: ((-42000, -35880, -42000), (-166275, -172950, -170925)),
    21: ((120, -21360, -42000), (16575, 37650, -40725)),
    22: ((-38445, -42000, 18945), (76425, 183825, 151200)),
    25: ((-16620, -42000, -20800), (-210000, -193850, -180150)),
    26: ((-42000, -42000, -37440), (-75675, -80325, -44250)),
    28: ((-24540, -42000, -42000), (-48825, -23625, -21450)),
}


def block(n, QUOTA, COLUMNS, DELTA, DATA):
    width = len(COLUMNS)
    r = len(QUOTA)
    Q = width * T
    M = 10**51
    ROWS = tuple(tuple(i for i in range(r) if c >> i & 1) for c in COLUMNS)
    CELLS = tuple((c, i) for c, rows in enumerate(ROWS) for i in rows)
    X = tuple((q + 1) * T - T // r - d for q, d in zip(QUOTA, DELTA))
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
        return -width * M + (M // T) * (X[i] + X[j]) + L[c, i] + L[b, j] - width * (penalty + cost)

    def trees():
        # Orient away from row zero. Reverse order accumulates subtree totals.
        for edges in combinations(combinations(range(r), 2), r - 1):
            seen = {0}
            order = []
            for _ in range(r - 1):
                for a, b in edges:
                    if (a in seen) != (b in seen):
                        if b in seen:
                            a, b = b, a
                        order.append((a, b))
                        seen.add(b)
            if len(seen) == r:
                yield order

    @cache
    def leaves(mask, q):
        if not mask:
            return int(not any(q))
        c = mask.bit_length() - 1
        return sum(
            leaves(mask ^ (1 << c), q[:i] + (q[i] - 1,) + q[i + 1 :]) for i in ROWS[c] if q[i]
        )

    def representative(A, placement, mask):
        support = [(c, i) for c, a, b, _, _ in placement for i in (a, b)]
        q = QUOTA
        while mask:
            c = mask.bit_length() - 1
            mask ^= 1 << c
            for i in ROWS[c]:
                if q[i]:
                    left = q[:i] + (q[i] - 1,) + q[i + 1 :]
                    if leaves(mask, left):
                        support.append((c, i))
                        q = left
                        break
        assert not any(q)
        return verify(A, sorted(CELLS.index(x) for x in support), width + r - 1)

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
                    g = {i: T * L[c, i] - (T - y) * D[c, i, a] - y * D[c, i, b] for i in allowed}
                    gaps = tuple((i, g[a] - g[i]) for i in allowed if i != a and i != b)
                    row.append((c, a, b, g[b] - g[a], gaps))
            choices.append(row)
        assert need[0] == 0
        return reversed(choices)

    A = tuple(tuple(entry(c, i, b, j) for b, j in CELLS) for c, i in CELLS)
    assert (r, width) in ((4, 7), (5, 19)) and len(DELTA) == r and sum(QUOTA) == width - r + 1
    assert all(3 <= len(rows) <= 4 for rows in ROWS)
    assert set(COLUMNS) == set(DATA)
    assert all(COLUMNS.index(x) + COLUMNS.count(x) > i for i, x in enumerate(COLUMNS))
    assert len(A) == n and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert sum(X) == Q and all(T // 10 < (q + 1) * T - x < T // 3 for q, x in zip(QUOTA, X))
    assert max(map(abs, L.values())) < T and max(map(abs, D.values())) < 2 * T
    assert all(d > 0 for (c, i, j), d in D.items() if i != j)
    assert 50 * max(map(abs, DELTA)) < T
    assert M % T == 0 and T % r == 0 and 6 * T * 10**36 < M
    assert 24 * 10 * Q < T * 10**18
    assert M > 2 * T * (24 * 24) ** 2
    assert 10 * 24 * 4 * T * Q < T * 10**18
    # Minimum within-column gap for any singleton choice.
    single = min(T * (L[c, i] - L[c, j] + D[c, i, j]) for c, i in CELLS for j in ROWS[c] if j != i)
    total = candidates = checked = 0
    groups = [sum(1 << i for i, x in enumerate(COLUMNS) if x == mask) for mask in COLUMNS]
    samples = {}
    by_shape = {}
    for tree in trees():
        deg = [sum(i in e for e in tree) for i in range(r)]
        counts = by_shape.setdefault(tuple(sorted(deg)), [0, 0])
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
            if len(placement) < r - 1:
                continue
            ways = mult * leaves(mask, QUOTA)
            if not ways:
                continue
            counts[0] += ways
            candidates += ways
            u = [0] * r
            for c, a, b, diff, gaps in placement:
                u[b] = u[a] + diff
            assert single - max(u) + min(u) > T
            worst = min(gap + u[i] - u[a] for c, a, b, diff, gaps in placement for i, gap in gaps)
            assert abs(worst) > T
            if worst > 0:
                counts[1] += ways
                total += ways
                if not witnessed:
                    # Supplement the uniform gap checks with independent
                    # face solves stratified by sorted row degrees.
                    key = tuple(sorted(deg))
                    if key not in samples:
                        samples[key] = representative(A, placement, mask)
                    witnessed = True
        assert witnessed
        checked += 1
    assert checked == r ** (r - 2)
    if n == 28:
        assert (len(samples), candidates, total) == (2, 80640, 80640)
        expected = ([20160, 20160], [60480, 60480])
    else:
        assert n == 57
        assert (len(samples), candidates, total) == (3, 10628966688, 10055505072)
        expected = ([320045760, 320045760], [4883094048, 4743996128], [5425826880, 4991463184])
    assert tuple(by_shape[k] for k in sorted(by_shape)) == expected
    leaves.cache_clear()
    return A, tuple(samples.values()), total


def verify(A, s, length):
    n = len(A)
    assert len(set(s)) == len(s) == length
    b = s.pop()
    # Tangent coordinates relative to e_b. Augment -E' A E by E' A e_b.
    rows = [[A[i][b] - A[b][b] + A[b][j] - A[i][j] for j in s] + [A[i][b] - A[b][b]] for i in s]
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
    d = gcd(*z, -pay[b])
    return [v // d for v in z], -pay[b] // d


def lower():
    H, small, a = block(28, Q28, C28, DELTA28, DATA28)
    J, large, b = block(57, Q57, C57, DELTA57, DATA57)
    A = (
        tuple(row + (0,) * 85 for row in H)
        + tuple((0,) * 28 + row + (0,) * 57 for row in H)
        + tuple((0,) * 56 + row for row in J)
    )
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(v) is int for row in A for v in row)
    assert max(map(max, H + J)) < 0
    for (x, u), (y, v), (z, w) in product(small, small, large):
        point = [v * w * i for i in x] + [u * w * i for i in y] + [u * v * i for i in z]
        active = [i for i, value in enumerate(point) if value]
        assert min(point) == 0 and len(active) == 43
        for i, row in enumerate(A):
            pay = sum(row[j] * point[j] for j in active)
            assert pay == -u * v * w if point[i] else pay < -u * v * w
    return a * a * b


def five():
    # Costs multiplied by 288 in doubled weight units.
    X = frozenset(range(5))
    triples = [frozenset(s) for s in combinations(X, 3)]
    for n in range(1, 6):
        G = frozenset(range(n))
        for h in range(1, n + 1):
            H = frozenset(range(h))
            D = G - H
            I = X - G

            def check(boundary, dd=0, di=0):
                cost = 0
                for v in H:
                    # Use at most four distinct pairs. At that many
                    # pairs at least as many triple charges are available.
                    fees = sorted(
                        (
                            160 + 56 * len(s & I) + 200 * (len(s & I) == 2)
                            for s in boundary
                            if v in s
                        ),
                        reverse=True,
                    )
                    cost += sum(fees[:4])
                assert cost + 180 * len(D) + 576 * (dd + di) >= 576 * h, (
                    n,
                    h,
                    cost,
                    dd,
                    di,
                    boundary,
                )
                assert cost + (504 - 140 * len(I)) * len(D) + 288 * di >= 576 * h, (
                    n,
                    h,
                    cost,
                    dd,
                    di,
                    boundary,
                )

            if n < 4:
                choices = []
                for v in G:
                    # Two pairs, or a boundary pair from D to D or I.
                    options = [((s, X - (s - {v})), 0, 0) for s in triples if v in s]
                    if v in D:
                        for j in X - H - {v}:
                            marks = tuple(s for s in triples if v in s and j in s)
                            options.append((marks, int(j in D), int(j in I)))
                    choices.append(options)
                for pattern in product(*choices):
                    check(
                        set(t for marks, _, _ in pattern for t in marks),
                        sum(dd for _, dd, _ in pattern),
                        sum(di for _, _, di in pattern),
                    )
                continue
            for t in product(range(3), repeat=5):

                def same(i, j):
                    return len({t[k] for k in X - {i, j}}) == 1 and 0 not in {
                        t[k] for k in X - {i, j}
                    }

                if any(same(i, j) for i in H for j in X - {i}):
                    continue
                boundary = [s for s in triples if {t[i] for i in X - s} != {1, 2}]
                check(
                    boundary,
                    sum(same(i, j) for i in D for j in D - {i}),
                    sum(same(i, j) for i in D for j in I),
                )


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
                for a in range(r + 1):
                    c = units(s, a, r)
                    v = 2 * weight(p, s) - sum(y * units(s, a, i) for i, y in cost.items())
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
    counts = range(min(m - int(b > 0), comb(m, 2)) + 1)
    pair = weight(p, 2)
    if 47 <= p <= 62:
        return tuple(e * pair + occurrences(p, m, max(0, e + b - 2)) for e in counts)
    x, y, z = (max(ordered(p + 1, m - 1 - j, j)) for j in range(3))
    slope = x - 2 * y + z
    base = m * x
    step = pair + 2 * (y - x)
    out = []
    for e in counts:
        high = e - int(e > 0 and (b > 0 or e < 3))
        out.append(base + e * step + (high if slope >= 0 else max(0, 2 * e - m)) * slope)
    return tuple(out)


def cycle_charge(m, e, two):
    # With no leaves, use n_l = l+1 unless the prefix saturates.
    # Each saturation changes only two ranks. Optimize the gains
    # with no consecutive saturations, forcing the last one if h=pos.
    c = m - e
    best = 0
    # Smaller h are dominated by extending the negative list.
    for h in range(e // 2 - 1, e // 2 + 1):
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


# Base numerators in units of 1/32. The ranked estimates
# distinguish the two incoming transfer cases at depth 55.
JOINT, PARTIAL = 1, 2
TRANSFER = {51: 6, 52: 19, 53: 32, 54: 32, 55: 31, 56: 24, 57: 15}


@cache
def limited(p, c, slots):
    # At most slots isolates in any large member. Charge positive excess
    # over d/6 using only the two separating sides.
    m = N - p - 2
    assert 1 <= slots <= c <= m
    # For 20 or more isolates, c=m bounds the isolate pool while
    # m-20 independently bounds the complement in this universe.
    outside = m - (20 if c == m else c)
    best = []

    def capacity(a, b):
        if a == 0:
            return comb(outside, b)
        if (a, b) == (1, 0):
            return slots
        subsets = comb(slots, a) + (c - slots) * comb(slots - 1, a - 1)
        return subsets * comb(outside, b)

    for d in (2, 3, 4) if slots < 6 else (4,):
        cap = min(outside, (6 - d) * slots // d)
        types = sorted((capacity(a, b), a, b) for a in range(slots + 1) for b in range(cap + 1))
        total = 0
        costs = {}
        for i in reversed(range(len(types))):
            n, a, b = types[i]
            y = 0
            for _, u, v in types[i:]:
                r = a + u
                size = r + b + v
                if size < 3 or 6 * r <= d * size or r > slots or b + v > outside:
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
def higher(p, cap, h):
    return sum(
        t * (comb(cap, r) + h * comb(cap - 1, r - 1))
        for r, t in prices(p + 1, cap)[0].items()
        if r >= 3
    )


@cache
def adjusted(p, g, j, k, x, units=6, c=62, rate=0, leaves=False):
    a = TRANSFER.get(p, 0) if g else 0
    # Unranked estimates may use the largest outgoing and smallest
    # incoming transfer. Ranked estimates use the actual edge count.
    joint = p in (54, 55) and rate == JOINT and c <= 10 and g > 0
    if a and p == 54:
        a = 32 if joint else rate or 60
    if p == 53 and a:
        a = 46
    b = TRANSFER.get(p - 1, 0) if j else 0
    lost = 0
    if p in (53, 54, 55, 56, 57) and c < 20 and g and leaves <= 2:
        h = max(0, k + g - 2)
        n = N - p - 1 - g - j
        cap = n - h
        if cap >= 4:
            # A forbidden edge absent from the exchange list has both
            # endpoints among participants. With no leaves each exception
            # adds at most one nonisolate to the partner pool.
            touched = 2 * h
            if not leaves and units < 6:
                touched = min(touched, max(0, k + units + g - 2 - c))
            lost = max(0, N - p - c - leaves // 2 - 2 * (g + j) - touched)
            assert x == k * weight(p + 1, 2) + occurrences(p + 1, n, h)
            x = max(k * weight(p + 1, 2) + weight(p + 1, 3), x - lost * prices(p + 1, cap)[0][2])
    # Joint charges on parent five-sets apply only to the ordinary
    # part. The separate compensation estimates still use x.
    shift = 0
    if joint:
        cap = N - p - 1 - g - j - max(0, k + g - 2)
        h = max(0, k + g - 2)
        if cap >= 4:
            t4 = weight(p + 1, 4)
            if j:
                shift = c * t4 if p == 55 else (2 * cap + 2 * c) * t4
            else:
                slots = min(c, units) if units < 6 else c
                D = comb(cap, 2) + h * (cap - 1)
                meet = c * (cap - 1) + slots * h
                both = comb(slots, 2) + (c - slots) * max(0, slots - 1)
                cost, excess = prices(p + 1, cap)
                new = (5 * t4 + 8) // 9 - cost.get(3, 0)
                delta = cost[2] - new
                single = cost[1] + 3 * delta
                assert delta >= 0 and new >= 2 * weight(p + 1, 5)
                assert single >= 10 * t4 and 2 * single >= excess + 3 * delta
                # Reprice the available pairs, restoring the exchange
                # loss because we now charge additional occurrences.
                shift = (3 * cap - 3 - D + lost) * delta + ((h + 1) // 2) * cost[2]
                shift += ((7 * meet + 25 * both) * t4 + 35) // 36
                shift = max(weight(p + 1, 3) + k * weight(p + 1, 2) - x, shift)
    if 53 <= p <= 57 and not joint and g == 2 and units == 1 and c <= 19:
        cap = N - p - 1 - g - j - k
        if cap >= 4:
            # All the pairs are exchanges along one path. A balanced
            # four-set split charges at least one pair off the path.
            t3 = weight(p + 1, 3)
            t4 = weight(p + 1, 4)
            mix = 2 * weight(p + 1, 5)
            assert mix <= t4
            bound = (2 * cap - 4) * t3 + (comb(cap, 2) + k * (cap - 1)) * mix
            bound += 2 * (t4 - mix) * comb(cap - 1, 2)
            bound += sum(
                t * (comb(cap, r) + k * comb(cap - 1, r - 1))
                for r, t in prices(p + 1, cap)[0].items()
                if r >= 3
            )
            x = min(x, k * weight(p + 1, 2) + bound)
    y = x - k * weight(p + 1, 2)
    raw = units
    units = min(c, units)
    bonus = 2 * min(3, units) * y
    if a and c < 62 and c and units < 6 and y:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if p == 54 and a and c <= 21 and c >= 6 and units == 6 and y:
        for d, v in limited(p, c, c):
            bonus = min(bonus, d * y + v)
    if a and 1 <= c <= 12 and y:
        bonus = min(bonus, 6 * c * max(ordered(p + 2, N - p - 2 - g - j, 0)))
    if a and units == 1 and 0 < c < 62 and y:
        m = N - p - 1 - g - j
        h = max(0, k + g - 2)
        slots = m - h
        # Pay one fifth, then price the excess in units of 1/30.
        pair = (3 * weight(p + 1, 4) + 1) // 2
        single = 4 * weight(p + 1, 3) - 2 * pair
        assert single >= pair >= 0
        if slots >= 3:
            available = slots * single + (c * (slots - 1) + h) * pair
            excess = 3 * single - 4 * weight(p + 1, 3)
            cost = max(4 * weight(p + 1, 3), 2 * (available - excess))
            bonus = min(bonus, (6 * y + cost + 4) // 5)
    # Price pairs meeting one or two isolates, in units of 1/20.
    if p in (53, 54, 55, 56) and a and 1 <= units <= 12 and c <= 28 and y:
        n = N - p - 1 - g - j
        h = max(0, k + g - 2)
        cap = n - h
        if cap >= 3:
            units = c if units == 6 else units
            t3, t4, t5 = (weight(p + 1, s) for s in (3, 4, 5))
            S = 40 * t3 - 60 * t4
            price = 24 * min(units, 5) * t5
            assert S >= 120 * t4 and 30 * t4 >= price
            both = comb(units, 2) + (c - units) * (units - 1)
            pairs = comb(cap, 2) + h * (cap - 1)
            meet = min(c * (cap - 1) + units * h, pairs)
            cost = (2 * cap - 4) * S + 80 * both * t3
            cost += 2 * (pairs * price + meet * (30 * t4 - price))
            cost += 20 * min(units, 6) * higher(p, cap, h)
            bonus = min(bonus, (cost + 19) // 20)
    if 53 <= p <= 57 and a and g == 2 and units == 1 and 0 < c <= 19 and raw == 1:
        m = N - p - 1 - g - j
        bonus = min(bonus, 6 * c * max(ordered(p + 2, max(0, m - k - 1), 0)))
    if p == 55 and j and rate in (JOINT, PARTIAL):
        if rate == JOINT:
            # Bound the positive part member by member. On five-sets
            # with a full vertex the negative part also funds charges.
            u = min(3, units)
            extra = 0 if u == 0 else max(0, (a * u - 3 * 28) * bonus + u - 1) // u
            return shift + (extra + 191) // 192
        return (a * bonus + 191) // 192
    if p == 54 and j and rate:
        reserve = 10 if joint else 0
        return shift + max(0, ((a - 14 + reserve) * bonus + 191) // 192)
    if p == 54 and rate in (48, 56) and g:
        K = N - p - 1 - g - j - max(0, k + g - 2)
        bonus4 = min(bonus, max(1, 2 * K - 4) * min(units, 3) * 2 * weight(p + 1, 3))
        return x + (32 * bonus + (a - 32) * bonus4 - 6 * b * x + 191) // 192
    return x + shift + (a * bonus - 6 * b * x + 191) // 192


@cache
def adjmax(p, m, g, j):
    row = ordered(p + 1, m - 1 - g - j, g)
    return max(adjusted(p, g, j, k, x) for k, x in enumerate(row))


@cache
def by_degree(p, g, j, limit, rate, leaves, omit=False):
    # The forbidden-degree price is constant in this entire maximization.
    row = ordered(p + 1, N - p - 1 - g - j, g)
    # At these depths a zero leaf flag means only degree two is used.
    if g == 1 and p in (53, 54, 55, 56, 57) and not leaves:
        return [0] * (N - p + 3)
    # Negative rate keys carry a lower bound on the number of
    # vertices incident with the forbidden graph, within one rate band.
    adj = 0
    if p == 55 and rate < 0:
        adj = -rate
        rate = JOINT if adj <= 21 else PARTIAL
        if j:
            return by_degree(p, g, j, limit, rate, leaves, omit)

    def entry(k, units):
        v = adjusted(p, g, j, k, row[k], units, limit, rate, leaves)
        if adj:
            v -= max(0, k - N + p + adj + 1) * (boost(adj) - 32) * weight(p + 1, 2) // 32
        return v

    prefix = []
    value = 0
    loose = [entry(k, 6) for k in range(len(row))]
    for v in loose:
        value = max(value, v)
        prefix.append(value)
    prefix.extend([value] * (N - p + 3 - len(prefix)))
    if p in TRANSFER:
        ceiling = 6 if (p in (53, 54, 55, 56, 57) and leaves == 0) else max(3, min(limit, 6))
        for r in reversed(range(len(prefix))):
            end = max(0, r + 4 - g - ceiling)
            value = prefix[end - 1] if end else 0
            for k in range(min(r + 1, len(row)) - 1, end - 1, -1):
                if omit and k == r:
                    continue
                if loose[k] > value:
                    value = max(value, min(loose[k], entry(k, r + 3 - g - k)))
            prefix[r] = value
    for r in range(1, len(prefix)):
        prefix[r] = max(prefix[r], prefix[r - 1])
    return prefix


@cache
def ranked(p, m, width, i, t, limit, rate, leaves):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        rows = [by_degree(p, g, j, limit, rate, leaves) for j in range(width)]
        prefix = [max(y + w * j for j, y in enumerate(col)) for col in zip(*rows)]
        for r in reversed(range(m + 2)):
            prefix[r] = max(prefix[r], prefix[r + 1] - t)
        if p == 55 and limit <= 10 and not leaves and g == 2:
            start = (m + 5 * limit - 2) // 2 + 1
            rows = [by_degree(p, g, j, limit, rate, leaves, True) for j in range(width)]
            for r in range(m + 2, start - 1, -1):
                prefix[r] = max(
                    max(row[r] + w * j for j, row in enumerate(rows)),
                    prefix[r + 1] - t if r < m + 2 else 0,
                )
            for r in range(start, m + 3):
                prefix[r] = max(prefix[r], prefix[r - 1])
        assert all(x <= y for x, y in zip(prefix, prefix[1:]))
        scores.append(prefix)
    return scores


@cache
def charge_at(p, m, e, width, a, i, rate):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = 11 * z // 10 if a == 0 and p == 54 else 9 * z // 10 if a == 0 else 8 * z // 10
    limit = m - e - a // 2 if p in TRANSFER else 62
    flag = min(4, a) if p in (53, 54, 55, 56, 57) else 0
    # Share one upper estimate for all c >= 20 at transfer depths.
    if p <= 52 and limit > 12:
        limit = 62
    if 20 <= limit < 62 and p != 54 or p == 54 and limit >= 31:
        limit = m - 2
        flag = 0 if not flag else 4
    one, two = ranked(p, m, width, i, t, limit, rate, flag)

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted((one[r] - two[r] for r in caps), reverse=True)
        return sum(two[r] for r in caps) + sum(gains[:leaves])

    # Saturations in the negative prefixes cannot be consecutive.
    if p in (53, 54, 55, 56, 57) and 2 <= a <= e // 2:
        c = m - e - a // 2

        def many_leaves(h):
            pos = e + a // 2 - h
            needs = [max((l + 1) // 2, l - a // 2) for l in range(1, h + 1)]
            caps = [m - 2 - v for v in needs]
            caps += [max(0, c - 1 + bisect_left(needs, r)) for r in range(1, pos + 1)]

            def loss(idx):
                r = caps[idx]
                low = max(0, r - 1)
                return min(one[r] - one[low], two[r] - two[low])

            paid = best = 0
            for l in range(a, h + 1):
                u = l - a // 2 + 1
                drop = loss(l - 1) + (loss(h + u - 1) if u <= pos else 0)
                paid, best = best + drop, min(best + drop, paid)
            return part(caps, a) - best

        h = (e + a) // 2
        charge = max(many_leaves(h), many_leaves(h - 1))
    elif a == 2:
        charge = min(path_charge(m, e, one, two), part(leaf_caps(m, e, a), a))
    elif a:
        charge = part(leaf_caps(m, e, a), a)
    else:
        charge = cycle_charge(m, e, two)
    iso = max(adjmax(p, m, 0, j) + 4 * t + w * j for j in range(width))
    return charge + (6 if p in (53, 54, 55, 56, 57) else 3) * a * t, iso, w


def boost(e):
    return 60 if 1 <= e <= 21 else 56 if 22 <= e <= 36 else 48 if 37 <= e <= 46 else 32


def rate_key(p, e, f, c):
    if p == 54:
        if f <= 24 and c <= 10 and boost(e) == 32:
            return JOINT
        return boost(e)
    if p == 55 and 1 <= f <= 46:
        d = f if f <= 21 else max(22 if f <= 36 else 37, 2 * (f // 2))
        assert d <= f and boost(d) == boost(f)
        return -d
    if p == 55 and not f and c <= 10:
        return JOINT
    return 0


# Try a promising dual price first to prune dominated cases.
# fmt: off
PREFERRED = {
    52: (
        0, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
        78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
        78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
        78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
    ),
    53: (
        0, 133, 133, 133, 133, 190, 133, 190, 190, 190, 190, 190, 190, 190, 190, 190,
        190, 190, 247, 190, 247, 247, 247, 247, 247, 247, 247, 247, 190, 190, 190, 247,
        247, 247, 247, 247, 247, 247, 247, 247, 247, 247, 247, 247, 247, 247, 247, 247,
        247, 247, 247, 247, 247, 247, 247, 247, 247, 247, 247, 247, 247, 247,
    ),
    54: (
        0, 192, 192, 224, 224, 224, 160, 160, 160, 160, 192, 192, 192, 192, 224, 224,
        224, 224, 256, 256, 256, 256, 288, 288, 288, 320, 320, 320, 320, 320, 320, 384,
        320, 384, 384, 384, 384, 384, 384, 416, 416, 416, 416, 416, 416, 416, 480, 480,
        480, 480, 480, 480, 480, 480, 480, 480, 480, 480, 480, 480,
    ),
    55: (
        0, 224, 320, 288, 160, 144, 144, 160, 160, 176, 192, 192, 208, 208, 208, 208,
        224, 240, 240, 256, 256, 256, 288, 288, 288, 320, 320, 320, 320, 320, 320, 320,
        288, 288, 288, 288, 288, 320, 320, 320, 288, 288, 288, 288, 288, 288, 288, 480,
        480, 480, 480, 480, 480, 480, 480, 480, 480, 480, 480,
    ),
    56: (
        0, 155, 155, 155, 155, 155, 155, 155, 155, 186, 186, 186, 186, 217, 217, 217,
        217, 248, 248, 248, 248, 248, 279, 279, 279, 279, 310, 310, 310, 310, 310, 310,
        310, 372, 372, 372, 372, 372, 372, 372, 372, 403, 403, 403, 403, 403, 403, 465,
        465, 465, 465, 465, 465, 465, 465, 465, 465, 465, 465,
    ),
    57: (
        0, 120, 120, 120, 120, 120, 120, 120, 120, 120, 168, 168, 168, 168, 168, 168,
        168, 168, 168, 168, 168, 240, 240, 240, 240, 240, 240, 240, 240, 240, 240, 240,
        240, 240, 240, 240, 240, 312, 312, 312, 312, 312, 312, 312, 312, 312, 312, 312,
        312, 312, 312, 312, 312, 312, 312, 312, 312, 312,
    ),
    58: (
        0, 105, 105, 150, 150, 150, 150, 150, 150, 150, 150, 150, 150, 150, 150, 150,
        150, 150, 195, 195, 195, 150, 195, 195, 195, 195, 195, 195, 195, 195, 150, 195,
        195, 195, 195, 195, 195, 195, 195, 195, 195, 195, 195, 195, 195, 195, 195, 195,
        195, 195, 195, 195, 195, 195, 195, 195, 195,
    ),
}
# fmt: on


def sharp(p, m, e, f, free, width, scores, floor):
    # Include the case of at most one positive direction.
    best = max(ordered(p, m, 0)[e], floor)
    for b in reversed(range(max(0, 2 * e - m), e + 1)):
        a = 2 * (e - b)
        c = m - a - b
        # Ignore forbidden degrees to skip cases already covered.
        coarse = a * max(scores[1]) + b * max(scores[2]) + c * max(scores[0])
        if e * weight(p, 2) + coarse <= best:
            continue
        val = coarse
        v = TRANSFER.get(p - 1, 0)
        indices = (5 * v, 7 * v, 10 * v, 13 * v) if v else (11,)
        if p == 55 and 3 <= f <= 20:
            indices = (128, 144, 160, 176, 192, 208, 224, 240, 256, 288)
        if p in (54, 56) or (p == 55 and f > 20):
            indices = (5 * v, 6 * v, 7 * v, 8 * v, 9 * v, 10 * v, 12 * v, 13 * v, 15 * v)
        rate = rate_key(p, e, f, c)
        if width > 1 and p in PREFERRED and f < len(PREFERRED[p]):
            price = PREFERRED[p][f]
            if price in indices:
                indices = (price,) + tuple(x for x in indices if x != price)
        for i in indices if width > 1 else (0,):
            charge, iso, w = charge_at(p, m, e, width, a, i, rate)
            val = min(val, charge + c * max(iso, free) - 2 * f * w)
            if e * weight(p, 2) + val <= best:
                break
        best = max(best, e * weight(p, 2) + val)
    return best


# Enumeration order only. Every feasible edge count is still visited.
# fmt: off
FIRST = {
    52: (
        0, 3, 3, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15,
        16, 17, 18, 19, 20, 21, 22, 22, 23, 24, 25, 26, 26, 27, 28, 29,
        29, 30, 31, 31, 32, 33, 34, 34, 35, 36, 36, 37, 37, 38, 39, 39,
        40, 41, 41, 42, 42, 43, 43, 44, 44, 45, 46, 46, 47, 47, 48,
    ),
    53: (
        0, 42, 42, 42, 42, 42, 43, 43, 43, 43, 43, 43, 43, 43, 43, 43,
        43, 43, 43, 44, 44, 45, 45, 45, 45, 45, 45, 45, 58, 58, 58, 58,
        58, 58, 58, 58, 58, 58, 58, 58, 58, 58, 58, 58, 58, 58, 58, 58,
        58, 58, 58, 58, 58, 58, 58, 58, 58, 58, 58, 58, 58, 58,
    ),
    54: (
        11, 46, 46, 46, 46, 46, 56, 56, 56, 56, 56, 56, 56, 56, 56, 56,
        56, 56, 56, 56, 56, 56, 56, 56, 56, 58, 58, 58, 58, 58, 58, 58,
        59, 59, 59, 59, 59, 59, 59, 59, 59, 59, 59, 59, 59, 59, 59, 59,
        59, 59, 59, 59, 59, 59, 59, 59, 59, 59, 59, 59, 59,
    ),
    55: (
        38, 40, 41, 42, 55, 57, 57, 57, 57, 56, 56, 56, 56, 56, 57, 57,
        57, 57, 57, 57, 57, 57, 56, 56, 56, 56, 56, 56, 56, 56, 56, 56,
        55, 55, 39, 39, 39, 55, 55, 55, 55, 55, 55, 55, 55, 55, 55, 58,
        58, 58, 58, 58, 58, 58, 58, 58, 58, 58, 58, 58,
    ),
    56: (
        54, 55, 55, 55, 55, 55, 55, 55, 55, 55, 55, 55, 55, 55, 55, 55,
        55, 55, 56, 56, 56, 56, 56, 56, 56, 56, 56, 56, 56, 56, 56, 56,
        56, 56, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57,
        57, 57, 57, 57, 57, 57, 57, 57, 57, 57, 57,
    ),
    57: (
        51, 52, 52, 52, 52, 52, 52, 52, 52, 52, 53, 54, 54, 54, 54, 54,
        54, 54, 54, 54, 54, 54, 55, 56, 56, 56, 56, 56, 56, 56, 56, 56,
        56, 56, 56, 56, 56, 56, 56, 56, 56, 56, 56, 56, 56, 56, 56, 56,
        56, 56, 56, 56, 56, 56, 56, 56, 56, 56,
    ),
    58: (
        30, 32, 34, 34, 34, 34, 34, 34, 34, 34, 34, 34, 34, 34, 36, 36,
        37, 38, 38, 39, 40, 42, 42, 43, 44, 44, 46, 47, 47, 46, 50, 50,
        49, 50, 50, 50, 50, 50, 52, 51, 50, 52, 54, 55, 55, 55, 55, 55,
        55, 55, 55, 55, 55, 55, 55, 55, 55,
    ),
    59: (
        18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18,
        18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18,
        18, 18, 18, 18, 18, 18, 18, 19, 19, 20, 20, 20, 21, 21, 22, 22,
        22, 23, 23, 24, 24, 24, 25, 25, 25, 26, 26, 27, 27, 27, 28, 28,
        28, 29, 29, 29, 30, 30, 30, 31, 31, 32, 32, 32, 33, 33, 33, 34,
        34, 34, 35, 35, 35, 36, 36, 36, 37, 37, 37, 38, 38, 38, 39, 39,
        39, 39, 40, 40, 40, 41, 41, 41, 42, 42, 42, 43, 43, 43, 44, 44,
    ),
}
# fmt: on


@cache
def general(p, f=0):
    # Only a vertex incident to neither graph needs general recursion.
    # At each transfer the child retains just the current pair graph.
    m = N - p
    if m <= 2:
        return 0
    if f and not 52 <= p <= 59:
        return general(p)
    width = (5 if p == 59 else 3) if f else 1
    best = 0
    high = min(m, comb(m, 2) - f)
    initial = FIRST[p][f] if p in FIRST and f < len(FIRST[p]) else 0
    assert 0 <= initial <= high
    for e in (initial, *range(high, initial, -1), *range(initial - 1, -1, -1)):
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e if p <= 57 else e + f)
        scores = [[adjmax(p, m, g, j) if g or j else free for j in range(width)] for g in range(3)]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 51 <= p <= 59 and e >= 3:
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


def upper():
    assert tuple(TRANSFER) == tuple(range(51, 58))
    assert all(0 < x <= 32 for x in TRANSFER.values())
    assert all(32 <= boost(e) <= 60 for e in range(N + 1))
    for p in TRANSFER:
        assert all(weight(p + 2, s) % 32 == 0 for s in range(2, N - p - 2))
    # Compute each retained layer once. Release its auxiliary tables before
    # entering the next layer. No general child returns to a smaller depth.
    for p in reversed(range(52, 60)):
        top = N - p if p < 59 else 2 * (N - p)
        for f in range(top + 1):
            general(p, f)
            if p == 55 and f <= 46 and f % 4 == 1:
                charge_at.cache_clear()
                ranked.cache_clear()
        for fn in (by_degree, ranked, charge_at, limited, adjusted):
            fn.cache_clear()
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )

    d = gcd(total, factorial(N))
    assert total // d == 3366627950196923026154351195695710678146996458466
    assert factorial(N) // d == 79072574482826925
    assert cases == (
        42576430225224186366214660684618,
        12553385074943281039309140693901,
        7324164770421469282541068747863,
    )
    return max(1, *cases)


if __name__ == "__main__":
    lo = lower()
    five()
    hi = upper()
    assert 60000000000000000000 <= lo == 65389034915050291200 <= hi
    assert lo**24 > 15120**N
    sp = comb(N, 56)
    assert sp == 774327632846470705223111406467256
    assert 200 * hi < 11 * sp
    assert 94501497 == (10**8 * (sp - hi) + sp // 2) // sp
    print(json.dumps({"interval": [str(lo), str(hi)]}))
