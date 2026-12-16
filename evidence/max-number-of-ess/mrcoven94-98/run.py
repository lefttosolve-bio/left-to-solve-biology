"""Exact finite ESS bounds for 95 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd

comb = cache(comb)

N = 95
BITS = (1, 2, 4, 8, 16)
Q = (2, 2, 2, 3, 3)
COLUMNS = (13, 13, 14, 15, 15, 19, 21, 22, 22, 25, 25, 25, 26, 26, 26, 28)
D = (487, 487, 113, -75, -1012)
DATA = {
    13: ((0, 148594, 148031, 0, 0, 0, 0, 147656, 0, 0), (144281, 0, 142922, 150000, 0)),
    14: ((0, 0, 0, 0, 148875, 148313, 0, 147938, 0, 0), (0, 150000, 142453, 150000, 0)),
    15: (
        (147562, 148594, 148312, 0, 148875, 148312, 0, 147938, 0, 0),
        (143813, 150000, 142453, 150000, 0),
    ),
    19: ((147375, 0, 0, 143250, 0, 0, 145312, 0, 0, 0), (145500, 150000, 0, 0, 140438)),
    21: ((0, 148594, 0, 147281, 0, 0, 0, 0, 149719, 0), (143156, 0, 141797, 0, 150000)),
    22: ((0, 0, 0, 0, 148875, 0, 147562, 0, 150000, 0), (0, 149062, 141516, 0, 150000)),
    25: ((0, 0, 142313, 141375, 0, 0, 0, 0, 0, 143813), (150000, 0, 0, 150000, 150000)),
    26: ((0, 0, 0, 0, 0, 142125, 141188, 0, 0, 143813), (0, 150000, 0, 144563, 144563)),
    28: ((0, 0, 0, 0, 0, 0, 0, 143391, 141328, 143813), (0, 0, 150000, 150000, 150000)),
}
L = 10**10
R = 10**14
M = 16 * L * 10 * R**2
TARGET = tuple(q * L + 4 * (L // 5 - d) for q, d in zip(Q, D))
ROWS = range(5)
COLS = range(16)
PAIRS = tuple(combinations(ROWS, 2))


@cache
def penalty(mask):
    p = [[0] * 5 for _ in ROWS]
    h, u = DATA[mask]
    assert len(h) == 10 and len(u) == 5
    for (i, j), v in zip(PAIRS, h):
        p[i][j] = p[j][i] = L + 5 * v
        assert 99 * L <= 100 * p[i][j] <= 101 * L
    assert 100 * max(map(abs, u)) <= L
    return p


def matrix(cells):
    def reward(i):
        return M // (16 * L) * TARGET[i % 5] + DATA[COLUMNS[i // 5]][1][i % 5]

    def entry(i, j):
        v = -M + reward(i) + reward(j) - M * (i % 5 == j % 5)
        if i // 5 == j // 5:
            v -= M + 16 * penalty(COLUMNS[i // 5])[i % 5][j % 5]
        return v

    return tuple(tuple(entry(i, j) for j in cells) for i in cells)


def layout(tree):
    # Orient the row tree away from zero. Work in units of 1/(16 L).
    reached = 1
    path = []
    for _ in range(4):
        for t, edge in enumerate(tree):
            if edge & reached and edge & ~reached:
                i = (edge & reached).bit_length() - 1
                j = (edge & ~reached).bit_length() - 1
                path.append((t, i, j))
                reached |= edge
    if reached != 31:
        return None
    need = [x - q * L for x, q in zip(TARGET, Q)]
    steps = []
    for t, i, j in reversed(path):
        a = L - need[j]
        assert min(a, L - a) > L // 10
        steps.append((t, i, j, a, L - a))
        need[i] -= a
    assert need[0] == 0
    return steps[::-1]


def gaps(steps, types):
    # Potentials up to a common additive constant, times L.
    v = [0] * 5
    for t, i, j, a, b in steps:
        p = penalty(types[t])
        u = DATA[types[t]][1]
        v[j] = v[i] + L * (u[i] - u[j]) + p[i][j] * (a - b)
    # This uniform check covers every possible singleton placement.
    assert 10 * (max(v) - min(v)) < 9 * L**2
    bad = 0
    for t, i, j, a, b in steps:
        p = penalty(types[t])
        u = DATA[types[t]][1]
        for k in ROWS:
            if k in (i, j) or not types[t] & BITS[k]:
                continue
            gap = v[k] - v[i] + L * (u[k] - u[i]) + p[i][j] * b - p[k][i] * a - p[k][j] * b
            assert abs(gap) > 100 * L, gap
            if gap > 0:
                bad |= 1 << (5 * t + k)
    return bad


def stationary(A, support):
    s = list(support)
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

    # Recover det times the stationary vector.
    z = [0] * len(A)
    for k in reversed(range(size)):
        row = rows[k]
        rhs = det * row[-1] - sum(row[j] * z[s[j]] for j in range(k + 1, size))
        z[s[k]], rem = divmod(rhs, row[k])
        assert rem == 0
    z[b] = det - sum(z)
    assert sum(z) == det and min(z) >= 0
    return z, det


def primitive(z, cost):
    common = gcd(cost, *z)
    return [x // common for x in z], cost // common


def grouped(A, s, keep):
    n = len(A)
    support = s
    full = A
    groups = [s[sum(Q[:i]) : sum(Q[: i + 1])] for i in ROWS] + [[i] for i in s[sum(Q) :]]
    # Solve for group totals. The shift within each group is recovered below.
    A = [
        [sum(full[i][j] for i in g for j in h) * (36 // (len(g) * len(h))) for h in groups]
        for g in groups
    ]
    z, det = stationary(A, range(len(groups)))
    active = [0] * n
    for val, group in zip(z, groups):
        u = [DATA[COLUMNS[keep[i] // 5]][1][keep[i] % 5] for i in group]
        for i, shift in zip(group, u):
            active[i] = (6 // len(group)) * (M * val + det * (len(group) * shift - sum(u)))
    z = active
    assert sum(z) == 6 * M * det
    assert all(z[i] > 0 if i in support else z[i] == 0 for i in range(n))
    b = support[-1]
    pay = [sum(row[j] * z[j] for j in support) for row in full]
    assert all(v == pay[b] if z[i] else v < pay[b] for i, v in enumerate(pay))
    assert pay[b] < 0
    return primitive(z, -pay[b])


def witness(A, keep, tree, cols):
    # Find one actual completion and check its exact stationary distribution.
    @cache
    def fill(r, free):
        if r == 5:
            return ()
        eligible = [i for i in free if COLUMNS[i] & BITS[r]]
        for choice in combinations(eligible, Q[r]):
            rest = fill(r + 1, tuple(i for i in free if i not in choice))
            if rest is not None:
                return choice + rest

    singles = fill(0, tuple(i for i in COLS if i not in cols))
    assert singles is not None
    labels = singles + cols
    masks = tuple(b for b, q in zip(BITS, Q) for _ in range(q)) + tree
    assert sorted(labels) == list(COLS)
    s = [keep.index(5 * c + i) for c, mask in zip(labels, masks) for i in ROWS if mask & BITS[i]]
    assert len(set(s)) == len(s) == 20
    fill.cache_clear()
    return grouped(A, s, keep)


def right_block():
    reps = []
    assert len(COLUMNS) == 16 and all(0 < c < 32 and c.bit_count() in (3, 4) for c in COLUMNS)
    assert Q == (2, 2, 2, 3, 3) and L % 5 == 0
    assert len(D) == 5 and sum(D) == 0 and sum(TARGET) == 16 * L
    for q, t in zip(Q, TARGET):
        assert abs(5 * t - (5 * q + 4) * L) * 20000 <= 80 * L
        assert (q + 1) * 5 * (20000 - 16) > (5 * q + 4) * 20000 + 160
    assert 2 * 21 * 80 < 20000 <= R
    assert M % (16 * L) == 0 and M >= 39 * L * R**2
    assert M > 32 * L * 20 * 21 and 20 * 21 * 16 * L < R
    keep = [i for i in range(80) if COLUMNS[i // 5] & BITS[i % 5]]
    A = matrix(keep)
    assert len(A) == 50 and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    table = singleton_table()
    assert sum(copies for copies, _ in table.values()) == comb(16, 4)
    pairs = [u | v for u, v in combinations(BITS, 2)]
    eligible = {e: [m for m in sorted(DATA) if e & m == e] for e in pairs}
    counts = [0] * 5
    totals = [0] * 5
    trees = classes = 0
    for tree in combinations(pairs, 4):
        steps = layout(tree)
        if steps is None:
            continue
        trees += 1
        checked = False
        for types in product(*(eligible[e] for e in tree)):
            key = tuple(sorted(types))
            if key not in table:
                continue
            classes += 1
            copies, ways = table[key]
            mult = copies
            for m in set(key):
                mult *= factorial(key.count(m))
            bad = gaps(steps, types).bit_count()
            counts[bad] += mult
            totals[bad] += ways * mult
            if not checked and bad == 0:
                cols = tuple(
                    [c for c in COLS if COLUMNS[c] == m][types[:i].count(m)]
                    for i, m in enumerate(types)
                )
                reps.append(witness(A, keep, tree, cols))
                checked = True
        assert checked
    assert (trees, classes, len(table)) == (125, 8199, 292)
    assert counts == [68941, 4177, 0, 0, 0]
    assert totals == [578104072, 33399320, 0, 0, 0]
    return A, reps, totals[0]


def singleton_table():
    # Coefficients for six singleton columns at a time. In base four
    # each digit counts assignments to one row, with no carry allowed.
    @cache
    def poly(masks):
        if not masks:
            return {0: 1}
        prev = poly(masks[:-1])
        out = {}
        for i in ROWS:
            if masks[-1] & BITS[i]:
                b = 4**i
                for k, v in prev.items():
                    if k // b % 4 < Q[i]:
                        out[k + b] = out.get(k + b, 0) + v
        return out

    target = sum(q * 4**i for i, q in enumerate(Q))
    table = {}
    assert set(COLUMNS) == set(DATA)
    for indices in combinations(COLS, 4):
        key = tuple(sorted(COLUMNS[i] for i in indices))
        if key not in table:
            left = list(COLUMNS)
            for m in key:
                left.remove(m)
            a = poly(tuple(left[:6]))
            b = poly(tuple(left[6:]))
            ways = sum(v * b.get(target - k, 0) for k, v in a.items())
            assert ways > 0
            table[key] = [0, ways]
        table[key][0] += 1
    poly.cache_clear()
    return table


def trees(rows):
    edges = [u | v for u, v in combinations(BITS[:rows], 2)]
    for tree in combinations(edges, rows - 1):
        reached = 1
        for _ in tree:
            for edge in tree:
                if reached & edge:
                    reached |= edge
        if reached == (1 << rows) - 1:
            yield tree


def swaps(A, rows):
    cells = range(len(A))
    for c in range(len(A) // rows - 1):
        perm = [i + rows * ((i // rows == c) - (i // rows == c + 1)) for i in cells]
        assert sorted(perm) == list(cells)
        assert all(A[i][j] == A[perm[i]][perm[j]] for i in cells for j in cells)


def count(columns, allowed_masks):
    # Coefficients after multiplying one factor per labelled column.
    masks = tuple(sorted(set(columns)))
    target = tuple(columns.count(mask) for mask in masks)
    dp = {(0,) * len(masks): 1}
    for allowed in allowed_masks:
        nxt = {}
        for counts, ways in dp.items():
            for j, mask in enumerate(masks):
                if allowed & mask == mask and counts[j] < target[j]:
                    key = counts[:j] + (counts[j] + 1,) + counts[j + 1 :]
                    nxt[key] = nxt.get(key, 0) + ways
        dp = nxt
    return dp.get(target, 0)


def left_block():
    columns = (14,) * 4 + (13,) * 4 + (11,) * 4 + (7,) * 3
    cells = range(60)
    full = tuple(
        tuple(int(i == j) - 16000000 * ((i % 4 == j % 4) + (i // 4 == j // 4)) for j in cells)
        for i in cells
    )
    swaps(full, 4)
    keep = [i for i in cells if columns[i // 4] & BITS[i % 4]]
    A = tuple(tuple(full[i][j] for j in keep) for i in keep)
    assert len(A) == 45 and 19 * 60 < 4000 and 4000**2 == 16000000
    assert 4 * (4000 - 15) > 15 * (1000 + 1)
    y = tuple(
        tuple((32 if mask == 7 else 30 if b == 8 else 33) if mask & b else 0 for b in BITS[:4])
        for mask in columns
    )
    assert tuple(sum(b for b, x in zip(BITS, col) if x) for col in y) == columns
    assert all(sum(col) == 96 and min(col) >= 0 for col in y)
    assert all(sum(row) == 360 for row in zip(*y))
    reps = []
    counts = []
    for tree in trees(4):
        masks = BITS[:4] * 3 + tree
        counts.append(count(masks, columns))

        # Pick a fitting permutation for the combined check.
        @cache
        def fit(c, left):
            if not left:
                return ()
            for j, mask in enumerate(left):
                if mask & columns[c] == mask:
                    tail = fit(c + 1, left[:j] + left[j + 1 :])
                    if tail is not None:
                        return (mask,) + tail

        pattern = fit(0, masks)
        fit.cache_clear()
        assert sorted(pattern) == sorted(masks)
        support = [i for i in cells if pattern[i // 4] & BITS[i % 4]]
        assert len(support) == 18 and all(i in keep for i in support)
        z, det = stationary(full, support)
        assert sum(z) == det and all((x > 0) == (i in support) for i, x in enumerate(z))
        pay = [sum(row[j] * z[j] for j in support) for row in full]
        level = pay[support[0]]
        assert level < 0 and all(v == level if z[i] else v < level for i, v in enumerate(pay))
        reps.append(primitive([z[i] for i in keep], -level))
    assert sorted(counts) == [4094208] * 3 + [4515264] * 6 + [5192640] * 6 + [5613696]
    return A, reps, sum(counts)


def lower():
    left, xs, a = left_block()
    right, ys, b = right_block()
    A = tuple(row + (0,) * 50 for row in left) + tuple((0,) * 45 + row for row in right)
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert max(map(max, right)) < 0
    assert len(xs) == 16 and len(ys) == 125
    assert (a, b) == (76143744, 578104072)

    # Recompute payoffs on the actual restricted matrix. Cache the
    # products for the two summands before forming all 2000 splits.
    def products(reps, offset):
        for z, cost in reps:
            entries = [(i + offset, x) for i, x in enumerate(z) if x]
            pay = [sum(row[i] * x for i, x in entries) for row in A]
            yield z, cost, pay

    right_pay = list(products(ys, 45))
    for x, u, px in products(xs, 0):
        for y, v, py in right_pay:
            z = [v * w for w in x] + [u * w for w in y]
            assert min(z) == 0 and sum(w > 0 for w in z) == 38
            level = -u * v
            for w, p, q in zip(z, px, py):
                value = v * p + u * q
                assert value == level if w else value < level
    return a * b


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
    rows = [ordered(p + 1, m - 1 - j, j) for j in range(3)]
    scores = tuple([max(row)] for row in rows)
    out = []
    for e in range(min(m - int(b > 0), comb(m, 2)) + 1):
        h = max(0, e + b - 2)
        best = allocation(m, e, 0, b > 0, scores)
        # At shallow depths the vertex bound alone suffices.
        if 40 <= p <= 53:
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
TRANSFER = {43: 8, 44: 27, 45: 32, 46: 23, 47: 16, 48: 10}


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

    for d in (2, 3, 4) if slots < 6 else (3, 4):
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
def tail_price(p, cap, h):
    return sum(
        t * (comb(cap, r) + h * comb(cap - 1, r - 1))
        for r, t in prices(p + 1, cap)[0].items()
        if r >= 3
    )


@cache
def adjusted(p, g, j, k, x, incoming, units=6, c=60):
    a = TRANSFER.get(p, 0) if g else 0
    b = incoming if j else 0
    # A negative argument flags the high transfer at depth 45.
    if c < 0:
        a = 38
        c = -c
    if p == 45 and g and c == 60:
        a = 38
    z = weight(p + 1, 2)
    path = units == 1
    if g and c != 60:
        # Count lost pair occurrences from the parent graph. Any
        # overcharge due to leaves and exceptions is repaid in charge_at.
        h = max(0, k + g - 2)
        n = N - p - 1 - g - j
        cap = n - h
        if cap >= 4:
            touched = 2 * h
            if units < 6:
                touched = min(touched, max(0, k + units + g - 2 - c))
            lost = max(0, N - p - c - 2 * (g + j) - touched)
            rate = prices(p + 1, cap)[0].get(2, 0)
            assert x == k * z + occurrences(p + 1, n, h)
            assert 35 * rate <= 16 * (z // 64)
            x = max(k * z + weight(p + 1, 3), x - lost * rate)
            stronger = max(0, 2 * h - 2 * (2 * cap - 4) - (h + 1) // 2)
            base = occurrences(p + 1, n, h)
            x = min(x, k * z + max(weight(p + 1, 3), base - stronger * rate))
    if g == 2 and path and cap >= 4:
        # All k exchanges lie on a single path when there are no
        # exceptional triples caused by leaves. At most one path
        # vertex can occur. Price pairs outside this path separately.
        t3 = weight(p + 1, 3)
        t4 = weight(p + 1, 4)
        mix = 2 * weight(p + 1, 5)
        assert mix < t4
        bound = (2 * cap - 4) * t3 + (comb(cap, 2) + k * (cap - 1)) * mix
        bound += 2 * (t4 - mix) * comb(cap - 1, 2)
        bound += tail_price(p, cap, k)
        # Alternatively move the charge of a mixed pair to an outside triple
        # on the opposite side. For size >=6 a pair costs only 2 W6.
        newmix = 2 * weight(p + 1, 6) if cap >= 6 else 0
        save = (mix - newmix) * (
            (comb(cap, 2) + k * (cap - 1)) - 2 * comb(cap - 1, 2) - comb(cap - 1, 3)
        )
        bound -= max(0, save)
        x = min(x, k * z + bound)
    units = min(c, units)
    y = x - k * z
    bonus = 2 * min(3, units) * y
    if a and units in (1, 2, 3, 4):
        # Child triples use an endpoint or a first or last singleton slot.
        h = max(0, k + g - 2)
        cap = N - p - 1 - g - j - h
        tr = min(y, max(0, 2 * cap - 4) * weight(p + 1, 3))
        bonus = min(bonus, (units * (3 * y + tr) + 1) // 2)
    if a and units == 1 and c and cap >= 3:
        pair = (3 * weight(p + 1, 4) + 1) // 2
        single = 4 * weight(p + 1, 3) - 2 * pair
        assert single >= pair >= 0
        budget = cap * single + (c * (cap - 1) + h) * pair
        excess = 3 * single - 4 * weight(p + 1, 3)
        cost = max(4 * weight(p + 1, 3), 2 * (budget - excess))
        bonus = min(bonus, (6 * y + cost + 4) // 5)
    if a and 1 <= units <= 4 and cap >= 3 and c <= 10:
        # Price r/s directly. Scale to 120. Singleton 1/3 for ordinary triples,
        # II pair covers extra 1/3; quad mixed 1/4. Pair base L/5.
        t3 = weight(p + 1, 3)
        t4 = weight(p + 1, 4)
        t5 = weight(p + 1, 5)
        ii = comb(units, 2) + (c - units) * (units - 1)
        mix = min(c * (cap - 1) + units * h, c * (N - p - 1 - g))
        pairs = comb(cap, 2) + h * (cap - 1)
        pay = (2 * cap - 4) * (40 * t3 - 60 * t4) + 2 * ii * 40 * t3 + 120 * t4
        base = 24 * units * t5
        pay += 2 * (pairs * base + mix * max(0, 30 * t4 - base))
        # can count s>=6 with prices >=3 for min side >=3
        pay += 20 * units * tail_price(p, cap, h)
        if units > 1:
            # switch pair base to 24*t5, price extra triples
            diff = 24 * (units - 1) * t5
            pay -= max(0, 2 * diff * (pairs - mix - ii * (N - p - 3)))
        bonus = min(bonus, (pay + 19) // 20)
    if a and c and (units < 6 or c <= 16):
        for d, v in limited(p, c, c if units == 6 else units):
            bonus = min(bonus, d * y + v)
    if a and 1 <= c <= 12:
        bonus = min(bonus, 6 * c * max(ordered(p + 2, N - p - 2 - g - j, 0)))
    # Beyond pairs, the excess discount also reduces the transfer.
    debit = min(32, b) * x + max(0, b - 32) * k * z
    scale = max(0, a - 3 * max(0, b - 32) // max(1, min(3, units)))
    return x + (scale * bonus - 6 * debit + 191) // 192


@cache
def adjmax(p, m, g, j, incoming):
    row = ordered(p + 1, m - 1 - g - j, g)
    return max(adjusted(p, g, j, k, x, incoming) for k, x in enumerate(row))


@cache
def prefixes(p, m, width, incoming, i, limit):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        rows = [ordered(p + 1, m - 1 - g - j, g) for j in range(width)]

        # Six means that only the global isolate count limits the slots.
        def entry(k, units):
            return max(
                adjusted(p, g, j, k, row[k], incoming, units, limit) + w * j
                for j, row in enumerate(rows)
                if k < len(row)
            )

        peak = [entry(k, 6) for k in range(len(rows[0]))]
        prefix = []
        value = 0
        for x in peak:
            value = max(value, x)
            prefix.append(value)
        prefix.extend([value] * (m + 3 - len(prefix)))
        if p in TRANSFER:
            # Every partner pool includes all isolates. Smaller ranks can
            # use the bound at the first possible rank by monotonicity.
            start = max(0, abs(limit) - 1)
            for r in reversed(range(start, m + 3)):
                end = max(0, r - g - 2)
                prefix[r] = max(
                    [prefix[end - 1] if end else 0]
                    + [entry(k, r + 3 - g - k) for k in range(end, min(r + 1, len(peak)))]
                )
            prefix[:start] = [prefix[start]] * start
        scores.append(prefix)
    return scores


@cache
def ranked(p, m, width, incoming, i, t, limit):
    scores = []
    for special in prefixes(p, m, width, incoming, i, limit):
        prefix = special.copy()
        for r in reversed(range(m + 2)):
            prefix[r] = max(prefix[r], prefix[r + 1] - t)
        assert all(x <= y for x, y in zip(prefix, prefix[1:]))
        scores.append(prefix)
    return scores


@cache
def charge_at(p, m, e, width, incoming, a, i):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = z if a == 0 else 17 * z // 20
    c = m - e - a // 2
    limit = c if p in TRANSFER else 60
    if p == 45 and e <= 14:
        limit = -c
    one, two = ranked(p, m, width, incoming, i, t, limit)

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted((one[r] - two[r] for r in caps), reverse=True)
        return sum(two[r] for r in caps) + sum(gains[:leaves])

    def two_leaves(h):
        # Baseline neighbor counts max(1,l-1). For l >= 2 each
        # nonsaturation removes one from up to two rank caps.
        pos = e + 1 - h
        caps = [m - 2 - max(1, l - 1) for l in range(1, h + 1)]
        caps += [max(0, c - 1 + (min(h, r) if r >= 2 else 0)) for r in range(1, pos + 1)]

        def loss(index):
            r = caps[index]
            low = max(0, r - 1)
            return min(one[r] - one[low], two[r] - two[low])

        paid = best = 0
        for l in range(2, h + 1):
            drop = loss(l - 1) + (loss(h + l - 1) if l <= pos else 0)
            paid, best = best + drop, min(best + drop, paid)
        return part(caps, 2) - best

    if a == 2:
        h = (e + 2) // 2
        charge = max(two_leaves(h), two_leaves(h - 1))
    elif a and a <= e // 2:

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
    elif a:
        charge = part(leaf_caps(m, e, a), a)
    else:
        charge = cycle_charge(m, e, two)
    tax = z // 64
    iso = max(adjmax(p, m, 0, j, incoming) + 4 * (t + tax) + w * j for j in range(width))
    return charge + (5 * t + 3 * tax) * a + (m - c) * (a // 2) * tax, iso, w


def sharp(p, m, e, f, free, width, incoming, scores, floor):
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
        indices = (5 * v, 7 * v, 10 * v, 12 * v) if v else (11,)
        if p == 46 and f <= 20:
            indices = (145, 170, 190, 210, 240, 270)
        for i in indices if width > 1 else (0,):
            charge, iso, w = charge_at(p, m, e, width, incoming, a, i)
            val = min(val, charge + c * max(iso, free) - 2 * f * w)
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
    if f and not 44 <= p <= 50:
        return general(p)
    width = 1 + min(4 if f else 0, {44: 2, 45: 2, 46: 2, 47: 2, 48: 2, 49: 2, 50: 4}.get(p, 0))
    incoming = 38 if p == 46 and 1 <= f <= 14 else TRANSFER.get(p - 1, 0)
    best = 0
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e if p <= 48 else e + f)
        scores = [
            [adjmax(p, m, g, j, incoming) if g or j else free for j in range(width)]
            for g in range(3)
        ]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 43 <= p <= 50 and e >= 3:
            value = min(value, sharp(p, m, e, f, free, width, incoming, scores, best))
        best = max(best, value)
    return best


def upper():
    for p in TRANSFER:
        assert all(weight(p + 2, s) % 32 == 0 for s in range(2, N - p - 2))
    assert tuple(TRANSFER) == tuple(range(43, 49))
    assert all(0 < v <= 32 for v in TRANSFER.values())
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert 15879312792000 * total == 3371274446816892561656542830282213961039 * factorial(N)
    assert cases == (
        212306067080896668167133540,
        89201020004286444952227820,
        51611069576447872542324103,
    )
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo == 44019008463725568 and lo <= hi and lo**24 > 15120**N
    assert comb(N, 47) == 3217533506933149454210801550
    assert 500 * hi < 33 * comb(N, 47)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
