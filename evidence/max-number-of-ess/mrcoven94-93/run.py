"""Exact finite ESS bounds for 90 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd

comb = cache(comb)

N = 90
BITS = (1, 2, 4, 8, 16)
Q = (3,) * 5
COLUMNS = (7, 13, 13, 13, 13, 14, 14, 19, 19, 19, 21, 21, 22, 25, 26, 26, 26, 26, 28)
D = (1566, -699, -4209, 2706, 636)
DATA = {
    7: ((33150, 29235, 0, 0, 15105, 0, 0, 0, 0, 0), (22020, -38265, -42000, 0, 0)),
    13: ((0, -18165, -8160, 0, 0, 0, 0, -8565, 0, 0), (-42000, 0, -42000, -33540, 0)),
    14: ((0, 0, 0, 0, 2865, 27765, 0, 27270, 0, 0), (0, -42000, -33495, 42000, 0)),
    19: ((-33255, 0, 0, -34590, 0, 0, -34185, 0, 0, 0), (-42000, -35880, 0, 0, -42000)),
    21: ((0, 3315, 0, 7530, 0, 0, 0, 0, -8145, 0), (120, 0, -21360, 0, -42000)),
    22: ((0, 0, 0, 0, 15285, 0, 36765, 0, 30240, 0), (0, -38445, -42000, 0, 18945)),
    25: ((0, 0, -42000, -38770, 0, 0, 0, 0, 0, -36030), (-16620, 0, 0, -42000, -20800)),
    26: ((0, 0, 0, 0, 0, -15135, -16065, 0, 0, -8850), (0, -42000, 0, -42000, -37440)),
    28: ((0, 0, 0, 0, 0, 0, 0, -9765, -4725, -4290), (0, 0, -24540, -42000, -42000)),
}
L = 10**10
R = 10**14
M = 19 * L * 10 * R**2
TARGET = tuple(q * L + 4 * (L // 5 - d) for q, d in zip(Q, D))
ROWS = range(5)
COLS = range(19)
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
        return M // (19 * L) * TARGET[i % 5] + DATA[COLUMNS[i // 5]][1][i % 5]

    def entry(i, j):
        v = -M + reward(i) + reward(j) - M * (i % 5 == j % 5)
        if i // 5 == j // 5:
            v -= M + 19 * penalty(COLUMNS[i // 5])[i % 5][j % 5]
        return v
    return tuple(tuple(entry(i, j) for j in cells) for i in cells)


def layout(tree):
    # Orient the row tree away from zero. Work in units of 1/(19 L).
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
            gap = (v[k] - v[i] + L * (u[k] - u[i]) + p[i][j] * b
                   - p[k][i] * a - p[k][j] * b)
            assert abs(gap) > 400 * L, gap
            if gap > 0:
                bad |= 1 << (5 * t + k)
    return bad


def stationary(A, support):
    s = list(support)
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
    groups = [s[sum(Q[:i]):sum(Q[:i + 1])] for i in ROWS] + [[i] for i in s[sum(Q):]]
    # Solve for group totals. The shift within each group is recovered below.
    A = [[sum(full[i][j] for i in g for j in h) * (36 // (len(g) * len(h)))
          for h in groups] for g in groups]
    z, det = stationary(A, range(len(groups)))
    active = [0] * n
    for val, group in zip(z, groups):
        u = [DATA[COLUMNS[keep[i] // 5]][1][keep[i] % 5] for i in group]
        for i, shift in zip(group, u):
            active[i] = (6 // len(group)) * (
                M * val + det * (len(group) * shift - sum(u))
            )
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
    s = [keep.index(5 * c + i) for c, mask in zip(labels, masks)
         for i in ROWS if mask & BITS[i]]
    assert len(set(s)) == len(s) == 23
    fill.cache_clear()
    return grouped(A, s, keep)


def right_block():
    reps = []
    assert len(COLUMNS) == 19 and all(0 < c < 32 and c.bit_count() == 3 for c in COLUMNS)
    assert Q == (3,) * 5 and L % 5 == 0
    assert len(D) == 5 and sum(D) == 0 and sum(TARGET) == 19 * L
    for q, t in zip(Q, TARGET):
        assert abs(5 * t - (5 * q + 4) * L) * 20000 <= 95 * L
        assert (q + 1) * 5 * (20000 - 19) > (5 * q + 4) * 20000 + 190
    assert 2 * 24 * 95 < 20000 <= R
    assert M % (19 * L) == 0 and M >= 39 * L * R**2
    assert M > 38 * L * 23 * 24 and 20 * 24 * 19 * L < R
    keep = [i for i in range(95) if COLUMNS[i // 5] & BITS[i % 5]]
    A = matrix(keep)
    assert len(A) == 57 and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    table = singleton_table()
    assert sum(copies for copies, _ in table.values()) == comb(19, 4)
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
                cols = tuple([c for c in COLS if COLUMNS[c] == m][types[:i].count(m)]
                             for i, m in enumerate(types))
                reps.append(witness(A, keep, tree, cols))
                checked = True
        assert checked
    assert (trees, classes, len(table)) == (125, 5265, 302)
    assert counts == [96503, 5593, 34, 0, 0]
    assert totals == [10055505072, 570172704, 3288912, 0, 0]
    return A, reps, totals[0]


def singleton_table():
    # Coefficients for seven or eight singleton columns at a time. In base four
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
            a = poly(tuple(left[:7]))
            b = poly(tuple(left[7:]))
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


def assignments(masks, columns):
    # Bits mark the masks already used in earlier labelled columns.
    assert len(set(masks)) == 7 and len(masks) == 11
    dp = {0: 1}
    for col in columns:
        nxt = {}
        for i, mask in enumerate(masks):
            if col & mask != mask:
                continue
            bit = 1 << i
            for used, count in dp.items():
                if not used & bit:
                    key = used | bit
                    nxt[key] = nxt.get(key, 0) + count
        dp = nxt
    # Each row has two distinguishable copies of its singleton.
    result, rem = divmod(dp.get(2047, 0), 2**4)
    assert rem == 0
    return result


def left_block():
    columns = (7, 7, 11, 11, 11, 13, 13, 13, 14, 14, 14)
    cells = range(44)
    full = tuple(tuple(int(i == j) - 1000000 * ((i % 4 == j % 4) + (i // 4 == j // 4))
                       for j in cells) for i in cells)
    swaps(full, 4)
    keep = [i for i in cells if columns[i // 4] & BITS[i % 4]]
    A = tuple(tuple(full[i][j] for j in keep) for i in keep)
    assert len(A) == 33 and 15 * 44 < 1000 and 1000**2 == 1000000
    assert 3 * (1000 - 11) * 4 > (1000 + 4) * 11
    # A uniform-margin comparison distribution in units of 1/264.
    y = (
        ((9, 9, 6, 0),) * 2
        + ((8, 8, 0, 8),) * 3
        + ((8, 0, 9, 7),) * 3
        + ((0, 8, 9, 7),) * 3
    )
    assert tuple(sum(b for b, x in zip(BITS, col) if x) for col in y) == columns
    assert all(sum(col) == 24 and min(col) >= 0 for col in y)
    assert all(sum(row) == 66 for row in zip(*y))
    reps = []
    counts = []
    for tree in trees(4):
        masks = BITS[:4] * 2 + tree
        counts.append(assignments(masks, columns))
        # Pick a fitting permutation for the combined check.
        @cache
        def fit(c, left):
            if not left:
                return ()
            for j, mask in enumerate(left):
                if mask & columns[c] == mask:
                    tail = fit(c + 1, left[:j] + left[j + 1:])
                    if tail is not None:
                        return (mask,) + tail

        pattern = fit(0, masks)
        fit.cache_clear()
        assert sorted(pattern) == sorted(masks)
        support = [i for i in cells if pattern[i // 4] & BITS[i % 4]]
        assert len(support) == 14 and all(i in keep for i in support)
        z, det = stationary(full, support)
        assert sum(z) == det and all((x > 0) == (i in support) for i, x in enumerate(z))
        pay = [sum(row[j] * z[j] for j in support) for row in full]
        level = pay[support[0]]
        assert level < 0 and all(v == level if z[i] else v < level for i, v in enumerate(pay))
        reps.append(primitive([z[i] for i in keep], -level))
    assert sorted(counts) == [29916] * 3 + [34695] * 6 + [41715] * 6 + [46494]
    return A, reps, sum(counts)


def lower():
    left, xs, a = left_block()
    right, ys, b = right_block()
    A = (tuple(row + (0,) * 57 for row in left)
         + tuple((0,) * 33 + row for row in right))
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert max(map(max, right)) < 0
    assert len(xs) == 16 and len(ys) == 125
    assert a == 594702 and b == 10055505072

    # Recompute payoffs on the actual restricted matrix. Cache the
    # products for the two summands before forming all 2000 splits.
    def products(reps, offset):
        for z, cost in reps:
            entries = [(i + offset, x) for i, x in enumerate(z) if x]
            pay = [sum(row[i] * x for i, x in entries) for row in A]
            yield z, cost, pay

    right_pay = list(products(ys, 33))
    for x, u, px in products(xs, 0):
        for y, v, py in right_pay:
            z = [v * w for w in x] + [u * w for w in y]
            assert min(z) == 0 and sum(w > 0 for w in z) == 37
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
        if p >= 38:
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
TRANSFER = {41: 15, 42: 36, 43: 23, 44: 16, 45: 12}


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

    for d in (1, 2, 3, 4):
        cap = min(m - c, (6 - d) * slots // d)
        if d == 1 and slots >= 3:
            continue
        types = sorted((capacity(a, b), a, b)
                       for a in range(slots + 1) for b in range(cap + 1))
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
def adjusted(p, g, j, k, x, units=6, c=50):
    a = TRANSFER.get(p, 0) if g else 0
    b = TRANSFER.get(p - 1, 0) if j else 0
    z = weight(p + 1, 2)
    if g and c != 50:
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
            assert 17 * rate <= 8 * (z // 64)
            x = max(k * z + weight(p + 1, 3), x - lost * rate)
    units = min(c, units)
    y = x - k * z
    bonus = 2 * min(3, units) * y
    if a and units in (1,2):
        # Child triples use an endpoint or a first or last singleton slot.
        h = max(0, k + g - 2)
        cap = N - p - 1 - g - j - h
        tr = min(y, max(0, 2 * cap - 4) * weight(p + 1, 3))
        bonus = min(bonus, (units * (3 * y + tr) + 1) // 2)
    if a and c and units < 6:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if a and 1 <= c <= 12:
        bonus = min(bonus, 6 * c * max(ordered(p + 2, N - p - 2 - g - j, 0)))
    # When the discount exceeds one, use only the known pair mass
    # for the negative part of the coefficient.
    debit = min(32, b) * x + max(0, b - 32) * k * z
    return x + (a * bonus - 6 * debit + 191) // 192


@cache
def adjmax(p, m, g, j):
    row = ordered(p + 1, m - 1 - g - j, g)
    return max(adjusted(p, g, j, k, x) for k, x in enumerate(row))


@cache
def ranked(p, m, width, i, t, limit):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        rows = [ordered(p + 1, m - 1 - g - j, g) for j in range(width)]

        # Six means that only the global isolate count limits the slots.
        def entry(k, units):
            return max(adjusted(p, g, j, k, row[k], units, limit) + w * j
                       for j, row in enumerate(rows) if k < len(row))

        peak = [entry(k, 6) for k in range(len(rows[0]))]
        prefix = []
        value = 0
        for x in peak:
            value = max(value, x)
            prefix.append(value)
        prefix.extend([value] * (m + 3 - len(prefix)))
        if p in TRANSFER:
            for r in reversed(range(m + 3)):
                end = max(0, r - g - 2)
                prefix[r] = max([prefix[end - 1] if end else 0] +
                    [entry(k, r + 3 - g - k) for k in range(end, min(r + 1, len(peak)))])
        for r in reversed(range(m + 2)):
            prefix[r] = max(prefix[r], prefix[r + 1] - t)
        assert all(x <= y for x, y in zip(prefix, prefix[1:]))
        scores.append(prefix)
    return scores


@cache
def charge_at(p, m, e, width, a, i):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = z if a == 0 else 4 * z // 5
    c = m - e - a // 2
    one, two = ranked(p, m, width, i, t, c if p in TRANSFER else 50)

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted((one[r] - two[r] for r in caps), reverse=True)
        return sum(two[r] for r in caps) + sum(gains[:leaves])

    def two_leaves(h):
        # Baseline neighbor counts max(1,l-1). For l >= 2 each
        # nonsaturation removes one from up to two rank caps.
        pos = e + 1 - h
        caps = [m - 2 - max(1, l - 1) for l in range(1, h + 1)]
        caps += [max(0, c - 1 + (min(h, r) if r >= 2 else 0))
                 for r in range(1, pos + 1)]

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
    elif a:
        charge = part(leaf_caps(m, e, a), a)
    else:
        charge = cycle_charge(m, e, two)
    tax = z // 64
    iso = max(adjmax(p, m, 0, j) + 4 * (t + tax) + w * j for j in range(width))
    return charge + 3 * a * (t + tax) + (m - c) * (a // 2) * tax, iso, w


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
        indices = (4 * v, 7 * v, 10 * v, 13 * v) if v else (11,)
        for i in (indices if width > 1 else (0,)):
            charge, iso, w = charge_at(p, m, e, width, a, i)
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
    if f and not 42 <= p <= 47:
        return general(p)
    width = 1 + min(f, {42: 2, 43: 2, 44: 2, 45: 2, 46: 2, 47: 4}.get(p, 0))
    best = 0
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e if p <= 45 else e + f)
        scores = [
            [adjmax(p, m, g, j) if g or j else free
             for j in range(width)]
            for g in range(3)
        ]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 41 <= p <= 47 and e >= 3:
            value = min(value, sharp(p, m, e, f, free, width, scores, best))
        best = max(best, value)
    return best


def upper():
    assert all(0 < x <= 36 for x in TRANSFER.values())
    for p in TRANSFER:
        assert all(weight(p + 2, s) % 32 == 0 for s in range(2, N - p - 2))
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert total * 76017960928 == 552134961005001836504897472830081865 * factorial(N)
    assert cases == (7263217195840776031935838, 3271204986485366419230537,
                     1889141804859284669432671)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo == 5980028977328544 and lo <= hi and lo**24 > 15120**N
    assert lo >= 5500000000000000
    assert comb(N, 45) == 103827421287553411369671120
    assert 100 * hi < 7 * comb(N, 45)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
