"""Exact finite ESS bounds for 89 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd

comb = cache(comb)

N = 89
BITS = (1, 2, 4, 8, 16)
Q = (4, 3, 3, 3, 3)
COLUMNS = (7, 7, 7, 11, 11, 11, 13, 13, 14, 19, 19, 21, 21, 22, 25, 25, 26, 28, 28, 30)
D = (1967, -450, 883, -367, -2033)
DATA = {
    7: ((-46567, -48917, 0, 0, -47417, 0, 0, 0, 0, 0), (-42833, -41183, -49250, 0, 0)),
    11: ((-44917, 0, -45000, 0, 0, -47250, 0, 0, 0, 0), (-49250, -49250, 0, 42500, 0)),
    13: ((0, -49250, -45000, 0, 0, 0, 0, -47583, 0, 0), (-42500, 0, -49250, 49250, 0)),
    14: ((0, 0, 0, 0, -34250, -39917, 0, -35500, 0, 0), (0, -49250, -45083, 43500, 0)),
    19: ((-25583, 0, 0, -24000, 0, 0, -31250, 0, 0, 0), (-29917, -49250, 0, 0, 44167)),
    21: ((0, -34917, 0, -33333, 0, 0, 0, 0, -37917, 0), (-28833, 0, -49250, 0, 49250)),
    22: ((0, 0, 0, 0, -23083, 0, -29833, 0, -24750, 0), (0, -42750, -36083, 0, 49250)),
    25: ((0, 0, -26000, -24533, 0, 0, 0, 0, 0, -31917), (-49250, 0, 0, 22300, 24300)),
    26: ((0, 0, 0, 0, 0, -3500, -9167, 0, 0, -15917), (0, -18750, 0, 49250, 35250)),
    28: ((0, 0, 0, 0, 0, 0, 0, -23167, -24833, -31917), (0, 0, -49250, 27000, 29000)),
    30: ((0, 0, 0, 0, 49250, 25167, 15500, 41583, 35917, 8083), (0, -49250, 38417, -11250, -49250)),
}
L = 10**10
R = 10**15
M = 20 * L * 10 * R**2
TARGET = tuple(q * L + 4 * (L // 5 - d) for q, d in zip(Q, D))
ROWS = range(5)
COLS = range(20)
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
        return M // (20 * L) * TARGET[i % 5] + DATA[COLUMNS[i // 5]][1][i % 5]

    def entry(i, j):
        v = -M + reward(i) + reward(j) - M * (i % 5 == j % 5)
        if i // 5 == j // 5:
            v -= M + 20 * penalty(COLUMNS[i // 5])[i % 5][j % 5]
        return v
    return tuple(tuple(entry(i, j) for j in cells) for i in cells)


def layout(tree):
    # Orient the row tree away from zero. Work in units of 1/(20 L).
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
    A = [[sum(full[i][j] for i in g for j in h) * (144 // (len(g) * len(h)))
          for h in groups] for g in groups]
    z, det = stationary(A, range(len(groups)))
    active = [0] * n
    for val, group in zip(z, groups):
        u = [DATA[COLUMNS[keep[i] // 5]][1][keep[i] % 5] for i in group]
        for i, shift in zip(group, u):
            active[i] = (12 // len(group)) * (
                M * val + det * (len(group) * shift - sum(u))
            )
    z = active
    assert sum(z) == 12 * M * det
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
    fill.cache_clear()
    assert singles is not None
    labels = singles + cols
    masks = tuple(b for b, q in zip(BITS, Q) for _ in range(q)) + tree
    assert sorted(labels) == list(COLS)
    s = [keep.index(5 * c + i) for c, mask in zip(labels, masks)
         for i in ROWS if mask & BITS[i]]
    assert len(set(s)) == len(s) == 24
    return grouped(A, s, keep)


def right_block():
    reps = []
    assert len(COLUMNS) == 20 and all(0 < c < 32 and c.bit_count() in (3, 4) for c in COLUMNS)
    assert Q == (4, 3, 3, 3, 3) and L % 5 == 0
    assert len(D) == 5 and sum(D) == 0 and sum(TARGET) == 20 * L
    for q, t in zip(Q, TARGET):
        assert abs(5 * t - (5 * q + 4) * L) * 20000 <= 100 * L
        assert (q + 1) * 5 * (20000 - 20) > (5 * q + 4) * 20000 + 200
    assert 2 * 25 * 100 < 20000 <= R
    assert M % (20 * L) == 0 and M >= 50 * L * R**2
    assert M > 40 * L * 24 * 25 and 20 * 25 * 20 * L < R
    keep = [i for i in range(100) if COLUMNS[i // 5] & BITS[i % 5]]
    A = matrix(keep)
    assert len(A) == 61 and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    table = singleton_table()
    assert sum(copies for copies, _ in table.values()) == comb(20, 4)
    pairs = [u | v for u, v in combinations(BITS, 2)]
    eligible = {e: [m for m in sorted(DATA) if e & m == e] for e in pairs}
    counts = [0] * 6
    totals = [0] * 6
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
    assert (trees, classes, len(table)) == (125, 16686, 686)
    assert counts == [143797, 8835, 228, 0, 0, 0]
    assert totals == [48416936636, 2839368372, 70790112, 0, 0, 0]
    return A, reps, totals[0]


def singleton_table():
    # Coefficients for eight singleton columns at a time. In base five
    # each digit counts assignments to one row, with no carry allowed.
    @cache
    def poly(masks):
        if not masks:
            return {0: 1}
        prev = poly(masks[:-1])
        out = {}
        for i in ROWS:
            if masks[-1] & BITS[i]:
                b = 5**i
                for k, v in prev.items():
                    if k // b % 5 < Q[i]:
                        out[k + b] = out.get(k + b, 0) + v
        return out

    target = sum(q * 5**i for i, q in enumerate(Q))
    table = {}
    assert set(COLUMNS) == set(DATA)
    for indices in combinations(COLS, 4):
        key = tuple(sorted(COLUMNS[i] for i in indices))
        if key not in table:
            left = list(COLUMNS)
            for m in key:
                left.remove(m)
            a = poly(tuple(left[:8]))
            b = poly(tuple(left[8:]))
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


def left_block():
    cells = range(28)
    A = tuple(tuple(int(i == j) - 14000000 * ((i % 4 == j % 4) + (i // 4 == j // 4))
                    for j in cells) for i in cells)
    swaps(A, 4)
    assert 14000000 >= 2000**2 and 11 * 28 < 2000
    assert 2 * (2000 - 7) * 4 > 7 * (2000 + 4)
    reps = []
    for tree in trees(4):
        masks = BITS[:4] + tree
        s = [i for i in cells if masks[i // 4] & BITS[i % 4]]
        assert len(s) == 10 and len(set(masks)) == 7
        z, det = stationary(A, s)
        assert sum(z) == det and all((x > 0) == (i in s) for i, x in enumerate(z))
        pay = [sum(row[j] * z[j] for j in s) for row in A]
        level = pay[s[0]]
        assert level < 0 and all(v == level if z[i] else v < level for i, v in enumerate(pay))
        reps.append(primitive(z, -level))
    assert len(reps) == 16
    return A, reps, len(reps) * factorial(7)


def lower():
    left, xs, a = left_block()
    right, ys, b = right_block()
    A = (tuple(row + (0,) * 61 for row in left)
         + tuple((0,) * 28 + row for row in right))
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert max(map(max, right)) < 0
    assert len(xs) == 16 and len(ys) == 125
    assert a == 80640 and b == 48416936636

    # Recompute payoffs on the actual restricted matrix. Cache the
    # products for the two summands before forming all 2000 splits.
    def products(reps, offset):
        for z, cost in reps:
            entries = [(i + offset, x) for i, x in enumerate(z) if x]
            pay = [sum(row[i] * x for i, x in entries) for row in A]
            yield z, cost, pay

    right_pay = list(products(ys, 28))
    for x, u, px in products(xs, 0):
        for y, v, py in right_pay:
            z = [v * w for w in x] + [u * w for w in y]
            assert min(z) == 0 and sum(w > 0 for w in z) == 34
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
    if p >= 35:
        return tuple(e * weight(p, 2) + occurrences(p, m, max(0, e + b - 2))
                     for e in range(min(m - int(b > 0), comb(m, 2)) + 1))
    rows = [ordered(p + 1, m - 1 - j, j) for j in range(3)]
    scores = tuple([max(row)] for row in rows)
    out = []
    for e in range(min(m - int(b > 0), comb(m, 2)) + 1):
        best = allocation(m, e, 0, b > 0, scores)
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
        # Relax to the largest possible number of negative leaves.
        # This minimizes every prefix requirement simultaneously.
        d = min(a, h)
        high = b - (h - d)
        needs = []
        for k in range(1, h + 1):
            edges = k + max(0, k - d)
            needs.append(max(1 + int(k > d), (edges + 1) // 2, edges - high))
        if needs and needs[-1] > pos:
            continue
        neg = [max(0, m - 2 - n) for n in needs]
        nonneg = [max(0, bisect_left(needs, r) + c - 1) for r in range(1, pos + 1)]
        cases.append(neg + nonneg)
    return cases


# At each transfer, numerators over 60 for all large members and
# an additional discount for triples in the next general family.
RATES = {40: (11, 0), 41: (28, 0), 42: (34, 0), 43: (0, 38)}


@cache
def other_bound(p, m, k, g):
    # Repeat the occurrence bound for sizes >= 4 only. A singleton
    # occurrence suffices for any partition with a side of size one.
    h = max(0, k + g - 2)
    cap = m - h
    if cap < 4:
        return 0
    cost, _ = prices(p, cap)
    return 2 * weight(p, 4) * cap + sum(
        t * (comb(cap, r) + h * comb(cap - 1, r - 1))
        for r, t in cost.items() if r >= 2
    )


@cache
def adjusted(p, g, j, k, x, slots=4):
    a, b = RATES.get(p, (0, 0)) if g else (0, 0)
    d, h = RATES.get(p - 1, (0, 0)) if j else (0, 0)
    pairs = k * weight(p + 1, 2)
    discount = (x * d + pairs * h) // 60
    # Pay the preceding transfer for unused degree at this vertex.
    credit = ((d + h) * (2 - g) * weight(p, 3) + 179) // 180 if d + h else 0
    base = x - discount + credit
    if not (a + b):
        return base
    # Each interior triple needs a first or last singleton occurrence.
    cap = N - p - 1 - g - j - max(0, k + g - 2)
    triples = min(x - pairs, max(0, 2 * cap - 4) * weight(p + 1, 3))
    other = x - pairs - triples
    # The remaining all-free triples are covered at the free children.
    pure = min(triples, (2 - g) * weight(p + 1, 3))
    if slots < 3:
        bonus = slots * (4 * (a + b) * triples + 3 * a * other)
    elif slots == 3:
        bonus = a * (9 * (x - pairs) + 3 * pure) + b * (8 * triples + 4 * pure)
    else:
        large = other_bound(p + 1, N - p - 1 - g - j, k, g)
        bonus = a * (8 * (x - pairs) + 4 * min(x - pairs, large + pure))
        bonus += b * (8 * triples + 4 * pure)
    return base + (bonus + 719) // 720


@cache
def adjmax(p, m, g, j):
    row = ordered(p + 1, m - 1 - g - j, g)
    return max(adjusted(p, g, j, k, x) for k, x in enumerate(row))


@cache
def narrow(p, m, u):
    # A spanning path on u+1 partners leaves only one partner slot.
    # Give pairs disjoint from the partners the higher price.
    cap = m - u
    if cap < 3:
        return 0
    w3, w4, w5 = (weight(p, i) for i in (3, 4, 5))
    low = 2 * w5
    high = 2 * w4 - low
    single = 2 * w3 - high - 2 * low
    assert high >= low >= 0 and single >= 2 * w4
    cost, _ = prices(p, cap)
    v = sum(y * (comb(cap, r) + u * comb(cap - 1, r - 1))
            for r, y in cost.items() if r >= 3)
    v += cap * single + low * (comb(cap, 2) + u * (cap - 1))
    v += (high - low) * comb(cap - 1, 2)
    return max(w3, v - (3 * single - 2 * w3))


@cache
def ranked(p, m, width, i, t, c):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        rows = [ordered(p + 1, m - 1 - g - j, g) for j in range(width)]
        # For each slot limit, optimize forbidden degree j, then
        # total triples k >= u with a penalty for k-u exceptions.
        peaks = []
        for slots in (range(1, 5) if p in RATES or g == 2 else (4,)):
            if slots == 1 and g == 2:
                # Exactly u = r. Here the bound on larger members depends
                # on u, so optimize over k explicitly before moving on.
                z = weight(p + 1, 2)
                peaks.append([
                    max(adjusted(p, g, j, k, min(row[k], k * z + narrow(p + 1, m - 1 - g - j, u)),
                                 min(c, 1)) + w * j - t * (k - u)
                        for j, row in enumerate(rows) for k in range(u, len(row)))
                    for u in range(len(rows[0]))
                ])
                continue
            peak = [max(adjusted(p, g, j, k, row[k], min(c, slots)) + w * j
                        for j, row in enumerate(rows) if k < len(row))
                    for k in range(len(rows[0]))]
            for u in reversed(range(len(peak) - 1)):
                peak[u] = max(peak[u], peak[u + 1] - t)
            peaks.append(peak)
        if len(peaks) == 1:
            peaks *= 4
        scores.append([
            max(peaks[min(3, r - u + 2 - g)][u]
                for u in range(min(r + 1, len(peaks[0]))))
            for r in range(m)
        ])
    return scores


@cache
def charge_at(p, m, e, width, a, i):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = z if not a else 3 * z // 4
    one, two = ranked(p, m, width, i, t, min(4, m - e - a // 2) if p in RATES else 4)

    delta = [x - y for x, y in zip(one, two)]

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted(map(delta.__getitem__, caps), reverse=True)
        return sum(map(two.__getitem__, caps)) + sum(gains[:leaves])

    if a:
        cases = leaf_caps(m, e, a)
        charge = max(part(caps, a) for caps in cases)
    else:
        charge = cycle_charge(m, e, two)
    iso = max(adjmax(p, m, 0, j) + 4 * t + w * j for j in range(width))
    return charge + 3 * a * t, iso, w


def sharp(p, m, e, f, free, width, scores, floor):
    # Include the case of at most one positive direction.
    credit = (2 * m - 2 * e) * weight(p, 3) if p - 1 in RATES else 0
    best = max(ordered(p, m, 0)[e] + credit, floor)
    for b in reversed(range(max(0, 2 * e - m), e + 1)):
        a = 2 * (e - b)
        c = m - a - b
        # Ignore forbidden degrees to skip cases already covered.
        coarse = a * max(scores[1]) + b * max(scores[2]) + c * max(scores[0])
        if e * weight(p, 2) + coarse <= best:
            continue
        val = coarse
        if p - 1 in RATES:
            indices = [4 * sum(RATES[p - 1]) + off for off in (22, 14, 6, -2, -10, -18, 30, 38, 46)]
        else:
            indices = (11, 12, 10)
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
    # Each transfer restarts the forbidden layers.
    m = N - p
    if m <= 2:
        return 0
    if f and not 41 <= p <= 45:
        return general(p)
    width = 1 + min(f, max(0, 2 * (p - max([40] + [v for v in RATES if v < p]))))
    best = 0
    edges = list(range(min(m, comb(m, 2) - f) + 1))
    # Only the order of evaluation changes. Try likely maximizers first.
    if 41 <= p <= 45:
        guess = {41: 10 + f // 2, 42: 43, 43: 45, 44: 44, 45: 30}[p]
        edges.sort(key=lambda e: abs(e - guess))
    for e in edges:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e if p in RATES else e + f)
        scores = [
            [adjmax(p, m, g, j) if g or j else free
             for j in range(width)]
            for g in range(3)
        ]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 40 <= p <= 45 and e >= 3:
            value = min(value, sharp(p, m, e, f, free, width, scores, best))
        best = max(best, value)
    return best


def upper():
    for p in RATES:
        assert all(weight(p + 2, s) % 60 == 0 for s in range(2, N - p - 2))
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )

    assert 401616044537400 * total == 1497376226321682405623182863111492375493 * factorial(N)
    assert cases == (3728377505551178463726861, 709550324933045769626148, 427129778289605611096146)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 3700000000000000 < lo == 3904341770327040 <= hi and lo**24 > 15120**N
    assert comb(N, 44) == 51913710643776705684835560
    assert 1000000 * hi <= 71819 * comb(N, 44)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
