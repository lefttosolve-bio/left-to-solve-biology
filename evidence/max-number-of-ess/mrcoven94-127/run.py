"""Exact finite ESS bounds for 124 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd

comb = cache(comb)

N = 124
BITS = (1, 2, 4, 8, 16)
Q = (3, 3, 3, 3, 3)
COLUMNS = (7, 11, 11, 13, 13, 14, 14, 19, 19, 21, 21, 22, 22, 25, 25, 26, 26, 28, 28)
D = (-7000, 3000, -7000, 5500, 5500)
DATA = {
    7: ((9980000, 9988750, 0, 0, 9987500, 0, 0, 0, 0, 0), (9921250, 9838750, 10000000, 0, 0)),
    11: ((9817500, 0, 9835000, 0, 0, 9835000, 0, 0, 0, 0), (10000000, 10000000, 0, 10000000, 0)),
    13: ((0, 9958750, 10000000, 0, 0, 0, 0, 10000000, 0, 0), (9867500, 0, 9916250, 10000000, 0)),
    14: ((0, 0, 0, 0, 9877500, 9895000, 0, 9895000, 0, 0), (0, 9913750, 10000000, 9973750, 0)),
    19: ((9817500, 0, 0, 9835000, 0, 0, 9835000, 0, 0, 0), (10000000, 10000000, 0, 0, 10000000)),
    21: ((0, 9958750, 0, 9996250, 0, 0, 0, 0, 9996250, 0), (9878750, 0, 9927500, 0, 10000000)),
    22: ((0, 0, 0, 0, 9877500, 0, 9895000, 0, 9895000, 0), (0, 9913750, 10000000, 0, 9973750)),
    25: ((0, 0, 9807500, 9820000, 0, 0, 0, 0, 0, 9820000), (10000000, 0, 0, 9940000, 9965000)),
    26: ((0, 0, 0, 0, 0, 9775000, 9765000, 0, 0, 9755000), (0, 10000000, 0, 9940000, 9930000)),
    28: ((0, 0, 0, 0, 0, 0, 0, 9856250, 9868750, 9870000), (0, 0, 10000000, 9925000, 10000000)),
}
L = 10**14
R = 10**19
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
            gap = v[k] - v[i] + L * (u[k] - u[i]) + p[i][j] * b - p[k][i] * a - p[k][j] * b
            assert abs(gap) > 400 * L, gap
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
    fill.cache_clear()
    assert singles is not None
    labels = singles + cols
    masks = tuple(b for b, q in zip(BITS, Q) for _ in range(q)) + tree
    assert sorted(labels) == list(COLS)
    s = [keep.index(5 * c + i) for c, mask in zip(labels, masks) for i in ROWS if mask & BITS[i]]
    assert len(set(s)) == len(s) == 23
    return grouped(A, s, keep)


def right_block():
    reps = []
    assert len(COLUMNS) == 19 and all(0 < c < 32 and c.bit_count() == 3 for c in COLUMNS)
    assert Q == (3, 3, 3, 3, 3) and L % 5 == 0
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
                cols = tuple(
                    [c for c in COLS if COLUMNS[c] == m][types[:i].count(m)]
                    for i, m in enumerate(types)
                )
                reps.append(witness(A, keep, tree, cols))
                checked = True
        assert checked
    assert (trees, classes, len(table)) == (125, 9720, 570)
    assert counts == [97488, 6520, 104, 0, 0]
    assert totals == [10059314240, 654801856, 9805152, 0, 0]
    assert sum(totals) == 10723921248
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


def left_block():
    cols = (7,) * 2 + (11,) * 2 + (13,) * 4 + (14,) * 5
    cells = range(52)
    keep = [i for i in cells if cols[i // 4] & BITS[i % 4]]
    scale = 1300000
    full = tuple(
        tuple(
            int(i == j)
            - scale * ((i % 4 == j % 4) + (i // 4 == j // 4))
            + (scale // 13) * ((i % 4 >= 2) + (j % 4 >= 2) - 2)
            for j in cells
        )
        for i in cells
    )
    swaps(full, 4)
    A = tuple(tuple(full[i][j] for j in keep) for i in keep)
    assert len(A) == 39 and 17 * 52 < 1000 and scale % 13 == 0 and scale >= 1000**2
    assert all((d + 1) * (4000 - 52) > 1000 * (4 * d + 3) + 52 for d in (2, 3))
    y = (
        ((4, 4, 4, 0),) * 2
        + ((5, 3, 0, 4), (4, 4, 0, 4))
        + ((4, 0, 4, 4),) * 4
        + ((0, 2, 5, 5),)
        + ((0, 4, 4, 4),) * 4
    )
    assert tuple(sum(b for b, x in zip(BITS, col) if x) for col in y) == cols
    assert all(sum(col) == 12 and min(col) >= 0 for col in y)
    assert tuple(map(sum, zip(*y))) == (33, 33, 45, 45)
    reps = []
    total = 0
    for tree in trees(4):
        masks = BITS[:4] * 2 + (4, 8) + tree
        s = [i for i in cells if masks[i // 4] & BITS[i % 4]]
        assert len(s) == 16
        z, det = stationary(full, s)
        assert sum(z) == det and all((x > 0) == (i in s) for i, x in enumerate(z))
        pay = [sum(row[j] * z[j] for j in s) for row in full]
        level = pay[s[0]]
        assert level < 0 and all(v == level if z[i] else v < level for i, v in enumerate(pay))

        types = BITS[:4] + tree
        start = (2, 2, 3, 3, 1, 1, 1)

        def choices(left):
            col = cols[13 - sum(left)]
            for i, mask in enumerate(types):
                if left[i] and mask & col == mask:
                    yield mask, left[:i] + (left[i] - 1,) + left[i + 1 :]

        @cache
        def match(left):
            if not any(left):
                return 1
            return sum(match(rest) for _, rest in choices(left))

        ways = match(start)
        assert ways > 0
        total += ways
        left = start
        perm = []
        for col in cols:
            mask, left = next((b, rest) for b, rest in choices(left) if match(rest))
            perm.append(next(i for i, b in enumerate(masks) if b == mask and i not in perm))
        match.cache_clear()
        assert sorted(perm) == list(range(13))
        u = [z[4 * perm[i // 4] + i % 4] for i in keep]
        assert sum(u) == det
        reps.append(primitive(u, -level))
    return A, reps, total


def complete_block():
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
    x, xs, a = left_block()
    y, ys, b = right_block()
    z, zs, c = complete_block()
    A = (tuple(row + (0,) * 85 for row in x)
         + tuple((0,) * 39 + row + (0,) * 28 for row in y)
         + tuple((0,) * 96 + row for row in z))
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(v) is int and v <= 0 for row in A for v in row)
    assert all(A[i][i] < 0 for i in range(N))
    assert (len(xs), len(ys), len(zs)) == (16, 125, 16)
    assert a == 6672800 and b == 10059314240 and c == 80640

    # Check every pair of trees in blocks one and two, cycling through block three.
    def products(reps, offset):
        for vec, cost in reps:
            entries = [(i + offset, v) for i, v in enumerate(vec) if v]
            yield vec, cost, [sum(row[i] * v for i, v in entries) for row in A]

    mid = list(products(ys, 39))
    last = list(products(zs, 96))
    for i, (x, u, px) in enumerate(products(xs, 0)):
        for j, (y, v, py) in enumerate(mid):
            z, w, pz = last[(i + j) % 16]
            l, m, r = v * w, u * w, u * v
            vec = [l * t for t in x] + [m * t for t in y] + [r * t for t in z]
            assert min(vec) == 0 and sum(t > 0 for t in vec) == 49
            for t, h, k, d in zip(vec, px, py, pz):
                pay = l * h + m * k + r * d
                assert pay == -r * w if t else pay < -r * w
    return a * b * c


def endpoints():
    # A bit names a three-subset of five. The two halves of a mask
    # record first and last occurrences, oriented by its least vertex.
    triples = list(combinations(range(5), 3))
    for g in range(1, 6):
        edges = list(combinations(range(1, g), 2))
        for active in range(1, g + 1):
            price = [0]
            for T in triples:
                x = sum(i < active for i in T)
                y = sum(i < g for i in T)
                z = x * (12 + 9 * (3 - y))
                price += [v + z for v in price]
            for signs in range(1 << len(edges)):
                neg = [0] * g
                for idx, (u, v) in enumerate(edges):
                    if signs >> idx & 1:
                        neg[u] |= 1 << v
                        neg[v] |= 1 << u
                both = sum(
                    1 << j
                    for j, (u, v, w) in enumerate(triples)
                    if w < g and (neg[u] >> v ^ neg[u] >> w ^ neg[v] >> w) & 1
                )
                dp = {both * 1025}
                for i in range(g):
                    options = []
                    for j, T in enumerate(triples):
                        if i not in T:
                            continue
                        other = (set(range(5)) - set(T)) | {i}
                        k = triples.index(tuple(sorted(other)))
                        first = 1 << (j + 10 * (neg[i] >> min(T) & 1))
                        last = 1 << (k + 10 * (1 - (neg[i] >> min(other) & 1)))
                        options.append(first | last)
                    if i >= active:
                        for u in range(5):
                            if u != i:
                                star = sum(
                                    1 << (j + 10 * (neg[i] >> min(T) & 1))
                                    for j, T in enumerate(triples)
                                    if i in T and u in T
                                )
                                rev = (star & 1023) << 10 | star >> 10
                                options.extend((star, rev))
                    dp = {mask | bits for mask in dp for bits in options}
                low = min(price[m & 1023] + price[m >> 10] for m in dp)
                assert 4 * low + 42 * (g - active) * (g - 1) >= 168 * active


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
                    v = 2 * weight(p, s)
                    for i, y in cost.items():
                        v -= y * units(s, a, i)
                        if v <= 0:
                            break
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


def saving(h, n):
    # Each group of new entrants costs two pairs per entrant,
    # less the possible deficits at singleton sides of triples.
    if n < 5:
        return (h + 1) // 2
    return max(h, 2 * h - 3 * (n - 3))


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
        loss = saving(h, k) * cost.get(2, 0)
        extra = max(weight(p, 3), extra - excess - loss)
    return extra


@cache
def ordered(p, m, b):
    if m < 2 or p >= N - 2:
        return (0,)
    counts = range(min(m - int(b > 0), comb(m, 2)) + 1)
    pair = weight(p, 2)
    if 53 <= p <= 68:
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


# Numerators of the link transfers in units of 1/32.
TRANSFER = {57: 8, 58: 26, 59: 32, 60: 32, 61: 16, 62: 12}


@cache
def limited(p, c, slots):
    # At most slots isolates in any large member. Charge positive excess
    # over d/6 using only the two separating sides.
    m = N - p - 2
    assert 1 <= slots <= c <= m
    # For 55 or more isolates, c=m bounds the isolate pool while
    # m-55 independently bounds the complement in this universe.
    outside = m - (55 if c == m else c)
    best = []

    def capacity(a, b):
        if a == 0:
            return comb(outside, b)
        if (a, b) == (1, 0):
            return slots
        subsets = comb(slots, a) + (c - slots) * comb(slots - 1, a - 1)
        return subsets * comb(outside, b)

    for d in (2, 3, 4) if slots < 6 else (3, 4):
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
def intercept(p, n, slope):
    # Price the remaining weight per available vertex in the second link.
    return max(
        (4 * x - slope * i * weight(p, 2) + m - 1) // m
        for m in range(1, n + 1)
        for i, x in enumerate(ordered(p, m, 0))
    )


@cache
def link_max(p, m):
    return max(ordered(p, m, 0))


def adjusted(p, g, j, k, x, units=6, c=70, rate=0, leaves=False, skip=False):
    a = TRANSFER.get(p, 0) if g else 0
    # Unranked estimates may use the largest outgoing and smallest
    # incoming transfer. Ranked estimates use the actual edge count.
    if a and p in (59, 60):
        a = (rate % 100) or 64
    b = TRANSFER.get(p - 1, 0) if j else 0
    h = max(0, k + g - 2)
    n = N - p - 1 - g - j
    cap = n - h
    if p in (59, 60, 61, 62) and c < 39 and g and leaves <= 2 and cap >= 7:
        if cap >= 4:
            # A forbidden edge absent from the exchange list has both
            # endpoints among participants. With no leaves each exception
            # adds at most one nonisolate to the partner pool.
            touched = 2 * h
            if not leaves and units < 9:
                touched = min(touched, max(0, k + units + g - 2 - c))
            lost = max(0, N - p - c - leaves // 2 - 2 * (g + j) - touched)
            assert x == k * weight(p + 1, 2) + occurrences(p + 1, n, h)
            x = max(k * weight(p + 1, 2) + weight(p + 1, 3), x - lost * prices(p + 1, cap)[0][2])
    if p in (59, 60, 61, 62) and g == 2 and units == 1 and leaves <= 4:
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
            bound += higher(p, cap, k)
            x = min(x, k * weight(p + 1, 2) + bound)
    y = x - k * weight(p + 1, 2)
    path = g == 2 and units == 1 and leaves <= 4
    raw = units
    units = min(c, units)
    bonus = 2 * min(3, units) * y
    if a and 1 <= units <= 3 and y:
        max_triples = max(1, 2 * cap - 4) * weight(p + 1, 3)
        bonus = min(bonus, (units * (3 * y + max_triples) + 1) // 2)
    if a and c < 70 and c and units < 6 and y:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if p in (59, 60, 61) and a and c < 70 and 6 <= units <= 8 and y:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if path and 0 < c <= 19 and p in (59, 60, 61, 62):
        # Only vertices outside the partner path can accompany an isolate.
        bonus = min(bonus, 6 * c * link_max(p + 2, N - p - 4 - j - k))
    if a and 1 <= c <= 12 and y:
        bonus = min(bonus, 6 * c * link_max(p + 2, N - p - 2 - g - j))
    if a and units == 1 and 0 < c < 70 and y:
        slots = cap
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
    if p in (59, 60, 61, 62) and a and 1 <= units <= 8 and c < 70 and y:
        if cap >= 3:
            t3, t4, t5 = weight(p + 1, 3), weight(p + 1, 4), weight(p + 1, 5)
            S = 40 * t3 - 60 * t4
            price = 24 * min(5, units) * t5
            assert S >= 120 * t4 and 30 * t4 >= price
            both = comb(units, 2) + (c - units) * (units - 1)
            pairs = comb(cap, 2) + h * (cap - 1)
            meet = min(c * (cap - 1) + units * h, pairs)
            cost = (2 * cap - 4) * S + 80 * both * t3
            cost += 2 * (pairs * price + meet * (30 * t4 - price))
            cost += 20 * units * higher(p, cap, h)
            bonus = min(bonus, (cost + 19) // 20)
    if p == 60 and 1 <= c <= 7 and y and g and j == 0:
        n = N - p - 2 - g - j
        h = max(0, k + g - 2)
        K = n + 1 - h
        d = units
        capacity = c * (K - 1) + h * d - (c - d)
        if not leaves and g == 2 and raw <= c:
            capacity = min(capacity, c * (K - 1) + h * (d - 1))
        cap = min(max(1, 2 * K - 4) + 2 * (comb(d, 2) + (c - d) * (d - 1)), capacity)
        z = weight(p + 2, 2)
        for slope in (3, 4):
            bound = slope * cap * z + capacity * intercept(p + 2, n, slope)
            bonus = min(bonus, (6 * bound + 3) // 4)
    # Joint endpoint accounting replaces only the ordinary part.
    # The compensation above still uses the original ordered bound.
    if p == 60 and not j and c <= 14 and not skip:
        n = N - p - 1 - g
        h = max(0, k + g - 2)
        K = n - h
        if K >= 3:
            w3, w4 = weight(p + 1, 3), weight(p + 1, 4)
            D = comb(K, 2) + h * (K - 1)
            L = c if units >= 9 else units
            I = c * (K - 1) + h * L - (c - L)
            if not leaves and g == 2 and raw <= 8 and raw <= c:
                I = min(I, c * (K - 1) + h * (L - 1))
            H = higher(p, K, h)
            unit = 2 * w3 - 12 * w4 // 7
            assert unit >= 10 * w4 and 4 * w4 >= 14 * weight(p + 1, 5)
            lost = max(0, N - p - c - leaves // 2 - 2 * g - 2 * h) if leaves <= 4 else 0
            if g == 2 and raw <= 8 and leaves <= 4:
                lost = max(lost, N - p - c - leaves // 2 - 2 * g - max(0, k + raw - c))
            joint = K * unit + (w4 * (4 * (D - lost) + 3 * I) + 6) // 7 + H - 2 * unit
            x = k * weight(p + 1, 2) + max(w3, joint)
    if p == 61 and j:
        b = rate // 100 or 25
    if p in (60, 61) and j and rate // 100 > 32:
        b = min(64, rate // 100)
        # The contribution beyond pairs is bounded by using
        # 6*y >= 3*bonus_actual/u before substituting the bonus bound.
        u = min(3, units)
        if u == 0 or a * u <= 3 * (b - 32):
            extra = 0
        else:
            extra = ((a * u - 3 * (b - 32)) * bonus + u - 1) // u
        return (extra + 191) // 192
    return x + (a * bonus - 6 * b * x + 191) // 192


@cache
def adjmax(p, m, g, j):
    row = ordered(p + 1, m - 1 - g - j, g)
    return max(adjusted(p, g, j, k, x) for k, x in enumerate(row))


@cache
def score_grid(p, g, limit, outgoing, leaves, skip):
    return [[None] * (N - p + 1) for _ in range(10)]


@cache
def by_degree(p, g, j, limit, rate, leaves):
    # The forbidden-degree price is constant in this entire maximization.
    row = ordered(p + 1, N - p - 1 - g - j, g)
    # At these depths a zero leaf flag means only degree two is used.
    if g == 1 and p in (59, 60, 61, 62) and not leaves:
        return [0] * (N - p + 3)
    if j and p == 60 and limit <= 14 and rate % 10000 // 100 == 64:
        assert rate % 100 <= 32
        return [0] * (N - p + 3)
    if j and p in (60, 61) and rate % 10000 // 100 > 32:
        # No positive score if even the full bonus is canceled.
        if (rate % 100 if p == 60 else TRANSFER[p]) <= rate % 10000 // 100 - 32:
            return [0] * (N - p + 3)
    if j and limit >= 100 and rate % 10000 // 100 != 64:
        return by_degree(p, g, j, limit - 100, rate, leaves)
    if not j and p in (60, 61) and rate // 10000 == 0 and rate >= 100:
        return by_degree(p, g, j, limit, rate % 100, leaves)
    if j and rate >= 10000:
        return by_degree(p, g, j, limit, rate % 10000, leaves)

    skip = limit >= 100
    if skip:
        limit -= 100
    f, rate = divmod(rate, 10000)
    grid = score_grid(p, g, limit, rate % 100, leaves, skip) if not j and p in (60, 61) else None

    loss_unit = weight(p + 1, 2) * (rate // 100 - 32) // 64 if f else 0
    cutoff = N - p - 2 - f
    assert not f or weight(p + 1, 2) % 64 == 0

    def entry(k, units):
        loss = 0
        if k > cutoff and f:
            loss = (k - cutoff) * loss_unit
        if grid is None:
            return adjusted(p, g, j, k, row[k], units, limit, rate, leaves, skip) - loss
        if grid[units][k] is None:
            grid[units][k] = adjusted(p, g, j, k, row[k], units, limit, rate % 100, leaves, skip)
        return grid[units][k] - loss

    # A nonpositive coefficient even after full compensation.
    if p == 61 and j and not limit and rate // 100 >= 32:
        return [0] * (N - p + 3)
    if f:
        unpriced = by_degree(p, g, j, limit + 100 * skip, rate % 100, leaves)
        if cutoff >= len(row) - 1:
            return unpriced
    prefix = []
    value = 0
    loose = [entry(k, 9) for k in range(len(row))]
    for v in loose:
        if v > value:
            value = v
        prefix.append(value)
    prefix.extend([value] * (N - p + 3 - len(prefix)))
    if p in TRANSFER:
        ceiling = 9 if 6 <= limit < 70 else 6
        for r in reversed(range(len(prefix))):
            if f and r <= cutoff:
                prefix[: r + 1] = unpriced[: r + 1]
                break
            end = max(0, r + 4 - g - ceiling)
            value = prefix[end - 1] if end else 0
            for k in range(min(r + 1, len(row)) - 1, end - 1, -1):
                if loose[k] > value:
                    v = entry(k, r + 3 - g - k)
                    if v > value:
                        value = v if v < loose[k] else loose[k]
            prefix[r] = value
    return prefix


@cache
def ranked(p, m, width, i, t, limit, rate, leaves):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        rows = [by_degree(p, g, j, limit, rate, leaves) for j in range(width)]
        prefix = rows[0].copy()
        for j in range(1, width):
            add = w * j
            for r, val in enumerate(rows[j]):
                if val + add > prefix[r]:
                    prefix[r] = val + add
        for r in reversed(range(m + 2)):
            if prefix[r] < prefix[r + 1] - t:
                prefix[r] = prefix[r + 1] - t
        assert all(x <= y for x, y in zip(prefix, prefix[1:]))
        scores.append(prefix)
    return scores


@cache
def many_caps(m, e, a, h):
    c = m - e - a // 2
    pos = e + a // 2 - h
    needs = [max((l + 1) // 2, l - a // 2) for l in range(1, h + 1)]
    caps = [m - 2 - v for v in needs]
    caps += [max(0, c - 1 + bisect_left(needs, r)) for r in range(1, pos + 1)]
    return caps


@cache
def charge_at(p, m, e, width, a, i, rate, rough):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = 3 * z // 2 if a == 0 and p == 59 else z if a == 0 else (42 if p == 60 else 39) * z // 50
    limit = m - e - a // 2 if p in TRANSFER else 70
    flag = min(6, a) if p in (59, 60, 61, 62) else 0
    if p in (62,) and a:
        flag = 6
    # Share one upper estimate for all c >= 55 at transfer depths.
    if p in (57, 58):
        limit = 70
    if 55 <= limit < 70:
        limit = m - 2
        flag = 0 if not flag else 6
    if p == 60 and width >= 10 and limit <= 14:
        limit += 100
    if rough:
        limit = 70
        flag = 6 if a else 0
    width = width % 10
    one, two = ranked(p, m, width, i, t, limit, rate, flag)

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted((one[r] - two[r] for r in caps), reverse=True)
        return sum(two[r] for r in caps) + sum(gains[:leaves])

    # Saturations in the negative prefixes cannot be consecutive.
    if p in (59, 60, 61, 62) and 2 <= a <= e // 2:
        c = m - e - a // 2

        def many_leaves(h):
            pos = e + a // 2 - h
            caps = many_caps(m, e, a, h)

            def loss(idx):
                r = caps[idx]
                if not r:
                    return 0
                x = one[r] - one[r - 1]
                y = two[r] - two[r - 1]
                return x if x < y else y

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
    return charge + (5 if flag in (2, 4) else 3) * a * t, iso, w


def boost(e):
    return 64 if 1 <= e <= 21 else 52 if 22 <= e <= 24 else 43 if 25 <= e <= 30 else 32


def up(e):
    return 62 if 3 <= e <= 21 else 55 if 22 <= e <= 29 else 41 if 30 <= e <= 32 else 37 if 33 <= e <= 37 else 32 if e <= 52 else 25


# Run-length encoded choices. Each price gives a separate bound.
PLAN = """
1,9351 17,1 1,319 17,1 1,315 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,302 17,1 1,4 17,1 1,3 17,1 1,3
17,1 1,3 17,1 1,302 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,294 17,1 1,4 17,1 1,4
17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,2 17,1 1,284 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1
1,3 17,1 1,3 17,1 1,2 17,1 1,2 17,1 1,290 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3
17,1 1,2 17,1 1,2 17,1 1,291 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1
1,2 17,1 1,283 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2
17,1 1,283 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,283
17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,277 17,1 1,5 17,1
1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,277 17,1 1,5 17,1 1,5
17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,278 17,1 1,5 17,1 1,5 17,1 1,5 17,1
1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,278 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4
17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,271 17,1 1,6 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1
1,4 17,1 1,3 17,1 1,275 17,1 1,6 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3
17,1 1,277 17,1 1,6 17,1 1,6 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,271 17,1 1,6
17,1 1,6 17,1 1,6 17,1 1,5 17,1 1,5 17,1 1,5 33,1 1,4 17,1 1,4 17,1 1,271 17,1 1,6 17,1 1,6 17,1
1,6 17,1 1,5 17,1 1,5 17,1 1,5 33,1 1,4 17,1 1,4 17,1 1,271 17,1 1,6 17,1 1,6 17,1 1,6 17,1 1,5
17,1 1,5 17,1 1,5 33,1 1,4 17,1 1,271 17,1 1,6 17,1 1,6 17,1 1,6 17,1 1,5 17,1 1,5 17,1 1,5 33,1
1,4 17,1 1,263 17,1 1,7 17,1 1,6 17,1 1,6 17,1 1,6 17,1 1,5 33,1 1,5 33,1 1,5 33,1 1,4 17,1
1,263 17,1 1,7 17,1 1,6 17,1 1,6 17,1 1,6 17,1 1,5 33,1 1,5 33,1 1,5 33,1 17,1 1,266 17,1 1,7
17,1 1,6 17,1 1,6 17,1 1,6 33,1 1,5 33,1 1,5 33,1 17,1 1,4 33,1 17,1 1,259 17,1 1,7 17,1 1,7
17,1 1,7 17,1 1,6 17,1 1,6 33,1 1,6 33,1 17,1 1,4 33,1 17,1 1,260 17,1 1,7 17,1 1,7 17,1 1,7
17,1 1,6 33,1 1,6 33,1 17,1 1,5 33,1 17,1 1,4 33,1 17,1 1,260 17,1 1,7 17,1 1,7 17,1 1,7 17,1
1,6 33,1 1,6 33,1 17,1 1,5 33,1 17,1 1,4 33,1 17,1 1,251 17,1 1,8 17,1 1,7 17,1 1,7 17,1 1,7
33,1 1,6 49,1 17,1 1,5 33,1 17,1 1,5 33,1 17,1 1,252 17,1 1,8 17,1 1,7 17,1 1,7 17,1 1,7 33,1
17,1 1,5 49,1 17,1 1,5 33,1 17,1 1,5 33,1 17,1 1,256 17,1 1,8 17,1 1,8 17,1 1,7 33,1 1,7 33,1
17,1 1,6 49,1 17,1 1,5 33,1 17,1 1,5 33,1 17,1 1,248 17,1 1,8 17,1 1,8 17,1 1,8 17,1 1,7 33,1
17,1 1,6 33,1 17,1 1,6 49,1 17,1 1,5 33,1 17,1 1,248 17,1 1,8 17,1 1,8 17,1 1,8 33,1 17,1 1,6
65,1 17,1 1,6 49,1 17,1 1,6 49,1 17,1 1,5 49,1 17,1 1,248 17,1 1,8 17,1 1,8 17,1 1,8 33,1 17,1
1,6 49,1 17,1 1,6 49,1 17,1 1,6 49,1 17,1 1,5 49,1 17,1 1,242 17,1 1,9 17,1 1,9 17,1 1,8 33,1
17,1 1,7 65,1 17,1 1,7 49,1 17,1 1,6 49,1 17,1 1,6 49,1 17,1 1,243 17,1 1,9 17,1 1,9 17,1 1,8
33,1 17,1 1,7 49,1 17,1 1,7 49,1 17,1 1,6 49,1 17,1 1,6 49,1 17,1 1,233 17,1 1,9 17,1 1,9 17,1
1,9 33,1 17,1 1,7 81,1 17,1 1,7 65,1 17,1 1,7 65,1 17,1 1,6 49,1 17,1 1,6 49,1 17,2 1,235 17,1
1,10 17,1 1,9 17,2 1,8 33,1 17,1 1,8 65,1 17,1 1,7 65,1 17,1 1,7 49,1 17,1 1,7 49,1 17,1 1,225
17,1 1,10 17,1 1,10 17,1 1,9 33,1 17,1 1,8 65,1 17,1 1,8 65,1 17,1 1,7 65,1 17,1 1,7 65,1 17,2
1,6 49,1 17,2 1,224 17,1 1,10 17,1 1,10 17,2 1,8 33,1 17,1 1,8 49,1 17,1 1,8 65,1 17,1 1,7 49,1
17,1 1,7 49,1 17,2 1,6 49,1 17,2 1,215 17,1 1,11 17,1 1,10 17,1 1,10 33,1 17,1 1,9 97,1 17,1 1,8
65,1 17,1 1,8 65,1 17,1 1,8 65,1 17,2 1,6 65,1 33,1 17,1 1,216 17,1 1,11 17,1 1,10 17,2 1,9 33,1
17,1 1,9 65,1 17,1 1,8 65,1 17,1 1,8 65,1 17,2 1,7 65,1 17,2 1,6 65,1 33,1 17,1 1,216 17,1 1,11
17,2 1,9 33,1 17,1 1,9 97,1 17,1 1,9 81,1 17,1 1,8 65,1 17,2 1,7 65,1 33,1 17,1 1,7 65,1 33,1
17,1 1,6 65,1 33,1 17,1 1,207 17,1 1,11 17,1 1,11 17,2 1,10 33,1 17,1 1,9 65,1 17,1 1,9 65,1
17,1 1,9 65,1 17,2 1,7 65,1 33,1 17,1 1,7 65,1 33,1 17,1 1,208 17,1 1,11 17,2 1,10 33,1 17,1
1,10 113,1 17,1 1,9 81,1 17,2 1,8 81,1 33,1 17,1 1,8 65,1 33,1 17,1 1,7 65,1 33,1 17,1 1,7 65,1
33,1 17,1 1,197 17,1 1,12 17,1 1,12 17,2 1,10 33,1 17,1 1,10 81,1 17,1 1,10 81,1 17,2 1,8 65,1
33,1 17,1 1,8 65,1 33,1 17,1 1,8 65,1 33,1 17,1 1,7 65,1 33,1 17,1 1,197 17,1 1,12 17,2 1,11
33,1 17,1 1,10 97,1 17,1 1,10 81,1 17,2 1,9 81,1 33,1 17,1 1,8 81,1 33,1 17,1 1,8 65,1 49,1 17,1
1,8 65,1 49,1 17,1 1,7 65,1 49,1 17,1 1,197 17,1 1,12 17,2 1,11 33,1 17,1 1,10 65,1 17,1 1,10
81,1 17,2 1,9 81,1 33,1 17,1 1,8 65,1 33,1 17,1 1,8 65,1 49,1 17,1 1,8 65,1 49,1 17,1 1,185 17,1
1,13 17,2 1,11 33,1 17,1 1,11 129,1 17,1 1,11 97,1 17,2 1,9 81,1 33,1 17,1 1,9 81,1 49,1 17,1
1,9 81,1 49,1 17,1 1,8 81,1 49,1 17,1 1,8 81,1 49,1 17,2 1,185 17,1 1,13 17,2 1,11 33,1 17,1
1,11 81,1 17,2 1,10 81,1 33,1 17,1 1,9 81,1 33,1 17,1 1,9 81,1 49,1 17,1 1,9 81,1 49,1 17,1 1,8
65,1 49,1 17,2 1,7 65,1 49,1 17,2 1,172 17,1 1,13 17,2 1,12 33,1 17,1 1,12 129,1 17,2 1,10 97,1
33,1 17,1 1,10 97,1 49,1 17,1 1,10 81,1 65,1 17,1 1,9 81,1 65,1 17,1 1,9 81,1 65,1 17,2 1,8 81,1
65,1 33,1 17,1 1,172 17,1 1,13 17,2 1,12 33,1 17,1 1,12 81,1 17,2 1,10 81,1 33,1 17,1 1,10 81,1
49,1 17,1 1,10 81,1 49,1 17,1 1,9 81,1 65,1 17,1 1,9 81,1 65,1 33,1 17,1 1,8 81,1 65,1 33,1 17,1
1,158 17,1 1,14 17,2 1,13 33,1 17,1 1,12 145,1 17,2 1,11 113,1 49,1 17,1 1,11 97,1 65,1 17,1
1,10 97,1 65,1 17,1 1,10 97,1 65,1 17,2 1,9 81,1 65,1 33,1 17,1 1,8 81,1 65,1 33,1 17,1 1,8 81,1
65,1 33,1 17,1 1,159 17,1 1,14 17,2 1,13 33,1 17,1 1,12 97,1 17,2 1,11 97,1 49,1 17,1 1,11 97,1
65,1 17,1 1,10 81,1 65,1 17,1 1,10 81,1 65,1 33,1 17,1 1,9 81,1 65,1 33,1 17,1 1,8 81,1 65,1
33,1 17,1 1,8 81,1 65,1 33,1 17,1 1,144 17,1 1,15 17,2 1,13 33,1 17,1 1,13 145,1 17,2 1,12 113,1
65,1 17,1 1,11 97,1 81,1 17,1 1,11 97,1 81,1 17,1 1,11 97,1 81,1 33,1 17,1 1,9 97,1 81,1 33,1
17,1 1,9 81,1 65,1 49,1 17,1 1,9 81,1 65,1 49,1 17,1 1,144 17,1 1,15 17,2 1,13 33,1 17,1 1,13
97,1 17,2 1,12 97,1 49,1 17,1 1,11 97,1 65,1 17,1 1,11 97,1 65,1 17,2 1,10 81,1 65,1 33,1 17,1
1,9 81,1 65,1 33,1 17,1 1,9 81,1 65,1 49,1 17,1 1,9 81,1 65,1 49,1 17,1 1,128 17,1 1,15 17,2
1,14 33,1 17,1 1,14 161,1 17,2 1,12 113,2 17,1 1,12 113,1 97,1 17,1 1,12 97,1 81,1 33,1 17,1
1,10 97,1 81,1 33,1 17,1 1,10 97,1 81,1 49,1 17,1 1,10 97,1 81,1 49,1 17,1 1,9 81,2 49,1 17,1
1,9 81,2 49,1 17,2 1,128 17,1 1,15 17,2 1,14 33,1 17,2 1,13 97,1 33,1 17,1 1,12 97,1 81,1 17,1
1,12 97,1 81,1 17,1 1,12 97,1 81,1 33,1 17,1 1,10 97,1 81,1 33,1 17,1 1,10 97,1 81,1 49,1 17,1
1,10 81,2 49,1 17,1 1,9 81,2 49,1 17,2 1,113 17,1 1,14 17,2 1,14 33,1 17,1 1,14 161,1 33,1 17,1
1,13 129,1 145,1 17,1 1,13 113,1 97,1 17,1 1,12 113,1 97,1 33,1 17,1 1,11 97,2 49,1 17,1 1,11
97,1 81,1 65,1 17,1 1,10 97,1 81,1 65,1 17,1 1,10 97,1 81,1 65,1 17,2 1,9 97,1 81,1 65,1 33,1
17,1 1,113 17,1 1,14 17,2 1,14 33,1 17,2 1,14 97,1 33,1 17,1 1,13 97,2 17,1 1,13 97,1 81,1 17,2
1,12 97,1 81,1 33,1 17,1 1,11 97,1 81,1 49,1 17,1 1,11 97,1 81,1 49,1 17,1 1,11 97,1 81,1 65,1
17,2 1,9 97,1 81,1 65,1 17,2 1,9 81,2 65,1 33,1 17,1 1,100 17,1 1,13 17,2 1,13 17,3 1,13 161,1
33,1 17,1 1,14 113,1 145,1 17,1 1,14 113,2 17,2 1,12 113,1 97,1 49,1 17,1 1,12 97,2 65,1 17,1
1,12 97,2 65,1 17,1 1,11 97,2 65,1 17,2 1,10 97,1 81,1 65,1 33,1 17,1 1,10 97,1 81,1 65,1 33,1
17,1 1,9 97,1 81,1 65,1 33,1 17,1 1,100 17,1 1,13 17,2 1,13 17,3 1,13 97,1 33,1 17,1 1,14 97,2
17,1 1,14 97,2 17,2 1,12 97,2 49,1 17,1 1,12 97,2 49,1 17,1 1,12 97,1 81,1 65,1 17,1 1,11 97,1
81,1 65,1 17,2 1,10 97,1 81,1 65,1 33,1 17,1 1,10 97,1 81,1 65,1 33,1 17,1 1,87 17,1 1,12 17,2
1,12 17,3 1,12 129,1 33,1 17,1 1,13 113,1 161,1 17,1 1,14 113,2 17,2 1,13 113,2 49,1 17,1 1,13
113,1 97,1 65,1 17,1 1,12 97,2 65,1 17,1 1,12 97,2 65,1 17,2 1,11 97,2 65,1 33,1 17,1 1,10 97,2
65,1 33,1 17,1 1,10 97,1 81,1 65,1 49,1 17,1 1,88 17,1 1,12 17,2 1,12 17,3 1,12 81,1 33,1 17,1
1,13 97,2 17,1 1,14 97,2 33,1 17,1 1,13 97,2 49,1 17,1 1,13 97,2 65,1 17,1 1,12 97,2 65,1 17,1
1,12 97,2 65,1 33,1 17,1 1,11 97,1 81,1 65,1 33,1 17,1 1,10 97,1 81,1 65,1 33,1 17,1 1,10 97,1
81,1 65,1 49,1 17,1 1,88 17,2 1,11 17,3 1,11 113,1 33,1 17,1 1,12 113,1 161,1 17,1 1,13 113,1
129,1 33,1 17,1 1,13 113,2 65,1 17,1 1,13 113,2 65,1 17,1 1,13 113,1 97,1 81,1 17,2 1,12 97,2
81,1 33,1 17,1 1,11 97,2 81,1 33,1 17,1 1,11 97,2 81,1 49,1 17,1 1,11 97,2 81,1 49,1 17,2 1,9
97,1 81,2 49,1 17,2 1,87 17,2 1,11 17,3 1,11 81,1 33,1 17,1 1,12 97,2 17,1 1,13 97,2 33,1 17,1
1,13 97,2 49,1 17,1 1,13 97,2 65,1 17,1 1,13 97,2 65,1 17,2 1,12 97,2 81,1 33,1 17,1 1,11 97,2
81,1 33,1 17,1 1,11 97,2 81,1 49,1 17,1 1,11 97,1 81,2 49,1 17,2 1,75 17,2 1,10 17,3 1,10 97,1
33,1 17,1 1,11 113,1 177,1 17,1 1,12 113,1 129,1 33,1 17,1 1,12 113,2 65,1 17,1 1,13 113,2 81,1
17,1 1,14 113,2 81,1 17,2 1,12 113,1 97,1 81,1 33,1 17,1 1,12 97,2 81,1 49,1 17,1 1,12 97,2 81,1
49,1 17,1 1,11 97,2 81,1 49,1 17,2 1,10 97,2 81,1 49,1 33,1 17,1 1,76 17,2 1,10 17,3 1,10 65,1
33,1 17,1 1,11 97,1 113,1 17,1 1,12 97,1 113,1 33,1 17,1 1,12 97,2 65,1 17,1 1,13 97,2 81,1 17,1
1,14 97,2 81,1 17,2 1,12 97,2 81,1 33,1 17,1 1,12 97,2 81,1 49,1 17,1 1,12 97,2 81,1 49,1 17,2
1,10 97,2 81,1 49,1 17,2 1,10 97,2 81,1 49,1 33,1 17,1 1,65 17,2 1,9 17,3 1,9 65,1 33,1 17,1
1,10 97,1 177,1 17,1 1,11 113,1 129,1 33,1 17,1 1,11 113,2 81,1 17,1 1,12 113,2 81,1 17,1 1,13
113,2 81,1 33,1 17,1 1,13 113,2 81,1 33,1 17,1 1,13 113,1 97,1 81,1 49,1 17,1 1,12 113,1 97,1
81,1 49,1 17,2 1,11 97,2 81,1 65,1 33,1 17,1 1,11 97,2 81,1 65,1 33,1 17,1 1,10 97,2 81,1 65,1
33,1 17,1 1,65 17,2 1,9 17,3 1,9 49,1 33,1 17,1 1,10 81,1 113,1 17,1 1,11 97,1 113,1 33,1 17,1
1,11 97,1 113,1 65,1 17,1 1,12 97,1 113,1 81,1 17,1 1,13 97,2 81,1 33,1 17,1 1,13 97,2 81,1 33,1
17,1 1,13 97,2 81,1 49,1 17,1 1,12 97,2 81,1 49,1 17,2 1,11 97,2 81,1 65,1 33,1 17,1 1,11 97,2
81,1 65,1 33,1 17,1 1,55 17,2 1,8 17,3 1,8 33,2 17,1 1,9 97,1 193,1 17,1 1,10 113,1 145,1 49,1
17,1 1,10 113,1 129,1 81,1 17,1 1,11 113,2 97,1 17,2 1,11 113,2 97,1 33,1 17,1 1,12 113,2 97,1
49,1 17,1 1,13 113,2 97,1 49,1 17,1 1,13 113,2 97,1 65,1 17,2 1,12 113,1 97,2 65,1 33,1 17,1
1,12 97,3 65,1 33,1 17,1 1,11 97,2 81,1 65,1 49,1 17,1 1,56 17,2 1,8 17,3 1,8 33,2 17,1 1,9 81,1
113,1 17,1 1,10 97,1 113,1 49,1 17,1 1,10 97,1 113,1 81,1 17,1 1,11 97,1 113,1 81,1 17,2 1,11
113,2 81,1 33,1 17,1 1,12 113,2 97,1 49,1 17,1 1,13 113,1 97,2 49,1 17,2 1,12 97,2 81,1 65,1
17,2 1,12 97,2 81,1 65,1 33,1 17,1 1,12 97,2 81,1 65,1 33,1 17,1 1,11 97,2 81,1 65,1 49,1 17,2
1,46 17,2 1,7 17,3 1,7 33,2 17,1 1,8 97,1 193,1 17,1 1,9 113,1 145,1 65,1 17,1 1,9 113,1 129,1
97,1 17,1 1,10 113,1 129,1 97,1 17,2 1,10 113,2 97,1 33,1 17,1 1,11 113,2 97,1 49,1 17,1 1,12
113,2 97,1 65,1 17,2 1,12 113,2 97,1 65,1 33,1 17,1 1,13 113,2 97,1 65,1 33,1 17,1 1,12 113,1
97,2 65,1 49,1 17,1 1,12 113,1 97,2 81,1 49,1 17,2 1,11 97,3 65,1 49,1 17,2 1,46 17,2 1,7 17,3
1,7 33,2 17,1 1,8 81,1 113,1 17,2 1,8 97,1 113,1 49,1 17,1 1,9 97,1 113,1 81,1 17,1 1,10 113,2
97,1 17,2 1,10 113,2 97,1 33,1 17,1 1,11 113,2 97,1 49,1 17,1 1,12 113,2 97,1 65,1 17,2 1,12
113,2 97,1 65,1 33,1 17,1 1,13 113,1 97,2 65,1 33,1 17,1 1,12 97,3 65,1 49,1 17,1 1,12 97,3 65,1
49,1 17,2 1,39 17,2 1,6 17,3 1,6 17,1 33,1 17,1 1,7 97,1 209,1 17,1 1,8 97,1 145,1 97,1 17,1 1,8
113,1 129,1 113,1 17,1 1,9 113,1 129,1 113,1 17,2 1,9 113,1 129,1 113,1 49,1 17,1 1,10 113,3
65,1 17,1 1,11 113,2 97,1 65,1 17,2 1,11 113,2 97,1 81,1 33,1 17,1 1,12 113,2 97,1 81,1 49,1
17,1 1,13 113,2 97,1 81,1 49,1 17,2 1,12 113,2 97,1 81,1 49,1 17,2 1,11 113,1 97,2 81,1 49,1
33,1 17,1 1,39 17,2 1,6 17,3 1,6 33,2 17,1 1,7 81,1 129,1 17,2 1,7 97,1 129,1 65,1 17,1 1,8 97,1
113,1 97,1 17,1 1,9 113,2 97,1 33,1 17,1 1,9 113,2 97,1 49,1 17,1 1,10 113,2 97,1 65,1 17,1 1,11
113,2 97,1 65,1 17,2 1,11 113,2 97,1 65,1 33,1 17,1 1,12 113,2 97,1 81,1 49,1 17,1 1,13 113,2
97,1 81,1 49,1 17,2 1,12 113,1 97,2 81,1 49,1 17,2 1,12 97,3 81,1 49,1 33,1 17,1 1,32 17,2 1,5
17,3 1,5 17,1 33,1 17,1 1,6 81,1 209,1 17,2 1,6 113,1 161,1 113,1 17,1 1,7 113,1 145,1 113,1
17,1 1,8 113,1 129,1 113,1 33,1 17,1 1,8 113,1 129,1 113,1 49,1 17,1 1,9 113,1 129,1 113,1 65,1
17,1 1,10 113,1 129,1 113,1 81,1 33,1 17,1 1,10 113,3 81,1 33,1 17,1 1,11 113,3 81,1 49,1 17,1
1,12 113,2 97,1 81,1 49,1 17,2 1,12 113,2 97,1 81,1 65,1 33,1 17,1 1,12 113,2 97,1 81,1 65,1
33,1 17,1 1,12 113,2 97,1 81,1 65,1 33,1 17,1 1,33 17,2 1,5 17,3 1,5 17,1 33,1 17,1 1,6 65,1
129,1 17,2 1,6 97,1 129,1 81,1 17,1 1,7 97,1 129,1 97,1 17,1 1,8 113,1 129,1 97,1 33,1 17,1 1,8
113,2 97,1 49,1 17,1 1,9 113,2 97,1 65,1 17,2 1,9 113,2 97,1 65,1 33,1 17,1 1,10 113,2 97,1 81,1
33,1 17,1 1,11 113,2 97,1 81,1 49,1 17,2 1,11 113,2 97,1 81,1 49,1 17,2 1,12 113,2 97,1 81,1
65,1 33,1 17,1 1,12 113,2 97,1 81,1 65,1 33,1 17,1 1,12 113,1 97,2 81,1 65,1 33,1 17,2 1,27 17,1
1,4 17,3 1,4 17,1 33,1 17,1 1,5 81,1 225,1 17,2 1,5 97,1 161,1 129,1 17,1 1,6 113,1 145,1 129,1
17,1 1,7 113,1 145,1 129,1 33,1 17,1 1,7 113,1 129,1 113,1 65,1 17,1 1,8 113,1 129,1 113,1 81,1
17,2 1,8 113,1 129,1 113,1 81,1 33,1 17,1 1,9 113,1 129,1 113,1 81,1 49,1 17,1 1,10 113,3 81,1
49,1 17,2 1,10 113,3 81,1 65,1 33,1 17,1 1,11 113,3 81,1 65,1 33,1 17,1 1,12 113,2 97,1 81,1
65,1 49,1 17,1 1,13 113,2 97,1 81,1 65,1 49,1 17,2 1,11 113,2 97,1 81,1 65,1 49,1 17,2 1,27 17,1
1,4 17,3 1,4 17,1 33,1 17,1 1,5 65,1 129,1 17,2 1,5 97,1 129,1 81,1 17,1 1,6 97,1 129,1 97,1
17,2 1,6 113,1 129,1 113,1 33,1 17,1 1,7 113,1 129,1 113,1 65,1 17,1 1,8 113,1 129,1 113,1 65,1
17,2 1,8 113,3 81,1 33,1 17,1 1,9 113,3 81,1 49,1 17,1 1,10 113,3 81,1 49,1 17,2 1,10 113,3 81,1
65,1 33,1 17,1 1,11 113,2 97,1 81,1 65,1 33,1 17,1 1,12 113,2 97,1 81,1 65,1 49,1 17,1 1,13
113,2 97,1 81,1 65,1 49,1 17,2 1,23 17,1 1,3 17,3 1,3 17,1 33,1 17,1 1,4 65,1 225,1 17,2 1,4
97,1 161,1 145,1 17,1 1,5 113,1 145,1 129,1 17,2 1,5 113,1 145,1 129,1 33,1 17,1 1,6 113,1 129,2
65,1 17,1 1,7 113,1 129,2 81,1 17,2 1,7 113,1 129,1 113,1 97,1 33,1 17,1 1,8 129,2 113,1 97,1
49,1 17,1 1,9 113,1 129,1 113,1 97,1 65,1 17,2 1,9 113,1 129,1 113,1 97,1 65,1 33,1 17,1 1,10
113,3 97,1 65,1 49,1 17,1 1,11 113,3 97,1 81,1 49,1 17,2 1,11 113,3 97,1 81,1 49,1 17,2 1,12
113,3 97,1 81,1 49,1 33,1 17,1 1,23 17,1 1,3 17,3 1,3 17,1 33,1 17,1 1,4 65,1 129,1 17,2 1,4
97,1 129,1 97,1 17,1 1,5 97,1 129,1 113,1 17,2 1,5 113,1 129,1 113,1 33,1 17,1 1,6 113,1 129,1
113,1 65,1 17,1 1,7 113,1 129,1 113,1 81,1 17,2 1,7 113,1 129,1 113,1 81,1 33,1 17,1 1,8 113,1
129,1 113,1 81,1 49,1 17,1 1,9 113,3 97,1 65,1 17,2 1,9 113,3 97,1 65,1 33,1 17,1 1,10 113,3
97,1 65,1 49,1 17,1 1,11 113,3 97,1 65,1 49,1 17,2 1,11 113,2 97,2 81,1 49,1 33,1 17,1 1,12
113,2 97,2 81,1 49,1 33,1 17,1 1,19 17,1 1,2 17,3 1,2 17,1 33,1 17,1 1,3 65,1 241,1 17,2 1,3
97,1 161,1 177,1 17,1 1,4 113,1 161,1 145,1 17,2 1,4 113,1 145,1 129,1 49,1 17,1 1,5 129,1 145,1
129,1 81,1 17,1 1,6 129,3 97,1 33,1 17,1 1,6 129,3 97,1 49,1 17,1 1,7 129,3 97,1 65,1 17,2 1,7
129,2 113,1 97,1 65,1 33,1 17,1 1,8 129,2 113,1 97,1 81,1 33,1 17,1 1,9 113,1 129,1 113,1 97,1
81,1 49,1 17,2 1,9 113,3 97,1 81,1 49,1 17,2 1,10 113,3 97,1 81,1 65,1 33,1 17,1 1,11 113,3 97,1
81,1 65,1 33,1 17,1 1,12 113,3 97,1 81,1 65,1 33,1 17,2 1,18 17,1 1,2 17,3 1,2 17,1 33,1 17,1
1,3 65,1 145,1 17,2 1,3 81,1 129,1 113,1 17,1 1,4 97,1 129,1 113,1 17,2 1,4 113,1 129,1 113,1
49,1 17,1 1,5 113,1 129,1 113,1 65,1 17,1 1,6 113,1 129,1 113,1 81,1 33,1 17,1 1,6 113,1 129,1
113,1 97,1 49,1 17,1 1,7 113,1 129,1 113,1 97,1 65,1 17,2 1,7 113,1 129,1 113,1 97,1 65,1 33,1
17,1 1,8 113,1 129,1 113,1 97,1 65,1 33,1 17,1 1,9 113,3 97,1 81,1 49,1 17,2 1,9 113,3 97,1 81,1
49,1 17,2 1,10 113,3 97,1 81,1 65,1 33,1 17,1 1,11 113,3 97,1 81,1 65,1 33,1 17,1 1,16 17,1 1,1
17,3 1,1 17,1 33,1 17,1 1,2 49,1 241,1 17,2 1,2 97,1 177,1 193,1 17,1 1,3 113,1 161,1 145,1 17,2
1,3 113,1 145,2 65,1 17,1 1,4 129,1 145,2 81,1 17,2 1,4 129,1 145,1 129,1 97,1 33,1 17,1 1,5
129,1 145,1 129,1 97,1 49,1 17,1 1,6 129,3 97,1 65,1 17,2 1,6 129,3 113,1 81,1 33,1 17,1 1,7
129,3 97,1 81,1 49,1 17,1 1,8 129,3 97,1 81,1 49,1 17,2 1,8 129,2 113,1 97,1 81,1 65,1 33,1 17,1
1,9 129,2 113,1 97,1 81,1 65,1 33,1 17,1 1,10 113,3 97,1 81,1 65,1 49,1 17,2 1,10 113,3 97,1
81,1 65,1 49,1 17,2 1,15 17,1 1,1 17,3 1,1 17,1 33,1 17,1 1,2 49,1 145,1 17,2 1,2 81,1 145,1
113,1 17,1 1,3 97,1 145,1 129,1 17,2 1,3 113,1 129,2 65,1 17,1 1,4 113,1 129,2 81,1 17,2 1,4
113,1 129,2 97,1 33,1 17,1 1,5 113,1 129,2 97,1 49,1 17,1 1,6 113,1 129,2 97,1 65,1 17,2 1,6
113,1 129,1 113,1 97,1 81,1 33,1 17,1 1,7 113,1 129,1 113,1 97,1 81,1 49,1 17,1 1,8 113,1 129,1
113,1 97,1 81,1 49,1 17,2 1,8 113,1 129,1 113,1 97,1 81,1 65,1 33,1 17,1 1,9 113,3 97,1 81,1
65,1 33,1 17,1 1,10 113,3 97,1 81,1 65,1 49,1 17,2 1,10 113,3 97,1 81,1 65,1 49,1 17,2 1,13 17,5
33,1 17,1 1,1 49,1 241,1 17,2 1,1 97,1 177,1 209,1 17,1 1,2 113,1 161,2 17,2 1,2 113,1 161,1
145,1 81,1 17,1 1,3 129,1 145,2 97,1 17,2 1,3 129,1 145,2 97,1 33,1 17,1 1,4 129,1 145,1 129,1
113,1 65,1 17,1 1,5 129,1 145,1 129,1 113,1 81,1 33,1 17,1 1,5 129,3 113,1 81,1 33,1 17,1 1,6
129,3 113,1 81,1 49,1 17,2 1,6 129,3 113,1 81,1 65,1 33,1 17,1 1,7 129,3 113,1 97,1 65,1 33,1
17,1 1,8 129,3 113,1 97,1 65,1 49,1 17,1 1,9 129,2 113,2 97,1 65,1 49,1 17,2 1,9 129,2 113,2
97,1 81,1 49,1 33,1 17,1 1,10 113,3 97,2 81,1 49,1 33,1 17,1 1,13 17,5 33,1 17,1 1,1 49,1 145,1
33,1 17,1 1,1 81,1 145,1 129,1 17,1 1,2 97,1 145,1 129,1 17,2 1,2 113,1 145,1 129,1 65,1 17,1
1,3 113,1 145,1 129,1 81,1 17,2 1,3 113,1 129,2 97,1 49,1 17,1 1,4 129,3 97,1 65,1 17,2 1,4
129,3 97,1 65,1 33,1 17,1 1,5 129,3 113,1 81,1 33,1 17,1 1,6 129,3 113,1 81,1 49,1 17,2 1,6
129,3 113,1 81,1 65,1 33,1 17,1 1,7 129,2 113,2 81,1 65,1 33,1 17,1 1,8 129,2 113,1 97,1 81,1
65,1 49,1 17,2 1,8 113,1 129,1 113,1 97,2 65,1 49,1 17,2 1,9 113,3 97,2 65,1 49,1 33,1 17,1 1,10
113,3 97,2 81,1 49,1 33,1 17,1 1,12 17,3 33,1 17,1 33,1 241,1 17,2 81,1 177,1 209,1 17,1 1,1
113,1 161,2 17,2 1,1 113,1 161,2 81,1 17,1 1,2 129,1 145,2 97,1 17,2 1,2 129,1 145,2 113,1 49,1
17,1 1,3 129,1 145,2 113,1 65,1 17,2 1,3 129,1 145,2 113,1 81,1 33,1 17,1 1,4 129,1 145,1 129,1
113,1 81,1 49,1 17,1 1,5 129,1 145,1 129,1 113,1 97,1 65,1 17,2 1,5 129,3 113,1 97,1 65,1 33,1
17,1 1,6 129,3 113,1 97,1 65,1 33,1 17,1 1,7 129,3 113,1 97,1 81,1 49,1 17,2 1,7 129,3 113,1
97,1 81,1 49,1 33,1 17,1 1,8 129,3 113,1 97,1 81,1 65,1 33,1 17,1 1,9 129,2 113,2 97,1 81,1 65,1
33,1 17,2 1,9 129,2 113,2 97,1 81,1 65,1 49,1 17,2 1,11 17,3 33,1 17,1 33,1 145,1 33,1 17,1 81,1
145,1 129,1 17,1 1,1 97,1 145,2 33,1 17,1 1,1 113,1 145,1 129,1 81,1 17,1 1,2 113,1 145,1 129,1
97,1 17,2 1,2 129,1 145,1 129,1 97,1 49,1 17,1 1,3 129,1 145,1 129,1 113,1 65,1 17,2 1,3 129,3
113,1 81,1 33,1 17,1 1,4 129,3 113,1 81,1 49,1 17,1 1,5 129,3 113,1 97,1 65,1 17,2 1,5 129,3
113,1 97,1 65,1 33,1 17,1 1,6 129,3 113,1 97,1 65,1 49,1 17,1 1,7 129,3 113,1 97,1 81,1 49,1
17,2 1,7 129,2 113,2 97,1 81,1 49,1 33,1 17,1 1,8 129,2 113,2 97,1 81,1 65,1 33,1 17,1 1,9 113,1
129,1 113,2 97,1 81,1 65,1 33,1 17,2 1,9 17,2 33,2 241,1 33,1 81,1 177,1 225,1 17,1 113,1 161,1
177,1 33,1 17,1 113,1 161,2 97,1 17,1 1,1 129,1 161,1 145,1 113,1 17,2 1,1 129,1 145,2 113,1
65,1 17,1 1,2 129,1 145,2 113,1 81,1 17,2 1,2 129,1 145,2 113,1 81,1 33,1 17,1 1,3 129,1 145,2
113,1 97,1 49,1 17,1 1,4 129,1 145,1 129,1 113,1 97,1 65,1 17,2 1,4 129,1 145,1 129,1 113,1 97,1
81,1 33,1 17,1 1,5 129,3 113,1 97,1 81,1 49,1 17,2 1,5 129,3 113,1 97,1 81,1 49,1 17,2 1,6 129,3
113,1 97,1 81,1 65,1 33,1 17,1 1,7 129,3 113,1 97,1 81,1 65,1 33,1 17,1 1,8 129,3 113,1 97,1
81,1 65,1 49,1 17,2 1,8 129,2 113,2 97,1 81,1 65,1 49,1 17,2 1,9 17,2 33,2 145,1 33,1 81,1 145,2
17,1 97,1 145,2 33,1 17,1 113,1 145,2 81,1 17,1 1,1 113,1 145,2 97,1 33,1 17,1 1,1 129,1 145,2
113,1 49,1 17,1 1,2 129,1 145,2 113,1 81,1 17,2 1,2 129,1 145,1 129,1 113,1 81,1 33,1 17,1 1,3
129,1 145,1 129,1 113,1 97,1 49,1 17,2 1,3 129,3 113,1 97,1 65,1 33,1 17,1 1,4 129,3 113,1 97,1
65,1 33,1 17,1 1,5 129,3 113,1 97,1 81,1 49,1 17,2 1,5 129,3 113,1 97,1 81,1 49,1 17,2 1,6 129,3
113,1 97,1 81,1 65,1 33,1 17,1 1,7 129,3 113,1 97,1 81,1 65,1 33,1 17,2 1,7 129,2 113,2 97,1
81,1 65,1 49,1 17,2 1,8 129,2 113,2 97,1 81,1 65,1 49,1 33,1 17,1 1,414 97,303 113,1 97,11 113,1
97,10 129,1 97,9 129,1 97,9 129,1 97,362 113,1 97,11 129,1 97,11 129,1 97,10 129,1 97,10 129,1
97,9 129,1 97,8 129,1 97,8 113,1 97,338 113,1 97,12 113,1 97,12 129,1 97,11 129,1 97,11 129,1
97,10 129,1 97,9 129,1 97,9 129,1 97,8 129,1 97,7 113,1 97,321 113,1 97,13 113,1 97,13 129,1
97,12 129,1 97,12 129,1 97,11 145,1 97,10 145,1 97,10 145,1 97,9 129,1 97,8 129,1 97,8 113,1
97,7 113,1 97,301 113,1 97,14 113,1 97,14 129,1 97,13 129,1 97,13 129,1 97,12 129,1 97,11 145,1
97,11 145,1 97,10 145,1 97,9 129,1 97,9 129,1 97,8 129,1 97,8 113,1 97,304 113,1 97,15 113,1
97,14 129,1 97,14 129,1 97,13 145,1 97,12 145,1 97,12 145,1 97,11 145,1 97,10 145,1 97,10 129,1
97,9 129,1 97,9 129,1 97,8 129,1 97,7 113,1 97,284 113,1 97,16 113,1 97,15 129,1 97,15 129,1
97,14 145,1 97,13 145,1 113,1 97,12 145,1 113,1 97,11 145,1 113,1 97,10 145,1 113,1 97,10 145,1
97,10 145,1 97,10 129,1 97,9 129,1 97,8 129,1 97,8 113,1 97,7 113,1 97,257 113,1 97,17 113,1
97,16 129,1 97,16 129,1 97,15 145,1 113,1 97,13 145,1 113,1 97,13 145,1 113,1 97,12 145,1 113,1
97,11 145,1 113,1 97,11 145,1 113,1 97,10 145,1 113,1 97,10 145,1 113,1 97,9 145,1 97,9 129,1
97,9 129,1 97,8 129,1 97,7 113,1 97,7 113,1 97,234 113,1 97,18 113,1 97,17 129,1 97,17 129,1
113,1 97,15 129,1 113,1 97,14 145,1 113,1 97,14 145,1 113,1 97,13 145,1 113,1 97,12 145,1 113,1
97,12 145,1 113,1 97,11 145,1 113,1 97,11 145,1 113,1 97,10 145,1 113,1 97,9 145,1 113,1 97,9
129,1 113,1 97,8 129,1 97,8 129,1 97,8 113,1 97,7 113,1 97,7 113,1 97,228 113,1 97,18 113,1
97,18 129,1 113,1 97,16 129,1 113,1 97,15 145,1 113,1 97,15 145,1 113,1 97,14 145,1 113,1 97,13
145,1 113,1 97,13 145,1 129,1 97,12 145,1 129,1 97,12 145,1 113,1 97,11 145,1 113,1 97,10 145,1
113,1 97,10 145,1 113,1 97,9 129,1 113,1 97,8 129,1 113,1 97,8 129,1 97,8 129,1 97,8 113,1 97,7
113,1 97,203 113,1 97,19 113,1 97,19 129,1 113,1 97,17 129,1 113,1 97,16 145,1 113,1 97,16 145,1
113,1 97,15 145,1 113,1 97,14 145,1 129,1 97,14 161,1 129,1 97,13 145,1 129,1 97,13 145,1 129,1
97,12 145,1 129,1 97,11 145,1 129,1 97,11 145,1 113,1 97,10 145,1 113,1 97,9 145,1 113,1 97,9
129,1 113,1 97,8 129,1 97,9 129,1 97,8 113,1 97,7 113,1 97,7 113,1 97,196 113,1 97,19 113,1
97,19 129,1 113,1 97,17 129,1 113,1 97,17 145,1 113,1 97,16 145,1 129,1 97,15 145,1 129,1 97,15
145,1 129,1 97,14 161,1 129,1 113,1 97,13 145,1 129,1 113,1 97,12 145,1 129,1 97,12 145,1 129,1
97,12 145,1 129,1 97,11 145,1 129,1 97,10 145,1 113,1 97,10 145,1 113,1 97,9 129,1 113,1 97,9
129,1 113,1 97,8 129,1 97,8 129,1 97,8 113,1 97,7 113,1 97,177 113,1 97,18 113,1 97,19 129,1
113,1 97,18 129,1 113,1 97,18 145,1 113,1 97,17 145,1 129,1 97,16 145,1 129,1 113,1 97,15 161,1
129,1 113,1 97,14 161,1 129,1 113,1 97,14 161,1 129,1 113,1 97,13 145,1 129,1 113,1 97,12 145,1
129,1 113,1 97,12 145,1 129,1 113,1 97,11 145,1 129,1 113,1 97,10 145,1 129,1 97,11 145,1 129,1
97,10 145,1 113,1 97,10 145,1 113,1 97,9 129,1 113,1 97,8 129,1 113,1 97,8 129,1 97,8 113,1
97,160 113,1 97,17 113,1 97,18 129,1 113,1 97,18 129,1 113,1 97,19 145,1 113,1 97,18 145,1 129,1
97,18 145,1 129,1 113,1 97,16 161,1 129,1 113,1 97,15 161,1 129,1 113,1 97,15 161,1 129,1 113,1
97,14 161,1 129,1 113,1 97,13 161,1 129,1 113,1 97,13 145,1 129,1 113,1 97,12 145,1 129,1 113,1
97,11 145,1 129,1 113,1 97,11 145,1 129,1 113,1 97,10 145,1 129,1 113,1 97,10 145,1 129,1 97,10
145,1 113,1 97,9 129,1 113,1 97,9 129,1 113,1 97,8 129,1 113,1 97,7 129,1 97,161 113,1 97,17
113,2 97,17 129,1 113,1 97,18 129,1 113,1 97,19 145,1 113,2 97,18 145,1 129,1 113,1 97,17 161,1
129,1 113,1 97,16 161,1 129,1 113,1 97,16 161,1 129,1 113,1 97,15 161,1 129,1 113,1 97,14 161,1
129,1 113,1 97,14 161,1 129,1 113,1 97,13 161,1 129,1 113,1 97,12 145,1 129,1 113,1 97,12 145,1
129,1 113,1 97,11 145,1 129,1 113,1 97,11 145,1 129,1 113,1 97,10 145,1 129,1 113,1 97,9 145,1
129,1 97,10 145,1 113,1 97,9 129,1 113,1 97,8 129,1 113,1 97,8 129,1 113,1 97,143 113,1 97,16
113,2 97,16 129,1 113,1 97,17 129,1 113,1 97,18 145,1 113,2 97,18 145,1 129,1 113,1 97,18 161,1
129,1 113,1 97,17 161,1 129,1 113,1 97,17 161,1 129,1 113,1 97,16 161,1 129,1 113,1 97,15 161,1
129,1 113,1 97,15 161,1 129,1 113,1 97,14 161,1 129,1 113,1 97,14 161,1 129,1 113,1 97,13 161,1
129,1 113,1 97,12 145,1 129,1 113,1 97,12 145,1 129,1 113,1 97,11 145,1 129,1 113,1 97,10 145,1
129,1 113,1 97,10 145,1 129,1 113,1 97,9 145,1 129,1 97,10 129,1 113,1 97,9 129,1 113,1 97,128
113,1 97,15 113,1 97,16 113,2 97,16 129,1 113,1 97,17 145,1 113,2 97,17 145,1 129,1 113,1 97,18
145,1 129,1 113,1 97,18 161,1 129,1 113,1 97,18 161,1 129,1 113,1 97,17 161,1 129,1 113,1 97,17
161,1 129,2 97,16 161,1 145,1 129,1 97,15 161,1 145,1 129,1 97,15 161,1 145,1 129,1 97,14 161,1
145,1 129,1 97,13 161,1 145,1 129,1 97,13 161,1 129,1 113,1 97,12 145,1 129,1 113,1 97,11 145,1
129,1 113,1 97,11 145,1 129,1 113,1 97,10 145,1 129,1 113,1 97,10 145,1 129,1 113,1 97,9 145,1
129,1 97,9 129,1 113,1 97,129 113,1 97,15 113,2 97,15 129,1 113,1 97,16 129,1 113,2 97,16 145,1
129,1 113,1 97,17 145,1 129,1 113,1 97,18 161,1 129,1 113,1 97,19 161,1 129,1 113,1 97,18 161,1
129,1 113,1 97,18 161,1 129,2 97,17 161,1 145,1 129,1 97,16 161,1 145,1 129,1 97,16 161,1 145,1
129,1 97,15 161,1 145,1 129,1 97,14 161,1 145,1 129,1 97,14 161,1 145,1 129,1 97,13 161,1 145,1
129,1 97,12 145,2 129,1 97,12 145,1 129,1 113,1 97,11 145,1 129,1 113,1 97,11 145,1 129,1 113,1
97,10 145,1 129,1 113,1 97,9 145,1 129,1 113,1 97,9 129,1 113,1 97,114 113,1 97,14 113,2 97,14
129,1 113,1 97,15 129,1 113,1 97,16 145,1 113,2 97,16 145,1 129,1 113,1 97,17 145,1 129,1 113,1
97,18 161,1 129,1 113,1 97,19 161,1 129,2 97,19 161,1 145,1 129,1 97,18 161,1 145,1 129,1 113,1
97,16 161,1 145,1 129,1 113,1 97,16 161,1 145,1 129,1 113,1 97,15 161,1 145,1 129,1 113,1 97,14
161,1 145,1 129,1 113,1 97,14 161,1 145,1 129,1 113,1 97,13 161,1 145,1 129,1 113,1 97,13 161,1
145,1 129,1 113,1 97,12 161,1 145,1 129,1 97,12 145,2 129,1 97,12 145,1 129,2 97,11 145,1 129,1
113,1 97,10 145,1 129,1 113,1 97,10 145,1 129,1 113,1 97,9 145,1 129,1 113,1 97,114 113,1 97,14
113,2 97,14 129,1 113,1 97,15 129,1 113,2 97,15 145,1 129,1 113,1 97,16 145,1 129,1 113,1 97,17
161,1 129,1 113,1 97,18 161,1 129,2 97,19 161,1 129,2 97,19 161,1 145,1 129,1 113,1 97,18 161,1
145,1 129,1 113,1 97,17 161,1 145,1 129,1 113,1 97,16 161,1 145,1 129,1 113,1 97,16 161,1 145,1
129,1 113,1 97,15 161,1 145,1 129,1 113,1 97,14 161,1 145,1 129,1 113,1 97,14 161,1 145,1 129,1
113,1 97,13 161,1 145,1 129,1 113,1 97,12 161,1 145,1 129,1 113,1 97,12 161,1 145,1 129,1 113,1
97,11 145,2 129,1 97,11 145,1 129,1 113,1 97,11 145,1 129,1 113,1 97,10 145,1 129,1 113,1 97,101
113,1 97,13 113,2 97,13 129,1 113,1 97,14 129,1 113,2 97,14 145,1 129,1 113,1 97,15 145,1 129,1
113,1 97,16 161,1 129,1 113,1 97,17 161,1 129,2 97,18 161,1 129,2 113,1 97,18 161,1 145,1 129,1
113,1 97,19 177,1 145,1 129,1 113,1 97,18 161,1 145,1 129,1 113,1 97,17 161,1 145,1 129,1 113,1
97,17 161,1 145,1 129,1 113,1 97,16 161,1 145,1 129,1 113,1 97,15 161,1 145,1 129,1 113,1 97,15
161,1 145,1 129,1 113,1 97,14 161,1 145,1 129,1 113,1 97,13 161,1 145,1 129,1 113,1 97,13 161,1
145,1 129,1 113,1 97,12 161,1 145,1 129,1 113,1 97,12 145,2 129,1 113,1 97,11 145,2 129,1 113,1
97,10 145,1 129,2 97,11 145,1 129,1 113,1 97,88 113,1 97,12 113,2 97,12 113,2 97,13 129,1 113,2
97,13 129,1 113,2 97,14 145,1 129,1 113,1 97,15 145,1 129,1 113,1 97,16 161,1 129,2 97,17 161,1
129,2 113,1 97,17 161,1 145,1 129,1 113,1 97,18 161,1 145,1 129,1 113,1 97,19 177,1 145,1 129,1
113,1 97,18 177,1 145,1 129,1 113,1 97,18 177,1 145,1 129,1 113,1 97,17 161,1 145,1 129,1 113,1
97,16 161,1 145,1 129,1 113,1 97,16 161,1 145,1 129,1 113,1 97,15 161,1 145,1 129,1 113,1 97,15
161,1 145,1 129,1 113,1 97,14 161,1 145,1 129,1 113,1 97,13 161,1 145,1 129,1 113,1 97,13 161,1
145,1 129,1 113,1 97,12 161,1 145,1 129,1 113,1 97,11 145,2 129,1 113,1 97,11 145,1 129,2 113,1
97,10 145,1 129,1 113,1 97,88 113,1 97,12 113,2 97,12 129,1 113,2 97,12 129,1 113,2 97,13 145,1
129,1 113,1 97,14 145,1 129,1 113,1 97,15 161,1 129,2 97,16 161,1 129,2 113,1 97,16 161,1 145,1
129,1 113,1 97,17 177,1 145,1 129,1 113,1 97,18 177,1 145,1 129,1 113,1 97,19 177,1 145,1 129,1
113,1 97,19 177,1 145,1 129,1 113,1 97,18 177,1 145,1 129,1 113,1 97,18 161,1 145,1 129,1 113,1
97,17 161,1 145,1 129,1 113,1 97,16 161,1 145,1 129,1 113,1 97,16 161,1 145,1 129,1 113,1 97,15
161,1 145,1 129,1 113,1 97,14 161,1 145,1 129,1 113,1 97,14 161,1 145,1 129,1 113,1 97,13 161,1
145,1 129,1 113,1 97,12 161,1 145,1 129,1 113,1 97,12 161,1 145,1 129,1 113,1 97,11 145,2 129,1
113,1 97,11 145,1 129,2 113,1 97,76 113,1 97,11 113,2 97,11 129,1 113,2 97,11 129,1 113,2 97,12
145,1 129,1 113,1 97,13 145,1 129,1 113,1 97,14 161,1 129,1 113,1 97,15 161,1 129,2 113,1 97,15
161,1 145,1 129,1 113,1 97,16 161,1 145,1 129,1 113,1 97,17 177,1 145,1 129,1 113,1 97,18 177,1
145,1 129,1 113,1 97,19 177,1 145,1 129,1 113,1 97,19 177,1 145,1 129,1 113,1 97,19 177,1 145,2
129,1 97,18 177,1 145,2 129,1 113,1 97,16 161,1 145,2 129,1 113,1 97,16 161,1 145,2 129,1 113,1
97,15 161,1 145,2 129,1 113,1 97,14 161,1 145,2 129,1 113,1 97,14 161,1 145,2 129,1 97,14 161,1
145,1 129,1 113,1 97,14 161,1 145,1 129,1 113,1 97,13 161,1 145,1 129,1 113,1 97,12 161,1 145,1
129,1 113,1 97,12 145,2 129,1 113,1 97,66 113,1 97,10 113,2 97,10 129,1 113,1 97,11 129,1 113,2
97,11 129,2 113,1 97,12 145,1 129,1 113,1 97,13 145,1 129,1 113,1 97,14 161,1 129,2 113,1 97,14
161,1 145,1 129,1 113,1 97,15 177,1 145,1 129,1 113,1 97,16 177,1 145,1 129,1 113,1 97,17 177,1
145,1 129,1 113,1 97,18 177,1 145,1 129,1 113,1 97,19 177,1 145,2 129,1 113,1 97,19 177,1 145,2
129,1 113,1 97,18 177,1 145,2 129,1 113,1 97,18 177,1 145,2 129,1 113,1 97,17 177,1 145,2 129,1
113,1 97,16 161,1 145,2 129,1 113,1 97,16 161,1 145,2 129,1 113,1 97,15 161,1 145,2 129,1 113,1
97,14 161,1 145,2 129,1 113,1 97,14 161,1 145,2 129,1 113,1 97,13 161,1 145,1 129,2 113,1 97,12
161,1 145,1 129,1 113,1 97,13 161,1 145,1 129,1 113,1 97,12 161,1 145,1 129,1 113,1 97,66 113,2
97,9 113,2 97,10 129,1 113,2 97,10 129,1 113,2 97,11 145,1 129,1 113,1 97,12 145,1 129,1 113,1
97,13 161,1 129,2 113,1 97,13 161,1 145,1 129,1 113,1 97,14 161,1 145,1 129,1 113,1 97,15 177,1
145,1 129,1 113,1 97,16 177,1 145,1 129,1 113,1 97,17 177,1 145,1 129,1 113,2 97,17 177,1 145,2
129,1 113,1 97,18 177,1 145,2 129,1 113,1 97,19 177,1 145,2 129,1 113,1 97,19 177,1 161,1 145,1
129,1 113,1 97,18 177,1 161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,17 161,2
145,1 129,1 113,1 97,16 161,1 145,2 129,1 113,1 97,15 161,1 145,2 129,1 113,1 97,15 161,1 145,2
129,1 113,1 97,14 161,1 145,2 129,1 113,1 97,13 161,1 145,2 129,1 113,1 97,13 161,1 145,2 129,1
113,1 97,12 161,1 145,1 129,1 113,1 97,58 113,1 97,9 113,2 97,9 129,1 113,2 97,9 129,1 113,2
97,10 145,1 129,1 113,1 97,11 145,1 129,1 113,1 97,12 161,1 129,2 113,1 97,12 161,1 145,1 129,1
113,1 97,13 161,1 145,1 129,1 113,1 97,14 177,1 145,1 129,1 113,1 97,15 177,1 145,1 129,1 113,1
97,16 177,1 145,2 129,1 113,1 97,16 177,1 145,2 129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1
97,18 177,1 161,1 145,1 129,1 113,1 97,19 177,1 161,1 145,1 129,1 113,1 97,19 177,1 161,1 145,1
129,1 113,1 97,19 177,1 161,1 145,1 129,1 113,1 97,18 177,1 161,1 145,1 129,1 113,1 97,17 177,1
161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,16 161,2 145,1 129,1 113,1 97,15
161,1 145,2 129,1 113,1 97,15 161,1 145,2 129,1 113,1 97,14 161,1 145,2 129,1 113,1 97,13 161,1
145,2 129,1 113,1 97,49 113,1 97,8 113,2 97,8 129,1 113,2 97,8 129,1 113,2 97,9 129,2 113,1
97,10 145,1 129,1 113,1 97,11 145,1 129,2 113,1 97,11 161,1 129,2 113,1 97,12 161,1 145,1 129,1
113,1 97,13 177,1 145,1 129,1 113,1 97,14 177,1 145,1 129,1 113,1 97,15 177,1 145,2 129,1 113,1
97,15 177,1 145,2 129,1 113,1 97,16 177,1 161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1 129,1
113,1 97,18 177,1 161,1 145,1 129,1 113,1 97,19 177,1 161,1 145,1 129,1 113,1 97,20 177,1 161,1
145,1 129,1 113,1 97,19 177,1 161,1 145,1 129,1 113,1 97,18 177,1 161,1 145,1 129,1 113,1 97,18
177,1 161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,16 161,2 145,1 129,1 113,1
97,16 161,2 145,1 129,1 113,1 97,15 161,1 145,2 129,1 113,1 97,14 161,1 145,2 129,1 113,1 97,14
161,1 145,2 129,1 113,1 97,49 113,2 97,7 113,2 97,8 129,1 113,2 97,8 129,2 113,1 97,9 145,1
129,1 113,1 97,10 145,1 129,2 113,1 97,10 161,1 129,2 113,1 97,11 161,1 145,1 129,1 113,1 97,12
161,1 145,1 129,1 113,1 97,13 177,1 145,1 129,1 113,2 97,13 177,1 145,2 129,1 113,1 97,14 177,1
145,2 129,1 113,1 97,15 177,1 161,1 145,1 129,1 113,1 97,16 177,1 161,1 145,1 129,1 113,1 97,17
177,1 161,1 145,1 129,1 113,1 97,18 177,1 161,1 145,1 129,1 113,1 97,19 177,1 161,1 145,1 129,1
113,1 97,20 177,1 161,1 145,1 129,1 113,1 97,20 177,1 161,1 145,1 129,1 113,2 97,18 177,1 161,1
145,1 129,1 113,2 97,17 177,1 161,1 145,1 129,1 113,2 97,17 177,1 161,1 145,1 129,1 113,2 97,16
177,1 161,1 145,1 129,1 113,2 97,15 161,2 145,1 129,1 113,1 97,16 161,2 145,1 129,1 113,1 97,15
161,2 145,1 129,1 113,1 97,42 113,1 97,7 113,2 97,7 129,1 113,2 97,7 129,1 113,2 97,8 145,1
129,1 113,1 97,9 145,1 129,1 113,2 97,9 145,1 129,2 113,1 97,10 161,1 145,1 129,1 113,1 97,11
161,1 145,1 129,1 113,1 97,12 177,1 145,1 129,1 113,2 97,12 177,1 145,2 129,1 113,1 97,13 177,1
145,2 129,1 113,1 97,14 177,1 161,1 145,1 129,1 113,1 97,15 177,1 161,1 145,1 129,1 113,1 97,16
177,1 161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,18 177,1 161,1 145,1 129,1
113,2 97,18 177,1 161,1 145,1 129,1 113,2 97,19 177,1 161,1 145,1 129,1 113,2 97,19 177,1 161,1
145,1 129,2 113,1 97,18 177,1 161,1 145,1 129,2 113,1 97,18 177,1 161,1 145,1 129,2 113,1 97,17
177,1 161,1 145,1 129,2 113,1 97,16 177,1 161,1 145,1 129,2 113,1 97,16 161,2 145,1 129,2 113,1
97,15 161,2 145,1 129,1 113,2 97,35 113,1 97,6 113,2 97,6 129,1 113,2 97,6 129,1 113,2 97,7
129,2 113,1 97,8 145,1 129,1 113,2 97,8 145,1 129,2 113,1 97,9 161,1 145,1 129,1 113,1 97,10
161,1 145,1 129,1 113,1 97,11 177,1 145,1 129,1 113,2 97,11 177,1 145,2 129,1 113,1 97,12 177,1
145,2 129,1 113,1 97,13 177,1 161,1 145,1 129,1 113,1 97,14 177,1 161,1 145,1 129,1 113,1 97,15
177,1 161,1 145,1 129,1 113,1 97,16 177,1 161,1 145,1 129,1 113,2 97,16 177,1 161,1 145,1 129,1
113,2 97,17 177,1 161,1 145,1 129,2 113,1 97,18 177,1 161,1 145,1 129,2 113,1 97,19 177,1 161,1
145,1 129,2 113,1 97,20 177,1 161,1 145,2 129,1 113,1 97,19 177,1 161,1 145,1 129,2 113,1 97,18
177,1 161,1 145,2 129,1 113,1 97,18 177,1 161,1 145,1 129,2 113,1 97,17 177,1 161,1 145,1 129,2
113,1 97,16 177,1 161,1 145,1 129,2 113,1 97,16 161,2 145,1 129,2 113,1 97,30 113,1 97,5 113,2
97,5 113,3 97,5 129,1 113,2 97,6 129,2 113,1 97,7 145,1 129,1 113,2 97,7 145,1 129,2 113,1 97,8
161,1 129,2 113,1 97,9 161,1 145,1 129,1 113,1 97,10 161,1 145,1 129,1 113,2 97,10 177,1 145,2
129,1 113,1 97,11 177,1 145,2 129,1 113,1 97,12 177,1 161,1 145,1 129,1 113,1 97,13 177,1 161,1
145,1 129,1 113,1 97,14 193,1 161,1 145,1 129,1 113,1 97,15 177,1 161,1 145,1 129,1 113,2 97,15
177,1 161,1 145,1 129,2 113,1 97,16 177,1 161,1 145,1 129,2 113,1 97,17 177,1 161,1 145,1 129,2
113,1 97,18 177,1 161,1 145,2 129,1 113,1 97,19 177,1 161,1 145,2 129,1 113,1 97,20 177,1 161,1
145,2 129,1 113,1 97,19 177,1 161,1 145,2 129,1 113,1 97,19 177,1 161,1 145,2 129,1 113,1 97,18
177,1 161,1 145,2 129,1 113,1 97,17 177,1 161,1 145,2 129,1 113,1 97,17 177,1 161,1 145,2 129,1
113,1 97,31 113,2 97,4 113,3 97,4 129,1 113,2 97,5 129,2 113,1 97,6 145,1 129,1 113,2 97,6 145,1
129,2 113,1 97,7 161,1 129,2 113,1 97,8 161,1 145,1 129,1 113,1 97,9 161,1 145,1 129,1 113,2
97,9 177,1 145,2 129,1 113,1 97,10 177,1 145,2 129,1 113,1 97,11 177,1 161,1 145,1 129,1 113,1
97,12 193,1 161,1 145,1 129,1 113,1 97,13 193,1 161,1 145,1 129,1 113,2 97,13 193,1 161,1 145,1
129,1 113,2 97,14 193,1 161,1 145,1 129,2 113,1 97,15 177,1 161,1 145,1 129,2 113,1 97,16 177,1
161,1 145,2 129,1 113,1 97,17 177,1 161,1 145,2 129,1 113,1 97,18 177,1 161,2 145,1 129,1 113,1
97,19 177,1 161,2 145,1 129,1 113,1 97,20 177,1 161,2 145,1 129,1 113,1 97,20 177,1 161,2 145,1
129,1 113,1 97,19 177,1 161,2 145,1 129,1 113,1 97,19 177,1 161,1 145,2 129,1 113,1 97,18 177,1
161,1 145,2 129,1 113,1 97,27 113,2 97,3 113,3 97,3 129,1 113,2 97,4 129,2 113,1 97,5 145,1
129,1 113,2 97,5 145,1 129,2 113,1 97,6 145,1 129,2 113,1 97,7 161,1 145,1 129,1 113,1 97,8
161,1 145,1 129,1 113,2 97,8 177,1 145,2 129,1 113,1 97,9 177,1 145,2 129,1 113,1 97,10 177,1
161,1 145,1 129,1 113,1 97,11 177,1 161,1 145,1 129,1 113,1 97,12 193,1 161,1 145,1 129,1 113,2
97,12 193,1 161,1 145,1 129,2 113,1 97,13 193,1 161,1 145,1 129,2 113,1 97,14 193,1 161,1 145,2
129,1 113,1 97,15 193,1 161,1 145,2 129,1 113,1 97,16 177,1 161,2 145,1 129,1 113,1 97,17 177,1
161,2 145,1 129,1 113,1 97,18 177,1 161,2 145,1 129,1 113,1 97,19 177,1 161,2 145,1 129,1 113,2
97,19 177,1 161,2 145,1 129,1 113,2 97,19 177,1 161,2 145,1 129,1 113,2 97,19 177,1 161,2 145,1
129,1 113,2 97,18 177,1 161,2 145,1 129,1 113,2 97,17 177,1 161,2 145,1 129,1 113,2 97,23 113,2
97,2 113,3 97,2 129,1 113,2 97,3 129,1 113,2 97,4 145,1 129,1 113,2 97,4 145,1 129,2 113,1 97,5
145,1 129,2 113,1 97,6 161,1 145,1 129,1 113,1 97,7 161,1 145,1 129,1 113,2 97,7 177,1 145,2
129,1 113,1 97,8 177,1 145,2 129,1 113,1 97,9 177,1 161,1 145,1 129,1 113,1 97,10 193,1 161,1
145,1 129,1 113,2 97,10 193,1 161,1 145,1 129,1 113,2 97,11 193,1 161,1 145,1 129,2 113,1 97,12
193,1 161,1 145,1 129,2 113,1 97,13 193,1 161,1 145,2 129,1 113,1 97,14 193,1 161,2 145,1 129,1
113,1 97,15 193,1 161,2 145,1 129,1 113,1 97,16 193,1 161,2 145,1 129,1 113,2 97,16 177,1 161,2
145,1 129,1 113,2 97,17 177,1 161,2 145,1 129,1 113,2 97,18 177,1 161,2 145,1 129,1 113,2 97,19
177,1 161,2 145,1 129,1 113,2 97,20 177,1 161,2 145,1 129,1 113,2 97,19 177,1 161,2 145,1 129,2
113,1 97,19 177,1 161,2 145,1 129,1 113,2 97,21 113,1 97,2 113,2 97,2 129,1 113,2 97,2 129,1
113,2 97,3 129,2 113,2 97,3 145,1 129,2 113,1 97,4 145,1 129,2 113,1 97,5 161,1 145,1 129,1
113,1 97,6 161,1 145,1 129,1 113,2 97,6 177,1 145,2 129,1 113,1 97,7 177,1 145,2 129,1 113,1
97,8 177,1 161,1 145,1 129,1 113,1 97,9 193,1 161,1 145,1 129,1 113,2 97,9 193,1 161,1 145,1
129,1 113,2 97,10 193,1 161,1 145,1 129,2 113,1 97,11 193,1 161,1 145,2 129,1 113,1 97,12 193,1
161,2 145,1 129,1 113,1 97,13 193,1 161,2 145,1 129,1 113,1 97,14 193,1 161,2 145,1 129,1 113,2
97,14 193,1 161,2 145,1 129,1 113,2 97,15 193,1 161,2 145,1 129,1 113,2 97,16 193,1 161,2 145,1
129,1 113,2 97,17 177,1 161,2 145,1 129,2 113,1 97,18 177,1 161,2 145,1 129,2 113,1 97,19 177,1
161,2 145,1 129,2 113,1 97,20 177,1 161,2 145,1 129,2 113,1 97,20 177,1 161,2 145,1 129,2 113,1
97,20 113,1 97,1 113,2 97,1 129,1 113,2 97,1 129,1 113,2 97,2 129,2 113,1 97,3 145,1 129,2 113,1
97,3 145,1 129,2 113,1 97,4 161,1 145,1 129,1 113,1 97,5 161,1 145,1 129,1 113,2 97,5 177,1
145,2 129,1 113,1 97,6 177,1 145,2 129,1 113,1 97,7 177,1 161,1 145,1 129,1 113,1 97,8 193,1
161,1 145,1 129,1 113,2 97,8 193,1 161,1 145,1 129,2 113,1 97,9 193,1 161,1 145,1 129,2 113,1
97,10 193,1 161,2 145,1 129,1 113,1 97,11 193,1 161,2 145,1 129,1 113,1 97,12 193,1 161,2 145,1
129,1 113,2 97,12 193,1 161,2 145,1 129,1 113,2 97,13 193,1 161,2 145,1 129,1 113,2 97,14 193,1
161,2 145,1 129,1 113,2 97,15 193,1 177,1 161,1 145,1 129,2 113,1 97,16 193,1 177,1 161,1 145,1
129,2 113,1 97,17 177,2 161,1 145,1 129,2 113,1 97,18 177,1 161,2 145,1 129,2 113,1 97,19 177,1
161,2 145,1 129,2 113,1 97,20 177,1 161,2 145,1 129,2 113,1 97,20 177,1 161,2 145,1 129,2 113,1
97,20 113,6 129,1 113,2 97,1 129,2 113,1 97,2 145,1 129,2 113,1 97,2 145,1 129,2 113,1 97,3
161,1 145,1 129,1 113,1 97,4 161,1 145,1 129,1 113,2 97,4 161,1 145,2 129,1 113,1 97,5 177,1
145,2 129,1 113,1 97,6 177,1 161,1 145,1 129,1 113,1 97,7 177,1 161,1 145,1 129,1 113,2 97,7
193,1 161,1 145,1 129,2 113,1 97,8 193,1 161,1 145,1 129,2 113,1 97,9 193,1 161,2 145,1 129,1
113,1 97,10 193,1 161,2 145,1 129,1 113,1 97,11 193,1 161,2 145,1 129,1 113,2 97,11 193,1 161,2
145,1 129,1 113,2 97,12 193,1 177,1 161,1 145,1 129,1 113,2 97,13 193,1 177,1 161,1 145,1 129,2
113,1 97,14 193,1 177,1 161,1 145,1 129,2 113,1 97,15 193,1 177,1 161,1 145,1 129,2 113,1 97,16
193,1 177,1 161,1 145,1 129,2 113,1 97,17 177,2 161,1 145,1 129,2 113,1 97,18 177,2 161,1 145,2
129,1 113,1 97,19 177,1 161,2 145,2 129,1 113,1 97,20 177,1 161,2 145,2 129,1 113,1 97,21 113,3
129,1 113,2 129,2 113,2 145,1 129,2 113,1 97,1 145,1 129,2 113,1 97,2 161,1 145,1 129,1 113,1
97,3 161,1 145,1 129,1 113,2 97,3 161,1 145,2 129,1 113,1 97,4 177,1 145,2 129,1 113,1 97,5
177,1 161,1 145,1 129,1 113,2 97,5 193,1 161,1 145,1 129,1 113,2 97,6 193,1 161,1 145,1 129,2
113,1 97,7 193,1 161,1 145,1 129,2 113,1 97,8 193,1 161,2 145,1 129,1 113,1 97,9 193,1 161,2
145,1 129,1 113,2 97,9 193,1 161,2 145,1 129,1 113,2 97,10 193,1 177,1 161,1 145,1 129,1 113,2
97,11 193,1 177,1 161,1 145,1 129,2 113,1 97,12 193,1 177,1 161,1 145,1 129,2 113,1 97,13 193,1
177,1 161,1 145,1 129,2 113,1 97,14 193,1 177,1 161,1 145,1 129,2 113,1 97,15 193,1 177,1 161,1
145,2 129,1 113,1 97,16 193,1 177,1 161,1 145,2 129,1 113,1 97,17 193,1 177,1 161,1 145,2 129,1
113,2 97,17 177,2 161,1 145,2 129,1 113,2 97,18 177,2 161,1 145,2 129,1 113,2 97,19 113,1 129,1
113,1 129,2 113,1 145,1 129,2 113,1 145,1 129,2 113,1 97,1 145,2 129,1 113,1 97,2 161,1 145,1
129,1 113,2 97,2 161,1 145,2 129,1 113,1 97,3 177,1 145,2 129,1 113,1 97,4 177,1 161,1 145,1
129,1 113,2 97,4 177,1 161,1 145,1 129,1 113,2 97,5 193,1 161,1 145,1 129,2 113,1 97,6 193,1
161,1 145,1 129,2 113,1 97,7 193,1 161,2 145,1 129,1 113,1 97,8 193,1 161,2 145,1 129,1 113,2
97,8 193,1 161,2 145,1 129,1 113,2 97,9 193,1 177,1 161,1 145,1 129,1 113,2 97,10 193,1 177,1
161,1 145,1 129,2 113,1 97,11 193,1 177,1 161,1 145,1 129,2 113,1 97,12 193,1 177,1 161,1 145,1
129,2 113,1 97,13 193,1 177,1 161,1 145,2 129,1 113,1 97,14 193,1 177,1 161,1 145,2 129,1 113,2
97,14 193,1 177,1 161,1 145,2 129,1 113,2 97,15 193,1 177,1 161,1 145,2 129,1 113,2 97,16 177,2
161,1 145,2 129,1 113,2 97,17 177,2 161,1 145,2 129,1 113,2 97,18 129,3 145,1 129,2 145,1 129,2
113,1 145,2 129,1 113,1 97,1 161,1 145,1 129,1 113,2 97,1 161,1 145,2 129,1 113,1 97,2 177,1
145,2 129,1 113,1 97,3 177,1 161,1 145,1 129,1 113,2 97,3 193,1 161,1 145,1 129,1 113,2 97,4
193,1 161,1 145,1 129,2 113,1 97,5 193,1 161,1 145,2 129,1 113,1 97,6 193,1 161,2 145,1 129,1
113,2 97,6 193,1 161,2 145,1 129,1 113,2 97,7 193,1 177,1 161,1 145,1 129,1 113,2 97,8 193,1
177,1 161,1 145,1 129,2 113,1 97,9 193,1 177,1 161,1 145,1 129,2 113,1 97,10 193,1 177,1 161,1
145,1 129,2 113,1 97,11 193,1 177,1 161,1 145,2 129,1 113,1 97,12 193,1 177,1 161,1 145,2 129,1
113,2 97,12 193,1 177,1 161,1 145,2 129,1 113,2 97,13 193,1 177,1 161,1 145,2 129,1 113,2 97,14
193,1 177,1 161,1 145,2 129,1 113,2 97,15 193,1 177,1 161,1 145,2 129,1 113,2 97,16 193,1 177,1
161,1 145,2 129,2 113,1 97,17 177,2 161,1 145,2 129,2 113,1 97,18 129,3 145,1 129,2 145,1 129,2
113,1 161,1 145,1 129,1 113,2 161,1 145,2 129,1 113,1 97,1 177,1 145,2 129,1 113,1 97,2 177,1
161,1 145,1 129,1 113,2 97,2 177,1 161,1 145,1 129,1 113,2 97,3 193,1 161,1 145,1 129,2 113,1
97,4 193,1 161,1 145,2 129,1 113,1 97,5 193,1 161,2 145,1 129,1 113,2 97,5 193,1 161,2 145,1
129,1 113,2 97,6 193,1 177,1 161,1 145,1 129,1 113,2 97,7 193,1 177,1 161,1 145,1 129,2 113,1
97,8 193,1 177,1 161,1 145,1 129,2 113,1 97,9 193,1 177,1 161,1 145,1 129,2 113,1 97,10 193,1
177,1 161,1 145,2 129,1 113,2 97,10 193,1 177,1 161,1 145,2 129,1 113,2 97,11 193,1 177,1 161,1
145,2 129,1 113,2 97,12 193,1 177,1 161,1 145,2 129,1 113,2 97,13 193,1 177,1 161,1 145,2 129,1
113,2 97,14 193,1 177,1 161,1 145,2 129,2 113,1 97,15 193,1 177,1 161,2 145,1 129,2 113,1 97,16
193,1 177,1 161,2 145,1 129,2 113,1 97,17 129,1 145,1 129,1 145,1 129,2 161,1 145,1 129,1 113,1
161,1 145,2 129,1 113,1 177,1 145,2 129,1 113,1 97,1 177,1 161,1 145,1 129,1 113,2 97,1 177,1
161,1 145,1 129,1 113,2 97,2 193,1 161,1 145,1 129,2 113,1 97,3 193,1 161,2 145,1 129,1 113,1
97,4 193,1 161,2 145,1 129,1 113,2 97,4 193,1 161,2 145,1 129,1 113,2 97,5 193,1 177,1 161,1
145,1 129,1 113,2 97,6 193,1 177,1 161,1 145,1 129,2 113,1 97,7 193,1 177,1 161,1 145,1 129,2
113,1 97,8 193,1 177,1 161,1 145,1 129,2 113,2 97,8 193,1 177,1 161,1 145,2 129,1 113,2 97,9
193,1 177,1 161,1 145,2 129,1 113,2 97,10 193,1 177,1 161,1 145,2 129,1 113,2 97,11 193,1 177,1
161,1 145,2 129,1 113,2 97,12 193,1 177,1 161,2 145,1 129,2 113,1 97,13 193,1 177,1 161,2 145,1
129,2 113,1 97,14 193,1 177,1 161,2 145,1 129,2 113,1 97,15 193,1 177,1 161,2 145,1 129,2 113,1
97,16 193,1 177,1 161,2 145,1 129,2 113,1 97,17 145,2 129,1 161,1 145,1 129,1 161,1 145,2 129,1
161,1 145,2 129,1 113,1 177,1 145,2 129,1 113,2 177,1 161,1 145,1 129,1 113,2 97,1 193,1 161,1
145,1 129,2 113,1 97,2 193,1 161,2 145,1 129,1 113,1 97,3 193,1 161,2 145,1 129,1 113,2 97,3
193,1 161,2 145,1 129,1 113,2 97,4 209,1 177,1 161,1 145,1 129,2 113,1 97,5 193,1 177,1 161,1
145,1 129,2 113,1 97,6 193,1 177,1 161,1 145,1 129,2 113,1 97,7 193,1 177,1 161,1 145,2 129,1
113,2 97,7 193,1 177,1 161,1 145,2 129,1 113,2 97,8 193,1 177,1 161,1 145,2 129,1 113,2 97,9
193,1 177,1 161,1 145,2 129,1 113,2 97,10 193,1 177,1 161,2 145,1 129,2 113,1 97,11 193,1 177,1
161,2 145,1 129,2 113,1 97,12 193,1 177,1 161,2 145,1 129,2 113,1 97,13 193,1 177,1 161,2 145,1
129,2 113,1 97,14 193,1 177,1 161,2 145,1 129,2 113,1 97,15 193,1 177,1 161,2 145,1 129,2 113,2
97,15 145,1 161,1 145,1 161,1 145,2 161,1 145,2 129,1 177,1 145,2 129,1 113,1 177,1 161,1 145,1
129,1 113,2 193,1 161,1 145,1 129,2 113,1 97,1 193,1 161,2 145,1 129,1 113,1 97,2 193,1 161,2
145,1 129,1 113,2 97,2 193,1 161,2 145,1 129,1 113,2 97,3 209,1 177,1 161,1 145,1 129,2 113,1
97,4 193,1 177,1 161,1 145,1 129,2 113,1 97,5 193,1 177,1 161,1 145,1 129,2 113,2 97,5 193,1
177,1 161,1 145,2 129,1 113,2 97,6 193,1 177,1 161,1 145,2 129,1 113,2 97,7 193,1 177,1 161,1
145,2 129,1 113,2 97,8 193,1 177,1 161,2 145,1 129,2 113,1 97,9 193,1 177,1 161,2 145,1 129,2
113,1 97,10 193,1 177,1 161,2 145,1 129,2 113,1 97,11 193,1 177,1 161,2 145,1 129,2 113,1 97,12
193,1 177,1 161,2 145,1 129,2 113,2 97,12 193,1 177,1 161,2 145,1 129,2 113,2 97,13 193,1 177,1
161,2 145,1 129,2 113,2 97,14 161,2 145,1 161,1 145,2 177,1 145,2 129,1 177,1 161,1 145,1 129,2
193,1 161,1 145,1 129,2 113,1 193,1 161,2 145,1 129,1 113,2 193,1 161,2 145,1 129,1 113,2 97,1
193,1 161,2 145,1 129,1 113,2 97,2 209,1 177,1 161,1 145,1 129,2 113,1 97,3 193,1 177,1 161,1
145,1 129,2 113,1 97,4 209,1 177,1 161,1 145,2 129,1 113,2 97,4 193,1 177,1 161,1 145,2 129,1
113,2 97,5 193,1 177,1 161,1 145,2 129,1 113,2 97,6 193,1 177,1 161,2 145,1 129,1 113,2 97,7
193,1 177,1 161,2 145,1 129,2 113,1 97,8 193,1 177,1 161,2 145,1 129,2 113,1 97,9 193,1 177,1
161,2 145,1 129,2 113,1 97,10 193,1 177,1 161,2 145,1 129,2 113,2 97,10 193,1 177,1 161,2 145,1
129,2 113,2 97,11 193,1 177,1 161,2 145,1 129,2 113,2 97,12 193,1 177,1 161,2 145,2 129,1 113,2
97,13 193,1 177,1 161,2 145,2 129,1 113,2 97,14 161,2 145,1 177,1 145,2 177,1 161,1 145,1 129,1
193,1 161,1 145,2 129,1 193,1 161,2 145,1 129,1 113,1 193,1 161,2 145,1 129,1 113,2 193,1 161,2
145,1 129,1 113,2 97,1 209,1 177,1 161,1 145,1 129,2 113,1 97,2 209,1 177,1 161,1 145,1 129,2
113,2 97,2 209,1 177,1 161,1 145,2 129,1 113,2 97,3 193,1 177,1 161,1 145,2 129,1 113,2 97,4
193,1 177,1 161,2 145,1 129,1 113,2 97,5 193,1 177,1 161,2 145,1 129,2 113,1 97,6 193,1 177,2
161,1 145,1 129,2 113,1 97,7 193,1 177,1 161,2 145,1 129,2 113,1 97,8 193,1 177,2 161,1 145,1
129,2 113,2 97,8 193,1 177,2 161,1 145,1 129,2 113,2 97,9 193,1 177,2 161,1 145,2 129,1 113,2
97,10 193,1 177,2 161,1 145,2 129,1 113,2 97,11 193,1 177,2 161,1 145,2 129,1 113,2 97,12 193,1
177,2 161,1 145,2 129,1 113,2 97,13 161,1 177,1 145,1 177,1 161,1 145,1 193,1 161,1 145,2 193,1
161,2 145,1 129,1 193,1 161,2 145,1 129,1 113,1 193,1 161,2 145,1 129,2 113,1 209,1 177,1 161,1
145,1 129,2 113,1 97,1 193,1 177,1 161,1 145,1 129,2 113,2 97,1 209,1 177,1 161,1 145,2 129,1
113,2 97,2 193,1 177,1 161,1 145,2 129,1 113,2 97,3 193,1 177,1 161,2 145,1 129,1 113,2 97,4
193,1 177,1 161,2 145,1 129,2 113,1 97,5 193,1 177,2 161,1 145,1 129,2 113,1 97,6 193,1 177,2
161,1 145,1 129,2 113,2 97,6 193,1 177,2 161,1 145,1 129,2 113,2 97,7 193,1 177,2 161,1 145,1
129,2 113,2 97,8 193,1 177,2 161,1 145,2 129,1 113,2 97,9 193,1 177,2 161,1 145,2 129,1 113,2
97,10 193,1 177,2 161,1 145,2 129,1 113,2 97,11 193,1 177,2 161,1 145,2 129,1 113,2 97,12 177,2
161,1 177,1 161,1 145,1 193,1 161,2 145,1 193,1 161,2 145,1 129,1 193,1 177,1 161,1 145,1 129,2
209,1 177,1 161,1 145,1 129,2 113,1 209,1 177,1 161,1 145,1 129,2 113,2 209,1 177,1 161,1 145,2
129,1 113,2 97,1 193,1 177,1 161,1 145,2 129,1 113,2 97,2 209,1 177,1 161,2 145,1 129,2 113,1
97,3 193,1 177,2 161,1 145,1 129,2 113,1 97,4 193,1 177,2 161,1 145,1 129,2 113,2 97,4 193,1
177,2 161,1 145,1 129,2 113,2 97,5 193,1 177,2 161,1 145,1 129,2 113,2 97,6 193,1 177,2 161,1
145,2 129,1 113,2 97,7 193,1 177,2 161,1 145,2 129,1 113,2 97,8 193,1 177,2 161,1 145,2 129,1
113,2 97,9 193,1 177,2 161,1 145,2 129,2 113,1 97,10 193,1 177,2 161,1 145,2 129,2 113,1 97,11
193,1 177,2 161,1 145,2 129,2 113,1 97,12 177,2 161,1 193,1 161,2 193,1 161,2 145,1 193,1 177,1
161,1 145,1 129,1 209,1 177,1 161,1 145,1 129,2 193,1 177,1 161,1 145,2 129,1 113,1 209,1 177,1
161,1 145,2 129,1 113,2 193,1 177,1 161,2 145,1 129,1 113,2 97,1 209,1 177,2 161,1 145,1 129,2
113,1 97,2 193,1 177,2 161,1 145,1 129,2 113,1 97,3 193,1 177,2 161,1 145,1 129,2 113,2 97,3
193,1 177,2 161,1 145,1 129,2 113,2 97,4 193,1 177,2 161,1 145,2 129,1 113,2 97,5 193,1 177,2
161,1 145,2 129,1 113,2 97,6 193,1 177,2 161,1 145,2 129,1 113,2 97,7 193,1 177,2 161,1 145,2
129,2 113,1 97,8 193,1 177,2 161,1 145,2 129,2 113,1 97,9 193,1 177,2 161,1 145,2 129,2 113,1
97,10 193,1 177,2 161,1 145,2 129,2 113,2 97,10 193,2 161,1 193,1 161,2 193,1 177,1 161,1 145,1
209,1 177,1 161,1 145,1 129,1 209,1 177,1 161,1 145,2 129,1 209,1 177,1 161,1 145,2 129,1 113,1
209,1 177,1 161,2 145,1 129,1 113,2 209,1 177,2 161,1 145,1 129,2 113,1 97,1 193,1 177,2 161,1
145,1 129,2 113,2 97,1 193,1 177,2 161,1 145,1 129,2 113,2 97,2 193,1 177,2 161,1 145,1 129,2
113,2 97,3 193,1 177,2 161,1 145,2 129,1 113,2 97,4 193,1 177,2 161,1 145,2 129,1 113,2 97,5
193,1 177,2 161,1 145,2 129,2 113,1 97,6 193,1 177,2 161,1 145,2 129,2 113,1 97,7 193,1 177,2
161,1 145,2 129,2 113,2 97,7 193,1 177,2 161,1 145,2 129,2 113,2 97,8 193,1 177,2 161,1 145,2
129,2 113,2 97,9 193,2 161,1 193,1 177,1 161,1 209,1 177,1 161,1 145,1 193,1 177,1 161,1 145,2
209,1 177,1 161,1 145,2 129,1 193,1 177,2 161,1 145,1 129,2 209,1 177,2 161,1 145,1 129,2 113,1
193,1 177,2 161,1 145,1 129,2 113,2 193,1 177,2 161,1 145,1 129,2 113,2 97,1 193,1 177,2 161,1
145,2 129,1 113,2 97,2 193,1 177,2 161,1 145,2 129,1 113,2 97,3 193,1 177,2 161,1 145,2 129,1
113,2 97,4 193,1 177,2 161,1 145,2 129,2 113,1 97,5 193,1 177,2 161,1 145,2 129,2 113,2 97,5
193,1 177,2 161,1 145,2 129,2 113,2 97,6 193,1 177,2 161,1 145,2 129,2 113,2 97,7 193,1 177,2
161,1 145,2 129,2 113,2 97,8 193,1 177,2 161,1 145,2 129,2 113,2 97,9 193,2 177,1 209,1 177,1
161,1 209,1 177,1 161,1 145,1 209,1 177,1 161,2 145,1 209,1 177,2 161,1 145,1 129,1 209,1 177,2
161,1 145,1 129,2 209,1 177,2 161,1 145,1 129,2 113,1 209,1 177,2 161,1 145,1 129,2 113,2 193,1
177,2 161,1 145,2 129,1 113,2 97,1 193,1 177,2 161,1 145,2 129,1 113,2 97,2 193,1 177,2 161,1
145,2 129,2 113,1 97,3 193,1 177,2 161,1 145,2 129,2 113,2 97,3 193,1 177,2 161,1 145,2 129,2
113,2 97,4 193,1 177,2 161,1 145,2 129,2 113,2 97,5 193,1 177,2 161,1 145,2 129,2 113,2 97,6
193,1 177,2 161,2 145,1 129,2 113,2 97,7 193,1 177,2 161,2 145,1 129,2 113,2 97,8 193,1 209,1
177,1 193,1 177,1 161,1 209,1 177,1 161,2 193,1 177,2 161,1 145,1 209,1 177,2 161,1 145,1 129,1
193,1 177,2 161,1 145,1 129,2 209,1 177,2 161,1 145,2 129,1 113,1 193,1 177,2 161,1 145,2 129,1
113,2 193,1 177,2 161,1 145,2 129,1 113,2 97,1 193,1 177,2 161,1 145,2 129,2 113,2 97,1 193,1
177,2 161,1 145,2 129,2 113,2 97,2 193,1 177,2 161,1 145,2 129,2 113,2 97,3 193,1 177,2 161,2
145,1 129,2 113,2 97,4 193,1 177,2 161,2 145,1 129,2 113,2 97,5 193,1 177,2 161,2 145,1 129,2
113,2 97,6 193,1 177,2 161,2 145,1 129,2 113,2 97,7 193,1 177,2 161,2 145,2 129,1 113,2 97,8
209,2 177,1 209,1 177,2 209,1 177,2 161,1 209,1 177,2 161,1 145,1 193,1 177,2 161,1 145,1 129,1
193,1 177,2 161,1 145,2 129,1 193,1 177,2 161,1 145,2 129,1 113,1 193,1 177,2 161,1 145,2 129,2
113,1 193,1 177,2 161,1 145,2 129,2 113,2 193,1 177,2 161,1 145,2 129,2 113,2 97,1 193,1 177,2
161,1 145,2 129,2 113,2 97,2 193,1 177,2 161,2 145,1 129,2 113,2 97,3 193,1 177,2 161,2 145,1
129,2 113,2 97,4 193,1 177,2 161,2 145,1 129,2 113,2 97,5 193,1 177,2 161,2 145,1 129,2 113,2
97,6 193,1 177,2 161,2 145,2 129,2 113,1 97,7 209,2 177,1 209,1 177,2 209,1 177,2 161,1 209,1
177,2 161,1 145,1 209,1 177,2 161,1 145,2 193,1 177,2 161,1 145,2 129,1 193,1 177,2 161,1 145,2
129,2 193,1 177,2 161,1 145,2 129,2 113,1 193,1 177,2 161,2 145,1 129,2 113,2 193,1 177,2 161,2
145,1 129,2 113,2 97,1 193,1 177,2 161,2 145,1 129,2 113,2 97,2 193,1 177,2 161,2 145,1 129,2
113,2 97,3 193,1 177,2 161,2 145,2 129,1 113,2 97,4 193,1 177,2 161,2 145,2 129,2 113,1 97,5
193,1 177,2 161,2 145,2 129,2 113,2 97,5 209,2 177,1 209,1 177,2 209,1 177,2 161,1 209,1 177,2
161,1 145,1 209,1 177,2 161,1 145,2 209,1 177,2 161,1 145,2 129,1 193,1 177,2 161,2 145,1 129,2
193,1 177,2 161,2 145,1 129,2 113,1 193,1 177,2 161,2 145,1 129,2 113,2 193,1 177,2 161,2 145,1
129,2 113,2 97,1 193,1 177,2 161,2 145,2 129,1 113,2 97,2 193,1 177,2 161,2 145,2 129,2 113,2
97,2 193,1 177,2 161,2 145,2 129,2 113,2 97,3 193,1 177,2 161,2 145,2 129,2 113,2 97,4 193,1
177,2 161,2 145,2 129,2 113,2 97,5 209,2 177,1 209,1 177,2 209,1 177,2 161,1 209,1 177,2 161,1
145,1 209,1 193,1 177,1 161,2 145,1 193,2 177,1 161,2 145,1 129,1 209,1 193,1 177,1 161,2 145,1
129,2 193,2 177,1 161,2 145,1 129,2 113,1 193,2 177,1 161,2 145,2 129,1 113,2 193,1 177,2 161,2
145,2 129,2 113,2 193,2 177,1 161,2 145,2 129,2 113,2 97,1 193,1 177,2 161,2 145,2 129,2 113,2
97,2 193,1 177,2 161,2 145,2 129,2 113,2 97,3 193,1 177,2 161,2 145,2 129,2 113,2 97,4 209,2
193,1 209,1 193,1 177,1 209,1 193,1 177,1 161,1 209,1 193,1 177,1 161,2 209,1 193,1 177,1 161,2
145,1 209,1 193,1 177,1 161,2 145,1 129,1 193,2 177,1 161,2 145,2 129,1 193,2 177,1 161,2 145,2
129,2 193,2 177,1 161,2 145,2 129,2 113,1 193,2 177,1 161,2 145,2 129,2 113,2 193,2 177,1 161,2
145,2 129,2 113,2 97,1 193,2 177,1 161,2 145,2 129,2 113,2 97,2 193,1 177,2 161,2 145,2 129,2
113,2 97,3 193,1 177,2 161,2 145,2 129,2 113,2 97,4 481,1 321,1 481,1 129,1 289,1 481,1 129,1
225,1 273,1 257,1 145,1 193,1 209,1 177,1 33,1 145,1 193,2 161,1 97,1 17,1 145,1 177,2 161,1
113,1 17,2 145,1 177,2 145,1 113,1 65,1 17,1 1,1 145,1 161,2 145,1 113,1 81,1 17,2 1,1 145,1
161,2 145,1 129,1 81,1 33,1 17,1 1,2 145,1 161,2 145,1 129,1 97,1 49,1 17,1 1,3 145,1 161,1
145,2 113,1 97,1 65,1 17,2 1,3 145,3 129,1 113,1 97,1 65,1 33,1 17,1 1,4 145,3 129,1 113,1 97,1
81,1 49,1 17,1 1,5 145,3 129,1 113,1 97,1 81,1 49,1 17,2 1,5 145,3 129,1 113,1 97,1 81,1 65,1
33,1 17,1 1,6 129,1 145,1 129,2 113,1 97,1 81,1 65,1 33,1 17,1 1,7 129,4 113,1 97,1 81,1 65,1
49,1 17,2 1,7 129,4 113,1 97,1 81,1 65,1 49,1 17,2 1,8 225,1 209,1 193,1 209,1 193,1 177,1 209,1
193,1 177,1 161,1 209,1 193,1 177,1 161,2 209,1 193,1 177,2 161,1 145,1 209,1 193,1 177,2 161,1
145,2 209,1 193,1 177,2 161,1 145,2 129,1 193,2 177,2 161,1 145,2 129,2 193,2 177,2 161,1 145,2
129,2 113,1 193,2 177,2 161,1 145,2 129,2 113,2 193,2 177,2 161,1 145,2 129,2 113,2 97,1 193,2
177,2 161,1 145,2 129,2 113,2 97,2 193,2 177,2 161,1 145,2 129,2 113,2 97,3 481,1 401,1 481,1
193,1 385,1 481,1 177,1 289,1 385,1 369,1 177,1 241,1 273,1 257,2 177,1 209,1 225,2 193,1 129,1
177,1 209,2 193,1 177,1 129,1 17,1 161,1 193,2 177,1 161,1 129,1 49,1 17,1 161,1 193,2 177,1
161,1 129,1 81,1 17,1 1,1 161,1 177,2 161,1 145,1 129,1 97,1 33,1 17,1 1,1 161,1 177,2 161,1
145,1 129,1 97,1 49,1 17,1 1,2 161,4 145,1 129,1 97,1 65,1 17,2 1,2 161,3 145,2 129,1 97,1 65,1
33,1 17,1 1,3 161,3 145,2 129,1 97,1 81,1 33,1 17,1 1,4 145,1 161,2 145,1 129,1 113,1 97,1 81,1
49,1 17,2 1,4 145,4 129,1 113,1 97,1 81,1 49,1 17,2 1,5 145,4 129,1 113,1 97,1 81,1 65,1 33,1
17,1 1,6 145,3 129,2 113,1 97,1 81,1 65,1 33,1 17,1 1,7 145,3 129,2 113,1 97,1 81,1 65,1 49,1
17,2 1,7 145,3 129,2 113,1 97,1 81,1 65,1 49,1 17,2 1,8 241,1 225,1 193,1 209,1 193,2 209,1
193,1 177,2 209,1 193,1 177,2 161,1 209,1 193,1 177,2 161,1 145,1 209,1 193,1 177,2 161,1 145,2
209,1 193,1 177,2 161,1 145,2 129,1 209,1 193,1 177,2 161,1 145,2 129,2 193,2 177,2 161,1 145,2
129,2 113,1 193,2 177,2 161,1 145,2 129,2 113,2 193,2 177,2 161,1 145,2 129,2 113,3 193,2 177,2
161,2 145,2 129,2 113,2 97,1 193,2 177,2 161,2 145,2 129,2 113,2 97,2 481,1 433,1 481,1 225,1
417,1 481,1 209,1 353,1 417,2 209,1 289,1 337,3 193,1 241,1 273,1 257,2 241,1 193,1 225,1 241,1
225,2 193,1 145,1 193,1 209,1 225,1 209,1 193,1 177,1 145,1 49,1 177,1 209,2 193,2 177,1 145,1
81,1 17,1 177,1 193,3 177,1 161,1 129,1 97,1 17,2 177,1 193,2 177,2 161,1 129,1 97,1 49,1 17,1
1,1 177,4 161,1 145,1 129,1 97,1 65,1 17,1 1,2 161,1 177,2 161,2 145,1 129,1 97,1 65,1 17,2 1,2
161,1 177,2 161,2 145,1 129,1 97,1 81,1 33,1 17,1 1,3 161,4 145,2 129,1 97,1 81,1 49,1 17,1 1,4
161,4 145,1 129,2 97,1 81,1 49,1 17,2 1,4 161,3 145,2 129,1 113,1 97,1 81,1 65,1 33,1 17,1 1,5
161,3 145,2 129,1 113,1 97,1 81,1 65,1 33,1 17,1 1,6 145,4 129,2 113,1 97,1 81,1 65,1 33,1 17,1
1,7 145,4 129,2 113,1 97,1 81,1 65,1 49,1 17,2 1,7 481,1 337,1 225,1 289,1 209,2 257,1 209,2
193,1 241,1 209,1 193,1 177,2 241,1 209,1 193,1 177,2 161,1 225,1 209,1 193,1 177,2 161,1 145,1
225,1 209,1 193,1 177,2 161,1 145,2 225,1 209,1 193,1 177,2 161,1 145,2 129,1 225,1 209,1 193,1
177,2 161,1 145,2 129,2 209,1 193,2 177,2 161,1 145,2 129,2 113,1 209,1 193,2 177,2 161,1 145,2
129,2 113,2 209,1 193,2 177,2 161,1 145,2 129,2 113,2 97,1 209,1 193,2 177,2 161,1 145,2 129,3
113,2 97,1 1,210 -1,1 1,42 -1,1 1,22 -1,1 1,20 -1,1 1,19 -1,1 1,18 -1,1 1,16 -1,1 1,15 -1,1 1,14
-1,1 1,13 -1,1 1,114 97,5 113,1 97,2 113,1 129,1 97,2 113,1 129,2 97,2 113,1 129,3 113,2 129,5
113,2 129,6 113,2 129,7 113,2 129,8 113,2 129,9 113,2 129,10 113,2 129,11 113,2 129,12 113,1
129,14 113,1 129,15 -129,1 129,16 -129,1 129,17 -129,1 129,18 -129,1 129,19 -129,1 129,20 -129,1
129,21 -129,1 129,22 -129,1 129,21 -145,1 129,19 -129,1 129,18 -145,1 129,17 -161,1 129,16
-161,1 129,15 -145,1 129,14 -161,1 129,13 161,1 129,12 161,1 129,97 97,5 113,1 97,2 113,1 129,1
97,2 113,1 129,2 97,2 113,1 129,3 97,2 113,1 129,4 97,2 129,6 97,2 129,7 97,2 129,8 97,2 129,9
97,1 113,1 129,10 -129,1 113,1 129,11 -129,1 113,1 129,12 -129,2 129,13 -129,2 129,14 -129,2
129,15 -129,2 129,16 -129,2 129,17 -129,2 129,18 -129,2 129,19 -129,1 129,21 -145,1 145,1 129,21
-145,1 145,1 129,20 -161,1 129,20 -161,1 129,19 -161,1 129,18 -161,1 129,16 -177,1 129,15 177,1
129,14 177,1 129,13 161,1 129,12 161,1 129,11 145,1 129,10 145,1 129,80 97,2 81,1 97,1 81,1
113,1 97,1 81,1 113,1 129,1 97,1 81,1 113,1 129,2 97,1 81,1 113,1 129,3 97,1 -113,1 113,1 129,4
81,1 -113,1 113,1 129,5 -129,1 -113,1 129,7 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,2
129,11 -129,2 129,12 -129,2 129,13 -129,2 129,14 -129,2 129,15 -129,1 -145,1 129,16 -129,1
-145,1 129,17 -145,2 129,18 -145,2 129,19 -145,2 129,20 -145,1 145,1 129,21 -161,1 145,1 129,21
-161,1 145,1 129,20 -161,1 145,1 129,18 -161,1 145,1 129,17 -161,1 145,1 129,16 -177,1 145,1
129,15 177,1 129,15 177,1 129,14 161,1 129,13 161,1 129,12 161,1 129,11 145,1 129,10 145,1 129,9
145,1 129,62 81,5 97,1 81,1 -113,1 113,1 129,1 81,1 -113,1 113,1 129,2 81,1 -113,1 113,1 129,3
-129,1 -113,1 113,1 129,4 -129,1 -113,1 113,1 129,5 -129,1 -113,1 113,1 129,6 -129,1 -113,1
129,8 -129,2 129,9 -129,2 129,10 -129,2 129,11 -129,2 129,12 -129,2 129,13 -129,2 129,14 -129,1
-145,1 129,15 -129,1 -145,1 129,16 -129,1 -145,1 129,17 -145,2 129,18 -145,2 129,19 -145,1 145,1
129,20 -145,1 145,1 129,21 -145,1 145,1 129,21 -161,1 145,1 129,20 -161,1 145,1 129,19 -161,1
145,1 129,18 177,1 145,1 129,17 177,1 145,1 129,15 161,1 129,15 161,1 129,14 161,1 129,13 161,1
129,12 145,1 129,11 145,1 129,11 145,1 129,10 145,1 129,62 81,2 -129,1 81,1 -113,1 97,1 -129,1
-113,1 97,1 129,1 -129,1 -113,1 113,1 129,2 -129,1 -113,1 113,1 129,3 -129,1 -113,1 113,1 129,4
-129,1 -113,1 113,1 129,5 -129,1 -113,1 113,1 129,6 -129,1 -113,1 129,8 -129,1 -113,1 129,9
-129,2 129,10 -129,2 129,11 -129,2 129,12 -129,2 129,13 -129,1 -145,1 129,14 -129,1 -145,1
129,15 -129,1 -145,1 129,16 -129,1 -145,1 129,17 -145,2 129,18 -145,1 145,1 129,19 -145,1 145,1
129,20 -145,1 145,1 129,21 -145,1 145,1 129,22 -161,1 145,1 129,21 161,1 145,1 129,19 161,1
145,1 129,18 161,1 145,1 129,17 161,1 145,1 129,16 161,1 145,1 129,15 161,1 129,15 161,1 129,14
161,1 129,13 145,1 129,12 145,1 129,11 145,1 129,10 145,1 129,61 81,2 -129,2 -113,1 97,1 -129,1
-113,1 97,1 129,1 -129,1 -113,1 97,1 129,2 -129,1 -113,1 113,1 129,3 -129,1 -113,1 113,1 129,4
-129,1 -113,1 113,1 129,5 -129,1 -113,1 113,1 129,6 -129,1 -113,1 129,8 -129,2 129,9 -129,2
129,10 -129,2 129,11 -129,2 129,12 -129,2 129,13 -129,2 129,14 -129,1 -145,1 129,15 -129,1
-145,1 129,16 -129,1 -145,1 129,17 -145,1 145,1 129,18 -145,1 145,1 129,19 -145,1 145,1 129,20
-145,1 145,1 129,21 161,1 145,1 129,22 161,1 145,1 129,21 161,1 145,1 129,20 161,1 145,1 129,19
161,1 145,1 129,17 161,1 145,1 129,16 161,1 129,16 161,1 129,15 161,1 129,14 145,1 129,13 145,1
129,12 145,1 129,11 145,1 129,11 145,1 129,58 -129,4 -113,1 97,1 -129,1 -113,1 97,1 129,1 -129,1
-113,1 97,1 129,2 -129,1 -113,1 113,1 129,3 -129,1 -113,1 113,1 129,4 -129,1 -113,1 113,1 129,5
-129,1 -113,1 113,1 129,6 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,2 129,11 -129,2 129,12
-129,2 129,13 -129,2 129,14 -129,2 129,15 -129,1 -145,1 129,16 -129,1 145,1 129,17 -145,1 145,1
129,18 -145,1 145,1 129,19 161,1 145,1 129,20 161,1 145,1 129,21 161,1 145,1 129,22 161,1 145,1
129,22 161,1 145,1 129,20 161,1 145,1 129,19 161,1 145,1 129,18 161,1 145,1 129,17 145,1 129,17
145,1 129,16 145,1 129,15 145,1 129,14 145,1 129,13 145,1 129,12 145,1 129,11 145,1 129,54
-129,4 -113,1 -129,2 -113,1 97,1 129,1 -129,1 -113,1 97,1 129,2 -129,1 -113,1 97,1 129,3 -129,1
-113,1 113,1 129,4 -129,1 -113,1 113,1 129,5 -129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2
129,10 -129,2 129,11 -129,2 129,12 -129,2 129,13 -129,2 129,14 -129,2 129,15 -129,1 145,1 129,16
-129,1 145,1 129,17 -129,1 145,1 129,18 161,1 145,1 129,19 145,2 129,20 145,2 129,21 145,2
129,22 145,2 129,22 145,2 129,21 145,2 129,19 145,2 129,18 145,1 129,18 145,1 129,17 145,1
129,16 145,1 129,15 145,1 129,14 145,1 129,13 145,1 129,12 145,1 129,62 -129,4 -113,1 -129,2
-113,1 -129,1 129,1 -129,1 -113,1 -129,1 129,2 -129,1 -113,1 -129,1 129,3 -129,1 -113,1 113,1
129,4 -129,2 113,1 129,5 -129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,2 129,11
-129,2 129,12 -129,2 129,13 -129,1 145,1 129,14 -129,1 145,1 129,15 -129,1 145,1 129,16 161,1
145,1 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2 129,21 145,2 129,22 145,2 129,22 145,2
129,21 145,2 129,20 145,1 129,20 145,1 129,19 145,1 129,17 145,1 129,16 145,1 129,15 145,1
129,14 145,1 129,13 145,1 129,69 -129,7 -113,1 -129,1 129,1 -129,1 -113,1 -129,1 129,2 -129,1
-113,1 -129,1 129,3 -129,2 113,1 129,4 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2 129,9
-129,2 129,10 -129,2 129,11 -129,2 129,12 -129,1 145,1 129,13 -129,1 145,1 129,14 -129,1 145,1
129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2 129,21 145,2
129,22 145,2 129,23 145,1 129,23 145,1 129,21 145,1 129,20 145,1 129,19 145,1 129,18 145,1
129,17 145,1 129,16 145,1 129,15 145,1 129,14 145,1 129,71 -129,7 -113,1 -129,1 129,1 -129,1
-113,1 -129,1 129,2 -129,3 129,3 -129,3 129,4 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2
129,9 -129,2 129,10 -129,2 129,11 -129,1 145,1 129,12 -129,1 145,1 129,13 -129,1 145,1 129,14
145,2 129,15 145,1 129,17 145,1 129,18 145,1 129,19 145,1 129,20 145,1 129,21 145,1 129,22 145,1
129,23 145,1 129,24 145,1 129,23 145,1 129,22 145,1 129,21 145,1 129,19 145,1 129,18 145,1
129,17 145,1 129,16 145,1 129,15 145,1 129,14 145,1 129,63 -129,7 -113,1 -129,1 129,1 -129,3
129,2 -129,3 129,3 -129,3 129,4 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2
129,10 -129,2 129,11 -129,1 145,1 129,12 -129,1 145,1 129,13 145,1 129,15 145,1 129,16 145,1
129,17 145,1 129,18 145,1 129,19 145,1 129,20 145,1 129,21 145,1 129,22 145,1 129,23 145,1
129,24 145,1 129,23 145,1 129,22 145,1 129,21 145,1 129,20 145,1 129,19 145,1 129,18 145,1
129,17 145,1 129,86 -129,9 129,1 -129,3 129,2 -129,3 129,3 -129,3 129,4 -129,2 129,6 -129,2
129,7 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,1 145,1 129,11 -129,1 145,1 129,12 145,2
129,13 145,1 129,15 145,1 129,16 145,1 129,17 145,1 129,18 145,1 129,19 145,1 129,20 145,1
129,21 145,1 129,22 145,1 129,23 145,1 129,24 145,1 129,24 145,1 129,23 145,1 129,21 145,1
129,20 145,1 129,19 145,1 129,18 145,1 129,17 145,1 129,74 -129,9 129,1 -129,3 129,2 -129,3
129,3 -129,3 129,4 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,1
145,1 129,11 145,2 129,12 145,2 129,13 145,1 129,15 145,1 129,16 145,1 129,17 145,1 129,18 145,1
129,19 145,1 129,20 145,1 129,21 145,1 129,22 145,1 129,23 145,1 129,24 145,1 129,24 145,1
129,23 145,1 129,22 145,1 129,21 145,1 129,20 145,1 129,18 145,1 129,17 145,1 129,64 -129,9
129,1 -129,3 129,2 -129,3 129,3 -129,3 129,4 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2 129,9
-129,1 145,1 129,10 -129,1 145,1 129,11 145,2 129,12 145,2 129,13 145,1 129,15 145,1 129,16
145,1 129,17 145,1 129,18 145,1 129,19 145,1 129,20 145,1 129,21 145,1 129,22 145,1 129,23 145,1
129,24 145,1 129,25 145,1 129,24 145,1 129,22 145,1 129,21 145,1 129,20 145,1 129,19 145,1
129,18 145,1 129,50 -129,9 129,1 -129,3 129,2 -129,3 129,3 -129,2 145,1 129,4 -129,2 129,6
-129,2 129,7 -129,2 129,8 -129,2 129,9 -129,1 145,1 129,10 145,2 129,11 145,2 129,12 145,2
129,13 145,1 129,15 145,1 129,16 145,1 129,17 145,1 129,18 145,1 129,19 145,1 129,20 145,1
129,21 145,1 129,22 145,1 129,23 145,1 129,24 145,1 129,25 145,1 129,24 145,1 129,23 145,1
129,22 145,1 129,20 145,1 129,19 145,1 129,18 145,1 129,50 -129,7 -145,1 -129,1 129,1 -129,3
129,2 -129,3 129,3 -129,2 145,1 129,4 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,1 145,1 129,9
161,1 145,1 129,10 145,2 129,11 145,2 129,12 145,2 129,13 145,2 129,14 145,1 129,16 145,1 129,17
145,1 129,18 145,1 129,19 145,1 129,20 145,1 129,21 145,1 129,22 145,1 129,23 145,1 129,24 145,1
129,25 145,1 129,24 145,1 129,23 145,1 129,22 145,1 129,21 145,1 129,20 145,1 129,19 145,1
129,18 145,1 129,17 -129,7 -145,1 -129,1 129,1 -129,1 -145,1 -129,1 129,2 -129,1 -145,1 -129,1
129,3 -129,2 145,1 129,4 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,1 145,1 129,9 161,1 145,1
129,10 145,2 129,11 145,2 129,12 145,2 129,13 145,2 129,14 145,2 129,15 145,2 129,16 145,2
129,17 145,2 129,18 145,2 129,19 145,1 129,21 145,2 129,21 145,2 129,22 145,1 129,24 145,1
129,25 145,1 129,25 145,1 129,24 145,1 129,23 145,1 129,21 145,1 129,20 145,1 129,19 145,1
129,18 -129,4 -145,1 -129,2 -145,1 -129,1 129,1 -129,1 -145,1 -129,1 129,2 -129,1 -145,1 -129,1
129,3 -129,1 -145,1 145,1 129,4 -129,2 145,1 129,5 -129,2 129,7 -129,2 129,8 -129,1 145,1 129,9
161,1 145,1 129,10 145,2 129,11 145,2 129,12 145,2 129,13 145,2 129,14 145,2 129,15 145,2 129,16
145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2 129,21 145,2 129,22 145,2 129,23 145,2
129,24 145,2 129,24 145,1 129,24 145,1 129,23 145,1 129,22 145,1 129,21 145,1 129,20 145,1
129,19 -129,4 -145,1 -129,2 -145,1 -129,1 129,1 -129,1 -145,1 -129,1 129,2 -129,1 -145,1 -129,1
129,3 -129,1 -145,1 145,1 129,4 -129,1 -145,1 145,1 129,5 -129,1 -145,1 129,7 -129,1 161,1 129,8
161,1 145,1 129,9 161,1 145,1 129,10 145,2 129,11 145,2 129,12 145,2 129,13 145,2 129,14 145,2
129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2 129,21 145,2
129,22 145,2 129,23 145,2 129,24 145,2 129,25 145,2 129,24 145,2 129,23 145,1 129,22 145,1
129,21 145,1 129,20 -129,4 -145,1 -129,2 -161,1 -129,1 145,1 -129,1 -145,1 -129,1 129,2 -129,1
-145,1 -129,1 129,3 -129,1 -145,1 145,1 129,4 -129,1 -145,1 145,1 129,5 -129,1 -145,1 145,1
129,6 -129,1 161,1 129,8 161,2 129,9 161,1 145,1 129,10 145,2 129,11 145,2 129,12 145,2 129,13
145,2 129,14 145,2 129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2
129,21 145,2 129,22 145,2 129,23 145,2 129,24 145,2 129,25 145,2 129,24 145,2 129,23 145,2
129,22 145,2 129,21 -129,2 -145,1 -129,1 -145,1 -129,2 -161,1 -129,1 145,1 -129,1 -145,1 -129,1
129,2 -129,1 -145,1 -129,1 129,3 -129,1 -145,1 161,1 129,4 -129,1 -145,1 145,1 129,5 -129,1
-145,1 145,1 129,6 -129,1 161,1 145,1 129,7 161,2 129,9 161,1 145,1 129,10 161,1 145,1 129,11
145,2 129,12 145,2 129,13 145,2 129,14 145,2 129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2
129,19 145,2 129,20 145,2 129,21 145,2 129,22 145,2 129,23 145,2 129,24 145,2 129,25 145,2
129,25 145,2 129,24 145,2 129,22 145,2 129,21 -129,2 -145,1 -129,1 -161,1 -129,1 -145,1 -161,1
-129,2 -145,1 -161,1 -129,1 145,1 129,1 -129,1 -145,1 -129,1 129,3 -129,1 -145,1 161,1 129,4
-129,1 -145,1 145,1 129,5 -129,1 -145,1 145,1 129,6 177,1 161,1 145,1 129,7 161,2 145,1 129,8
161,1 145,2 129,9 161,1 145,1 129,11 145,2 129,12 145,2 129,13 145,2 129,14 145,2 129,15 145,2
129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2 129,21 145,2 129,22 145,2
129,23 145,2 129,24 145,2 129,25 145,2 129,25 145,2 129,24 145,2 129,23 -129,2 -145,2 -161,1
-129,1 -145,1 -161,1 -129,2 -145,1 -161,1 -129,1 145,1 129,1 -145,2 -129,1 145,1 129,2 -145,2
161,1 129,4 -145,2 145,1 129,5 -145,1 177,1 145,1 129,6 177,1 161,1 145,1 129,7 161,2 145,1
129,8 161,2 145,1 129,9 161,1 145,2 129,10 145,2 129,12 145,2 129,13 145,2 129,14 145,2 129,15
145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2 129,21 145,2 129,22 145,2
129,23 145,2 129,24 145,2 129,25 145,2 129,26 145,2 129,25 145,2 129,24 -129,2 -145,2 -161,1
-129,1 -145,1 -161,1 -129,2 -145,1 -161,1 -145,1 145,1 129,1 -145,1 -161,1 -129,1 145,1 129,2
-145,2 161,1 145,1 129,3 -145,2 161,1 129,5 -145,1 177,1 145,1 129,6 177,1 161,1 145,1 129,7
161,2 145,1 129,8 161,2 145,1 129,9 161,1 145,2 129,10 161,1 145,2 129,11 145,3 129,12 145,2
129,14 145,2 129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2
129,21 145,2 129,22 145,2 129,23 145,2 129,24 145,2 129,25 145,2 129,26 145,2 129,25 -129,1
-145,1 -161,1 -145,1 -177,1 -129,1 -145,1 -177,1 -145,1 -129,1 -145,1 -161,1 -145,1 161,1 129,1
-145,1 -161,1 -145,1 145,1 129,2 -145,1 -161,1 161,1 145,1 129,3 -145,2 161,1 145,1 129,4 -145,1
177,1 145,1 129,6 177,1 161,1 145,1 129,7 161,2 145,1 129,8 161,2 145,1 129,9 161,2 145,1 129,10
161,1 145,2 129,11 161,1 145,2 129,12 145,3 129,13 145,3 129,14 145,3 129,15 145,3 129,16 145,3
129,17 145,3 129,18 145,3 129,19 145,2 129,21 145,2 129,22 145,2 129,23 145,2 129,24 145,2
129,25 145,2 129,26 145,2 129,26 -129,1 -145,1 -161,2 -177,1 -145,1 -161,1 -177,1 -145,1 -129,1
-161,2 -145,1 161,1 129,1 -145,1 -161,1 -145,1 145,1 129,2 -145,1 -161,1 161,1 145,1 129,3
-145,1 -161,1 161,1 145,1 129,4 -145,1 177,1 161,1 145,1 129,5 177,1 161,1 145,2 129,6 177,1
161,1 145,1 129,8 161,2 145,1 129,9 161,2 145,1 129,10 161,2 145,1 129,11 161,1 145,2 129,12
161,1 145,2 129,13 161,1 145,2 129,14 145,3 129,15 145,3 129,16 145,3 129,17 145,3 129,18 145,3
129,19 145,3 129,20 145,3 129,21 145,3 129,22 145,3 129,23 145,3 129,24 145,3 129,25 -145,2
-161,2 -177,1 -145,1 -161,1 -177,1 -145,1 -129,1 -161,2 -145,1 161,1 145,1 -161,2 -145,1 161,1
145,1 129,1 -145,1 -161,1 177,1 145,1 129,3 -145,1 -161,1 161,1 145,1 129,4 -145,1 177,1 161,1
145,1 129,5 177,2 161,1 145,1 129,6 177,1 161,1 145,2 129,7 161,2 145,2 129,8 161,2 145,1 129,10
161,2 145,1 129,11 161,2 145,1 129,12 161,1 145,2 129,13 161,1 145,2 129,14 161,1 145,2 129,15
161,1 145,2 129,16 145,3 129,17 145,3 129,18 145,3 129,19 145,3 129,20 145,3 129,21 145,3 129,22
145,3 129,23 145,3 129,24 145,3 129,25 -145,1 -161,1 -177,1 -161,1 -177,1 -145,1 -161,1 -177,1
-145,1 -129,1 -161,1 -177,1 -145,1 161,1 145,1 -161,2 -145,1 161,1 145,1 129,1 -161,2 177,1
161,1 145,1 129,2 -161,2 161,1 145,1 129,4 193,1 177,1 161,1 145,1 129,5 177,2 161,1 145,1 129,6
177,1 161,2 145,1 129,7 161,2 145,2 129,8 161,2 145,2 129,9 161,2 145,2 129,10 161,2 145,1
129,12 161,2 145,1 129,13 161,2 145,1 129,14 161,1 145,2 129,15 161,1 145,2 129,16 161,1 145,2
129,17 161,1 145,2 129,18 145,3 129,19 145,3 129,20 145,3 129,21 161,1 145,2 129,22 145,3 129,23
145,3 129,24 -145,1 -161,1 -177,3 -145,1 -161,1 -177,1 -145,1 -129,1 -161,1 -177,1 -161,1 161,1
145,1 -161,2 -145,1 161,1 145,1 129,1 -161,2 177,1 161,1 145,1 129,2 -161,1 193,1 161,1 145,2
129,3 193,1 177,1 161,1 145,1 129,5 177,2 161,1 145,1 129,6 177,1 161,2 145,1 129,7 161,2 145,2
129,8 161,2 145,2 129,9 161,2 145,2 129,10 161,2 145,2 129,11 161,2 145,2 129,12 161,2 145,2
129,13 161,2 145,1 129,15 161,1 145,2 129,16 161,1 145,2 129,17 161,1 145,2 129,18 161,1 145,2
129,19 161,1 145,2 129,20 161,1 145,2 129,21 161,1 145,2 129,22 161,1 145,2 129,23 161,1 145,2
129,24 -161,2 -177,2 -193,1 -145,1 -177,1 -193,1 -161,1 -145,1 -161,1 -177,1 -161,1 177,1 145,1
-161,1 -177,1 193,1 161,1 145,1 129,1 -161,2 177,1 161,1 145,1 129,2 -161,1 193,1 177,1 161,1
145,1 129,3 193,1 177,1 161,1 145,2 129,4 177,2 161,1 145,2 129,5 177,2 161,1 145,1 129,7 177,1
161,2 145,1 129,8 161,2 145,2 129,9 161,2 145,2 129,10 161,2 145,2 129,11 161,2 145,2 129,12
161,2 145,2 129,13 161,2 145,2 129,14 161,2 145,2 129,15 161,2 145,2 129,16 161,2 145,2 129,17
161,1 145,3 129,18 161,1 145,3 129,19 161,1 145,2 129,21 161,1 145,2 129,22 161,1 145,2 129,23
-161,1 -177,3 -193,1 -161,1 -177,1 -193,1 -161,1 -145,1 -177,2 -161,1 177,1 161,1 -161,1 -177,1
193,1 161,1 145,2 -161,2 177,1 161,1 145,1 129,2 -161,1 193,1 177,1 161,1 145,1 129,3 193,1
177,1 161,2 145,1 129,4 177,2 161,1 145,2 129,5 177,2 161,1 145,2 129,6 177,1 161,2 145,2 129,7
177,1 161,2 145,1 129,9 161,3 145,1 129,10 161,2 145,2 129,11 161,2 145,2 129,12 161,2 145,2
129,13 161,2 145,2 129,14 161,2 145,2 129,15 161,2 145,2 129,16 161,2 145,2 129,17 161,2 145,2
129,18 161,2 145,2 129,19 161,2 145,2 129,20 161,2 145,2 129,21 161,2 145,2 129,22 -161,1 -177,3
-193,1 -161,1 -177,1 -193,1 -161,1 -145,1 -177,2 -161,1 177,1 161,1 -161,1 -177,1 193,1 177,1
161,1 145,1 -161,1 -177,1 177,1 161,1 145,2 129,1 -161,1 193,1 177,1 161,1 145,1 129,3 193,2
177,1 161,1 145,1 129,4 177,2 161,2 145,1 129,5 177,2 161,1 145,2 129,6 177,2 161,1 145,2 129,7
177,1 161,2 145,2 129,8 161,3 145,2 129,9 161,3 145,1 129,11 161,2 145,2 129,12 161,2 145,2
129,13 161,2 145,2 129,14 161,2 145,2 129,15 161,2 145,2 129,16 161,2 145,2 129,17 161,2 145,2
129,18 161,2 145,2 129,19 161,2 145,2 129,20 161,2 145,2 129,21 -177,2 -193,3 -161,1 -177,1
-193,1 -161,1 -145,1 -177,2 -161,1 177,1 161,1 -177,2 193,1 177,1 161,1 145,1 -161,1 -177,1
177,1 161,2 145,1 129,1 -161,1 193,1 177,1 161,1 145,2 129,2 193,2 177,1 161,1 145,2 129,3 193,1
177,1 161,2 145,1 129,5 177,2 161,2 145,1 129,6 177,2 161,1 145,2 129,7 177,2 161,1 145,2 129,8
177,1 161,2 145,2 129,9 161,3 145,2 129,10 161,3 145,2 129,11 161,3 145,2 129,12 161,2 145,3
129,13 161,2 145,2 129,15 161,2 145,2 129,16 161,2 145,2 129,17 161,2 145,2 129,18 161,2 145,2
129,19 161,2 145,2 129,20 161,2 145,2 129,21 -177,1 -193,4 -161,1 -177,1 -193,1 -161,1 -145,1
-177,1 -193,1 -161,1 177,1 161,1 -177,2 193,1 177,1 161,1 145,1 -177,2 193,1 177,1 161,1 145,1
129,1 209,1 193,1 177,1 161,2 145,1 129,2 193,2 177,1 161,1 145,2 129,3 193,1 177,2 161,1 145,2
129,4 177,2 161,2 145,2 129,5 177,2 161,2 145,1 129,7 177,2 161,1 145,2 129,8 177,1 161,2 145,2
129,9 177,1 161,2 145,2 129,10 161,3 145,2 129,11 161,3 145,2 129,12 161,3 145,2 129,13 161,3
145,2 129,14 161,2 145,3 129,15 161,2 145,3 129,16 161,2 145,3 129,17 161,2 145,2 129,19 161,2
145,2 129,20 161,2 145,2 129,21 -177,1 -193,3 -209,1 -161,1 -193,2 -177,1 -161,1 -177,1 -193,1
-177,1 193,1 177,1 -177,2 209,1 177,1 161,1 145,1 -177,2 193,1 177,1 161,1 145,2 209,1 193,1
177,1 161,2 145,1 129,2 193,2 177,1 161,2 145,1 129,3 193,1 177,2 161,1 145,2 129,4 177,2 161,2
145,2 129,5 177,2 161,2 145,2 129,6 177,2 161,2 145,2 129,7 177,2 161,2 145,1 129,9 177,1 161,2
145,2 129,10 177,1 161,2 145,2 129,11 161,3 145,2 129,12 161,3 145,2 129,13 161,3 145,2 129,14
161,3 145,2 129,15 161,3 145,2 129,16 161,3 145,2 129,17 161,3 145,2 129,18 161,2 145,3 129,19
-193,3 -209,2 -177,1 -193,2 -177,1 209,1 -177,1 -193,1 -177,1 193,1 177,1 -177,2 209,1 177,1
161,2 -177,1 225,1 193,1 177,1 161,1 145,2 209,1 193,1 177,2 161,1 145,2 129,1 193,2 177,1 161,2
145,2 129,2 193,2 177,1 161,2 145,1 129,4 193,1 177,2 161,1 145,2 129,5 177,2 161,2 145,2 129,6
177,2 161,2 145,2 129,7 177,2 161,2 145,2 129,8 177,2 161,2 145,2 129,9 177,1 161,2 145,3 129,10
177,1 161,2 145,2 129,12 161,3 145,2 129,13 161,3 145,2 129,14 161,3 145,2 129,15 161,3 145,2
129,16 161,3 145,2 129,17 161,3 145,2 129,18 161,3 145,2 129,19 -193,1 -209,1 -193,1 -209,2
-177,1 -193,1 -209,1 -177,1 209,1 -193,2 -177,1 193,1 177,1 -177,1 -193,1 209,1 177,2 161,1
-177,1 209,1 193,1 177,1 161,2 145,1 209,1 193,2 177,1 161,1 145,2 129,1 193,2 177,2 161,1 145,2
129,2 193,2 177,1 161,2 145,2 129,3 193,1 177,2 161,2 145,2 129,4 177,3 161,1 145,2 129,6 177,2
161,2 145,2 129,7 177,2 161,2 145,2 129,8 177,2 161,2 145,2 129,9 177,2 161,2 145,2 129,10 177,1
161,3 145,2 129,11 177,1 161,2 145,3 129,12 161,3 145,3 129,13 161,3 145,3 129,14 161,3 145,2
129,16 161,3 145,2 129,17 161,3 145,2 129,18 161,3 145,2 129,19 -193,1 -209,4 -177,1 -193,1
-209,1 -177,1 209,1 -193,2 -177,1 193,1 177,1 -177,1 -193,1 209,1 193,1 177,1 161,1 -177,1 209,1
193,1 177,1 161,2 145,1 209,2 193,1 177,1 161,2 145,1 129,1 193,2 177,2 161,1 145,2 129,2 193,2
177,1 161,2 145,2 129,3 193,1 177,2 161,2 145,2 129,4 177,3 161,2 145,2 129,5 177,3 161,2 145,2
129,6 177,2 161,2 145,2 129,8 177,2 161,2 145,2 129,9 177,2 161,2 145,2 129,10 177,2 161,2 145,2
129,11 177,1 161,3 145,2 129,12 177,1 161,3 145,2 129,13 177,1 161,3 145,2 129,14 161,3 145,3
129,15 161,3 145,3 129,16 161,3 145,3 129,17 -209,5 -177,1 -193,1 -209,1 -177,1 209,1 -193,2
-177,1 193,1 177,1 -193,2 209,1 193,1 177,1 161,1 -177,1 209,1 193,1 177,2 161,1 145,1 209,2
193,1 177,1 161,2 145,2 209,1 193,1 177,2 161,2 145,1 129,2 193,2 177,2 161,1 145,2 129,3 193,2
177,1 161,2 145,2 129,4 193,1 177,2 161,2 145,2 129,5 177,3 161,2 145,2 129,6 177,3 161,2 145,2
129,7 177,2 161,2 145,3 129,8 177,2 161,2 145,3 129,9 177,2 161,2 145,2 129,11 177,2 161,2 145,2
129,12 177,2 161,2 145,2 129,13 177,1 161,3 145,2 129,14 177,1 161,3 145,2 129,15 161,4 145,2
129,16 161,4 145,2 129,17 -209,5 -177,1 -209,2 -177,1 209,1 -193,2 225,1 193,1 177,1 -193,2
209,1 193,1 177,1 161,1 241,1 209,1 193,2 177,1 161,1 145,1 209,2 193,1 177,2 161,1 145,2 209,1
193,2 177,1 161,2 145,2 129,1 193,2 177,2 161,2 145,2 129,2 193,2 177,2 161,2 145,2 129,3 193,1
177,2 161,2 145,2 129,5 193,1 177,2 161,2 145,2 129,6 177,3 161,2 145,2 129,7 177,3 161,2 145,2
129,8 177,2 161,3 145,2 129,9 177,2 161,2 145,3 129,10 177,2 161,2 145,3 129,11 177,2 161,2
145,3 129,12 177,2 161,2 145,2 129,14 177,1 161,3 145,2 129,15 177,1 161,3 145,2 129,16 -209,1
-225,1 -209,1 -225,1 -209,1 -177,1 -209,2 -193,1 209,1 -193,2 225,1 209,1 193,1 -193,2 209,1
193,1 177,1 161,1 225,2 193,2 177,1 161,2 209,2 193,1 177,2 161,2 145,1 209,1 193,2 177,2 161,1
145,2 129,1 193,2 177,2 161,2 145,2 129,2 193,2 177,2 161,2 145,2 129,3 193,2 177,2 161,2 145,2
129,4 193,1 177,2 161,2 145,3 129,5 177,3 161,2 145,2 129,7 177,3 161,2 145,2 129,8 177,3 161,2
145,2 129,9 177,2 161,3 145,2 129,10 177,2 161,3 145,2 129,11 177,2 161,2 145,3 129,12 177,2
161,2 145,3 129,13 177,2 161,2 145,3 129,14 -225,2 -209,1 -225,2 -193,1 -209,2 -193,1 225,1
-193,1 -209,1 225,1 209,1 193,1 -193,1 241,1 209,1 193,1 177,2 225,2 209,1 193,1 177,1 161,2
209,2 193,2 177,1 161,2 145,1 209,2 193,1 177,2 161,2 145,2 193,3 177,1 161,2 145,2 129,2 193,2
177,2 161,2 145,2 129,3 193,2 177,2 161,2 145,2 129,4 193,2 177,2 161,2 145,2 129,5 193,1 177,2
161,3 145,2 129,6 177,3 161,2 145,3 129,7 177,3 161,2 145,3 129,8 177,3 161,2 145,2 129,10 177,2
161,3 145,2 129,11 177,2 161,3 145,2 129,12 177,2 161,3 145,2 129,13 177,2 161,3 145,2 129,14
-225,2 -209,1 -225,2 -193,1 -209,2 -193,1 225,1 -209,2 225,1 209,1 193,1 -193,1 241,1 209,1
193,2 177,1 225,2 209,1 193,1 177,2 161,1 225,1 209,1 193,2 177,1 161,2 145,1 209,2 193,1 177,2
161,2 145,2 209,1 193,2 177,2 161,2 145,2 129,1 193,3 177,1 161,3 145,2 129,2 193,2 177,2 161,2
145,2 129,4 193,2 177,2 161,2 145,2 129,5 193,1 177,3 161,2 145,2 129,6 193,1 177,2 161,3 145,2
129,7 177,3 161,3 145,2 129,8 177,3 161,2 145,3 129,9 177,3 161,2 145,3 129,10 177,3 161,2 145,3
129,11 177,2 161,3 145,2 129,13 -225,5 -193,1 -209,2 -193,1 225,1 -209,2 225,1 209,1 193,1
-193,1 241,1 209,1 193,2 177,1 225,2 209,1 193,1 177,2 161,1 225,1 209,1 193,2 177,2 161,2 209,2
193,2 177,1 161,2 145,2 209,1 193,2 177,2 161,2 145,2 129,1 193,3 177,2 161,2 145,2 129,2 193,2
177,2 161,3 145,2 129,3 193,2 177,2 161,2 145,3 129,4 193,2 177,2 161,2 145,3 129,5 193,1 177,3
161,2 145,2 129,7 193,1 177,3 161,2 145,2 129,8 177,3 161,3 145,2 129,9 177,3 161,3 145,2 129,10
177,3 161,2 145,3 129,11 177,3 161,2 145,3 129,12 -225,5 -193,1 -209,1 -225,1 -193,1 225,1
-209,2 225,1 209,1 193,1 -209,1 241,1 225,1 209,1 193,1 177,1 225,2 209,1 193,2 177,1 161,1
225,1 209,2 193,1 177,2 161,2 209,2 193,2 177,2 161,2 145,1 209,2 193,1 177,2 161,2 145,2 129,1
209,1 193,2 177,2 161,2 145,2 129,2 193,3 177,2 161,2 145,2 129,3 193,2 177,3 161,2 145,2 129,4
193,2 177,2 161,3 145,2 129,5 193,2 177,2 161,2 145,3 129,6 193,1 177,3 161,2 145,3 129,7 193,1
177,3 161,2 145,2 129,9 177,3 161,3 145,2 129,10 177,3 161,3 145,2 129,11 -241,2 -225,3 -193,1
-225,2 -193,1 225,1 -209,2 225,1 209,1 193,1 -209,1 241,1 225,1 209,1 193,1 177,1 225,2 209,1
193,2 177,2 225,1 209,2 193,1 177,2 161,2 209,2 193,2 177,2 161,2 145,1 209,2 193,2 177,2 161,2
145,2 209,1 193,2 177,2 161,3 145,2 129,1 193,3 177,2 161,2 145,3 129,2 193,3 177,2 161,2 145,2
129,4 193,2 177,3 161,2 145,2 129,5 193,2 177,2 161,3 145,2 129,6 193,2 177,2 161,3 145,2 129,7
193,1 177,3 161,2 145,3 129,8 177,4 161,2 145,3 129,9 177,4 161,2 145,3 129,10 -241,2 -225,3
-209,1 -225,2 -209,1 225,1 -209,2 241,1 209,2 257,1 241,1 225,1 209,1 193,2 241,1 225,1 209,2
193,1 177,2 225,2 209,1 193,2 177,2 161,1 209,3 193,1 177,2 161,2 145,1 209,2 193,2 177,2 161,2
145,2 209,2 193,2 177,2 161,2 145,2 129,1 209,1 193,2 177,2 161,3 145,2 129,2 193,3 177,2 161,2
145,3 129,3 193,3 177,2 161,2 145,3 129,4 193,2 177,3 161,2 145,2 129,6 193,2 177,2 161,3 145,2
129,7 193,2 177,2 161,3 145,2 129,8 193,1 177,3 161,3 145,2 129,9 -241,2 -225,1 -241,1 -225,1
-209,1 -225,2 -209,1 225,1 -209,1 -225,1 241,1 225,1 209,1 257,1 241,1 225,1 209,1 193,2 241,1
225,1 209,2 193,2 177,1 225,2 209,1 193,2 177,2 161,1 225,1 209,2 193,2 177,2 161,2 209,2 193,2
177,2 161,2 145,2 209,2 193,2 177,2 161,2 145,2 129,1 209,1 193,3 177,2 161,2 145,2 129,2 193,3
177,3 161,2 145,2 129,3 193,3 177,2 161,3 145,2 129,4 193,3 177,2 161,2 145,3 129,5 193,2 177,3
161,2 145,3 129,6 193,2 177,3 161,2 145,3 129,7 -241,2 -225,1 -241,1 -225,1 -209,1 -225,2 257,1
225,1 -225,1 273,1 241,1 225,1 209,1 257,1 241,1 225,1 209,2 193,1 241,1 225,2 209,1 193,2 177,1
225,2 209,2 193,1 177,2 161,1 225,1 209,2 193,2 177,2 161,2 209,3 193,2 177,2 161,2 145,1 209,2
193,2 177,2 161,3 145,2 209,2 193,2 177,2 161,2 145,3 129,1 209,1 193,3 177,2 161,2 145,3 129,2
193,3 177,3 161,2 145,2 129,4 193,3 177,2 161,3 145,2 129,5 193,3 177,2 161,3 145,2 129,6 193,2
177,3 161,3 145,2 129,7 -257,1 -241,4 -209,1 -225,2 257,1 241,1 -225,1 257,1 241,1 225,1 209,1
257,1 241,1 225,1 209,2 193,1 241,1 225,2 209,1 193,2 177,1 225,2 209,2 193,2 177,2 225,1 209,2
193,2 177,2 161,2 209,3 193,2 177,2 161,2 145,1 209,2 193,3 177,2 161,2 145,2 209,2 193,2 177,2
161,3 145,2 129,1 209,1 193,3 177,2 161,3 145,2 129,2 193,3 177,3 161,2 145,3 129,3 193,3 177,3
161,2 145,3 129,4 193,3 177,3 161,2 145,2 129,6 -257,1 -241,4 -209,1 -225,2 257,1 241,1 -225,1
257,1 241,1 225,1 209,1 257,1 241,1 225,2 209,1 193,1 241,1 225,2 209,2 193,1 177,1 225,2 209,2
193,2 177,2 225,2 209,2 193,2 177,2 161,1 225,1 209,2 193,2 177,2 161,3 209,3 193,2 177,2 161,2
145,2 209,2 193,3 177,2 161,2 145,3 209,2 193,2 177,3 161,2 145,2 129,2 209,1 193,3 177,2 161,3
145,2 129,3 193,4 177,2 161,3 145,2 129,4 193,3 177,3 161,2 145,3 129,5 -257,2 -241,3 -209,1
-241,2 257,1 241,1 -225,1 257,1 241,1 225,1 209,1 257,1 241,1 225,2 209,1 193,1 241,2 225,1
209,2 193,2 225,3 209,1 193,2 177,2 225,2 209,2 193,2 177,2 161,1 225,1 209,2 193,3 177,2 161,2
209,3 193,2 177,3 161,2 145,1 209,3 193,2 177,2 161,3 145,2 209,2 193,3 177,2 161,2 145,3 129,1
209,2 193,2 177,3 161,2 145,3 129,2 209,1 193,3 177,3 161,2 145,2 129,4 -257,2 -241,3 -225,1
-241,2 257,1 241,1 -225,1 257,1 241,1 225,2 257,1 241,2 225,1 209,2 241,2 225,1 209,2 193,2
241,1 225,2 209,2 193,2 177,1 225,2 209,2 193,2 177,3 225,2 209,2 193,2 177,2 161,2 225,1 209,2
193,3 177,2 161,2 145,1 209,3 193,2 177,3 161,2 145,2 209,2 193,3 177,2 161,3 145,2 129,1 209,2
193,3 177,2 161,3 145,2 129,2 209,2 193,2 177,3 161,2 145,3 129,3 -273,1 -257,1 -241,1 -257,1
-241,1 -225,1 -241,2 257,1 241,1 -225,1 257,1 241,1 225,2 257,1 241,2 225,1 209,2 241,2 225,2
209,2 193,1 241,1 225,2 209,2 193,2 177,1 225,3 209,2 193,2 177,2 225,2 209,2 193,2 177,3 161,1
225,1 209,3 193,2 177,2 161,3 209,3 193,3 177,2 161,2 145,2 209,3 193,2 177,3 161,2 145,3 209,2
193,3 177,3 161,2 145,2 129,2 209,2 193,3 177,2 161,3 145,2 129,3 -273,1 -257,1 -241,1 -257,1
-241,1 -225,1 -241,2 257,1 241,1 -241,1 273,1 241,2 225,1 257,2 241,1 225,2 209,1 241,2 225,2
209,2 193,1 241,2 225,1 209,2 193,3 225,3 209,2 193,2 177,2 225,2 209,3 193,2 177,2 161,1 225,2
209,2 193,2 177,3 161,2 225,1 209,3 193,2 177,2 161,3 145,1 209,3 193,3 177,2 161,3 145,2 209,3
193,2 177,3 161,2 145,3 129,1 -273,1 -257,4 -225,1 -241,2 273,1 257,1 289,1 273,1 257,1 241,1
225,1 257,2 241,1 225,2 209,1 257,1 241,2 225,1 209,2 193,1 241,2 225,2 209,2 193,2 241,1 225,2
209,2 193,3 177,1 225,3 209,2 193,2 177,2 161,1 225,2 209,2 193,3 177,2 161,2 225,1 209,3 193,2
177,3 161,2 145,1 225,1 209,3 193,2 177,3 161,2 145,2 209,3 193,3 177,2 161,3 145,2 129,1 -273,2
-257,3 -225,1 -257,1 -241,1 273,1 257,1 289,1 273,1 257,1 241,1 225,1 257,2 241,2 225,1 209,1
257,1 241,2 225,2 209,2 241,2 225,2 209,2 193,2 241,1 225,3 209,2 193,2 177,1 225,3 209,2 193,3
177,2 225,2 209,3 193,2 177,3 161,1 225,2 209,2 193,3 177,2 161,3 225,1 209,3 193,3 177,2 161,2
145,2 -289,1 -273,1 -257,3 -241,1 -257,1 305,1 273,1 257,1 289,1 273,1 257,1 241,2 273,1 257,1
241,2 225,2 257,1 241,2 225,2 209,2 241,2 225,2 209,3 193,1 241,2 225,2 209,2 193,2 177,1 241,1
225,2 209,3 193,2 177,2 225,3 209,2 193,3 177,2 161,1 225,2 209,3 193,2 177,3 161,2 225,2 209,2
193,3 177,2 161,3 145,1 -289,1 -273,1 -257,1 -273,1 -257,1 -241,1 433,1 305,1 273,1 257,1 289,1
273,1 257,1 241,2 273,1 257,1 241,2 225,2 257,2 241,1 225,2 209,2 241,3 225,2 209,2 193,1 241,2
225,2 209,2 193,3 241,1 225,3 209,2 193,2 177,2 225,3 209,3 193,2 177,2 161,1 225,3 209,2 193,3
177,2 161,2 -305,1 -273,1 -257,1 -273,1 -257,1 -241,1 369,1 305,1 273,1 257,1 289,1 273,1 257,2
241,1 273,1 257,2 241,2 225,1 257,2 241,2 225,2 209,1 257,1 241,2 225,2 209,2 193,1 241,2 225,3
209,2 193,2 241,2 225,2 209,3 193,2 177,1 241,1 225,3 209,2 193,2 177,3 225,3 209,3 193,2 177,3
161,1 -305,1 -289,1 -273,1 465,1 -273,1 -241,1 353,1 305,1 273,1 257,1 289,1 273,2 257,1 241,1
273,2 257,1 241,2 225,1 257,2 241,2 225,2 209,1 257,2 241,2 225,2 209,2 241,3 225,2 209,2 193,2
241,2 225,3 209,2 193,2 177,1 241,2 225,2 209,3 193,2 177,2 241,1 225,3 209,2 193,3 177,2 161,1
-481,1 -353,1 -289,1 481,1 -289,1 -257,1 385,1 369,1 305,1 289,1 337,1 305,1 289,1 273,1 257,1
289,2 273,1 257,1 241,2 273,2 257,2 241,1 225,2 273,1 257,2 241,2 225,2 209,1 257,2 241,2 225,2
209,3 257,1 241,3 225,2 209,2 193,2 241,3 225,2 209,3 193,2 177,1 241,2 225,3 209,2 193,3 177,2
1,66 -1,1 1,11 -1,1 1,12 -1,1 1,13 -1,1 1,14 -1,1 1,15 -1,1 1,16 -1,1 1,17 -1,1 1,18 -1,1 1,19
-1,1 1,20 -1,1 1,21 -1,1 1,22 -1,1 1,22 -1,1 1,21 -1,1 1,19 -1,1 1,18 -1,1 1,17 -1,1 1,16 -1,1
1,14 -1,1 1,119 -229,1 -217,4 145,1 -217,2 145,1 169,1 -217,2 157,1 181,1 193,1 -217,2 157,1
181,1 205,1 217,1 -229,2 169,1 193,1 205,1 217,1 229,1 -229,2 181,1 193,1 217,1 229,1 241,1
253,1 -229,2 181,1 205,1 217,1 241,1 253,3 -217,1 -241,1 193,1 217,1 229,1 241,1 253,4 -217,1
-229,1 193,1 217,1 241,1 253,6 -217,1 -229,1 205,1 229,1 253,8 -217,1 -229,1 217,1 241,1 253,9
-217,1 -229,1 217,1 253,11 -229,1 -241,1 229,1 253,12 -229,1 -241,1 241,1 253,13 -229,1 -253,1
253,15 -241,1 -253,1 253,16 -241,1 -253,1 253,17 -241,1 -253,1 253,18 -253,2 253,19 -253,2
253,20 -253,2 253,21 -253,1 253,23 -253,1 253,22 -277,1 253,20 -265,1 253,19 -265,1 253,18
-265,1 253,17 -265,1 253,15 277,1 253,14 265,1 253,118 -229,1 -217,1 -205,1 -217,2 -229,1 -217,2
-229,1 157,1 -217,2 -229,1 169,1 181,1 -217,2 -229,1 169,1 193,1 205,1 -229,1 -217,1 -241,1
181,1 205,1 217,1 229,1 -229,2 -241,1 193,1 205,1 229,1 241,1 253,1 -229,2 157,1 193,1 217,1
241,1 253,3 -205,1 -241,1 169,1 205,1 229,1 241,1 253,4 -217,2 181,1 217,1 241,1 253,6 -205,1
-217,1 193,1 229,1 253,8 -217,2 205,1 241,1 253,9 -217,1 -229,1 217,1 253,11 -217,1 -229,1 229,1
253,12 -229,1 -241,1 241,1 253,13 -229,1 -253,1 253,15 -229,1 -253,1 253,16 -241,1 -253,1 253,17
-241,1 -253,1 253,18 -253,2 253,19 -253,2 253,20 -253,2 253,21 -253,1 265,1 253,22 -265,1 253,23
-265,1 253,21 -265,1 253,20 -265,1 253,19 301,1 253,18 289,1 253,16 277,1 253,15 265,1 253,127
-217,1 -205,4 -217,1 -205,1 -217,1 -229,1 -241,1 -217,2 -229,1 -241,1 217,1 -217,1 -229,1 -241,1
193,1 229,1 253,1 -229,2 -253,1 217,1 241,1 253,2 -229,1 -241,1 -253,1 229,1 253,4 -241,2 -253,1
241,1 253,5 -241,1 -253,2 253,7 -241,1 -253,2 253,8 -253,3 253,9 -253,3 253,10 -253,3 253,11
-253,2 253,13 -253,2 253,14 -253,2 253,15 -277,1 -253,1 253,16 -277,1 -253,1 253,17 -289,1
-253,1 253,18 -289,1 -253,1 253,19 -301,1 -253,1 253,20 -301,1 313,1 253,21 -301,1 313,1 253,22
-301,1 301,1 253,23 -313,1 301,1 253,22 337,1 301,1 253,21 337,1 289,1 253,19 337,1 289,1 253,18
325,1 277,1 253,17 313,1 265,1 253,16 313,1 265,1 253,15 301,1 253,15 289,1 253,14 277,1 253,13
265,1 253,88 -205,5 -229,1 -205,2 -229,1 -241,1 -205,1 -217,1 -229,1 -241,1 205,1 -217,1 -229,1
-241,1 -253,1 217,1 253,1 -217,1 -229,1 -253,2 241,1 253,2 -229,1 -241,1 -253,2 253,4 -229,1
-241,1 -253,2 253,5 -229,1 -253,2 241,1 253,6 -241,1 -253,2 253,8 -241,1 -253,2 253,9 -253,3
253,10 -253,3 253,11 -253,3 253,12 -265,1 -253,1 265,1 253,13 -265,1 -253,1 265,1 253,14 -277,1
-253,1 265,1 253,15 -277,1 -253,1 253,17 -277,1 -253,1 253,18 -289,1 -253,1 253,19 -289,1 313,1
253,20 -289,1 301,1 253,21 -301,1 301,1 253,22 337,1 301,1 253,23 337,1 301,1 253,23 325,1 289,1
253,22 325,1 289,1 253,20 325,1 289,1 253,19 313,1 277,1 253,18 313,1 277,1 253,17 301,1 265,1
253,16 301,1 265,1 253,15 289,1 253,15 277,1 253,14 277,1 253,13 265,1 253,77 -205,1 -193,1
-205,1 -193,1 -205,1 -229,1 -193,1 -205,1 -229,1 -241,1 -205,2 -229,1 -241,1 -253,1 -205,1
-217,1 -241,1 -253,2 253,1 -217,1 -229,1 -253,2 229,1 253,2 -217,1 -241,1 -253,2 253,4 -229,1
-253,3 253,5 -229,1 -253,3 253,6 -241,1 -253,2 253,8 -241,1 -253,2 253,9 -253,3 253,10 -253,3
253,11 -253,2 277,1 253,12 -265,1 -253,1 265,1 253,13 -265,1 -253,1 265,1 253,14 -265,1 -253,1
265,1 253,15 -265,1 -253,1 265,1 253,16 -277,1 313,1 265,1 253,17 -277,1 301,1 265,1 253,18
-289,1 301,1 265,1 253,19 325,1 301,1 253,21 325,1 301,1 253,22 325,1 301,1 253,23 325,1 289,1
253,24 313,1 289,1 253,23 313,1 289,1 253,21 313,1 289,1 253,20 313,1 277,1 253,19 301,1 277,1
253,18 301,1 265,1 253,17 289,1 265,1 253,15 289,1 253,15 277,1 253,14 277,1 253,13 265,1 253,77
-205,1 -193,1 -205,1 -193,1 -205,1 -229,1 -181,1 -205,1 -241,1 -253,1 -193,1 -217,1 -241,2
-253,1 -193,1 -229,1 -253,3 253,1 -217,1 -241,1 -253,2 229,1 253,2 -217,1 -253,3 253,4 -229,1
-253,3 253,5 -241,1 -253,3 253,6 -253,3 253,8 -253,3 253,9 -253,3 253,10 -253,3 253,11 -253,2
265,1 253,12 -253,2 265,1 253,13 -253,2 265,1 253,14 -265,1 -253,1 253,16 -265,1 301,1 253,17
-265,1 289,1 253,18 325,1 289,1 253,19 313,1 289,1 253,20 313,1 289,1 253,21 313,1 289,1 253,22
313,1 289,1 253,23 313,1 289,1 253,24 301,1 277,1 253,24 301,1 277,1 253,22 301,1 277,1 253,21
301,1 277,1 253,20 289,1 265,1 253,19 289,1 265,1 253,17 289,1 265,1 253,16 277,1 253,16 277,1
253,15 265,1 253,14 265,1 253,72 -205,2 -217,1 -193,1 -217,1 -241,1 -193,1 -217,1 -253,2 -205,1
-229,1 -253,3 -217,1 -241,1 -253,3 253,1 -229,1 -253,3 241,1 253,2 -241,1 -253,3 253,4 -253,4
253,5 -253,3 253,7 -253,3 253,8 -253,3 253,9 -253,2 265,1 253,10 -253,2 253,12 -253,2 253,13
-253,2 253,14 -253,1 289,1 253,15 -253,1 277,1 253,16 301,1 277,1 253,17 301,1 277,1 253,18
301,1 277,1 253,19 301,1 277,1 253,20 301,1 277,1 253,21 301,1 277,1 253,22 289,1 277,1 253,23
289,1 277,1 253,24 289,1 277,1 253,24 289,1 265,1 253,23 289,1 265,1 253,22 289,1 265,1 253,20
277,1 265,1 253,19 277,1 253,19 277,1 253,18 277,1 253,17 265,1 253,16 265,1 253,81 -217,1
-205,1 -229,1 -193,1 -229,1 -253,1 -193,1 -229,1 -253,2 -217,1 -241,1 -253,3 -229,1 -253,4 253,1
-241,1 -253,3 253,3 -253,4 253,4 -253,3 253,6 -253,3 253,7 -253,3 253,8 -253,2 265,1 253,9
-253,2 253,11 -253,2 253,12 -253,1 289,1 253,13 -253,1 277,1 253,14 301,1 277,1 253,15 289,1
277,1 253,16 289,1 277,1 253,17 289,1 277,1 253,18 289,1 277,1 253,19 289,1 277,1 253,20 289,1
277,1 253,21 289,1 277,1 253,22 289,1 265,1 253,23 289,1 265,1 253,24 289,1 265,1 253,25 277,1
265,1 253,24 277,1 265,1 253,23 277,1 265,1 253,21 277,1 253,21 277,1 253,20 265,1 253,19 265,1
253,18 265,1 253,92 -217,1 -205,1 -241,1 -193,1 -241,1 -253,1 -205,1 -241,1 -253,2 -229,1 -253,4
-241,1 -253,4 253,1 -253,4 253,3 -253,4 253,4 -253,3 253,6 -253,3 253,7 -253,2 265,1 253,8
-253,2 253,10 -253,2 253,11 -253,1 277,1 253,12 301,1 277,1 253,13 289,1 265,1 253,14 289,1
265,1 253,15 289,1 265,1 253,16 277,1 265,1 253,17 277,1 265,1 253,18 277,1 265,1 253,19 277,1
265,1 253,20 277,1 265,1 253,21 277,1 265,1 253,22 277,1 265,1 253,23 277,1 265,1 253,24 277,1
265,1 253,25 277,1 265,1 253,25 277,1 265,1 253,23 277,1 253,23 265,1 253,22 265,1 253,21 265,1
253,20 265,1 253,104 -217,1 -205,1 -241,1 -205,1 -241,1 -253,1 -217,1 -253,3 -241,1 -253,9 253,1
-253,4 253,3 -253,4 253,4 -253,3 253,6 -253,3 253,7 -253,2 265,1 253,8 -253,2 253,10 -253,1
277,1 253,11 301,1 277,1 253,12 289,1 265,1 253,13 277,1 265,1 253,14 277,1 265,1 253,15 277,1
265,1 253,16 277,1 265,1 253,17 277,1 265,1 253,18 277,1 265,1 253,19 277,1 265,1 253,20 277,1
265,1 253,21 277,1 265,1 253,22 277,1 265,1 253,23 277,1 265,1 253,24 277,1 265,1 253,25 277,1
265,1 253,26 277,1 253,25 277,1 253,24 265,1 253,23 265,1 253,22 265,1 253,21 265,1 253,89
-229,1 -217,1 -253,1 -217,1 -253,2 -229,1 -253,13 253,1 -253,4 253,3 -253,3 265,1 253,4 -253,3
253,6 -253,2 277,1 253,7 -253,2 265,1 253,8 -253,1 289,1 253,10 301,1 277,1 253,11 289,1 265,1
253,12 277,1 265,1 253,13 277,1 265,1 253,14 277,1 265,1 253,15 277,1 265,1 253,16 277,1 265,1
253,17 277,1 265,1 253,18 277,1 265,1 253,19 277,1 265,1 253,20 277,1 265,1 253,21 277,1 265,1
253,22 277,1 265,1 253,23 277,1 265,1 253,24 277,1 265,1 253,25 277,1 265,1 253,26 265,1 253,26
265,1 253,25 265,1 253,24 265,1 253,23 265,1 253,21 265,1 253,77 -229,1 -217,1 -253,1 -217,1
-253,2 -241,1 -253,13 253,1 -253,4 253,3 -253,3 265,1 253,4 -253,3 253,6 -253,2 277,1 253,7
-253,2 265,1 253,8 -253,1 277,1 253,10 289,1 277,1 253,11 289,1 265,1 253,12 277,1 265,1 253,13
277,1 265,1 253,14 277,1 265,1 253,15 277,1 265,1 253,16 277,1 265,1 253,17 277,1 265,1 253,18
277,1 265,1 253,19 277,1 265,1 253,20 277,1 265,1 253,21 277,1 265,1 253,22 277,1 265,1 253,23
277,1 265,1 253,24 277,1 265,1 253,25 277,1 265,1 253,26 265,1 253,27 265,1 253,26 265,1 253,25
265,1 253,23 265,1 253,22 265,1 253,62 -229,1 -217,1 -253,1 -229,1 -253,16 253,1 -253,4 253,3
-253,3 265,1 253,4 -253,3 253,6 -253,2 277,1 253,7 -253,1 301,1 265,1 253,8 301,1 277,1 253,10
289,1 277,1 253,11 277,1 265,1 253,12 277,1 265,1 253,13 277,1 265,1 253,14 277,1 265,1 253,15
277,1 265,1 253,16 277,1 265,1 253,17 277,1 265,1 253,18 277,1 265,1 253,19 277,1 265,1 253,20
277,1 265,1 253,21 277,1 265,1 253,22 277,1 265,1 253,23 277,1 265,1 253,24 277,1 265,1 253,25
277,1 265,1 253,26 265,2 253,27 265,1 253,27 265,1 253,26 265,1 253,24 265,1 253,23 265,1 253,44
-241,1 -229,1 -253,1 -241,1 -253,16 253,1 -253,4 253,3 -253,3 277,1 253,4 -253,3 253,6 -253,2
277,1 253,7 -253,1 289,1 265,1 253,8 301,1 277,1 265,1 253,9 289,1 277,1 253,11 277,2 253,12
277,1 265,1 253,13 277,1 265,1 253,14 277,1 265,1 253,15 277,1 265,1 253,16 277,1 265,1 253,17
277,1 265,1 253,18 277,1 265,1 253,19 277,1 265,1 253,20 277,1 265,1 253,21 277,1 265,1 253,22
277,1 265,1 253,23 277,1 265,1 253,24 277,1 265,1 253,25 277,1 265,1 253,26 277,1 265,1 253,27
265,2 253,27 265,1 253,27 265,1 253,25 265,1 253,24 265,1 253,23 -241,1 -229,1 -253,18 253,1
-253,4 265,1 253,2 -253,3 277,1 253,4 -253,2 301,1 265,1 253,5 -253,2 277,1 253,7 313,1 289,1
265,1 253,8 301,1 277,1 265,1 253,9 289,1 277,1 265,1 253,10 289,1 277,1 253,12 277,2 253,13
277,1 265,1 253,14 277,1 265,1 253,15 277,1 265,1 253,16 277,1 265,1 253,17 277,1 265,1 253,18
277,1 265,1 253,19 277,1 265,1 253,20 277,1 265,1 253,21 277,1 265,1 253,22 277,1 265,1 253,23
277,1 265,1 253,24 277,1 265,1 253,25 277,1 265,1 253,26 277,1 265,1 253,27 277,1 265,1 253,28
265,2 253,27 265,1 253,26 265,1 253,25 265,1 253,24 -253,1 -241,1 -253,18 253,1 -253,4 277,1
253,2 -253,3 289,1 253,4 -253,2 301,1 265,1 253,5 -253,2 277,1 265,1 253,6 313,1 301,1 277,1
253,8 301,1 289,1 265,1 253,9 289,1 277,1 265,1 253,10 289,1 277,1 265,1 253,11 277,2 265,1
253,12 277,2 265,1 253,13 277,2 265,1 253,14 277,2 265,1 253,15 277,2 265,1 253,16 277,2 253,18
277,2 253,19 277,2 253,20 277,1 265,1 253,21 277,1 265,1 253,22 277,1 265,1 253,23 277,1 265,1
253,24 277,1 265,1 253,25 277,1 265,1 253,26 277,1 265,1 253,27 277,1 265,1 253,28 277,1 265,1
253,28 265,2 253,27 265,2 253,25 -253,20 265,1 -253,4 277,1 253,2 -253,3 289,1 265,1 253,3
-253,2 301,1 277,1 253,5 -253,1 325,1 289,1 265,1 253,6 313,1 301,1 277,1 265,1 253,7 301,1
289,1 277,1 253,9 289,2 265,1 253,10 289,1 277,1 265,1 253,11 289,1 277,1 265,1 253,12 277,2
265,1 253,13 277,2 265,1 253,14 277,2 265,1 253,15 277,2 265,1 253,16 277,2 265,1 253,17 277,2
265,1 253,18 277,2 265,1 253,19 277,2 265,1 253,20 277,2 265,1 253,21 277,2 265,1 253,22 277,2
265,1 253,23 277,1 265,1 253,25 277,1 265,1 253,26 277,1 265,1 253,27 277,1 265,1 253,28 277,1
265,1 253,29 277,1 265,1 253,28 -253,20 277,1 -253,4 289,1 265,1 253,1 -253,3 301,1 277,1 253,3
-253,2 313,1 289,1 265,1 253,4 -253,1 325,1 289,1 277,1 253,6 313,1 301,1 289,1 265,1 253,7
301,1 289,1 277,1 265,1 253,8 301,1 289,1 277,1 265,1 253,9 289,2 277,1 265,1 253,10 289,1 277,1
265,1 253,12 289,1 277,1 265,1 253,13 289,1 277,1 265,1 253,14 289,1 277,1 265,1 253,15 277,2
265,1 253,16 289,1 277,1 265,1 253,17 289,1 277,1 265,1 253,18 289,1 277,1 265,1 253,19 289,1
277,1 265,1 253,20 289,1 277,1 265,1 253,21 289,1 277,1 265,1 253,22 289,1 277,1 265,1 253,23
277,2 265,1 253,24 277,2 265,1 253,25 277,2 265,1 253,26 277,2 253,28 277,1 265,1 253,29 277,1
265,1 253,29 -253,1 -265,1 -253,18 301,1 -253,4 313,1 277,1 253,1 -253,3 313,1 277,1 265,1 253,2
-253,2 325,1 289,1 277,1 253,4 -253,1 337,1 301,1 277,1 265,1 253,5 325,1 313,1 289,1 277,1
265,1 253,6 313,1 301,1 289,1 265,1 253,8 301,1 289,1 277,1 265,1 253,9 301,1 289,1 277,1 265,1
253,10 289,2 277,1 265,1 253,11 289,2 277,1 265,1 253,12 289,1 277,2 265,1 253,13 289,1 277,2
265,1 253,14 289,1 277,1 265,2 253,15 289,1 277,1 265,2 253,16 289,1 277,1 265,2 253,17 289,1
277,1 265,1 253,19 289,1 277,1 265,1 253,20 289,1 277,1 265,1 253,21 289,1 277,1 265,1 253,22
289,1 277,1 265,1 253,23 289,1 277,1 265,1 253,24 289,1 277,1 265,1 253,25 289,1 277,1 265,1
253,26 289,1 277,1 265,1 253,27 277,2 265,1 253,28 -265,2 -253,18 313,1 -253,4 325,1 289,1 265,1
-253,3 325,1 289,1 277,1 253,2 -253,2 337,1 301,1 277,1 265,1 253,3 -253,1 349,1 313,1 289,1
277,1 265,1 253,4 325,1 313,1 301,1 277,1 265,1 253,6 313,1 301,1 289,1 277,1 265,1 253,7 313,1
301,1 289,1 277,1 265,1 253,8 301,1 289,1 277,1 265,2 253,9 301,1 289,1 277,1 265,1 253,11 301,1
289,1 277,1 265,1 253,12 289,2 277,1 265,1 253,13 289,2 277,1 265,1 253,14 289,2 277,1 265,1
253,15 289,2 277,1 265,1 253,16 289,2 277,1 265,1 253,17 289,2 277,1 265,1 253,18 289,2 277,1
265,1 253,19 289,2 277,1 265,1 253,20 289,2 277,1 265,1 253,21 289,1 277,2 265,1 253,22 289,1
277,2 265,1 253,23 289,1 277,1 265,1 253,25 289,1 277,1 265,1 253,26 289,1 277,1 265,1 253,27
289,1 277,1 265,1 253,28 -265,2 -253,24 301,1 277,1 -253,3 337,1 301,1 277,1 265,1 253,1 -253,2
349,1 313,1 289,1 277,1 253,3 -253,1 349,1 313,1 301,1 277,1 265,1 253,4 337,1 325,1 301,1 289,1
277,1 265,1 253,5 325,1 313,1 301,1 277,1 265,2 253,6 313,1 301,1 289,1 277,1 265,1 253,8 301,2
289,1 277,1 265,1 253,9 301,2 289,1 277,1 265,1 253,10 301,1 289,1 277,2 265,1 253,11 301,1
289,1 277,2 265,1 253,12 301,1 289,1 277,1 265,2 253,13 289,2 277,1 265,1 253,15 289,2 277,1
265,1 253,16 289,2 277,1 265,1 253,17 289,2 277,1 265,1 253,18 289,2 277,1 265,1 253,19 289,2
277,1 265,1 253,20 289,2 277,1 265,1 253,21 289,2 277,1 265,1 253,22 289,2 277,1 265,1 253,23
289,2 277,1 265,1 253,24 289,2 277,1 265,1 253,25 289,1 277,2 265,1 253,26 -277,2 -253,1 -265,1
-253,15 325,1 289,1 -253,3 325,1 301,1 277,1 265,1 -253,2 325,1 301,1 289,1 265,1 253,2 349,1
325,1 313,1 289,1 277,1 265,1 253,3 325,1 313,1 301,1 277,1 265,1 253,5 313,1 301,1 289,1 277,1
265,1 253,6 301,2 289,1 277,1 265,1 253,7 301,1 289,1 277,1 265,2 253,8 301,1 289,1 277,1 265,1
253,10 289,2 277,1 265,1 253,11 289,2 277,1 265,1 253,12 289,2 277,1 265,1 253,13 289,1 277,2
265,1 253,14 289,1 277,2 265,1 253,15 289,1 277,2 265,1 253,16 289,1 277,2 265,1 253,17 289,1
277,2 265,1 253,18 289,1 277,2 265,1 253,19 289,1 277,2 265,1 253,20 289,1 277,1 265,2 253,21
289,1 277,1 265,2 253,22 289,1 277,1 265,1 253,24 289,1 277,1 265,1 253,25 289,1 277,1 265,1
253,26 -289,1 -277,1 -253,1 -265,1 -253,16 301,1 -253,3 337,1 301,1 289,1 277,1 -253,2 337,1
313,1 289,1 277,1 265,1 253,1 361,1 337,1 313,1 301,1 289,1 265,1 253,3 325,2 301,1 289,1 277,1
265,1 253,4 313,2 301,1 289,1 277,1 265,1 253,5 313,1 301,1 289,1 277,1 265,1 253,7 301,2 289,1
277,1 265,1 253,8 301,1 289,2 277,1 265,1 253,9 301,1 289,1 277,2 265,1 253,10 289,2 277,1 265,2
253,11 289,2 277,1 265,2 253,12 289,2 277,1 265,2 253,13 289,2 277,1 265,1 253,15 289,2 277,1
265,1 253,16 289,2 277,1 265,1 253,17 289,2 277,1 265,1 253,18 289,2 277,1 265,1 253,19 289,2
277,1 265,1 253,20 289,2 277,1 265,1 253,21 289,2 277,1 265,1 253,22 289,2 277,1 265,1 253,23
289,1 277,2 265,1 253,24 289,1 277,2 265,1 253,25 -289,2 -253,1 -265,1 -253,2 -265,1 -253,13
313,1 -253,3 349,1 313,1 301,1 277,1 -253,2 349,1 313,1 301,1 289,1 277,1 265,1 361,1 349,1
325,1 301,1 289,1 277,1 265,1 253,2 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,3 325,1 313,1
301,1 289,1 277,1 265,1 253,5 313,2 301,1 289,1 277,1 265,1 253,6 313,1 301,1 289,1 277,2 265,1
253,7 301,2 289,1 277,1 265,2 253,8 301,2 289,1 277,1 265,1 253,10 301,1 289,2 277,1 265,1
253,11 301,1 289,2 277,1 265,1 253,12 301,1 289,1 277,2 265,1 253,13 289,2 277,2 265,1 253,14
289,2 277,2 265,1 253,15 289,2 277,2 265,1 253,16 289,2 277,2 265,1 253,17 289,2 277,1 265,2
253,18 289,2 277,1 265,2 253,19 289,2 277,1 265,2 253,20 289,2 277,1 265,1 253,22 289,2 277,1
265,1 253,23 289,2 277,1 265,1 253,24 -301,1 -289,1 -253,1 -277,1 -253,2 -265,1 -253,13 325,1
-253,3 361,1 325,1 301,1 289,1 -253,2 349,1 325,1 313,1 289,1 277,1 265,1 373,1 349,1 325,1
313,1 301,1 289,1 277,1 265,1 253,1 337,2 313,1 301,1 289,1 277,1 265,1 253,3 325,2 313,1 301,1
289,1 277,1 265,1 253,4 325,1 313,1 301,1 289,1 277,2 265,1 253,5 313,2 301,1 289,1 277,1 265,1
253,7 313,1 301,1 289,2 277,1 265,1 253,8 301,2 289,1 277,2 265,1 253,9 301,2 289,1 277,2 265,1
253,10 301,2 289,1 277,1 265,2 253,11 301,1 289,2 277,1 265,2 253,12 301,1 289,2 277,1 265,1
253,14 301,1 289,2 277,1 265,1 253,15 301,1 289,2 277,1 265,1 253,16 301,1 289,2 277,1 265,1
253,17 301,1 289,2 277,1 265,1 253,18 301,1 289,2 277,1 265,1 253,19 301,1 289,2 277,1 265,1
253,20 301,1 289,1 277,2 265,1 253,21 301,1 289,1 277,2 265,1 253,22 301,1 289,1 277,2 265,1
253,23 -313,1 -301,1 -253,1 -277,1 -253,2 -277,1 -253,3 -265,1 -253,9 337,1 -253,4 337,1 313,1
301,1 -253,2 361,1 337,1 313,1 301,1 289,1 277,1 385,1 361,1 337,1 325,1 301,1 289,1 277,1 265,2
349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,2 337,1 325,1 313,1 301,1 289,1 277,2 265,1
253,3 325,2 313,1 301,1 289,1 277,1 265,1 253,5 325,1 313,1 301,1 289,2 277,1 265,1 253,6 313,2
301,1 289,1 277,2 265,1 253,7 313,1 301,2 289,1 277,1 265,2 253,8 313,1 301,1 289,2 277,1 265,2
253,9 301,2 289,2 277,1 265,1 253,11 301,2 289,2 277,1 265,1 253,12 301,2 289,1 277,2 265,1
253,13 301,2 289,1 277,2 265,1 253,14 301,2 289,1 277,2 265,1 253,15 301,2 289,1 277,2 265,1
253,16 301,2 289,1 277,2 265,1 253,17 301,2 289,1 277,1 265,2 253,18 301,2 289,1 277,1 265,2
253,19 301,2 289,1 277,1 265,2 253,20 301,2 289,1 277,1 265,1 253,22 301,1 289,2 277,1 265,1
253,23 -313,1 -301,1 -265,1 -289,1 -265,1 -253,1 -277,1 -265,1 -253,2 -265,1 -253,4 -265,1
-253,4 349,1 -253,4 349,1 325,1 313,1 -253,2 373,1 349,1 325,1 313,1 301,1 289,1 397,1 373,1
349,1 325,1 313,1 301,1 289,1 277,1 265,1 361,1 349,1 337,1 313,1 301,1 289,2 277,1 265,1 253,1
337,2 325,1 313,1 301,1 289,1 277,1 265,2 253,2 337,1 325,1 313,1 301,1 289,2 277,1 265,1 253,4
325,2 313,1 301,1 289,1 277,2 265,1 253,5 325,1 313,1 301,2 289,1 277,1 265,2 253,6 313,2 301,1
289,2 277,1 265,1 253,8 313,2 301,1 289,2 277,1 265,1 253,9 313,1 301,2 289,1 277,2 265,1 253,10
313,1 301,2 289,1 277,2 265,1 253,11 313,1 301,2 289,1 277,1 265,2 253,12 301,2 289,2 277,1
265,2 253,13 301,2 289,2 277,1 265,1 253,15 301,2 289,2 277,1 265,1 253,16 301,2 289,2 277,1
265,1 253,17 301,2 289,2 277,1 265,1 253,18 301,2 289,2 277,1 265,1 253,19 301,2 289,2 277,1
265,1 253,20 301,2 289,1 277,2 265,1 253,21 -325,1 -301,1 -265,1 -289,1 -265,1 -253,1 -277,1
-265,1 -253,2 -277,1 -265,1 -253,3 -265,1 -253,4 373,1 -265,1 -253,3 361,1 337,1 313,1 -265,1
-253,2 361,1 337,1 325,1 301,1 289,1 -253,1 385,1 361,1 337,1 325,1 313,1 301,1 289,1 277,1
361,2 337,1 325,1 313,1 301,1 289,1 277,1 265,2 349,1 337,1 325,1 313,2 301,1 289,1 277,1 265,1
253,2 337,2 325,1 313,1 301,1 289,1 277,2 265,1 253,3 337,1 325,1 313,1 301,2 289,1 277,1 265,2
253,4 325,2 313,1 301,1 289,2 277,1 265,1 253,6 325,1 313,2 301,1 289,1 277,2 265,1 253,7 325,1
313,1 301,2 289,1 277,2 265,1 253,8 313,2 301,2 289,1 277,1 265,2 253,9 313,2 301,1 289,2 277,1
265,2 253,10 313,2 301,1 289,2 277,1 265,1 253,12 313,1 301,2 289,2 277,1 265,1 253,13 313,1
301,2 289,1 277,2 265,1 253,14 313,1 301,2 289,1 277,2 265,1 253,15 313,1 301,2 289,1 277,2
265,1 253,16 313,1 301,2 289,1 277,2 265,1 253,17 313,1 301,2 289,1 277,2 265,1 253,18 313,1
301,2 289,1 277,1 265,2 253,19 313,1 301,2 289,1 277,1 265,2 253,20 -337,1 -313,1 -277,1 -301,1
-277,1 -253,1 -289,1 -265,1 -253,2 -277,1 -265,1 -253,3 -277,1 -265,1 -253,4 -265,1 -253,3 373,1
349,1 325,1 -265,1 -253,2 373,1 349,1 325,1 313,1 301,1 -265,1 397,1 361,1 349,1 337,1 313,1
301,2 289,1 373,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 361,1 349,1 337,1 325,1
313,1 301,1 289,2 277,1 265,1 253,1 349,1 337,1 325,1 313,2 301,1 289,1 277,1 265,2 253,2 337,2
325,1 313,1 301,2 289,1 277,1 265,1 253,4 337,1 325,1 313,2 301,1 289,2 277,1 265,1 253,5 325,2
313,1 301,2 289,1 277,2 265,1 253,6 325,2 313,1 301,2 289,1 277,1 265,2 253,7 325,1 313,2 301,1
289,2 277,1 265,1 253,9 325,1 313,2 301,1 289,2 277,1 265,1 253,10 313,2 301,2 289,1 277,2 265,1
253,11 313,2 301,2 289,1 277,2 265,1 253,12 313,2 301,2 289,1 277,1 265,2 253,13 313,2 301,2
289,1 277,1 265,2 253,14 313,2 301,1 289,2 277,1 265,1 253,16 313,2 301,1 289,2 277,1 265,1
253,17 313,2 301,1 289,2 277,1 265,1 253,18 313,2 301,1 289,2 277,1 265,1 253,19 313,2 301,1
289,2 277,1 265,1 253,20 -337,1 -313,1 -289,1 -301,1 -289,1 -265,1 -301,1 -277,1 -265,1 -253,1
-289,1 -277,1 -265,1 -253,2 -289,1 -277,1 -265,1 -253,1 361,1 325,1 -277,1 -265,2 349,1 325,1
313,1 301,1 -277,1 373,1 349,1 325,1 313,1 301,1 289,1 277,1 349,1 337,1 325,1 313,1 301,1 289,1
277,1 265,1 253,1 337,1 325,1 313,1 301,1 289,2 277,1 265,1 253,2 325,1 313,1 301,2 289,1 277,1
265,2 253,3 313,2 301,1 289,1 277,2 265,1 253,5 313,1 301,2 289,1 277,1 265,2 253,6 301,2 289,2
277,1 265,2 253,7 301,2 289,1 277,2 265,1 253,9 301,1 289,2 277,1 265,2 253,10 301,1 289,2 277,1
265,2 253,11 289,2 277,2 265,2 253,12 289,2 277,2 265,1 253,14 289,2 277,2 265,1 253,15 289,2
277,2 265,1 253,16 289,2 277,1 265,2 253,17 289,2 277,1 265,2 253,18 289,2 277,1 265,2 253,19
-349,1 -325,1 -289,1 -313,1 -289,1 -265,1 -301,1 -289,1 -265,2 -301,1 -289,1 -265,2 -253,1
-289,1 -277,1 -265,2 373,1 337,1 -277,2 -265,1 361,1 337,1 313,1 301,1 -277,1 373,1 349,1 337,1
313,1 301,1 289,1 277,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 337,2 325,1 313,1
301,1 289,1 277,1 265,2 253,1 325,2 313,1 301,1 289,2 277,1 265,1 253,3 325,1 313,1 301,2 289,1
277,1 265,2 253,4 313,2 301,1 289,2 277,1 265,1 253,6 313,1 301,2 289,1 277,2 265,1 253,7 301,2
289,2 277,1 265,2 253,8 301,2 289,1 277,2 265,2 253,9 301,2 289,1 277,2 265,1 253,11 301,1 289,2
277,2 265,1 253,12 301,1 289,2 277,1 265,2 253,13 289,3 277,1 265,2 253,14 289,2 277,2 265,2
253,15 289,2 277,2 265,2 253,16 289,2 277,2 265,1 253,18 289,2 277,2 265,1 253,19 -349,1 -325,1
-301,1 -313,1 -301,1 -277,1 -313,1 -289,1 -277,1 -265,1 -301,1 -289,1 -277,1 -265,1 -253,1
-289,2 -277,1 -265,1 385,1 349,1 -289,1 -277,1 -265,1 361,1 337,1 325,1 313,1 -289,1 385,1 361,1
337,1 325,1 313,1 301,1 289,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 349,1 337,1
325,1 313,1 301,2 289,1 277,1 265,1 253,1 337,1 325,1 313,2 301,1 289,1 277,2 265,1 253,2 325,2
313,1 301,1 289,2 277,1 265,1 253,4 313,2 301,2 289,1 277,2 265,1 253,5 313,2 301,1 289,2 277,1
265,2 253,6 313,1 301,2 289,1 277,2 265,1 253,8 301,2 289,2 277,2 265,1 253,9 301,2 289,2 277,1
265,2 253,10 301,2 289,2 277,1 265,2 253,11 301,2 289,1 277,2 265,2 253,12 301,1 289,2 277,2
265,1 253,14 301,1 289,2 277,2 265,1 253,15 301,1 289,2 277,2 265,1 253,16 301,1 289,2 277,2
265,1 253,17 -349,1 -337,1 -313,1 -325,1 -301,1 -289,1 -325,1 -301,1 -289,1 -277,1 -313,1 -301,1
-289,1 -277,1 -253,1 -301,1 -289,2 -277,1 -265,1 361,1 -301,1 -289,1 -277,2 349,1 325,1 313,1
-289,2 361,1 349,1 325,1 313,1 301,1 289,1 373,1 361,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1
349,1 337,1 325,1 313,1 301,1 289,2 277,1 265,1 253,1 337,1 325,1 313,1 301,2 289,1 277,1 265,2
253,2 325,1 313,2 301,1 289,1 277,2 265,1 253,4 313,2 301,1 289,2 277,1 265,2 253,5 313,1 301,2
289,1 277,2 265,1 253,7 301,2 289,2 277,2 265,1 253,8 301,2 289,2 277,1 265,2 253,9 301,2 289,1
277,2 265,2 253,10 301,1 289,2 277,2 265,1 253,12 289,3 277,1 265,2 253,13 289,2 277,2 265,2
253,14 289,2 277,2 265,2 253,15 289,2 277,2 265,2 253,16 -361,1 -337,1 -313,1 -337,1 -313,1
-289,1 -325,1 -313,1 -289,1 -277,1 -313,1 -301,1 -289,1 -277,1 -265,1 -313,1 -301,1 -289,1
-277,1 -265,1 361,1 -301,1 -289,2 -277,1 349,1 337,1 313,1 -301,1 -289,1 373,1 349,1 337,1 325,1
301,1 289,1 373,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 349,2 337,1 325,1 313,1 301,1
289,1 277,1 265,2 337,2 325,1 313,1 301,1 289,2 277,1 265,1 253,2 325,2 313,1 301,2 289,1 277,1
265,2 253,3 325,1 313,2 301,1 289,1 277,2 265,1 253,5 313,2 301,1 289,2 277,1 265,2 253,6 313,1
301,2 289,2 277,1 265,2 253,7 301,2 289,2 277,2 265,1 253,9 301,2 289,2 277,1 265,2 253,10 301,2
289,1 277,2 265,2 253,11 301,1 289,2 277,2 265,2 253,12 301,1 289,2 277,2 265,1 253,14 289,3
277,2 265,1 253,15 289,3 277,1 265,2 253,16 -361,1 -337,1 -313,1 -337,1 -313,1 -301,1 -325,1
-313,1 -289,2 -313,2 -289,2 -265,1 -313,1 -301,1 -289,2 -265,1 361,1 -301,2 -289,1 397,1 361,1
337,1 325,1 -301,1 -289,1 373,1 349,1 337,1 325,1 313,1 301,1 373,1 361,1 349,1 337,1 325,1
313,1 301,1 289,1 277,1 349,2 337,1 325,1 313,1 301,2 289,1 277,1 265,1 337,2 325,1 313,1 301,2
289,1 277,1 265,2 253,1 337,1 325,1 313,2 301,1 289,2 277,1 265,1 253,3 325,2 313,1 301,2 289,1
277,2 265,1 253,4 313,2 301,2 289,2 277,1 265,2 253,5 313,2 301,1 289,2 277,2 265,1 253,7 313,1
301,2 289,2 277,1 265,2 253,8 301,3 289,1 277,2 265,2 253,9 301,2 289,2 277,2 265,1 253,11 301,2
289,2 277,2 265,1 253,12 301,2 289,2 277,1 265,2 253,13 301,1 289,2 277,2 265,2 253,14 -373,1
-349,1 -325,1 -337,1 -313,1 -301,1 -337,1 -313,1 -301,1 -289,1 -325,1 -313,1 -301,1 -289,1
-277,1 -313,1 -301,2 -289,1 -277,1 373,1 -313,1 -301,1 -289,1 397,1 361,1 349,1 325,1 -301,2
373,1 361,1 349,1 325,1 313,1 301,1 373,2 349,1 337,1 325,2 313,1 301,1 289,1 361,1 349,1 337,1
325,2 313,1 301,1 289,1 277,2 349,1 337,1 325,2 313,1 301,1 289,2 277,1 265,1 253,1 337,2 325,1
313,1 301,2 289,1 277,2 265,1 253,2 325,2 313,2 301,1 289,2 277,1 265,2 253,3 325,1 313,2 301,2
289,1 277,2 265,1 253,5 313,2 301,2 289,2 277,1 265,2 253,6 313,2 301,2 289,1 277,2 265,2 253,7
313,1 301,2 289,2 277,2 265,1 253,9 313,1 301,2 289,2 277,1 265,2 253,10 301,2 289,2 277,2 265,2
253,11 301,2 289,2 277,2 265,2 253,12 301,2 289,2 277,2 265,1 253,14 -373,1 -349,1 -325,1 -337,1
-325,1 -301,1 -337,1 -325,1 -301,1 -289,1 -325,1 -313,1 -301,1 -289,1 -277,1 -325,1 -313,1
-301,1 -289,1 -277,1 373,1 -313,1 -301,2 397,1 373,1 349,1 337,1 -313,1 421,1 385,1 361,1 349,1
337,1 325,1 313,1 385,1 373,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 361,2 349,1 337,1 325,1
313,1 301,2 289,1 277,1 349,2 337,1 325,1 313,2 301,1 289,1 277,2 265,1 337,2 325,1 313,2 301,1
289,2 277,1 265,2 253,1 337,1 325,2 313,1 301,2 289,1 277,2 265,1 253,3 325,2 313,2 301,1 289,2
277,1 265,2 253,4 325,1 313,2 301,2 289,1 277,2 265,2 253,5 313,2 301,2 289,2 277,2 265,1 253,7
313,2 301,2 289,2 277,1 265,2 253,8 313,2 301,1 289,2 277,2 265,2 253,9 313,1 301,2 289,2 277,2
265,1 253,11 301,3 289,2 277,1 265,2 253,12 301,3 289,1 277,2 265,2 253,13 -397,1 -385,1 -361,1
-373,1 -361,1 -337,1 -361,1 -349,1 -325,1 -313,1 -349,1 -337,1 -325,1 -313,1 -289,1 -337,2
-325,1 -313,1 -301,1 -277,1 -325,2 -313,1 -301,1 373,1 349,1 337,1 -325,2 397,1 361,1 349,1
337,1 325,1 313,1 385,1 373,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 361,1 349,1 337,1 325,2
313,1 301,1 289,1 277,2 349,1 337,1 325,2 313,1 301,1 289,2 277,1 265,1 253,1 337,1 325,2 313,1
301,2 289,1 277,2 265,1 253,2 325,2 313,1 301,2 289,1 277,2 265,2 253,3 325,1 313,2 301,1 289,2
277,1 265,2 253,5 313,2 301,2 289,1 277,2 265,2 253,6 313,1 301,2 289,2 277,2 265,1 253,8 301,3
289,1 277,2 265,2 253,9 301,2 289,2 277,2 265,2 253,10 301,2 289,2 277,2 265,1 253,12 -397,1
-385,1 -373,2 -361,1 -337,1 -361,1 -349,1 -337,1 -313,1 -349,2 -337,1 -313,1 -301,1 -337,2
-325,1 -313,1 -301,1 -289,1 -337,1 -325,2 -313,1 385,1 361,1 337,1 -325,2 397,1 373,1 349,1
337,1 325,1 313,1 397,1 385,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 361,2 349,1 337,1 325,1
313,1 301,2 289,1 277,1 349,2 337,1 325,1 313,2 301,1 289,1 277,2 265,1 337,2 325,1 313,2 301,1
289,2 277,1 265,2 253,1 337,1 325,1 313,2 301,2 289,1 277,2 265,1 253,3 325,2 313,1 301,2 289,2
277,1 265,2 253,4 313,3 301,1 289,2 277,2 265,1 253,6 313,2 301,2 289,2 277,1 265,2 253,7 313,1
301,2 289,2 277,2 265,2 253,8 313,1 301,2 289,2 277,2 265,1 253,10 301,2 289,2 277,2 265,2
253,11 -409,1 -397,1 -373,1 -385,1 -361,1 -349,1 -373,1 -361,1 -337,1 -325,1 -361,1 -349,1
-337,1 -325,1 -301,1 -349,1 -337,2 -325,1 -301,1 -289,1 -337,2 -325,1 -313,1 385,1 361,1 349,1
-337,1 -325,1 397,1 373,1 361,1 349,1 337,1 325,1 397,1 385,1 373,1 349,1 337,2 325,1 313,1
301,1 373,1 361,1 349,1 337,1 325,2 313,1 301,1 289,2 349,2 337,1 325,2 313,1 301,2 289,1 277,1
265,1 349,1 337,1 325,2 313,1 301,2 289,1 277,2 265,1 253,1 337,1 325,2 313,2 301,1 289,2 277,1
265,2 253,2 325,2 313,2 301,2 289,1 277,2 265,1 253,4 325,2 313,1 301,2 289,2 277,1 265,2 253,5
313,3 301,1 289,2 277,2 265,2 253,6 313,2 301,2 289,2 277,2 265,1 253,8 313,2 301,1 289,2 277,2
265,2 253,9 313,1 301,2 289,2 277,2 265,2 253,10 -421,1 -397,1 -385,2 -373,1 -349,1 -373,1
-361,1 -349,1 -325,1 -361,2 -337,1 -325,1 -313,1 -349,2 -337,1 -325,1 -313,1 421,1 -337,3 -325,1
397,1 373,1 349,1 -337,2 397,1 385,1 361,1 349,1 337,1 325,1 397,1 385,1 373,1 361,1 349,1 337,1
325,1 313,1 301,1 373,1 361,2 349,1 337,1 325,1 313,2 301,1 289,1 361,1 349,2 337,1 325,1 313,2
301,1 289,2 277,1 349,2 337,1 325,1 313,2 301,2 289,1 277,1 265,2 337,2 325,2 313,1 301,2 289,1
277,2 265,1 253,2 337,1 325,2 313,2 301,1 289,2 277,1 265,2 253,3 325,2 313,2 301,2 289,1 277,2
265,2 253,4 325,1 313,2 301,2 289,2 277,2 265,1 253,6 313,3 301,2 289,1 277,2 265,2 253,7 313,2
301,2 289,2 277,2 265,2 253,8 313,2 301,2 289,2 277,2 265,1 253,10 -421,1 -409,1 -385,1 -397,1
-373,1 -361,1 -385,1 -373,1 -349,1 -337,1 -361,2 -349,1 -337,1 -313,1 -361,1 -349,1 -337,1
-325,1 -313,1 421,1 -349,2 -337,1 -325,1 397,1 373,1 361,1 -337,2 409,1 385,1 373,1 349,1 337,2
397,2 373,1 361,1 349,1 337,2 325,1 313,1 373,2 361,1 349,1 337,2 325,1 313,1 301,1 289,1 361,2
349,1 337,2 325,1 313,1 301,2 289,1 277,1 349,2 337,2 325,1 313,2 301,1 289,2 277,1 265,1 349,1
337,2 325,1 313,2 301,2 289,1 277,2 265,1 253,1 337,2 325,1 313,2 301,2 289,2 277,1 265,2 253,2
325,3 313,2 301,1 289,2 277,2 265,1 253,4 325,2 313,2 301,2 289,2 277,1 265,2 253,5 325,1 313,2
301,2 289,2 277,2 265,2 253,6 313,3 301,2 289,2 277,2 265,1 253,8 313,2 301,2 289,2 277,2 265,2
253,9 -433,1 -409,1 -397,2 -385,1 -361,1 -385,1 -373,1 -361,1 -337,1 -373,2 -349,1 -337,1 -325,1
-361,2 -349,1 -337,1 -325,1 433,1 -349,2 -337,2 409,1 385,1 361,1 -349,1 445,1 409,1 385,1 373,1
361,1 349,1 337,1 409,1 397,1 385,1 373,1 361,1 349,1 337,1 325,1 313,1 385,1 373,1 361,2 349,1
337,1 325,1 313,2 301,1 373,1 361,1 349,2 337,1 325,2 313,1 301,1 289,2 361,1 349,2 337,1 325,2
313,1 301,2 289,1 277,2 349,2 337,1 325,2 313,2 301,1 289,2 277,1 265,2 337,2 325,2 313,2 301,2
289,1 277,2 265,1 253,2 337,2 325,1 313,2 301,2 289,2 277,1 265,2 253,3 325,3 313,2 301,1 289,2
277,2 265,2 253,4 325,2 313,2 301,2 289,2 277,2 265,1 253,6 325,2 313,2 301,2 289,1 277,2 265,2
253,7 -445,1 -421,1 -397,1 -409,1 -385,1 -373,1 -397,1 -385,1 -361,1 -349,1 -373,2 -361,1 -349,1
-325,1 -373,1 -361,1 -349,1 -337,1 -325,1 433,1 -361,2 -349,1 445,1 409,1 385,1 373,1 -349,1
445,1 421,1 397,1 385,1 373,1 349,2 409,1 397,1 385,1 373,1 361,1 349,1 337,2 325,1 385,2 373,1
361,1 349,1 337,2 325,1 313,1 301,1 373,2 361,1 349,1 337,2 325,1 313,2 301,1 289,1 361,2 349,1
337,2 325,1 313,2 301,2 289,1 277,1 349,2 337,2 325,2 313,1 301,2 289,1 277,2 265,1 349,1 337,2
325,2 313,2 301,1 289,2 277,2 265,1 253,1 337,2 325,2 313,2 301,2 289,1 277,2 265,2 253,2 337,2
325,1 313,2 301,2 289,2 277,2 265,1 253,4 325,3 313,2 301,2 289,2 277,1 265,2 253,5 325,2 313,2
301,2 289,2 277,2 265,2 253,6 -445,1 -421,1 -409,2 -397,1 -373,1 -397,1 -385,1 -373,1 -349,1
-385,1 -373,1 -361,1 -349,1 -337,1 -373,2 -361,1 -349,1 -337,1 445,1 -361,2 -349,1 445,1 409,1
397,1 373,1 -361,1 445,1 421,1 397,1 385,1 373,1 361,1 349,1 421,1 409,1 397,1 385,1 373,1 361,1
349,1 337,1 325,1 397,1 385,1 373,1 361,2 349,1 337,1 325,2 313,1 373,2 361,1 349,2 337,1 325,2
313,1 301,2 361,2 349,2 337,2 325,1 313,2 301,1 289,2 361,1 349,2 337,2 325,1 313,2 301,2 289,1
277,2 349,2 337,2 325,2 313,1 301,2 289,2 277,1 265,2 349,1 337,2 325,2 313,2 301,1 289,2 277,2
265,2 253,1 337,2 325,2 313,2 301,2 289,2 277,1 265,2 253,3 337,2 325,2 313,2 301,1 289,2 277,2
265,2 253,4 325,3 313,2 301,2 289,2 277,2 265,2 253,5 -457,1 -433,1 -409,1 -421,1 -397,1 -385,1
-409,1 -397,1 -373,1 -349,1 -385,2 -373,1 -349,1 -337,1 -373,2 -361,1 -349,1 -337,1 445,1 -373,1
-361,2 457,1 421,1 397,1 385,1 -361,1 457,1 421,1 409,1 397,1 385,1 361,2 421,1 409,1 397,1
385,1 373,1 361,1 349,2 337,1 397,2 385,1 373,1 361,1 349,2 337,1 325,1 313,1 385,1 373,2 361,1
349,2 337,1 325,2 313,1 301,1 373,1 361,2 349,2 337,1 325,2 313,1 301,2 289,1 361,2 349,2 337,1
325,2 313,2 301,1 289,2 277,1 361,1 349,2 337,2 325,1 313,2 301,2 289,1 277,2 265,1 349,2 337,2
325,2 313,1 301,2 289,2 277,2 265,1 253,1 349,1 337,2 325,2 313,2 301,2 289,1 277,2 265,2 253,2
337,2 325,2 313,2 301,2 289,2 277,2 265,2 253,3 337,2 325,2 313,2 301,2 289,2 277,1 265,2 253,5
-469,1 -433,1 -421,2 -409,1 -385,1 -409,1 -397,1 -385,1 -361,1 -397,1 -385,1 -373,1 -361,1
-349,1 -385,2 -373,1 -361,1 -349,1 457,1 -373,2 -361,1 457,1 421,1 409,1 385,1 -373,1 457,1
433,1 409,1 397,1 385,1 373,1 361,1 421,2 409,1 397,1 385,1 373,1 361,1 349,1 337,1 397,2 385,1
373,2 361,1 349,1 337,2 325,1 385,2 373,1 361,2 349,1 337,2 325,1 313,2 373,2 361,2 349,1 337,2
325,2 313,1 301,2 361,3 349,1 337,2 325,2 313,1 301,2 289,2 361,2 349,1 337,2 325,2 313,2 301,2
289,1 277,2 349,3 337,1 325,2 313,2 301,2 289,2 277,2 265,1 349,2 337,2 325,2 313,2 301,1 289,2
277,2 265,2 253,1 349,1 337,2 325,2 313,2 301,2 289,2 277,2 265,1 253,3 337,2 325,3 313,2 301,2
289,1 277,2 265,2 253,4 -469,1 -445,1 -421,1 -433,1 -409,1 -397,1 -421,1 -409,1 -385,1 -361,1
-397,2 -385,1 -361,1 -349,1 -385,2 -373,1 -361,1 -349,1 457,1 -385,1 -373,2 457,1 433,1 409,1
397,1 -373,1 457,1 433,1 421,1 409,1 397,1 373,2 433,1 421,1 409,1 397,1 385,1 373,1 361,2 349,1
409,1 397,2 385,1 373,1 361,2 349,1 337,1 325,1 397,1 385,1 373,2 361,1 349,2 337,1 325,2 313,1
385,1 373,2 361,1 349,2 337,2 325,1 313,2 301,1 373,2 361,1 349,2 337,2 325,2 313,1 301,2 289,1
361,2 349,2 337,2 325,2 313,2 301,1 289,2 277,1 361,1 349,2 337,2 325,2 313,2 301,2 289,1 277,2
265,1 349,3 337,2 325,1 313,2 301,2 289,2 277,2 265,1 253,1 349,2 337,2 325,2 313,2 301,2 289,2
277,1 265,2 253,2 -481,1 -445,1 -433,2 -421,1 -397,1 -421,1 -409,1 -397,1 -373,1 -409,1 -397,1
-385,1 -373,1 -361,1 -397,2 -385,1 -373,1 -349,1 469,1 -385,2 -373,1 469,1 445,1 421,1 409,1
-373,1 469,1 445,1 421,1 409,1 397,1 385,1 373,1 433,2 409,2 397,1 385,1 373,1 361,1 349,1 409,2
397,1 385,1 373,2 361,1 349,2 337,1 397,2 385,1 373,2 361,1 349,2 337,1 325,2 385,2 373,1 361,2
349,2 337,1 325,2 313,2 373,2 361,2 349,2 337,2 325,1 313,2 301,2 373,1 361,2 349,2 337,2 325,2
313,1 301,2 289,2 361,2 349,2 337,2 325,2 313,2 301,1 289,2 277,2 361,1 349,2 337,2 325,2 313,2
301,2 289,2 277,2 265,1 349,3 337,2 325,2 313,2 301,2 289,2 277,1 265,2 253,1 -481,1 -457,1
-433,1 -445,1 -421,1 -409,1 -433,1 -421,1 -397,1 -373,1 -409,2 -397,1 -373,1 -361,1 -397,2
-385,1 -373,1 -361,1 469,1 -397,1 -385,2 469,1 445,1 421,1 409,1 -385,1 469,1 445,1 433,1 421,1
409,1 397,1 385,1 445,1 433,1 421,1 409,1 397,1 385,1 373,2 361,1 421,1 409,1 397,2 385,1 373,1
361,2 349,1 337,1 409,1 397,1 385,2 373,1 361,2 349,1 337,2 325,1 397,1 385,2 373,1 361,2 349,2
337,1 325,2 313,1 385,1 373,2 361,2 349,2 337,1 325,2 313,2 301,1 373,2 361,2 349,2 337,2 325,1
313,2 301,2 289,1 361,3 349,2 337,2 325,2 313,1 301,2 289,2 277,1 361,2 349,2 337,2 325,2 313,2
301,2 289,2 277,1 265,1 -481,1 -457,1 -433,1 -445,1 -433,1 -409,1 -433,1 -421,1 -409,1 -385,1
-421,1 -409,1 -397,1 -385,1 -361,1 -409,1 -397,2 -373,1 -361,1 481,1 -397,2 -385,1 481,1 445,1
433,1 421,1 -385,1 469,1 445,1 433,1 421,1 409,1 397,1 385,1 445,1 433,1 421,1 409,2 397,1 385,1
373,1 361,1 421,2 409,1 397,1 385,2 373,1 361,1 349,2 409,1 397,2 385,1 373,2 361,2 349,1 337,2
397,2 385,1 373,2 361,2 349,1 337,2 325,1 313,1 385,2 373,2 361,2 349,1 337,2 325,2 313,1 301,1
373,3 361,2 349,1 337,2 325,2 313,2 301,2 373,2 361,2 349,2 337,2 325,1 313,2 301,2 289,2 361,3
349,2 337,2 325,2 313,2 301,1 289,2 277,2 -481,1 -469,1 -445,1 -457,1 -433,1 -409,1 -445,1
-421,1 -409,1 -385,1 -421,2 -397,1 -385,1 -373,1 -409,2 -397,1 -385,1 -373,1 481,1 -397,2 -385,1
481,1 457,1 433,1 421,1 -397,1 469,1 457,1 445,1 421,1 409,1 397,2 445,2 433,1 421,1 409,1 397,1
385,1 373,2 433,1 421,1 409,2 397,1 385,1 373,2 361,1 349,1 409,2 397,2 385,1 373,2 361,1 349,2
337,1 397,2 385,2 373,2 361,1 349,2 337,1 325,2 385,3 373,1 361,2 349,2 337,2 325,1 313,2 385,1
373,2 361,2 349,2 337,2 325,2 313,1 301,2 373,2 361,2 349,2 337,2 325,2 313,2 301,2 289,1 373,1
361,3 349,2 337,2 325,2 313,1 301,2 289,2 277,1 -397,1 -373,1 -361,2 -349,1 -337,1 -349,2 -325,1
-313,1 -337,2 -325,1 397,1 373,1 421,1 397,1 385,1 361,1 349,1 337,1 373,2 361,1 349,1 337,1
325,1 313,1 361,1 349,1 337,2 325,1 313,2 301,1 349,1 337,2 325,1 313,2 301,1 289,2 -409,1
-385,1 -361,1 -373,1 -361,1 -337,1 -349,2 -337,1 -313,1 -337,2 433,1 397,1 373,1 421,1 397,1
385,1 373,1 361,1 349,1 385,1 373,1 361,1 349,1 337,2 325,1 361,2 349,1 337,1 325,2 313,1 301,1
349,1 337,2 325,2 313,1 301,2 289,1 -409,1 -385,1 -373,2 -361,1 -349,1 -361,1 -349,1 -337,1
-325,1 -337,2 421,1 397,1 385,1 421,1 397,1 385,1 373,1 361,1 349,1 385,1 373,1 361,2 349,1
337,1 325,1 361,2 349,1 337,2 325,1 313,2 -421,1 -397,1 -373,2 -361,1 -349,1 -361,2 -349,1
-325,1 -349,2 421,1 397,1 385,1 421,1 409,1 385,1 373,1 361,1 349,1 385,2 373,1 361,1 349,1
337,2 373,1 361,1 349,2 337,1 325,2 313,1 -433,1 -397,1 -373,1 -385,1 -373,1 -349,1 -361,2
-349,1 -337,1 -349,2 421,1 409,1 385,1 421,1 409,1 397,1 385,1 373,1 361,1 385,2 373,1 361,1
349,2 337,1 373,1 361,2 349,1 337,2 325,1 313,1 -433,1 -409,1 -385,2 -373,1 -361,1 -373,1 -361,1
-349,1 -337,1 -361,2 433,1 409,1 397,1 421,1 409,1 397,1 385,1 373,1 361,1 397,1 385,1 373,2
361,1 349,1 337,1 -445,1 -409,1 -385,1 -397,1 -385,1 -361,1 -373,2 -361,1 -337,1 -361,1 457,1
433,1 409,1 397,1 421,1 409,1 397,1 385,1 373,2 397,1 385,2 373,1 361,1 349,2 -445,1 -421,1
-397,2 -385,1 -373,1 -385,1 -373,1 -361,1 -349,1 -361,1 457,1 433,1 421,1 397,1 421,2 409,1
397,1 385,1 373,1 -457,1 -421,1 -397,2 -385,1 -373,1 -385,2 -373,1 -349,1 -373,1 457,1 433,1
421,1 409,1 433,1 421,1 409,1 397,1 385,1 373,1 -469,1 -433,1 -409,2 -397,1 -373,1 -385,2 -373,1
-361,1 -373,1 457,1 445,1 421,1 409,1 433,1 421,1 409,1 397,1 385,2 -469,1 -433,1 -409,2 -397,1
-385,1 -397,2 -385,1 -361,1 -385,1 457,1 445,1 433,1 421,1 433,1 421,2 409,1 397,1 385,1 -481,1
-445,1 -421,2 -409,1 -385,1 -397,2 -385,1 -373,1 -385,1 469,1 445,1 433,1 421,1 -1,64 1,2 -1,9
1,3 -1,11 1,2 -1,10 1,4 -1,9 1,6 -1,8 1,8 -1,8 1,9 -1,7 1,11 -1,6 1,13 -1,6 1,14 -1,5 1,16 -1,5
1,17 -1,5 1,18 -1,4 1,20 -1,4 1,21 -1,4 1,22 -1,3 1,21 -1,4 1,18 -1,3 1,17 -1,3 1,15 -1,3 1,14
-1,3 1,12 -1,3 1,11 -1,2 1,11 -1,2 1,10 -1,2 1,7 -1,2 1,7 -1,2 1,6 -1,2 1,5 -1,2 1,4 -1,2 1,4
-1,1 1,4 -1,1 1,4 -1,1 1,3 -1,1 1,3 -1,1 1,2 -1,1 1,2 -1,1 1,2 -1,1 1,1 -1,1 1,9 -193,2 -205,1
-193,1 -205,1 -217,1 -193,2 -217,1 -229,1 -193,2 -205,1 -217,1 -253,1 -193,1 -205,1 -217,1
-229,1 -241,1 -253,1 -205,2 -217,1 -241,2 -253,2 -205,1 -217,1 -229,1 -241,1 -253,4 -205,1
-217,1 -229,1 -253,6 -217,1 -229,1 -241,1 -253,7 -205,1 -229,1 -241,1 -253,7 229,1 -205,1 -229,1
-253,7 217,1 253,2 -253,12 253,1 -253,11 253,3 -253,10 253,5 -253,9 253,7 -253,8 253,9 -253,7
265,1 253,10 -253,7 253,12 -253,6 253,14 -253,6 253,15 -253,5 265,1 253,16 -253,5 253,18 -253,4
301,1 253,19 -277,1 -253,3 253,21 -313,1 -253,3 253,22 -349,1 -253,2 325,1 253,21 -301,1 -253,2
361,1 253,19 -313,1 -253,2 313,1 253,17 -313,1 -253,2 277,1 253,16 -325,1 -253,2 253,15 -337,1
-253,1 373,1 253,14 -289,1 -253,1 361,1 253,12 -313,1 -253,1 325,1 253,11 -337,1 -253,1 301,1
253,10 -253,2 289,1 253,8 -253,2 253,8 -253,1 409,1 253,7 -253,1 385,1 253,6 -265,1 361,1 253,6
-277,1 349,1 253,5 -277,1 325,1 253,5 -289,1 301,1 253,4 -265,1 265,1 253,3 -265,1 253,4 433,1
253,3 421,1 253,3 409,1 253,3 385,1 253,2 361,1 253,2 337,1 253,2 301,1 253,2 277,1 253,5 -193,2
-205,1 -181,1 -205,1 -217,1 -193,2 -217,1 -241,1 -193,2 -205,1 -229,1 -253,1 -193,1 -205,1
-217,1 -229,1 -241,1 -253,1 -205,2 -217,1 -241,1 -253,3 -205,1 -217,1 -229,1 -253,5 -217,1
-229,1 -241,1 -253,6 -217,1 -229,1 -241,1 -253,7 -217,1 -241,1 -253,8 241,1 -217,1 -241,1 -253,7
217,1 253,2 -253,12 253,1 -253,10 241,1 253,3 -253,10 253,5 -253,9 253,7 -253,8 253,9 -253,7
253,11 -253,6 277,1 253,12 -253,5 313,1 253,14 -253,5 277,1 253,15 -253,4 313,1 253,17 -253,4
289,1 253,18 -253,3 337,1 265,1 253,19 -253,3 313,1 253,21 -265,1 -253,1 373,1 289,1 253,22
-277,1 -253,1 349,1 277,1 253,22 -265,1 -253,1 373,1 289,1 253,20 -265,1 -253,1 349,1 265,1
253,18 -265,1 -253,1 325,1 253,18 -277,1 397,1 313,1 253,16 -277,1 385,1 289,1 253,15 -253,1
373,1 289,1 253,13 -265,1 361,1 265,1 253,12 433,1 349,1 253,12 409,1 337,1 253,10 397,1 325,1
253,9 397,1 313,1 253,8 385,1 301,1 253,7 373,1 289,1 253,7 373,1 277,1 253,6 361,1 265,1 253,5
361,1 253,6 337,1 253,5 325,1 253,5 325,1 253,4 313,1 253,4 313,1 253,3 301,1 253,3 289,1 253,3
277,1 253,9 -193,2 -205,1 -181,1 -205,1 -217,1 -193,2 -217,1 -241,1 -193,2 -217,1 -229,1 -253,1
-193,1 -205,1 -217,1 -241,1 -253,2 -205,1 -217,1 -229,1 -241,1 -253,3 -205,1 -217,1 -229,1
-253,5 -217,1 -229,1 -241,1 -253,6 -217,1 -241,1 -253,8 -217,1 -241,1 -253,8 253,1 -229,1 -253,8
229,1 253,2 -253,12 253,1 -253,10 253,4 -253,9 253,6 -253,8 253,8 -253,7 277,1 253,9 -253,6
289,1 253,11 -253,5 313,1 265,1 253,12 -253,5 277,1 253,14 -253,4 313,1 253,16 -253,3 337,1
289,1 253,17 -253,3 313,1 265,1 253,18 -253,2 349,1 301,1 253,20 -253,2 337,1 289,1 253,21
-253,1 373,1 325,1 277,1 253,22 -253,1 361,1 313,1 253,24 -253,1 373,1 325,1 265,1 253,21 397,1
361,1 313,1 253,20 385,1 349,1 301,1 253,19 385,1 337,1 277,1 253,17 373,1 325,1 277,1 253,16
373,1 325,1 265,1 253,14 361,1 313,1 253,14 361,1 313,1 253,13 349,1 301,1 253,11 349,1 289,1
253,10 337,1 289,1 253,9 337,1 277,1 253,8 325,1 265,1 253,7 325,1 265,1 253,7 313,1 253,7 313,1
253,7 301,1 253,6 301,1 253,5 289,1 253,5 289,1 253,5 277,1 253,4 277,1 253,4 265,1 253,4 -193,2
-205,1 -169,1 -205,1 -217,1 -181,1 -193,1 -217,1 -241,1 -181,1 -193,1 -217,1 -229,1 -253,1
-193,1 -205,1 -217,1 -241,1 -253,2 -193,1 -217,1 -229,1 -253,4 -205,1 -217,1 -241,1 -253,5
-217,1 -229,1 -253,7 -217,1 -241,1 -253,8 -229,1 -253,9 253,1 -229,1 -253,8 241,1 253,2 -253,11
253,2 -253,10 253,4 -253,9 253,6 -253,8 253,8 -253,7 265,1 253,9 -253,6 277,1 253,11 -253,5
289,1 253,13 -253,4 313,1 277,1 253,14 -253,3 325,1 289,1 253,16 -253,2 349,1 313,1 277,1 253,17
-253,1 373,1 337,1 301,1 265,1 253,18 -253,1 349,1 325,1 289,1 253,20 373,1 349,1 313,1 277,1
253,21 361,1 337,1 301,1 265,1 253,22 361,1 337,1 289,1 253,24 361,1 337,1 301,1 265,1 253,22
361,1 325,1 289,1 253,22 349,1 325,1 277,1 253,20 349,1 313,1 277,1 253,18 337,1 301,1 265,1
253,17 337,1 301,1 265,1 253,15 337,1 301,1 253,15 337,1 289,1 253,14 325,1 289,1 253,12 313,1
277,1 253,11 313,1 277,1 253,10 313,1 265,1 253,9 301,1 265,1 253,8 301,1 253,9 301,1 253,8
301,1 253,8 289,1 253,7 277,1 253,6 277,1 253,6 277,1 253,5 277,1 253,5 -193,1 -181,1 -205,1
-169,1 -205,1 -229,1 -181,1 -193,1 -217,1 -253,1 -181,1 -193,1 -217,1 -241,1 -253,1 -181,1
-205,1 -217,1 -241,1 -253,2 -193,1 -217,1 -229,1 -253,4 -217,1 -229,1 -241,1 -253,5 -217,1
-241,1 -253,7 -241,1 -253,9 -241,1 -253,9 253,1 -253,9 253,3 -253,11 253,2 -253,10 253,4 -253,8
289,1 253,6 -253,7 289,1 253,8 -253,6 289,1 253,10 -253,4 337,1 301,1 265,1 253,11 -253,3 337,1
313,1 277,1 253,13 -253,2 349,1 313,1 289,1 265,1 253,14 -253,1 361,1 337,1 301,1 277,1 253,16
361,1 349,1 325,1 301,1 265,1 253,17 361,1 337,1 313,1 289,1 253,19 349,1 325,1 301,1 277,1
253,20 337,1 325,1 289,1 265,1 253,21 337,1 313,1 289,1 253,23 337,1 313,1 277,1 253,24 337,1
313,1 289,1 253,25 337,1 313,1 277,1 253,23 325,1 301,1 265,1 253,21 325,1 301,1 265,1 253,19
313,1 289,1 253,19 313,1 289,1 253,17 313,1 289,1 253,16 313,1 277,1 253,15 301,1 277,1 253,13
301,1 265,1 253,12 301,1 265,1 253,11 289,1 253,11 289,1 253,10 289,1 253,9 289,1 253,9 277,1
253,8 277,1 253,7 265,1 253,7 265,1 253,6 -193,2 -205,1 -169,1 -205,1 -229,1 -181,1 -193,1
-229,1 -253,1 -181,1 -205,1 -229,1 -241,1 -253,1 -193,1 -217,1 -229,1 -253,3 -205,1 -229,1
-241,1 -253,4 -229,1 -241,1 -253,6 -241,1 -253,28 253,1 -253,9 253,3 -253,11 253,2 -253,9 265,1
253,4 -253,7 313,1 265,1 253,6 -253,6 301,1 265,1 253,8 -253,4 337,1 301,1 277,1 253,10 -253,3
337,1 301,1 289,1 253,12 -253,1 361,1 337,1 313,1 289,1 265,1 253,13 349,1 337,1 325,1 301,1
277,1 253,15 337,1 325,1 313,1 289,1 265,1 253,16 337,1 325,1 301,1 277,1 253,18 337,1 313,1
289,1 277,1 253,19 325,1 313,1 289,1 265,1 253,20 325,1 301,1 277,1 253,22 313,1 301,1 277,1
253,23 313,1 289,1 265,1 253,24 313,1 301,1 277,1 253,25 313,1 289,1 265,1 253,24 313,1 289,1
265,1 253,22 301,1 277,1 253,21 301,1 277,1 253,20 301,1 277,1 253,18 301,1 277,1 253,17 289,1
265,1 253,16 289,1 265,1 253,13 289,1 265,1 253,12 277,1 253,13 277,1 253,12 277,1 253,11 277,1
253,10 277,1 253,10 265,1 253,9 265,1 253,8 -193,2 -217,1 -169,1 -217,1 -241,1 -181,1 -205,1
-241,1 -253,1 -193,1 -217,1 -241,1 -253,2 -217,1 -229,1 -241,1 -253,3 -229,1 -253,42 265,1 253,1
-253,8 289,1 253,3 -253,10 265,1 253,2 -253,8 289,1 253,5 -253,6 313,1 277,1 253,7 -253,4 337,1
301,1 277,1 253,9 -253,2 349,1 325,1 301,1 289,1 265,1 253,10 349,1 337,1 325,1 313,1 289,1
277,1 253,12 337,1 325,1 313,1 301,1 277,1 253,14 325,2 301,1 289,1 265,1 253,15 325,1 313,1
301,1 277,1 253,17 313,1 301,1 289,1 265,1 253,18 313,1 301,1 277,1 265,1 253,19 313,1 289,1
277,1 253,21 301,1 289,1 265,1 253,22 301,1 289,1 265,1 253,23 301,1 277,1 265,1 253,24 301,1
289,1 265,1 253,25 301,1 277,1 253,26 289,1 277,1 253,24 289,1 265,1 253,22 289,1 265,1 253,21
289,1 265,1 253,19 277,1 265,1 253,18 277,1 253,17 277,1 253,15 277,1 253,14 277,1 253,13 265,1
253,13 265,1 253,12 265,1 253,11 265,1 253,10 265,1 253,10 -205,2 -229,1 -181,1 -217,1 -241,1
-205,1 -217,1 -241,1 -253,1 -217,1 -229,1 -253,3 -229,1 -253,48 253,2 -253,8 253,4 -253,8 325,1
277,1 253,3 -253,6 325,1 301,1 277,1 253,5 -253,4 337,1 313,1 289,1 265,1 253,7 -253,2 337,1
325,1 301,1 289,1 277,1 253,9 337,1 325,1 313,1 301,1 289,1 277,1 253,11 325,2 313,1 301,1 277,1
265,1 253,12 325,1 313,1 301,1 289,1 265,1 253,14 313,1 301,1 289,1 277,1 265,1 253,15 313,1
301,1 289,1 265,1 253,17 301,1 289,1 277,1 265,1 253,18 301,1 289,1 277,1 253,20 289,2 265,1
253,21 289,1 277,1 265,1 253,22 289,1 277,1 253,24 289,1 277,1 253,25 289,1 277,1 253,26 289,1
265,1 253,27 277,1 265,1 253,25 277,1 265,1 253,23 277,1 265,1 253,21 277,1 253,21 277,1 253,19
277,1 253,18 265,1 253,16 265,1 253,15 265,1 253,14 265,1 253,52 -205,2 -229,1 -181,1 -229,1
-253,1 -217,1 -229,1 -253,2 -229,1 -241,1 -253,42 289,1 -253,8 277,1 253,2 -253,7 289,1 253,4
-253,7 325,1 301,1 265,1 253,3 -253,4 349,1 325,1 301,1 289,1 265,1 253,5 -253,2 337,1 325,1
313,1 301,1 277,1 265,1 253,7 337,1 325,1 313,2 301,1 277,1 265,1 253,9 325,1 313,2 301,1 289,1
265,1 253,11 313,2 301,1 289,1 277,1 265,1 253,12 313,1 301,1 289,1 277,1 265,1 253,14 301,2
289,1 277,1 253,16 301,1 289,1 277,1 265,1 253,17 289,2 277,1 253,19 289,1 277,1 265,1 253,20
289,1 277,1 265,1 253,21 289,1 277,1 253,23 277,1 265,1 253,24 277,1 265,1 253,25 277,1 265,1
253,26 277,1 265,1 253,27 277,1 265,1 253,26 277,1 253,25 265,1 253,23 265,1 253,22 265,1 253,20
265,1 253,19 265,1 253,17 265,1 253,16 265,1 253,44 -217,1 -205,1 -241,1 -193,1 -241,1 -253,1
-229,1 -241,1 -253,2 -241,1 -253,43 265,1 -253,7 313,1 265,1 253,2 -253,6 301,1 277,1 253,4
-253,5 349,1 325,1 301,1 289,1 265,1 253,3 -253,2 361,1 337,1 325,1 313,1 289,1 277,1 265,1
253,5 337,1 325,2 313,1 301,1 289,1 277,1 265,1 253,7 325,1 313,2 301,1 289,1 277,1 265,1 253,9
313,2 301,1 289,1 277,1 265,1 253,11 301,2 289,1 277,1 265,1 253,13 301,2 289,1 277,1 265,1
253,14 301,1 289,1 277,1 265,1 253,16 289,2 277,1 265,1 253,17 289,1 277,1 265,1 253,19 289,1
277,1 265,1 253,20 277,2 265,1 253,21 277,1 265,1 253,23 277,1 265,1 253,24 277,1 265,1 253,25
277,1 265,1 253,26 277,1 265,1 253,27 277,1 265,1 253,27 265,1 253,26 265,1 253,24 265,1 253,23
265,1 253,21 265,1 253,20 265,1 253,69 -217,2 -241,1 -205,1 -241,1 -253,1 -241,1 -253,46 301,1
265,1 -253,7 289,1 265,1 253,2 -253,6 301,1 277,1 253,4 -253,4 337,1 325,1 313,1 301,1 277,1
265,1 253,3 349,1 337,1 325,2 313,1 301,1 289,1 277,1 265,1 253,5 325,2 313,1 301,2 289,1 277,1
265,1 253,7 313,2 301,1 289,2 277,1 265,1 253,9 313,1 301,2 289,1 277,1 265,1 253,11 301,2 289,1
277,1 265,1 253,13 301,1 289,2 277,1 265,1 253,14 289,2 277,1 265,1 253,16 289,1 277,2 265,1
253,17 289,1 277,1 265,1 253,19 289,1 277,1 265,1 253,20 277,2 265,1 253,21 277,1 265,1 253,23
277,1 265,1 253,24 277,1 265,1 253,25 277,1 265,1 253,26 277,1 265,1 253,27 265,2 253,28 265,1
253,27 265,1 253,26 265,1 253,24 265,1 253,22 265,1 253,21 265,1 253,38 -217,2 -253,1 -217,1
-253,49 289,1 265,1 -253,6 313,1 289,1 265,1 253,2 -253,5 313,1 289,1 265,1 253,4 -253,2 349,1
337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,3 325,3 313,1 301,2 289,1 277,1 265,1 253,5 313,3
301,1 289,2 277,1 265,1 253,7 313,1 301,2 289,2 277,1 265,1 253,9 301,2 289,2 277,1 265,1 253,11
301,1 289,2 277,1 265,1 253,13 289,2 277,2 265,1 253,14 289,2 277,1 265,1 253,16 289,1 277,2
265,1 253,17 289,1 277,1 265,1 253,19 277,2 265,1 253,20 277,1 265,2 253,21 277,1 265,1 253,23
277,1 265,1 253,24 277,1 265,1 253,25 277,1 265,1 253,26 277,1 265,1 253,27 265,2 253,28 265,1
253,28 265,1 253,27 265,1 253,25 265,1 253,24 265,1 253,22 265,1 253,20 -217,2 -253,1 -217,1
-253,48 325,1 289,1 265,1 -253,6 313,1 289,1 265,1 253,2 -253,4 337,1 301,1 289,1 277,1 253,4
349,1 337,2 325,1 313,2 301,1 289,1 277,1 265,1 253,3 325,2 313,2 301,2 289,1 277,1 265,1 253,5
313,2 301,2 289,2 277,1 265,1 253,7 301,3 289,2 277,1 265,1 253,9 301,2 289,2 277,1 265,1 253,11
301,1 289,2 277,1 265,2 253,12 289,2 277,2 265,1 253,14 289,2 277,1 265,1 253,16 289,1 277,2
265,1 253,17 289,1 277,1 265,1 253,19 277,2 265,1 253,20 277,2 265,1 253,21 277,1 265,1 253,23
277,1 265,1 253,24 277,1 265,1 253,25 277,1 265,1 253,26 277,1 265,1 253,27 265,2 253,28 265,1
253,30 265,1 253,28 265,1 253,26 265,1 253,25 265,1 253,23 265,1 253,21 -217,1 -229,1 -253,1
-229,1 -253,48 313,1 289,1 265,1 -253,5 325,1 301,1 289,1 277,1 253,2 -253,4 325,1 301,1 289,1
277,1 253,4 337,2 325,2 313,2 301,1 289,1 277,1 265,1 253,3 325,1 313,3 301,2 289,1 277,1 265,1
253,5 313,2 301,2 289,2 277,1 265,1 253,7 301,3 289,2 277,1 265,1 253,9 301,2 289,2 277,1 265,1
253,11 301,1 289,2 277,1 265,2 253,12 289,2 277,2 265,1 253,14 289,2 277,1 265,2 253,15 289,1
277,2 265,1 253,17 289,1 277,1 265,2 253,18 277,2 265,1 253,20 277,2 265,1 253,21 277,1 265,2
253,22 277,1 265,1 253,24 277,1 265,1 253,25 277,1 265,1 253,26 277,1 265,1 253,27 277,1 265,1
253,28 265,2 253,29 265,1 253,29 265,1 253,27 265,1 253,26 265,1 253,25 -217,1 -229,1 -253,1
-241,1 -253,40 325,1 -253,6 349,1 313,1 289,1 277,1 -253,5 325,1 301,1 289,1 277,1 253,2 -253,3
337,1 325,1 301,1 289,1 277,1 265,1 253,3 337,1 325,3 313,2 301,1 289,1 277,2 253,3 313,4 301,2
289,1 277,1 265,1 253,5 313,2 301,2 289,2 277,1 265,1 253,7 301,3 289,2 277,1 265,1 253,9 301,2
289,2 277,1 265,2 253,10 301,1 289,2 277,2 265,1 253,12 289,3 277,1 265,1 253,14 289,2 277,2
265,1 253,15 289,2 277,1 265,1 253,17 289,1 277,2 265,1 253,18 289,1 277,1 265,2 253,19 277,2
265,1 253,21 277,2 265,1 253,22 277,1 265,2 253,23 277,1 265,1 253,25 277,1 265,2 253,25 277,1
265,1 253,27 277,1 265,1 253,28 277,1 265,1 253,29 277,1 265,1 253,29 265,2 253,28 265,2 253,26
265,1 253,26 -217,1 -229,1 -253,42 325,1 -253,6 337,1 313,1 289,1 277,1 -253,4 349,1 325,1 301,1
289,1 277,1 265,1 253,1 -253,2 361,1 337,1 313,1 301,1 289,1 277,1 265,1 253,3 325,4 313,2 301,1
289,2 277,1 265,1 253,2 313,4 301,2 289,1 277,1 265,2 253,4 313,2 301,2 289,2 277,1 265,2 253,6
301,3 289,2 277,1 265,2 253,8 301,2 289,2 277,2 265,1 253,10 301,2 289,1 277,2 265,1 253,12
301,1 289,2 277,1 265,2 253,13 289,2 277,2 265,1 253,15 289,2 277,1 265,2 253,16 289,1 277,2
265,1 253,18 289,1 277,2 265,1 253,19 277,2 265,2 253,20 277,2 265,1 253,22 277,2 265,1 253,23
277,1 265,2 253,24 277,2 265,1 253,25 277,1 265,2 253,26 277,1 265,1 253,28 277,1 265,1 253,29
277,1 265,1 253,30 277,1 265,1 253,29 277,1 265,1 253,27 277,1 265,1 253,26 -229,1 -253,42 349,1
313,1 -253,5 361,1 325,1 313,1 289,1 277,1 -253,4 337,1 313,1 301,1 289,1 277,1 265,1 253,1
-253,2 349,1 325,1 313,1 301,1 289,1 277,1 265,1 253,3 325,3 313,3 301,1 289,2 277,1 265,1 253,2
313,4 301,2 289,1 277,2 265,1 253,4 313,2 301,2 289,2 277,2 265,1 253,6 301,3 289,2 277,2 265,1
253,8 301,2 289,2 277,2 265,1 253,10 301,2 289,2 277,1 265,2 253,11 301,1 289,2 277,2 265,1
253,13 289,2 277,2 265,1 253,15 289,2 277,2 265,1 253,16 289,1 277,2 265,2 253,17 289,1 277,2
265,1 253,19 289,1 277,1 265,2 253,20 277,2 265,2 253,21 277,2 265,1 253,23 277,2 265,1 253,24
277,2 265,1 253,25 277,2 265,1 253,26 277,1 265,2 253,27 277,1 265,1 253,29 277,1 265,1 253,30
277,1 265,1 253,30 277,1 265,1 253,29 277,1 265,1 253,27 -229,1 -253,42 337,1 313,1 -253,5 349,1
325,1 313,1 301,1 289,1 -253,3 349,1 337,1 313,1 301,1 289,2 265,1 253,1 373,1 361,1 337,1 325,1
313,1 301,2 289,1 277,1 265,1 253,2 325,3 313,3 301,2 289,1 277,1 265,1 253,2 313,4 301,2 289,2
277,1 265,1 253,4 313,2 301,3 289,2 277,1 265,1 253,6 301,3 289,2 277,2 265,1 253,8 301,3 289,2
277,1 265,2 253,9 301,2 289,2 277,2 265,1 253,11 301,1 289,2 277,2 265,1 253,13 289,3 277,1
265,2 253,14 289,2 277,2 265,1 253,16 289,2 277,2 265,1 253,17 289,1 277,2 265,2 253,18 289,1
277,2 265,1 253,20 289,1 277,1 265,2 253,21 277,2 265,2 253,22 277,2 265,1 253,24 277,2 265,2
253,24 277,2 265,1 253,26 277,2 265,1 253,27 277,2 265,1 253,28 277,1 265,2 253,29 277,1 265,2
253,30 277,1 265,1 253,30 277,1 265,1 253,29 -241,1 -253,42 337,1 313,1 -253,4 373,1 337,1 325,1
313,1 301,1 289,1 -253,2 373,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 361,1 349,1 337,1
325,1 313,1 301,2 289,1 277,1 265,1 253,2 325,3 313,3 301,2 289,1 277,2 265,1 253,1 313,4 301,2
289,2 277,1 265,2 253,3 313,2 301,3 289,2 277,1 265,2 253,5 301,4 289,2 277,1 265,2 253,7 301,3
289,2 277,2 265,1 253,9 301,2 289,2 277,2 265,1 253,11 301,1 289,3 277,1 265,2 253,12 301,1
289,2 277,2 265,1 253,14 289,3 277,1 265,2 253,15 289,2 277,2 265,1 253,17 289,2 277,1 265,2
253,18 289,1 277,2 265,2 253,19 289,1 277,2 265,1 253,21 289,1 277,2 265,1 253,22 289,1 277,1
265,2 253,23 289,1 277,2 265,1 253,24 289,1 277,1 265,2 253,25 277,2 265,1 253,27 277,2 265,1
253,28 277,2 265,1 253,29 277,2 265,1 253,30 277,1 265,2 253,29 277,1 265,2 253,28 -253,42 361,1
337,1 325,1 -253,4 361,1 337,1 325,1 313,1 301,1 289,1 -253,2 361,1 349,1 337,1 325,1 313,1
301,1 289,1 277,1 265,1 361,1 349,1 337,1 325,2 313,1 301,1 289,1 277,1 265,1 253,2 325,4 313,3
301,1 289,2 277,1 265,1 253,1 325,1 313,4 301,2 289,2 277,1 265,1 253,3 313,3 301,2 289,2 277,2
265,1 253,5 313,2 301,2 289,2 277,2 265,1 253,7 301,3 289,3 277,1 265,2 253,8 301,3 289,2 277,1
265,2 253,10 301,2 289,2 277,2 265,1 253,12 301,1 289,3 277,1 265,2 253,13 301,1 289,2 277,2
265,1 253,15 289,3 277,1 265,2 253,16 289,2 277,2 265,1 253,18 289,2 277,2 265,1 253,19 289,2
277,1 265,2 253,20 289,2 277,1 265,2 253,21 289,1 277,2 265,1 253,23 289,1 277,2 265,1 253,24
289,1 277,2 265,1 253,25 289,1 277,2 265,1 253,26 289,1 277,1 265,2 253,27 289,1 277,1 265,1
253,29 277,2 265,1 253,30 277,2 265,1 253,29 277,2 265,1 253,28 -253,42 361,1 337,1 325,1 -253,4
361,1 349,1 325,1 313,2 301,1 -253,1 385,1 361,1 349,1 337,1 325,1 313,1 301,2 289,1 277,1 361,1
349,1 337,2 325,1 313,1 301,2 289,1 277,1 265,1 253,1 325,4 313,3 301,2 289,1 277,2 265,1 325,2
313,3 301,2 289,2 277,1 265,2 253,2 313,4 301,2 289,2 277,1 265,2 253,4 313,2 301,3 289,2 277,1
265,2 253,6 313,1 301,3 289,2 277,2 265,1 253,8 301,3 289,2 277,2 265,1 253,10 301,3 289,2 277,1
265,2 253,11 301,2 289,2 277,2 265,1 253,13 301,2 289,2 277,1 265,2 253,14 301,1 289,2 277,2
265,1 253,16 301,1 289,2 277,2 265,1 253,17 289,3 277,1 265,2 253,18 289,2 277,2 265,1 253,20
289,2 277,2 265,1 253,21 289,2 277,1 265,2 253,22 289,2 277,2 265,1 253,23 289,2 277,1 265,2
253,24 289,2 277,1 265,1 253,26 289,1 277,2 265,1 253,27 289,1 277,2 265,1 253,28 289,1 277,2
265,1 253,29 289,1 277,1 265,2 253,28 -289,1 -277,1 -253,1 -265,1 -253,30 337,1 325,1 -253,3
361,1 337,1 325,1 313,1 301,1 289,1 361,1 349,1 337,1 325,1 313,1 301,2 289,1 277,1 265,1 337,1
325,1 313,2 301,1 289,2 277,1 265,1 253,2 313,2 301,2 289,2 277,1 265,2 253,3 313,3 301,3 289,2
277,2 265,1 253,2 301,3 289,3 277,2 265,2 253,4 289,4 277,3 265,1 253,7 289,3 277,2 265,2 253,9
289,1 277,3 265,2 253,11 277,3 265,3 253,12 277,3 265,2 253,14 277,2 265,2 253,16 277,2 265,2
253,17 277,1 265,2 253,19 277,1 265,2 253,20 265,3 253,21 265,2 253,23 265,2 253,24 265,2 253,25
265,2 253,26 265,2 253,27 265,2 253,28 265,1 253,30 265,1 253,31 -289,1 -277,1 -253,1 -265,1
-253,30 349,1 325,1 -253,3 361,1 337,1 325,1 313,1 301,1 289,1 361,1 349,1 337,1 325,2 313,1
301,1 289,1 277,2 337,1 325,2 313,1 301,2 289,1 277,2 265,1 253,1 325,1 313,2 301,2 289,1 277,2
265,1 253,3 313,4 301,3 289,2 277,1 265,2 253,1 301,4 289,3 277,2 265,1 253,4 301,2 289,3 277,2
265,2 253,6 289,4 277,2 265,2 253,8 289,2 277,3 265,2 253,10 289,1 277,3 265,2 253,12 277,3
265,3 253,13 277,3 265,2 253,15 277,2 265,3 253,16 277,2 265,2 253,18 277,2 265,2 253,19 277,1
265,2 253,21 277,1 265,2 253,22 277,1 265,2 253,23 277,1 265,2 253,24 277,1 265,2 253,25 265,3
253,26 265,2 253,28 265,2 253,29 265,2 253,30 -301,1 -289,1 -253,1 -265,1 -253,2 -265,1 -253,27
349,1 337,1 -253,3 361,1 349,1 337,1 325,1 313,1 301,1 361,1 349,2 337,1 325,1 313,1 301,2 289,1
277,1 337,2 325,1 313,2 301,2 289,1 277,1 265,2 325,2 313,2 301,1 289,2 277,2 265,1 253,2 325,1
313,4 301,3 289,2 277,1 265,1 253,1 313,2 301,3 289,3 277,2 265,1 253,3 301,3 289,3 277,2 265,2
253,5 301,1 289,4 277,2 265,2 253,7 289,4 277,2 265,2 253,9 289,2 277,3 265,2 253,11 289,2 277,2
265,2 253,13 289,1 277,3 265,2 253,14 277,3 265,2 253,16 277,3 265,2 253,17 277,2 265,2 253,19
277,2 265,2 253,20 277,2 265,2 253,21 277,2 265,2 253,22 277,1 265,2 253,24 277,2 265,1 253,25
277,1 265,2 253,26 277,1 265,2 253,27 277,1 265,2 253,28 277,1 265,2 253,29 -313,1 -289,1 -265,1
-289,1 -265,1 -253,1 -277,1 -265,1 -253,2 -265,2 -253,3 -265,1 -253,27 325,1 313,1 -253,4 349,1
325,1 313,1 301,1 289,1 277,1 -253,1 361,1 337,1 325,1 313,2 301,1 289,1 277,1 265,1 253,1 337,1
325,2 313,1 301,1 289,2 277,1 265,2 253,2 325,2 313,3 301,2 289,2 277,2 265,1 253,1 313,1 301,3
289,3 277,2 265,2 253,3 301,2 289,3 277,2 265,2 253,6 289,3 277,3 265,2 253,8 289,1 277,3 265,3
253,10 277,3 265,3 253,12 277,2 265,3 253,14 277,1 265,3 253,16 277,1 265,2 253,18 265,3 253,19
265,3 253,20 265,2 253,22 265,2 253,23 265,2 253,24 265,2 253,25 265,2 253,26 265,2 253,27 265,1
253,29 -313,1 -301,1 -265,1 -289,1 -265,1 -253,1 -289,1 -265,1 -253,2 -277,1 -265,1 -253,3
-265,2 -253,4 -265,1 -253,20 361,1 337,1 313,1 -253,4 349,1 337,1 325,1 313,1 301,1 289,1 -253,1
361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,2 265,1 337,2 325,1 313,1 301,2 289,1 277,2 265,1
253,2 325,3 313,3 301,2 289,2 277,1 265,2 313,2 301,3 289,3 277,2 265,1 253,3 301,3 289,3 277,2
265,2 253,5 289,4 277,3 265,2 253,7 289,2 277,3 265,2 253,10 277,4 265,2 253,12 277,3 265,3
253,13 277,2 265,3 253,15 277,2 265,2 253,17 277,1 265,3 253,18 277,1 265,2 253,20 265,3 253,21
265,3 253,22 265,2 253,24 265,2 253,25 265,2 253,26 265,2 253,27 -325,1 -301,1 -277,1 -301,1
-277,1 -253,1 -289,1 -277,1 -253,2 -277,2 -253,3 -277,1 -265,1 -253,4 -265,2 -253,5 -265,1
-253,13 361,1 337,1 325,1 -265,1 -253,3 349,1 337,1 325,1 313,1 301,1 289,1 385,1 361,1 349,1
337,1 325,1 313,2 301,1 289,1 277,1 265,1 337,2 325,2 313,1 301,2 289,1 277,1 265,2 253,1 337,1
325,3 313,3 301,2 289,2 277,1 265,1 313,3 301,3 289,3 277,2 265,1 253,2 301,4 289,3 277,2 265,2
253,4 301,2 289,3 277,2 265,2 253,7 289,3 277,3 265,2 253,9 289,2 277,3 265,2 253,11 289,1 277,3
265,2 253,13 277,3 265,3 253,14 277,3 265,2 253,16 277,2 265,2 253,18 277,2 265,2 253,19 277,1
265,3 253,20 277,1 265,2 253,22 277,1 265,2 253,23 277,1 265,2 253,24 277,1 265,2 253,25 277,1
265,2 253,26 -325,1 -301,1 -277,1 -301,1 -277,1 -253,1 -301,1 -277,1 -265,1 -253,1 -289,1 -277,1
-265,1 -253,2 -277,1 -265,2 -253,3 -265,2 -253,5 -265,2 -253,6 -265,1 -253,5 373,1 337,1 325,1
-265,1 -253,3 361,1 349,1 325,1 313,1 301,2 373,1 361,1 349,1 337,1 325,2 313,1 301,1 289,2
277,1 349,1 337,2 325,1 313,2 301,1 289,2 277,1 265,1 253,1 337,2 325,3 313,2 301,2 289,2 277,2
325,1 313,3 301,3 289,3 277,1 265,2 253,1 313,2 301,3 289,3 277,2 265,2 253,3 301,3 289,3 277,2
265,2 253,6 301,1 289,3 277,3 265,2 253,8 289,3 277,3 265,2 253,10 289,2 277,3 265,2 253,12
289,1 277,3 265,2 253,14 277,3 265,3 253,15 277,3 265,2 253,17 277,3 265,2 253,18 277,2 265,3
253,19 277,2 265,2 253,21 277,2 265,2 253,22 277,2 265,2 253,23 277,2 265,2 253,24 277,1 265,3
253,25 -337,1 -313,1 -289,1 -301,1 -289,1 -265,1 -301,1 -289,1 -265,1 -253,1 -289,2 -265,1
-253,2 -277,2 -265,1 -253,3 -277,1 -265,2 -253,4 -265,2 -253,6 -265,2 -253,4 373,1 349,1 337,1
-265,1 -253,2 385,1 361,1 349,1 337,1 325,1 313,1 301,1 385,1 373,1 361,1 349,1 337,1 325,1
313,2 301,1 289,1 277,1 349,2 337,1 325,2 313,1 301,2 289,1 277,2 265,1 337,4 325,2 313,2 301,2
289,2 277,1 325,3 313,3 301,2 289,2 277,2 265,2 313,3 301,3 289,3 277,2 265,1 253,3 301,4 289,3
277,2 265,2 253,5 301,2 289,3 277,3 265,2 253,7 289,4 277,3 265,2 253,9 289,3 277,3 265,2 253,11
289,2 277,3 265,2 253,13 289,2 277,2 265,3 253,14 289,1 277,3 265,2 253,16 277,3 265,3 253,17
277,3 265,2 253,19 277,3 265,2 253,20 277,3 265,2 253,21 277,2 265,2 253,23 277,3 265,2 253,23
277,2 265,2 253,25 -349,1 -313,1 -289,1 -313,1 -289,1 -265,1 -301,1 -289,1 -277,1 -253,1 -301,1
-289,1 -277,1 -265,1 -253,1 -289,1 -277,2 -265,1 -253,2 -277,2 -265,2 -253,3 -277,1 -265,2
-253,5 -265,2 -253,4 373,1 349,1 337,1 -277,1 -265,1 -253,1 397,1 373,1 349,1 337,1 325,1 313,2
385,1 373,1 361,1 349,1 337,2 325,1 313,1 301,2 289,1 349,2 337,2 325,1 313,2 301,2 289,1 277,1
265,1 349,2 337,3 325,2 313,2 301,2 289,2 325,4 313,3 301,2 289,2 277,2 265,1 313,4 301,3 289,3
277,2 265,1 253,2 313,2 301,3 289,3 277,2 265,2 253,4 301,4 289,2 277,3 265,2 253,6 301,2 289,3
277,3 265,2 253,8 289,4 277,3 265,2 253,10 289,3 277,3 265,2 253,12 289,3 277,2 265,2 253,14
289,2 277,3 265,2 253,15 289,2 277,2 265,2 253,17 289,1 277,3 265,2 253,18 289,1 277,3 265,2
253,19 289,1 277,2 265,2 253,21 289,1 277,2 265,2 253,22 289,1 277,2 265,2 253,23 277,3 265,2
253,24 -325,1 -361,1 -301,1 -349,1 -313,1 -277,1 -337,1 -313,1 -289,1 -277,1 -313,2 -289,2
-253,1 -301,2 -289,1 -277,1 -265,1 -253,1 -301,1 -289,2 -277,1 -265,1 -253,2 -289,2 -277,2
-265,1 -253,3 -289,1 -277,2 -265,2 -253,4 -313,1 -277,1 -265,2 -253,3 337,1 313,1 301,1 -313,1
-301,1 -265,2 349,1 337,1 325,1 313,1 301,1 289,1 277,1 -313,1 361,1 349,1 337,1 325,1 313,1
301,1 289,1 277,2 265,1 253,1 349,2 337,2 325,2 313,2 301,1 289,2 277,2 325,2 313,2 301,3 289,2
277,2 265,2 253,1 301,4 289,2 277,3 265,2 253,4 301,1 289,3 277,3 265,2 253,7 289,2 277,3 265,3
253,9 277,4 265,2 253,12 277,2 265,3 253,14 277,1 265,3 253,16 265,3 253,18 265,3 253,19 265,2
253,21 265,2 253,22 265,2 253,23 265,1 253,25 265,1 253,26 -337,1 -361,1 -313,1 -349,1 -313,1
-289,1 -337,1 -313,1 -301,1 -277,1 -325,1 -313,1 -301,1 -289,1 -265,1 -313,1 -301,2 -289,1
-277,1 -253,1 -301,2 -289,2 -277,1 -265,1 -253,1 -289,3 -277,2 -265,1 -253,2 -289,2 -277,2
-265,2 -253,3 -325,1 -277,2 -265,2 -253,1 373,1 337,1 325,1 313,1 -325,1 -301,1 -277,1 -265,1
349,1 337,1 325,1 313,1 301,1 289,1 277,1 373,1 361,1 349,1 337,1 325,1 313,1 301,2 289,1 277,1
265,2 349,3 337,2 325,2 313,1 301,2 289,2 277,1 325,3 313,2 301,3 289,2 277,2 265,2 313,2 301,3
289,2 277,3 265,2 253,3 301,2 289,3 277,3 265,2 253,6 289,3 277,3 265,3 253,8 289,1 277,4 265,2
253,11 277,3 265,3 253,13 277,2 265,3 253,15 277,1 265,3 253,17 265,4 253,18 265,3 253,20 265,3
253,21 265,2 253,23 265,2 253,24 -337,1 -361,1 -313,1 -361,1 -325,1 -289,1 -349,1 -325,1 -301,1
-289,1 -325,2 -301,1 -289,1 -265,1 -313,2 -301,1 -289,1 -277,1 -253,1 -313,1 -301,1 -289,2
-277,1 -265,1 -253,1 -301,1 -289,3 -277,1 -265,1 -253,2 -289,3 -277,2 -265,1 -253,3 -325,1
-289,1 -277,2 -265,2 373,1 337,1 325,1 313,1 -325,1 -313,1 -277,2 349,1 337,1 325,1 313,1 301,2
289,1 373,1 361,1 349,1 337,1 325,2 313,1 301,1 289,2 277,1 265,1 361,1 349,2 337,2 325,2 313,2
301,2 289,1 277,1 325,4 313,2 301,2 289,2 277,2 265,2 313,3 301,3 289,2 277,3 265,2 253,2 301,3
289,3 277,3 265,2 253,5 301,1 289,3 277,3 265,3 253,7 289,2 277,4 265,2 253,10 289,1 277,3 265,3
253,12 277,3 265,3 253,14 277,2 265,3 253,16 277,1 265,4 253,17 277,1 265,3 253,19 265,3 253,21
265,3 253,22 265,3 253,23 -349,1 -373,1 -325,1 -361,1 -325,1 -301,1 -349,1 -325,1 -313,1 -289,1
-337,1 -325,1 -313,1 -301,1 -277,1 -325,1 -313,1 -301,2 -289,1 -265,1 -313,2 -301,2 -289,1
-265,1 -253,1 -301,2 -289,2 -277,1 -265,2 -253,1 -301,1 -289,3 -277,1 -265,2 -253,2 -337,1
-289,2 -277,2 -265,1 373,1 349,1 325,1 313,1 -337,1 -313,1 -277,1 385,1 361,1 349,1 337,1 325,1
313,1 301,1 289,1 373,1 361,1 349,1 337,2 325,1 313,1 301,2 289,1 277,2 361,2 349,2 337,2 325,2
313,2 301,1 289,2 337,2 325,2 313,3 301,2 289,2 277,3 313,4 301,3 289,2 277,2 265,3 253,1 301,4
289,3 277,3 265,2 253,4 301,2 289,3 277,3 265,2 253,7 289,4 277,3 265,2 253,9 289,2 277,3 265,3
253,11 277,4 265,3 253,13 277,3 265,3 253,15 277,2 265,3 253,17 277,2 265,3 253,18 277,1 265,3
253,20 277,1 265,3 253,21 277,1 265,3 253,22 -361,1 -385,1 -325,1 -361,1 -337,1 -301,1 -361,1
-337,1 -313,1 -301,1 -337,2 -313,1 -301,1 -277,1 -325,2 -313,1 -301,1 -289,1 -265,1 -313,2
-301,2 -289,1 -277,1 -253,1 -313,1 -301,3 -289,1 -277,1 -265,1 -253,1 -301,2 -289,2 -277,2
-265,1 -253,2 -337,1 -301,1 -289,2 -277,1 -265,1 373,1 349,1 337,1 325,1 -337,1 -325,1 -289,1
385,1 361,1 349,1 337,1 325,1 313,1 301,2 373,1 361,2 349,1 337,1 325,2 313,1 301,1 289,2 277,1
361,2 349,3 337,2 325,2 313,1 301,2 289,1 337,3 325,2 313,3 301,2 289,2 277,2 325,2 313,3 301,3
289,2 277,2 265,2 253,1 313,2 301,3 289,3 277,3 265,2 253,3 301,3 289,3 277,3 265,2 253,6 301,1
289,4 277,3 265,2 253,8 289,3 277,3 265,3 253,10 289,2 277,3 265,3 253,12 289,1 277,3 265,3
253,14 277,3 265,3 253,16 277,3 265,3 253,17 277,2 265,3 253,19 277,2 265,3 253,20 277,2 265,2
253,22 -361,1 -385,1 -337,1 -373,1 -337,1 -313,1 -361,1 -337,1 -325,1 -301,1 -349,1 -337,1
-325,1 -313,1 -289,1 -337,1 -325,1 -313,2 -289,1 -277,1 -325,1 -313,2 -301,1 -289,1 -277,1
-265,1 -313,2 -301,2 -289,1 -277,1 -265,1 -253,1 -313,1 -301,3 -289,1 -277,1 -265,2 -253,1
-349,1 -301,1 -289,3 -277,1 373,1 361,1 337,1 325,1 -349,1 -325,1 -289,1 385,1 361,1 349,1 337,2
325,1 313,1 301,1 385,1 373,1 361,1 349,1 337,2 325,1 313,2 301,1 289,1 277,1 361,3 349,2 337,2
325,2 313,2 301,2 337,4 325,2 313,3 301,2 289,2 277,1 325,3 313,3 301,3 289,2 277,2 265,2 313,3
301,3 289,3 277,2 265,3 253,2 301,4 289,3 277,3 265,2 253,5 301,2 289,4 277,2 265,3 253,7 301,1
289,3 277,3 265,3 253,9 289,3 277,3 265,3 253,11 289,2 277,3 265,3 253,13 289,1 277,3 265,3
253,15 277,4 265,2 253,17 277,3 265,3 253,18 277,3 265,2 253,20 277,2 265,3 253,21 -373,1 -397,1
-337,1 -385,1 -349,1 -325,1 -373,1 -349,1 -325,1 -313,1 -349,2 -325,1 -313,1 -289,1 -337,2
-325,1 -313,1 -301,1 -277,1 -325,2 -313,2 -301,1 -289,1 -265,1 -325,1 -313,2 -301,2 -289,1
-277,1 -253,1 -313,2 -301,2 -289,2 -277,1 -265,1 -253,1 -349,1 -301,3 -289,1 -277,1 385,1 361,1
349,1 337,1 -349,1 -325,1 -301,1 385,1 373,1 361,1 349,1 337,1 325,1 313,2 385,1 373,1 361,1
349,2 337,1 325,2 313,1 301,2 289,1 373,2 361,2 349,2 337,2 325,2 313,2 301,1 349,2 337,3 325,2
313,3 301,2 289,2 325,4 313,3 301,3 289,2 277,2 265,1 325,1 313,4 301,2 289,3 277,2 265,3 253,1
313,2 301,4 289,2 277,3 265,2 253,4 301,4 289,3 277,2 265,3 253,6 301,2 289,3 277,3 265,3 253,8
289,4 277,3 265,3 253,10 289,3 277,3 265,3 253,12 289,2 277,3 265,3 253,14 289,1 277,4 265,2
253,16 289,1 277,3 265,3 253,17 277,4 265,2 253,19 277,3 265,3 253,20 -385,1 -409,1 -349,1
-385,1 -349,1 -325,1 -373,1 -349,1 -337,1 -313,1 -361,1 -349,1 -337,1 -325,1 -301,1 -349,1
-337,1 -325,2 -301,1 -289,1 -337,1 -325,2 -313,1 -301,1 -289,1 -277,1 -325,2 -313,2 -301,1
-289,1 -277,1 -265,1 -325,1 -313,2 -301,2 -289,1 -277,1 -265,1 -253,1 -361,1 -313,1 -301,2
-289,2 385,1 373,1 349,1 337,1 -361,1 -337,1 -301,1 397,1 373,1 361,1 349,1 337,2 325,1 313,1
385,1 373,2 361,1 349,1 337,2 325,1 313,2 301,1 289,1 373,3 361,2 349,2 337,2 325,2 313,2 349,3
337,3 325,2 313,2 301,2 289,2 337,2 325,3 313,3 301,3 289,2 277,2 325,2 313,4 301,3 289,2 277,3
265,1 253,1 313,3 301,4 289,2 277,3 265,2 253,3 313,1 301,4 289,3 277,2 265,3 253,5 301,3 289,3
277,3 265,2 253,8 301,2 289,3 277,3 265,3 253,9 301,1 289,3 277,3 265,3 253,11 289,3 277,3 265,3
253,13 289,3 277,3 265,2 253,15 289,2 277,3 265,3 253,16 289,2 277,3 265,2 253,18 289,1 277,3
265,3 253,19 -397,1 -409,1 -349,1 -397,1 -361,1 -337,1 -385,1 -361,1 -337,1 -325,1 -361,1 -349,1
-337,1 -325,1 -301,1 -349,2 -337,1 -325,1 -313,1 -289,1 -337,2 -325,2 -313,1 -301,1 -277,1
-337,1 -325,2 -313,2 -301,1 -289,1 -265,1 -325,2 -313,2 -301,2 -289,1 -277,1 -265,1 -361,1
-313,2 -301,2 -289,1 397,1 373,1 361,1 349,1 -361,1 -337,1 -301,1 397,1 385,1 373,1 361,1 349,1
337,1 325,2 385,2 373,1 361,2 349,1 337,2 325,1 313,1 301,2 385,2 373,2 361,2 349,2 337,2 325,2
313,1 349,4 337,3 325,2 313,2 301,3 337,3 325,4 313,2 301,2 289,3 277,1 325,4 313,3 301,3 289,2
277,2 265,2 325,1 313,4 301,3 289,2 277,3 265,2 253,2 313,3 301,3 289,3 277,2 265,3 253,4 313,1
301,3 289,4 277,2 265,3 253,6 301,3 289,3 277,3 265,2 253,9 301,2 289,3 277,3 265,2 253,11 301,1
289,3 277,3 265,3 253,12 289,4 277,3 265,2 253,14 289,3 277,3 265,2 253,16 289,3 277,3 265,2
253,17 289,2 277,3 265,2 253,19 -409,1 -421,1 -361,1 -397,1 -361,1 -337,1 -397,1 -361,1 -349,1
-325,1 -373,1 -361,1 -349,1 -337,1 -313,1 -361,1 -349,1 -337,1 -325,1 -313,1 -301,1 -349,1
-337,2 -325,1 -313,1 -301,1 -289,1 -337,2 -325,2 -313,1 -301,1 -289,1 -277,1 -337,1 -325,2
-313,2 -301,1 -289,1 -277,1 -265,1 -373,1 -325,1 -313,2 -301,2 397,1 385,1 361,1 349,1 -373,1
-349,1 -313,1 409,1 385,1 373,1 361,1 349,2 337,1 325,1 397,1 385,1 373,2 361,1 349,2 337,1
325,2 313,1 301,1 385,3 373,2 361,2 349,2 337,2 325,2 361,2 349,3 337,3 325,2 313,2 301,2 349,1
337,4 325,3 313,2 301,2 289,3 337,2 325,3 313,3 301,3 289,2 277,2 265,1 325,3 313,3 301,3 289,2
277,3 265,2 253,1 313,4 301,3 289,3 277,3 265,2 253,3 313,2 301,4 289,3 277,2 265,3 253,5 301,4
289,3 277,3 265,3 253,7 301,3 289,3 277,3 265,2 253,10 301,2 289,4 277,2 265,3 253,11 301,1
289,4 277,3 265,2 253,13 289,4 277,3 265,2 253,15 289,4 277,2 265,3 253,16 289,3 277,3 265,2
253,18 -421,1 -433,1 -373,1 -409,1 -373,1 -349,1 -397,1 -373,1 -349,1 -337,1 -373,1 -361,1
-349,1 -337,1 -313,1 -361,2 -349,1 -337,1 -325,1 -301,1 -349,2 -337,2 -325,1 -313,1 -289,1
-349,1 -337,2 -325,1 -313,2 -301,1 -277,1 -337,2 -325,2 -313,1 -301,2 -289,1 -265,1 -373,1
-325,2 -313,2 -301,1 409,1 385,1 373,1 361,1 -373,1 -349,1 -313,1 409,1 397,1 385,1 373,1 361,1
349,1 337,1 325,1 397,2 385,1 373,1 361,2 349,1 337,2 325,1 313,2 397,1 385,3 373,2 361,2 349,2
337,1 325,2 361,4 349,2 337,3 325,2 313,3 349,3 337,3 325,3 313,2 301,3 289,1 337,3 325,3 313,3
301,3 289,2 277,2 325,4 313,3 301,3 289,2 277,3 265,2 325,2 313,3 301,3 289,3 277,3 265,1 253,3
313,4 301,3 289,3 277,2 265,2 253,5 313,2 301,4 289,3 277,2 265,2 253,7 313,1 301,3 289,4 277,2
265,2 253,9 301,3 289,4 277,2 265,3 253,10 301,3 289,3 277,3 265,2 253,12 301,2 289,3 277,3
265,2 253,14 301,1 289,4 277,2 265,3 253,15 301,1 289,3 277,3 265,2 253,17 -433,2 -373,1 -409,1
-373,1 -349,1 -409,1 -373,1 -361,1 -337,1 -385,1 -373,1 -349,2 -325,1 -373,1 -361,1 -349,1
-337,1 -325,1 -313,1 -361,1 -349,2 -337,1 -325,1 -313,1 -301,1 -349,2 -337,2 -325,1 -313,1
-301,1 -289,1 -337,2 -325,2 -313,2 -301,1 -289,1 -277,1 -385,1 -337,1 -325,2 -313,2 409,1 385,1
373,1 361,1 -385,1 -361,1 445,1 409,1 397,1 385,1 373,1 361,1 349,2 337,1 409,1 397,1 385,1
373,2 361,1 349,2 337,2 325,1 313,1 397,2 385,3 373,2 361,2 349,1 337,2 325,1 373,2 361,3 349,2
337,3 325,2 313,2 349,4 337,3 325,3 313,2 301,3 337,4 325,3 313,3 301,3 289,2 277,1 337,2 325,3
313,3 301,3 289,3 277,2 265,1 325,3 313,3 301,3 289,3 277,2 265,2 253,2 325,1 313,4 301,3 289,3
277,2 265,2 253,4 313,3 301,4 289,2 277,3 265,2 253,6 313,2 301,4 289,2 277,3 265,2 253,8 313,1
301,4 289,3 277,2 265,3 253,9 301,4 289,3 277,2 265,3 253,11 301,3 289,3 277,3 265,2 253,13
301,2 289,4 277,2 265,2 253,15 301,2 289,3 277,3 265,2 253,16 301,2 289,3 277,2 265,2 253,18
-433,2 -385,1 -421,1 -385,1 -361,1 -409,1 -385,1 -361,1 -349,1 -385,1 -373,1 -361,1 -349,1
-325,1 -373,1 -361,2 -349,1 -337,1 -313,1 -361,2 -349,2 -337,1 -325,1 -301,1 -349,2 -337,2
-325,1 -313,2 -289,1 -349,1 -337,3 -325,1 -313,1 -301,2 -277,1 -385,1 -337,1 -325,3 -313,1 409,1
397,1 385,1 373,1 -385,1 -361,1 445,1 421,1 397,1 385,2 373,1 361,1 349,1 337,1 409,1 397,2
385,1 373,1 361,2 349,2 337,1 325,2 409,1 397,2 385,2 373,2 361,2 349,2 337,2 373,3 361,3 349,2
337,3 325,2 313,1 361,2 349,3 337,3 325,3 313,2 301,2 349,2 337,4 325,3 313,2 301,3 289,2 337,3
325,3 313,3 301,3 289,3 277,1 265,1 325,4 313,4 301,2 289,3 277,2 265,2 253,1 325,3 313,3 301,3
289,3 277,2 265,2 253,3 325,1 313,4 301,3 289,3 277,2 265,2 253,5 313,3 301,4 289,3 277,2 265,2
253,7 313,2 301,4 289,3 277,2 265,2 253,9 313,1 301,4 289,3 277,2 265,3 253,10 301,4 289,3 277,3
265,2 253,12 301,3 289,4 277,2 265,2 253,14 301,3 289,3 277,2 265,3 253,15 301,3 289,3 277,2
265,2 253,17 -445,2 -385,1 -421,1 -385,1 -361,1 -421,1 -385,1 -361,1 -349,1 -397,1 -385,1 -361,1
-349,1 -337,1 -385,1 -373,1 -361,1 -349,1 -337,1 -325,1 -373,1 -361,1 -349,2 -337,1 -325,1
-313,1 -361,1 -349,2 -337,2 -325,1 -313,1 -301,1 -349,2 -337,2 -325,2 -313,1 -301,1 -289,1
-397,1 -337,3 -325,1 -313,1 421,1 397,1 385,1 373,1 -397,1 -373,1 445,1 421,1 409,1 397,1 385,1
373,1 361,2 349,1 409,2 397,1 385,2 373,1 361,2 349,1 337,2 325,1 409,2 397,2 385,2 373,2 361,2
349,2 337,1 385,1 373,3 361,3 349,3 337,2 325,2 361,3 349,4 337,2 325,3 313,2 301,1 349,4 337,3
325,3 313,2 301,3 289,1 337,4 325,4 313,2 301,3 289,2 277,2 337,2 325,4 313,3 301,2 289,3 277,2
265,2 325,4 313,3 301,3 289,3 277,2 265,2 253,2 325,2 313,4 301,3 289,2 277,3 265,2 253,4 325,1
313,4 301,3 289,2 277,3 265,2 253,6 313,3 301,4 289,3 277,2 265,2 253,8 313,3 301,3 289,3 277,2
265,2 253,10 313,2 301,3 289,3 277,2 265,3 253,11 313,1 301,4 289,2 277,3 265,2 253,13 301,4
289,3 277,2 265,3 253,14 301,4 289,3 277,2 265,2 253,16 -457,1 -445,1 -397,1 -433,1 -397,1
-373,1 -421,1 -397,1 -373,1 -361,1 -397,1 -385,1 -373,1 -361,1 -337,1 -385,1 -373,2 -361,1
-349,1 -325,1 -373,2 -361,1 -349,1 -337,1 -325,1 -313,1 -361,2 -349,2 -337,1 -325,1 -313,1
-301,1 -361,1 -349,2 -337,2 -325,1 -313,1 -301,1 -289,1 -397,1 -349,1 -337,2 -325,2 421,1 409,1
397,1 385,1 -397,1 -373,1 445,1 421,1 409,1 397,1 385,2 373,1 361,1 349,1 421,1 409,1 397,2
385,1 373,2 361,1 349,2 337,2 421,1 409,2 397,2 385,2 373,2 361,2 349,2 385,3 373,3 361,2 349,2
337,3 325,1 373,1 361,4 349,3 337,2 325,3 313,2 361,1 349,4 337,3 325,3 313,3 301,2 349,2 337,4
325,3 313,3 301,2 289,2 277,1 337,4 325,3 313,3 301,3 289,2 277,2 265,1 337,2 325,3 313,3 301,3
289,3 277,2 265,2 253,1 325,4 313,3 301,3 289,3 277,2 265,2 253,3 325,2 313,4 301,3 289,2 277,3
265,2 253,5 325,1 313,4 301,3 289,3 277,2 265,2 253,7 313,4 301,3 289,3 277,2 265,2 253,9 313,3
301,3 289,3 277,3 265,2 253,10 313,2 301,4 289,2 277,3 265,2 253,12 313,2 301,3 289,3 277,2
265,2 253,14 313,1 301,4 289,2 277,3 265,2 253,15 -457,2 -397,1 -433,1 -397,1 -373,1 -433,1
-397,1 -373,1 -361,1 -409,1 -397,1 -373,1 -361,1 -349,1 -397,1 -385,1 -373,1 -361,1 -349,1
-337,1 -385,1 -373,1 -361,2 -349,1 -337,1 -313,1 -373,1 -361,2 -349,2 -337,1 -325,1 -313,1
-361,2 -349,2 -337,2 -325,1 -313,1 -301,1 -409,1 -349,2 -337,2 -325,1 433,1 409,1 397,1 385,1
-409,1 -385,1 457,1 433,1 421,1 409,1 397,1 385,1 373,1 361,2 421,2 409,1 397,2 385,1 373,2
361,1 349,2 337,1 421,2 409,2 397,2 385,2 373,2 361,2 349,1 397,1 385,3 373,3 361,2 349,2 337,3
373,3 361,3 349,3 337,2 325,3 313,1 361,3 349,3 337,3 325,3 313,3 301,1 349,4 337,3 325,3 313,3
301,2 289,2 349,1 337,4 325,3 313,3 301,3 289,2 277,2 337,3 325,4 313,2 301,4 289,2 277,2 265,1
253,1 337,1 325,4 313,3 301,3 289,3 277,2 265,2 253,2 325,4 313,3 301,3 289,3 277,2 265,2 253,4
325,2 313,4 301,3 289,3 277,2 265,2 253,6 325,1 313,4 301,3 289,3 277,2 265,2 253,8 313,4 301,3
289,3 277,2 265,2 253,10 313,3 301,4 289,2 277,3 265,2 253,11 313,3 301,3 289,3 277,2 265,2
253,13 313,2 301,4 289,2 277,3 265,2 253,14 -469,1 -457,1 -409,1 -445,1 -409,1 -385,1 -433,1
-409,1 -385,1 -361,1 -409,1 -397,1 -385,1 -373,1 -349,1 -397,1 -385,2 -373,1 -349,1 -337,1
-385,2 -373,1 -361,1 -349,1 -337,1 -325,1 -373,2 -361,2 -349,1 -337,1 -325,1 -313,1 -373,1
-361,2 -349,2 -337,1 -325,1 -313,1 -301,1 -409,1 -361,1 -349,2 -337,2 433,1 421,1 409,1 397,1
-409,1 -385,1 457,1 433,1 421,1 409,1 397,2 385,1 373,1 361,1 433,1 421,1 409,2 397,1 385,2
373,1 361,2 349,2 433,1 421,2 409,2 397,2 385,2 373,2 361,2 397,3 385,3 373,2 361,2 349,2 337,2
385,1 373,4 361,2 349,3 337,2 325,3 361,4 349,4 337,2 325,3 313,3 361,1 349,4 337,3 325,3 313,3
301,2 289,1 349,3 337,3 325,3 313,4 301,2 289,2 277,1 337,4 325,4 313,3 301,3 289,2 277,2 265,1
337,3 325,3 313,3 301,3 289,3 277,2 265,1 253,2 337,1 325,4 313,3 301,3 289,3 277,2 265,2 253,3
325,4 313,3 301,3 289,3 277,2 265,2 253,5 325,3 313,3 301,3 289,3 277,2 265,2 253,7 325,2 313,3
301,3 289,3 277,2 265,2 253,9 325,1 313,4 301,3 289,2 277,3 265,2 253,10 313,4 301,3 289,3 277,2
265,2 253,12 313,4 301,3 289,2 277,3 265,1 253,14 -481,1 -457,1 -421,1 -445,1 -421,1 -385,1
-445,1 -409,1 -385,1 -373,1 -421,1 -409,1 -385,1 -373,1 -361,1 -409,1 -397,1 -385,1 -373,1
-361,1 -337,1 -397,1 -385,1 -373,2 -361,1 -349,1 -325,1 -385,1 -373,2 -361,2 -349,1 -337,1
-313,1 -373,2 -361,2 -349,1 -337,2 -325,1 -313,1 -421,1 -361,2 -349,2 -337,1 445,1 421,1 409,1
397,1 -421,1 -397,1 457,1 445,1 433,1 421,1 409,1 397,1 385,1 373,2 433,2 421,1 409,1 397,2
385,2 373,1 361,2 349,1 433,2 421,2 409,2 397,2 385,2 373,2 361,1 397,4 385,3 373,2 361,2 349,3
385,3 373,3 361,3 349,2 337,3 325,1 373,2 361,4 349,3 337,2 325,3 313,2 361,3 349,4 337,2 325,3
313,3 301,2 349,4 337,4 325,2 313,4 301,2 289,2 349,2 337,4 325,3 313,3 301,3 289,2 277,1 265,1
337,4 325,3 313,3 301,3 289,3 277,1 265,2 253,1 337,3 325,3 313,3 301,3 289,3 277,2 265,1 253,3
337,1 325,4 313,3 301,3 289,3 277,2 265,2 253,4 325,4 313,3 301,3 289,3 277,2 265,2 253,6 325,3
313,3 301,3 289,3 277,2 265,2 253,8 325,2 313,4 301,3 289,2 277,2 265,2 253,10 325,2 313,3 301,3
289,3 277,2 265,2 253,11 325,1 313,4 301,3 289,2 277,2 265,2 253,13 -481,1 -469,1 -421,1 -457,1
-421,1 -397,1 -445,1 -421,1 -397,1 -373,1 -421,1 -409,1 -397,1 -385,1 -361,1 -409,1 -397,2
-373,1 -361,1 -349,1 -397,2 -385,1 -373,1 -361,1 -349,1 -337,1 -385,2 -373,2 -361,1 -349,1
-337,1 -325,1 -385,1 -373,2 -361,2 -349,1 -337,1 -325,1 -313,1 -421,1 -373,1 -361,2 -349,2 445,1
433,1 421,1 409,1 -421,1 -397,1 469,1 445,1 433,1 421,1 409,2 397,1 385,1 373,1 445,1 433,1
421,2 409,1 397,2 385,1 373,2 361,1 349,1 445,2 433,2 421,1 409,2 397,2 385,2 373,2 409,3 397,2
385,3 373,2 361,2 349,2 385,4 373,3 361,3 349,2 337,3 373,4 361,3 349,3 337,3 325,2 313,1 361,5
349,3 337,3 325,3 313,2 301,1 361,2 349,4 337,3 325,3 313,3 301,2 289,1 349,4 337,3 325,3 313,3
301,3 289,2 277,1 349,2 337,4 325,3 313,3 301,2 289,3 277,1 265,2 337,4 325,3 313,3 301,3 289,3
277,1 265,2 253,2 337,3 325,3 313,3 301,3 289,3 277,2 265,1 253,4 337,2 325,3 313,3 301,3 289,3
277,2 265,2 253,5 325,4 313,4 301,2 289,3 277,2 265,2 253,7 325,4 313,3 301,3 289,2 277,2 265,2
253,9 325,3 313,3 301,3 289,3 277,2 265,2 253,10 325,2 313,4 301,3 289,2 277,2 265,2 253,12
325,2 313,4 301,3 289,2 277,2 265,2 253,13 -481,1 -469,1 -433,1 -457,1 -433,1 -397,1 -457,1
-421,1 -397,1 -385,1 -433,1 -421,1 -397,1 -385,1 -373,1 -421,1 -409,1 -397,1 -385,1 -373,1
-349,1 -409,1 -397,1 -385,2 -373,1 -361,1 -337,1 -397,1 -385,2 -373,1 -361,1 -349,2 -325,1
-385,2 -373,2 -361,1 -349,2 -337,1 -325,1 -433,1 -373,2 -361,2 -349,1 457,1 433,1 421,1 409,1
-433,1 -409,1 469,1 457,1 445,1 433,1 421,1 409,1 397,1 385,2 445,1 433,2 421,1 409,2 397,1
385,2 373,1 361,2 457,1 445,2 433,1 421,2 409,2 397,2 385,2 373,1 409,4 397,3 385,2 373,2 361,2
349,1 397,2 385,4 373,2 361,3 349,2 337,2 385,2 373,3 361,3 349,3 337,3 325,2 373,2 361,4 349,3
337,3 325,3 313,2 361,4 349,3 337,3 325,3 313,3 301,2 361,1 349,4 337,3 325,3 313,3 301,2 289,2
277,1 349,3 337,4 325,3 313,3 301,2 289,2 277,2 265,1 349,2 337,3 325,4 313,3 301,2 289,2 277,2
265,2 253,1 337,4 325,3 313,3 301,3 289,2 277,2 265,2 253,3 337,3 325,3 313,4 301,2 289,3 277,2
265,1 253,5 337,2 325,4 313,3 301,3 289,2 277,2 265,2 253,6 337,1 325,4 313,3 301,3 289,2 277,2
265,2 253,8 325,4 313,3 301,3 289,3 277,2 265,1 253,10 325,4 313,3 301,2 289,3 277,2 265,2
253,11 325,4 313,3 301,3 289,2 277,2 265,2 253,12 -481,2 -433,1 -469,1 -433,1 -409,1 -457,1
-433,1 -409,1 -385,1 -433,1 -421,1 -409,1 -397,1 -373,1 -421,1 -409,2 -385,1 -373,1 -361,1
-409,1 -397,2 -385,1 -373,1 -361,1 -349,1 -397,2 -385,1 -373,2 -361,1 -349,1 -337,1 -385,2
-373,2 -361,2 -349,1 -337,1 -325,1 -433,1 -373,2 -361,2 -349,1 457,1 445,1 433,1 421,1 -433,1
-409,1 469,1 457,1 445,1 433,1 421,1 409,2 397,1 385,1 445,2 433,1 421,2 409,2 397,1 385,2 373,1
361,1 457,2 445,1 433,2 421,2 409,2 397,2 385,2 421,2 409,3 397,3 385,2 373,2 361,2 397,4 385,3
373,2 361,3 349,2 337,1 385,3 373,4 361,3 349,2 337,3 325,1 373,4 361,3 349,3 337,3 325,3 313,1
373,1 361,4 349,3 337,3 325,3 313,2 301,2 361,3 349,3 337,3 325,4 313,2 301,2 289,2 349,5 337,3
325,3 313,3 301,2 289,2 277,2 349,3 337,4 325,3 313,3 301,2 289,2 277,2 265,2 349,2 337,3 325,4
313,3 301,2 289,2 277,2 265,2 253,2 337,4 325,4 313,3 301,2 289,2 277,2 265,2 253,4 337,3 325,4
313,3 301,3 289,2 277,2 265,1 253,6 337,2 325,4 313,3 301,3 289,2 277,2 265,2 253,7 337,2 325,3
313,3 301,3 289,2 277,2 265,2 253,9 337,1 325,4 313,3 301,3 289,2 277,2 265,2 253,10 337,1 325,4
313,3 301,3 289,2 277,2 265,2 253,11 -481,2 -433,1 -469,1 -433,1 -409,1 -457,1 -433,1 -409,1
-397,1 -445,1 -433,1 -409,1 -397,1 -373,1 -421,2 -409,1 -397,1 -385,1 -361,1 -409,2 -397,1
-385,1 -373,1 -361,1 -349,1 -409,1 -397,1 -385,2 -373,1 -361,1 -349,1 -337,1 -397,1 -385,2
-373,2 -361,1 -349,1 -337,1 -325,1 -445,1 -385,1 -373,2 -361,2 469,1 445,1 433,1 421,1 -433,1
-421,1 481,1 457,1 445,2 433,1 421,1 409,1 397,2 457,1 445,1 433,2 421,2 409,1 397,2 385,1 373,2
457,2 445,2 433,2 421,2 409,2 397,2 385,1 421,4 409,2 397,3 385,2 373,2 361,1 409,2 397,3 385,3
373,2 361,3 349,2 397,1 385,4 373,3 361,3 349,2 337,3 385,1 373,4 361,3 349,3 337,3 325,3 373,3
361,3 349,3 337,3 325,3 313,2 301,1 361,4 349,4 337,3 325,3 313,2 301,2 289,1 361,2 349,4 337,3
325,3 313,3 301,2 289,2 277,1 349,4 337,4 325,3 313,3 301,2 289,2 277,2 265,1 349,3 337,3 325,4
313,3 301,2 289,2 277,2 265,2 253,1 349,2 337,3 325,4 313,3 301,2 289,2 277,2 265,2 253,3 337,4
325,4 313,3 301,2 289,3 277,1 265,2 253,5 337,4 325,3 313,3 301,3 289,2 277,2 265,2 253,6 337,3
325,3 313,3 301,3 289,2 277,2 265,2 253,8 337,2 325,4 313,3 301,2 289,3 277,2 265,1 253,10
-481,2 -445,1 -469,1 -445,1 -421,1 -469,1 -433,1 -421,1 -397,1 -445,1 -433,1 -421,1 -397,1
-385,1 -433,1 -421,1 -409,1 -397,1 -385,1 -373,1 -421,1 -409,2 -397,1 -385,1 -373,1 -361,1
-409,1 -397,2 -385,2 -373,1 -361,1 -349,1 -397,2 -385,2 -373,2 -361,1 -349,1 -337,1 -445,1
-385,2 -373,2 -361,1 469,1 457,1 433,2 -445,1 -421,1 481,1 469,1 457,1 445,1 433,1 421,1 409,2
397,1 457,1 445,2 433,2 421,1 409,2 397,1 385,2 373,1 469,1 457,2 445,2 433,2 421,2 409,1 397,2
385,1 433,2 421,3 409,2 397,2 385,3 373,2 409,3 397,3 385,3 373,2 361,3 349,1 397,2 385,4 373,3
361,3 349,2 337,2 385,3 373,3 361,3 349,3 337,3 325,2 373,4 361,3 349,3 337,3 325,3 313,2 373,1
361,4 349,4 337,3 325,3 313,2 301,2 361,3 349,4 337,3 325,3 313,3 301,2 289,2 361,2 349,4 337,3
325,3 313,3 301,2 289,2 277,2 349,4 337,4 325,3 313,3 301,2 289,2 277,2 265,1 253,1 349,3 337,3
325,4 313,3 301,2 289,2 277,2 265,2 253,2 349,2 337,3 325,4 313,3 301,2 289,2 277,2 265,2 253,4
349,1 337,4 325,3 313,3 301,2 289,3 277,1 265,2 253,6 337,4 325,3 313,3 301,3 289,2 277,2 265,2
253,7 337,3 325,4 313,3 301,2 289,2 277,2 265,2 253,9 -481,2 -445,1 -469,1 -445,1 -421,1 -469,1
-445,1 -421,1 -397,1 -445,1 -433,1 -421,1 -409,1 -385,1 -433,1 -421,2 -397,1 -385,1 -373,1
-421,2 -409,1 -397,1 -385,1 -373,1 -361,1 -409,2 -397,2 -385,1 -373,1 -361,1 -349,1 -409,1
-397,2 -385,1 -373,2 -361,1 -349,1 -337,1 -445,1 -397,1 -385,2 -373,1 -361,1 469,1 457,1 445,1
433,1 -445,1 -421,1 481,1 469,1 457,1 445,1 433,2 421,1 409,1 397,1 457,2 445,1 433,2 421,2
409,1 397,2 385,2 469,2 457,1 445,2 433,2 421,2 409,2 397,2 433,3 421,2 409,3 397,2 385,2 373,2
409,4 397,3 385,3 373,2 361,3 397,4 385,3 373,3 361,2 349,3 337,1 385,4 373,3 361,3 349,3 337,3
325,1 385,1 373,4 361,3 349,3 337,3 325,3 313,1 373,3 361,3 349,4 337,3 325,2 313,3 301,1 361,5
349,3 337,3 325,3 313,3 301,2 289,1 361,3 349,4 337,3 325,3 313,3 301,2 289,2 277,1 361,1 349,4
337,4 325,3 313,2 301,3 289,2 277,1 265,2 349,4 337,4 325,3 313,3 301,2 289,2 277,2 265,1 253,2
349,3 337,4 325,3 313,3 301,2 289,2 277,2 265,2 253,3 349,2 337,4 325,3 313,3 301,2 289,2 277,2
265,2 253,5 349,1 337,4 325,3 313,3 301,3 289,2 277,2 265,1 253,7 -481,2 -445,1 -469,1 -445,1
-421,1 -469,1 -445,1 -421,1 -409,1 -445,2 -421,1 -409,1 -385,1 -433,2 -421,1 -409,1 -397,1
-373,1 -421,2 -409,1 -397,1 -385,1 -373,1 -361,1 -421,1 -409,2 -397,1 -385,1 -373,1 -361,1
-349,1 -409,1 -397,2 -385,2 -373,1 -361,2 -337,1 -445,1 -397,1 -385,2 -373,2 469,1 457,1 445,1
433,1 -445,1 -433,1 481,1 469,1 457,1 445,2 433,1 421,1 409,2 457,2 445,2 433,2 421,1 409,2
397,1 385,2 469,2 457,2 445,2 433,2 421,2 409,2 397,1 433,4 421,2 409,3 397,2 385,2 373,1 421,2
409,3 397,3 385,3 373,2 361,2 409,1 397,4 385,3 373,3 361,3 349,2 397,1 385,4 373,3 361,3 349,3
337,3 385,3 373,3 361,3 349,4 337,2 325,3 373,4 361,4 349,3 337,3 325,2 313,3 373,2 361,4 349,3
337,3 325,3 313,2 301,2 289,1 361,4 349,4 337,3 325,3 313,2 301,2 289,2 277,1 361,3 349,3 337,4
325,3 313,2 301,3 289,1 277,2 265,1 361,1 349,4 337,4 325,3 313,2 301,3 289,2 277,1 265,2 253,1
349,4 337,4 325,3 313,3 301,2 289,2 277,2 265,1 253,3 349,3 337,4 325,3 313,3 301,2 289,2 277,2
265,2 253,4 349,2 337,4 325,3 313,3 301,2 289,2 277,2 265,2 253,6 -481,2 -457,1 -481,1 -445,1
-433,1 -469,1 -445,1 -433,1 -409,1 -457,1 -445,1 -421,1 -409,1 -397,1 -445,1 -433,1 -421,1
-409,1 -397,1 -385,1 -433,1 -421,1 -409,2 -397,1 -385,1 -373,1 -421,1 -409,2 -397,2 -385,1
-373,1 -361,1 -409,2 -397,2 -385,1 -373,2 -361,1 -349,1 -457,1 -397,2 -385,2 -373,1 469,1 457,1
445,1 433,1 -457,1 -433,1 481,1 469,1 457,2 445,1 433,1 421,2 409,1 469,1 457,2 445,1 433,2
421,2 409,1 397,2 385,1 469,2 457,2 445,3 433,2 421,2 409,1 397,1 445,1 433,3 421,3 409,2 397,3
385,2 421,3 409,3 397,3 385,2 373,3 361,1 409,2 397,4 385,3 373,3 361,2 349,2 397,3 385,3 373,3
361,3 349,3 337,2 385,4 373,3 361,3 349,3 337,3 325,2 385,1 373,4 361,4 349,3 337,3 325,2 313,2
373,3 361,4 349,3 337,3 325,3 313,2 301,2 373,1 361,4 349,4 337,3 325,3 313,2 301,2 289,2 361,4
349,3 337,4 325,3 313,2 301,2 289,2 277,2 361,2 349,4 337,3 325,4 313,2 301,2 289,2 277,2 265,2
361,1 349,4 337,3 325,4 313,2 301,3 289,2 277,1 265,2 253,2 349,4 337,4 325,3 313,2 301,3 289,2
277,2 265,1 253,4 -481,2 -457,1 -481,1 -457,1 -433,1 -469,1 -445,1 -433,1 -409,1 -457,1 -445,1
-433,1 -409,1 -397,1 -445,1 -433,1 -421,1 -409,1 -397,1 -385,1 -433,1 -421,2 -409,1 -397,1
-385,1 -373,1 -421,2 -409,1 -397,2 -385,1 -373,1 -361,1 -409,2 -397,2 -385,2 -373,1 -361,1
-349,1 -457,1 -397,2 -385,2 -373,1 469,1 457,2 445,1 -457,1 -433,1 481,1 469,1 457,2 445,1 433,2
421,1 409,1 469,1 457,2 445,2 433,1 421,2 409,2 397,2 469,3 457,2 445,2 433,2 421,2 409,2 445,2
433,3 421,3 409,2 397,2 385,2 421,4 409,3 397,3 385,2 373,3 409,4 397,3 385,3 373,2 361,3 349,1
397,4 385,3 373,3 361,3 349,3 337,1 385,5 373,3 361,3 349,3 337,3 325,1 385,2 373,4 361,3 349,4
337,2 325,3 313,1 373,4 361,4 349,3 337,3 325,3 313,2 301,1 373,2 361,4 349,4 337,3 325,3 313,2
301,2 289,1 373,1 361,4 349,3 337,4 325,2 313,3 301,2 289,2 277,1 361,4 349,3 337,3 325,3 313,3
301,2 289,2 277,2 265,1 361,2 349,4 337,3 325,4 313,2 301,2 289,2 277,2 265,2 253,1 -481,2
-457,1 -481,1 -457,1 -433,1 -469,1 -457,1 -433,1 -421,1 -457,1 -445,1 -433,1 -421,1 -397,1
-445,1 -433,2 -421,1 -397,1 -385,1 -433,2 -421,1 -409,1 -397,1 -385,1 -373,1 -421,2 -409,2
-397,1 -385,1 -373,1 -361,1 -421,1 -409,2 -397,2 -385,1 -373,1 -361,1 -349,1 -457,1 -409,1
-397,2 -385,2 481,1 469,1 457,1 445,1 -457,1 -433,1 481,1 469,2 457,1 445,2 433,1 421,2 469,1
457,2 445,2 433,2 421,2 409,1 397,2 481,1 469,2 457,2 445,3 433,2 421,2 409,1 445,3 433,3 421,2
409,3 397,2 385,1 433,1 421,4 409,3 397,2 385,3 373,2 409,5 397,3 385,3 373,2 361,3 409,1 397,4
385,3 373,3 361,3 349,3 397,2 385,4 373,3 361,3 349,3 337,3 385,4 373,3 361,3 349,4 337,2 325,3
385,1 373,4 361,4 349,3 337,3 325,2 313,3 373,4 361,3 349,3 337,4 325,2 313,3 301,2 373,2 361,4
349,3 337,4 325,2 313,3 301,2 289,2 361,5 349,3 337,3 325,3 313,3 301,2 289,2 277,1 265,1 361,3
349,4 337,3 325,3 313,3 301,2 289,2 277,2 265,1 253,1 -481,2 -457,1 -481,1 -457,1 -433,1 -469,1
-457,1 -433,1 -421,1 -457,2 -433,1 -421,1 -409,1 -445,2 -433,1 -421,1 -409,1 -385,1 -433,2
-421,2 -409,1 -397,1 -373,1 -433,1 -421,2 -409,1 -397,1 -385,2 -373,1 -421,2 -409,2 -397,1
-385,2 -373,1 -361,1 -457,1 -409,2 -397,1 -385,2 481,1 469,1 457,1 445,1 -457,1 -445,1 481,1
469,2 457,1 445,2 433,2 421,1 469,2 457,2 445,1 433,2 421,2 409,2 397,1 481,1 469,3 457,2 445,2
433,2 421,2 409,1 445,4 433,3 421,2 409,2 397,3 433,2 421,4 409,3 397,2 385,3 373,1 421,2 409,3
397,4 385,2 373,3 361,2 409,2 397,4 385,3 373,3 361,3 349,2 397,3 385,4 373,3 361,3 349,3 337,2
385,5 373,3 361,3 349,3 337,3 325,2 385,2 373,4 361,4 349,3 337,3 325,2 313,2 373,5 361,3 349,3
337,4 325,2 313,2 301,2 373,3 361,4 349,3 337,3 325,3 313,2 301,2 289,2 373,2 361,4 349,3 337,3
325,3 313,2 301,2 289,2 277,2 -481,2 -457,1 -481,1 -457,1 -445,1 -481,1 -457,1 -445,1 -421,1
-457,2 -433,1 -421,1 -409,1 -445,2 -433,1 -421,1 -409,1 -397,1 -445,1 -433,1 -421,2 -409,1
-397,1 -385,1 -433,1 -421,2 -409,2 -397,1 -385,1 -373,1 -421,2 -409,2 -397,2 -385,1 -373,1
-361,1 -457,1 -409,2 -397,2 -385,1 481,1 469,1 457,1 445,1 -457,1 -445,1 481,2 469,1 457,2 445,1
433,2 421,1 469,2 457,2 445,2 433,2 421,2 409,1 397,1 481,1 469,3 457,2 445,3 433,2 421,2 457,1
445,3 433,3 421,3 409,2 397,2 433,3 421,3 409,3 397,3 385,2 373,1 421,3 409,3 397,3 385,3 373,3
361,1 409,3 397,4 385,3 373,3 361,3 349,1 397,4 385,4 373,3 361,3 349,3 337,1 397,1 385,5 373,3
361,3 349,3 337,3 325,1 385,3 373,4 361,4 349,3 337,3 325,2 313,1 385,1 373,5 361,3 349,3 337,3
325,3 313,2 301,1 373,4 361,4 349,3 337,3 325,3 313,2 301,2 289,1 373,3 361,3 349,4 337,3 325,3
313,2 301,2 289,2 277,1 -481,2 -457,1 -481,1 -457,1 -445,1 -481,1 -457,1 -445,1 -421,1 -457,2
-445,1 -421,1 -409,1 -457,1 -445,1 -433,1 -421,1 -409,1 -397,1 -445,1 -433,2 -421,1 -409,1
-397,1 -385,1 -433,2 -421,1 -409,2 -397,1 -385,1 -373,1 -421,2 -409,2 -397,2 -385,1 -373,1
-361,1 -457,1 -409,2 -397,2 -385,1 481,1 469,1 457,2 -457,1 -445,1 481,2 469,1 457,2 445,2 433,1
421,1 469,2 457,2 445,2 433,2 421,2 409,2 481,1 469,3 457,3 445,2 433,2 421,2 457,2 445,3 433,3
421,2 409,3 397,1 433,4 421,3 409,3 397,3 385,2 421,4 409,3 397,3 385,3 373,3 409,4 397,4 385,3
373,3 361,2 349,1 409,1 397,4 385,4 373,3 361,3 349,2 337,1 397,3 385,3 373,4 361,3 349,3 337,3
385,4 373,4 361,3 349,4 337,2 325,3 385,2 373,4 361,4 349,3 337,3 325,3 313,2 373,5 361,4 349,3
337,3 325,3 313,2 301,2 -481,2 -469,1 -481,1 -457,1 -445,1 -481,1 -457,1 -445,1 -433,1 -469,1
-457,1 -445,1 -433,1 -409,1 -457,1 -445,2 -421,1 -409,1 -397,1 -445,1 -433,2 -421,1 -409,1
-397,1 -385,1 -433,2 -421,2 -409,1 -397,1 -385,1 -373,1 -433,1 -421,2 -409,2 -397,1 -385,2
-373,1 -469,1 -421,1 -409,2 -397,2 481,1 469,1 457,2 -469,1 -445,1 481,2 469,1 457,2 445,2 433,2
469,2 457,2 445,3 433,2 421,1 409,2 481,2 469,3 457,2 445,2 433,3 421,1 457,2 445,3 433,3 421,3
409,2 397,1 433,5 421,3 409,3 397,2 385,2 421,4 409,4 397,3 385,3 373,2 409,5 397,3 385,3 373,3
361,3 409,2 397,4 385,3 373,4 361,2 349,3 397,4 385,3 373,4 361,3 349,3 337,2 397,1 385,4 373,4
361,3 349,3 337,3 325,2 385,3 373,4 361,4 349,3 337,3 325,2 313,2 385,2 373,4 361,3 349,4 337,3
325,2 313,2 301,2 -481,2 -469,1 -481,1 -469,1 -445,1 -481,1 -457,1 -445,1 -433,1 -469,1 -457,1
-445,1 -433,1 -421,1 -457,1 -445,2 -433,1 -421,1 -397,1 -445,2 -433,1 -421,1 -409,2 -397,1
-433,2 -421,2 -409,1 -397,2 -385,1 -433,1 -421,2 -409,2 -397,1 -385,2 -373,1 -469,1 -421,1
-409,2 -397,2 481,1 469,1 457,2 -469,1 -445,1 481,2 469,2 457,1 445,2 433,2 469,3 457,2 445,2
433,2 421,2 409,1 481,2 469,3 457,2 445,3 433,2 421,1 457,3 445,3 433,3 421,2 409,3 445,1 433,4
421,3 409,3 397,3 385,1 433,1 421,4 409,4 397,3 385,2 373,2 421,2 409,4 397,3 385,3 373,3 361,2
409,3 397,4 385,3 373,3 361,3 349,2 397,5 385,3 373,3 361,4 349,2 337,2 397,2 385,4 373,4 361,3
349,3 337,3 325,1 385,4 373,4 361,3 349,4 337,3 325,2 313,1 -481,2 -469,1 -481,1 -469,1 -445,1
-481,1 -457,1 -445,1 -433,1 -469,1 -457,1 -445,1 -433,1 -421,1 -457,1 -445,2 -433,1 -421,1
-409,1 -445,2 -433,2 -421,1 -409,1 -397,1 -445,1 -433,2 -421,1 -409,2 -397,1 -385,1 -433,2
-421,2 -409,1 -397,2 -385,1 -373,1 -469,1 -421,2 -409,2 -397,1 481,1 469,2 457,1 -469,1 -445,1
481,2 469,2 457,2 445,2 433,1 469,3 457,2 445,2 433,2 421,2 409,1 481,2 469,3 457,3 445,2 433,3
457,3 445,3 433,3 421,3 409,2 445,2 433,4 421,3 409,3 397,3 433,2 421,4 409,3 397,3 385,3 373,1
421,3 409,4 397,3 385,3 373,3 361,1 409,4 397,4 385,3 373,3 361,3 349,1 409,1 397,4 385,4 373,3
361,3 349,3 337,1 397,3 385,4 373,3 361,4 349,3 337,2 325,1 397,1 385,4 373,4 361,3 349,3 337,3
325,2 313,1 -481,2 -469,1 -481,1 -469,1 -445,1 -481,1 -469,1 -445,1 -433,1 -469,1 -457,1 -445,1
-433,1 -421,1 -457,2 -445,1 -433,1 -421,1 -409,1 -445,2 -433,2 -421,1 -409,1 -397,1 -445,1
-433,2 -421,2 -409,1 -397,1 -385,1 -433,2 -421,2 -409,2 -397,1 -385,1 -373,1 -469,1 -421,2
-409,2 -397,1 481,1 469,2 457,1 -469,1 -445,1 481,2 469,2 457,2 445,2 433,1 469,3 457,2 445,3
433,2 421,2 481,2 469,3 457,3 445,3 433,2 457,4 445,3 433,3 421,2 409,2 445,3 433,3 421,4 409,2
397,3 433,3 421,4 409,3 397,3 385,3 421,4 409,3 397,4 385,3 373,2 361,1 409,5 397,3 385,4 373,3
361,3 409,2 397,4 385,4 373,3 361,3 349,3 397,4 385,4 373,3 361,4 349,2 337,3 -1,54 1,1 -1,8 1,3
-1,7 1,5 -1,6 1,7 -1,5 1,9 -1,4 1,11 -1,3 1,13 -1,2 1,15 -1,2 1,16 -1,1 1,18 -1,1 1,232 -1,1
1,14 -1,1 1,13 -1,1 1,12 -1,1 1,11 -1,1 1,11 -1,1 1,9 -1,1 1,8 -1,1 1,7 -1,1 1,7 -1,1 1,6 -1,1
1,6 -1,1 1,4 -1,1 1,4 -1,1 1,4 -1,1 1,2 -1,1 1,2 -1,1 1,2 -1,1 1,1 -1,1 1,1 -1,1 1,1 -1,1 1,1
-1,1 1,1 -1,1 1,1 -1,3 1,3 -209,64 113,1 161,1 -209,8 129,1 161,1 193,1 209,1 -209,7 145,1 177,1
193,1 209,3 -209,6 161,1 193,1 209,6 -209,5 161,1 193,1 209,8 -209,4 161,1 209,11 -209,4 209,13
-209,3 209,15 -209,2 209,17 -209,2 209,18 -209,2 209,19 -209,1 209,21 -209,1 209,22 -209,1
209,23 -209,1 209,24 -209,1 209,23 -209,1 209,21 -209,1 209,20 -209,1 209,18 -209,1 209,17
-209,1 209,16 -209,1 209,15 -209,1 209,14 -209,1 225,1 209,12 -209,1 241,1 209,11 -209,1 225,1
209,9 -209,1 225,1 209,8 -209,1 241,1 209,7 -209,1 257,1 209,7 -225,1 273,1 209,6 -257,1 289,1
209,6 -225,1 273,1 209,5 -273,1 289,1 209,4 -305,1 305,1 209,4 -209,1 209,3 -209,1 209,3 -209,1
209,3 -209,1 209,2 -209,1 209,2 -225,1 209,2 -241,1 209,2 -273,1 209,2 -273,1 209,1 -289,1 209,1
337,1 209,1 321,1 209,1 289,1 209,1 289,1 209,1 -209,3 -193,1 -209,2 -193,1 -209,38 -193,1
-209,9 -193,1 -209,10 -193,1 -209,8 113,1 161,1 193,1 -209,9 177,1 193,1 209,2 -209,8 193,1
209,5 -209,7 193,1 209,7 -209,6 209,10 -209,5 209,12 -209,4 209,14 -209,3 209,16 -209,3 209,17
-209,2 209,19 -209,2 209,20 -209,2 209,21 -209,1 241,1 209,22 -209,1 241,1 209,23 -209,1 241,1
209,24 -209,1 241,1 209,22 -209,1 241,1 209,20 -209,1 241,1 209,19 -209,1 241,1 209,17 -209,1
241,1 209,16 -209,1 257,1 209,15 -209,1 257,1 209,14 -225,1 273,1 209,13 -257,1 273,1 209,12
-209,1 273,1 209,10 -209,1 273,1 209,9 -209,1 273,1 209,9 -241,1 289,1 209,8 -273,1 289,1 209,7
-289,1 305,1 209,7 -273,1 289,1 209,6 -289,1 305,1 209,5 -305,1 305,1 209,5 -225,1 225,1 209,3
-241,1 225,1 209,3 -257,1 225,1 209,3 -257,1 209,3 321,1 209,3 321,1 209,3 321,1 209,3 337,1
209,3 321,1 209,2 337,1 209,2 321,1 209,2 321,1 209,2 305,1 209,2 -209,1 -193,1 -209,1 -193,1
-209,2 -193,2 -209,2 -193,1 -209,34 -193,1 -209,9 -193,2 -209,9 -193,2 -209,9 161,1 -193,2
-209,8 177,1 209,2 -209,9 193,1 209,4 -209,8 209,7 -209,7 209,9 -209,6 209,11 -209,5 209,13
-209,4 209,15 -209,4 209,16 -209,3 209,18 -209,3 209,19 -209,2 225,1 209,20 -209,2 225,1 209,21
-209,2 209,23 -209,2 209,24 -209,1 257,1 209,23 -209,1 257,1 209,22 -209,1 257,1 209,20 -209,1
273,1 209,19 -209,1 273,1 209,17 -225,1 273,1 209,16 -241,1 273,1 209,15 -257,1 289,1 209,14
-273,1 289,1 225,1 209,12 -225,1 289,1 225,1 209,10 -225,1 289,1 225,1 209,9 -257,1 289,1 225,1
209,9 -257,1 289,1 225,1 209,8 -289,1 305,1 225,1 209,7 -305,1 305,1 225,1 209,7 -289,1 305,1
225,1 209,6 -305,1 305,1 225,1 209,5 -321,1 305,1 241,1 209,5 -257,1 257,1 209,4 -273,1 257,1
209,4 -273,1 257,1 209,4 321,1 241,1 209,3 321,1 241,1 209,3 321,1 241,1 209,3 321,1 241,1 209,3
321,1 241,1 209,3 321,1 241,1 209,2 321,1 241,1 209,2 321,1 241,1 209,2 321,1 225,1 209,2 -209,1
-193,1 -209,1 -177,1 -193,1 -209,1 -177,1 -193,1 -209,2 -177,1 -193,2 -209,2 -193,2 -209,28
-177,1 -209,9 -177,1 -193,1 -209,9 -177,2 -209,10 -177,1 -193,2 -209,8 177,1 209,1 -193,2 -209,8
193,1 209,3 -209,9 209,6 -209,8 209,8 -209,7 209,10 -209,6 209,12 -209,5 209,14 -209,5 209,15
-209,4 209,17 -209,3 241,1 209,18 -209,3 225,1 209,19 -209,2 257,1 209,21 -209,2 241,1 209,22
-209,2 241,1 209,23 -209,2 241,1 209,24 -209,2 241,1 209,22 -209,1 289,1 241,1 209,21 -225,1
289,1 241,1 209,19 -241,1 289,1 241,1 209,18 -257,1 289,1 241,1 209,16 -257,1 289,1 241,1 209,15
-273,1 289,1 241,1 209,14 -289,1 305,1 241,1 209,13 -241,1 289,1 241,1 209,11 -257,1 289,1 241,1
209,11 -273,1 305,1 241,1 209,10 -273,1 305,1 257,1 209,9 -289,1 305,1 257,1 209,9 -305,1 305,1
257,1 209,8 -289,1 305,1 257,1 209,7 -305,1 305,1 257,1 209,6 -321,1 321,1 257,1 209,6 -273,1
273,1 209,5 -289,1 273,1 209,5 -289,1 273,1 209,5 321,1 273,1 209,5 321,1 273,1 209,4 321,1
257,1 209,4 321,1 257,1 209,4 321,1 257,1 209,4 321,1 257,1 209,3 321,1 257,1 209,3 321,1 257,1
209,3 -209,1 -177,1 -209,1 -161,1 -193,1 -209,1 -161,1 -177,1 -209,2 -177,2 -193,1 -209,2 -193,3
-209,27 -177,1 -209,9 -161,1 -177,1 -209,9 -145,1 -177,1 -193,1 -209,9 -177,2 -193,1 -209,8
161,1 209,1 -193,3 -209,7 177,1 209,3 -209,9 193,1 209,5 -209,8 209,8 -209,7 209,10 -209,6
209,12 -209,5 225,1 209,13 -209,5 209,15 -209,4 209,17 -209,3 241,1 209,18 -209,3 225,1 209,19
-209,2 257,1 225,1 209,20 -209,2 241,1 209,22 -209,2 241,1 209,23 -209,2 241,1 209,24 -209,1
273,1 241,1 209,23 -225,1 273,1 241,1 209,22 -225,1 273,1 241,1 209,20 -241,1 273,1 241,1 209,19
-257,1 289,1 241,1 209,17 -257,1 289,1 241,1 209,16 -273,1 289,1 241,1 209,15 -289,1 289,1 257,1
209,14 -257,1 289,1 241,1 209,12 -257,1 289,1 241,1 209,12 -273,1 289,1 257,1 209,11 337,1 289,1
257,1 209,10 337,1 305,1 257,1 209,9 337,1 305,1 257,1 209,9 -289,1 305,1 257,1 209,8 -289,1
305,1 257,1 209,7 -305,1 305,1 257,1 209,7 305,1 273,1 225,1 209,5 305,1 273,1 225,1 209,5 321,1
273,1 225,1 209,5 321,1 273,1 225,1 209,4 305,1 273,1 209,5 305,1 257,1 209,5 305,1 257,1 209,4
305,1 257,1 209,4 -209,1 -193,1 -209,1 -161,1 -193,1 -209,1 -161,1 -193,1 -209,2 -177,1 -193,1
-209,3 -193,1 -209,29 -177,1 -209,9 -161,1 -193,1 -209,9 -145,1 -177,1 -209,10 -177,2 -193,1
-209,8 177,1 209,1 -193,1 -209,9 193,1 209,3 -209,9 209,6 -209,8 209,8 -209,7 209,10 -209,6
209,12 -209,5 209,14 -209,4 209,16 -209,3 225,1 209,17 -209,2 257,1 225,1 209,18 -209,2 241,1
209,20 -209,1 273,1 241,1 209,21 -209,1 257,1 225,1 209,22 -209,1 257,1 225,1 209,23 289,1 257,1
225,1 209,24 273,1 257,1 225,1 209,24 273,1 257,1 225,1 209,22 273,1 257,1 225,1 209,21 289,1
257,1 225,1 209,19 289,1 257,1 225,1 209,18 289,1 257,1 225,1 209,17 289,1 273,1 225,1 209,16
305,1 273,1 241,1 209,15 289,1 257,1 225,1 209,13 289,1 273,1 225,1 209,12 305,1 273,1 241,1
209,11 305,1 273,1 241,1 209,11 305,1 273,1 241,1 209,10 305,1 273,1 241,1 209,9 305,1 273,1
241,1 209,8 305,1 273,1 241,1 209,8 321,1 273,1 241,1 209,7 289,1 257,1 209,7 289,1 257,1 209,6
289,1 257,1 209,6 289,1 241,1 209,6 -209,1 -193,1 -209,1 -177,1 -209,2 -161,1 -193,1 -209,2
-193,2 -209,33 -177,1 -209,9 -161,1 -193,1 -209,9 -161,1 -193,1 -209,10 -193,2 -209,9 193,1
209,1 -209,10 209,4 -209,9 209,6 -209,7 209,9 -209,6 209,11 -209,5 209,13 -209,4 225,1 209,14
-209,3 225,1 209,16 -209,2 241,1 225,1 209,17 -209,2 241,1 209,19 -209,1 257,1 225,1 209,20
273,1 241,1 225,1 209,21 257,1 241,1 225,1 209,22 257,1 241,1 225,1 209,23 257,1 241,1 225,1
209,24 257,1 241,1 225,1 209,25 257,1 241,1 225,1 209,23 257,1 241,1 225,1 209,21 273,1 241,1
225,1 209,20 273,1 241,1 225,1 209,19 273,1 241,1 225,1 209,18 273,1 257,1 225,1 209,16 273,1
257,1 225,1 209,15 273,1 257,1 225,1 209,14 273,1 257,1 225,1 209,13 273,1 257,1 225,1 209,12
289,1 257,1 225,1 209,11 289,1 257,1 225,1 209,11 289,1 257,1 225,1 209,10 289,1 257,1 225,1
209,9 289,1 257,1 225,1 209,8 289,1 257,1 225,1 209,8 -209,1 -193,1 -209,1 -177,1 -209,2 -177,1
-193,1 -209,2 -193,1 -209,34 -193,1 -209,9 -177,1 -193,1 -209,9 -161,1 -193,1 -209,10 -193,1
-209,10 209,2 -209,10 209,4 -209,8 209,7 -209,7 209,9 -209,5 241,1 209,11 -209,4 225,1 209,13
-209,3 241,1 209,15 -209,2 241,1 225,1 209,16 -209,1 257,1 225,1 209,18 273,1 241,1 225,1 209,19
257,1 241,1 225,1 209,20 257,1 241,1 225,1 209,21 241,1 225,1 209,23 241,1 225,1 209,24 241,1
225,1 209,25 257,1 225,1 209,26 257,1 241,1 209,25 257,1 241,1 209,23 257,1 241,1 209,22 257,1
241,1 209,20 257,1 241,1 209,19 257,1 241,1 209,18 273,1 241,1 225,1 209,16 257,1 241,1 209,15
257,1 241,1 209,14 273,1 241,1 225,1 209,13 273,1 241,1 225,1 209,12 273,1 241,1 225,1 209,11
273,1 241,1 225,1 209,11 273,1 241,1 225,1 209,9 273,1 257,1 225,1 209,9 273,1 257,1 225,1 209,8
-209,3 -177,1 -209,2 -177,1 -209,38 -193,1 -209,9 -177,1 -209,10 -177,1 -193,1 -209,21 209,2
-209,9 225,1 209,4 -209,8 209,7 -209,6 225,1 209,9 -209,5 225,1 209,11 -209,3 257,1 225,1 209,13
-209,2 241,1 225,1 209,15 -209,1 257,1 225,1 209,17 257,1 241,1 225,1 209,18 241,2 225,1 209,19
241,1 225,1 209,21 241,1 225,1 209,22 241,1 225,1 209,23 241,1 225,1 209,24 241,1 225,1 209,25
241,1 225,1 209,26 241,1 225,1 209,25 241,1 225,1 209,24 241,1 225,1 209,22 241,1 225,1 209,21
257,1 225,1 209,20 257,1 241,1 209,19 257,1 241,1 209,18 257,1 241,1 209,16 257,1 241,1 209,15
257,1 241,1 209,14 257,1 241,1 209,13 257,1 241,1 209,13 257,1 241,1 209,12 257,1 241,1 209,11
257,1 241,1 209,10 273,1 241,1 225,1 209,9 -209,3 -177,1 -209,2 -177,1 -209,38 -193,1 -209,9
-177,1 -209,10 -177,1 -209,22 209,2 -209,9 209,5 -209,7 225,1 209,7 -209,6 209,10 -209,4 241,1
209,12 -209,3 225,1 209,14 -209,1 257,1 241,1 225,1 209,15 257,1 241,1 225,1 209,17 241,1 225,2
209,18 241,1 225,1 209,20 241,1 225,1 209,21 241,1 225,1 209,22 241,1 225,1 209,23 241,1 225,1
209,24 241,1 225,1 209,25 241,1 225,1 209,26 241,1 225,1 209,26 241,1 225,1 209,25 241,1 225,1
209,23 241,1 225,1 209,22 241,1 225,1 209,21 241,1 225,1 209,19 241,1 225,1 209,18 241,1 225,1
209,17 241,1 225,1 209,16 257,1 225,1 209,15 257,1 225,1 209,14 257,1 241,1 209,13 257,1 241,1
209,13 257,1 241,1 209,12 -209,3 -177,1 -209,2 -177,1 -209,38 -193,1 -209,9 -177,1 -209,10
-193,1 -209,21 225,1 209,2 -209,9 209,5 -209,7 225,1 209,7 -209,5 225,1 209,10 -209,3 241,1
225,1 209,12 -209,2 241,1 225,1 209,14 257,1 241,1 225,1 209,16 241,1 225,2 209,17 241,1 225,1
209,19 225,2 209,20 225,2 209,21 225,2 209,22 225,2 209,23 225,2 209,24 225,2 209,25 225,2
209,26 225,2 209,27 241,1 225,1 209,25 241,1 225,1 209,24 241,1 225,1 209,23 241,1 225,1 209,21
241,1 225,1 209,20 241,1 225,1 209,19 241,1 225,1 209,17 241,1 225,1 209,16 241,1 225,1 209,16
241,1 225,1 209,15 241,1 225,1 209,14 257,1 225,1 209,13 -209,3 -193,1 -209,2 -193,1 -209,48
-193,1 -209,10 -193,1 -209,21 209,3 -209,8 225,1 209,5 -209,6 225,1 209,8 -209,4 241,1 225,1
209,10 -209,2 257,1 241,1 225,1 209,12 -209,1 257,1 241,1 225,1 209,14 241,2 225,1 209,16 241,1
225,2 209,17 225,2 209,19 225,2 209,20 225,2 209,21 225,2 209,22 225,2 209,23 225,2 209,24 225,2
209,25 225,2 209,26 225,2 209,27 225,2 209,26 225,2 209,25 241,1 225,1 209,23 241,1 225,1 209,22
241,1 225,1 209,21 241,1 225,1 209,20 241,1 225,1 209,18 241,1 225,1 209,17 241,1 225,1 209,16
241,1 225,1 209,15 241,1 225,1 209,15 -209,3 -193,1 -209,2 -193,1 -209,48 -193,1 -209,32 209,3
-209,7 257,1 225,1 209,5 -209,5 257,1 225,1 209,8 -209,3 257,1 241,1 225,1 209,10 -209,1 273,1
241,1 225,2 209,12 257,1 241,1 225,2 209,14 241,1 225,2 209,16 241,1 225,1 209,18 225,2 209,19
225,2 209,20 225,2 209,21 225,2 209,22 225,1 209,24 225,1 209,25 225,1 209,26 225,1 209,27 225,1
209,28 225,2 209,27 225,2 209,26 225,2 209,24 225,2 209,23 241,1 225,1 209,22 241,1 225,1 209,21
241,1 225,1 209,19 241,1 225,1 209,18 241,1 225,1 209,17 -209,3 -193,1 -209,51 -193,1 -209,21
225,1 -209,9 225,1 209,3 -209,7 241,1 209,6 -209,5 241,1 225,1 209,8 -209,2 273,1 241,1 225,2
209,10 257,2 241,1 225,2 209,12 241,2 225,2 209,14 241,1 225,2 209,16 225,2 209,18 225,2 209,19
225,2 209,20 225,2 209,21 225,1 209,23 225,1 209,24 225,1 209,25 225,1 209,26 225,1 209,27 225,1
209,28 225,1 209,29 225,1 209,27 225,2 209,25 225,2 209,24 225,2 209,22 241,1 225,1 209,21 225,2
209,20 225,2 209,19 -209,3 -193,1 -209,73 225,1 -209,8 257,1 225,1 209,3 -209,6 257,1 225,1
209,6 -209,4 241,2 225,1 209,8 -209,1 273,1 257,1 241,1 225,1 209,11 257,1 241,2 225,1 209,13
241,2 225,1 209,15 225,3 209,16 225,2 209,18 225,2 209,19 225,2 209,20 225,1 209,22 225,1 209,23
225,1 209,24 225,1 209,25 225,1 209,26 225,1 209,27 225,1 209,28 225,1 209,29 225,1 209,28 225,1
209,27 225,2 209,24 225,2 209,23 225,2 209,22 -209,76 241,1 225,1 -209,8 241,1 225,1 209,3
-209,5 273,1 241,1 225,1 209,6 -209,3 257,1 241,1 225,2 209,8 273,1 257,1 241,2 225,1 209,11
241,2 225,2 209,13 241,1 225,2 209,15 225,3 209,16 225,2 209,18 225,2 209,19 225,2 209,20 225,1
209,22 225,1 209,23 225,1 209,24 225,1 209,25 225,1 209,26 225,1 209,27 225,1 209,28 225,1
209,29 225,1 209,29 225,1 209,28 225,2 209,25 225,2 209,24 225,2 209,23 -209,76 241,1 225,1
-209,7 257,1 241,1 225,1 209,3 -209,5 257,1 241,1 225,1 209,6 -209,2 273,1 257,1 241,1 225,2
209,8 257,2 241,1 225,2 209,11 241,2 225,2 209,13 241,1 225,2 209,15 225,3 209,16 225,2 209,18
225,2 209,19 225,2 209,20 225,1 209,22 225,1 209,23 225,1 209,24 225,1 209,25 225,1 209,26 225,1
209,27 225,1 209,28 225,1 209,29 225,1 209,30 225,1 209,28 225,2 209,26 225,2 209,25 225,2
209,24 -209,3 -225,1 -209,71 257,1 241,1 225,1 -209,7 257,1 241,1 225,1 209,3 -209,4 257,2 241,1
225,1 209,6 289,1 273,1 257,1 241,2 225,2 209,8 257,1 241,2 225,3 209,10 241,2 225,2 209,13
241,1 225,3 209,14 225,3 209,16 225,2 209,18 225,2 209,19 225,2 209,20 225,1 209,22 225,1 209,23
225,1 209,24 225,1 209,25 225,1 209,26 225,1 209,27 225,1 209,28 225,1 209,29 225,1 209,30 225,1
209,29 225,2 209,27 225,2 209,26 225,2 209,24 -209,3 -225,1 -209,2 -225,1 -209,48 -225,1 -209,19
257,1 241,1 225,1 -209,6 273,1 257,1 241,1 225,1 209,3 -209,3 273,1 257,1 241,2 225,2 209,5
273,1 257,2 241,2 225,2 209,8 257,1 241,2 225,3 209,10 241,2 225,3 209,12 241,1 225,3 209,14
225,3 209,16 225,2 209,18 225,2 209,19 225,2 209,20 225,2 209,21 225,1 209,23 225,1 209,24 225,1
209,25 225,1 209,26 225,1 209,27 225,1 209,28 225,1 209,29 225,2 209,29 225,2 209,29 225,2
209,28 225,2 209,27 -209,3 -241,1 -209,2 -225,1 -209,48 -225,1 -209,18 273,1 257,1 241,1 225,1
-209,5 289,1 257,1 241,2 225,1 209,3 -209,2 273,2 257,1 241,2 225,2 209,5 257,3 241,2 225,2
209,8 257,1 241,2 225,3 209,10 241,2 225,3 209,12 241,1 225,3 209,14 225,3 209,16 225,3 209,17
225,2 209,19 225,2 209,20 225,2 209,21 225,2 209,22 225,1 209,24 225,1 209,25 225,1 209,26 225,1
209,27 225,2 209,27 225,2 209,28 225,2 209,29 225,2 209,30 225,2 209,29 -209,3 -241,1 -209,2
-225,1 -209,38 -225,1 -209,9 -225,1 -209,10 -225,1 -209,7 273,1 257,1 241,1 225,1 -209,5 273,1
257,1 241,2 225,2 209,2 289,2 273,1 257,2 241,2 225,2 209,5 257,3 241,2 225,3 209,7 257,1 241,3
225,2 209,10 241,2 225,3 209,12 241,1 225,3 209,14 225,3 209,16 225,3 209,17 225,2 209,19 225,2
209,20 225,2 209,21 225,2 209,22 225,2 209,23 225,2 209,24 225,2 209,25 225,2 209,26 225,2
209,27 225,2 209,28 225,2 209,29 225,2 209,30 -209,3 -241,1 -209,2 -225,1 -209,38 -225,1 -209,9
-225,1 -209,9 273,1 -225,1 -209,6 289,1 273,1 257,1 241,1 225,1 -209,4 289,1 273,1 257,1 241,2
225,2 209,2 289,1 273,2 257,2 241,2 225,2 209,5 257,3 241,2 225,3 209,7 257,1 241,3 225,2 209,10
241,2 225,3 209,12 241,1 225,3 209,14 225,4 209,15 225,3 209,17 225,3 209,18 225,2 209,20 225,2
209,21 225,2 209,22 225,2 209,23 225,2 209,24 225,2 209,25 225,2 209,26 225,2 209,27 225,2
209,28 225,2 209,29 225,2 209,30 -209,3 -257,1 -209,2 -241,1 -225,1 -209,2 -225,1 -209,34 -241,1
-209,9 -241,1 -209,9 273,1 -225,2 -209,5 289,1 273,1 257,1 241,1 225,1 -209,3 289,1 273,2 257,2
241,1 225,2 209,2 273,3 257,2 241,3 225,2 209,4 257,3 241,3 225,2 209,7 257,1 241,3 225,3 209,9
241,3 225,3 209,11 241,2 225,3 209,13 241,1 225,3 209,15 225,3 209,17 225,3 209,18 225,3 209,19
225,3 209,20 225,2 209,22 225,2 209,23 225,2 209,24 225,2 209,25 225,2 209,26 225,2 209,27 225,2
209,28 225,2 209,29 -209,1 -225,1 -209,1 -257,1 -209,2 -241,1 -225,1 -209,2 -225,2 -209,33
-241,1 -209,9 -241,1 -225,1 -209,8 273,1 -241,1 -225,1 -209,4 305,1 273,2 257,1 241,1 225,1
-225,2 305,1 289,1 273,2 257,2 241,2 225,1 209,2 273,3 257,2 241,3 225,2 209,4 257,3 241,3 225,3
209,6 257,1 241,3 225,3 209,9 241,3 225,3 209,11 241,2 225,3 209,13 241,1 225,3 209,15 225,4
209,16 225,3 209,18 225,3 209,19 225,3 209,20 225,3 209,21 225,3 209,22 225,2 209,24 225,2
209,25 225,2 209,26 225,2 209,27 225,2 209,28 -209,1 -225,1 -209,1 -257,1 -225,1 -209,1 -241,1
-225,1 -209,2 -225,2 -209,3 -225,1 -209,29 -241,1 -209,9 -241,1 -225,1 -209,7 289,1 273,1 -241,1
-225,1 -209,4 289,1 273,2 257,1 241,2 305,2 289,2 273,2 257,2 241,2 225,2 209,1 273,3 257,3
241,2 225,2 209,4 257,3 241,3 225,3 209,6 257,2 241,3 225,3 209,8 241,3 225,4 209,10 241,2 225,4
209,12 241,2 225,3 209,14 241,1 225,3 209,16 225,4 209,17 225,3 209,19 225,3 209,20 225,3 209,21
225,3 209,22 225,3 209,23 225,3 209,24 225,3 209,25 225,3 209,26 225,3 209,27 -209,1 -241,1
-209,1 -273,1 -225,1 -209,1 -257,1 -241,1 -209,2 -241,1 -225,2 -209,2 -225,2 -209,28 -257,1
-209,9 -257,1 -225,1 -209,7 289,1 273,1 -241,2 -225,1 -209,2 305,1 289,1 273,2 257,1 241,2 305,2
289,2 273,2 257,2 241,2 225,2 209,1 273,3 257,3 241,3 225,2 209,3 257,4 241,3 225,2 209,6 257,2
241,3 225,3 209,8 241,4 225,3 209,10 241,3 225,3 209,12 241,2 225,3 209,14 241,1 225,4 209,15
241,1 225,3 209,17 225,4 209,18 225,4 209,19 225,3 209,21 225,3 209,22 225,3 209,23 225,3 209,24
225,3 209,25 225,3 209,26 -209,1 -241,1 -225,1 -273,1 -225,1 -209,1 -257,1 -241,1 -225,1 -209,1
-241,1 -225,3 -209,1 -225,4 -209,2 -225,1 -209,23 -257,1 -209,9 -257,1 -241,1 -209,6 305,1 289,1
273,1 -241,2 -225,1 -209,1 321,1 305,1 289,1 273,2 257,2 241,1 305,1 289,3 273,2 257,3 241,2
225,2 273,3 257,3 241,3 225,2 209,3 257,4 241,3 225,3 209,5 257,2 241,4 225,3 209,7 241,5 225,3
209,9 241,3 225,4 209,11 241,3 225,3 209,13 241,2 225,3 209,15 241,1 225,4 209,16 241,1 225,3
209,18 241,1 225,3 209,19 241,1 225,3 209,20 241,1 225,3 209,21 241,1 225,3 209,22 241,1 225,2
209,24 241,1 225,2 209,25 241,1 225,2 209,26 -225,1 -257,1 -225,1 -289,1 -241,1 -209,1 -257,1
-241,1 -225,1 -209,1 -241,2 -225,2 -209,1 -241,1 -225,3 -209,2 -225,4 -209,20 -257,1 -209,9
-257,1 -241,1 -209,6 305,1 289,1 273,1 -257,1 -241,1 -225,1 321,1 305,2 289,1 273,2 257,2 241,1
305,1 289,3 273,3 257,2 241,2 225,2 273,4 257,3 241,3 225,2 209,2 273,1 257,4 241,3 225,2 209,5
257,3 241,3 225,3 209,7 257,1 241,4 225,3 209,9 241,4 225,3 209,11 241,3 225,3 209,13 241,2
225,4 209,14 241,2 225,3 209,16 241,2 225,3 209,17 241,1 225,3 209,19 241,1 225,3 209,20 241,1
225,3 209,21 241,1 225,3 209,22 241,1 225,3 209,23 241,1 225,3 209,24 -225,1 -257,1 -225,1
-289,1 -241,1 -225,1 -273,1 -257,1 -225,1 -209,1 -257,1 -241,2 -225,1 -209,1 -241,2 -225,2
-209,2 -225,4 -209,3 -225,3 -209,14 -273,1 -209,9 -273,1 -241,1 -209,5 321,1 305,1 289,1 273,1
-257,1 -241,1 337,1 321,1 305,2 289,1 273,2 257,2 241,1 305,1 289,3 273,3 257,2 241,3 225,1
273,4 257,3 241,3 225,2 209,2 273,2 257,3 241,3 225,3 209,4 257,4 241,3 225,3 209,6 257,2 241,4
225,3 209,8 241,5 225,3 209,10 241,4 225,3 209,12 241,3 225,3 209,14 241,3 225,3 209,15 241,2
225,3 209,17 241,2 225,3 209,18 241,2 225,3 209,19 241,2 225,3 209,20 241,2 225,2 209,22 241,2
225,2 209,23 241,2 225,2 209,24 -225,1 -273,1 -241,1 -305,1 -241,1 -225,1 -273,1 -257,1 -241,1
-209,1 -257,1 -241,3 -209,1 -241,4 -225,1 -209,1 -225,5 -209,2 -225,4 -209,4 -225,3 -209,6
-273,1 -209,9 -273,1 -257,1 -209,5 321,1 305,1 289,1 273,1 -257,1 337,1 321,2 305,2 289,2 273,2
257,2 305,1 289,4 273,2 257,3 241,2 225,1 289,1 273,4 257,3 241,3 225,2 209,1 273,2 257,4 241,3
225,3 209,3 257,4 241,4 225,2 209,6 257,3 241,3 225,3 209,8 257,1 241,4 225,3 209,10 241,4 225,4
209,11 241,4 225,3 209,13 241,3 225,3 209,15 241,3 225,3 209,16 241,2 225,3 209,18 241,2 225,3
209,19 241,2 225,3 209,20 241,2 225,3 209,21 241,2 225,3 209,22 241,2 225,3 209,23 -241,1 -273,1
-241,1 -305,1 -257,1 -225,1 -273,1 -257,1 -241,1 -225,1 -257,2 -241,2 -209,1 -257,1 -241,3
-225,1 -209,1 -241,3 -225,2 -209,2 -225,5 -209,3 -225,4 -209,5 -289,1 -225,2 -209,7 -273,1
-257,1 -209,5 321,1 305,1 289,2 337,2 321,2 305,2 289,2 273,2 257,2 305,2 289,3 273,3 257,2
241,3 289,2 273,3 257,3 241,3 225,2 209,1 273,3 257,4 241,3 225,2 209,3 257,5 241,3 225,3 209,5
257,3 241,4 225,3 209,7 257,2 241,4 225,3 209,9 257,1 241,4 225,3 209,11 241,4 225,3 209,13
241,4 225,3 209,14 241,3 225,3 209,16 241,3 225,3 209,17 241,3 225,3 209,18 241,3 225,2 209,20
241,3 225,2 209,21 241,2 225,3 209,22 -241,1 -289,1 -257,1 -305,1 -257,1 -241,1 -289,1 -273,1
-241,1 -225,1 -273,1 -257,2 -241,1 -209,1 -257,1 -241,3 -225,1 -209,1 -241,4 -225,2 -209,1
-241,2 -225,4 -209,2 -225,5 -209,4 -289,1 -225,3 -209,6 -273,1 -257,1 -225,1 -209,3 337,1 321,1
305,1 289,2 337,1 321,3 305,2 289,2 273,3 257,1 305,2 289,3 273,3 257,3 241,2 289,2 273,4 257,3
241,3 225,2 273,4 257,3 241,3 225,3 209,2 273,1 257,5 241,3 225,3 209,4 257,4 241,4 225,2 209,7
257,3 241,4 225,3 209,8 257,2 241,4 225,3 209,10 257,1 241,4 225,3 209,12 241,4 225,3 209,14
241,4 225,3 209,15 241,4 225,3 209,16 241,3 225,3 209,18 241,3 225,3 209,19 241,3 225,3 209,20
241,3 225,3 209,21 -257,1 -289,1 -257,1 -305,1 -273,1 -241,1 -289,1 -273,1 -257,1 -225,1 -273,1
-257,2 -241,1 -225,1 -257,3 -241,2 -209,1 -241,5 -225,1 -209,1 -241,4 -225,2 -209,2 -241,2
-225,4 -209,3 -289,1 -225,4 -209,5 -289,1 -273,1 -225,2 -209,2 321,2 305,1 289,2 321,4 305,2
289,3 273,2 257,1 305,2 289,4 273,3 257,2 241,2 289,3 273,3 257,4 241,2 225,2 273,4 257,4 241,3
225,3 209,1 273,2 257,4 241,3 225,3 209,4 257,5 241,3 225,3 209,6 257,3 241,4 225,3 209,8 257,2
241,4 225,3 209,10 257,2 241,4 225,3 209,11 257,1 241,4 225,3 209,13 241,4 225,3 209,15 241,4
225,3 209,16 241,4 225,3 209,17 241,4 225,2 209,19 241,4 225,2 209,20 241,3 225,3 209,21 -257,1
-289,1 -257,1 -321,1 -273,1 -241,1 -289,1 -273,1 -257,1 -241,1 -273,2 -257,2 -225,1 -257,4
-241,1 -209,1 -257,2 -241,3 -225,1 -209,1 -241,5 -225,2 -209,1 -241,4 -225,3 -209,2 -289,1
-241,1 -225,4 -209,3 337,1 -289,1 -273,1 -225,3 337,1 321,2 305,2 289,1 321,4 305,3 289,2 273,2
257,1 305,3 289,3 273,3 257,3 241,1 289,3 273,4 257,3 241,3 225,1 273,5 257,3 241,3 225,3 209,1
273,3 257,4 241,3 225,3 209,3 273,1 257,4 241,4 225,3 209,5 257,4 241,4 225,3 209,7 257,3 241,4
225,3 209,9 257,2 241,4 225,3 209,11 257,2 241,4 225,3 209,12 257,1 241,4 225,3 209,14 257,1
241,4 225,3 209,15 241,4 225,3 209,17 241,4 225,3 209,18 241,4 225,3 209,19 -273,1 -305,1 -273,1
-321,1 -273,1 -257,1 -305,1 -289,1 -257,1 -241,1 -273,3 -257,1 -225,1 -273,1 -257,3 -241,1
-225,1 -257,4 -241,1 -225,1 -209,1 -241,5 -225,2 -209,1 -241,5 -225,2 -209,2 -305,1 -241,3
-225,3 -209,2 337,1 -289,1 -273,1 -225,2 353,1 337,1 321,2 305,2 289,1 321,4 305,3 289,2 273,3
305,3 289,4 273,3 257,3 289,4 273,4 257,3 241,2 225,1 289,1 273,5 257,3 241,3 225,3 273,4 257,4
241,3 225,3 209,2 273,2 257,4 241,4 225,2 209,5 257,5 241,4 225,2 209,7 257,4 241,4 225,2 209,9
257,3 241,4 225,3 209,10 257,2 241,4 225,3 209,12 257,2 241,4 225,3 209,13 257,2 241,3 225,3
209,15 257,1 241,4 225,3 209,16 257,1 241,4 225,2 209,18 257,1 241,4 225,2 209,19 -273,1 -305,1
-273,1 -337,1 -289,1 -257,1 -305,1 -289,1 -273,1 -241,1 -289,1 -273,2 -257,1 -241,1 -273,2
-257,2 -241,1 -225,1 -257,4 -241,2 -209,1 -257,3 -241,3 -225,1 -209,1 -241,5 -225,3 -209,1
-305,1 -241,3 -225,4 -209,1 337,1 -305,1 -289,1 -241,1 369,1 353,1 337,1 321,2 305,2 289,1 321,4
305,3 289,3 273,2 305,4 289,3 273,3 257,3 289,5 273,3 257,3 241,3 289,2 273,4 257,4 241,3 225,2
273,4 257,4 241,3 225,3 209,2 273,3 257,4 241,3 225,3 209,4 273,1 257,5 241,3 225,3 209,6 257,5
241,3 225,3 209,8 257,4 241,4 225,2 209,10 257,3 241,4 225,3 209,11 257,3 241,3 225,3 209,13
257,2 241,4 225,3 209,14 257,2 241,4 225,2 209,16 257,2 241,3 225,3 209,17 257,2 241,3 225,3
209,18 -289,1 -321,1 -289,1 -337,1 -289,1 -273,1 -305,1 -289,1 -273,1 -257,1 -289,2 -273,2
-241,1 -273,4 -257,1 -225,1 -273,1 -257,4 -241,1 -225,1 -257,4 -241,2 -225,1 -209,1 -257,2
-241,4 -225,2 -209,1 -321,1 -241,4 -225,3 353,1 337,1 -305,1 -289,1 -241,1 353,2 337,2 321,2
305,2 321,5 305,3 289,2 273,2 305,5 289,3 273,3 257,2 289,6 273,3 257,3 241,2 289,3 273,4 257,4
241,3 225,1 273,5 257,4 241,3 225,3 209,1 273,4 257,4 241,3 225,3 209,3 273,2 257,4 241,4 225,3
209,5 273,1 257,4 241,4 225,3 209,7 257,5 241,3 225,3 209,9 257,4 241,4 225,2 209,11 257,3 241,4
225,3 209,12 257,3 241,4 225,2 209,14 257,3 241,3 225,3 209,15 257,2 241,4 225,3 209,16 257,2
241,4 225,2 209,18 -289,1 -321,1 -289,1 -337,1 -289,1 -273,1 -305,2 -273,1 -257,1 -289,2 -273,2
-241,1 -289,1 -273,3 -257,1 -241,1 -273,3 -257,2 -241,1 -225,1 -257,5 -241,2 -209,1 -257,4
-241,3 -225,1 -209,1 -321,1 -257,1 -241,4 -225,2 353,1 337,1 -305,1 -289,1 369,1 353,2 337,2
321,2 305,2 337,1 321,4 305,3 289,3 273,1 305,5 289,4 273,3 257,1 305,2 289,4 273,4 257,3 241,1
289,4 273,4 257,3 241,3 225,1 289,1 273,5 257,4 241,3 225,2 209,1 273,4 257,4 241,4 225,2 209,3
273,3 257,4 241,4 225,3 209,4 273,2 257,4 241,4 225,3 209,6 273,1 257,4 241,4 225,3 209,8 257,5
241,3 225,3 209,10 257,4 241,4 225,2 209,12 257,4 241,3 225,3 209,13 257,3 241,4 225,3 209,14
257,3 241,3 225,3 209,16 257,3 241,3 225,3 209,17 -289,1 -337,1 -289,1 -353,1 -305,1 -273,1
-321,1 -305,1 -289,1 -257,1 -305,1 -289,2 -273,1 -257,1 -289,2 -273,2 -257,1 -241,1 -273,4
-257,2 -225,1 -273,2 -257,4 -241,1 -225,1 -257,5 -241,2 -225,1 -209,1 -321,1 -257,3 -241,3
-225,1 353,1 337,1 385,1 369,2 353,2 337,2 321,2 305,2 337,2 321,4 305,3 289,3 321,2 305,4 289,3
273,3 257,1 305,3 289,4 273,3 257,4 289,5 273,4 257,3 241,3 289,2 273,5 257,4 241,3 225,2 273,5
257,4 241,3 225,3 209,2 273,4 257,4 241,3 225,3 209,4 273,3 257,4 241,3 225,3 209,6 273,2 257,4
241,4 225,3 209,7 273,1 257,4 241,4 225,3 209,9 257,5 241,3 225,3 209,11 257,4 241,4 225,3
209,12 257,4 241,3 225,3 209,14 257,4 241,3 225,3 209,15 257,4 241,3 225,2 209,17 -305,1 -337,1
-305,1 -353,1 -305,1 -289,1 -321,1 -305,1 -289,1 -273,1 -305,1 -289,2 -273,1 -257,1 -289,3
-273,2 -241,1 -273,5 -257,1 -241,1 -273,4 -257,2 -241,1 -225,1 -273,2 -257,4 -241,2 -225,1
-337,1 -257,4 -241,2 385,1 353,1 337,1 369,3 353,2 337,2 321,3 305,1 337,3 321,4 305,3 289,2
321,2 305,5 289,3 273,3 305,4 289,4 273,3 257,3 289,6 273,4 257,3 241,2 289,3 273,5 257,3 241,4
225,1 289,1 273,5 257,4 241,3 225,3 209,1 273,5 257,4 241,3 225,3 209,3 273,4 257,4 241,3 225,3
209,5 273,3 257,4 241,3 225,3 209,7 273,2 257,4 241,4 225,3 209,8 273,1 257,5 241,3 225,3 209,10
273,1 257,4 241,3 225,3 209,12 257,5 241,3 225,3 209,13 257,4 241,4 225,2 209,15 -305,1 -353,1
-305,1 -369,1 -305,1 -289,1 -321,1 -305,1 -289,1 -273,1 -305,2 -289,2 -257,1 -305,1 -289,3
-273,1 -257,1 -289,2 -273,3 -257,1 -241,1 -273,5 -257,2 -225,1 -273,3 -257,4 -241,1 -225,1
-337,1 -273,1 -257,4 -241,1 369,1 353,2 369,3 353,2 337,3 321,2 305,1 337,3 321,4 305,3 289,2
321,3 305,5 289,3 273,2 305,5 289,4 273,3 257,2 305,2 289,4 273,4 257,4 241,1 289,4 273,5 257,3
241,3 225,1 289,3 273,4 257,4 241,3 225,2 209,1 289,1 273,5 257,4 241,3 225,3 209,2 273,5 257,4
241,3 225,3 209,4 273,4 257,4 241,3 225,3 209,6 273,3 257,4 241,3 225,3 209,8 273,2 257,4 241,4
225,3 209,9 273,2 257,4 241,3 225,3 209,11 273,1 257,4 241,4 225,3 209,12 273,1 257,4 241,3
225,3 209,14 -321,1 -369,1 -305,1 -369,1 -321,1 -289,1 -337,1 -321,1 -305,1 -273,1 -321,1 -305,2
-289,1 -273,1 -305,1 -289,3 -273,1 -257,1 -289,4 -273,1 -257,1 -241,1 -289,1 -273,4 -257,2
-241,1 -273,4 -257,3 -241,1 -225,1 -337,1 -273,2 -257,4 369,1 353,2 369,3 353,3 337,2 321,3
337,4 321,4 305,3 289,1 321,4 305,4 289,3 273,2 305,6 289,4 273,3 257,1 305,3 289,4 273,4 257,4
289,5 273,4 257,4 241,3 289,4 273,4 257,4 241,3 225,2 289,2 273,5 257,3 241,4 225,2 209,2 273,6
257,4 241,3 225,2 209,4 273,5 257,4 241,3 225,3 209,5 273,4 257,4 241,3 225,3 209,7 273,3 257,4
241,3 225,3 209,9 273,3 257,4 241,3 225,3 209,10 273,2 257,4 241,3 225,3 209,12 273,2 257,4
241,3 225,3 209,13 -321,1 -369,1 -321,1 -369,1 -321,1 -305,1 -337,1 -321,1 -305,1 -289,1 -321,1
-305,2 -289,1 -273,1 -305,3 -289,2 -257,1 -289,4 -273,2 -257,1 -289,3 -273,3 -257,1 -241,1
-273,5 -257,3 -225,1 -353,1 -273,3 -257,2 385,1 369,2 353,1 369,4 353,2 337,3 321,2 337,5 321,4
305,2 289,1 321,5 305,4 289,3 273,1 321,2 305,5 289,3 273,4 305,4 289,4 273,4 257,3 305,1 289,5
273,4 257,4 241,2 289,5 273,4 257,3 241,3 225,2 289,3 273,5 257,3 241,4 225,2 209,1 289,2 273,4
257,4 241,4 225,2 209,3 273,5 257,4 241,4 225,2 209,5 273,5 257,4 241,3 225,3 209,6 273,4 257,4
241,3 225,3 209,8 273,3 257,4 241,4 225,2 209,10 273,3 257,4 241,3 225,3 209,11 273,3 257,4
241,3 225,2 209,13 -337,1 -369,1 -321,1 -369,1 -321,1 -305,1 -337,1 -321,1 -305,1 -289,1 -321,2
-305,2 -273,1 -305,4 -289,1 -257,1 -305,2 -289,3 -273,1 -257,1 -289,4 -273,2 -257,1 -241,1
-289,2 -273,4 -257,2 -241,1 -353,1 -273,4 -257,1 385,1 369,2 353,1 369,4 353,3 337,2 321,2 353,1
337,5 321,3 305,3 321,6 305,4 289,3 321,3 305,4 289,4 273,3 305,5 289,4 273,4 257,2 305,2 289,5
273,4 257,4 241,1 289,6 273,4 257,4 241,2 225,1 289,4 273,4 257,4 241,3 225,2 209,1 289,3 273,4
257,4 241,3 225,3 209,2 289,2 273,4 257,4 241,3 225,3 209,4 273,5 257,4 241,4 225,2 209,6 273,5
257,4 241,3 225,3 209,7 273,4 257,4 241,3 225,3 209,9 273,4 257,4 241,3 225,2 209,11 273,3 257,4
241,3 225,3 209,12 -337,1 -385,1 -321,1 -385,1 -337,1 -305,1 -353,1 -337,1 -321,1 -289,1 -337,1
-321,2 -305,1 -273,1 -321,1 -305,3 -289,1 -273,1 -305,3 -289,2 -273,1 -257,1 -289,5 -273,2
-257,1 -289,4 -273,3 -257,1 -241,1 -353,1 -289,1 -273,3 401,1 385,1 369,2 353,1 369,4 353,3
337,3 321,1 353,2 337,5 321,3 305,2 337,2 321,5 305,4 289,2 321,4 305,4 289,4 273,2 305,6 289,4
273,4 257,1 305,3 289,5 273,4 257,3 241,1 305,1 289,5 273,5 257,3 241,3 289,5 273,4 257,4 241,3
225,2 289,4 273,4 257,4 241,3 225,2 209,2 289,2 273,5 257,4 241,3 225,3 209,3 289,2 273,4 257,4
241,3 225,3 209,5 289,1 273,5 257,3 241,4 225,2 209,7 273,5 257,4 241,3 225,3 209,8 273,5 257,3
241,4 225,2 209,10 273,4 257,4 241,3 225,3 209,11 -353,1 -385,1 -337,1 -385,1 -337,1 -321,1
-353,1 -337,1 -321,1 -305,1 -337,1 -321,2 -305,1 -289,1 -321,2 -305,2 -289,1 -273,1 -305,4
-289,2 -257,1 -305,2 -289,4 -273,1 -257,1 -289,5 -273,2 -257,1 -241,1 -353,1 -289,3 -273,1 401,1
385,2 369,1 353,1 369,5 353,3 337,2 321,1 353,3 337,4 321,4 305,1 337,3 321,5 305,3 289,2 321,5
305,4 289,4 273,1 321,2 305,5 289,4 273,4 305,5 289,4 273,4 257,3 305,3 289,4 273,4 257,4 241,2
289,6 273,4 257,4 241,3 225,1 289,5 273,4 257,4 241,3 225,2 209,1 289,4 273,4 257,4 241,3 225,2
209,3 289,3 273,4 257,4 241,3 225,3 209,4 289,2 273,4 257,4 241,3 225,3 209,6 289,1 273,5 257,4
241,3 225,2 209,8 289,1 273,4 257,4 241,3 225,3 209,9 273,5 257,4 241,3 225,2 209,11 -353,1
-385,1 -337,1 -385,1 -337,1 -321,1 -353,1 -337,1 -321,1 -305,1 -337,2 -321,2 -289,1 -321,3
-305,2 -273,1 -321,1 -305,4 -289,1 -273,1 -305,3 -289,3 -273,1 -257,1 -305,1 -289,5 -273,2
-257,1 -369,1 -289,3 417,1 401,1 385,2 369,2 385,1 369,4 353,3 337,3 353,4 337,4 321,3 305,1
337,4 321,5 305,3 289,1 321,6 305,4 289,3 273,1 321,3 305,5 289,4 273,3 305,6 289,4 273,4 257,2
305,4 289,4 273,4 257,4 241,1 305,2 289,5 273,4 257,4 241,2 225,1 289,6 273,4 257,4 241,2 225,3
289,5 273,4 257,4 241,3 225,2 209,2 289,4 273,4 257,4 241,3 225,2 209,4 289,3 273,4 257,4 241,3
225,2 209,6 289,2 273,5 257,3 241,3 225,3 209,7 289,2 273,4 257,4 241,3 225,2 209,9 289,1 273,5
257,3 241,3 225,3 209,10 289,1 273,4 257,4 241,3 225,2 209,12 -369,1 -401,1 -353,1 -385,1 -353,1
-321,1 -369,1 -353,1 -337,1 -305,1 -337,3 -321,1 -289,1 -337,1 -321,3 -305,1 -289,1 -321,2
-305,3 -289,1 -273,1 -305,4 -289,3 -257,1 -305,3 -289,3 -273,2 -257,1 -369,1 -289,3 417,1 401,1
385,2 369,2 385,2 369,4 353,3 337,2 353,5 337,4 321,3 337,5 321,4 305,4 337,1 321,6 305,4 289,3
321,4 305,5 289,4 273,2 321,1 305,6 289,4 273,4 257,1 305,5 289,4 273,5 257,2 241,1 305,3 289,5
273,4 257,3 241,3 305,2 289,5 273,4 257,3 241,3 225,2 289,6 273,4 257,4 241,2 225,3 209,1 289,5
273,4 257,4 241,2 225,3 209,3 289,4 273,4 257,4 241,3 225,2 209,5 289,3 273,5 257,3 241,3 225,3
209,6 289,3 273,4 257,4 241,3 225,2 209,8 289,2 273,5 257,3 241,3 225,3 209,9 289,2 273,4 257,4
241,3 225,2 209,11 -369,1 -401,1 -353,1 -401,1 -353,1 -337,1 -369,1 -353,1 -337,1 -321,1 -353,1
-337,2 -321,1 -305,1 -337,1 -321,3 -305,1 -289,1 -321,3 -305,2 -289,1 -273,1 -321,1 -305,4
-289,2 -273,1 -305,4 -289,3 -273,1 -257,1 -369,1 -305,2 433,1 417,1 401,2 385,1 369,2 385,3
369,4 353,3 337,1 353,6 337,4 321,2 337,6 321,4 305,3 337,3 321,5 305,4 289,2 321,5 305,5 289,4
273,1 321,3 305,5 289,4 273,4 305,6 289,4 273,4 257,3 305,4 289,5 273,4 257,3 241,2 305,3 289,5
273,4 257,3 241,3 225,1 305,1 289,6 273,4 257,3 241,3 225,2 209,1 289,6 273,4 257,3 241,3 225,3
209,2 289,5 273,4 257,4 241,2 225,3 209,4 289,4 273,4 257,4 241,3 225,2 209,6 289,3 273,5 257,3
241,3 225,3 209,7 289,3 273,4 257,4 241,3 225,2 209,9 289,3 273,4 257,3 241,3 225,3 209,10
-385,1 -417,1 -353,1 -401,1 -369,1 -337,1 -369,1 -353,1 -337,1 -321,1 -353,2 -337,1 -321,1
-305,1 -337,3 -321,2 -289,1 -321,4 -305,2 -289,1 -321,3 -305,3 -289,1 -273,1 -305,5 -289,2
-273,1 -257,1 -385,1 -305,2 417,2 401,2 385,2 369,1 385,4 369,3 353,3 337,1 369,2 353,5 337,3
321,2 353,2 337,5 321,4 305,2 337,4 321,5 305,3 289,2 321,6 305,5 289,4 321,4 305,5 289,4 273,3
321,2 305,5 289,4 273,4 257,2 305,5 289,5 273,4 257,3 241,1 305,4 289,5 273,4 257,3 241,2 225,1
305,3 289,4 273,5 257,3 241,3 225,2 305,1 289,6 273,4 257,3 241,3 225,2 209,2 289,6 273,4 257,3
241,3 225,3 209,3 289,5 273,4 257,4 241,3 225,2 209,5 289,4 273,5 257,3 241,3 225,2 209,7 289,4
273,4 257,4 241,2 225,3 209,8 289,4 273,4 257,3 241,3 225,2 209,10 -385,1 -417,1 -369,1 -401,1
-369,1 -337,1 -385,1 -369,1 -353,1 -321,1 -353,2 -337,2 -305,1 -353,1 -337,3 -321,1 -305,1
-337,2 -321,3 -305,1 -289,1 -321,4 -305,2 -289,1 -273,1 -321,2 -305,4 -289,2 -273,1 -385,1
-305,1 433,1 417,2 401,2 385,2 369,1 385,5 369,3 353,3 369,3 353,5 337,3 321,1 353,4 337,4 321,4
305,1 337,5 321,5 305,3 289,1 337,2 321,5 305,5 289,3 321,5 305,5 289,4 273,2 321,3 305,5 289,4
273,4 257,1 321,1 305,5 289,5 273,4 257,3 305,5 289,5 273,4 257,3 241,2 305,4 289,4 273,5 257,3
241,2 225,2 305,3 289,5 273,4 257,3 241,3 225,2 209,1 305,2 289,5 273,4 257,3 241,3 225,2 209,3
305,1 289,5 273,4 257,4 241,2 225,3 209,4 289,5 273,4 257,4 241,3 225,2 209,6 289,5 273,4 257,3
241,3 225,3 209,7 -401,1 -417,1 -369,1 -417,1 -369,1 -353,1 -385,1 -369,1 -353,1 -321,1 -369,1
-353,2 -337,1 -321,1 -353,1 -337,3 -321,1 -305,1 -337,3 -321,2 -305,1 -289,1 -321,5 -305,2
-289,1 -321,4 -305,3 -289,1 433,1 -385,1 449,1 433,1 417,2 401,3 385,8 369,3 353,2 369,5 353,4
337,3 353,5 337,4 321,4 337,6 321,5 305,3 337,3 321,5 305,4 289,3 321,6 305,5 289,4 273,1 321,4
305,5 289,4 273,4 321,2 305,5 289,5 273,4 257,2 305,6 289,4 273,5 257,2 241,2 305,5 289,4 273,5
257,3 241,2 225,1 305,4 289,4 273,5 257,3 241,2 225,3 305,3 289,5 273,4 257,3 241,3 225,2 209,2
305,2 289,5 273,4 257,3 241,3 225,2 209,4 305,1 289,5 273,4 257,4 241,2 225,3 209,5 305,1 289,5
273,4 257,3 241,3 225,2 209,7 -401,1 -433,1 -369,1 -417,1 -385,1 -353,1 -385,1 -369,1 -353,1
-337,1 -369,1 -353,2 -337,1 -321,1 -353,2 -337,2 -321,1 -305,1 -337,4 -321,2 -289,1 -337,2
-321,3 -305,2 -289,1 -321,4 -305,3 -289,1 433,1 -385,1 449,1 433,2 417,2 401,2 385,2 401,2 385,4
369,3 353,2 369,6 353,3 337,3 353,6 337,4 321,3 353,2 337,6 321,4 305,2 337,5 321,4 305,5 289,1
337,2 321,5 305,5 289,4 321,5 305,5 289,4 273,3 321,3 305,5 289,5 273,3 257,2 321,2 305,5 289,4
273,4 257,3 241,1 305,6 289,4 273,4 257,3 241,3 305,5 289,4 273,4 257,3 241,3 225,2 305,4 289,5
273,4 257,3 241,2 225,3 209,1 305,3 289,5 273,4 257,3 241,3 225,2 209,3 305,2 289,5 273,4 257,3
241,3 225,2 209,5 -417,1 -433,1 -385,1 -417,1 -385,1 -353,1 -401,1 -385,1 -369,1 -337,1 -369,2
-353,2 -321,1 -353,3 -337,2 -305,1 -353,1 -337,4 -321,1 -305,1 -337,3 -321,3 -305,1 -289,1
-337,1 -321,4 -305,3 433,1 449,2 433,2 417,2 401,3 385,1 401,3 385,4 369,3 353,1 385,1 369,6
353,3 337,2 369,2 353,5 337,4 321,2 353,4 337,5 321,3 305,2 337,6 321,5 305,4 337,3 321,5 305,5
289,3 321,7 305,4 289,4 273,2 321,5 305,5 289,4 273,3 257,1 321,3 305,5 289,5 273,3 257,3 321,2
305,5 289,4 273,4 257,3 241,2 305,6 289,4 273,4 257,3 241,3 225,1 305,5 289,5 273,3 257,3 241,3
225,2 209,1 305,4 289,5 273,4 257,3 241,2 225,3 209,2 305,3 289,5 273,4 257,3 241,3 225,2 209,4
-417,1 -449,1 -385,1 -417,1 -385,1 -369,1 -401,1 -385,1 -369,1 -337,1 -385,1 -369,2 -353,1
-337,1 -369,1 -353,3 -337,1 -321,1 -353,2 -337,3 -321,1 -305,1 -337,4 -321,2 -305,1 -289,1
-337,3 -321,3 -305,2 433,1 449,2 433,2 417,3 401,2 385,1 401,4 385,4 369,3 385,3 369,5 353,3
337,1 369,3 353,5 337,4 321,1 353,5 337,5 321,3 305,1 353,1 337,6 321,4 305,4 337,5 321,4 305,5
289,2 337,2 321,6 305,4 289,4 273,1 321,6 305,5 289,4 273,3 321,4 305,5 289,5 273,3 257,2 321,3
305,5 289,5 273,3 257,3 241,1 321,2 305,5 289,4 273,4 257,3 241,2 225,1 305,6 289,4 273,4 257,3
241,3 225,2 305,5 289,5 273,4 257,2 241,3 225,2 209,2 -417,1 -449,1 -385,1 -433,1 -401,1 -369,1
-401,1 -385,1 -369,1 -353,1 -385,1 -369,2 -353,1 -337,1 -369,2 -353,2 -337,1 -321,1 -353,3
-337,2 -321,1 -305,1 -353,1 -337,4 -321,2 -305,1 -337,4 -321,3 -305,1 449,3 433,3 417,2 401,8
385,4 369,2 385,4 369,5 353,3 369,5 353,4 337,4 353,6 337,5 321,3 353,3 337,5 321,4 305,3 337,6
321,5 305,4 289,1 337,4 321,5 305,4 289,4 337,1 321,6 305,5 289,4 273,2 321,6 305,4 289,5 273,3
257,1 321,4 305,5 289,5 273,3 257,3 321,3 305,5 289,5 273,3 257,3 241,2 321,2 305,5 289,4 273,4
257,3 241,2 225,2 321,1 305,5 289,5 273,3 257,3 241,3 225,2 209,1 -433,1 -449,1 -401,1 -433,1
-401,1 -369,1 -401,2 -385,1 -353,1 -385,2 -369,2 -337,1 -369,3 -353,2 -321,1 -369,1 -353,3
-337,2 -321,1 -353,3 -337,3 -321,1 -305,1 -337,5 -321,2 -305,1 449,4 433,2 417,3 401,2 417,2
401,4 385,3 369,2 385,6 369,3 353,3 369,6 353,4 337,3 369,2 353,5 337,5 321,2 353,4 337,5 321,5
305,1 353,1 337,6 321,5 305,4 337,5 321,5 305,4 289,3 337,3 321,5 305,5 289,4 273,1 337,1 321,6
305,4 289,4 273,4 321,5 305,5 289,4 273,4 257,2 321,4 305,5 289,4 273,4 257,2 241,2 321,3 305,5
289,5 273,3 257,3 241,2 225,1 -449,1 -465,1 -401,1 -433,1 -401,1 -385,1 -417,1 -401,1 -385,1
-353,1 -401,1 -385,2 -369,1 -353,1 -385,1 -369,3 -353,1 -337,1 -369,2 -353,3 -337,1 -321,1
-353,4 -337,2 -321,1 -305,1 -353,2 -337,4 -321,1 465,1 449,4 433,3 417,2 401,2 417,3 401,4 385,3
369,1 385,7 369,3 353,2 385,2 369,5 353,4 337,2 369,3 353,6 337,4 321,1 353,6 337,4 321,5 353,3
337,5 321,5 305,3 337,6 321,5 305,4 289,2 337,4 321,5 305,5 289,3 273,1 337,2 321,6 305,5 289,3
273,3 337,1 321,6 305,4 289,4 273,3 257,2 321,5 305,5 289,4 273,4 257,2 241,1 321,4 305,5 289,4
273,4 257,2 241,3 -449,1 -465,1 -417,1 -449,1 -417,1 -385,1 -417,1 -401,1 -385,1 -369,1 -401,1
-385,2 -369,1 -353,1 -385,2 -369,2 -353,1 -337,1 -369,3 -353,2 -337,1 -321,1 -369,1 -353,4
-337,2 -321,1 -353,3 -337,4 465,1 449,5 433,2 417,3 401,1 417,4 401,4 385,3 401,3 385,5 369,3
353,1 385,3 369,5 353,4 337,1 369,5 353,5 337,4 369,1 353,6 337,4 321,4 353,4 337,5 321,5 305,2
353,2 337,5 321,5 305,4 289,1 337,6 321,4 305,5 289,3 337,4 321,5 305,5 289,3 273,2 337,2 321,6
305,4 289,4 273,3 257,1 337,1 321,5 305,5 289,4 273,3 257,3 -465,1 -481,1 -417,1 -449,1 -417,1
-385,1 -417,2 -401,1 -369,1 -401,2 -385,1 -369,1 -353,1 -385,3 -369,2 -337,1 -385,1 -369,3
-353,2 -337,1 -369,3 -353,2 -337,2 -321,1 -353,4 -337,3 -321,1 449,1 465,1 449,3 433,3 417,8
401,4 385,2 401,4 385,5 369,3 385,5 369,4 353,4 369,6 353,5 337,3 369,3 353,5 337,5 321,2 353,6
337,5 321,4 305,1 353,3 337,6 321,4 305,4 353,1 337,6 321,5 305,4 289,2 337,5 321,5 305,5 289,3
273,1 337,4 321,5 305,4 289,4 273,3 337,2 321,6 305,4 289,4 273,3 257,2 -465,1 -481,1 -417,1
-449,1 -417,1 -401,1 -433,1 -417,1 -401,1 -369,1 -417,1 -401,2 -385,1 -369,1 -401,1 -385,3
-369,1 -353,1 -385,2 -369,3 -353,1 -337,1 -369,3 -353,3 -337,1 -321,1 -369,2 -353,3 -337,3 465,3
449,3 433,3 417,2 433,2 417,4 401,4 385,1 401,6 385,4 369,2 385,6 369,4 353,3 385,2 369,6 353,4
337,2 369,4 353,5 337,5 321,1 369,1 353,6 337,5 321,4 353,5 337,5 321,4 305,3 353,3 337,5 321,5
305,4 289,1 337,6 321,5 305,5 289,3 337,5 321,5 305,4 289,4 273,2 337,4 321,5 305,4 289,4 273,3
257,1 -481,2 -433,1 -465,1 -433,1 -401,1 -433,1 -417,1 -401,1 -385,1 -417,1 -401,2 -385,1 -369,1
-401,2 -385,2 -369,1 -353,1 -385,3 -369,2 -353,1 -337,1 -369,4 -353,3 -337,1 -369,3 -353,3
-337,2 465,4 449,3 433,2 417,2 433,3 417,4 401,3 385,1 417,1 401,6 385,4 369,1 401,2 385,5 369,4
353,2 385,4 369,5 353,4 337,1 369,6 353,5 337,4 369,3 353,5 337,5 321,3 353,6 337,5 321,4 305,2
353,4 337,5 321,5 305,4 353,2 337,6 321,5 305,4 289,2 337,6 321,5 305,4 289,4 273,1 -481,2
-433,1 -465,1 -433,1 -401,1 -433,2 -417,1 -385,1 -417,2 -401,1 -385,1 -369,1 -401,3 -385,1
-369,1 -353,1 -385,4 -369,2 -353,1 -385,2 -369,3 -353,2 -337,1 -369,4 -353,3 -337,1 465,4 449,3
433,3 417,1 433,4 417,4 401,3 417,3 401,5 385,4 401,4 385,5 369,3 353,1 385,5 369,5 353,4 385,1
369,6 353,5 337,3 369,4 353,5 337,5 321,2 369,1 353,6 337,5 321,4 305,1 353,5 337,5 321,5 305,3
353,3 337,6 321,5 305,3 289,2 353,2 337,5 321,5 305,4 289,4 -481,2 -433,1 -465,1 -433,1 -417,1
-449,1 -433,1 -417,1 -385,1 -417,3 -401,1 -369,1 -417,1 -401,2 -385,2 -369,1 -401,1 -385,3
-369,2 -353,1 -385,3 -369,3 -353,1 -337,1 -385,1 -369,4 -353,2 -337,1 481,1 465,4 449,3 433,8
417,4 401,2 417,4 401,5 385,3 401,5 385,4 369,4 385,6 369,5 353,3 385,3 369,5 353,5 337,2 369,6
353,5 337,4 321,1 369,3 353,6 337,4 321,4 353,7 337,4 321,5 305,2 353,5 337,5 321,5 305,3 289,1
353,3 337,5 321,5 305,4 289,3 -481,2 -433,1 -465,1 -449,1 -417,1 -449,1 -433,1 -417,1 -401,1
-433,1 -417,2 -401,1 -385,1 -417,1 -401,3 -385,1 -369,1 -401,2 -385,3 -369,1 -353,1 -385,4
-369,2 -353,1 -337,1 -385,2 -369,4 -353,2 481,1 465,4 449,3 433,3 449,1 433,5 417,3 401,2 417,5
401,5 385,2 401,6 385,4 369,3 401,1 385,6 369,5 353,2 385,4 369,5 353,5 337,1 369,7 353,5 337,4
369,4 353,6 337,4 321,3 369,2 353,6 337,4 321,5 305,1 353,6 337,5 321,4 305,4 -481,2 -449,1
-481,1 -449,1 -417,1 -449,1 -433,1 -417,1 -401,1 -433,1 -417,2 -401,1 -385,1 -417,2 -401,2
-385,1 -369,1 -401,3 -385,2 -369,1 -353,1 -401,1 -385,3 -369,3 -353,1 -385,3 -369,3 -353,2 481,2
465,4 449,3 433,2 449,2 433,5 417,3 401,1 417,6 401,4 385,2 417,1 401,6 385,4 369,2 401,3 385,5
369,5 353,1 385,5 369,5 353,5 385,2 369,6 353,4 337,4 369,6 353,5 337,4 321,2 369,3 353,6 337,5
321,4 369,1 353,6 337,5 321,4 305,3 1,409 65,480 161,1 65,499 81,1 65,1 81,1 177,1 65,505 81,1
65,2 81,1 65,2 97,1 65,1 97,1 65,1 113,1 65,1 113,1 65,1 113,1 65,1 177,1 65,512 81,1 65,4 81,1
65,3 97,1 65,3 113,1 65,3 113,1 65,3 129,1 65,3 129,1 65,2 129,1 65,2 145,1 65,2 145,1 65,2
145,1 81,1 65,1 145,1 81,1 65,1 161,1 81,1 145,1 65,519 81,1 65,4 97,1 65,4 97,1 65,4 113,1 65,4
113,1 65,3 129,1 65,3 129,1 65,3 129,1 81,1 65,2 145,1 81,1 65,2 145,1 81,1 65,1 145,1 81,1 65,1
161,1 97,1 65,1 161,1 97,1 65,1 161,1 97,1 65,519 81,1 65,5 81,1 65,5 97,1 65,5 97,1 65,5 113,1
65,4 113,1 65,4 129,1 81,1 65,3 129,1 81,1 65,3 129,1 81,1 65,2 145,1 97,1 65,2 145,1 97,1 65,2
145,1 97,1 65,2 145,1 97,1 65,2 161,1 97,1 65,2 161,1 97,1 65,1 161,1 97,1 65,516 81,1 65,7 81,1
65,6 97,1 65,6 97,1 65,6 97,1 65,5 113,1 65,5 113,1 81,1 65,4 129,1 81,1 65,4 129,1 97,1 65,3
129,1 97,1 65,3 145,1 97,1 65,3 145,1 97,1 65,3 145,1 113,1 65,2 145,1 113,1 65,2 161,1 113,1
65,2 161,1 113,1 65,2 161,1 113,1 65,2 161,1 113,1 65,518 81,1 65,7 81,1 65,7 97,1 65,7 97,1
65,6 113,1 65,6 113,1 81,1 65,5 113,1 81,1 65,4 129,1 97,1 65,4 129,1 97,1 65,4 129,1 97,1 65,4
145,1 97,1 65,3 145,1 113,1 65,3 145,1 113,1 81,1 65,2 145,1 113,1 81,1 65,2 161,1 113,1 81,1
65,2 161,1 113,1 81,1 65,2 161,1 113,1 81,1 65,1 161,1 113,1 81,1 65,1 161,1 113,1 81,1 65,510
81,1 65,9 81,1 65,8 81,1 65,8 97,1 65,8 97,1 65,7 113,1 81,1 65,6 113,1 81,1 65,6 113,1 97,1
65,5 129,1 97,1 65,5 129,1 97,1 65,5 129,1 97,1 81,1 65,3 145,1 113,1 81,1 65,3 145,1 113,1 81,1
65,3 145,1 113,1 81,1 65,3 145,1 113,1 81,1 65,3 161,1 113,1 81,1 65,2 161,1 129,1 81,1 65,2
161,1 129,1 81,1 65,2 177,1 129,1 81,1 65,2 161,1 129,1 81,1 65,508 81,1 65,10 81,1 65,9 97,1
65,9 97,1 65,8 97,1 81,1 65,7 113,1 81,1 65,7 113,1 81,1 65,6 113,1 97,1 65,6 129,1 97,1 81,1
65,5 129,1 97,1 81,1 65,4 129,1 113,1 81,1 65,4 145,1 113,1 81,1 65,4 145,1 113,1 81,1 65,4
145,1 113,1 97,1 65,3 145,1 113,1 97,1 65,3 161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,3 161,1
129,1 97,1 65,3 161,1 129,1 97,1 65,2 177,1 129,1 97,1 65,492 81,1 65,11 81,1 65,11 81,1 65,10
97,1 65,10 97,1 81,1 65,8 97,1 81,1 65,8 113,1 81,1 65,8 113,1 97,1 65,7 113,1 97,1 81,1 65,6
129,1 97,1 81,1 65,5 129,1 97,1 81,1 65,5 129,1 113,1 81,1 65,5 145,1 113,1 97,1 65,5 145,1
113,1 97,1 65,4 145,1 113,1 97,1 65,4 145,1 129,1 97,1 65,4 161,1 129,1 97,1 65,4 161,1 129,1
97,1 65,3 161,1 129,1 97,1 65,3 177,1 129,1 97,1 65,3 161,1 129,1 97,1 65,488 81,1 65,13 81,1
65,12 81,1 65,11 97,1 65,11 97,1 81,1 65,9 97,1 81,1 65,9 113,1 81,1 65,8 113,1 97,1 81,1 65,7
113,1 97,1 81,1 65,7 129,1 97,1 81,1 65,6 129,1 113,1 81,1 65,6 129,1 113,1 97,1 65,6 145,1
113,1 97,1 65,5 145,1 113,1 97,1 65,5 145,1 113,1 97,1 65,5 145,1 129,1 97,1 81,1 65,4 161,1
129,1 97,1 81,1 65,3 161,1 129,1 113,1 81,1 65,3 161,1 129,1 113,1 81,1 65,3 161,1 129,1 113,1
81,1 65,3 177,1 129,1 113,1 81,1 65,460 81,1 65,15 81,1 65,14 81,1 65,13 81,1 65,12 97,1 81,1
65,11 97,1 81,1 65,10 97,1 81,1 65,10 113,1 97,1 81,1 65,8 113,1 97,1 81,1 65,8 113,1 97,1 81,1
65,8 129,1 97,1 81,1 65,7 129,1 113,1 97,1 65,7 129,1 113,1 97,1 65,6 129,1 113,1 97,1 65,6
145,1 113,1 97,1 81,1 65,5 145,1 129,1 97,1 81,1 65,5 145,1 129,1 97,1 81,1 65,4 145,1 129,1
113,1 81,1 65,4 161,1 129,1 113,1 81,1 65,4 161,1 129,1 113,1 81,1 65,4 177,1 129,1 113,1 81,1
65,3 161,1 129,1 113,1 81,1 65,433 81,1 65,17 81,1 65,16 81,1 65,15 81,1 65,14 97,1 81,1 65,13
97,1 81,1 65,12 97,1 81,1 65,11 97,1 81,2 65,10 113,1 97,1 81,1 65,9 113,1 97,1 81,1 65,9 113,1
97,1 81,1 65,8 129,1 97,1 81,1 65,8 129,1 113,1 97,1 65,8 129,1 113,1 97,1 81,1 65,6 129,1 113,1
97,1 81,1 65,6 145,1 113,1 97,1 81,1 65,6 145,1 129,1 97,1 81,1 65,5 145,1 129,1 113,1 81,1 65,5
145,1 129,1 113,1 81,1 65,5 161,1 129,1 113,1 81,1 65,4 161,1 129,1 113,1 81,1 65,4 161,1 129,1
113,1 97,1 65,4 177,1 129,1 113,1 97,1 65,435 81,1 65,17 81,1 65,16 81,1 65,15 81,1 65,15 97,1
81,1 65,13 97,1 81,1 65,12 97,1 81,1 65,12 97,1 81,2 65,10 113,1 97,1 81,1 65,10 113,1 97,1 81,1
65,9 113,1 97,1 81,1 65,9 113,1 97,1 81,1 65,8 129,1 97,2 65,8 129,1 113,1 97,1 81,1 65,6 129,1
113,1 97,1 81,1 65,6 129,1 113,1 97,1 81,1 65,6 145,1 113,1 97,1 81,1 65,5 145,1 129,1 97,1 81,1
65,5 145,1 129,1 113,1 81,1 65,5 145,1 129,1 113,1 81,1 65,5 145,1 129,1 113,1 81,1 65,4 145,1
129,1 113,1 97,1 65,436 81,1 65,17 81,1 65,16 81,1 65,16 81,1 65,15 81,2 65,13 97,1 81,1 65,12
97,1 81,1 65,12 97,1 81,2 65,10 97,1 81,2 65,10 113,1 97,1 81,1 65,9 113,1 97,1 81,1 65,9 113,1
97,1 81,1 65,8 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,7 129,1 113,1 97,1 81,1 65,6 129,1
113,1 97,1 81,1 65,6 129,1 113,1 97,1 81,1 65,6 129,1 113,1 97,1 81,1 65,5 145,1 113,1 97,1 81,1
65,5 145,1 129,1 113,1 81,1 65,5 145,1 129,1 113,1 81,1 65,439 81,1 65,18 81,1 65,17 81,1 65,16
81,1 65,15 81,2 65,13 97,1 81,1 65,13 97,1 81,1 65,12 97,1 81,2 65,10 97,1 81,2 65,10 113,1 97,1
81,1 65,9 113,1 97,1 81,1 65,9 113,1 97,1 81,1 65,9 113,1 97,1 81,1 65,8 113,1 97,2 81,1 65,7
129,1 113,1 97,1 81,1 65,6 129,1 113,1 97,1 81,1 65,6 129,1 113,1 97,1 81,1 65,6 129,1 113,1
97,1 81,1 65,6 129,1 113,1 97,1 81,1 65,5 129,1 113,1 97,1 81,1 65,440 81,1 65,18 81,1 65,17
81,1 65,16 81,1 65,15 81,2 65,14 97,1 81,1 65,13 97,1 81,1 65,12 97,1 81,2 65,11 97,1 81,2 65,10
97,2 81,1 65,10 113,1 97,1 81,1 65,9 113,1 97,1 81,1 65,9 113,1 97,1 81,1 65,8 113,1 97,2 81,1
65,7 113,2 97,1 81,1 65,7 129,1 113,1 97,1 81,1 65,6 129,1 113,1 97,1 81,1 65,6 129,1 113,1 97,1
81,1 65,6 129,1 113,1 97,1 81,1 65,441 81,1 65,18 81,1 65,17 81,1 65,16 81,1 65,15 81,2 65,14
81,2 65,13 97,1 81,1 65,12 97,1 81,2 65,11 97,1 81,2 65,10 97,2 81,1 65,10 113,1 97,1 81,1 65,9
113,1 97,1 81,1 65,9 113,1 97,1 81,1 65,9 113,1 97,2 81,1 65,7 113,1 97,2 81,1 65,7 113,2 97,1
81,1 65,6 129,1 113,1 97,1 81,1 65,6 129,1 113,1 97,1 81,1 65,6 81,1 65,436 81,1 65,18 81,1
65,17 81,1 65,17 81,1 65,16 81,2 65,14 81,2 65,13 97,1 81,1 65,13 97,1 81,2 65,11 97,1 81,2
65,11 97,2 81,1 65,10 97,2 81,1 65,10 113,1 97,1 81,1 65,9 113,1 97,1 81,1 65,9 113,1 97,1 81,2
65,7 113,1 97,2 81,1 65,7 113,2 97,1 81,1 65,7 129,1 113,1 97,1 81,1 65,6 81,1 65,439 81,1 65,19
81,1 65,18 81,1 65,17 81,1 65,16 81,2 65,14 81,2 65,14 97,1 81,1 65,13 97,1 81,2 65,11 97,1 81,2
65,11 97,2 81,1 65,10 97,2 81,1 65,10 113,1 97,1 81,1 65,9 113,1 97,1 81,1 65,9 113,1 97,1 81,2
65,8 113,1 97,2 81,1 65,7 113,1 97,2 81,1 65,7 81,1 65,440 81,1 65,19 81,1 65,18 81,1 65,17 81,2
65,15 81,2 65,15 81,2 65,14 97,1 81,2 65,12 97,1 81,2 65,12 97,1 81,2 65,11 97,2 81,1 65,11 97,2
81,1 65,10 113,1 97,1 81,1 65,10 113,1 97,1 81,2 65,8 113,1 97,1 81,2 65,8 113,1 97,2 81,1 65,8
81,1 65,4 81,1 65,436 81,1 65,19 81,1 65,18 81,1 65,17 81,2 65,16 81,2 65,15 81,2 65,14 97,1
81,2 65,13 97,1 81,2 65,12 97,1 81,2 65,11 97,2 81,1 65,11 97,2 81,1 65,10 113,1 97,1 81,1 65,10
113,1 97,1 81,2 65,9 81,1 65,4 81,1 65,416 81,1 65,20 81,1 65,19 81,1 65,19 81,1 65,18 81,2
65,16 81,2 65,15 81,2 65,14 97,1 81,2 65,13 97,1 81,2 65,12 97,1 81,2 65,12 97,2 81,1 65,11 97,2
81,1 65,11 97,2 81,1 65,10 81,1 65,4 81,1 65,417 81,1 65,21 81,1 65,20 81,1 65,19 81,1 65,18
81,2 65,16 81,2 65,15 81,2 65,15 97,1 81,2 65,13 97,1 81,2 65,12 97,1 81,2 65,12 97,2 81,1 65,11
97,2 81,1 65,11 81,1 65,1 81,1 65,2 81,1 65,418 81,1 65,21 81,1 65,20 81,1 65,19 81,2 65,17 81,2
65,16 81,2 65,16 81,3 65,14 97,1 81,2 65,13 97,1 81,2 65,13 97,1 81,2 65,12 97,2 81,1 65,12 81,3
65,2 81,1 65,396 81,1 65,22 81,1 65,21 81,1 65,20 81,1 65,19 81,2 65,17 81,2 65,17 81,2 65,16
81,3 65,14 97,1 81,2 65,14 97,1 81,2 65,13 97,1 81,2 65,12 97,1 81,2 65,2 81,1 65,396 81,1 65,23
81,1 65,22 81,1 65,21 81,2 65,19 81,2 65,18 81,2 65,17 81,3 65,15 97,1 81,2 65,15 97,1 81,2
65,14 97,1 81,2 65,13 97,1 81,2 65,13 97,1 81,2 65,2 81,1 65,2 81,1 65,369 81,1 65,24 81,1 65,23
81,1 65,22 81,1 65,21 81,2 65,19 81,2 65,18 81,2 65,17 81,3 65,16 97,1 81,2 65,15 97,1 81,2
65,14 97,1 81,2 65,14 97,1 81,5 65,2 81,2 65,368 81,1 65,25 81,1 65,23 81,1 65,22 81,2 65,20
81,2 65,19 81,2 65,19 81,3 65,17 81,3 65,16 97,1 81,2 65,15 97,1 81,2 65,15 97,1 81,5 65,2 81,2
65,341 81,1 65,26 81,1 65,25 81,1 65,24 81,1 65,23 81,2 65,21 81,2 65,20 81,3 65,18 81,3 65,17
81,3 65,16 97,1 81,2 65,16 97,1 81,6 65,1 81,2 65,2 81,1 65,338 81,1 65,26 81,1 65,25 81,1 65,24
81,2 65,22 81,2 65,21 81,2 65,20 81,3 65,18 81,3 65,17 97,1 81,2 65,17 97,1 81,4 97,1 81,4 65,2
81,1 65,312 81,1 65,25 81,1 65,26 81,1 65,26 81,1 65,25 81,2 65,22 81,2 65,21 81,3 65,19 81,3
65,19 81,3 65,18 97,1 81,4 97,1 81,5 65,1 81,2 65,3 81,1 65,282 81,1 65,24 81,1 65,25 81,1 65,26
81,1 65,26 81,2 65,24 81,2 65,23 81,3 65,21 81,3 65,20 81,3 65,19 97,1 81,1 97,1 81,2 97,1 81,8
65,3 81,1 65,282 81,1 65,24 81,1 65,25 81,1 65,26 81,2 65,26 81,2 65,24 81,2 65,23 81,3 65,21
81,3 65,20 113,1 97,2 81,2 97,1 81,10 65,1 81,1 65,5 81,1 65,252 81,1 65,23 81,1 65,24 81,1
65,25 81,1 65,26 81,2 65,26 81,2 65,25 81,3 65,23 81,3 65,21 81,3 65,20 113,1 97,2 81,2 97,1
81,13 65,2 81,1 65,1 81,1 65,229 81,1 65,22 81,1 65,23 81,1 65,24 81,1 65,25 81,2 65,25 81,2
65,26 81,3 65,24 81,3 65,23 81,3 65,22 113,1 97,2 81,2 97,1 81,13 65,2 81,1 65,1 81,2 65,5 81,1
65,179 81,1 65,20 81,1 65,21 81,1 65,22 81,1 65,23 81,2 65,23 81,2 65,24 81,2 65,25 81,3 65,25
81,3 65,25 81,3 65,23 113,1 97,5 81,2 97,1 81,11 65,1 81,4 65,3 81,1 65,1 81,1 65,5 81,1 65,1
81,1 65,151 81,1 65,19 81,1 65,20 81,1 65,21 81,1 65,22 81,2 65,22 81,2 65,23 81,3 65,23 81,3
65,24 81,3 65,25 81,3 65,25 113,1 97,5 81,2 97,1 81,11 65,1 81,5 65,2 81,4 65,4 81,1 65,1 81,1
65,6 81,1 65,1 81,1 65,105 81,1 65,17 81,1 65,18 81,1 65,19 81,1 65,20 81,1 65,21 81,2 65,21
81,2 65,22 81,3 65,22 81,3 65,23 81,3 65,24 81,3 65,25 81,3 65,25 113,1 97,5 81,2 97,2 81,16
65,2 81,4 65,4 81,4 65,5 81,1 65,1 81,1 65,7 81,1 65,1 81,1 65,8 81,1 65,11 81,1 65,12 81,1
65,13 81,1 65,14 81,1 65,15 81,1 65,16 81,1 65,17 81,1 65,18 81,1 65,19 81,2 65,19 81,2 65,20
81,3 65,20 81,3 65,21 81,3 65,22 81,3 65,23 81,3 65,24 81,3 65,25 113,1 97,6 81,1 97,2 81,2 97,1
81,13 65,2 81,5 65,3 81,4 65,5 81,4 65,6 81,3 65,8 81,1 65,1 81,1 65,9 81,1 65,1 81,1 65,10 81,1
65,13 81,1 65,14 81,1 65,15 81,1 65,16 81,1 65,17 81,2 65,17 81,3 65,17 81,3 65,18 81,3 65,19
81,3 65,20 81,3 65,21 81,3 65,22 81,3 65,23 81,3 65,24 113,1 97,9 81,2 97,1 81,14 65,1 81,5 65,3
81,4 65,5 81,4 65,6 81,4 65,7 81,3 65,9 81,3 65,10 81,3 65,11 81,3 65,12 81,3 65,13 81,3 65,14
81,3 65,15 81,3 65,16 81,3 65,17 81,3 65,18 81,3 65,19 81,3 65,20 81,3 65,21 81,3 65,22 81,3
65,23 113,1 97,10 81,1 97,2 81,13 65,1 81,5 65,3 81,5 65,4 81,4 65,6 81,4 65,7 81,4 65,8 81,3
65,10 81,3 65,11 81,3 65,12 81,3 65,13 81,3 65,14 81,3 65,15 81,3 65,16 81,3 65,17 81,3 65,18
81,3 65,19 81,3 65,20 81,3 65,21 81,4 65,21 81,4 65,22 129,1 113,2 97,2 113,1 97,5 81,1 97,2
81,3 97,1 81,16 65,2 81,5 65,4 81,5 65,5 81,4 65,7 81,4 65,8 81,4 65,9 81,4 65,10 81,3 65,12
81,3 65,13 81,3 65,14 81,3 65,15 81,3 65,16 81,3 65,17 81,3 65,18 81,3 65,19 81,4 65,19 81,4
65,20 81,4 65,21 129,1 113,2 97,2 113,1 97,10 81,1 97,1 81,16 65,2 81,6 65,3 81,5 65,5 81,5 65,6
81,4 65,8 81,4 65,9 81,4 65,10 81,4 65,11 81,4 65,12 81,4 65,13 81,4 65,14 81,4 65,15 81,4 65,16
81,4 65,17 81,4 65,18 81,4 65,19 81,4 65,20 81,4 65,21 129,1 113,2 97,2 113,1 97,13 81,4 97,1
81,11 65,1 81,6 65,3 81,6 65,4 81,5 65,6 81,5 65,7 81,5 65,8 81,4 65,10 81,4 65,11 81,4 65,12
81,4 65,13 81,4 65,14 81,4 65,15 81,4 65,16 81,4 65,17 81,4 65,18 81,4 65,19 81,4 65,20 129,1
113,2 97,2 113,1 97,13 81,2 97,1 81,1 97,1 81,11 65,1 81,7 65,2 81,6 65,4 81,6 65,5 81,5 65,7
81,5 65,8 81,5 65,9 81,5 65,10 81,4 65,12 81,4 65,13 81,4 65,14 81,4 65,15 81,4 65,16 81,4 65,17
81,4 65,18 81,4 65,19 129,1 113,5 97,2 113,1 97,11 81,1 97,4 81,3 97,1 81,1 97,1 81,12 65,2 81,7
65,3 81,6 65,5 81,6 65,6 81,5 65,8 81,5 65,9 81,5 65,10 81,5 65,11 81,5 65,12 81,5 65,13 81,5
65,14 81,5 65,15 81,5 65,16 81,5 65,17 81,5 65,18 129,1 113,5 97,2 113,1 97,11 81,1 97,4 81,3
97,1 81,1 97,1 81,5 97,1 81,1 97,1 81,4 65,2 81,7 65,3 81,7 65,4 81,6 65,6 81,6 65,7 81,6 65,8
81,5 65,10 81,5 65,11 81,5 65,12 81,5 65,13 81,5 65,14 81,5 65,15 81,5 65,16 81,5 65,17 129,1
113,5 97,2 113,2 97,16 81,2 97,4 81,4 97,1 81,1 97,1 81,5 65,1 81,7 65,3 81,7 65,4 81,7 65,5
81,6 65,7 81,6 65,8 81,6 65,9 81,6 65,10 81,5 65,12 81,5 65,13 81,5 65,14 81,5 65,15 81,5 65,16
81,5 65,17 129,1 113,6 97,1 113,2 97,16 81,2 97,4 81,4 97,4 81,4 65,1 97,1 81,1 97,1 81,5 65,2
97,1 81,6 65,4 81,7 65,5 81,7 65,6 81,6 65,8 81,6 65,9 81,6 65,10 81,6 65,11 81,6 65,12 81,6
65,13 81,6 65,14 81,6 65,15 145,1 113,9 97,2 113,1 97,14 81,1 97,5 81,3 97,4 81,5 97,3 81,5 65,2
97,1 81,1 97,1 81,5 65,3 97,1 81,6 65,5 97,1 81,6 65,6 81,7 65,7 81,6 65,9 81,6 65,10 81,6 65,11
81,6 65,12 81,6 65,13 97,1 81,5 65,14 97,1 81,5 65,15 145,1 129,2 113,8 97,1 113,1 97,14 81,1
97,5 81,3 97,5 81,4 97,4 81,5 65,1 97,3 81,5 65,3 97,3 81,5 65,4 97,1 81,1 97,1 81,4 65,6 97,1
81,6 65,7 97,1 81,6 65,8 97,1 81,6 65,9 97,1 81,5 65,11 97,1 81,5 65,12 97,1 81,5 65,13 97,1
81,5 65,14 145,1 129,2 113,2 129,1 113,8 97,3 113,1 97,16 81,2 97,5 81,4 97,4 81,5 65,1 97,4
81,5 65,2 97,3 81,5 65,4 97,3 81,5 65,5 97,3 81,4 65,7 97,1 81,1 97,1 81,4 65,8 97,1 81,6 65,9
97,1 81,6 65,10 97,1 81,6 65,11 97,1 81,6 65,12 97,1 81,6 65,13 145,1 129,2 113,2 129,1 113,9
97,2 113,1 97,16 81,2 97,6 81,3 97,5 81,4 65,1 97,4 81,5 65,2 97,4 81,5 65,3 97,4 81,4 65,5 97,3
81,5 65,6 97,3 81,5 65,7 97,3 81,4 65,9 97,3 81,4 65,10 97,3 81,4 65,11 97,3 81,4 65,12 145,1
129,2 113,2 129,1 113,10 97,1 113,2 97,16 81,1 97,6 81,3 97,5 81,5 97,5 81,4 65,2 97,4 81,5 65,3
97,4 81,5 65,4 97,4 81,4 65,6 97,3 81,5 65,7 97,3 81,5 65,8 97,3 81,5 65,9 97,3 81,4 65,11 97,3
81,4 65,12 145,1 129,3 113,1 129,1 113,13 97,2 113,1 97,1 113,1 97,11 81,1 97,6 81,3 97,6 81,4
97,5 81,5 65,1 97,5 81,4 65,3 97,4 81,5 65,4 97,4 81,5 65,5 97,4 81,4 65,7 97,4 81,4 65,8 97,4
81,4 65,9 97,3 81,5 65,10 145,1 129,5 113,2 129,1 113,11 97,1 113,1 97,1 113,1 97,19 81,2 97,6
81,4 97,6 81,4 65,1 97,5 81,5 65,2 97,5 81,4 65,4 97,5 81,4 65,5 97,4 81,5 65,6 97,4 81,5 65,7
97,4 81,4 65,9 97,4 81,4 65,10 145,1 129,5 113,2 129,1 113,11 97,1 113,4 97,3 113,1 97,1 113,1
97,12 81,2 97,7 81,3 97,6 81,4 65,1 97,6 81,4 65,2 97,5 81,5 65,3 97,5 81,4 65,5 97,5 81,4 65,6
97,4 81,5 65,7 97,4 81,5 65,8 97,4 81,4 65,10 145,1 129,5 113,2 129,2 113,15 97,3 113,3 97,13
81,1 97,7 81,3 97,7 81,4 97,6 81,4 65,2 97,6 81,4 65,3 97,5 81,5 65,4 97,5 81,4 65,6 97,5 81,4
65,7 97,5 81,4 65,8 161,1 129,6 113,1 129,2 113,16 97,2 113,4 97,4 113,1 97,1 113,1 97,5 81,1
97,8 81,2 97,7 81,4 97,7 81,4 65,1 97,6 81,4 65,3 97,6 81,4 65,4 97,5 81,5 65,5 97,5 81,5 65,6
97,5 81,4 65,8 161,1 145,2 129,7 113,2 129,1 113,13 97,2 113,5 97,3 113,4 97,5 113,1 97,1 113,1
97,5 81,2 97,7 81,4 97,7 81,4 65,1 97,7 81,4 65,2 97,6 81,5 65,3 97,6 81,4 65,5 97,6 81,4 65,6
97,6 81,4 65,7 161,1 145,2 129,2 145,1 129,5 113,1 129,1 113,14 97,1 113,5 97,3 113,4 97,5 113,3
97,5 81,2 113,1 97,1 113,1 97,5 81,3 113,1 97,6 81,5 97,7 81,4 65,2 97,7 81,4 65,3 97,6 81,5
65,4 97,6 81,4 65,6 177,1 145,2 129,2 145,1 129,8 113,20 97,2 113,5 97,4 113,4 97,5 81,1 113,3
97,5 81,3 113,1 97,1 113,1 97,5 81,4 113,1 97,6 81,5 65,1 97,7 81,4 65,3 97,7 81,4 65,4 97,7
81,4 65,5 177,1 145,2 129,2 145,1 129,10 113,1 129,1 113,16 97,2 113,5 97,4 113,5 97,4 81,1
113,4 97,5 81,2 113,3 97,5 81,4 113,3 97,5 81,4 65,1 113,1 97,7 81,4 65,2 113,1 97,6 81,4 65,4
113,1 97,6 81,4 65,5 481,1 225,1 257,1 161,2 177,1 145,8 129,12 113,2 129,4 113,4 129,3 113,5
97,1 113,7 97,3 113,7 97,4 113,6 97,4 81,2 113,5 97,5 81,3 113,5 97,5 81,3 65,1 113,5 97,4 81,4
65,2 113,4 97,5 81,4 65,3 1,400
"""


def prices_to_try():
    for item in PLAN.split():
        code, count = map(int, item.split(","))
        assert code and count > 0
        for _ in range(count):
            yield code


schedule = prices_to_try()
FLOORS = {
    58: [4998455543, 4956849662, 4944662775, 4932475888, 4914422920, 4903859207, 4892389195, 4880919184, 4869449172, 4857692410, 4846115851, 4834592142, 4823122130, 4811365369, 4799935286, 4795347281, 4790759277, 4786171272, 4781583268, 4776995263, 4771540136, 4765805130, 4760070124, 4754335118, 4748600113, 4742865107, 4737130101, 4731395095, 4724588799, 4717706792, 4710824785, 4703942778, 4697060771, 4690178764, 4683296757, 4676414750, 4669415809, 4661386801, 4653357793, 4645328785, 4637299777, 4629270769, 4621241761, 4613212753, 4605183745, 4596540305, 4587364295, 4578188286, 4569012277, 4559836268, 4550660259, 4541484250, 4532308240, 4522715172, 4512392161, 4502069151, 4491746141, 4481423130, 4471100120, 4460777110, 4450454099, 4440131089, 4429034902, 4417564890, 4406094879, 4394338117, 4381721104],
    59: [4998455543, 4975256520, 4952057496, 4928533667, 4904113643, 4885152135, 4874163124, 4862152090, 4849942078, 4836934427, 4823503413, 4809570247, 4795675715, 4781023700, 4766371685, 4751564222, 4735843483, 4719970467, 4703473725, 4686379708, 4669202494, 4650887476, 4632572458, 4613548754, 4594012735, 4574476715, 4553737098, 4532980078, 4511486379, 4489508357, 4467453134, 4444254110, 4421055087, 4397856064, 4374049155, 4349629131, 4325078593, 4299437568, 4273796542, 4247294351, 4220432324, 4193368830, 4165549492, 4137466464, 4109383436, 4080793731, 4051489702, 4022185672, 3991687562, 3961162531, 3930015549, 3898269517, 3866523486, 3834086743, 3801119710, 3768112821, 3733924787, 3699736753, 3664776812, 3629367777, 3593472336, 3556842300, 3520212263, 3483582226, 3446952190, 3410322153],
    60: [4995986277, 4969443922, 4953196766, 4935727908, 4917364543, 4900218670, 4884077954, 4868445149, 4852855580, 4835533837, 4817563082, 4798001815, 4778003074, 4756272160, 4734191277, 4710550517, 4686942499, 4664030557, 4639386440, 4614130302, 4587250459, 4559929345, 4578196641, 4550353907, 4521566350, 4522350642, 4494672759, 4466210094, 4437316737, 4407305864, 4376934288, 4408761646, 4380416975, 4352072304, 4322782810, 4293249419, 4263015103, 4231957120, 4200335493, 4168211532, 4135142749, 4102028281, 4068683439, 4034669833, 3999829244, 3964412799, 3928509549, 3891661477, 3854738596, 3816945701, 3779152806, 3741359911, 3703567016, 3665774122, 3627981227, 3590188332, 3552395437, 3514602542, 3476809647, 3439016752, 3401223857, 3363430962, 3325638067, 3287845172, 3250052277],
    61: [4986565688, 4965616926, 4945505727, 4914173519, 4891790140, 4871028693, 4852405398, 4835987178, 4818518588, 4800654156, 4782026530, 4762642908, 4742314464, 4721041212, 4699379883, 4676999403, 4653435604, 4629085114, 4603338704, 4576647472, 4549435440, 4522006065, 4510634144, 4482483506, 4453582767, 4423737206, 4392849618, 4361493325, 4328733575, 4295585345, 4330097731, 4299957681, 4269236191, 4262627356, 4232621080, 4202554076, 4171568663, 4140664979, 4145677323, 4114498185, 4082374224, 4050008803, 4016940020, 3983011693, 3948479791, 3913521363, 3877618113, 3841551898, 3804703825, 3767138716, 3729345821, 3691552927, 3653760032, 3885584329, 3853639276, 3821515316, 3788446533, 3755363736, 3721350130, 3687100224, 3652141796, 3616831331, 3580406460, 3543558387],
    62: [4761866668, 4749656655, 4737187758, 4724977745, 4714779519, 4704587506, 4695095552, 4685815539, 4676764174, 4667843522, 4658841424, 4649905655, 4641101780, 4631487769, 4621719759, 4611951749, 4602183740, 4591864432, 4580875421, 4569886410, 4558897399, 4547722250, 4535512238, 4523302226, 4511092214, 4498882202, 4485825218, 4472394204, 4458963191, 4445532177, 4432101164, 4418382886, 4403730872, 4389078857, 4374426842, 4359774828, 4344519560, 4329396365, 4313992611, 4298119595, 4282246580, 4266373564, 4250003855, 4233275617, 4216181600, 4199087583, 4181993565, 4164514344, 4146199326, 4127884307, 4109569289, 4091167343, 4071631323, 4052095303, 4032559284, 4012855617, 3992098596, 3971341575, 3950584555, 3929467112, 3907489090, 3884900568, 3861701545],
    63: [4599143535, 4589471062, 4579798590, 4570126117, 4559666051, 4550027817, 4539347445, 4528562210, 4517776975, 4506991741, 4496206506, 4485250928, 4474499932, 4463029100, 4451461183, 4439683257, 4427505276, 4415444644, 4403187139, 4390717632, 4378460127, 4365740800, 4353007838, 4339575224, 4326239196, 4312739749, 4299472199, 4285139066, 4271740305, 4257426880, 4244070000, 4229499368, 4215648826, 4200597623, 4186399041, 4170979508, 4156300150, 4141099135, 4126224930, 4110773954, 4096284324, 4080966306, 4066621222, 4051361539, 4036668057, 4021501650, 4006853841, 3991634033, 3977331303, 3962127782, 3947512445, 3932431448, 3918340748, 3903449623, 3889544294, 3875466518, 3860555503, 3845644488, 3830733473, 3815822458, 3799764442, 3783383832],
    64: [4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302624366, 4302543991, 4301725555, 4301055520, 4300788190, 4299743905, 4298699620, 4297655336, 4296611051, 4295566766, 4294522482, 4293478197, 4292433913, 4291389628, 4290345343, 4289301059, 4288256774, 4287212489, 4286168205, 4285123920, 4283870441, 4282826157, 4281781872, 4280737588, 4279171161, 4277084409, 4275517982, 4273640323, 4272073896, 4269985327, 4267334490, 4265245920, 4263372193, 4261283623, 4257548416, 4255459846, 4251926582, 4249838013, 4245007459, 4242918890, 4238863849, 4236775280, 4230844377, 4228755808, 4223022638, 4220934069, 4213894712, 4211806143, 4205543937, 4203455367, 4195302268, 4193213699, 4185253729, 4183165160, 4173886456, 4171797887, 4163304496, 4161215927, 4150802724, 4148714154, 4138502247, 4136413678, 4126914173, 4124825604, 4115074213, 4112985643, 4102725163, 4100636594, 4089867024, 4087778455, 4076499797, 4074411228, 4062623481, 4060534912, 4048238077, 4046149508, 4033343583, 4031255014, 4017940001, 4015851432, 4002027330, 3999938761, 3985605571, 3983517001, 3968674722, 3966586153, 3951234785, 3949146216, 3933481946, 3931197190, 3915532920, 3912739075, 3897074806, 3894280960],
}


def sharp(p, m, e, f, free, width, scores, floor):
    # Include the case of at most one positive direction.
    best = max(ordered(p, m, 0)[e], floor)
    s0, s1, s2 = map(max, scores)
    pair = e * weight(p, 2)
    # Base 100 digits from low to high: outgoing numerator,
    # incoming numerator, lower bound on forbidden endpoints.
    rate = 0
    if p == 59:
        rate = boost(e)
    if p == 60:
        rate = boost(f) * 100 + up(e) + 10000 * (f if boost(f) > 32 else 0)
    if p == 61:
        rate = up(f) * 100 + 10000 * (f if up(f) > 32 else 0)
    for b in reversed(range(max(0, 2 * e - m), e + 1)):
        a = 2 * (e - b)
        c = m - a - b
        # Ignore forbidden degrees to skip cases already covered.
        coarse = a * s1 + b * s2 + c * s0
        if pair + coarse <= best:
            continue
        val = coarse
        code = next(schedule)
        rough, i = code > 0, abs(code) - 1
        charge, iso, w = charge_at(
            p, m, e, width + 10 * (p == 60 and not rough and not (f <= 21 and e > 37)),
            a, i, rate % 10000 if rough else rate, rough)
        val = min(val, charge + c * max(iso, free) - 2 * f * w)
        best = max(best, pair + val)
    return best


@cache
def general(p, f=0):
    # Only a vertex incident to neither graph needs general recursion.
    # At each transfer the child retains just the current pair graph.
    m = N - p
    if m <= 2:
        return 0
    if f and not 58 <= p <= 64:
        return general(p)
    width = (5 if p == 64 else 3) if f else 1
    best = 0
    if p in FLOORS and f < len(FLOORS[p]):
        best = FLOORS[p][f] * comb(N, 62) * factorial(m) // 10**11
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e if p <= 62 else e + f)
        scores = [[adjmax(p, m, g, j) if g or j else free for j in range(width)] for g in range(3)]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 57 <= p <= 64 and e >= 3:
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
    assert tuple(TRANSFER) == tuple(range(57, 63))
    assert all(0 < x <= 32 for x in TRANSFER.values())
    assert all(32 <= boost(e) <= 64 and 25 <= up(e) <= 64 for e in range(N + 1))
    for p in TRANSFER:
        assert all(weight(p + 2, s) % 32 == 0 for s in range(2, N - p - 2))
    endpoints()
    # Compute each retained layer once. Release its auxiliary tables before
    # entering the next layer. No general child returns to a smaller depth.
    for p in reversed(range(58, 65)):
        top = N - p if p < 64 else 2 * (N - p)
        for f in range(top + 1):
            general(p, f)
            if p in (60, 61) and f in (8, 16, 24, 32, 40, 48, 56):
                ranked.cache_clear()
                charge_at.cache_clear()
        for fn in (by_degree, ranked, charge_at, limited, score_grid):
            fn.cache_clear()
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )


    assert next(schedule, None) is None
    assert total * 7296117192000 == 554626647709382234833381814907253754162845152397 * factorial(N)
    assert cases == (
        76016685740398430106984747416493218,
        29770131595994888312871596653131644,
        17047758262590436970349912574776695,
    )
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 54 * 10**20 <= lo == 5412862591772590080000 <= hi
    assert lo**24 > 15120**N
    sperner = comb(N, N // 2)
    assert sperner == 1520803477811874490019821888415218656
    assert 49984555433 * sperner < 10**12 * hi < 49984555434 * sperner
    assert 20 * hi < sperner
    print(json.dumps({"interval": [str(lo), str(hi)]}))
