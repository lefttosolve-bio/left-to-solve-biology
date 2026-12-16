"""Exact finite ESS bounds for 122 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd

comb = cache(comb)

N = 122
BITS = (1, 2, 4, 8, 16)
L = 10**15
R = 10**20
ROWS = range(5)
PAIRS = tuple(combinations(ROWS, 2))

GAME60 = (
    (3, 3, 3, 3, 4),
    (7, 11, 11, 13, 13, 19, 19, 21, 22, 22, 22, 25, 25, 26, 26, 26, 28, 28, 28, 53),
    (-101711, -27632, -22105, 43947, 107501),
    {
        7: ((9275167, 10000000, 9764629), (7826340, 6634354, 10000000)),
        11: ((8244498, 8607392, 8681471), (8996053, 8834737, 10000000)),
        13: ((8761866, 9113708, 9187787), (7875000, 8810526, 10000000)),
        19: ((7818971, 8181866, 8127919), (10000000, 9663684, 9815263)),
        21: ((8162708, 8597919, 8481340), (9663632, 10000000, 10000000)),
        22: ((8335156, 8464761, 8481340), (9511579, 10000000, 10000000)),
        25: ((7603445, 7823182, 7706603), (10000000, 10000000, 9456579)),
        26: ((7516208, 7645813, 7471077), (10000000, 10000000, 9749474)),
        28: ((7820419, 7966603, 7735287), (10000000, 10000000, 9485263)),
        53: ((7977129, 8345813, 8229234), (9849211, 10000000, 9747895)),
    },
)

GAME62 = (
    (3, 3, 3, 3, 4),
    (7, 11, 13, 14, 15, 19, 19, 19, 21, 21, 21, 22, 25, 26, 28, 47, 58, 58, 60, 92),
    (-44000, -41500, -41500, -50250, 177250),
    {
        7: ((3364637, 3134012, 3128387), (3140625, 10000000, 3088125)),
        11: ((3131512, 2887554, 2677554), (3725000, 10000000, 2821458)),
        13: ((3186512, 2949012, 2739012), (10000000, 10000000, 9125000)),
        14: ((3154637, 2927137, 2704012), (10000000, 3114375, 2274375)),
        15: ((4673804, 6009221, 4447762, 5568596, 3980887, 5335054), (5372292, 10000000, 10000000, 1553958)),
        19: ((1849012, 2066512, 2076512), (3202500, 10000000, 3620000)),
        21: ((1824012, 2041512, 2051512), (9557500, 10000000, 10000000)),
        22: ((1833387, 2043387, 2056512), (10000000, 3630625, 3635625)),
        25: ((1624325, 1859325, 2095262), (9490938, 10000000, 10000000)),
        26: ((1754637, 1982137, 2065262), (10000000, 3744375, 3714375)),
        28: ((1549012, 1776512, 2065262), (10000000, 9755000, 9725000)),
        47: ((7585550, 10000000, 7051731, 9268872, 6313103, 8727554), (1381512, 3097475, 10000000, -7716616)),
        58: ((1535887, 1763387, 2065262), (10000000, 3525625, 3495625)),
        60: ((1829012, 2056512, 2065262), (9965000, 10000000, 9970000)),
        92: ((1759012, 1986512, 2065262), (10000000, 9965000, 9935000)),
    },
)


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


def block(order, Q, COLUMNS, D, data):
    w = len(COLUMNS)
    COLS = range(w)
    M = 10 * w * L * R**2
    TARGET = tuple(q * L + 4 * (L // 5 - d) for q, d in zip(Q, D))
    DATA = {}
    for mask, (pairs, shifts) in data.items():
        rows = [i for i in ROWS if mask & BITS[i]]
        assert len(pairs) == comb(len(rows), 2) and len(shifts) == len(rows)
        h = dict(zip(combinations(rows, 2), pairs))
        u = dict(zip(rows, shifts))
        DATA[mask] = tuple(h.get(e, 0) for e in PAIRS), tuple(u.get(i, 0) for i in ROWS)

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
            return M // (w * L) * TARGET[i % 5] + DATA[COLUMNS[i // 5]][1][i % 5]

        def entry(i, j):
            v = -M + reward(i) + reward(j) - M * (i % 5 == j % 5)
            if i // 5 == j // 5:
                v -= M + w * penalty(COLUMNS[i // 5])[i % 5][j % 5]
            return v
        return tuple(tuple(entry(i, j) for j in cells) for i in cells)

    def layout(tree):
        # Orient the row tree away from zero. Work in units of 1/(w L).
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
                assert abs(gap) > 100 * L, gap
                if gap > 0:
                    bad |= 1 << (5 * t + k)
        return bad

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
        assert len(set(s)) == len(s) == w + 4
        return grouped(A, s, keep)

    def certify():
        reps = []
        assert w == 20 and all(0 < c and (c % 32).bit_count() in (3, 4) for c in COLUMNS)
        assert sum((c % 32).bit_count() == 4 for c in COLUMNS) == order - 60 <= 2
        assert len(Q) == 5 and sum(Q) == w - 4 and set(Q) <= {3, 4} and L % 5 == 0
        assert len(D) == 5 and sum(D) == 0 and sum(TARGET) == w * L
        for q, t in zip(Q, TARGET):
            assert abs(5 * t - (5 * q + 4) * L) * 20000 <= (5 * w) * L
            assert (q + 1) * 5 * (20000 - w) > (5 * q + 4) * 20000 + 10 * w
        assert 2 * 25 * (5 * w) < 20000 <= R
        assert M % (w * L) == 0 and M >= 41 * L * R**2
        assert M > 40 * L * 24 * 25 and 20 * 25 * w * L < R
        keep = [i for i in range(5 * w) if COLUMNS[i // 5] & BITS[i % 5]]
        A = matrix(keep)
        assert len(A) == order and A == tuple(zip(*A))
        assert all(type(x) is int for row in A for x in row)
        table = singleton_table()
        assert sum(copies for copies, _ in table.values()) == comb(w, 4)
        pairs = [u | v for u, v in combinations(BITS, 2)]
        eligible = {e: [m for m in sorted(DATA) if e & m == e] for e in pairs}
        counts = [0] * 7
        totals = [0] * 7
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
        assert trees == 125
        if order == 60:
            assert (len(table), classes) == (510, 8535)
            assert counts == [119259, 5405, 60, 0, 0, 0, 0]
            assert totals == [33637655484, 1484849420, 15541416, 0, 0, 0, 0]
            assert sum(totals) == 35138046320
        if order == 62:
            assert (len(table), classes) == (1669, 60701)
            assert counts == [170153, 11538, 287, 0, 0, 0, 0]
            assert totals == [70701670376, 4461845252, 106632212, 0, 0, 0, 0]
            assert sum(totals) == 75270147840
        return A, reps, totals[0]

    def singleton_table():
        # Coefficients for two groups of singleton columns at a time. In base five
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
                a = poly(tuple(left[:6]))
                b = poly(tuple(left[6:]))
                ways = sum(v * b.get(target - k, 0) for k, v in a.items())
                assert ways > 0
                table[key] = [0, ways]
            table[key][0] += 1
        poly.cache_clear()
        return table

    return certify()


def lower():
    left, xs, a = block(60, *GAME60)
    right, ys, b = block(62, *GAME62)
    A = (tuple(row + (0,) * 62 for row in left)
         + tuple((0,) * 60 + row for row in right))
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert max(map(max, left)) < 0 and max(map(max, right)) < 0
    assert len(xs) == len(ys) == 125
    # Check one pair of witnesses for each first-block row tree.
    for (x, u), (y, v) in zip(xs, ys):
        z = [v * w for w in x] + [u * w for w in y]
        support = [i for i, w in enumerate(z) if w]
        assert min(z) == 0 and len(support) == 48
        for i, row in enumerate(A):
            pay = sum(row[j] * z[j] for j in support)
            assert pay == -u * v if z[i] else pay < -u * v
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
    counts = range(min(m - int(b > 0), comb(m, 2)) + 1)
    pair = weight(p, 2)
    if 52 <= p <= 67:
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
TRANSFER = {56: 12, 57: 30, 58: 32, 59: 28, 60: 23, 61: 15}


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
    return sum(t * (comb(cap, r) + h * comb(cap - 1, r - 1))
               for r, t in prices(p + 1, cap)[0].items() if r >= 3)


def adjusted(p, g, j, k, x, units=6, c=68, rate=0, leaves=False):
    a = TRANSFER.get(p, 0) if g else 0
    # Unranked estimates may use the largest outgoing and smallest
    # incoming transfer. Ranked estimates use the actual edge count.
    if a and p == 58:
        a = rate % 100 or 60
    b = TRANSFER.get(p - 1, 0) if j else 0
    if p == 57 and g:
        a = rate or 30
    if p == 58 and j:
        b = rate // 100 or 21
    if p in (58, 59, 60, 61) and c < 20 and g and leaves <= 2:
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
    if p in (58, 59, 60, 61) and g == 2 and units == 1 and not leaves:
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
    path = g == 2 and units == 1 and not leaves
    units = min(c, units)
    bonus = 2 * min(3, units) * y
    if a and c < 68 and c and units < 6 and y:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if p in (59, 60) and a and c <= 14 and c >= 6 and units == 6 and y:
        for d, v in limited(p, c, c):
            bonus = min(bonus, d * y + v)
    if path and 0 < c <= 19 and p in (58, 59, 60, 61):
        # Only vertices outside the partner path can accompany an isolate.
        bonus = min(bonus, 6 * c * max(ordered(p + 2, N - p - 4 - j - k, 0)))
    if a and 1 <= c <= 12 and y:
        bonus = min(bonus, 6 * c * max(ordered(p + 2, N - p - 2 - g - j, 0)))
    if a and units == 1 and 0 < c < 68 and y:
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
    if p in (58, 59, 60) and a and 1 <= units <= 4 and c <= 12 and y:
        n = N - p - 1 - g - j
        h = max(0, k + g - 2)
        cap = n - h
        if cap >= 3:
            t3, t4, t5 = (weight(p + 1, s) for s in (3, 4, 5))
            S = 40 * t3 - 60 * t4
            price = 24 * units * t5
            assert S >= 120 * t4 and 30 * t4 >= price
            both = comb(units, 2) + (c - units) * (units - 1)
            pairs = comb(cap, 2) + h * (cap - 1)
            meet = min(c * (cap - 1) + units * h, pairs)
            cost = (2 * cap - 4) * S + 80 * both * t3
            cost += 2 * (pairs * price + meet * (30 * t4 - price))
            cost += 20 * units * higher(p, cap, h)
            bonus = min(bonus, (cost + 19) // 20)
    if p == 59 and j and rate > 32:
        b = rate
        # The contribution beyond pairs is bounded by using
        # 6*y >= 3*bonus_actual/u before substituting the bonus bound.
        u = min(3, units)
        if u == 0 or a * u <= 3 * (b - 32):
            extra = 0
        else:
            extra = ((a * u - 3 * (b - 32)) * bonus + u - 1) // u
        return ((32 - b) * 6 * (x - y) + extra + 191) // 192
    return x + (a * bonus - 6 * b * x + 191) // 192


@cache
def adjmax(p, m, g, j):
    row = ordered(p + 1, m - 1 - g - j, g)
    return max(adjusted(p, g, j, k, x) for k, x in enumerate(row))


@cache
def by_degree(p, g, j, limit, rate, leaves):
    # The forbidden-degree price is constant in this entire maximization.
    row = ordered(p + 1, N - p - 1 - g - j, g)
    # At these depths a zero leaf flag means only degree two is used.
    if g == 1 and p in (58, 59, 60, 61) and not leaves:
        return [0] * (N - p + 3)
    if p == 59 and j == 0 and rate != 32:
        return by_degree(p, g, j, limit, 32, leaves)

    def entry(k, units):
        return adjusted(p, g, j, k, row[k], units, limit, rate, leaves)

    # A nonpositive coefficient even after full compensation.
    if p == 59 and j and (rate - 32 >= TRANSFER[p] or (not limit and rate >= 32)):
        return [0] * (N - p + 3)
    prefix = []
    value = 0
    loose = [entry(k, 6) for k in range(len(row))]
    for v in loose:
        value = max(value, v)
        prefix.append(value)
    prefix.extend([value] * (N - p + 3 - len(prefix)))
    if p in TRANSFER:
        ceiling = 6 if (p in (58, 59, 60, 61) and leaves == 0) else max(3, min(limit, 6))
        for r in reversed(range(len(prefix))):
            end = max(0, r + 4 - g - ceiling)
            value = prefix[end - 1] if end else 0
            for k in range(min(r + 1, len(row)) - 1, end - 1, -1):
                if loose[k] > value:
                    value = max(value, min(loose[k], entry(k, r + 3 - g - k)))
            prefix[r] = value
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
        assert all(x <= y for x, y in zip(prefix, prefix[1:]))
        scores.append(prefix)
    return scores


@cache
def charge_at(p, m, e, width, a, i, rate):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = 3 * z // 2 if a == 0 and p == 58 else z if a == 0 else 4 * z // 5
    limit = m - e - a // 2 if p in TRANSFER else 68
    flag = min(4, a) if p in (58, 59, 60, 61) else 0
    if p in (58, 61) and a:
        flag = 4
    # Share one upper estimate for all c >= 20 at transfer depths.
    if p in (56, 57):
        limit = 68
    if 20 <= limit < 68:
        limit = m - 2
        flag = 0 if not flag else 4
    one, two = ranked(p, m, width, i, t, limit, rate, flag)

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted((one[r] - two[r] for r in caps), reverse=True)
        return sum(two[r] for r in caps) + sum(gains[:leaves])

    # Saturations in the negative prefixes cannot be consecutive.
    if p in (58, 59, 60, 61) and 2 <= a <= e // 2:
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
    return charge + 3 * a * t, iso, w


def early(e):
    return 30 if e <= 26 else 21


def boost(e):
    return 52 if 3 <= e <= 9 else 46 if 10 <= e <= 15 else 32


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
        if p == 59 and 3 <= f <= 15:
            indices = (128, 144, 160, 176, 192, 208, 224, 240, 256, 288, 320, 352, 384)
        if p in (57, 58, 60) or (p == 59 and f > 15):
            indices = (5*v, 6*v, 7*v, 8*v, 9*v, 10*v, 12*v, 13*v, 15*v)
        rate = 0
        if p == 57:
            rate = early(e)
        if p == 58:
            # Pack the incoming and outgoing numerators in base 100.
            rate = 100 * early(f) + boost(e)
        if p == 59:
            rate = boost(f)
        for i in indices if width > 1 else (0,):
            charge, iso, w = charge_at(
                p, m, e, width, a, i, rate
            )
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
    if f and not 57 <= p <= 63:
        return general(p)
    width = (5 if p == 63 else 3) if f else 1
    best = 0
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e if p <= 61 else e + f)
        scores = [[adjmax(p, m, g, j) if g or j else free for j in range(width)] for g in range(3)]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 56 <= p <= 63 and e >= 3:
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
    assert tuple(TRANSFER) == tuple(range(56, 62))
    assert all(0 < x <= 32 for x in TRANSFER.values())
    assert all(21 <= early(e) <= 30 for e in range(N + 1))
    assert all(32 <= boost(e) <= 60 for e in range(N + 1))
    for p in TRANSFER:
        assert all(weight(p + 2, s) % 32 == 0 for s in range(2, N - p - 2))
    # Compute each retained layer once. Release its auxiliary tables before
    # entering the next layer. No general child returns to a smaller depth.
    for p in reversed(range(57, 64)):
        top = N - p if p < 63 else 2 * (N - p)
        for f in range(top + 1):
            general(p, f)
        for fn in (by_degree, ranked, charge_at, limited):
            fn.cache_clear()
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )

    assert 278759783001600 * total == 5483872351109922128103375917686856721237971205317 * factorial(N)
    assert cases == (
        19672394245903277580431789450625902,
        7458389748993208770303423211968414,
        4279402047856945348028601358576664,
    )
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo == 2378238430251216741984 <= hi
    assert lo**24 > 15120**N
    sperner = comb(N, N // 2)
    assert sperner == 383291933432261050330199012527412832
    assert 51324832405 * sperner < 10**12 * hi < 51324832406 * sperner
    assert 2000 * hi <= 103 * sperner
    print(json.dumps({"interval": [str(lo), str(hi)]}))
