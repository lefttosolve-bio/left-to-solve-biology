"""Exact finite ESS bounds for 116 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd

comb = cache(comb)

N = 116
BITS = (1, 2, 4, 8, 16)
L = 10**15
R = 10**21
ROWS = range(5)
PAIRS = tuple(combinations(ROWS, 2))

GAME = (
    (3, 3, 3, 3, 3),
    (7, 7, 13, 13, 13, 14, 14, 21, 21, 22, 22, 22, 25, 25, 25, 26, 26, 26, 27),
    (252434, 252434, -460066, 35283, -80085),
    {
        7: ((17310349, 15172849, 16095717), (19000000, 19000000, 15580000)),
        13: ((15770000, 16550349, 16692849), (19000000, 19000000, 19000000)),
        14: ((14250000, 15030349, 15552849), (19000000, 17425717, 18565717)),
        21: ((14898033, 15447684, 18321434), (19000000, 15854816, 15936250)),
        22: ((18077151, 18294283, 19000000), (16747151, 19000000, 18402849)),
        25: ((17256066, 17371434, 17154283), (18294283, 19000000, 19000000)),
        26: ((17717500, 17371434, 17154283), (18267151, 19000000, 19000000)),
        27: (
            (17283217, 17256066, 17371434, 17717500, 17371434, 17154283),
            (18294283, 18267151, 19000000, 19000000),
        ),
    },
)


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
                gap = v[k] - v[i] + L * (u[k] - u[i]) + p[i][j] * b - p[k][i] * a - p[k][j] * b
                assert abs(gap) > 400 * L, gap
                if gap > 0:
                    bad |= 1 << (5 * t + k)
        return bad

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
        s = [
            keep.index(5 * c + i) for c, mask in zip(labels, masks) for i in ROWS if mask & BITS[i]
        ]
        assert len(set(s)) == len(s) == w + 4
        return grouped(A, s, keep)

    def certify():
        reps = []
        assert w == 19 and all(0 < c < 32 and c.bit_count() in (3, 4) for c in COLUMNS)
        assert len(Q) == 5 and sum(Q) == w - 4 and set(Q) == {3} and L % 5 == 0
        assert len(D) == 5 and sum(D) == 0 and sum(TARGET) == w * L
        for q, t in zip(Q, TARGET):
            assert abs(5 * t - (5 * q + 4) * L) * 20000 <= (5 * w) * L
            assert (q + 1) * 5 * (20000 - w) > (5 * q + 4) * 20000 + 10 * w
        assert 2 * 24 * (5 * w) < 20000 <= R
        assert M % (w * L) == 0 and M >= 39 * L * R**2
        assert M > 38 * L * 23 * 24 and 20 * 24 * w * L < R
        keep = [i for i in range(5 * w) if COLUMNS[i // 5] & BITS[i % 5]]
        A = matrix(keep)
        assert len(A) == order and A == tuple(zip(*A))
        assert all(type(x) is int for row in A for x in row)
        table = singleton_table()
        assert sum(copies for copies, _ in table.values()) == comb(w, 4)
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
                    cols = tuple(
                        [c for c in COLS if COLUMNS[c] == m][types[:i].count(m)]
                        for i, m in enumerate(types)
                    )
                    reps.append(witness(A, keep, tree, cols))
                    checked = True
            assert checked
        assert trees == 125
        assert (len(table), classes) == (266, 5216)
        assert counts == [116180, 7022, 0, 0, 0, 0]
        assert totals == [14595339056, 846444144, 0, 0, 0, 0]
        return A, reps, totals[0]

    def singleton_table():
        # Coefficients for two groups of singleton columns at a time. In base four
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

    return certify()


def lower():
    left, xs, a = block(58, *GAME)
    right, ys = left, xs[1:] + xs[:1]
    A = tuple(row + (0,) * 58 for row in left) + tuple((0,) * 58 + row for row in right)
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert max(map(max, left)) < 0 and max(map(max, right)) < 0
    assert len(xs) == len(ys) == 125
    # Pair representatives with a cyclic offset, using each one once.
    for (x, u), (y, v) in zip(xs, ys):
        z = [v * w for w in x] + [u * w for w in y]
        support = [i for i, w in enumerate(z) if w]
        assert min(z) == 0 and len(support) == 46
        for i, row in enumerate(A):
            pay = sum(row[j] * z[j] for j in support)
            assert pay == -u * v if z[i] else pay < -u * v
    return a * a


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
    if 49 <= p <= 64:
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
TRANSFER = {53: 8, 54: 26, 55: 32, 56: 32, 57: 23, 58: 15}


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


def adjusted(p, g, j, k, x, units=6, c=64, rate=0, leaves=False, skip=False):
    a = TRANSFER.get(p, 0) if g else 0
    # Unranked estimates may use the largest outgoing and smallest
    # incoming transfer. Ranked estimates use the actual edge count.
    if a and p in (55, 56):
        a = (rate % 100) or 76
    b = TRANSFER.get(p - 1, 0) if j else 0
    if (
        p in (55, 56, 57, 58)
        and c < 39
        and g
        and leaves <= 2
        and N - p - 1 - g - j - max(0, k + g - 2) >= 7
    ):
        h = max(0, k + g - 2)
        n = N - p - 1 - g - j
        cap = n - h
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
    if p in (55, 56, 57, 58) and g == 2 and units == 1 and leaves <= 4:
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
    path = g == 2 and units == 1 and leaves <= 4
    raw = units
    units = min(c, units)
    bonus = 2 * min(3, units) * y
    if a and c < 64 and c and units < 6 and y:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if p in (55, 56, 57) and a and c < 64 and 6 <= units <= 8 and y:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if path and 0 < c <= 19 and p in (55, 56, 57, 58):
        # Only vertices outside the partner path can accompany an isolate.
        bonus = min(bonus, 6 * c * max(ordered(p + 2, N - p - 4 - j - k, 0)))
    if a and 1 <= c <= 12 and y:
        bonus = min(bonus, 6 * c * max(ordered(p + 2, N - p - 2 - g - j, 0)))
    if a and units == 1 and 0 < c < 64 and y:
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
    if p in (55, 56, 57, 58) and a and 1 <= units <= 8 and c < 64 and y:
        n = N - p - 1 - g - j
        h = max(0, k + g - 2)
        cap = n - h
        if cap >= 3:
            t3, t4, t5 = (weight(p + 1, s) for s in (3, 4, 5))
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
    if p == 56 and 1 <= c <= 7 and y and g and j == 0:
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
    if p == 56 and not j and c <= 14 and not skip:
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
    if a > 64:
        K = N - p - 1 - g - j - max(0, k + g - 2)
        excess = (a - 64) * min(bonus, max(1, 2 * K - 4) * min(units, 3) * 2 * weight(p + 1, 3))
        a = 64
    else:
        excess = 0
    if p == 57 and j:
        b = rate // 100 or 27
    if p in (56, 57) and j and rate // 100 > 32:
        b = min(64, rate // 100)
        # The contribution beyond pairs is bounded by using
        # 6*y >= 3*bonus_actual/u before substituting the bonus bound.
        u = min(3, units)
        if u == 0 or a * u <= 3 * (b - 32):
            extra = 0
        else:
            extra = ((a * u - 3 * (b - 32)) * bonus + u - 1) // u
        return (extra + excess + 191) // 192
    return x + (a * bonus + excess - 6 * b * x + 191) // 192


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
    if g == 1 and p in (55, 56, 57, 58) and not leaves:
        return [0] * (N - p + 3)
    if j and p == 56 and limit <= 14 and rate % 10000 // 100 == 64:
        assert rate % 100 <= 32
        return [0] * (N - p + 3)
    if not j and p in (56, 57) and rate // 10000 == 0 and rate >= 100:
        return by_degree(p, g, j, limit, rate % 100, leaves)
    if j and rate >= 10000:
        return by_degree(p, g, j, limit, rate % 10000, leaves)

    skip = limit >= 100
    if skip:
        limit -= 100
    f, rate = divmod(rate, 10000)
    grid = score_grid(p, g, limit, rate % 100, leaves, skip) if not j and p in (56, 57) else None

    def entry(k, units):
        loss = 0
        if not j and f:
            loss = max(0, k - (N - p - 2 - f)) * weight(p + 1, 2) * (rate // 100 - 32) // 64
        if grid is None:
            return adjusted(p, g, j, k, row[k], units, limit, rate, leaves, skip) - loss
        if grid[units][k] is None:
            grid[units][k] = adjusted(p, g, j, k, row[k], units, limit, rate % 100, leaves, skip)
        return grid[units][k] - loss

    # A nonpositive coefficient even after full compensation.
    if p == 57 and j and not limit and rate // 100 >= 32:
        return [0] * (N - p + 3)
    prefix = []
    value = 0
    loose = [entry(k, 9) for k in range(len(row))]
    for v in loose:
        value = max(value, v)
        prefix.append(value)
    prefix.extend([value] * (N - p + 3 - len(prefix)))
    if p in TRANSFER:
        ceiling = 9 if 6 <= limit < 64 else 6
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
def charge_at(p, m, e, width, a, i, rate, rough):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = 3 * z // 2 if a == 0 and p == 55 else z if a == 0 else (42 if p == 56 else 39) * z // 50
    limit = m - e - a // 2 if p in TRANSFER else 64
    flag = min(6, a) if p in (55, 56, 57, 58) else 0
    if p in (58,) and a:
        flag = 6
    # Share one upper estimate for all c >= 55 at transfer depths.
    if p in (53, 54):
        limit = 64
    if 55 <= limit < 64:
        limit = m - 2
        flag = 0 if not flag else 6
    if p == 56 and width >= 10 and limit <= 14:
        limit += 100
    if rough:
        rate %= 10000
        limit = 64
        flag = 6 if a else 0
    width = width % 10
    one, two = ranked(p, m, width, i, t, limit, rate, flag)

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted((one[r] - two[r] for r in caps), reverse=True)
        return sum(two[r] for r in caps) + sum(gains[:leaves])

    # Saturations in the negative prefixes cannot be consecutive.
    if p in (55, 56, 57, 58) and 2 <= a <= e // 2:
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
    return charge + (5 if flag in (2, 4) else 3) * a * t, iso, w


def boost(e):
    return 64 if 1 <= e <= 18 else 54 if 19 <= e <= 25 else 32


def up(e):
    return 48 if 3 <= e <= 32 else 32 if e <= 52 else 27


def prices_to_try():
    # Each code chooses a valid estimate. No score is read from this table.
    for pair in PLAN.split():
        code, count = map(int, pair.split(","))
        assert code and count > 0
        for _ in range(count):
            yield code


PLAN = """
1,289 12,26752 1,356 76,230 106,1 76,12 151,1 76,12 151,1 76,11 151,1 76,10 151,1 76,9 151,1 76,9
106,1 76,8 106,1 76,257 106,1 76,14 106,1 76,13 151,1 76,13 151,1 76,12 151,1 76,11 151,1 76,11
151,1 76,10 151,1 76,9 151,1 76,9 151,1 76,8 106,1 76,7 106,1 76,231 106,1 76,15 106,1 76,14 151,1
76,14 151,1 76,13 151,1 76,12 151,1 76,12 151,1 76,11 151,1 76,10 151,1 76,10 151,1 76,9 151,1 76,8
151,1 76,8 106,1 76,7 106,1 76,210 106,1 76,16 106,1 76,16 151,1 76,15 151,1 76,14 151,1 76,13 151,1
106,1 76,12 151,1 106,1 76,11 151,1 106,1 76,10 151,1 106,1 76,10 151,1 106,1 76,9 151,1 76,9 151,1
76,9 151,1 76,8 151,1 76,7 106,1 76,7 106,1 76,184 106,1 76,17 106,1 76,17 151,1 76,16 151,1 106,1
76,14 151,1 106,1 76,14 151,1 106,1 76,13 151,1 106,1 76,12 151,1 106,1 76,12 151,1 106,1 76,11
151,1 106,1 76,10 151,1 106,1 76,10 151,1 106,1 76,9 151,1 106,1 76,8 151,1 76,8 151,1 76,8 151,1
76,7 106,1 76,6 106,1 76,146 106,1 76,15 106,1 76,16 106,1 76,17 151,1 106,1 76,16 151,1 106,1 76,15
151,1 106,1 76,15 151,1 106,1 76,14 151,1 106,1 76,13 151,1 106,1 76,13 151,1 106,1 76,12 151,1
106,1 76,11 151,1 106,1 76,11 151,1 106,1 76,10 151,1 106,1 76,9 151,1 106,1 76,9 151,1 106,1 76,8
151,1 106,1 76,7 151,1 76,8 151,1 76,7 106,1 76,6 106,1 76,137 106,1 76,15 106,1 76,16 151,1 106,1
76,16 151,1 106,1 76,17 151,1 106,1 76,16 151,1 106,1 76,15 151,1 106,1 76,14 151,2 106,1 76,13
151,2 106,1 76,12 151,2 106,1 76,11 151,2 106,1 76,11 151,2 106,1 76,10 151,2 76,10 151,1 106,1
76,10 151,1 106,1 76,9 151,1 106,1 76,8 151,1 106,1 76,8 151,1 106,1 76,7 151,1 76,7 106,1 76,7
106,1 76,6 106,1 76,116 106,1 76,14 106,1 76,15 106,2 76,15 151,1 106,1 76,16 151,1 106,1 76,17
151,1 106,2 76,15 151,2 106,1 76,15 151,2 106,1 76,14 151,2 106,1 76,13 151,2 106,1 76,13 151,2
106,1 76,12 151,2 106,1 76,11 151,2 106,1 76,10 151,2 106,1 76,10 151,2 106,1 76,9 151,2 106,1 76,8
151,1 106,1 76,9 151,1 106,1 76,8 151,1 106,1 76,7 151,1 106,1 76,7 151,1 76,7 106,1 76,6 106,1
76,97 106,1 76,13 106,1 76,14 106,2 76,14 151,1 106,1 76,15 151,1 106,1 76,16 151,1 106,2 76,16
151,2 106,1 76,16 151,2 106,1 76,15 151,2 106,1 76,14 151,2 106,1 76,14 151,2 106,1 76,13 151,2
106,1 76,12 151,2 106,1 76,12 151,2 106,1 76,11 151,2 106,1 76,10 151,2 106,1 76,10 151,2 106,1 76,9
151,2 106,1 76,8 151,1 106,1 76,9 151,1 106,1 76,8 151,1 106,1 76,7 151,1 106,1 76,6 151,1 76,7
106,1 76,84 106,1 76,12 106,1 76,13 106,2 76,13 151,1 106,1 76,14 151,1 106,2 76,14 151,1 106,2
76,15 151,2 106,1 76,16 151,2 106,1 76,16 151,2 106,1 76,15 151,2 106,1 76,15 151,2 106,1 76,14
151,2 106,1 76,13 151,2 106,1 76,13 151,2 106,1 76,12 151,2 106,1 76,11 151,2 106,1 76,11 151,2
106,1 76,10 151,2 106,1 76,9 151,2 106,1 76,9 151,2 106,1 76,8 151,1 106,2 76,7 151,1 106,1 76,8
151,1 106,1 76,7 151,1 106,1 76,84 106,1 76,12 106,2 76,12 106,2 76,13 151,1 106,2 76,13 151,1 106,2
76,14 151,2 106,1 76,15 151,2 106,1 76,16 151,2 106,1 76,17 151,2 106,1 76,16 151,2 106,1 76,15
151,2 106,1 76,15 196,1 151,1 106,1 76,14 151,3 76,13 151,2 106,1 76,12 151,2 106,1 76,12 151,2
106,1 76,11 151,2 106,1 76,10 151,2 106,1 76,10 151,2 106,1 76,9 151,2 106,1 76,8 151,2 106,1 76,8
151,1 106,2 76,7 151,1 106,1 76,7 151,1 106,1 76,73 106,1 76,11 106,2 76,11 106,2 76,12 151,1 106,2
76,12 151,1 106,2 76,13 151,1 106,2 76,14 151,2 106,1 76,15 151,2 106,1 76,16 151,2 106,1 76,17
151,2 106,1 76,16 151,3 106,1 76,15 151,3 106,1 76,14 196,1 151,2 106,1 76,13 151,3 106,1 76,13
151,3 106,1 76,12 151,3 106,1 76,11 151,3 106,1 76,11 151,2 106,1 76,11 151,2 106,1 76,10 151,2
106,1 76,9 151,2 106,1 76,9 151,2 106,1 76,8 151,2 106,1 76,7 151,1 106,2 76,62 106,1 76,10 106,2
76,10 106,2 76,11 151,1 106,2 76,11 151,1 106,2 76,12 151,1 106,2 76,13 151,2 106,1 76,14 151,2
106,1 76,15 151,2 106,2 76,15 151,3 106,1 76,16 151,3 106,1 76,16 196,1 151,2 106,1 76,15 196,1
151,2 106,1 76,14 196,1 151,2 106,1 76,14 196,1 151,2 106,1 76,13 196,1 151,2 106,1 76,12 151,3
106,1 76,12 151,3 106,1 76,11 151,3 106,1 76,10 151,3 106,1 76,10 151,2 106,2 76,9 151,2 106,1 76,9
151,2 106,1 76,9 151,2 106,1 76,8 151,1 106,2 76,62 106,2 76,9 106,2 76,10 106,3 76,10 151,1 106,2
76,11 151,1 106,2 76,12 151,2 106,1 76,13 151,2 106,1 76,14 151,2 106,2 76,14 151,3 106,1 76,15
151,3 106,1 76,16 196,1 151,2 106,1 76,16 196,1 151,2 106,1 76,16 196,1 151,2 106,1 76,15 196,1
151,2 106,1 76,14 196,1 151,2 106,1 76,13 196,1 151,2 106,1 76,13 151,3 106,1 76,12 151,3 106,1
76,11 151,3 106,1 76,11 151,3 106,1 76,10 151,3 106,1 76,9 151,2 106,2 76,9 151,2 106,1 76,9 151,2
106,1 76,53 106,1 76,9 106,2 76,9 106,3 76,9 151,1 106,2 76,10 151,1 106,2 76,11 151,2 106,1 76,12
151,2 106,2 76,12 151,2 106,2 76,13 151,3 106,1 76,14 151,3 106,1 76,15 196,1 151,2 106,1 76,16
196,1 151,2 106,1 76,17 196,1 151,2 106,1 76,16 196,1 151,2 106,1 76,15 196,1 151,2 106,1 76,15
196,1 151,2 106,1 76,14 196,1 151,2 106,1 76,13 196,1 151,2 106,1 76,13 151,3 106,1 76,12 151,3
106,1 76,11 151,3 106,1 76,11 151,3 106,1 76,10 151,3 106,1 76,9 151,2 106,2 76,8 151,2 106,2 76,44
106,1 76,8 106,2 76,8 106,3 76,8 106,3 76,9 151,1 106,2 76,10 151,1 106,2 76,11 151,2 106,2 76,11
151,2 106,2 76,12 151,3 106,1 76,13 151,3 106,1 76,14 196,1 151,2 106,1 76,15 196,1 151,2 106,1
76,16 196,1 151,2 106,1 76,17 196,1 151,2 106,2 76,16 196,1 151,2 106,2 76,15 196,1 151,2 106,2
76,14 196,1 151,2 106,2 76,13 196,1 151,2 106,2 76,13 196,1 151,2 106,2 76,12 196,1 151,2 106,2
76,11 151,3 106,1 76,12 151,3 106,1 76,11 151,3 106,1 76,10 151,3 106,1 76,10 151,3 106,1 76,9 151,2
106,2 76,44 106,2 76,7 106,3 76,7 106,3 76,8 151,1 106,2 76,9 151,1 106,2 76,10 151,2 106,2 76,10
151,2 106,2 76,11 151,3 106,1 76,12 151,3 106,1 76,13 196,1 151,2 106,1 76,14 196,1 151,2 106,2
76,14 196,1 151,2 106,2 76,15 196,1 151,2 106,2 76,16 196,1 151,2 106,2 76,16 196,1 151,2 106,2
76,15 196,1 151,2 106,2 76,15 196,1 151,2 106,2 76,14 196,1 151,2 106,2 76,13 196,1 151,2 106,2
76,13 196,1 151,2 106,2 76,12 196,1 151,2 106,2 76,11 151,3 106,2 76,10 151,3 106,1 76,11 151,3
106,1 76,10 151,3 106,1 76,37 106,2 76,6 106,3 76,6 106,3 76,7 151,1 106,2 76,8 151,1 106,2 76,9
151,2 106,2 76,9 151,2 106,2 76,10 151,3 106,1 76,11 151,3 106,1 76,12 151,3 106,2 76,12 196,1 151,2
106,2 76,13 196,1 151,2 106,2 76,14 196,1 151,2 106,2 76,15 196,1 151,3 106,1 76,16 196,1 151,3
106,1 76,17 196,1 151,3 106,1 76,16 196,1 151,3 106,1 76,15 196,1 151,3 106,1 76,14 196,1 151,3
106,1 76,14 196,1 151,3 106,1 76,13 196,1 151,3 106,1 76,12 196,1 151,3 106,1 76,12 196,1 151,2
106,2 76,11 151,3 106,2 76,10 151,3 106,2 76,10 151,3 106,1 76,31 106,1 76,6 106,2 76,6 106,3 76,6
151,1 106,2 76,7 151,1 106,2 76,8 151,2 106,2 76,8 151,2 106,2 76,9 151,3 106,1 76,10 151,3 106,1
76,11 196,1 151,2 106,2 76,11 196,1 151,2 106,2 76,12 196,1 151,2 106,2 76,13 196,1 151,3 106,1
76,14 196,1 151,3 106,1 76,15 196,1 151,3 106,1 76,16 196,1 151,3 106,1 76,17 196,1 151,3 106,1
76,16 196,1 151,3 106,1 76,16 196,1 151,3 106,1 76,15 196,1 151,3 106,1 76,14 196,1 151,3 106,1
76,14 196,1 151,3 106,1 76,13 196,1 151,3 106,1 76,12 196,1 151,3 106,1 76,11 151,3 106,2 76,11
151,3 106,2 76,10 151,3 106,2 76,24 106,1 76,5 106,2 76,5 106,3 76,5 106,3 76,6 151,1 106,2 76,7
151,2 106,2 76,7 151,2 106,2 76,8 151,3 106,1 76,9 151,3 106,2 76,9 151,3 106,2 76,10 196,1 151,2
106,2 76,11 196,1 151,2 106,2 76,12 196,1 151,3 106,1 76,13 196,1 151,3 106,1 76,14 196,1 151,3
106,1 76,15 196,1 151,3 106,2 76,15 196,1 151,3 106,2 76,16 196,1 151,3 106,2 76,16 196,1 151,3
106,2 76,15 196,1 151,3 106,2 76,14 196,1 151,3 106,2 76,14 196,1 151,3 106,2 76,13 196,1 151,3
106,2 76,12 196,1 151,3 106,2 76,12 196,1 151,3 106,1 76,12 196,1 151,3 106,1 76,11 196,1 151,3
106,1 76,26 106,2 76,4 106,3 76,4 106,3 76,5 151,1 106,2 76,6 151,2 106,2 76,6 151,2 106,2 76,7
151,3 106,1 76,8 151,3 106,2 76,8 151,3 106,2 76,9 196,1 151,2 106,2 76,10 196,1 151,3 106,1 76,11
196,1 151,3 106,1 76,12 196,1 151,3 106,2 76,12 196,1 151,3 106,2 76,13 196,1 151,3 106,2 76,14
196,1 151,3 106,2 76,15 196,1 151,3 106,2 76,16 196,1 151,3 106,2 76,16 196,1 151,3 106,2 76,16
196,1 151,3 106,2 76,15 196,1 151,3 106,2 76,14 196,1 151,3 106,2 76,14 196,1 151,3 106,2 76,13
196,1 151,3 106,2 76,12 196,1 151,3 106,2 76,12 196,1 151,3 106,2 76,11 196,1 151,3 106,1 76,21
106,2 76,3 106,3 76,3 106,3 76,4 151,1 106,2 76,5 151,1 106,3 76,5 151,2 106,2 76,6 151,3 106,1 76,7
151,3 106,2 76,7 151,3 106,2 76,8 196,1 151,2 106,2 76,9 196,1 151,3 106,1 76,10 196,1 151,3 106,2
76,10 196,1 151,3 106,2 76,11 196,1 151,3 106,2 76,12 196,1 151,3 106,2 76,13 196,1 151,3 106,2
76,14 196,1 151,3 106,2 76,15 196,1 151,3 106,2 76,16 196,1 151,4 106,1 76,17 196,1 151,4 106,1
76,16 196,1 151,4 106,1 76,16 196,1 151,4 106,1 76,15 196,1 151,4 106,1 76,14 196,1 151,3 106,2
76,13 196,1 151,3 106,2 76,13 196,1 151,3 106,2 76,12 196,1 151,3 106,2 76,11 196,1 151,3 106,2
76,17 106,2 76,2 106,3 76,2 106,3 76,3 151,1 106,2 76,4 151,1 106,3 76,4 151,2 106,2 76,5 151,3
106,1 76,6 151,3 106,2 76,6 151,3 106,2 76,7 196,1 151,2 106,2 76,8 196,1 151,3 106,1 76,9 196,1
151,3 106,2 76,9 196,1 151,3 106,2 76,10 196,1 151,3 106,2 76,11 196,1 151,3 106,2 76,12 196,1 151,3
106,2 76,13 196,1 151,4 106,1 76,14 196,2 151,3 106,1 76,15 196,2 151,3 106,1 76,16 196,2 151,3
106,2 76,16 196,2 151,3 106,2 76,16 196,2 151,3 106,2 76,15 196,2 151,3 106,2 76,14 196,2 151,3
106,2 76,14 196,1 151,4 106,1 76,14 196,1 151,4 106,1 76,13 196,1 151,4 106,1 76,13 196,1 151,3
106,2 76,15 106,1 76,2 106,3 76,1 106,3 76,2 151,1 106,2 76,3 151,1 106,3 76,3 151,2 106,2 76,4
151,3 106,1 76,5 151,3 106,2 76,5 151,3 106,2 76,6 196,1 151,2 106,2 76,7 196,1 151,3 106,2 76,7
196,1 151,3 106,2 76,8 196,1 151,3 106,2 76,9 196,1 151,3 106,2 76,10 196,1 151,3 106,2 76,11 196,1
151,4 106,1 76,12 196,2 151,3 106,2 76,12 196,2 151,3 106,2 76,13 196,2 151,3 106,2 76,14 196,2
151,3 106,2 76,15 196,2 151,3 106,2 76,16 196,2 151,3 106,2 76,16 196,2 151,3 106,2 76,16 196,2
151,3 106,2 76,15 196,2 151,3 106,2 76,14 196,2 151,3 106,2 76,14 196,1 151,4 106,2 76,13 196,1
151,4 106,2 76,12 196,1 151,4 106,1 76,14 106,1 76,1 106,6 76,1 106,3 76,2 151,1 106,3 76,2 151,2
106,2 76,3 151,3 106,1 76,4 151,3 106,2 76,4 151,3 106,2 76,5 196,1 151,2 106,2 76,6 196,1 151,3
106,2 76,6 196,1 151,3 106,2 76,7 196,1 151,3 106,2 76,8 196,1 151,3 106,2 76,9 196,1 151,3 106,2
76,10 196,2 151,3 106,2 76,10 196,2 151,3 106,2 76,11 196,2 151,3 106,2 76,12 196,2 151,3 106,2
76,13 196,2 151,3 106,2 76,14 196,2 151,3 106,2 76,15 196,2 151,3 106,2 76,16 196,2 151,3 106,2
76,17 196,2 151,3 106,2 76,16 196,2 151,3 106,2 76,16 196,2 151,3 106,2 76,15 196,2 151,3 106,2
76,14 196,2 151,3 106,2 76,13 196,2 151,3 106,2 76,13 196,1 151,4 106,2 76,13 106,8 76,1 151,1 106,3
76,1 151,2 106,2 76,2 151,2 106,2 76,3 151,3 106,2 76,3 151,3 106,2 76,4 196,1 151,2 106,2 76,5
196,1 151,3 106,2 76,5 196,1 151,3 106,2 76,6 196,1 151,3 106,2 76,7 196,1 151,3 106,2 76,8 196,1
151,4 106,2 76,8 196,2 151,3 106,2 76,9 196,2 151,3 106,2 76,10 196,2 151,3 106,2 76,11 196,2 151,3
106,2 76,12 196,2 151,3 106,2 76,13 196,2 151,3 106,2 76,14 196,2 151,3 106,2 76,15 196,2 151,3
106,2 76,16 196,2 151,3 106,2 76,17 196,2 151,4 106,1 76,17 196,2 151,3 106,2 76,16 196,2 151,3
106,2 76,15 196,2 151,3 106,2 76,15 196,2 151,3 106,2 76,14 196,2 151,3 106,2 76,13 196,2 151,3
106,2 76,13 106,6 151,1 106,3 151,1 106,3 76,1 151,2 106,2 76,2 151,3 106,2 76,2 151,3 106,2 76,3
196,1 151,2 106,2 76,4 196,1 151,3 106,2 76,4 196,1 151,3 106,2 76,5 196,1 151,3 106,2 76,6 196,1
151,3 106,2 76,7 196,1 151,4 106,2 76,7 196,2 151,3 106,2 76,8 196,2 151,3 106,2 76,9 196,2 151,3
106,2 76,10 196,2 151,3 106,2 76,11 196,2 151,3 106,2 76,12 196,2 151,3 106,2 76,13 196,2 151,4
106,2 76,13 196,2 151,4 106,2 76,14 196,2 151,4 106,2 76,15 196,2 151,4 106,2 76,16 196,2 151,4
106,2 76,16 196,2 151,4 106,2 76,16 196,2 151,4 106,2 76,15 196,2 151,4 106,2 76,14 196,2 151,4
106,2 76,14 196,2 151,3 106,2 76,14 106,3 151,1 106,2 151,1 106,3 151,2 106,3 151,3 106,2 76,1 151,3
106,2 76,2 196,1 151,2 106,3 76,2 196,1 151,3 106,2 76,3 196,1 151,3 106,2 76,4 196,1 151,3 106,2
76,5 196,1 151,3 106,3 76,5 196,2 151,3 106,2 76,6 196,2 151,3 106,2 76,7 196,2 151,3 106,2 76,8
196,2 151,3 106,2 76,9 196,2 151,3 106,2 76,10 196,2 151,4 106,2 76,10 196,3 151,3 106,2 76,11 196,3
151,3 106,2 76,12 196,3 151,3 106,2 76,13 196,3 151,3 106,2 76,14 196,3 151,3 106,2 76,15 196,3
151,3 106,2 76,16 196,3 151,3 106,2 76,17 196,3 151,3 106,2 76,16 196,3 151,3 106,2 76,16 196,2
151,4 106,2 76,15 196,2 151,4 106,2 76,14 196,2 151,4 106,2 76,13 106,3 151,1 106,2 151,2 106,2
151,3 106,2 151,3 106,2 76,1 151,3 106,3 76,1 196,1 151,3 106,2 76,2 196,1 151,3 106,2 76,3 196,1
151,3 106,2 76,4 196,1 151,3 106,3 76,4 196,2 151,3 106,2 76,5 196,2 151,3 106,2 76,6 196,2 151,3
106,2 76,7 196,2 151,3 106,2 76,8 196,2 151,3 106,3 76,8 196,3 151,3 106,2 76,9 196,3 151,3 106,2
76,10 196,3 151,3 106,2 76,11 196,3 151,3 106,2 76,12 196,3 151,3 106,2 76,13 196,3 151,3 106,2
76,14 196,3 151,3 106,2 76,15 196,3 151,3 106,2 76,16 196,3 151,3 106,2 76,17 196,3 151,3 106,2
76,17 196,3 151,3 106,2 76,16 196,3 151,3 106,2 76,15 196,2 151,4 106,2 76,15 106,1 151,1 106,1
151,2 106,1 151,3 106,1 151,3 106,2 151,3 106,3 196,1 151,3 106,2 76,1 196,1 151,3 106,2 76,2 196,1
151,3 106,2 76,3 196,1 151,3 106,3 76,3 196,2 151,3 106,2 76,4 196,2 151,3 106,2 76,5 196,2 151,3
106,2 76,6 196,2 151,3 106,3 76,6 196,2 151,4 106,2 76,7 196,3 151,3 106,2 76,8 196,3 151,3 106,2
76,9 196,3 151,3 106,2 76,10 196,3 151,3 106,2 76,11 196,3 151,3 106,2 76,12 196,3 151,3 106,2 76,13
196,3 151,3 106,2 76,14 196,3 151,3 106,3 76,14 196,3 151,3 106,3 76,15 196,3 151,3 106,3 76,16
196,3 151,3 106,3 76,16 196,3 151,3 106,3 76,16 196,3 151,3 106,2 76,16 151,9 106,1 151,3 106,2
196,1 151,3 106,2 196,1 151,3 106,2 76,1 196,1 151,3 106,2 76,2 196,1 151,3 106,3 76,2 196,2 151,3
106,2 76,3 196,2 151,3 106,2 76,4 196,2 151,3 106,2 76,5 196,2 151,3 106,3 76,5 196,3 151,3 106,2
76,6 196,3 151,3 106,2 76,7 196,3 151,3 106,2 76,8 196,3 151,3 106,2 76,9 196,3 151,3 106,2 76,10
196,3 151,3 106,3 76,10 196,3 151,3 106,3 76,11 196,3 151,3 106,3 76,12 196,3 151,4 106,2 76,13
196,3 151,4 106,2 76,14 196,3 151,4 106,2 76,15 196,3 151,4 106,2 76,16 196,3 151,4 106,2 76,17
196,3 151,4 106,2 76,16 196,3 151,4 106,2 76,16 151,9 106,1 151,4 106,1 196,1 151,3 106,2 196,1
151,3 106,3 196,1 151,3 106,3 76,1 196,2 151,3 106,2 76,2 196,2 151,3 106,2 76,3 196,2 151,3 106,3
76,3 196,2 151,3 106,3 76,4 196,3 151,3 106,2 76,5 196,3 151,3 106,2 76,6 196,3 151,3 106,2 76,7
196,3 151,3 106,2 76,8 196,3 151,3 106,3 76,8 196,3 151,3 106,3 76,9 196,3 151,4 106,2 76,10 196,3
151,4 106,2 76,11 196,3 151,4 106,2 76,12 196,3 151,4 106,2 76,13 196,3 151,4 106,2 76,14 196,3
151,4 106,2 76,15 196,3 151,4 106,2 76,16 196,3 151,4 106,2 76,17 196,3 151,4 106,2 76,17 151,9
106,1 196,1 151,3 106,1 196,1 151,3 106,2 196,1 151,3 106,3 196,1 151,4 106,2 76,1 196,2 151,3 106,2
76,2 196,2 151,3 106,3 76,2 196,2 151,3 106,3 76,3 196,3 151,3 106,2 76,4 196,3 151,3 106,2 76,5
196,3 151,3 106,2 76,6 196,3 151,3 106,3 76,6 196,3 151,3 106,3 76,7 196,3 151,4 106,2 76,8 196,3
151,4 106,2 76,9 196,3 151,4 106,2 76,10 196,3 151,4 106,2 76,11 196,3 151,4 106,2 76,12 196,3 151,4
106,2 76,13 196,3 151,4 106,2 76,14 196,3 151,4 106,2 76,15 196,3 151,4 106,2 76,16 196,3 151,4
106,2 76,17 151,6 196,1 151,3 196,1 151,3 106,1 196,1 151,3 106,2 196,1 151,4 106,2 196,2 151,3
106,2 76,1 196,2 151,3 106,3 76,1 196,2 151,4 106,2 76,2 196,3 151,3 106,2 76,3 196,3 151,3 106,2
76,4 196,3 151,3 106,3 76,4 196,3 151,3 106,3 76,5 196,3 151,4 106,2 76,6 196,3 151,4 106,2 76,7
196,3 151,4 106,2 76,8 196,3 151,4 106,2 76,9 196,3 151,4 106,2 76,10 196,3 151,4 106,2 76,11 196,3
151,4 106,3 76,11 196,3 151,4 106,3 76,12 196,3 151,4 106,3 76,13 196,3 151,4 106,3 76,14 196,3
151,4 106,3 76,15 151,6 196,1 151,3 196,1 151,3 106,1 196,1 151,4 106,1 196,2 151,3 106,2 196,2
151,3 106,3 196,2 151,4 106,2 76,1 196,3 151,3 106,2 76,2 196,3 151,3 106,2 76,3 196,3 151,3 106,3
76,3 196,3 151,3 106,3 76,4 196,3 151,4 106,2 76,5 196,3 151,4 106,2 76,6 196,3 151,4 106,2 76,7
196,3 151,4 106,2 76,8 196,3 151,4 106,3 76,8 196,3 151,4 106,3 76,9 196,3 151,4 106,3 76,10 196,3
151,4 106,3 76,11 196,3 151,4 106,3 76,12 196,4 151,3 106,3 76,13 196,3 151,4 106,3 76,14 196,3
151,4 106,3 76,15 151,3 196,1 151,2 196,1 151,3 196,1 151,4 196,2 151,3 106,1 196,2 151,3 106,2
196,2 151,4 106,2 196,3 151,3 106,2 76,1 196,3 151,3 106,3 76,1 196,3 151,3 106,3 76,2 196,3 151,3
106,3 76,3 196,3 151,4 106,2 76,4 196,3 151,4 106,2 76,5 196,3 151,4 106,2 76,6 196,3 151,4 106,3
76,6 196,3 151,4 106,3 76,7 196,3 151,4 106,3 76,8 196,4 151,3 106,3 76,9 196,4 151,4 106,2 76,10
196,4 151,4 106,2 76,11 196,4 151,4 106,2 76,12 196,4 151,4 106,2 76,13 196,4 151,4 106,2 76,14
151,1 196,1 151,1 196,1 151,2 196,1 151,3 196,2 151,3 196,2 151,3 106,1 196,2 151,4 106,1 196,3
151,3 106,2 196,3 151,3 106,3 196,3 151,3 106,3 76,1 196,3 151,4 106,2 76,2 196,3 151,4 106,2 76,3
196,3 151,4 106,2 76,4 196,3 151,4 106,3 76,4 196,3 151,4 106,3 76,5 196,3 151,4 106,3 76,6 196,4
151,3 106,3 76,7 196,4 151,4 106,2 76,8 196,4 151,4 106,2 76,9 196,4 151,4 106,2 76,10 196,4 151,4
106,2 76,11 196,4 151,4 106,2 76,12 196,4 151,4 106,2 76,13 196,2 151,1 196,1 151,2 196,1 151,3
196,2 151,3 196,2 151,4 196,3 151,3 106,1 196,3 151,3 106,2 196,3 151,3 106,3 196,3 151,4 106,2 76,1
196,3 151,4 106,2 76,2 196,3 151,4 106,3 76,2 196,3 151,4 106,3 76,3 196,3 151,4 106,3 76,4 196,4
151,3 106,3 76,5 196,4 151,4 106,2 76,6 196,4 151,4 106,2 76,7 196,4 151,4 106,2 76,8 196,4 151,4
106,2 76,9 196,4 151,4 106,3 76,9 196,4 151,4 106,3 76,10 196,4 151,4 106,3 76,11 196,4 151,4 106,3
76,12 196,2 151,1 196,1 151,2 196,2 151,2 196,2 151,3 196,3 151,3 196,3 151,3 106,1 196,3 151,3
106,2 196,3 151,4 106,2 196,3 151,4 106,2 76,1 196,3 151,4 106,3 76,1 196,3 151,4 106,3 76,2 196,4
151,3 106,3 76,3 196,4 151,4 106,2 76,4 196,4 151,4 106,2 76,5 196,4 151,4 106,2 76,6 196,4 151,4
106,3 76,6 196,4 151,4 106,3 76,7 196,4 151,4 106,3 76,8 196,4 151,4 106,3 76,9 196,4 151,4 106,3
76,10 196,4 151,4 106,3 76,11 196,2 151,1 196,2 151,1 196,2 151,2 196,3 151,2 196,3 151,3 196,3
151,3 106,1 196,3 151,4 106,1 196,3 151,4 106,2 196,3 151,4 106,3 196,3 151,4 106,3 76,1 196,4 151,3
106,3 76,2 196,4 151,4 106,2 76,3 196,4 151,4 106,2 76,4 196,4 151,4 106,3 76,4 196,4 151,4 106,3
76,5 196,4 151,4 106,3 76,6 196,4 151,4 106,3 76,7 196,4 151,4 106,3 76,8 196,4 151,4 106,3 76,9
196,4 151,4 106,3 76,10 196,5 151,1 196,2 151,2 196,3 151,2 196,3 151,3 196,3 151,4 196,3 151,4
106,1 196,3 151,4 106,2 196,3 151,4 106,3 196,4 151,4 106,2 76,1 196,4 151,4 106,2 76,2 196,4 151,4
106,3 76,2 196,4 151,4 106,3 76,3 196,4 151,4 106,3 76,4 196,4 151,4 106,3 76,5 196,4 151,4 106,3
76,6 196,4 151,4 106,3 76,7 196,4 151,5 106,2 76,8 196,4 151,5 106,2 76,9 196,4 151,5 106,2 76,10
196,5 151,1 196,3 151,1 196,3 151,2 196,3 151,3 196,3 151,4 196,3 151,4 106,1 196,3 151,4 106,2
196,4 151,4 106,2 196,4 151,4 106,3 196,4 151,4 106,3 76,1 196,4 151,4 106,3 76,2 196,4 151,4 106,3
76,3 196,4 151,4 106,3 76,4 196,4 151,4 106,3 76,5 196,4 151,5 106,2 76,6 196,4 151,5 106,2 76,7
196,4 151,5 106,3 76,7 196,4 151,5 106,3 76,8 196,9 151,1 196,3 151,2 196,3 151,3 196,3 151,4 196,3
151,4 106,1 196,4 151,4 106,1 196,4 151,4 106,2 196,4 151,4 106,3 196,4 151,4 106,3 76,1 196,4 151,4
106,3 76,2 196,4 151,4 106,3 76,3 196,4 151,5 106,2 76,4 196,4 151,5 106,3 76,4 196,4 151,5 106,3
76,5 196,4 151,5 106,3 76,6 196,4 151,5 106,3 76,7 196,9 151,1 196,3 151,2 196,3 151,3 196,3 151,4
196,4 151,4 196,4 151,4 106,1 196,4 151,4 106,2 196,4 151,4 106,3 196,4 151,4 106,3 76,1 196,4 151,5
106,2 76,2 196,4 151,5 106,3 76,2 196,4 151,5 106,3 76,3 196,4 151,5 106,3 76,4 196,4 151,5 106,3
76,5 196,4 151,5 106,3 76,6 196,9 151,1 196,3 151,2 196,3 151,3 196,4 151,3 196,4 151,4 196,4 151,4
106,1 196,4 151,4 106,2 196,4 151,4 106,3 196,4 151,5 106,3 196,4 151,5 106,3 76,1 196,4 151,5 106,3
76,2 196,4 151,5 106,3 76,3 196,5 151,4 106,3 76,4 196,5 151,4 106,3 76,5 196,5 151,4 106,3 76,6
196,9 151,1 196,3 151,2 196,4 151,2 196,4 151,3 196,4 151,4 196,4 151,4 106,1 196,4 151,5 106,1
196,4 151,5 106,2 196,4 151,5 106,3 196,4 151,5 106,3 76,1 196,5 151,4 106,3 76,2 196,5 151,4 106,3
76,3 196,5 151,4 106,3 76,4 196,5 151,4 106,3 76,5 196,9 151,1 196,4 151,1 196,4 151,2 196,4 151,3
196,4 151,4 196,4 151,5 196,4 151,5 106,1 196,4 151,5 106,2 196,4 151,5 106,3 196,5 151,4 106,3 76,1
196,5 151,4 106,3 76,2 196,5 151,4 106,3 76,3 196,5 151,5 106,3 76,3 196,14 151,1 196,4 151,2 196,4
151,3 196,4 151,4 196,4 151,5 196,4 151,5 106,1 196,5 151,4 106,2 196,5 151,4 106,3 196,5 151,4
106,4 196,5 151,5 106,3 76,1 196,5 151,5 106,3 76,2 196,5 151,5 106,3 76,3 196,14 151,1 196,4 151,2
196,4 151,3 196,4 151,4 196,4 151,5 196,5 151,4 106,1 196,5 151,4 106,2 196,5 151,5 106,2 196,5
151,5 106,3 196,5 151,5 106,3 76,1 196,5 151,5 106,3 76,2 196,14 151,1 196,4 151,2 196,4 151,3 196,4
151,4 196,5 151,4 196,5 151,4 106,1 196,5 151,5 106,1 196,5 151,5 106,2 196,5 151,5 106,3 196,5
151,5 106,3 76,1 196,14 151,1 196,4 151,2 196,5 151,2 196,5 151,3 196,5 151,4 196,5 151,5 196,5
151,5 106,1 196,5 151,5 106,2 196,5 151,5 106,3 196,5 151,5 106,3 76,1 196,14 151,1 196,5 151,1
196,5 151,2 196,5 151,3 196,5 151,4 196,5 151,5 196,5 151,5 106,1 196,5 151,5 106,2 196,5 151,5
106,3 196,20 151,1 196,5 151,2 196,5 151,3 196,5 151,4 196,5 151,5 196,5 151,5 106,1 196,5 151,5
106,2 196,20 151,1 196,5 151,2 196,5 151,3 196,5 151,4 196,5 151,5 196,5 151,6 196,5 151,6 106,1
196,20 151,1 196,5 151,2 196,5 151,3 196,5 151,4 196,5 151,5 196,5 151,6 12,91 196,20 151,1 196,5
151,2 196,5 151,3 196,5 151,4 196,6 151,4 12,91 196,20 151,1 196,5 151,2 196,6 151,2 196,6 151,3
196,6 151,4 12,78 196,20 151,1 196,6 151,1 196,6 151,2 196,6 151,3 -1,14 1,1 -1,4 1,2 -1,4 1,3 -1,3
1,5 -1,3 1,6 -1,3 1,7 -1,3 1,8 -1,3 1,9 -1,3 1,10 -1,3 1,11 -1,2 1,13 -1,2 1,14 -1,2 1,15 -1,2 1,16
-1,2 1,17 -1,2 1,18 -1,2 1,19 -1,1 1,20 -1,1 1,19 -1,1 1,17 -1,1 1,147 -116,19 116,2 -116,4 116,3
-116,4 116,4 -116,3 116,6 -116,3 116,7 -116,3 116,8 -116,3 116,9 -116,3 116,10 -116,3 116,11 -116,2
116,13 -116,2 116,14 -116,2 116,15 -116,2 116,16 -116,2 116,17 -116,1 162,1 116,18 -116,1 162,1
116,19 -116,1 116,21 -116,1 116,19 162,1 116,18 162,1 116,153 -116,19 116,2 -116,4 116,3 -116,4
116,4 -116,3 116,6 -116,3 116,7 -116,3 116,8 -116,3 116,9 -116,3 116,10 -116,3 116,11 -116,2 116,13
-116,2 116,14 -116,2 116,15 -116,2 116,16 -116,1 162,1 116,17 -116,1 162,1 116,18 -116,1 162,1
116,19 -116,1 116,21 162,1 116,20 162,1 116,18 162,1 116,158 -116,19 116,2 -116,4 116,3 -116,4 116,4
-116,3 116,6 -116,3 116,7 -116,3 116,8 -116,3 116,9 -116,3 116,10 -116,2 162,1 116,11 -116,2 116,13
-116,2 116,14 -116,1 162,1 116,15 -116,1 162,1 116,16 -116,1 162,1 116,17 -116,1 162,1 116,18 162,2
116,19 162,1 116,21 162,1 116,20 162,1 116,19 162,1 116,154 -116,19 116,2 -116,4 116,3 -116,4 116,4
-116,3 116,6 -116,3 116,7 -116,3 116,8 -116,3 116,9 -116,2 162,1 116,10 -116,2 162,1 116,11 -116,2
116,13 -116,1 162,1 116,14 -116,1 162,1 116,15 -116,1 162,1 116,16 162,2 116,17 162,2 116,18 162,2
116,19 162,1 116,21 162,1 116,21 162,1 116,19 162,1 116,156 -116,19 116,2 -116,4 116,3 -116,4 116,4
-116,3 116,6 -116,3 116,7 -116,3 116,8 -116,2 162,1 116,9 -116,2 162,1 116,10 -116,2 162,1 116,11
-116,1 162,1 116,13 -116,1 162,1 116,14 -116,1 162,1 116,15 162,2 116,16 162,2 116,17 162,2 116,18
162,2 116,19 162,1 116,21 162,1 116,21 162,1 116,20 162,1 116,153 -116,19 116,2 -116,4 116,3 -116,4
116,4 -116,3 116,6 -116,3 116,7 -116,2 162,1 116,8 -116,2 162,1 116,9 -116,2 162,1 116,10 -116,1
162,2 116,11 -116,1 162,1 116,13 162,2 116,14 162,2 116,15 162,2 116,16 162,2 116,17 162,2 116,18
162,2 116,19 162,1 116,21 162,1 116,22 162,1 116,20 162,1 116,145 -116,19 116,2 -116,4 116,3 -116,4
116,4 -116,3 116,6 -116,3 116,7 -116,2 162,1 116,8 -116,2 162,1 116,9 -116,1 162,2 116,10 -116,1
162,2 116,11 162,2 116,13 162,2 116,14 162,2 116,15 162,2 116,16 162,2 116,17 162,2 116,18 162,2
116,19 162,1 116,21 162,1 116,22 162,1 116,21 162,1 116,137 -116,19 116,2 -116,4 116,3 -116,3 162,1
116,4 -116,3 116,6 -116,2 162,1 116,7 -116,2 162,1 116,8 -116,1 162,2 116,9 -116,1 162,2 116,10
162,3 116,11 162,2 116,13 162,2 116,14 162,2 116,15 162,2 116,16 162,2 116,17 162,2 116,18 162,2
116,19 162,1 116,21 162,1 116,22 162,1 116,21 162,1 116,130 -116,4 -162,1 -116,2 -162,1 -116,3
-162,1 -116,4 -162,1 -116,2 116,2 -116,1 -162,1 -116,2 116,3 -116,1 -162,1 -116,1 162,1 116,4 -116,1
-162,1 -116,1 162,1 116,5 -116,1 -162,1 162,1 116,7 -116,1 -162,1 162,1 116,8 -116,1 162,2 116,9
-116,1 162,2 116,10 162,3 116,11 162,3 116,12 162,2 116,14 162,2 116,15 162,2 116,16 162,2 116,17
162,2 116,18 162,2 116,19 162,2 116,20 162,1 116,22 162,1 116,22 162,1 116,20 162,1 116,86 -116,4
-162,1 -116,2 -162,1 -116,3 -162,1 -116,4 -162,1 -116,2 162,1 116,1 -116,1 -162,1 -116,2 116,3
-116,1 -162,1 -116,1 162,1 116,4 -116,1 -162,1 -116,1 162,1 116,5 -116,1 -162,1 162,2 116,6 -116,1
-162,1 162,2 116,7 -116,1 162,2 116,9 -162,1 162,2 116,10 162,3 116,11 162,3 116,12 162,3 116,13
162,3 116,14 162,2 116,16 162,2 116,17 162,2 116,18 162,2 116,19 162,2 116,20 162,2 116,21 162,1
116,22 162,1 116,21 162,1 116,20 162,1 116,53 -116,4 -162,1 -116,2 -162,1 -116,3 -162,1 -116,4
-162,1 -116,2 162,1 116,1 -116,1 -162,1 -116,2 162,1 116,2 -116,1 -162,1 -116,1 162,1 116,4 -162,2
-116,1 162,1 116,5 -162,2 162,2 116,6 -162,2 162,2 116,7 -162,1 162,3 116,8 -162,1 162,2 116,10
162,3 116,11 162,3 116,12 162,3 116,13 162,3 116,14 162,3 116,15 162,3 116,16 162,2 116,18 162,2
116,19 162,2 116,20 162,2 116,21 162,2 116,22 162,2 116,21 162,1 116,20 162,1 116,19 162,1 116,18
162,1 116,16 -116,2 -162,1 -116,1 -162,1 -116,1 -162,3 -116,1 -162,3 -116,2 -162,3 -116,1 162,1
116,1 -162,2 -116,2 162,1 116,2 -162,2 -116,1 162,2 116,3 -162,2 -116,1 162,2 116,4 -162,2 162,2
116,6 -162,2 162,2 116,7 -162,1 162,3 116,8 231,1 162,3 116,9 162,4 116,10 162,3 116,12 162,3 116,13
162,3 116,14 162,3 116,15 162,3 116,16 162,3 116,17 162,2 116,19 162,2 116,20 162,2 116,21 162,2
116,22 162,2 116,21 162,2 116,20 162,1 116,20 162,1 116,18 -116,2 -162,3 -116,1 -162,3 -116,1 -162,3
-116,2 -162,3 -116,1 162,2 -162,3 -116,1 162,1 116,2 -162,3 162,2 116,3 -162,3 162,2 116,4 -162,2
162,3 116,5 -162,2 162,2 116,7 -162,1 162,3 116,8 231,1 162,3 116,9 162,4 116,10 162,4 116,11 162,4
116,12 162,3 116,14 162,3 116,15 162,3 116,16 162,3 116,17 162,3 116,18 162,3 116,19 162,2 116,21
162,2 116,22 162,2 116,22 162,2 116,21 162,2 116,19 -116,2 -162,3 -116,1 -162,3 -116,1 -162,3 -116,2
-162,3 -116,1 162,2 -162,3 -116,1 162,2 116,1 -162,3 162,2 116,3 -162,3 162,2 116,4 -162,2 162,3
116,5 -162,1 231,1 162,3 116,6 231,1 162,3 116,8 231,1 162,3 116,9 162,4 116,10 162,4 116,11 162,4
116,12 162,4 116,13 162,3 116,15 162,3 116,16 162,3 116,17 162,3 116,18 162,3 116,19 162,3 116,20
162,2 116,22 162,2 116,23 162,2 116,21 -116,1 -162,8 -116,1 -162,3 -116,2 -162,3 -116,1 162,2 -162,3
-116,1 162,2 116,1 -162,3 162,3 116,2 -162,3 162,2 116,4 -162,2 162,3 116,5 -162,1 231,1 162,3 116,6
231,1 162,4 116,7 231,1 162,3 116,9 162,4 116,10 162,4 116,11 162,4 116,12 162,4 116,13 162,4 116,14
162,4 116,15 162,3 116,17 162,3 116,18 162,3 116,19 162,3 116,20 162,3 116,21 162,2 116,23 -116,1
-162,8 -116,1 -162,4 -116,1 -162,4 162,2 -162,4 162,2 116,1 -162,3 162,3 116,2 -162,2 231,1 162,3
116,3 -162,1 231,1 162,3 116,5 231,2 162,3 116,6 231,1 162,4 116,7 231,1 162,4 116,8 162,5 116,9
162,4 116,11 162,4 116,12 162,4 116,13 162,4 116,14 162,4 116,15 162,4 116,16 162,3 116,18 162,3
116,19 162,3 116,20 162,3 116,21 -162,9 -116,1 -162,4 -116,1 -162,4 162,2 -162,4 162,2 116,1 -162,3
162,3 116,2 -162,2 231,1 162,3 116,3 231,2 162,4 116,4 231,2 162,3 116,6 231,1 162,4 116,7 231,1
162,4 116,8 162,5 116,9 162,5 116,10 162,4 116,12 162,4 116,13 162,4 116,14 162,4 116,15 162,4
116,16 162,4 116,17 162,3 116,19 162,3 116,20 -162,9 -116,1 -162,4 -116,1 -162,4 162,2 -162,4 162,3
-162,2 231,1 162,3 116,2 -162,1 231,2 162,3 116,3 231,2 162,4 116,4 231,2 162,4 116,5 231,1 162,4
116,7 231,1 162,4 116,8 162,5 116,9 162,5 116,10 162,5 116,11 162,5 116,12 162,4 116,14 162,4 116,15
162,4 116,16 162,4 116,17 162,4 116,18 -162,14 -116,1 -162,4 162,2 -162,3 231,1 162,3 -162,2 231,1
162,4 116,1 231,3 162,3 116,3 231,2 162,4 116,4 231,2 162,4 116,5 231,1 162,5 116,6 231,1 162,4
116,8 162,5 116,9 162,5 116,10 162,5 116,11 162,5 116,12 162,5 116,13 162,4 116,15 162,4 116,16
162,4 116,17 162,4 116,18 -162,4 -231,1 -162,2 -231,1 -162,6 -116,1 -162,4 231,1 162,1 -162,3 231,1
162,3 -162,2 231,2 162,3 116,1 231,3 162,4 116,2 231,3 162,4 116,3 231,2 162,4 116,5 231,2 162,4
116,6 231,1 162,5 116,7 231,1 162,5 116,8 162,6 116,9 162,5 116,11 162,5 116,12 162,5 116,13 162,5
116,14 162,5 116,15 162,5 116,16 -162,2 -231,3 -162,1 -231,2 -162,3 -231,1 -162,4 -231,1 -162,2
231,1 162,1 -162,3 231,2 162,2 -162,2 231,2 162,4 231,4 162,3 116,2 231,3 162,4 116,3 231,3 162,4
116,4 231,2 162,5 116,5 231,2 162,4 116,7 231,1 162,5 116,8 231,1 162,5 116,9 231,1 162,5 116,10
162,6 116,11 162,6 116,12 162,5 116,14 162,5 116,15 -162,1 -231,4 -162,1 -231,2 -162,2 -231,2 -162,4
-231,1 -162,2 231,2 -162,1 -231,1 -162,1 231,2 162,2 -162,2 231,3 162,3 231,4 162,4 116,1 231,4
162,4 116,2 231,3 162,4 116,4 231,3 162,4 116,5 231,2 162,5 116,6 231,2 162,5 116,7 231,2 162,5
116,8 231,1 162,5 116,10 231,1 162,5 116,11 231,1 162,5 116,12 162,6 116,13 162,6 116,14 -231,5
-162,1 -231,3 -162,1 -231,3 -162,2 -231,3 -162,1 231,2 -231,2 -162,1 231,2 162,2 -162,1 -231,1 231,3
162,3 231,4 162,5 231,4 162,4 116,2 231,4 162,4 116,3 231,3 162,5 116,4 231,3 162,4 116,6 231,2
162,5 116,7 231,2 162,5 116,8 231,2 162,5 116,9 231,2 162,5 116,10 231,1 162,6 116,11 231,1 162,5
116,13 -231,9 -162,1 -231,3 -162,2 -231,3 -162,1 231,2 -231,3 231,3 162,1 -231,2 231,3 162,3 231,5
162,4 231,4 162,5 116,1 231,4 162,4 116,3 231,4 162,4 116,4 231,3 162,5 116,5 231,3 162,5 116,6
231,2 162,6 116,7 231,2 162,5 116,9 231,2 162,5 116,10 231,2 162,5 116,11 231,2 162,5 116,12 -231,9
-162,1 -231,3 -162,2 -231,3 -162,1 231,2 -231,3 231,3 162,1 -231,2 231,4 162,2 231,5 162,4 231,5
162,4 116,1 231,4 162,5 116,2 231,4 162,5 116,3 231,4 162,4 116,5 231,3 162,5 116,6 231,3 162,5
116,7 231,3 162,5 116,8 231,2 162,6 116,9 231,2 162,5 116,11 -231,9 -162,1 -231,4 -162,1 -231,4
231,2 -231,3 231,4 -231,2 231,4 162,2 231,6 162,3 231,5 162,5 231,5 162,4 116,2 231,4 162,5 116,3
231,4 162,5 116,4 231,4 162,5 116,5 231,3 162,5 116,7 231,3 162,5 116,8 231,3 162,5 116,9 231,3
162,5 116,10 -231,14 -162,1 -231,4 231,2 -231,3 231,4 -231,2 231,5 162,1 231,6 162,3 231,6 162,4
231,5 162,5 116,1 231,5 162,5 116,2 231,4 162,5 116,4 231,4 162,5 116,5 231,4 162,5 116,6 231,3
162,6 116,7 231,3 162,6 116,8 -231,14 -162,1 -231,4 231,2 -231,3 231,4 -231,2 231,5 162,1 231,6
162,3 231,6 162,4 231,6 162,4 116,1 231,5 162,5 116,2 231,5 162,5 116,3 231,4 162,6 116,4 231,4
162,5 116,6 231,4 162,5 116,7 231,4 162,5 116,8 -231,14 -162,1 -231,4 231,2 -231,3 231,4 -231,2
231,5 162,1 231,7 162,2 231,6 162,4 231,6 162,5 231,6 162,5 116,1 231,5 162,5 116,3 231,5 162,5
116,4 231,5 162,5 116,5 231,4 162,6 116,6 -231,19 231,2 -231,3 231,4 -231,1 300,1 231,13 162,2 231,7
162,3 231,6 162,5 231,6 162,5 116,1 231,6 162,5 116,2 231,5 162,5 116,4 231,5 162,5 116,5 231,5
162,5 116,6 -231,19 231,2 -231,2 300,1 231,4 300,2 231,14 162,1 231,7 162,3 231,7 162,4 231,6 162,5
116,1 231,6 162,5 116,2 231,6 162,5 116,3 231,5 162,6 116,4 -231,18 300,1 231,2 -231,2 300,1 231,4
300,2 231,14 162,1 231,7 162,3 231,7 162,4 231,7 162,5 231,6 162,6 116,1 231,6 162,5 116,3 231,6
162,5 116,4 -231,14 300,1 -231,3 300,1 231,2 -231,1 300,2 231,4 300,2 231,14 162,1 231,8 162,2 231,7
162,4 231,7 162,5 231,7 162,5 116,1 231,6 162,6 116,2 -231,14 300,1 -231,2 300,2 231,2 300,3 231,4
300,2 231,23 162,2 231,8 162,3 231,7 162,5 231,7 162,6 231,7 162,5 116,2 -231,14 300,1 -231,2 300,2
231,2 300,3 231,4 300,2 231,24 162,1 231,8 162,3 231,8 162,4 231,7 162,6 -300,2 -231,1 -300,2 -231,8
300,2 -231,2 300,2 231,2 300,3 231,4 300,2 231,6 300,1 231,17 162,1 231,9 162,2 231,8 162,4 231,8
162,5 -300,5 -231,2 -300,1 -231,5 300,2 -231,2 300,3 231,1 300,4 231,3 300,3 231,5 300,1 231,27
162,2 231,9 162,3 231,8 162,5 -300,5 -231,1 -300,2 -231,5 300,2 -231,2 300,3 231,1 300,4 231,3 300,3
231,5 300,2 231,7 300,1 231,19 162,1 231,9 162,3 -300,5 -231,1 -300,2 -231,2 -300,2 -231,1 300,2
-231,2 300,3 231,1 300,5 231,2 300,4 231,4 300,2 231,7 300,2 231,18 162,1 231,10 162,2 -300,5 -231,1
-300,3 -231,1 -300,2 -231,1 300,2 -231,1 -300,1 300,9 231,2 300,4 231,4 300,3 231,6 300,2 231,8
300,1 231,21 162,1 -300,9 -231,1 -300,3 300,2 -300,2 300,9 231,2 300,4 231,4 300,3 231,6 300,2 231,8
300,2 231,9 -300,9 -231,1 -300,3 300,2 -300,2 300,10 231,1 300,5 231,3 300,4 231,5 300,3 231,7 300,2
231,9 -300,9 -231,1 -300,3 300,2 -300,2 300,10 231,1 300,5 231,3 300,4 231,5 300,3 231,7 300,2 231,9
-300,13 300,2 -300,2 300,17 231,2 300,5 231,4 300,4 231,6 300,3 231,8 -300,13 300,2 -300,2 300,17
231,2 300,5 231,4 300,4 231,6 -300,13 300,2 -300,2 300,17 231,2 300,6 231,3 300,5 231,5 -300,13
300,2 -300,2 300,18 231,1 300,6 231,3 300,5 231,5 -300,13 300,2 -300,2 300,18 231,1 300,6 231,3
300,6 231,4 -300,13 300,2 -300,2 300,26 231,2 -300,13 300,2 -300,2 300,26 231,2 -300,13 300,2 -300,2
300,19 -300,13 300,2 -300,2 300,19 -300,13 300,2 -300,2 300,11 -300,13 300,2 -300,2 300,11 -300,13
300,2 -300,2 300,4 -300,13 300,2 -300,2 300,4 -300,13 300,2 -300,13 300,2 -300,10 -1,44 1,1 -1,8 1,2
-1,7 1,4 -1,7 1,5 -1,6 1,7 -1,6 1,8 -1,5 1,10 -1,5 1,11 -1,5 1,12 -1,4 1,14 -1,4 1,15 -1,4 1,16 -1,3
1,18 -1,3 1,19 -1,3 1,20 -1,3 1,18 -1,2 1,17 -1,2 1,16 -1,2 1,14 -1,1 1,14 -1,1 1,13 -1,1 1,89
-161,53 161,2 -161,7 161,4 -161,7 161,5 -161,6 161,7 -161,5 161,9 -161,5 161,10 -161,4 193,1 161,11
-161,4 161,13 -161,4 161,14 -161,3 161,16 -161,3 161,17 -161,2 225,1 161,18 -161,2 193,1 161,19
-161,2 161,21 -161,2 161,19 -161,1 257,1 161,18 -161,1 193,1 161,16 257,1 161,16 225,1 161,14 193,1
161,109 -161,53 161,2 -161,7 161,4 -161,7 161,5 -161,6 161,7 -161,5 161,9 -161,5 161,10 -161,4 193,1
161,11 -161,4 161,13 -161,3 193,1 161,14 -161,3 161,16 -161,2 225,1 161,17 -161,2 193,1 161,18
-161,2 193,1 161,19 -161,1 257,1 161,21 -161,1 225,1 161,20 289,1 225,1 161,18 257,1 193,1 161,17
225,1 161,16 193,1 161,15 193,1 161,110 -151,11 -171,1 -151,32 151,1 -151,7 171,1 151,2 -151,7 151,4
-151,6 171,1 151,5 -151,5 211,1 151,7 -151,5 171,1 151,8 -151,4 211,1 151,10 -151,3 251,1 191,1
151,11 -151,3 231,1 171,1 151,12 -151,2 251,1 211,1 151,14 -151,1 291,1 231,1 191,1 151,15 -151,1
271,1 231,1 171,1 151,16 291,1 251,1 211,1 151,18 291,1 251,1 191,1 151,19 271,1 231,1 191,1 151,20
271,1 231,1 171,1 151,20 251,1 211,1 151,19 231,1 191,1 151,18 211,1 171,1 151,16 211,1 151,16 191,1
151,15 171,1 151,96 -151,11 -171,1 -151,32 151,1 -151,7 191,1 151,2 -151,7 151,4 -151,6 171,1 151,5
-151,5 211,1 151,7 -151,4 231,1 191,1 151,8 -151,3 251,1 211,1 171,1 151,9 -151,3 231,1 191,1 151,11
-151,2 251,1 211,1 171,1 151,12 -151,1 271,1 231,1 211,1 171,1 151,13 291,1 271,1 231,1 191,1 151,15
271,1 251,1 211,1 171,1 151,16 271,1 251,1 211,1 171,1 151,17 271,1 231,1 191,1 151,19 251,1 231,1
191,1 151,20 251,1 211,1 171,1 151,21 231,1 211,1 171,1 151,19 231,1 191,1 151,19 211,1 171,1 151,17
211,1 171,1 151,16 191,1 151,15 171,1 151,14 171,1 151,76 -151,6 -171,1 -151,4 -171,1 -151,32 151,1
-151,7 171,1 151,2 -151,6 211,1 151,4 -151,5 211,1 171,1 151,5 -151,4 231,1 191,1 171,1 151,6 -151,3
251,1 211,1 191,1 151,8 -151,2 271,1 231,1 211,1 171,1 151,9 -151,2 251,1 211,1 191,1 151,11 291,1
271,1 231,1 211,1 171,1 151,12 271,1 251,1 231,1 191,1 171,1 151,13 271,1 251,1 211,1 191,1 151,15
251,1 231,1 211,1 171,1 151,16 251,1 231,1 191,1 171,1 151,17 251,1 231,1 191,1 151,19 231,1 211,1
191,1 151,20 231,1 211,1 171,1 151,21 231,1 191,1 171,1 151,20 211,1 191,1 151,19 211,1 171,1 151,18
191,1 171,1 151,16 191,1 151,16 171,1 151,15 171,1 151,70 -151,6 -171,2 -151,2 -171,2 -151,4 -171,1
-151,26 231,1 171,1 -151,6 231,1 171,1 151,2 -151,5 231,1 191,1 171,1 151,3 -151,4 251,1 211,1 171,1
151,5 -151,3 251,1 231,1 191,1 171,1 151,6 -151,2 271,1 231,1 211,1 191,1 151,8 -151,1 271,1 251,1
231,1 191,1 171,1 151,9 271,1 251,1 231,1 211,1 191,1 151,11 271,1 251,1 231,1 211,1 171,1 151,12
251,2 211,1 191,1 171,1 151,13 251,1 231,1 211,1 191,1 151,15 251,1 231,1 211,1 171,1 151,16 231,2
191,1 171,1 151,17 231,1 211,1 191,1 151,19 231,1 211,1 191,1 151,20 231,1 211,1 171,1 151,21 211,1
191,1 171,1 151,21 211,1 191,1 151,20 191,1 171,1 151,19 191,1 171,1 151,17 191,1 171,1 151,16 171,1
151,16 171,1 151,14 171,1 151,38 -151,3 -171,1 -151,2 -191,1 -171,1 -151,2 -171,2 -151,3 -171,2
-151,5 -171,1 -151,20 211,1 171,1 -171,1 -151,5 211,1 171,1 151,2 -151,5 231,1 191,1 171,1 151,3
-151,3 271,1 231,1 211,1 171,1 151,5 -151,2 271,1 231,1 211,1 191,1 171,1 151,6 -171,1 271,1 251,1
231,1 211,1 191,1 151,8 271,1 251,1 231,1 211,1 191,1 171,1 151,9 251,2 231,1 211,1 191,1 171,1
151,10 251,1 231,2 191,1 171,1 151,12 251,1 231,1 211,1 191,1 171,1 151,13 231,2 211,1 191,1 171,1
151,14 231,2 191,1 171,1 151,16 231,1 211,1 191,1 171,1 151,17 231,1 211,1 191,1 171,1 151,18 231,1
211,1 191,1 151,20 211,2 171,1 151,21 211,1 191,1 171,1 151,22 211,1 191,1 171,1 151,20 191,1 171,1
151,19 191,1 171,1 151,18 191,1 171,1 151,17 171,1 151,16 171,1 151,15 171,1 151,28 -151,3 -191,1
-151,2 -191,1 -171,1 -151,2 -171,2 -151,3 -171,2 -151,4 -171,2 -151,5 -171,2 -151,6 -171,2 -151,5
211,1 171,1 -171,1 -151,5 231,1 191,1 171,1 151,1 -171,1 -151,3 271,1 231,1 211,1 171,1 151,3 -171,1
-151,2 271,1 231,1 211,1 191,1 171,1 151,4 -171,1 -151,1 271,1 251,1 211,1 191,1 171,1 151,6 -171,1
271,1 251,1 231,1 211,1 191,1 171,1 151,7 271,1 251,1 231,2 211,1 191,1 151,9 251,2 231,1 211,1
191,1 171,1 151,10 251,2 231,1 211,1 191,1 171,1 151,11 251,1 231,1 211,1 191,1 171,1 151,13 251,1
231,1 211,1 191,1 171,1 151,14 231,2 211,1 191,1 171,1 151,15 231,1 211,2 191,1 151,17 231,1 211,1
191,1 171,1 151,18 231,1 211,1 191,1 171,1 151,19 231,1 211,1 191,1 171,1 151,20 211,2 171,1 151,22
211,1 191,1 171,1 151,21 211,1 191,1 171,1 151,19 191,2 151,19 191,1 171,1 151,18 191,1 171,1 151,16
191,1 171,1 151,15 171,1 151,15 -151,1 -171,1 -151,1 -191,1 -171,1 -151,1 -191,1 -171,1 -151,2
-171,4 -151,1 -171,3 -151,3 -171,2 -151,5 -171,2 -151,6 -171,2 -151,4 251,1 211,1 191,1 -171,2
-151,3 251,1 231,1 191,1 171,1 151,1 -171,2 -151,2 251,1 231,1 211,1 171,1 151,3 -171,2 271,1 251,1
231,1 211,1 191,1 171,1 151,4 -171,1 271,1 251,1 231,1 211,1 191,1 171,1 151,6 271,1 251,2 231,1
211,1 191,1 171,1 151,7 251,2 231,1 211,2 191,1 171,1 151,8 251,2 231,1 211,1 191,1 171,1 151,10
251,1 231,2 211,1 191,1 171,1 151,11 251,1 231,1 211,1 191,2 171,1 151,12 231,2 211,1 191,1 171,1
151,14 231,2 211,1 191,1 171,1 151,15 231,1 211,2 191,1 171,1 151,16 231,1 211,1 191,1 171,1 151,18
231,1 211,1 191,1 171,1 151,19 211,2 191,1 171,1 151,20 211,2 191,1 171,1 151,21 211,1 191,1 171,1
151,22 211,1 191,1 171,1 151,20 191,2 171,1 151,19 191,1 171,1 151,18 191,1 171,1 151,17 191,1 171,1
151,16 -151,1 -191,1 -151,1 -211,1 -171,1 -151,1 -211,1 -191,1 -151,2 -191,2 -171,2 -151,1 -171,4
-151,2 -171,3 -151,4 -171,3 -151,4 251,1 -171,2 -151,4 231,1 211,1 191,1 -171,2 -151,2 271,1 231,1
211,1 191,1 171,1 151,1 -171,2 -151,1 251,2 231,1 211,1 191,1 171,1 151,2 -171,1 291,1 251,2 231,1
211,1 191,1 171,1 151,4 271,1 251,2 231,1 211,2 191,1 171,1 151,5 251,2 231,2 211,1 191,1 171,1
151,7 251,2 231,1 211,2 191,1 171,1 151,8 251,1 231,2 211,1 191,1 171,1 151,10 251,1 231,1 211,2
191,1 171,1 151,11 231,2 211,1 191,2 171,1 151,12 231,2 211,1 191,1 171,1 151,14 231,2 211,1 191,1
171,1 151,15 231,1 211,2 191,1 171,1 151,16 231,1 211,1 191,1 171,2 151,17 231,1 211,1 191,1 171,1
151,19 211,2 191,1 171,1 151,20 211,2 191,1 171,1 151,21 211,1 191,1 171,1 151,23 211,1 191,1 171,1
151,21 191,2 171,1 151,20 191,2 171,1 151,18 191,1 171,1 151,18 -151,1 -191,1 -151,1 -211,1 -171,1
-151,1 -211,1 -191,1 -171,1 -151,1 -191,2 -171,2 -151,1 -191,1 -171,3 -151,2 -171,4 -151,3 -171,4
-151,2 271,1 231,1 -171,3 -151,2 251,1 231,1 211,1 191,1 -171,3 291,1 251,1 231,1 211,1 191,1 171,1
151,1 -171,2 271,1 251,1 231,1 211,2 191,1 171,1 151,2 271,2 251,1 231,2 211,1 191,1 171,1 151,4
271,1 251,2 231,1 211,2 191,1 171,1 151,5 251,2 231,2 211,1 191,1 171,2 151,6 251,1 231,2 211,2
191,1 171,1 151,8 251,1 231,2 211,1 191,2 171,1 151,9 231,2 211,2 191,1 171,1 151,11 231,2 211,1
191,2 171,1 151,12 231,2 211,1 191,2 171,1 151,13 231,1 211,2 191,1 171,1 151,15 231,1 211,2 191,1
171,1 151,16 231,1 211,1 191,2 171,1 151,17 211,2 191,1 171,2 151,18 211,2 191,1 171,1 151,20 211,2
191,1 171,1 151,21 211,1 191,2 171,1 151,22 211,1 191,1 171,1 151,22 211,1 191,1 171,1 151,20 -171,1
-211,1 -171,1 -211,1 -191,1 -151,1 -211,1 -191,1 -171,1 -151,1 -191,2 -171,2 -151,1 -191,2 -171,2
-151,2 -191,1 -171,3 -151,3 -191,1 -171,3 -151,3 251,1 -171,3 -151,2 271,1 251,1 231,1 211,1 -171,3
291,1 251,2 231,1 211,1 191,1 171,1 -171,2 271,1 251,2 231,1 211,1 191,1 171,1 151,2 291,1 271,1
251,2 231,1 211,2 191,1 171,1 151,3 271,1 251,2 231,2 211,1 191,1 171,2 151,4 251,2 231,2 211,2
191,1 171,1 151,6 251,2 231,2 211,1 191,2 171,1 151,7 251,2 231,1 211,2 191,1 171,1 151,9 251,1
231,2 211,1 191,2 171,1 151,10 251,1 231,2 211,1 191,1 171,2 151,11 231,2 211,2 191,1 171,1 151,13
231,2 211,1 191,2 171,1 151,14 231,2 211,1 191,2 171,1 151,15 231,1 211,2 191,1 171,1 151,17 231,1
211,2 191,1 171,1 151,18 231,1 211,1 191,2 171,1 151,19 231,1 211,1 191,2 171,1 151,20 211,2 191,1
171,1 151,22 211,2 191,1 171,1 151,22 211,1 191,2 171,1 151,21 -171,1 -211,1 -171,1 -211,1 -191,1
-151,1 -211,1 -191,1 -171,1 -151,1 -191,2 -171,2 -151,1 -191,2 -171,2 -151,2 -191,2 -171,2 -151,3
-191,2 -171,2 -151,2 271,1 251,1 -191,1 -171,3 291,1 251,1 231,2 211,1 -191,1 -171,2 271,1 251,1
231,2 211,1 191,1 171,1 291,2 271,1 251,2 231,1 211,1 191,2 171,1 151,1 271,2 251,2 231,1 211,2
191,1 171,1 151,3 271,1 251,2 231,2 211,1 191,2 171,1 151,4 251,2 231,2 211,2 191,1 171,1 151,6
251,2 231,2 211,1 191,2 171,1 151,7 251,1 231,2 211,2 191,1 171,2 151,8 251,1 231,2 211,2 191,1
171,1 151,10 231,3 211,1 191,2 171,1 151,11 231,2 211,2 191,1 171,2 151,12 231,2 211,2 191,1 171,1
151,14 231,2 211,1 191,2 171,1 151,15 231,1 211,2 191,1 171,2 151,16 231,1 211,2 191,1 171,2 151,17
231,1 211,2 191,1 171,1 151,19 231,1 211,1 191,2 171,1 151,20 211,2 191,1 171,2 151,21 211,2 191,1
171,1 151,23 -191,1 -231,1 -171,1 -211,1 -191,1 -171,1 -211,1 -191,1 -171,2 -211,1 -191,3 -151,1
-191,3 -171,2 -151,1 -191,2 -171,3 -151,2 -191,2 -171,2 -151,1 291,1 251,1 231,1 -191,2 -171,2 271,1
251,1 231,2 211,1 -191,2 271,2 251,1 231,2 211,1 191,1 171,1 291,1 271,2 251,1 231,2 211,2 191,1
171,1 151,1 271,1 251,3 231,1 211,2 191,1 171,2 151,2 251,3 231,2 211,1 191,2 171,1 151,4 251,2
231,2 211,2 191,1 171,2 151,5 251,2 231,2 211,1 191,2 171,1 151,7 251,1 231,2 211,2 191,2 171,1
151,8 251,1 231,2 211,2 191,1 171,2 151,9 231,3 211,1 191,2 171,1 151,11 231,2 211,2 191,2 171,1
151,12 231,2 211,2 191,1 171,2 151,13 231,2 211,1 191,2 171,1 151,15 231,1 211,2 191,2 171,1 151,16
231,1 211,2 191,1 171,2 151,17 231,1 211,2 191,1 171,2 151,18 231,1 211,1 191,2 171,1 151,20 211,2
191,2 171,1 151,21 -211,1 -231,1 -191,1 -231,1 -211,1 -171,1 -231,1 -211,1 -191,1 -171,1 -211,2
-191,2 -151,1 -191,4 -171,1 -151,1 -191,3 -171,2 -151,2 -191,3 -171,2 271,1 251,1 231,1 -191,2
-171,1 291,1 271,1 251,1 231,2 211,1 311,1 291,1 271,1 251,2 231,2 211,1 191,2 271,2 251,2 231,2
211,2 191,1 171,1 151,1 271,1 251,3 231,2 211,1 191,2 171,1 151,2 251,3 231,2 211,2 191,1 171,2
151,3 251,2 231,2 211,2 191,2 171,1 151,5 251,2 231,2 211,2 191,1 171,2 151,6 251,1 231,3 211,1
191,2 171,1 151,8 251,1 231,2 211,2 191,2 171,1 151,9 231,3 211,2 191,1 171,2 151,10 231,2 211,2
191,2 171,1 151,12 231,2 211,2 191,2 171,1 151,13 231,2 211,2 191,1 171,2 151,14 231,2 211,1 191,2
171,1 151,16 231,1 211,2 191,2 171,1 151,17 231,1 211,2 191,2 171,1 151,18 231,1 211,2 191,1 171,2
151,19 -211,1 -231,1 -191,1 -231,1 -211,1 -171,1 -231,1 -211,1 -191,1 -171,1 -211,2 -191,2 -151,1
-211,1 -191,3 -171,1 -151,1 -191,4 -171,1 -151,2 -191,3 -171,2 291,1 271,1 251,1 -191,3 311,1 271,2
251,1 231,2 -191,1 311,1 291,1 271,2 251,1 231,2 211,1 191,1 291,1 271,2 251,2 231,2 211,2 191,1
171,1 271,2 251,3 231,1 211,2 191,2 171,1 151,1 271,1 251,3 231,2 211,2 191,1 171,1 151,3 251,3
231,2 211,2 191,2 171,1 151,4 251,3 231,2 211,2 191,1 171,2 151,5 251,2 231,2 211,2 191,2 171,1
151,7 251,2 231,2 211,2 191,1 171,2 151,8 251,1 231,3 211,1 191,2 171,2 151,9 251,1 231,2 211,2
191,2 171,1 151,11 251,1 231,2 211,2 191,1 171,2 151,12 231,3 211,2 191,1 171,2 151,13 231,2 211,2
191,2 171,1 151,15 231,2 211,2 191,2 171,1 151,16 231,2 211,2 191,1 171,2 151,17 231,2 211,2 191,1
171,2 151,18 -231,1 -251,1 -211,1 -231,1 -211,1 -191,1 -231,1 -211,1 -191,1 -171,1 -211,2 -191,2
-171,1 -211,2 -191,2 -171,1 -151,1 -211,1 -191,3 -171,2 -151,1 -211,1 -191,3 -171,1 291,1 271,1
251,1 -191,3 291,1 271,2 251,1 231,2 311,1 291,2 271,1 251,2 231,2 211,2 291,1 271,2 251,2 231,2
211,2 191,1 171,1 271,2 251,3 231,2 211,1 191,2 171,1 151,1 271,1 251,3 231,2 211,2 191,1 171,2
151,2 251,3 231,2 211,2 191,2 171,1 151,4 251,3 231,2 211,2 191,2 171,1 151,5 251,2 231,3 211,1
191,2 171,2 151,6 251,2 231,2 211,2 191,2 171,1 151,8 251,2 231,2 211,2 191,1 171,2 151,9 251,1
231,2 211,2 191,2 171,2 151,10 251,1 231,2 211,2 191,2 171,1 151,12 231,3 211,2 191,1 171,2 151,13
231,3 211,2 191,1 171,2 151,14 231,2 211,2 191,2 171,1 151,16 231,2 211,2 191,2 171,1 151,17 -251,2
-211,1 -231,1 -211,1 -191,1 -231,1 -211,1 -191,2 -211,3 -191,1 -171,1 -211,2 -191,3 -151,1 -211,2
-191,2 -171,2 291,1 -211,1 -191,3 291,2 271,1 251,1 -211,1 -191,1 311,1 291,1 271,2 251,2 231,1
291,2 271,2 251,3 231,1 211,2 271,3 251,3 231,2 211,1 191,2 271,2 251,3 231,2 211,2 191,1 171,2
271,1 251,3 231,2 211,2 191,2 171,1 151,2 251,3 231,3 211,2 191,1 171,2 151,3 251,3 231,2 211,2
191,2 171,1 151,5 251,2 231,3 211,2 191,1 171,2 151,6 251,2 231,2 211,2 191,2 171,2 151,7 251,2
231,2 211,2 191,2 171,1 151,9 251,1 231,3 211,2 191,1 171,2 151,10 251,1 231,2 211,2 191,2 171,2
151,11 251,1 231,2 211,2 191,2 171,1 151,13 231,3 211,2 191,2 171,1 151,14 231,3 211,2 191,1 171,2
151,15 -251,2 -211,1 -231,2 -191,1 -231,2 -211,1 -191,1 -231,1 -211,3 -171,1 -211,3 -191,2 -171,1
-211,2 -191,3 311,1 291,1 -211,2 -191,1 311,1 291,1 271,2 251,1 331,1 311,1 291,2 271,2 251,2 231,1
291,2 271,2 251,3 231,2 211,1 271,3 251,3 231,2 211,1 191,2 271,2 251,3 231,2 211,2 191,2 171,1
271,1 251,3 231,2 211,2 191,2 171,2 151,1 251,3 231,3 211,2 191,2 171,1 151,3 251,3 231,2 211,2
191,2 171,2 151,4 251,3 231,2 211,2 191,2 171,1 151,6 251,2 231,3 211,2 191,1 171,2 151,7 251,2
231,2 211,2 191,2 171,2 151,8 251,1 231,3 211,2 191,2 171,1 151,10 251,1 231,3 211,2 191,1 171,2
151,11 251,1 231,2 211,2 191,2 171,2 151,12 231,3 211,2 191,2 171,2 151,13 -251,2 -211,1 -251,1
-231,1 -191,1 -231,2 -211,1 -191,1 -231,2 -211,2 -171,1 -231,1 -211,2 -191,2 -171,1 -211,3 -191,2
-171,1 311,1 -211,2 -191,2 311,1 291,2 271,1 -211,2 311,1 291,2 271,2 251,2 311,2 291,2 271,2 251,2
231,2 291,2 271,3 251,2 231,2 211,2 291,1 271,3 251,2 231,2 211,2 191,2 271,3 251,3 231,2 211,2
191,1 171,2 271,2 251,3 231,2 211,2 191,2 171,1 151,2 271,1 251,3 231,3 211,2 191,1 171,2 151,3
251,4 231,2 211,2 191,2 171,1 151,5 251,3 231,3 211,2 191,1 171,2 151,6 251,3 231,2 211,2 191,2
171,2 151,7 251,3 231,2 211,2 191,2 171,1 151,9 251,2 231,3 211,2 191,1 171,2 151,10 251,2 231,2
211,2 191,2 171,2 151,11 251,2 231,2 211,2 191,2 171,2 151,12 -271,2 -231,1 -251,1 -231,1 -211,1
-251,1 -231,1 -211,1 -191,1 -231,2 -211,2 -191,1 -231,1 -211,3 -191,1 -171,1 -211,4 -191,1 -171,1
311,1 -211,3 331,1 311,1 291,1 271,2 331,2 311,1 291,2 271,2 251,2 311,1 291,2 271,3 251,2 231,2
291,2 271,3 251,2 231,2 211,2 271,4 251,2 231,3 211,1 191,2 271,3 251,3 231,2 211,2 191,1 171,2
271,2 251,3 231,2 211,2 191,2 171,2 151,1 271,1 251,4 231,2 211,2 191,2 171,1 151,3 271,1 251,3
231,2 211,2 191,2 171,2 151,4 251,4 231,2 211,2 191,2 171,2 151,5 251,3 231,3 211,2 191,2 171,1
151,7 251,3 231,2 211,2 191,2 171,2 151,8 251,3 231,2 211,2 191,2 171,2 151,9 251,2 231,3 211,2
191,2 171,1 151,11 -271,2 -231,1 -251,1 -231,1 -211,1 -251,1 -231,1 -211,2 -231,2 -211,2 -191,1
-231,2 -211,2 -191,1 -171,1 -231,1 -211,3 -191,1 331,1 311,1 -211,3 311,2 291,1 271,2 331,1 311,2
291,2 271,2 251,2 311,1 291,2 271,3 251,2 231,2 291,2 271,3 251,3 231,2 211,1 271,4 251,3 231,2
211,2 191,1 271,3 251,3 231,2 211,2 191,2 171,1 271,2 251,3 231,3 211,2 191,1 171,2 151,1 271,2
251,3 231,2 211,2 191,2 171,2 151,2 271,1 251,3 231,3 211,2 191,2 171,1 151,4 251,4 231,2 211,2
191,2 171,2 151,5 251,3 231,3 211,2 191,2 171,2 151,6 251,3 231,3 211,2 191,2 171,1 151,8 251,3
231,2 211,2 191,2 171,2 151,9 251,3 231,2 211,2 191,2 171,2 151,10 -291,1 -271,1 -231,1 -251,2
-211,1 -251,1 -231,2 -211,1 -251,1 -231,2 -211,1 -191,1 -231,3 -211,2 -191,1 -231,2 -211,3 311,1
291,1 -231,1 -211,1 331,1 311,2 291,2 271,1 311,3 291,2 271,2 251,2 311,1 291,3 271,2 251,3 231,1
291,2 271,3 251,3 231,2 211,1 291,1 271,3 251,3 231,2 211,2 191,1 271,3 251,3 231,3 211,2 191,2
271,2 251,4 231,2 211,2 191,2 171,2 271,2 251,3 231,3 211,2 191,1 171,2 151,2 271,1 251,4 231,2
211,2 191,2 171,2 151,3 271,1 251,3 231,3 211,2 191,2 171,2 151,4 251,4 231,2 211,2 191,2 171,2
151,6 251,3 231,3 211,2 191,2 171,2 151,7 251,3 231,3 211,2 191,2 171,2 151,8 -291,1 -271,1 -251,1
-271,1 -251,1 -231,1 -251,2 -231,1 -211,1 -251,1 -231,3 -191,1 -231,3 -211,2 -191,1 -231,2 -211,3
-191,1 331,1 -231,2 -211,1 351,1 331,1 311,1 291,2 351,1 331,2 311,2 291,2 271,2 311,3 291,3 271,2
251,2 311,1 291,3 271,3 251,2 231,2 291,3 271,3 251,3 231,2 211,1 291,2 271,3 251,3 231,2 211,2
191,1 291,1 271,4 251,2 231,3 211,1 191,2 171,1 271,4 251,3 231,2 211,2 191,2 171,1 151,1 271,3
251,3 231,2 211,2 191,2 171,2 151,2 271,3 251,3 231,2 211,2 191,2 171,2 151,3 271,2 251,3 231,3
211,2 191,2 171,1 151,5 271,2 251,3 231,2 211,2 191,2 171,2 151,6 271,2 251,3 231,2 211,2 191,2
171,2 151,7 -291,2 -251,1 -271,1 -251,1 -231,1 -271,1 -251,1 -231,1 -211,1 -251,2 -231,2 -211,1
-251,1 -231,3 -211,1 -191,1 -231,3 -211,2 351,1 331,1 -231,2 371,1 331,2 311,1 291,2 331,3 311,2
291,2 271,2 311,3 291,3 271,2 251,2 311,1 291,4 271,2 251,3 231,1 291,3 271,3 251,3 231,2 211,1
291,2 271,4 251,2 231,2 211,3 291,1 271,4 251,3 231,2 211,2 191,2 271,4 251,3 231,2 211,2 191,2
171,2 271,4 251,2 231,3 211,2 191,2 171,2 151,1 271,3 251,3 231,2 211,2 191,3 171,1 151,3 271,3
251,3 231,2 211,2 191,2 171,2 151,4 271,2 251,3 231,3 211,2 191,2 171,2 151,5 271,2 251,3 231,2
211,2 191,3 171,1 151,7 -311,1 -291,1 -251,1 -271,1 -251,1 -231,1 -271,1 -251,1 -231,2 -251,2 -231,2
-211,1 -251,2 -231,2 -211,1 -191,1 -251,1 -231,3 -211,1 351,1 331,1 -231,2 351,1 331,2 311,2 291,1
331,3 311,2 291,2 271,2 311,3 291,3 271,3 251,1 311,2 291,3 271,3 251,2 231,1 291,4 271,3 251,2
231,3 291,3 271,3 251,3 231,2 211,2 291,2 271,3 251,3 231,2 211,3 191,1 271,5 251,2 231,3 211,2
191,2 171,1 271,4 251,3 231,2 211,2 191,2 171,2 151,1 271,3 251,3 231,3 211,2 191,2 171,2 151,2
271,3 251,3 231,2 211,3 191,2 171,1 151,4 271,3 251,3 231,2 211,2 191,2 171,2 151,5 -311,1 -291,1
-271,3 -251,1 -271,1 -251,2 -231,1 -271,1 -251,2 -231,1 -211,1 -251,2 -231,3 -211,1 -251,2 -231,2
351,1 331,2 371,2 351,1 331,2 311,2 291,1 331,3 311,2 291,3 271,1 311,3 291,4 271,2 251,1 311,2
291,3 271,3 251,3 291,4 271,3 251,3 231,2 291,3 271,3 251,3 231,2 211,2 291,2 271,4 251,3 231,2
211,2 191,1 291,1 271,4 251,3 231,2 211,3 191,1 171,1 271,4 251,3 231,3 211,2 191,2 171,2 271,4
251,3 231,2 211,3 191,1 171,2 151,2 271,3 251,3 231,3 211,2 191,2 171,2 151,3 271,3 251,3 231,3
211,2 191,2 171,2 151,4 -311,1 -291,1 -271,1 -291,1 -271,1 -251,1 -271,2 -251,1 -231,1 -271,1 -251,2
-231,1 -211,1 -251,3 -231,2 -211,1 -251,2 -231,2 -211,2 351,1 -251,2 -231,1 371,1 351,1 331,2 311,1
371,1 351,2 331,2 311,2 291,2 331,3 311,3 291,3 271,1 331,1 311,3 291,3 271,3 251,1 311,3 291,3
271,3 251,3 311,2 291,3 271,3 251,3 231,2 291,4 271,4 251,2 231,3 211,1 291,4 271,3 251,3 231,2
211,2 191,1 291,3 271,3 251,3 231,2 211,2 191,2 171,1 291,2 271,4 251,2 231,3 211,2 191,2 171,1
151,1 291,2 271,3 251,3 231,2 211,3 191,1 171,2 151,2 291,1 271,4 251,3 231,2 211,2 191,2 171,2
151,3 -331,1 -311,1 -271,1 -291,1 -271,1 -251,1 -291,1 -271,1 -251,1 -231,1 -271,2 -251,2 -231,1
-271,1 -251,2 -231,2 -211,1 -251,3 -231,2 371,1 351,1 -251,2 391,1 371,1 351,1 331,2 311,1 351,3
331,2 311,3 291,1 331,3 311,3 291,3 271,1 331,1 311,4 291,3 271,3 311,3 291,4 271,3 251,2 311,2
291,4 271,3 251,2 231,2 311,1 291,4 271,3 251,3 231,2 211,1 291,4 271,3 251,3 231,2 211,2 191,1
291,3 271,4 251,2 231,3 211,2 191,2 291,3 271,3 251,3 231,2 211,2 191,2 171,2 291,2 271,4 251,2
231,3 211,2 191,2 171,2 151,1 -331,1 -311,1 -291,2 -271,1 -251,1 -291,1 -271,1 -251,2 -271,2 -251,2
-231,1 -271,2 -251,2 -231,1 -211,1 -271,1 -251,3 -231,1 371,1 351,1 -251,2 371,1 351,2 331,2 311,1
351,3 331,2 311,3 291,1 331,4 311,3 291,2 271,1 331,2 311,3 291,3 271,3 311,4 291,3 271,3 251,2
311,2 291,4 271,3 251,3 231,1 311,1 291,4 271,4 251,2 231,2 211,1 291,4 271,4 251,2 231,3 211,2
291,4 271,3 251,3 231,2 211,2 191,2 291,3 271,4 251,2 231,3 211,2 191,2 171,1 291,3 271,3 251,3
231,2 211,3 191,1 171,2 151,1 -331,1 -311,1 -291,3 -271,1 -291,1 -271,2 -251,1 -271,2 -251,2 -231,1
-271,2 -251,2 -231,2 -271,1 -251,3 391,1 371,1 351,1 391,1 371,2 351,2 331,2 311,1 351,3 331,3 311,2
291,1 331,4 311,3 291,3 331,2 311,3 291,4 271,2 311,4 291,4 271,3 251,1 311,3 291,4 271,3 251,3
311,2 291,4 271,3 251,3 231,2 291,5 271,3 251,3 231,2 211,2 291,4 271,4 251,2 231,3 211,2 191,1
291,4 271,3 251,3 231,2 211,2 191,2 171,1 291,3 271,4 251,2 231,3 211,2 191,2 171,2 -331,1 -311,1
-291,3 -271,1 -291,1 -271,2 -251,1 -291,1 -271,2 -251,1 -231,1 -271,2 -251,2 -231,2 -271,2 -251,2
-231,2 391,1 -271,1 -251,3 371,2 351,2 391,1 371,2 351,3 331,2 311,1 351,4 331,2 311,3 291,1 351,1
331,4 311,3 291,3 331,3 311,4 291,3 271,2 331,2 311,4 291,3 271,3 251,1 311,4 291,4 271,3 251,2
231,1 311,3 291,4 271,3 251,3 231,2 311,3 291,3 271,4 251,2 231,2 211,2 311,2 291,4 271,3 251,3
231,2 211,2 191,1 311,1 291,4 271,3 251,3 231,2 211,2 191,2 171,1 -321,1 -385,1 -321,1 -385,1 -321,1
-289,1 -321,2 -289,2 -321,2 -289,2 -257,1 -289,4 -257,2 -289,4 -257,3 -289,4 -257,3 385,1 -289,3
-257,1 385,2 321,2 289,1 385,3 321,4 289,3 321,5 289,4 257,2 321,3 289,5 257,4 321,1 289,6 257,4
225,2 289,5 257,6 225,3 -385,2 -321,1 -385,1 -321,2 -385,1 -321,1 -289,2 -321,2 -289,2 -257,1 -321,2
-289,3 -257,1 -289,5 -257,2 -289,4 -257,3 385,1 -289,4 385,2 321,3 385,4 321,3 289,3 385,1 321,4
289,5 257,1 321,4 289,5 257,3 321,2 289,5 257,5 225,1 289,6 257,5 225,3 -385,4 -321,2 -385,1 -321,2
-289,1 -321,3 -289,2 -321,2 -289,3 -257,1 -321,1 -289,4 -257,2 -289,5 -257,2 385,1 -289,4 385,3
321,2 385,4 321,4 289,2 385,2 321,4 289,5 321,5 289,4 257,3 321,3 289,5 257,5 321,1 289,6 257,5
225,2 -385,5 -321,1 -385,1 -321,2 -289,1 -321,3 -289,2 -321,3 -289,2 -257,1 -321,2 -289,4 -257,1
-321,1 -289,5 -257,1 385,1 -289,4 385,3 321,2 385,5 321,4 289,1 385,2 321,5 289,4 321,5 289,5 257,2
321,4 289,5 257,4 -385,5 -321,1 -385,2 -321,2 -385,1 -321,3 -289,1 -321,4 -289,2 -321,3 -289,3
-257,1 -321,2 -289,4 -257,1 385,1 -321,1 -289,3 385,4 321,1 385,5 321,4 289,1 385,3 321,5 289,3
385,1 321,5 289,5 257,1 321,4 289,6 257,3 -385,5 -321,1 -385,2 -321,2 -385,2 -321,2 -289,1 -321,4
-289,2 -321,4 -289,2 -257,1 -321,3 -289,4 385,1 -321,2 -289,2 385,4 321,1 385,6 321,4 385,4 321,4
289,3 385,2 321,5 289,5 321,5 289,6 257,2 -385,8 -321,2 -385,2 -321,2 -289,1 -385,1 -321,3 -289,2
-321,4 -289,3 -321,4 -289,3 385,1 -321,3 -289,1 385,12 321,3 385,4 321,5 289,2 385,2 321,6 289,4
321,6 289,5 257,2 -417,1 -385,8 -321,1 -385,2 -321,3 -385,2 -321,3 -289,1 -321,5 -289,2 -321,4
-289,3 385,1 -321,4 385,12 321,3 385,5 321,5 289,1 385,3 321,5 289,4 385,1 321,6 289,6 -417,2 -385,7
-321,1 -385,3 -321,2 -385,3 -321,2 -289,1 -385,1 -321,4 -289,2 -321,5 -289,2 385,1 -321,4 385,5
417,1 385,7 321,2 385,6 321,5 385,4 321,5 289,3 -417,2 -385,7 -321,1 -385,3 -321,2 -385,3 -321,2
-289,1 -385,2 -321,4 -289,1 -385,1 -321,5 -289,1 385,1 -321,4 417,1 385,4 417,1 385,8 321,1 385,7
321,4 385,5 321,5 289,2 -417,2 -385,1 -417,1 -385,10 -321,1 -385,3 -321,3 -385,3 -321,3 -289,1
-385,2 -321,4 -289,1 417,1 -321,4 417,1 385,4 417,2 385,7 321,1 385,7 321,4 385,6 321,5 289,1 -417,2
-385,1 -417,1 -385,10 -321,1 -385,4 -321,2 -385,4 -321,2 -289,1 -385,3 -321,4 417,1 -385,2 -321,2
417,1 385,4 417,2 385,16 321,3 385,6 321,6 -417,2 -385,1 -417,1 -385,2 -417,1 -385,7 -321,1 -385,4
-321,2 -385,4 -321,3 -385,3 -321,4 417,1 -385,2 -321,2 417,2 385,3 417,3 385,16 321,2 385,7 321,5
-481,1 -417,3 -385,2 -417,1 -385,13 -321,1 -385,4 -321,3 -385,4 -321,3 417,1 -385,3 481,1 417,2
385,3 417,3 385,16 321,2 385,8 321,4 -481,2 -417,3 -385,1 -417,1 -385,13 -321,1 -385,5 -321,2 -385,5
-321,2 417,1 -385,3 481,1 417,3 385,2 417,4 385,6 417,1 385,9 321,1 385,9 321,3 -481,2 -417,1 -481,1
-417,1 -385,1 -417,2 -385,2 -417,1 -385,16 -321,1 -385,5 -321,2 481,1 -385,3 481,2 417,2 385,2 481,1
417,4 385,5 417,2 385,19 321,2 -481,2 -417,1 -481,1 -417,1 -385,1 -481,1 -417,1 -385,2 -417,2
-385,15 -321,1 -385,6 -321,1 481,1 -385,3 481,2 417,3 385,1 481,2 417,4 385,4 417,3 385,19 321,1
-481,2 -417,1 -481,1 -417,2 -481,1 -417,1 -385,2 -417,2 -385,3 -417,1 -385,11 -321,1 -385,7 481,1
-385,3 481,3 417,3 481,3 417,3 385,4 417,4 385,7 417,1 385,11 -481,4 -417,2 -481,1 -417,2 -385,1
-417,3 -385,2 -417,2 -385,18 481,1 -385,3 481,3 417,3 481,3 417,4 385,3 417,5 385,6 -481,5 -417,1
-481,1 -417,2 -385,1 -417,3 -385,2 -417,3 -385,3 -417,1 -385,13 481,1 -385,3 481,4 417,2 481,4 417,4
385,2 417,5 385,6 -281,12 -1,90 1,1 -1,11 1,3 -1,10 1,5 -1,9 1,7 -1,8 1,9 -1,8 1,10 -1,7 1,12 -1,6
1,14 -1,6 1,15 -1,5 1,17 -1,5 1,18 -1,5 1,19 -1,4 1,18 -1,4 1,16 -1,4 1,14 -1,3 1,14 -1,4 1,10 -1,4
1,9 -1,3 1,9 -1,3 1,7 -1,2 1,7 -1,3 1,6 -1,2 1,6 -1,2 1,5 -1,2 1,4 -1,2 1,4 -1,2 1,3 -1,1 1,4 -1,1
1,3 -1,1 1,3 -1,1 1,2 -1,1 1,2 -1,1 1,2 -1,1 1,1 -1,1 1,7 -137,21 -149,1 -137,6 -173,1 -137,61 161,1
-137,11 185,1 137,2 -137,10 209,1 137,4 -161,1 -137,8 245,1 137,6 -149,1 -137,8 137,8 -137,8 161,1
137,9 -137,7 221,1 137,11 -137,6 305,1 137,13 -161,1 -137,5 209,1 137,14 -173,1 -137,4 293,1 137,16
-197,1 -137,4 209,1 137,17 -209,1 -137,3 317,1 149,1 137,18 -245,1 -173,1 -137,2 257,1 137,18 -269,1
-185,1 -137,2 197,1 137,17 -305,1 -209,1 -137,2 161,1 137,15 -305,1 -221,1 -137,1 293,1 137,14
-209,1 -137,3 209,1 137,11 -293,1 -209,1 -137,2 209,1 137,9 -269,1 -161,1 -137,1 293,1 137,9 -221,1
-137,2 209,1 137,8 -197,1 -137,1 305,1 137,8 -293,1 -185,1 -137,1 173,1 137,6 -269,1 -149,1 281,1
137,6 -233,1 -137,1 221,1 137,5 -209,1 -137,1 149,1 137,5 -305,1 -173,1 209,1 137,4 -281,1 -137,1
149,1 137,4 -257,1 281,1 137,4 -233,1 233,1 137,3 -305,1 281,1 137,3 -281,1 221,1 137,3 -245,1 173,1
137,2 -221,1 137,3 -281,1 161,1 137,1 -257,1 137,2 269,1 137,2 221,1 137,1 233,1 137,1 185,1 137,1
-137,21 -161,1 -137,6 -173,1 -149,1 -137,60 173,1 -137,11 185,1 137,2 -137,10 197,1 137,4 -173,1
-137,8 209,1 137,6 -161,1 -149,1 -137,6 233,1 149,1 137,7 -161,1 -149,1 -137,5 257,1 173,1 137,9
-161,1 -137,5 281,1 197,1 137,11 -161,1 -137,4 317,1 245,1 149,1 137,12 -173,1 -137,4 281,1 197,1
137,14 -173,1 -149,1 -137,2 317,1 233,1 149,1 137,15 -185,1 -149,1 -137,2 281,1 197,1 137,17 -197,1
-161,1 -137,1 317,1 245,1 161,1 137,18 -209,1 -173,1 -137,1 305,1 221,1 137,19 -221,1 -185,1 -137,1
281,1 185,1 137,17 -245,1 -197,1 -137,1 257,1 173,1 137,16 -245,1 -197,1 317,1 233,1 149,1 137,14
-197,1 -161,1 -137,1 269,1 197,1 137,11 -233,1 -197,1 -137,1 281,1 197,1 137,10 -221,1 -173,1 317,1
233,1 149,1 137,9 -197,1 -149,1 281,1 197,1 137,9 -185,1 317,1 245,1 161,1 137,8 -233,1 -185,1 257,1
173,1 137,7 -221,1 317,1 233,1 137,7 -209,1 293,1 197,1 137,6 -197,1 257,1 161,1 137,5 -245,1 293,1
197,1 137,5 -233,1 257,1 161,1 137,4 -221,1 233,1 137,5 305,1 209,1 137,4 -245,1 233,1 137,4 305,1
197,1 137,3 281,1 173,1 137,3 257,1 149,1 137,2 269,1 173,1 137,2 257,1 137,3 221,1 137,2 197,1
137,2 209,1 137,2 -137,15 -149,1 -137,5 -173,1 -149,1 -137,5 -185,1 -161,1 -137,60 173,1 -137,10
257,1 185,1 137,2 -137,9 257,1 197,1 137,4 -173,1 -137,7 269,1 209,1 149,1 137,5 -173,1 -161,1
-137,5 269,1 221,1 161,1 137,7 -161,1 -149,1 -137,4 281,1 233,1 173,1 137,9 -161,1 -149,1 -137,3
305,1 257,1 197,1 137,11 -161,1 -149,1 -137,3 269,1 221,1 161,1 137,12 -173,1 -149,1 -137,2 293,1
245,1 197,1 137,14 -173,1 -149,1 -137,1 317,1 269,1 221,1 161,1 137,15 -185,1 -161,1 -137,1 293,1
245,1 197,1 137,17 -197,1 -161,1 -137,1 281,1 233,1 173,1 137,18 -197,1 -173,1 305,1 257,1 209,1
149,1 137,19 -209,1 -185,1 293,1 245,1 185,1 137,18 -221,1 -185,1 281,1 233,1 173,1 137,17 -221,1
-185,1 281,1 221,1 161,1 137,15 -185,1 -161,1 293,1 245,1 185,1 137,12 -221,1 -185,1 305,1 257,1
197,1 137,11 -209,1 -173,1 269,1 221,1 161,1 137,10 -197,1 293,1 245,1 197,1 137,10 -185,1 281,1
221,1 161,1 137,8 -221,1 293,1 233,1 185,1 137,8 -209,1 269,1 221,1 149,1 137,7 305,1 257,1 197,1
137,7 293,1 233,1 173,1 137,6 317,1 257,1 197,1 137,6 293,1 233,1 173,1 137,5 281,1 221,1 149,1
137,4 257,1 197,1 137,5 281,1 221,1 149,1 137,3 269,1 197,1 137,4 245,1 185,1 137,3 233,1 161,1
137,3 245,1 173,1 137,3 233,1 161,1 137,2 -137,10 -149,1 -137,4 -173,1 -149,1 -137,4 -185,1 -149,1
-137,5 -185,1 -161,1 -137,59 233,1 185,1 -137,10 233,1 185,1 149,1 137,1 -137,9 233,1 197,1 149,1
137,3 -173,1 -137,6 293,1 245,1 197,1 161,1 137,5 -173,1 -161,1 -137,4 293,1 257,1 209,1 173,1 137,7
-173,1 -161,1 -137,3 305,1 269,1 221,1 185,1 137,9 -173,1 -149,1 -137,2 305,1 281,1 245,1 197,1
149,1 137,10 -173,1 -149,1 -137,1 317,1 293,1 257,1 221,1 173,1 137,12 -173,1 -161,1 -137,1 305,1
269,1 233,1 197,1 149,1 137,13 -185,1 -161,1 317,1 293,1 257,1 209,1 173,1 137,15 -185,1 -161,1
305,1 269,1 233,1 197,1 149,1 137,16 -185,1 -161,1 293,1 257,1 221,1 173,1 137,18 -197,1 317,1 281,1
245,1 209,1 161,1 137,19 -209,1 305,1 269,1 233,1 185,1 149,1 137,18 -209,1 305,1 269,1 221,1 185,1
137,18 317,1 293,1 257,1 209,1 173,1 137,16 -185,1 305,1 269,1 233,1 197,1 149,1 137,12 -209,1 317,1
269,1 233,1 197,1 149,1 137,11 -197,1 293,1 257,1 209,1 173,1 137,11 305,1 269,1 233,1 197,1 149,1
137,9 293,1 257,1 221,1 173,1 137,9 305,1 269,1 233,1 185,1 137,8 293,1 257,1 209,1 161,1 137,8
281,1 245,1 197,1 149,1 137,7 269,1 221,1 173,1 137,7 281,1 245,1 197,1 137,6 269,1 221,1 173,1
137,6 257,1 209,1 161,1 137,5 245,1 197,1 149,1 137,4 257,1 209,1 161,1 137,4 245,1 197,1 137,5
233,1 185,1 137,4 221,1 173,1 137,4 233,1 185,1 137,3 -137,10 -173,1 -149,1 -137,3 -185,1 -161,1
-137,4 -197,1 -161,1 -137,5 -185,1 -173,1 -149,1 -137,58 233,1 185,1 -137,9 281,1 221,1 185,1 161,1
137,1 -149,1 -137,7 269,1 233,1 197,1 161,1 137,3 -185,1 -137,5 317,1 269,1 233,1 209,1 173,1 137,5
-173,2 -137,3 305,1 269,1 245,1 209,1 173,1 137,7 -173,1 -161,1 -149,1 -137,1 305,1 281,1 257,1
221,1 185,1 149,1 137,8 -173,1 -161,1 -149,1 317,1 293,1 257,1 233,1 197,1 161,1 137,10 -173,1
-161,1 317,1 305,1 269,1 245,1 209,1 185,1 149,1 137,11 -185,1 -161,1 305,1 281,1 257,1 233,1 197,1
161,1 137,13 -185,1 317,1 293,1 269,1 245,1 209,1 185,1 149,1 137,14 -185,1 305,1 281,1 257,1 233,1
197,1 161,1 137,16 317,1 305,1 281,1 245,1 221,1 185,1 149,1 137,17 317,1 293,1 269,1 233,1 209,1
173,1 137,19 305,1 293,1 257,1 233,1 197,1 161,1 137,19 305,1 281,1 257,1 221,1 185,1 149,1 137,18
305,1 281,1 245,1 209,1 173,1 137,17 305,1 281,1 257,1 233,1 197,1 161,1 137,13 317,1 293,1 257,1
233,1 197,1 161,1 137,12 305,1 281,1 245,1 209,1 185,1 137,12 293,1 257,1 233,1 197,1 161,1 137,10
281,1 245,1 209,1 185,1 149,1 137,9 293,1 257,1 221,1 185,1 149,1 137,8 281,1 245,1 209,1 173,1
137,8 269,1 233,1 197,1 161,1 137,7 257,1 221,1 185,1 149,1 137,7 269,1 233,1 197,1 161,1 137,6
257,1 221,1 185,1 137,6 245,1 209,1 173,1 137,6 233,1 197,1 161,1 137,5 245,1 209,1 173,1 137,5
245,1 197,1 161,1 137,4 233,1 185,1 149,1 137,4 -137,3 -149,1 -137,2 -161,1 -137,3 -185,1 -149,1
-137,3 -185,1 -161,1 -137,4 -197,1 -173,1 -149,1 -137,4 -185,1 -173,1 -149,1 -137,35 -149,1 -137,11
-149,2 -137,8 269,1 221,1 197,1 -149,1 -137,7 305,1 257,1 221,1 197,1 173,1 137,1 -149,1 -137,6
293,1 257,1 233,1 197,1 173,1 149,1 137,2 -185,1 -137,4 317,1 281,1 257,1 233,1 209,1 173,1 137,5
-185,1 -173,1 -137,2 305,1 293,1 269,1 245,1 209,1 185,1 149,1 137,6 -173,2 -161,1 317,1 293,1 269,1
245,1 221,1 197,1 161,1 137,8 -185,1 -173,1 317,1 293,1 281,1 257,1 233,1 197,1 173,1 137,10 -173,1
317,1 305,1 281,1 269,1 245,1 209,1 185,1 161,1 137,11 -185,1 317,1 293,1 269,1 245,1 221,1 197,1
173,1 137,13 317,1 305,1 281,1 269,1 233,1 209,1 185,1 149,1 137,14 305,1 293,1 269,1 257,1 233,1
197,1 173,1 137,16 305,1 281,1 269,1 245,1 221,1 185,1 161,1 137,17 293,1 281,1 257,1 233,1 209,1
173,1 149,1 137,18 293,1 281,1 257,1 221,1 197,1 173,1 137,20 293,1 269,1 245,1 221,1 197,1 161,1
137,19 281,1 269,1 245,1 209,1 185,1 149,1 137,17 293,1 269,1 245,1 221,1 197,1 173,1 137,15 293,1
281,1 257,1 233,1 197,1 173,1 137,13 293,1 269,1 245,1 209,1 185,1 149,1 137,12 269,1 257,1 221,1
197,1 173,1 137,11 269,1 245,1 209,1 185,1 149,1 137,10 281,1 245,1 221,1 197,1 161,1 137,9 269,1
245,1 209,1 185,1 149,1 137,8 257,1 233,1 197,1 173,1 137,8 245,1 221,1 185,1 161,1 137,7 257,1
233,1 197,1 161,1 137,7 257,1 221,1 185,1 149,1 137,6 245,1 209,1 173,1 149,1 137,6 233,1 209,1
173,1 137,6 245,1 209,1 173,1 137,6 233,1 197,1 161,1 137,5 -137,3 -161,1 -137,2 -173,1 -149,1
-137,2 -185,1 -161,1 -137,3 -185,1 -173,1 -149,1 -137,3 -197,1 -173,1 -149,1 -137,4 -185,1 -173,1
-149,1 -137,24 -149,1 -137,10 -161,1 -149,1 -137,9 269,1 -161,1 -149,1 -137,7 293,1 257,1 221,1
197,1 -161,1 -149,1 -137,5 317,1 281,1 245,1 221,1 197,1 173,1 149,1 -161,1 -149,1 -137,4 305,1
269,1 245,1 221,1 197,1 173,1 149,1 137,2 -185,1 -149,1 -137,2 317,1 293,1 269,1 257,1 233,1 209,1
185,1 149,1 137,4 -185,1 -173,1 -137,1 317,1 293,1 281,1 257,1 233,1 209,1 185,1 161,1 137,6 -185,1
-173,1 317,1 293,1 281,1 269,1 245,1 221,1 197,1 173,1 137,8 -185,1 317,1 305,1 281,1 269,1 245,1
233,1 209,1 185,1 149,1 137,9 317,1 305,1 293,1 269,1 257,1 233,1 209,1 185,1 161,1 137,11 305,1
293,1 281,1 269,1 245,1 221,1 197,1 173,1 149,1 137,12 305,1 293,1 269,1 257,1 233,1 209,1 185,1
161,1 137,14 293,1 281,1 269,1 245,1 221,1 197,1 173,1 149,1 137,15 293,1 281,1 257,1 233,1 221,1
197,1 173,1 137,17 281,1 269,1 257,1 233,1 209,1 185,1 161,1 137,18 281,1 269,1 245,1 221,1 197,1
173,1 149,1 137,19 281,1 257,1 245,1 221,1 197,1 173,1 137,20 281,1 257,1 233,1 209,1 185,1 161,1
137,18 281,1 269,1 245,1 221,1 197,1 173,1 149,1 137,15 293,1 269,1 245,1 221,1 197,1 173,1 149,1
137,13 281,1 257,1 233,1 209,1 185,1 161,1 137,13 269,1 245,1 221,1 197,1 173,1 149,1 137,11 257,1
233,1 209,1 185,1 161,1 137,11 269,1 245,1 221,1 197,1 173,1 137,10 257,1 233,1 209,1 185,1 161,1
137,9 245,1 233,1 197,1 173,1 149,1 137,8 245,1 221,1 197,1 161,1 137,8 257,1 233,1 197,1 173,1
137,8 245,1 221,1 197,1 161,1 137,7 233,1 209,1 185,1 149,1 137,6 233,1 209,1 173,1 149,1 137,6
245,1 209,1 185,1 149,1 137,5 -137,3 -173,1 -137,2 -173,1 -149,1 -137,2 -185,1 -161,1 -137,3 -185,1
-173,1 -149,1 -137,3 -185,1 -173,1 -149,1 -137,4 -185,1 -173,1 -161,1 -137,24 -149,1 -137,10 -161,1
-149,1 -137,8 305,1 257,1 -161,1 -149,1 -137,6 305,1 269,1 245,1 221,1 197,1 -161,1 -149,2 -137,3
317,1 293,1 269,1 245,1 221,1 197,1 185,1 161,1 -161,1 -149,2 -137,1 317,1 305,1 281,1 269,1 245,1
221,1 209,1 173,1 161,1 137,2 -185,1 -149,1 -137,1 317,1 293,1 281,1 269,1 245,1 233,1 209,1 185,1
161,1 137,4 -185,1 317,1 305,1 293,1 281,1 269,1 257,1 233,1 209,1 185,1 161,1 137,6 317,1 305,2
293,1 269,1 257,1 233,1 221,1 197,1 173,1 149,1 137,7 305,2 293,1 281,1 257,1 245,1 221,1 209,1
185,1 161,1 137,9 305,1 293,1 281,1 269,1 257,1 233,1 209,1 197,1 173,1 149,1 137,10 293,2 269,1
257,1 245,1 221,1 197,1 185,1 161,1 137,12 293,1 281,1 269,1 245,1 233,1 209,1 197,1 173,1 149,1
137,13 281,1 269,1 257,1 245,1 221,1 209,1 185,1 161,1 137,15 281,1 269,1 257,1 233,1 221,1 197,1
173,1 149,1 137,16 281,1 269,1 245,1 233,1 209,1 185,1 161,1 137,18 269,1 257,1 245,1 221,1 197,1
185,1 161,1 137,19 269,1 257,1 233,1 221,1 197,1 173,1 149,1 137,20 269,1 257,1 233,1 209,1 197,1
161,1 137,19 269,1 257,1 245,1 221,1 197,1 185,1 161,1 137,16 281,1 257,1 245,1 221,1 209,1 185,1
161,1 137,14 269,1 257,1 233,1 209,1 197,1 173,1 149,1 137,13 257,1 245,1 221,1 197,1 185,1 161,1
137,12 257,1 233,1 209,1 197,1 173,1 149,1 137,11 257,1 245,1 221,1 197,1 173,1 149,1 137,10 257,1
233,1 209,1 185,1 161,1 137,10 245,1 221,1 209,1 185,1 161,1 137,9 245,1 221,1 197,1 173,1 149,1
137,8 245,1 221,1 197,1 173,1 149,1 137,8 245,1 221,1 197,1 173,1 137,8 233,1 209,1 185,1 161,1
137,7 -137,3 -185,1 -137,2 -185,1 -161,1 -137,2 -185,1 -173,1 -137,3 -185,1 -173,1 -149,1 -137,3
-185,1 -173,1 -161,1 -137,4 -185,1 -173,1 -161,1 -137,5 -149,1 -137,8 -149,1 -137,9 -161,1 -137,10
-161,1 -149,1 -137,7 317,1 281,1 257,1 -161,2 -149,1 -137,4 317,1 293,1 269,1 245,1 221,1 197,1
-161,2 -149,1 -137,2 317,1 293,1 281,1 257,1 245,1 221,1 197,1 185,1 161,1 -161,2 -149,1 317,1 305,1
293,1 281,1 257,1 245,1 221,1 209,1 185,1 173,1 149,1 137,1 -185,1 317,2 305,1 293,1 281,1 257,1
245,1 233,1 209,1 185,1 173,1 149,1 137,3 317,1 305,2 293,1 281,1 269,1 245,1 233,1 209,1 197,1
173,1 149,1 137,5 305,2 293,1 281,1 269,1 257,1 233,1 221,1 197,1 185,1 161,1 137,7 305,1 293,1
281,1 269,1 257,1 245,1 221,1 209,1 185,1 161,1 149,1 137,8 293,1 281,2 257,1 245,1 233,1 221,1
197,1 173,1 149,1 137,10 293,1 281,1 269,1 257,1 245,1 221,1 209,1 185,1 161,1 137,12 281,2 257,1
245,1 233,1 221,1 197,1 173,1 149,1 137,13 281,1 269,1 257,1 245,1 221,1 209,1 185,1 161,1 149,1
137,14 269,2 245,1 233,1 221,1 197,1 185,1 161,1 137,16 269,1 257,1 245,1 233,1 209,1 197,1 173,1
149,1 137,17 269,1 257,1 245,1 221,1 209,1 185,1 161,1 137,19 269,1 257,1 233,1 221,1 197,1 185,1
161,1 137,20 269,1 245,1 233,1 221,1 197,1 173,1 149,1 137,19 269,1 257,1 245,1 221,1 209,1 185,1
161,1 149,1 137,16 269,1 257,1 245,1 221,1 209,1 185,1 161,1 149,1 137,14 269,1 245,1 233,1 221,1
197,1 173,1 149,1 137,14 257,1 245,1 221,1 209,1 185,1 161,1 149,1 137,12 245,1 233,1 221,1 197,1
173,1 161,1 137,12 257,1 245,1 221,1 197,1 185,1 161,1 137,11 257,1 233,1 209,1 197,1 173,1 149,1
137,10 245,1 221,1 209,1 185,1 161,1 137,10 233,1 221,1 197,1 173,1 149,1 137,9 245,1 233,1 209,1
185,1 161,1 137,9 245,1 221,1 197,1 173,1 149,1 137,8 -137,3 -185,1 -137,2 -185,1 -161,1 -137,2
-185,1 -173,1 -149,1 -137,2 -185,1 -173,1 -149,1 -137,3 -185,1 -173,1 -161,1 -137,4 -185,1 -173,1
-161,1 -137,5 -149,2 -137,7 -149,2 -137,8 -161,1 -149,1 -137,9 -161,2 -137,6 317,1 293,1 269,1 245,1
-173,1 -161,1 -149,1 -137,3 317,1 293,1 281,1 257,1 245,1 221,1 209,1 -173,1 -161,1 -149,1 317,2
305,1 293,1 269,1 257,1 245,1 221,1 209,1 197,1 173,1 -173,1 317,2 305,1 293,1 281,1 269,1 257,1
245,1 221,1 209,1 185,1 173,1 149,1 137,1 317,1 305,2 293,1 281,1 269,1 257,1 245,1 233,1 209,1
197,1 173,1 161,1 137,3 305,2 293,1 281,1 269,1 257,1 245,1 233,1 221,1 197,1 185,1 161,1 149,1
137,4 305,1 293,1 281,2 269,1 257,1 233,1 221,1 209,1 185,1 161,1 149,1 137,6 293,2 281,1 269,1
257,1 245,1 233,1 209,1 197,1 173,1 149,1 137,8 293,1 281,1 269,1 257,1 245,1 233,1 221,1 197,1
185,1 161,1 137,10 281,2 269,1 257,1 245,1 221,1 209,1 197,1 173,1 149,1 137,11 281,1 269,1 257,1
245,1 233,1 221,1 197,1 185,1 161,1 137,13 281,1 269,1 257,1 245,1 221,1 209,1 197,1 173,1 149,1
137,14 269,1 257,1 245,1 233,1 221,1 197,1 185,1 161,1 149,1 137,15 269,1 257,1 245,1 233,1 209,1
197,1 173,1 161,1 137,17 269,1 257,1 245,1 221,1 209,1 185,1 173,1 149,1 137,18 269,1 257,1 233,1
221,1 209,1 185,1 161,1 149,1 137,19 257,1 245,1 233,1 221,1 197,1 185,1 161,1 137,20 269,1 257,1
233,1 221,1 209,1 197,1 173,1 149,1 137,17 269,1 257,1 245,1 221,1 209,1 197,1 173,1 149,1 137,15
257,1 245,1 233,1 221,1 197,1 185,1 161,1 137,15 257,1 245,1 221,1 209,1 185,1 173,1 149,1 137,13
245,1 233,1 221,1 197,1 185,1 161,1 137,13 257,1 245,1 221,1 209,1 185,1 161,1 149,1 137,11 245,1
233,1 221,1 197,1 173,1 161,1 137,11 245,1 233,1 209,1 185,1 173,1 149,1 137,10 233,1 221,1 197,1
185,1 161,1 137,10 245,1 233,1 209,1 185,1 161,1 149,1 137,8 245,1 221,1 197,1 185,1 161,1 137,9
-137,1 -149,1 -137,1 -197,1 -149,1 -137,1 -185,1 -173,1 -137,2 -197,1 -173,1 -149,1 -137,2 -197,1
-173,1 -161,1 -137,3 -197,1 -173,1 -161,1 -137,4 -197,1 -185,1 -161,1 -137,5 -149,2 -137,7 -161,1
-149,1 -137,8 -161,1 -149,1 -137,8 317,1 -173,1 -161,1 -149,1 -137,4 317,1 305,1 281,1 269,1 245,1
-173,1 -161,1 -149,1 -137,2 317,1 305,1 293,1 281,1 257,1 245,1 221,1 209,1 -173,1 -161,1 317,2
305,1 293,1 281,1 269,1 257,1 245,1 221,1 209,1 197,1 185,1 317,2 305,2 293,1 281,1 269,1 257,1
245,1 233,1 209,1 197,1 185,1 161,1 137,1 305,2 293,2 281,1 269,1 257,1 245,1 233,1 221,1 197,1
185,1 173,1 149,1 137,2 305,1 293,2 281,1 269,1 257,1 245,1 233,1 221,1 209,1 185,1 173,1 149,1
137,4 293,2 281,1 269,1 257,2 233,1 221,1 209,1 197,1 173,1 161,1 137,6 293,1 281,2 269,1 257,1
245,1 233,1 209,1 197,1 185,1 161,1 149,1 137,7 281,2 269,1 257,1 245,1 233,1 221,1 209,1 185,1
173,1 149,1 137,9 281,1 269,2 257,1 245,1 233,1 209,1 197,1 173,1 161,1 137,11 281,1 269,1 257,1
245,1 233,1 221,1 209,1 185,1 173,1 149,1 137,12 269,2 257,1 245,1 233,1 209,1 197,1 185,1 161,1
137,14 269,1 257,1 245,1 233,1 221,1 209,1 185,1 173,1 149,1 137,15 269,1 257,1 245,1 233,1 221,1
197,1 185,1 161,1 149,1 137,16 269,1 257,1 245,1 233,1 209,1 197,1 173,1 161,1 137,18 257,2 233,1
221,1 209,1 197,1 173,1 149,1 137,19 257,1 245,1 233,1 221,1 209,1 185,1 173,1 149,1 137,20 257,2
245,1 221,1 209,1 197,1 185,1 161,1 149,1 137,17 269,1 257,1 245,1 233,1 209,1 197,1 185,1 161,1
149,1 137,16 257,1 245,1 233,1 221,1 209,1 185,1 173,1 149,1 137,15 257,1 245,1 233,1 209,1 197,1
185,1 161,1 137,15 245,1 233,1 221,1 209,1 185,1 173,1 149,1 137,13 257,1 245,1 221,1 209,1 197,1
173,1 149,1 137,12 245,1 233,1 221,1 197,1 185,1 161,1 149,1 137,11 245,1 233,1 209,1 197,1 173,1
161,1 137,11 245,1 221,1 209,1 185,1 173,1 149,1 137,10 245,1 233,1 209,1 197,1 173,1 149,1 137,9
-137,1 -173,1 -137,1 -209,1 -149,1 -137,1 -197,1 -173,1 -137,2 -197,1 -185,1 -161,1 -137,2 -197,1
-185,1 -161,1 -137,3 -197,1 -185,1 -173,1 -149,1 -137,3 -197,1 -185,1 -173,1 -149,1 -137,4 -161,1
-149,2 -137,6 -161,1 -149,2 -137,7 -173,1 -161,1 -149,1 -137,6 317,1 305,1 -173,1 -161,1 -149,1
-137,4 305,1 293,1 281,1 269,1 245,1 -173,2 -161,1 -137,1 317,1 305,1 293,2 269,1 257,1 245,1 233,1
209,1 317,3 305,2 293,1 281,1 269,1 257,1 245,1 233,1 209,2 185,1 317,1 305,2 293,2 281,1 269,1
257,1 245,1 233,1 221,1 197,1 185,1 173,1 149,1 305,2 293,2 281,1 269,1 257,1 245,1 233,1 221,1
209,1 185,1 173,1 161,1 137,2 293,3 281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1 173,1 161,1
149,1 137,3 293,2 281,1 269,1 257,2 245,1 233,1 209,1 197,1 185,1 173,1 149,1 137,5 293,1 281,1
269,2 257,1 245,1 233,1 221,1 209,1 185,1 173,1 161,1 137,7 281,2 269,1 257,1 245,1 233,1 221,1
209,1 197,1 173,1 161,1 149,1 137,8 281,1 269,2 257,1 245,1 233,1 221,1 197,1 185,1 173,1 149,1
137,10 281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,11 269,2 257,1 245,1
233,1 221,1 197,1 185,1 173,1 149,1 137,13 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 161,1
149,1 137,14 269,1 257,1 245,1 233,1 221,1 209,1 185,1 173,1 161,1 137,16 269,1 257,1 245,1 233,1
221,1 197,1 185,1 173,1 149,1 137,17 257,2 245,1 221,1 209,1 197,1 185,1 161,1 149,1 137,18 257,1
245,1 233,1 221,1 209,1 197,1 173,1 161,1 137,20 257,2 245,1 233,1 221,1 197,1 185,1 173,1 149,1
137,19 269,1 257,1 245,1 233,1 221,1 197,1 185,1 173,1 149,1 137,17 257,1 245,1 233,1 221,1 209,1
197,1 173,1 161,1 149,1 137,15 257,1 245,1 233,1 221,1 197,1 185,1 173,1 149,1 137,15 245,1 233,1
221,1 209,1 197,1 173,1 161,1 149,1 137,13 257,1 245,1 233,1 209,1 197,1 185,1 161,1 149,1 137,12
245,1 233,1 221,1 209,1 185,1 173,1 161,1 137,12 245,1 233,1 221,1 197,1 185,1 161,1 149,1 137,11
245,1 233,1 209,1 197,1 173,1 161,1 137,11 -149,1 -185,1 -137,1 -221,1 -161,1 -137,1 -197,1 -185,1
-149,1 -137,1 -197,1 -185,1 -161,1 -137,2 -197,1 -185,1 -173,1 -149,1 -137,2 -197,1 -185,1 -173,1
-149,1 -137,3 -197,1 -185,1 -173,1 -149,1 -137,4 -161,2 -149,1 -137,6 -173,1 -161,1 -149,1 -137,7
-173,1 -161,1 -149,1 -137,6 317,1 293,1 -185,1 -173,1 -161,1 -137,3 317,1 305,1 293,1 281,1 269,1
257,1 -185,1 -173,1 -161,1 317,2 305,1 293,1 281,1 269,1 257,1 245,1 233,1 221,1 317,3 305,1 293,2
281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1 305,3 293,2 281,1 269,1 257,1 245,1 233,1 221,1
209,1 197,1 185,1 161,1 305,2 293,2 281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 161,1
149,1 137,1 293,3 281,1 269,1 257,2 245,1 233,1 209,1 197,1 185,1 173,1 149,1 137,3 293,2 281,1
269,2 257,1 245,1 233,1 221,1 209,1 185,1 173,1 161,1 137,5 293,1 281,2 269,1 257,1 245,1 233,1
221,1 209,1 197,1 185,1 161,1 149,1 137,6 281,2 269,1 257,2 245,1 233,1 221,1 197,1 185,1 173,1
161,1 137,8 281,1 269,2 257,1 245,1 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,9 281,1 269,1
257,2 245,1 233,1 209,1 197,1 185,1 173,1 161,1 137,11 269,2 257,1 245,1 233,1 221,1 209,1 197,1
173,1 161,1 149,1 137,12 269,1 257,2 245,1 233,1 221,1 209,1 185,1 173,1 149,1 137,14 269,1 257,1
245,1 233,1 221,1 209,1 197,1 185,1 161,1 149,1 137,15 269,1 257,1 245,1 233,1 221,1 209,1 197,1
173,1 161,1 149,1 137,16 269,1 257,1 245,1 233,1 221,1 209,1 185,1 173,1 149,1 137,18 257,2 245,1
233,1 209,1 197,1 185,1 161,1 149,1 137,19 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 161,1
149,1 137,19 269,1 257,1 245,1 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,17 257,2 245,1 233,1
209,1 197,1 185,1 173,1 161,1 137,17 257,1 245,1 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,15
257,1 245,1 233,1 221,1 197,1 185,1 173,1 149,1 137,15 257,1 245,1 233,1 221,1 209,1 185,1 173,1
161,1 137,13 257,1 245,1 233,1 209,1 197,1 185,1 161,1 149,1 137,12 245,1 233,1 221,1 209,1 197,1
173,1 161,1 137,12 -161,1 -197,1 -149,1 -221,1 -173,1 -137,1 -209,1 -185,1 -149,1 -137,1 -209,1
-185,1 -173,1 -149,1 -137,1 -197,1 -185,1 -173,1 -149,1 -137,2 -197,1 -185,1 -173,1 -149,1 -137,3
-197,1 -185,1 -173,1 -161,1 -137,4 -173,1 -161,2 -137,6 -173,1 -161,2 -137,7 -185,1 -173,1 -161,1
-137,5 317,1 305,1 293,1 -185,1 -173,1 -161,1 -137,2 317,2 305,1 293,1 281,1 269,1 257,1 -185,2
317,2 305,2 293,1 281,2 269,1 257,1 245,1 221,1 317,2 305,2 293,2 281,1 269,1 257,1 245,1 233,1
221,2 197,1 305,3 293,2 281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 305,1 293,3
281,1 269,1 257,2 245,1 233,1 221,1 197,2 173,1 161,1 137,1 293,3 281,1 269,2 257,1 245,1 233,1
221,1 209,1 197,1 185,1 161,1 149,1 137,2 293,2 281,1 269,2 257,1 245,1 233,1 221,1 209,1 197,1
185,1 173,1 149,1 137,4 293,1 281,2 269,1 257,1 245,2 233,1 221,1 197,1 185,1 173,1 161,1 137,6
281,2 269,1 257,2 245,1 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,7 281,1 269,2 257,1 245,1
233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,9 281,1 269,1 257,2 245,1 233,1 221,1 209,1 197,1
173,1 161,1 149,1 137,10 269,2 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,12 269,2
257,1 245,1 233,1 221,1 209,1 197,1 185,1 161,1 149,1 137,13 269,1 257,2 245,1 233,1 221,1 209,1
185,1 173,1 161,1 149,1 137,14 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,16
269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 161,1 149,1 137,17 269,1 257,1 245,1 233,1 221,1
209,1 197,1 173,1 161,1 149,1 137,18 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1
149,1 137,18 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,19 269,1 257,1 245,1
233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,17 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1
161,1 137,16 257,1 245,1 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,15 257,1 245,1 233,1 221,1
209,1 197,1 185,1 161,1 149,1 137,14 257,1 245,1 233,1 221,1 209,1 185,1 173,1 161,1 137,13 257,1
245,1 221,1 209,1 197,1 185,1 173,1 149,1 137,12 -185,1 -209,1 -161,1 -233,1 -173,1 -137,1 -209,1
-197,1 -161,1 -137,1 -209,1 -197,1 -173,1 -149,1 -137,1 -209,1 -197,1 -173,1 -161,1 -137,2 -209,1
-197,1 -185,1 -161,1 -137,3 -209,1 -197,1 -185,1 -161,1 -149,1 -137,3 -173,2 -161,1 -149,1 -137,5
-173,2 -161,1 -149,1 -137,6 -185,1 -173,1 -161,1 -149,1 -137,4 317,1 305,1 293,1 -185,2 -161,1
-149,1 -137,1 317,2 305,1 293,1 281,1 269,1 257,1 -185,2 317,2 305,2 293,2 281,1 269,1 257,1 245,1
233,1 317,2 305,2 293,2 281,2 269,1 257,1 245,1 233,1 221,1 209,1 305,3 293,2 281,1 269,2 257,1
245,1 233,1 221,1 209,1 197,1 185,1 305,2 293,2 281,1 269,2 257,1 245,1 233,1 221,1 209,1 197,1
185,1 173,1 149,1 293,3 281,2 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,2
293,2 281,2 269,1 257,1 245,2 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,3 293,1 281,2 269,2
257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 149,1 137,5 281,2 269,2 257,1 245,1 233,1 221,1
209,1 197,1 185,1 173,1 161,1 149,1 137,6 281,2 269,1 257,2 245,1 233,1 221,1 209,1 197,1 185,1
173,1 149,1 137,8 281,1 269,2 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,9
281,1 269,1 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 149,1 137,11 269,2 257,1 245,1 233,2
221,1 197,1 185,1 173,1 161,1 149,1 137,12 269,2 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1
161,1 137,14 269,1 257,2 245,1 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,15 269,1 257,1 245,2
233,1 221,1 209,1 185,1 173,1 161,1 149,1 137,16 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1
173,1 161,1 137,18 269,1 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,18 269,2 257,1
245,1 233,1 221,1 209,1 197,1 185,1 173,1 149,1 137,19 269,1 257,1 245,1 233,1 221,1 209,1 197,1
185,1 173,1 161,1 149,1 137,17 257,2 245,1 233,1 221,1 209,1 197,1 185,1 161,1 149,1 137,17 257,1
245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,15 257,2 245,1 233,1 221,1 197,1 185,1
173,1 161,1 149,1 137,14 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 149,1 137,14 257,1 245,1
233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,13 -209,1 -221,1 -173,1 -245,1 -185,1 -149,1 -221,1
-197,1 -173,1 -137,1 -209,1 -197,1 -185,1 -161,1 -137,1 -209,1 -197,1 -185,1 -161,1 -137,2 -209,1
-197,1 -185,1 -161,1 -149,1 -137,2 -209,1 -197,1 -185,1 -161,1 -149,1 -137,3 -173,2 -161,1 -149,1
-137,5 -185,1 -173,1 -161,1 -149,1 -137,6 -185,1 -173,1 -161,1 -149,1 -137,4 317,1 305,2 -197,1
-185,1 -173,1 -149,1 -137,1 317,2 305,1 293,2 281,1 269,1 -197,1 317,3 305,2 293,2 281,1 269,1 257,1
245,1 233,1 317,2 305,3 293,1 281,2 269,1 257,1 245,1 233,2 209,1 305,3 293,2 281,2 269,1 257,1
245,1 233,1 221,2 197,1 185,1 305,2 293,2 281,2 269,1 257,1 245,1 233,2 221,1 209,1 197,1 173,1
161,1 293,3 281,2 269,1 257,2 245,1 233,1 221,1 209,1 197,1 185,1 161,1 149,1 137,1 293,2 281,2
269,2 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,3 293,1 281,2 269,2 257,1 245,1
233,2 209,1 197,2 173,1 161,1 149,1 137,4 281,3 269,1 257,2 245,1 233,1 221,1 209,1 197,1 185,1
173,1 149,1 137,6 281,2 269,2 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,7
281,2 269,1 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 149,1 137,9 281,1 269,2 257,1 245,1
233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,10 281,1 269,1 257,2 245,1 233,1 221,1 209,1
197,1 185,1 173,1 161,1 137,12 269,2 257,1 245,2 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,13
269,2 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,14 269,2 257,1 245,1 233,1
221,1 209,1 197,1 185,1 173,1 149,1 137,16 269,1 257,2 245,1 233,1 221,1 209,1 197,1 173,1 161,1
149,1 137,17 269,2 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,17 269,2 257,1
245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,18 269,1 257,2 245,1 233,1 221,1 209,1
197,1 185,1 173,1 149,1 137,19 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1
137,17 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 149,1 137,17 269,1 257,1 245,1 233,1 221,1
209,1 197,1 185,1 173,1 149,1 137,15 257,2 245,1 233,1 221,1 209,1 185,1 173,1 161,1 149,1 137,14
257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,14 -221,1 -233,1 -173,1 -233,1 -197,1
-161,1 -221,1 -209,1 -173,1 -137,1 -221,1 -197,1 -185,1 -161,1 -137,1 -209,1 -197,1 -185,1 -161,1
-149,1 -137,1 -209,1 -197,1 -185,1 -173,1 -149,1 -137,2 -209,1 -197,1 -185,1 -173,1 -149,1 -137,3
-185,1 -173,2 -161,1 -149,1 -137,4 -185,1 -173,2 -161,1 -149,1 -137,5 -197,1 -185,1 -173,1 -161,1
-149,1 -137,3 317,1 305,2 -197,1 -185,1 -173,1 -161,1 -149,1 317,2 305,2 293,1 281,1 269,1 317,4
305,3 293,1 281,2 269,1 257,1 245,1 317,2 305,3 293,2 281,1 269,1 257,2 245,1 233,1 221,1 305,3
293,2 281,2 269,1 257,2 245,1 233,1 221,1 209,1 197,1 305,2 293,2 281,2 269,1 257,2 245,1 233,1
221,1 209,1 197,1 185,1 173,1 305,1 293,2 281,2 269,2 257,1 245,1 233,1 221,1 209,2 185,1 173,1
161,1 149,1 293,2 281,2 269,2 257,1 245,1 233,2 221,1 209,1 197,1 185,1 161,1 149,1 137,2 293,2
281,2 269,1 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,4 293,1 281,2 269,2 257,1
245,1 233,1 221,1 209,1 197,2 173,1 161,1 149,1 137,5 281,2 269,2 257,2 245,1 233,1 221,1 209,1
197,1 185,1 173,1 161,1 137,7 281,2 269,2 257,1 245,1 233,1 221,1 209,1 197,2 173,1 161,1 149,1
137,8 281,1 269,2 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,10 281,1 269,2 257,1
245,1 233,2 221,1 209,1 185,2 161,1 149,1 137,11 281,1 269,1 257,2 245,1 233,1 221,1 209,1 197,1
185,1 173,1 161,1 149,1 137,12 269,2 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 149,1 137,14
269,2 257,1 245,1 233,2 221,1 209,1 185,1 173,1 161,1 149,1 137,15 269,2 257,1 245,1 233,1 221,1
209,1 197,1 185,1 173,1 161,1 137,17 269,2 257,1 245,2 233,1 221,1 209,1 197,1 185,1 173,1 161,1
149,1 137,16 281,1 269,1 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,18 269,2 257,1
245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,19 269,1 257,2 245,1 233,1 221,1 209,1
197,1 185,1 173,1 161,1 137,19 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1
137,17 269,1 257,1 245,2 233,1 221,1 197,2 173,1 161,1 149,1 137,16 269,1 257,1 245,1 233,1 221,1
209,1 197,1 185,1 173,1 161,1 137,15 -233,2 -185,1 -233,1 -197,1 -161,1 -221,1 -209,1 -173,1 -149,1
-221,1 -209,1 -185,1 -161,1 -137,1 -221,1 -209,1 -185,1 -173,1 -149,1 -137,1 -209,1 -197,1 -185,1
-173,1 -161,1 -137,2 -209,1 -197,1 -185,1 -173,1 -161,1 -137,3 -185,2 -173,1 -161,1 -149,1 -137,4
-197,1 -185,1 -173,1 -161,1 -149,1 -137,5 -197,1 -185,1 -173,1 -161,1 -149,1 -137,3 317,1 305,2
-197,2 -185,1 -161,1 -149,1 317,2 305,2 293,1 281,1 269,1 317,4 305,3 293,1 281,2 269,1 257,1 245,1
317,2 305,3 293,2 281,1 269,2 257,1 245,1 233,1 221,1 305,4 293,2 281,1 269,2 257,1 245,1 233,2
221,1 197,1 305,2 293,3 281,1 269,2 257,1 245,1 233,1 221,2 209,1 197,1 185,1 305,1 293,3 281,2
269,1 257,1 245,2 233,1 221,1 209,1 197,1 185,1 173,1 149,1 293,3 281,2 269,1 257,2 245,1 233,1
221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,1 293,2 281,2 269,2 257,1 245,1 233,1 221,2 209,1
197,1 185,1 161,1 149,1 137,3 293,1 281,2 269,2 257,1 245,2 233,1 221,1 209,1 197,1 185,1 173,1
161,1 137,5 293,1 281,2 269,1 257,2 245,1 233,1 221,1 209,1 197,2 173,1 161,1 149,1 137,6 281,2
269,2 257,1 245,2 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,8 281,2 269,2 257,1 245,1 233,1
221,1 209,1 197,2 185,1 161,1 149,1 137,9 281,1 269,2 257,2 245,1 233,1 221,1 209,1 197,1 185,1
173,1 161,1 149,1 137,10 281,1 269,2 257,1 245,1 233,2 221,1 209,1 197,1 185,1 173,1 149,1 137,12
281,1 269,2 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,13 281,1 269,1 257,2
245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,15 269,2 257,1 245,2 233,1 221,1 209,1 197,1
185,1 173,1 149,1 137,16 281,1 269,1 257,2 245,1 233,1 221,2 209,1 197,1 185,1 173,1 161,1 137,16
281,1 269,2 257,1 245,1 233,1 221,1 209,2 197,1 185,1 161,1 149,1 137,17 281,1 269,1 257,1 245,2
233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,18 269,2 257,1 245,1 233,1 221,1 209,1 197,2
173,1 161,1 149,1 137,18 269,1 257,1 245,2 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,17
269,1 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,16 269,1 257,1 245,2 233,1
221,1 209,1 197,1 185,1 161,1 149,1 137,16 -233,1 -257,1 -209,1 -245,1 -221,1 -185,1 -245,1 -221,1
-209,1 -185,1 -233,1 -221,1 -209,1 -197,1 -161,1 -233,1 -221,1 -209,1 -197,1 -185,1 -149,1 -221,2
-209,1 -197,1 -185,1 -173,1 -137,1 -221,1 -209,2 -197,1 -185,1 -173,1 -149,1 -137,1 -197,2 -185,2
-173,1 -161,1 -149,1 -137,2 -197,1 -185,2 -173,2 -161,1 -149,1 -137,2 317,1 -197,2 -185,1 -173,2
317,2 305,1 293,2 281,1 317,2 305,3 293,2 281,2 269,2 257,1 305,2 293,3 281,2 269,2 257,1 245,1
233,2 293,3 281,2 269,2 257,2 245,1 233,1 221,2 209,1 281,4 269,2 257,2 245,1 233,1 221,2 209,1
197,1 185,1 281,2 269,3 257,2 245,1 233,1 221,2 209,1 197,1 185,1 173,1 161,1 281,1 269,3 257,2
245,1 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,1 269,3 257,2 245,2 233,1 221,1 209,1
197,2 185,1 173,1 161,1 149,1 137,2 269,2 257,2 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1
149,1 137,4 269,2 257,2 245,1 233,2 221,1 209,1 197,1 185,2 173,1 161,1 137,6 269,1 257,2 245,2
233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,7 257,3 245,1 233,2 221,1 209,1 197,1 185,2
173,1 149,1 137,9 257,2 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,10 257,2 245,1
233,2 221,1 209,1 197,1 185,1 173,2 161,1 137,12 257,1 245,2 233,2 221,1 209,1 197,1 185,1 173,1
161,1 149,1 137,13 257,1 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,14 257,1 245,2
233,1 221,1 209,1 197,1 185,1 173,2 149,1 137,16 257,1 245,1 233,2 221,1 209,1 197,1 185,1 173,1
161,1 149,1 137,17 257,1 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,17 257,1 245,2
233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,18 257,1 245,1 233,2 221,1 209,1 197,1 185,2
173,1 161,1 137,20 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,19 -257,1 -269,1 -221,1
-257,1 -233,1 -197,1 -245,1 -233,1 -209,1 -185,1 -245,1 -233,1 -221,1 -197,1 -173,1 -233,1 -221,2
-209,1 -185,1 -161,1 -233,1 -221,1 -209,1 -197,1 -185,1 -173,1 -149,1 -221,2 -209,1 -197,1 -185,1
-173,1 -161,1 -137,1 -197,3 -185,2 -173,1 -161,1 -149,1 -137,1 -197,2 -185,2 -173,2 -161,1 -149,1
-137,1 317,1 -209,1 -197,1 -185,2 -173,1 317,2 305,2 293,2 317,3 305,3 293,2 281,2 269,1 257,1 305,3
293,3 281,2 269,2 257,1 245,1 233,1 293,4 281,2 269,2 257,2 245,1 233,1 221,2 293,2 281,3 269,2
257,1 245,2 233,1 221,2 209,1 197,1 281,3 269,3 257,1 245,2 233,1 221,1 209,2 197,1 185,1 173,1
281,2 269,3 257,1 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 281,1 269,3 257,2 245,1
233,2 221,1 209,1 197,1 185,2 161,1 149,1 137,2 269,3 257,2 245,2 233,1 221,1 209,2 197,1 185,1
173,1 161,1 149,1 137,3 269,2 257,2 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,5
269,2 257,2 245,2 233,1 221,1 209,1 197,2 185,1 173,1 161,1 149,1 137,6 269,1 257,2 245,2 233,1
221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,8 269,1 257,2 245,2 233,1 221,1 209,1 197,2 185,1
173,1 161,1 149,1 137,9 257,2 245,2 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,11 257,2
245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,12 257,2 245,2 233,1 221,1 209,1 197,1
185,2 173,1 161,1 137,14 257,2 245,1 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,15 257,1
245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,16 257,2 245,1 233,2 221,1 209,2 197,1
185,1 173,1 161,1 149,1 137,16 257,2 245,2 233,1 221,1 209,1 197,2 185,1 173,1 161,1 149,1 137,17
257,1 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,19 257,1 245,2 233,1 221,1 209,1
197,2 185,1 173,1 161,1 149,1 137,18 -269,2 -221,1 -257,1 -233,1 -209,1 -245,1 -233,1 -221,1 -197,1
-245,1 -233,1 -221,1 -209,1 -173,1 -233,2 -221,1 -209,1 -197,1 -161,1 -233,1 -221,2 -209,1 -197,1
-173,1 -149,1 -233,1 -221,1 -209,2 -197,1 -185,1 -161,1 -137,1 -209,1 -197,2 -185,2 -173,1 -161,1
-149,1 -137,1 -209,1 -197,2 -185,2 -173,1 -161,1 -149,1 -137,1 317,1 -209,1 -197,2 -185,1 -173,1
317,3 305,1 293,2 317,4 305,3 293,2 281,1 269,2 305,3 293,3 281,3 269,1 257,2 245,1 293,4 281,3
269,2 257,1 245,2 233,1 221,1 293,2 281,3 269,2 257,2 245,1 233,2 221,1 209,1 197,1 281,4 269,2
257,2 245,1 233,2 221,1 209,1 197,1 185,1 173,1 281,3 269,2 257,2 245,2 233,1 221,1 209,2 197,1
185,1 173,1 161,1 281,2 269,2 257,2 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,1
281,1 269,3 257,2 245,1 233,2 221,1 209,1 197,1 185,2 173,1 149,1 137,3 269,3 257,2 245,2 233,1
221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,4 269,2 257,2 245,2 233,2 221,1 209,1 197,1 185,1
173,1 161,1 149,1 137,6 269,2 257,2 245,2 233,1 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,7
269,1 257,2 245,2 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,9 269,1 257,2 245,2 233,1
221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,10 269,1 257,2 245,1 233,2 221,1 209,1 197,1 185,2
173,1 161,1 149,1 137,11 257,2 245,2 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,13 257,2
245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,14 257,2 245,2 233,1 221,1 209,1 197,2
185,1 173,1 161,1 137,16 257,2 245,2 233,2 221,1 209,1 197,2 185,1 173,1 161,1 149,1 137,15 269,1
257,2 245,1 233,2 221,1 209,1 197,1 185,1 173,2 161,1 149,1 137,16 257,2 245,2 233,1 221,1 209,2
197,1 185,1 173,1 161,1 149,1 137,18 257,1 245,2 233,2 221,1 209,1 197,1 185,1 173,2 161,1 149,1
137,17 -281,2 -233,1 -257,1 -245,1 -209,1 -257,1 -245,1 -221,1 -197,1 -245,1 -233,1 -221,1 -209,1
-185,1 -245,1 -233,1 -221,1 -209,1 -197,1 -173,1 -233,2 -221,1 -209,1 -197,1 -185,1 -161,1 -233,1
-221,2 -209,1 -197,1 -185,1 -173,1 -149,1 -209,2 -197,2 -185,2 -173,1 -161,1 -137,1 -209,1 -197,3
-185,1 -173,1 -161,2 -137,2 -209,2 -197,1 -185,2 -173,1 317,2 305,2 293,1 317,5 305,2 293,2 281,2
269,1 305,5 293,2 281,2 269,2 257,1 245,1 305,2 293,3 281,3 269,1 257,2 245,2 233,1 293,4 281,2
269,2 257,2 245,1 233,2 221,1 209,1 293,2 281,3 269,2 257,2 245,1 233,2 221,1 209,1 197,1 185,1
281,4 269,2 257,2 245,1 233,2 221,1 209,1 197,1 185,1 173,2 281,3 269,2 257,2 245,2 233,1 221,2
209,1 197,1 185,1 173,1 161,1 149,1 281,2 269,2 257,2 245,2 233,1 221,2 209,1 197,1 185,1 173,1
161,1 149,1 137,2 281,1 269,3 257,2 245,1 233,2 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,3
281,1 269,2 257,2 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,5 269,3 257,2 245,1
233,2 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,6 269,2 257,2 245,2 233,1 221,2 209,1 197,1
185,1 173,1 161,1 149,1 137,8 269,2 257,2 245,1 233,2 221,1 209,1 197,2 185,1 173,1 161,1 149,1
137,9 269,2 257,1 245,2 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,11 269,1 257,2 245,2
233,1 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,12 269,1 257,2 245,2 233,1 221,1 209,1 197,2
185,1 173,1 161,1 149,1 137,13 269,1 257,2 245,1 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1
137,15 269,1 257,2 245,2 233,1 221,2 209,1 197,1 185,1 173,2 161,1 149,1 137,14 269,1 257,2 245,2
233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,16 269,1 257,2 245,1 233,2 221,1 209,1 197,2
185,1 173,1 161,1 149,1 137,17 257,2 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,17
-293,1 -281,1 -233,1 -269,1 -245,1 -221,1 -257,1 -245,1 -221,1 -209,1 -257,1 -245,1 -233,1 -221,1
-185,1 -245,1 -233,2 -221,1 -197,1 -173,1 -245,1 -233,1 -221,1 -209,1 -197,1 -185,1 -161,1 -233,2
-221,1 -209,1 -197,1 -185,1 -173,1 -149,1 -209,3 -197,2 -185,1 -173,1 -161,1 -137,1 -221,1 -209,2
-197,1 -185,2 -173,1 -161,1 -149,1 -137,1 -221,1 -209,1 -197,2 -185,1 -173,2 317,2 305,2 -221,1
-209,1 317,4 305,2 293,2 281,2 317,2 305,4 293,2 281,2 269,2 257,1 305,3 293,3 281,2 269,2 257,2
245,1 233,1 305,1 293,4 281,2 269,2 257,2 245,1 233,1 221,2 293,3 281,3 269,2 257,1 245,2 233,2
221,1 209,1 197,1 293,2 281,3 269,2 257,1 245,2 233,1 221,2 209,1 197,1 185,1 173,1 281,4 269,2
257,2 245,1 233,2 221,1 209,1 197,2 185,1 173,1 161,1 281,3 269,2 257,2 245,2 233,1 221,2 209,1
197,1 185,1 173,1 161,1 149,1 137,1 281,2 269,3 257,1 245,2 233,1 221,2 209,1 197,1 185,1 173,1
161,1 149,1 137,3 281,2 269,2 257,2 245,2 233,1 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,4
281,1 269,3 257,1 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,6 281,1 269,2 257,2
245,2 233,1 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,7 269,3 257,2 245,1 233,2 221,1 209,1
197,1 185,2 173,1 161,1 137,9 269,2 257,2 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1
137,10 269,2 257,2 245,2 233,1 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,11 269,2 257,2 245,1
233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,13 269,2 257,1 245,2 233,1 221,2 209,1 197,1
185,1 173,1 161,1 149,1 137,14 269,2 257,2 245,2 233,1 221,1 209,2 197,1 185,1 173,1 161,2 149,1
137,13 269,2 257,2 245,2 233,1 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,15 269,2 257,1 245,2
233,1 221,2 209,1 197,1 185,1 173,2 161,1 149,1 137,16 269,1 257,2 245,2 233,1 221,1 209,2 197,1
185,1 173,1 161,1 149,1 137,16 -293,1 -281,1 -245,1 -269,1 -257,1 -221,1 -269,1 -245,1 -233,1 -209,1
-257,1 -245,1 -233,1 -221,1 -197,1 -245,2 -233,1 -221,1 -209,1 -185,1 -245,1 -233,2 -221,1 -209,1
-197,1 -173,1 -245,1 -233,1 -221,2 -209,1 -197,1 -185,1 -161,1 -221,1 -209,2 -197,2 -185,1 -173,1
-161,1 -137,1 -221,1 -209,2 -197,2 -185,1 -173,1 -161,1 -149,1 -137,1 -221,2 -209,1 -197,1 -185,2
-173,1 -161,1 317,2 305,1 -221,2 -209,1 317,4 305,2 293,2 281,1 317,3 305,4 293,2 281,2 269,1 257,1
305,4 293,3 281,2 269,2 257,2 245,1 305,2 293,4 281,2 269,2 257,1 245,2 233,1 221,1 293,4 281,3
269,2 257,1 245,2 233,1 221,1 209,1 197,1 293,3 281,3 269,2 257,1 245,2 233,1 221,2 209,1 197,1
185,1 293,2 281,3 269,2 257,1 245,2 233,2 221,1 209,1 197,1 185,1 173,1 161,1 293,1 281,3 269,2
257,2 245,1 233,2 221,1 209,1 197,2 185,1 173,1 161,1 149,1 281,3 269,2 257,2 245,2 233,1 221,2
209,1 197,1 185,1 173,1 161,1 149,1 137,2 281,3 269,2 257,2 245,1 233,2 221,1 209,1 197,2 185,1
173,1 161,1 149,1 137,3 281,2 269,2 257,2 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1
137,5 281,2 269,2 257,2 245,1 233,2 221,1 209,1 197,2 185,1 173,1 161,1 149,1 137,6 281,1 269,2
257,2 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,8 281,1 269,2 257,2 245,1 233,2
221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,9 281,1 269,2 257,2 245,1 233,2 221,1 209,1 197,1
185,1 173,1 161,1 149,1 137,11 269,3 257,1 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1
137,12 269,2 257,2 245,2 233,1 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,13 269,3 257,2 245,1
233,2 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,13 281,1 269,2 257,2 245,1 233,2 221,1 209,1
197,2 185,1 173,1 161,1 149,1 137,14 269,2 257,2 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1
149,1 137,16 269,2 257,2 245,1 233,2 221,1 209,1 197,2 185,1 173,1 161,1 149,1 137,15 -293,2 -245,1
-269,1 -257,1 -233,1 -269,1 -257,1 -233,1 -209,1 -257,1 -245,1 -233,1 -221,1 -197,1 -257,1 -245,1
-233,1 -221,1 -209,1 -185,1 -245,2 -233,1 -221,1 -209,1 -197,1 -173,1 -245,1 -233,2 -221,1 -209,1
-197,1 -185,1 -161,1 -221,2 -209,2 -197,2 -185,1 -173,1 -149,1 -233,1 -209,3 -197,1 -185,2 -173,1
-161,1 -137,1 -233,1 -221,1 -209,1 -197,2 -185,1 -173,2 317,2 305,1 -221,2 -209,1 -197,1 -185,1
317,3 305,2 293,2 317,4 305,4 293,2 281,2 269,1 317,2 305,3 293,3 281,2 269,2 257,1 245,1 305,3
293,4 281,2 269,1 257,2 245,2 233,1 305,1 293,4 281,2 269,2 257,2 245,2 233,1 221,1 209,1 293,4
281,2 269,2 257,2 245,1 233,2 221,1 209,1 197,2 293,3 281,2 269,2 257,2 245,2 233,1 221,2 209,1
197,1 185,1 173,1 293,2 281,3 269,2 257,1 245,2 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1
293,1 281,3 269,2 257,2 245,1 233,2 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,1 281,3 269,3
257,1 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,3 281,3 269,2 257,2 245,1 233,2
221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,4 281,2 269,3 257,1 245,2 233,1 221,2 209,1 197,1
185,1 173,1 161,1 149,1 137,6 281,2 269,2 257,2 245,2 233,1 221,1 209,2 197,1 185,1 173,1 161,1
149,1 137,7 281,2 269,2 257,2 245,1 233,2 221,1 209,1 197,1 185,1 173,2 161,1 149,1 137,8 281,2
269,2 257,1 245,2 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,10 281,1 269,2 257,2 245,2
233,1 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,11 281,1 269,2 257,2 245,1 233,2 221,1 209,1
197,1 185,1 173,1 161,1 149,1 137,13 281,1 269,3 257,1 245,2 233,1 221,2 209,1 197,2 185,1 173,1
161,1 149,1 137,12 281,2 269,2 257,1 245,2 233,1 221,2 209,1 197,1 185,2 173,1 161,1 149,1 137,13
281,1 269,2 257,2 245,1 233,2 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,15 269,3 257,1 245,2
233,1 221,2 209,1 197,1 185,2 173,1 161,1 149,1 137,14 -269,1 -293,1 -245,1 -305,1 -269,1 -233,1
-293,1 -269,1 -245,1 -233,1 -281,1 -269,1 -257,1 -245,1 -221,1 -281,1 -269,1 -257,1 -245,1 -233,1
-209,1 -269,1 -257,2 -245,1 -233,1 -221,1 -197,1 -257,2 -245,2 -233,1 -221,1 -209,1 -185,1 -233,3
-221,3 -209,1 -197,1 -173,1 -257,1 -221,4 -209,2 -197,1 -185,1 -161,1 -257,1 -245,1 -221,2 -209,2
-197,2 -185,1 -173,1 305,1 -257,1 -245,1 -233,1 -209,3 317,1 305,1 293,1 281,1 269,2 317,2 305,2
293,2 281,2 269,2 257,1 245,2 293,2 281,3 269,2 257,2 245,2 233,2 221,1 281,2 269,3 257,2 245,2
233,2 221,2 209,1 197,1 269,2 257,3 245,3 233,2 221,1 209,2 197,1 185,1 173,1 257,4 245,2 233,2
221,2 209,2 197,1 185,2 173,1 161,1 257,2 245,3 233,2 221,2 209,2 197,1 185,2 173,1 161,1 149,1
137,1 257,1 245,3 233,2 221,2 209,2 197,2 185,1 173,1 161,1 149,1 137,3 245,3 233,3 221,1 209,2
197,2 185,1 173,1 161,2 149,1 137,4 245,2 233,3 221,2 209,2 197,1 185,2 173,1 161,1 149,1 137,6
245,2 233,2 221,2 209,2 197,2 185,1 173,1 161,2 149,1 137,7 245,1 233,3 221,2 209,2 197,1 185,2
173,1 161,1 149,1 137,9 245,1 233,2 221,2 209,2 197,2 185,1 173,1 161,2 149,1 137,10 245,1 233,2
221,2 209,2 197,1 185,2 173,1 161,1 149,1 137,12 233,3 221,2 209,1 197,2 185,1 173,2 161,1 149,1
137,13 233,3 221,2 209,1 197,2 185,1 173,1 161,2 149,1 137,14 233,2 221,2 209,2 197,1 185,2 173,1
161,1 149,1 137,16 -269,1 -305,1 -257,1 -305,1 -269,1 -245,1 -305,1 -281,1 -257,1 -233,1 -293,1
-281,1 -257,2 -221,1 -281,1 -269,1 -257,2 -233,1 -209,1 -269,2 -257,2 -233,1 -221,1 -209,1 -269,1
-257,2 -245,1 -233,1 -221,1 -209,1 -197,1 -233,4 -221,2 -209,2 -185,1 -269,1 -233,2 -221,3 -209,2
-197,1 -173,1 -269,1 -257,1 -221,3 -209,2 -197,2 -185,1 317,1 -269,1 -257,1 -245,1 -221,1 -209,2
317,1 305,1 293,2 281,1 269,1 317,2 305,2 293,2 281,2 269,2 257,2 245,1 293,3 281,2 269,3 257,2
245,2 233,2 281,3 269,3 257,2 245,2 233,2 221,2 209,1 269,3 257,3 245,3 233,1 221,2 209,2 197,1
185,1 269,1 257,3 245,3 233,2 221,2 209,2 197,1 185,1 173,1 161,1 257,3 245,3 233,2 221,2 209,2
197,1 185,1 173,2 161,1 149,1 257,2 245,3 233,2 221,2 209,2 197,1 185,2 173,1 161,1 149,1 137,2
257,1 245,3 233,2 221,2 209,2 197,2 185,1 173,1 161,1 149,1 137,4 245,3 233,3 221,2 209,1 197,2
185,1 173,2 161,1 149,1 137,5 245,3 233,2 221,2 209,2 197,1 185,2 173,1 161,1 149,1 137,7 245,2
233,3 221,1 209,2 197,2 185,1 173,2 161,1 149,1 137,8 245,2 233,2 221,2 209,2 197,1 185,2 173,1
161,1 149,1 137,10 245,2 233,2 221,2 209,1 197,2 185,1 173,2 161,1 149,1 137,11 245,1 233,3 221,1
209,2 197,2 185,1 173,1 161,2 149,1 137,12 245,1 233,2 221,2 209,2 197,1 185,2 173,1 161,1 149,1
137,14 245,1 233,2 221,2 209,1 197,2 185,1 173,2 161,1 149,1 137,15 -281,1 -305,1 -269,1 -317,1
-281,1 -245,1 -305,1 -281,1 -257,1 -245,1 -293,1 -281,1 -269,1 -257,1 -233,1 -281,2 -269,1 -257,1
-245,1 -221,1 -281,1 -269,1 -257,2 -245,1 -233,1 -209,1 -269,2 -257,2 -245,1 -233,1 -221,1 -197,1
-245,2 -233,3 -221,2 -209,1 -185,1 -281,1 -233,3 -221,3 -209,1 -197,1 -173,1 -269,1 -257,1 -233,1
-221,3 -209,2 -197,1 -185,1 317,1 -269,1 -257,1 -245,1 -221,2 -209,1 317,1 305,2 293,1 281,2 317,3
305,2 293,2 281,2 269,2 257,2 293,4 281,2 269,2 257,3 245,2 233,1 281,4 269,2 257,3 245,2 233,2
221,1 209,1 269,4 257,3 245,2 233,2 221,2 209,1 197,2 269,2 257,3 245,3 233,2 221,2 209,1 197,2
185,1 173,1 257,4 245,3 233,2 221,1 209,2 197,2 185,1 173,1 161,1 149,1 257,3 245,3 233,2 221,2
209,1 197,2 185,1 173,1 161,2 149,1 137,1 257,2 245,3 233,2 221,2 209,1 197,2 185,2 173,1 161,1
149,1 137,3 257,1 245,3 233,2 221,2 209,2 197,2 185,1 173,1 161,1 149,2 137,4 245,3 233,3 221,2
209,1 197,2 185,1 173,2 161,1 149,1 137,6 245,3 233,2 221,2 209,2 197,1 185,2 173,1 161,1 149,2
137,7 245,2 233,3 221,2 209,1 197,2 185,1 173,2 161,1 149,1 137,9 245,2 233,2 221,2 209,2 197,1
185,2 173,1 161,2 149,1 137,10 245,2 233,2 221,2 209,2 197,1 185,2 173,1 161,1 149,1 137,12 245,2
233,2 221,2 209,1 197,2 185,1 173,2 161,1 149,1 137,13 245,1 233,3 221,1 209,2 197,2 185,1 173,1
161,1 149,2 137,14 -293,1 -317,1 -269,1 -317,1 -293,1 -257,1 -317,1 -293,1 -269,1 -245,1 -305,1
-293,1 -269,1 -257,1 -233,1 -293,1 -281,1 -269,2 -245,1 -221,1 -281,2 -269,1 -257,1 -245,1 -233,1
-209,1 -281,1 -269,2 -257,1 -245,1 -233,1 -221,1 -209,1 -245,4 -233,2 -221,2 -197,1 -281,1 -245,2
-233,3 -221,1 -209,2 -185,1 -281,1 -269,1 -233,3 -221,2 -209,2 -197,1 317,1 -281,1 -269,1 -257,1
-233,1 -221,2 317,2 305,1 293,2 281,1 317,3 305,3 293,2 281,2 269,2 257,1 305,2 293,2 281,3 269,2
257,2 245,3 293,1 281,4 269,2 257,3 245,2 233,2 221,1 281,2 269,3 257,3 245,2 233,2 221,2 209,1
197,1 269,3 257,3 245,3 233,2 221,2 209,1 197,1 185,2 269,2 257,3 245,2 233,3 221,2 209,1 197,1
185,2 173,1 161,1 257,4 245,2 233,3 221,1 209,2 197,2 185,1 173,1 161,1 149,1 137,1 257,3 245,3
233,2 221,2 209,1 197,2 185,1 173,1 161,2 149,1 137,2 257,2 245,3 233,2 221,2 209,1 197,2 185,2
173,1 161,1 149,1 137,4 257,1 245,3 233,2 221,2 209,2 197,2 185,1 173,1 161,2 149,1 137,5 257,1
245,3 233,2 221,2 209,1 197,2 185,1 173,2 161,1 149,1 137,7 245,3 233,2 221,2 209,2 197,2 185,1
173,1 161,2 149,1 137,8 245,3 233,2 221,2 209,2 197,1 185,2 173,1 161,1 149,1 137,10 245,3 233,2
221,2 209,1 197,2 185,1 173,2 161,1 149,1 137,11 245,2 233,3 221,1 209,2 197,2 185,1 173,1 161,1
149,2 137,12 245,2 233,2 221,2 209,2 197,1 185,2 173,1 161,1 149,1 137,14 -289,1 -321,1 -289,1
-321,1 -289,1 -257,1 -321,1 -289,2 -257,1 -321,1 -289,3 -257,1 -289,4 -257,1 -225,1 -289,4 -257,2
-225,1 -289,3 -257,3 -225,2 -257,6 -225,3 -289,1 -257,4 -225,4 -193,1 -289,2 -257,3 -225,4 -193,1
321,1 -289,2 -257,2 -225,1 321,5 289,2 321,6 289,6 257,1 321,3 289,7 257,4 289,8 257,6 225,1 289,6
257,6 225,4 289,4 257,7 225,4 193,2 289,2 257,7 225,5 193,3 161,1 289,1 257,7 225,5 193,4 161,2
257,8 225,4 193,4 161,4 257,7 225,5 193,3 161,6 257,6 225,5 193,4 161,7 257,6 225,5 193,3 161,9
257,5 225,5 193,4 161,10 257,5 225,5 193,3 161,12 257,5 225,4 193,4 161,13 257,4 225,5 193,4 161,14
257,4 225,5 193,3 161,16 -321,2 -289,1 -321,1 -289,2 -321,2 -289,1 -257,1 -321,2 -289,2 -257,1
-321,1 -289,3 -257,2 -289,4 -257,2 -225,1 -289,4 -257,3 -225,1 -257,7 -225,2 -289,1 -257,5 -225,3
-193,1 -289,2 -257,4 -225,3 385,1 321,1 -289,2 -257,2 385,1 321,5 289,2 321,7 289,6 321,3 289,7
257,4 289,8 257,6 225,1 289,6 257,7 225,3 289,5 257,6 225,5 193,1 289,3 257,7 225,5 193,3 289,2
257,7 225,5 193,3 161,2 257,8 225,5 193,4 161,3 257,7 225,5 193,4 161,5 257,7 225,5 193,3 161,7
257,6 225,5 193,4 161,8 257,6 225,5 193,3 161,10 257,5 225,5 193,4 161,11 257,5 225,5 193,4 161,12
257,5 225,5 193,3 161,14 257,5 225,4 193,4 161,15 -321,1 -385,1 -289,1 -385,1 -321,1 -289,1 -385,1
-321,1 -289,2 -321,2 -289,2 -257,1 -321,2 -289,2 -257,2 -321,1 -289,4 -257,1 -225,1 -289,4 -257,3
-225,1 -289,1 -257,6 -225,2 -321,1 -257,6 -225,3 -321,1 -289,1 -257,5 -225,2 385,2 -321,1 -289,2
-257,1 385,3 321,4 289,1 385,1 321,7 289,5 321,5 289,7 257,2 321,2 289,8 257,5 289,8 257,6 225,2
289,6 257,6 225,4 193,1 289,4 257,7 225,5 193,2 289,3 257,7 225,5 193,3 161,1 289,2 257,7 225,5
193,3 161,3 289,1 257,7 225,5 193,4 161,4 257,8 225,5 193,3 161,6 257,7 225,5 193,4 161,7 257,7
225,4 193,4 161,9 257,6 225,5 193,4 161,10 257,6 225,5 193,3 161,12 257,6 225,4 193,4 161,13 257,5
225,5 193,4 161,14 -321,1 -385,1 -321,1 -385,1 -321,1 -289,1 -385,1 -321,1 -289,2 -321,3 -289,1
-257,1 -321,2 -289,3 -257,1 -321,2 -289,3 -257,2 -321,1 -289,4 -257,2 -225,1 -289,4 -257,4 -225,1
-321,1 -289,1 -257,6 -225,2 -321,1 -289,1 -257,6 -225,1 385,2 -321,1 -289,2 -257,1 385,3 321,5 385,3
321,6 289,4 321,6 289,7 257,1 321,3 289,8 257,4 289,9 257,6 225,1 289,7 257,6 225,4 289,6 257,6
225,4 193,2 289,4 257,7 225,5 193,3 289,3 257,7 225,5 193,3 161,2 289,2 257,7 225,5 193,4 161,3
289,2 257,7 225,4 193,4 161,5 289,1 257,7 225,5 193,3 161,7 257,7 225,5 193,4 161,8 257,7 225,5
193,4 161,9 257,7 225,4 193,4 161,11 257,7 225,4 193,4 161,12 257,6 225,5 193,3 161,14 -385,2 -321,1
-385,1 -321,1 -289,1 -385,1 -321,2 -289,1 -385,1 -321,2 -289,2 -321,3 -289,2 -257,1 -321,3 -289,3
-257,1 -321,2 -289,4 -257,2 -289,5 -257,3 -225,1 -321,1 -289,3 -257,5 -225,1 -321,2 -257,7 385,2
-321,2 -289,1 -257,1 385,4 321,4 385,4 321,6 289,3 321,7 289,7 321,5 289,7 257,3 321,2 289,8 257,5
225,1 289,8 257,6 225,3 289,7 257,6 225,4 193,1 289,6 257,6 225,4 193,3 289,5 257,6 225,5 193,3
161,1 289,4 257,6 225,5 193,3 161,3 289,3 257,6 225,5 193,4 161,4 289,2 257,7 225,5 193,3 161,6
289,2 257,6 225,5 193,4 161,7 289,1 257,7 225,5 193,3 161,9 289,1 257,7 225,4 193,4 161,10 289,1
257,6 225,5 193,4 161,11 289,1 257,6 225,5 193,3 161,13 -385,2 -321,1 -385,1 -321,2 -385,2 -321,1
-289,1 -385,2 -321,2 -289,1 -385,1 -321,3 -289,1 -257,1 -321,4 -289,2 -257,1 -321,3 -289,3 -257,2
-289,6 -257,3 -385,1 -289,4 -257,4 -225,1 -385,1 -321,1 -289,2 -257,5 385,2 -385,1 -321,1 -289,1
-257,1 385,5 321,3 385,5 321,6 289,2 321,8 289,6 321,6 289,7 257,2 321,3 289,8 257,5 321,1 289,8
257,6 225,2 289,8 257,6 225,4 289,7 257,6 225,4 193,2 289,6 257,6 225,4 193,4 289,5 257,6 225,5
193,3 161,2 289,4 257,7 225,4 193,4 161,3 289,3 257,7 225,4 193,4 161,5 289,3 257,6 225,5 193,3
161,7 289,2 257,7 225,4 193,4 161,8 289,2 257,6 225,5 193,4 161,9 289,2 257,6 225,5 193,3 161,11
289,2 257,6 225,4 193,4 161,12 -385,2 -321,1 -385,2 -321,1 -385,2 -321,1 -289,1 -385,2 -321,2 -289,1
-385,1 -321,3 -289,2 -321,4 -289,2 -257,1 -321,4 -289,3 -257,1 -289,6 -257,3 -385,1 -289,5 -257,3
-225,1 -385,1 -321,1 -289,3 -257,4 385,2 -385,1 -321,2 -289,1 385,6 321,2 385,6 321,6 289,1 385,2
321,7 289,5 321,7 289,7 257,1 321,5 289,7 257,4 321,2 289,8 257,6 225,1 289,9 257,6 225,3 289,8
257,6 225,4 193,1 289,7 257,6 225,4 193,3 289,6 257,6 225,4 193,4 161,1 289,5 257,6 225,5 193,3
161,3 289,4 257,7 225,4 193,4 161,4 289,4 257,6 225,4 193,4 161,6 289,3 257,6 225,5 193,4 161,7
289,3 257,6 225,5 193,3 161,9 289,3 257,6 225,4 193,4 161,10 289,3 257,5 225,5 193,4 161,11 -385,5
-321,1 -385,2 -321,2 -385,2 -321,2 -289,1 -385,2 -321,2 -289,2 -385,1 -321,3 -289,2 -257,1 -321,4
-289,3 -257,1 -321,1 -289,6 -257,2 -385,1 -289,6 -257,3 -385,1 -321,1 -289,4 -257,3 385,2 -385,1
-321,2 -289,1 385,6 321,2 385,7 321,6 385,3 321,7 289,4 321,8 289,7 321,6 289,7 257,3 321,4 289,7
257,6 321,1 289,9 257,6 225,2 289,9 257,6 225,4 289,8 257,6 225,4 193,2 289,7 257,6 225,4 193,4
289,6 257,6 225,4 193,4 161,2 289,5 257,6 225,5 193,3 161,4 289,5 257,6 225,4 193,4 161,5 289,4
257,6 225,5 193,3 161,7 289,4 257,6 225,4 193,4 161,8 289,4 257,6 225,4 193,4 161,9 289,3 257,6
225,5 193,3 161,11 -385,5 -321,1 -385,2 -321,2 -385,2 -321,2 -289,1 -385,2 -321,3 -289,1 -385,2
-321,3 -289,2 -321,5 -289,2 -257,1 -321,3 -289,5 -257,1 -385,1 -289,6 -257,3 -385,1 -321,1 -289,5
-257,2 385,2 -385,1 -321,2 -289,1 385,7 321,1 385,8 321,5 385,4 321,7 289,3 321,9 289,6 321,7 289,7
257,2 321,5 289,8 257,4 321,3 289,8 257,5 225,2 321,1 289,9 257,5 225,4 289,9 257,5 225,5 193,1
289,8 257,6 225,4 193,3 289,7 257,6 225,4 193,4 161,1 289,6 257,6 225,4 193,4 161,3 289,6 257,6
225,4 193,4 161,4 289,5 257,6 225,4 193,4 161,6 289,5 257,6 225,4 193,4 161,7 289,4 257,6 225,5
193,3 161,9 289,4 257,6 225,4 193,4 161,10 -385,1 -417,1 -385,1 -417,1 -385,1 -321,1 -417,1 -385,2
-321,1 -385,3 -321,2 -385,3 -321,2 -289,1 -385,2 -321,3 -289,2 -385,1 -321,4 -289,2 -257,1 -321,4
-289,4 -257,1 -385,1 -321,2 -289,5 -257,2 -385,2 -289,6 -257,1 417,1 385,1 -385,2 -321,1 -289,1
417,1 385,16 321,4 385,6 321,7 289,1 385,2 321,8 289,5 321,8 289,7 257,1 321,6 289,8 257,3 321,4
289,8 257,5 225,1 321,2 289,9 257,5 225,3 321,1 289,9 257,5 225,4 193,1 289,9 257,5 225,5 193,2
289,8 257,6 225,4 193,4 289,7 257,6 225,4 193,4 161,2 289,7 257,5 225,5 193,3 161,4 289,6 257,6
225,4 193,4 161,5 289,6 257,5 225,5 193,3 161,7 289,5 257,6 225,4 193,4 161,8 289,5 257,6 225,4
193,4 161,9 -385,1 -417,1 -385,1 -417,1 -385,2 -417,1 -385,2 -321,1 -385,3 -321,2 -385,3 -321,2
-289,1 -385,3 -321,3 -289,1 -385,2 -321,4 -289,2 -321,5 -289,3 -257,1 -385,1 -321,3 -289,5 -257,1
-385,2 -321,1 -289,6 417,1 385,1 -385,2 -321,1 -289,1 417,1 385,17 321,3 385,7 321,7 385,4 321,7
289,4 321,9 289,7 321,7 289,8 257,2 321,5 289,8 257,5 321,4 289,8 257,5 225,2 321,2 289,9 257,5
225,4 321,1 289,9 257,5 225,4 193,2 289,9 257,5 225,5 193,3 289,8 257,6 225,4 193,4 161,1 289,7
257,6 225,4 193,4 161,3 289,7 257,6 225,4 193,4 161,4 289,6 257,6 225,4 193,4 161,6 289,6 257,6
225,4 193,4 161,7 289,6 257,5 225,5 193,3 161,9 -417,2 -385,1 -417,1 -385,2 -417,1 -385,2 -321,1
-385,4 -321,1 -385,4 -321,2 -385,4 -321,2 -289,1 -385,3 -321,3 -289,2 -321,6 -289,3 -385,1 -321,4
-289,4 -257,1 -385,2 -321,2 -289,5 417,1 385,1 -385,3 -289,1 417,2 385,17 321,2 385,8 321,6 385,5
321,8 289,2 385,2 321,8 289,6 321,8 289,7 257,2 321,7 289,7 257,4 321,5 289,8 257,5 225,1 321,4
289,8 257,5 225,3 321,3 289,8 257,5 225,4 193,1 321,1 289,9 257,5 225,4 193,3 289,9 257,6 225,4
193,3 161,1 289,8 257,6 225,4 193,4 161,2 289,8 257,5 225,5 193,3 161,4 289,7 257,6 225,4 193,4
161,5 289,7 257,5 225,5 193,4 161,6 289,7 257,5 225,4 193,4 161,8 289,7 257,6 225,5 193,5 161,6
-417,2 -385,1 -417,1 -385,2 -417,1 -385,7 -321,1 -385,4 -321,2 -385,4 -321,2 -289,1 -385,4 -321,3
-289,1 -321,6 -289,3 -385,1 -321,5 -289,3 -257,1 -417,1 -385,1 -321,3 -289,4 417,2 -417,1 -385,2
-321,1 417,2 385,18 321,1 385,9 321,5 385,6 321,8 289,1 385,3 321,8 289,5 321,10 289,6 257,1 321,8
289,7 257,3 321,6 289,8 257,5 321,5 289,8 257,5 225,2 321,4 289,8 257,5 225,4 321,3 289,8 257,5
225,4 193,2 321,2 289,8 257,5 225,5 193,3 321,1 289,8 257,6 225,4 193,4 161,1 289,9 257,5 225,4
193,4 161,3 289,8 257,6 225,4 193,4 161,4 289,8 257,5 225,4 193,4 161,6 289,7 257,6 225,4 193,4
161,7 289,8 257,6 225,5 193,4 161,6 -417,2 -385,1 -417,1 -385,2 -417,1 -385,3 -417,1 -385,3 -321,1
-385,4 -321,2 -385,4 -321,2 -289,1 -385,4 -321,3 -289,1 -385,2 -321,5 -289,2 -417,1 -321,6 -289,3
-417,1 -385,1 -321,4 -289,3 417,2 -417,1 -385,2 -321,1 417,2 385,29 321,4 385,7 321,8 385,4 321,9
289,3 385,2 321,9 289,6 321,9 289,7 257,2 321,7 289,8 257,4 321,6 289,8 257,4 225,2 321,5 289,8
257,5 225,3 321,4 289,8 257,5 225,4 193,1 321,3 289,8 257,5 225,4 193,3 321,2 289,8 257,5 225,5
193,3 161,1 321,2 289,7 257,6 225,4 193,4 161,2 321,1 289,8 257,5 225,5 193,3 161,4 321,1 289,7
257,6 225,4 193,4 161,5 289,8 257,5 225,5 193,4 161,6 321,1 289,8 257,6 225,5 193,4 161,5 321,1
289,8 257,6 225,4 193,5 161,6 -417,2 -385,1 -417,1 -385,2 -417,1 -385,3 -417,1 -385,3 -321,1 -385,5
-321,1 -385,5 -321,2 -385,5 -321,2 -289,1 -385,3 -321,4 -289,2 -417,1 -321,6 -289,3 -417,1 -385,1
-321,5 -289,2 417,2 -417,1 -385,2 -321,1 417,3 385,29 321,3 385,8 321,7 385,5 321,9 289,2 385,3
321,9 289,5 321,10 289,7 257,1 321,8 289,7 257,4 321,7 289,7 257,5 225,1 321,6 289,7 257,5 225,3
321,5 289,8 257,5 225,4 321,4 289,8 257,5 225,4 193,2 321,3 289,8 257,5 225,4 193,4 321,3 289,7
257,6 225,4 193,4 161,1 321,2 289,8 257,5 225,4 193,4 161,3 321,2 289,7 257,6 225,4 193,4 161,4
321,1 289,8 257,5 225,4 193,4 161,6 321,2 289,8 257,6 225,5 193,4 161,4 321,2 289,8 257,5 225,5
193,4 161,6 -417,1 -481,1 -385,1 -481,1 -385,2 -417,1 -385,3 -417,1 -385,9 -321,1 -385,5 -321,2
-385,5 -321,2 -289,1 -385,4 -321,4 -289,1 -417,1 -385,2 -321,5 -289,2 -417,1 -385,1 -321,6 -289,2
417,1 -417,1 -385,2 -321,1 417,4 385,4 417,2 385,23 321,2 385,9 321,6 385,7 321,8 289,1 385,4 321,9
289,4 385,2 321,9 289,7 321,9 289,7 257,3 321,8 289,7 257,5 321,7 289,7 257,5 225,2 321,6 289,7
257,5 225,4 321,5 289,8 257,5 225,4 193,1 321,4 289,8 257,5 225,4 193,3 321,4 289,7 257,5 225,5
193,3 161,1 321,3 289,8 257,5 225,4 193,4 161,2 321,3 289,7 257,5 225,5 193,3 161,4 321,2 289,8
257,5 225,4 193,4 161,5 321,3 289,8 257,6 225,5 193,4 161,3 321,3 289,8 257,5 225,5 193,4 161,5
321,2 289,8 257,6 225,4 193,5 161,6 -481,2 -385,1 -481,1 -417,1 -385,1 -481,1 -417,1 -385,2 -417,1
-385,4 -417,1 -385,4 -321,1 -385,5 -321,2 -385,5 -321,3 -385,5 -321,3 -289,1 -417,1 -385,3 -321,4
-289,2 -417,1 -385,1 -321,6 -289,2 417,1 -417,1 -385,2 -321,2 417,3 385,4 417,3 385,23 321,1 385,10
321,5 385,8 321,8 385,6 321,8 289,3 385,3 321,9 289,6 385,1 321,10 289,6 257,2 321,9 289,7 257,4
321,8 289,7 257,5 225,1 321,7 289,7 257,5 225,3 321,6 289,7 257,5 225,5 321,5 289,8 257,5 225,4
193,2 321,5 289,7 257,5 225,4 193,4 321,4 289,7 257,6 225,4 193,4 161,1 321,4 289,7 257,5 225,4
193,4 161,3 321,3 289,8 257,5 225,4 193,4 161,4 321,4 289,8 257,6 225,4 193,4 161,3 321,4 289,7
257,6 225,5 193,4 161,4 321,3 289,8 257,5 225,5 193,4 161,6 -481,2 -417,1 -481,1 -417,1 -385,1
-481,1 -417,1 -385,2 -417,2 -385,3 -417,1 -385,4 -321,1 -385,6 -321,1 -385,6 -321,2 -385,5 -321,3
-289,1 -417,1 -385,4 -321,4 -289,1 -481,1 -385,2 -321,6 -289,1 417,1 -481,1 -385,2 -321,2 417,4
385,3 417,4 385,34 321,4 385,9 321,7 385,7 321,8 289,2 385,5 321,8 289,5 385,3 321,9 289,6 257,1
385,1 321,9 289,7 257,3 321,9 289,7 257,5 321,8 289,7 257,5 225,2 321,7 289,7 257,5 225,4 321,7
289,7 257,5 225,4 193,1 321,6 289,7 257,5 225,4 193,3 321,5 289,7 257,5 225,5 193,3 161,1 321,5
289,7 257,5 225,4 193,4 161,2 321,4 289,7 257,5 225,5 193,3 161,4 321,5 289,8 257,5 225,5 193,4
161,2 321,5 289,7 257,6 225,5 193,4 161,3 -481,2 -417,1 -481,1 -417,1 -385,1 -481,1 -417,1 -385,2
-417,2 -385,3 -417,2 -385,4 -417,1 -385,5 -321,1 -385,6 -321,2 -385,6 -321,3 -481,1 -385,5 -321,3
-289,1 -481,1 -417,1 -385,3 -321,5 -289,1 -481,1 -417,1 -385,2 -321,2 417,4 385,2 417,6 385,34 321,2
385,10 321,6 385,8 321,8 289,1 385,6 321,9 289,3 385,4 321,9 289,6 385,3 321,9 289,6 257,2 385,1
321,9 289,7 257,4 321,9 289,7 257,5 225,1 321,9 289,6 257,5 225,3 321,8 289,6 257,5 225,5 321,7
289,7 257,5 225,4 193,2 321,6 289,7 257,5 225,4 193,4 321,6 289,7 257,5 225,4 193,4 161,1 321,6
289,6 257,5 225,4 193,4 161,3 321,6 289,8 257,5 225,5 193,4 161,1 321,6 289,7 257,6 225,4 193,5
161,2 -481,2 -417,1 -481,1 -417,1 -385,1 -481,1 -417,1 -385,2 -481,1 -417,1 -385,3 -417,2 -385,4
-417,1 -385,5 -321,1 -385,7 -321,1 -385,7 -321,2 -481,1 -385,5 -321,4 -481,1 -417,1 -385,4 -321,4
-289,1 -481,1 -417,1 -385,3 -321,2 417,4 385,1 481,1 417,6 385,6 417,2 385,26 321,1 385,12 321,4
385,10 321,7 385,8 321,8 289,2 385,6 321,8 289,5 385,4 321,9 289,6 257,1 385,3 321,9 289,6 257,3
385,1 321,10 289,6 257,5 321,10 289,6 257,5 225,2 321,9 289,6 257,5 225,4 321,8 289,7 257,5 225,4
193,1 321,8 289,6 257,5 225,4 193,3 321,7 289,7 257,4 225,5 193,3 161,1 321,7 289,6 257,5 225,4
193,4 161,2 321,8 289,7 257,5 225,5 193,4 -481,2 -417,1 -481,1 -417,2 -481,1 -417,2 -385,1 -481,1
-417,2 -385,2 -417,3 -385,3 -417,2 -385,5 -417,1 -385,6 -321,1 -385,7 -321,2 -481,1 -385,6 -321,3
-481,1 -417,1 -385,5 -321,3 -289,1 -481,1 -417,1 -385,4 -321,1 481,1 417,4 481,3 417,5 385,5 417,4
385,38 321,3 385,11 321,6 385,9 321,8 289,1 385,7 321,8 289,4 385,6 321,8 289,6 385,4 321,9 289,6
257,2 385,3 321,9 289,6 257,4 385,2 321,9 289,6 257,5 225,1 321,10 289,6 257,5 225,3 321,9 289,7
257,4 225,5 321,9 289,6 257,5 225,4 193,2 321,8 289,6 257,5 225,4 193,4 321,8 289,6 257,5 225,4
193,4 161,1 -481,2 -417,1 -481,2 -417,1 -481,2 -417,1 -385,1 -481,1 -417,2 -385,2 -481,1 -417,2
-385,3 -417,3 -385,4 -417,2 -385,5 -321,1 -385,8 -321,1 -481,1 -385,7 -321,2 -481,1 -417,1 -385,6
-321,3 -481,1 -417,1 -385,5 481,1 417,4 481,4 417,5 385,4 417,5 385,38 321,2 385,12 321,5 385,10
321,8 385,9 321,7 289,3 385,7 321,8 289,5 385,6 321,8 289,6 257,1 385,4 321,9 289,6 257,3 385,3
321,9 289,6 257,5 385,2 321,9 289,6 257,5 225,2 385,1 321,9 289,6 257,5 225,4 321,10 289,6 257,5
225,4 193,1 321,9 289,6 257,5 225,4 193,3 321,9 289,6 257,5 225,4 193,3 161,1 -481,5 -417,1 -481,2
-417,1 -385,1 -481,2 -417,1 -385,2 -481,1 -417,2 -385,3 -417,3 -385,4 -417,2 -385,14 -321,1 -481,1
-385,7 -321,2 -481,1 -417,1 -385,6 -321,3 -481,1 -417,2 -385,4 481,2 417,3 481,4 417,6 385,3 417,6
385,8 417,2 385,28 321,1 385,14 321,3 385,12 321,6 385,10 321,7 289,2 385,8 321,8 289,4 385,7 321,8
289,6 385,6 321,8 289,6 257,2 385,4 321,9 289,6 257,4 385,3 321,9 289,6 257,5 225,1 385,2 321,9
289,6 257,5 225,3 385,2 321,9 289,6 257,4 225,5 385,1 321,9 289,6 257,5 225,4 193,2 -481,5 -417,1
-481,2 -417,1 -385,1 -481,2 -417,2 -385,1 -481,1 -417,2 -385,3 -417,3 -385,4 -417,3 -385,13 -321,1
-481,1 -385,8 -321,1 -481,2 -385,7 -321,2 -481,2 -417,1 -385,4 481,3 417,2 481,5 417,6 385,2 417,7
385,7 417,4 385,42 321,2 385,13 321,5 385,11 321,7 289,1 385,9 321,8 289,3 385,8 321,8 289,5 385,7
321,8 289,5 257,2 385,6 321,8 289,6 257,3 385,5 321,8 289,6 257,4 225,1 385,4 321,8 289,6 257,5
225,2 385,3 321,9 289,5 257,5 225,4 385,2 321,9 289,6 257,5 225,4 193,1 -481,5 -417,1 -481,2 -417,2
-481,2 -417,2 -385,1 -481,2 -417,2 -385,2 -481,1 -417,3 -385,3 -417,3 -385,5 -417,1 -385,8 -481,1
-385,8 -321,1 -481,2 -385,7 -321,2 -481,2 -417,1 -385,4 481,3 417,2 481,6 417,6 385,1 481,1 417,7
385,6 417,5 385,10 417,1 385,31 321,1 385,14 321,4 385,12 321,7 385,10 321,8 289,2 385,9 321,8 289,4
385,8 321,8 289,5 257,1 385,7 321,8 289,5 257,3 385,6 321,8 289,6 257,4 385,5 321,8 289,6 257,5
225,1 385,4 321,8 289,6 257,5 225,3 -481,5 -417,1 -481,2 -417,2 -481,2 -417,2 -385,1 -481,2 -417,2
-385,2 -481,1 -417,3 -385,3 -417,4 -385,4 -417,2 -385,7 -481,1 -385,8 -321,1 -481,2 -385,8 -321,1
-481,2 -417,1 -385,4 481,4 417,1 481,7 417,6 481,2 417,7 385,5 417,6 385,9 417,2 385,46 321,3 385,13
321,6 385,12 321,7 289,1 385,10 321,8 289,3 385,9 321,8 289,5 385,8 321,8 289,5 257,2 385,7 321,8
289,5 257,4 385,6 321,8 289,6 257,4 225,1 385,5 321,8 289,6 257,5 225,2 -481,5 -417,1 -481,2 -417,2
-481,2 -417,2 -385,1 -481,2 -417,2 -385,2 -481,2 -417,2 -385,3 -417,4 -385,4 -417,3 -385,6 -481,1
-385,9 -481,2 -385,8 -321,1 -481,2 -417,1 -385,4 481,13 417,5 481,3 417,7 385,4 417,7 385,8 417,4
385,45 321,2 385,14 321,5 385,13 321,7 385,11 321,8 289,2 385,10 321,8 289,4 385,9 321,8 289,5 257,1
385,8 321,8 289,5 257,3 385,7 321,8 289,5 257,5 -481,9 -417,1 -481,3 -417,1 -385,1 -481,3 -417,2
-385,1 -481,2 -417,3 -385,2 -481,1 -417,3 -385,4 -417,3 -385,6 -481,1 -417,1 -385,8 -481,2 -385,8
-321,1 -481,2 -417,1 -385,4 481,13 417,5 481,4 417,7 385,3 417,8 385,7 417,5 385,11 417,1 385,33
321,1 385,15 321,4 385,14 321,6 385,12 321,7 289,2 385,11 321,7 289,4 385,10 321,7 289,6 385,9 321,7
289,6 257,2 385,8 321,8 289,5 257,4 -481,9 -417,1 -481,3 -417,2 -481,3 -417,2 -385,1 -481,2 -417,3
-385,2 -481,1 -417,4 -385,3 -417,4 -385,5 -481,1 -417,2 -385,7 -481,2 -385,9 -481,3 -385,4 481,14
417,4 481,5 417,7 385,2 417,9 385,6 417,6 385,10 417,3 385,48 321,3 385,15 321,5 385,13 321,7 289,1
385,12 321,7 289,3 385,11 321,7 289,5 385,10 321,7 289,6 257,1 -481,9 -417,1 -481,3 -417,2 -481,3
-417,2 -385,1 -481,3 -417,2 -385,2 -481,2 -417,3 -385,3 -417,4 -385,5 -481,1 -417,2 -385,7 -481,2
-385,9 -481,3 -385,4 481,15 417,3 481,6 417,7 385,1 481,1 417,9 385,5 417,7 385,9 417,4 385,48 321,2
385,16 321,4 385,14 321,7 385,13 321,7 289,2 385,12 321,7 289,4 385,11 321,7 289,5 257,1 -481,9
-417,1 -481,3 -417,2 -481,3 -417,2 -385,1 -481,3 -417,2 -385,2 -481,2 -417,3 -385,3 -417,5 -385,4
-481,1 -417,3 -385,6 -481,2 -417,1 -385,8 -481,3 -385,4 481,15 417,3 481,6 417,7 385,1 481,2 417,8
385,5 417,8 385,8 417,5 385,12 417,2 385,34 321,1 385,16 321,4 385,15 321,6 385,14 321,7 289,1
385,13 321,7 289,3 -481,9 -417,1 -481,3 -417,2 -481,3 -417,2 -385,1 -481,3 -417,3 -385,1 -481,2
-417,4 -385,2 -417,5 -385,4 -481,1 -417,3 -385,6 -481,2 -417,1 -385,8 -481,3 -385,4 481,16 417,2
481,7 417,7 481,3 417,8 385,4 417,8 385,8 417,6 385,11 417,3 385,51 321,3 385,16 321,5 385,15 321,6
289,1 385,14 321,6 289,3 -1,64 1,2 -1,8 1,4 -1,7 1,6 -1,6 1,8 -1,5 1,10 -1,5 1,11 -1,4 1,13 -1,3
1,15 -1,3 1,16 -1,2 1,18 -1,2 1,19 -1,2 1,20 -1,1 1,22 -1,1 1,20 -1,1 1,18 -1,1 1,17 -1,1 1,15 -1,1
1,14 -1,1 1,13 -1,1 1,12 -1,1 1,11 -1,1 1,10 -1,1 1,9 -1,1 1,8 -1,2 1,7 -1,2 1,6 -1,1 1,4 -1,1 1,4
-1,1 1,3 -1,1 1,3 -1,1 1,3 -1,1 1,3 -1,1 1,19 -131,75 131,3 -131,8 131,5 -131,7 131,7 -131,6 131,9
-131,6 131,10 -131,5 131,12 -131,4 131,14 -131,3 183,1 131,15 -131,3 131,17 -131,3 131,18 -131,2
183,1 131,19 -131,2 131,21 -131,2 131,20 -131,1 261,1 131,19 -131,1 261,1 131,17 -131,1 261,1 131,15
-131,1 261,1 131,14 -131,1 261,1 131,13 -131,1 261,1 131,12 -131,1 261,1 131,11 -131,1 261,1 131,10
-131,1 261,1 131,9 -183,1 261,1 131,8 -261,1 -131,1 131,8 -261,1 -131,1 131,7 -131,1 183,1 131,4
-131,1 183,1 131,4 -131,1 183,1 131,3 -131,1 183,1 131,3 -183,1 261,1 131,3 -183,1 261,1 131,3
-261,1 261,1 131,2 261,1 131,2 261,1 131,2 261,1 131,2 261,1 131,1 261,1 131,1 261,1 131,1 261,1
131,1 261,1 131,1 261,1 131,1 261,1 131,1 261,1 131,1 -131,76 131,2 -131,9 131,4 -131,8 131,6 -131,7
131,8 -131,6 183,1 131,9 -131,5 183,1 131,11 -131,5 131,13 -131,4 183,1 131,14 -131,4 131,16 -131,3
183,1 131,17 -131,3 183,1 131,18 -131,2 261,1 131,20 -131,2 183,1 131,21 -131,1 261,1 183,1 131,19
-131,1 261,1 183,1 131,17 -131,1 261,1 183,1 131,16 -131,1 261,1 183,1 131,14 -131,1 261,1 183,1
131,13 -131,1 261,1 183,1 131,12 -183,1 261,1 183,1 131,11 -183,1 261,1 183,1 131,10 -261,1 261,1
183,1 131,9 -261,1 261,1 183,1 131,8 -261,1 -183,1 183,1 131,8 -261,1 339,1 183,1 131,7 -183,1 261,1
131,5 -183,1 261,1 131,5 -183,1 261,1 131,4 -261,1 261,1 131,4 -261,1 261,1 131,4 -261,1 261,1 131,3
-261,1 261,1 131,3 261,1 183,1 131,2 261,1 131,3 261,1 131,2 261,1 131,2 261,1 183,1 131,1 261,1
183,1 131,1 261,1 183,1 131,1 261,1 183,1 131,1 261,1 183,1 131,1 261,1 131,1 -131,77 131,1 -131,10
131,3 -131,9 131,5 -131,8 131,7 -131,7 131,9 -131,6 183,1 131,10 -131,5 183,1 131,12 -131,5 183,1
131,13 -131,4 183,1 131,15 -131,3 261,1 183,1 131,16 -131,3 183,1 131,18 -131,2 261,1 183,1 131,19
-131,2 261,1 183,1 131,20 -131,1 261,2 183,1 131,19 -131,1 261,2 183,1 131,18 -131,1 261,2 183,1
131,16 -131,1 261,2 131,16 -183,1 261,2 131,14 -183,1 261,2 131,13 -261,1 261,2 183,1 131,11 -261,1
261,2 131,11 -261,1 261,2 131,10 -261,1 261,2 131,9 -261,1 339,1 261,1 131,9 -261,1 339,1 261,1
131,8 -183,1 261,1 183,1 131,5 -261,1 261,1 183,1 131,5 -261,1 261,1 183,1 131,4 -261,1 261,1 183,1
131,4 -261,1 261,1 183,1 131,4 -261,1 261,1 183,1 131,3 -261,1 261,1 183,1 131,3 261,1 183,1 131,3
261,1 183,1 131,3 261,1 183,1 131,2 261,1 183,1 131,2 261,1 183,1 131,2 261,1 183,1 131,2 261,1
183,1 131,2 261,1 183,1 131,2 261,1 183,1 131,1 -131,89 131,2 -131,10 131,4 -131,9 131,6 -131,8
131,8 -131,7 183,1 131,9 -131,6 183,1 131,11 -131,5 183,2 131,12 -131,5 183,1 131,14 -131,4 261,1
183,1 131,15 -131,3 261,1 183,1 131,17 -131,2 261,2 183,1 131,18 -131,2 261,2 183,1 131,19 -131,2
261,2 183,1 131,20 -183,1 -131,1 261,1 183,2 131,18 -183,1 261,2 183,1 131,17 -183,1 261,2 183,1
131,16 -183,1 261,2 183,1 131,15 -261,1 -183,1 261,1 183,1 131,13 -261,2 261,1 183,1 131,12 -261,1
339,1 261,1 183,1 131,11 -261,1 339,1 261,1 183,1 131,10 -261,1 339,1 261,1 183,1 131,10 -261,1
339,1 261,1 183,1 131,9 -339,1 339,1 261,1 183,1 131,8 -261,1 261,2 183,1 131,6 -261,1 261,2 183,1
131,5 -261,1 261,2 183,1 131,5 -261,1 261,2 183,1 131,4 -261,1 261,2 183,1 131,4 -261,1 261,2 183,1
131,3 -261,1 261,2 183,1 131,3 261,2 183,1 131,3 261,2 183,1 131,3 261,2 183,1 131,2 261,2 183,1
131,2 -261,1 261,1 183,1 131,2 -261,1 261,1 183,1 131,2 -261,1 261,1 183,1 131,2 -261,1 261,1 183,1
131,2 -131,90 131,1 -131,11 131,3 -131,9 183,1 131,5 -131,8 183,1 131,7 -131,7 183,2 131,8 -131,7
183,1 131,10 -131,6 183,1 131,12 -131,5 183,2 131,13 -131,4 261,1 183,2 131,14 -131,3 261,2 183,1
131,16 -183,1 -131,1 261,2 183,2 131,17 -183,1 -131,1 261,2 183,2 131,18 -183,2 261,2 183,1 131,20
-183,2 261,2 183,1 131,19 -183,1 261,3 183,1 131,18 -261,1 261,3 183,1 131,16 -261,1 261,3 183,1
131,15 -261,2 261,2 183,1 131,14 -261,1 339,1 261,2 183,1 131,13 -261,1 339,1 261,2 183,1 131,11
-261,1 339,1 261,2 183,1 131,10 339,2 261,2 183,1 131,10 339,2 261,2 183,1 131,9 339,2 261,2 183,1
131,8 -261,1 261,2 183,1 131,7 -261,1 261,2 183,1 131,6 -261,1 261,2 183,1 131,6 -261,1 261,2 183,1
131,5 -261,1 261,2 183,1 131,5 -261,1 261,2 183,1 131,4 -261,1 261,2 183,1 131,4 261,2 183,1 131,4
261,2 183,1 131,3 261,2 183,1 131,3 261,2 183,1 131,3 -261,1 261,1 183,1 131,3 339,1 261,1 183,1
131,3 339,1 261,1 183,1 131,3 -131,90 131,1 -131,11 131,3 -131,10 131,5 -131,8 183,2 131,6 -131,8
183,1 131,8 -131,6 261,1 183,1 131,10 -131,5 261,1 183,2 131,11 -131,4 261,2 183,1 131,13 -183,1
-131,2 261,2 183,2 131,14 -183,1 -131,2 261,2 183,2 131,15 -183,2 261,3 183,1 131,17 -183,2 261,2
183,2 131,18 -183,1 261,3 183,2 131,19 -183,1 261,3 183,2 131,19 -183,1 261,3 183,1 131,19 -261,1
261,3 183,1 131,17 -261,1 261,3 183,1 131,16 -261,1 261,3 183,1 131,14 339,1 261,3 183,1 131,13
339,1 261,3 183,1 131,12 339,1 261,3 183,1 131,11 339,1 261,3 183,1 131,10 339,1 261,3 183,1 131,10
339,1 261,3 183,1 131,9 -261,1 261,2 183,2 131,6 -261,1 261,2 183,2 131,6 339,1 261,2 183,2 131,5
339,1 261,2 183,2 131,5 339,1 261,2 183,2 131,4 339,1 261,2 183,1 131,5 339,1 261,2 183,1 131,5
261,2 183,2 131,3 261,2 183,2 131,3 261,2 183,2 131,3 -131,66 -183,1 -131,23 131,1 -131,11 131,3
-131,9 183,1 131,5 -131,8 183,2 131,6 -131,7 183,2 131,8 -131,5 261,1 183,2 131,10 -131,4 261,2
183,2 131,11 -183,1 -131,2 261,2 183,2 131,13 -183,1 -131,1 261,3 183,2 131,14 -183,1 261,4 183,2
131,15 -183,1 261,3 183,2 131,17 -183,1 261,3 183,2 131,18 261,4 183,2 131,19 261,4 183,2 131,20
261,4 183,2 131,18 261,4 183,1 131,18 261,3 183,2 131,16 261,4 183,1 131,15 261,4 183,1 131,14 339,1
261,2 183,2 131,13 261,3 183,2 131,12 339,1 261,2 183,2 131,11 339,1 261,2 183,2 131,10 339,1 261,2
183,2 131,9 261,3 183,2 131,7 261,3 183,2 131,6 261,3 183,2 131,6 261,3 183,2 131,5 261,3 183,2
131,5 261,3 183,2 131,5 339,1 261,2 183,2 131,4 -131,66 -183,1 -131,11 -183,2 -131,10 183,1 -131,10
183,2 131,2 -131,9 183,2 131,4 -131,8 183,2 131,6 -131,6 261,1 183,2 131,8 -183,1 -131,3 261,2 183,3
131,9 -183,1 -131,2 261,3 183,2 131,11 -183,1 -131,1 261,3 183,3 131,12 -183,1 261,4 183,2 131,14
261,4 183,3 131,15 261,4 183,3 131,16 261,4 183,2 131,18 261,4 183,2 131,19 261,4 183,2 131,20 261,4
183,2 131,19 261,3 183,3 131,18 261,3 183,2 131,17 261,3 183,2 131,16 261,3 183,2 131,15 261,3 183,2
131,14 261,3 183,2 131,13 261,3 183,2 131,12 261,3 183,2 131,11 261,3 183,2 131,10 261,3 183,2 131,8
261,3 183,2 131,7 261,3 183,2 131,7 261,3 183,2 131,6 261,3 183,2 131,6 261,3 183,2 131,5 261,3
183,2 131,5 -131,3 -183,1 -131,2 -183,1 -131,48 -183,1 -131,10 -183,2 -131,10 -183,2 -131,10 183,1
-183,3 -131,7 183,2 131,2 -183,2 -131,7 183,2 131,4 -183,2 -131,5 261,1 183,2 131,6 -183,2 -131,3
261,2 183,2 131,8 -183,2 -131,2 261,2 183,3 131,9 -183,2 261,4 183,2 131,11 -183,1 261,4 183,3
131,12 261,5 183,2 131,14 261,4 183,3 131,15 261,4 183,3 131,16 261,4 183,3 131,17 261,4 183,2
131,19 261,4 183,2 131,20 261,3 183,3 131,20 261,3 183,3 131,18 261,3 183,3 131,17 261,3 183,3
131,16 261,3 183,3 131,14 261,3 183,3 131,13 261,3 183,2 131,13 261,3 183,2 131,12 261,3 183,2
131,12 261,3 183,2 131,11 261,3 183,2 131,8 261,3 183,2 131,8 261,3 183,2 131,7 261,3 183,2 131,7
261,3 183,2 131,6 261,3 183,2 131,6 261,3 183,2 131,5 -131,3 -183,1 -131,2 -183,2 -131,2 -183,2
-131,43 -183,2 -131,9 -183,2 -131,10 -183,3 -131,9 183,1 -183,3 -131,7 183,2 131,2 -183,3 -131,5
261,1 183,2 131,4 -183,3 -131,3 261,2 183,2 131,6 -183,3 -131,1 261,3 183,3 131,7 -183,2 -131,1
261,3 183,3 131,9 -183,2 261,4 183,3 131,10 261,5 183,3 131,12 261,5 183,3 131,13 261,4 183,3 131,15
261,4 183,3 131,16 261,4 183,3 131,17 261,4 183,3 131,18 261,4 183,2 131,20 261,3 183,3 131,21 261,3
183,3 131,19 261,3 183,3 131,18 261,3 183,3 131,16 261,3 183,3 131,15 261,3 183,3 131,14 261,3 183,3
131,13 261,3 183,3 131,12 261,3 183,3 131,11 261,3 183,3 131,10 261,3 183,2 131,9 261,3 183,2 131,8
261,3 183,2 131,8 261,3 183,2 131,7 261,3 183,2 131,7 -131,3 -183,1 -131,2 -183,2 -131,2 -183,3
-131,2 -183,4 -131,26 -183,1 -131,9 -183,2 -131,9 -183,3 -131,9 -183,3 -131,8 261,1 183,1 -183,3
-131,6 261,1 183,2 131,2 -183,3 -131,4 261,2 183,3 131,3 -183,3 -131,2 261,3 183,3 131,5 -183,3
261,4 183,3 131,7 -183,2 261,4 183,3 131,9 261,6 183,3 131,10 261,5 183,3 131,12 261,5 183,3 131,13
261,4 183,4 131,14 261,4 183,3 131,16 261,4 183,3 131,17 261,4 183,3 131,18 261,4 183,3 131,19 261,3
183,3 131,21 261,3 183,3 131,20 261,3 183,3 131,19 261,3 183,3 131,17 261,3 183,3 131,16 261,3 183,3
131,15 261,3 183,3 131,14 261,3 183,3 131,13 261,3 183,3 131,12 261,3 183,3 131,11 261,3 183,3 131,9
261,3 183,3 131,8 -131,3 -183,1 -131,2 -183,2 -131,2 -183,4 -131,1 -183,4 -131,2 -183,4 -131,20
-183,1 -131,9 -183,2 -131,9 -183,3 -131,9 -183,3 -131,8 261,1 183,1 -183,4 -131,4 261,2 183,3 131,1
-183,4 -131,2 261,3 183,3 131,3 -183,3 -131,1 261,4 183,3 131,5 -183,3 261,4 183,3 131,7 -183,1
261,5 183,4 131,8 261,6 183,3 131,10 261,5 183,4 131,11 261,5 183,3 131,13 261,4 183,4 131,14 261,4
183,4 131,15 261,4 183,3 131,17 261,4 183,3 131,18 261,4 183,3 131,19 261,3 183,4 131,20 261,3 183,4
131,20 261,3 183,3 131,19 261,3 183,3 131,18 261,3 183,3 131,17 261,3 183,3 131,16 261,3 183,3
131,15 261,3 183,3 131,14 261,3 183,3 131,13 261,3 183,3 131,12 261,3 183,3 131,10 -131,1 -183,1
-131,1 -183,2 -131,1 -183,2 -131,2 -183,4 -131,1 -183,4 -131,2 -183,4 -131,3 -183,3 -131,14 -183,1
-131,9 -183,2 -131,9 -183,3 -131,9 -183,3 -131,7 261,2 183,1 -183,4 -131,4 261,2 183,3 131,1 -183,4
-131,1 261,4 183,3 131,3 -183,3 261,5 183,3 131,5 -183,2 261,5 183,4 131,6 261,6 183,4 131,8 261,6
183,3 131,10 261,5 183,4 131,11 261,5 183,4 131,12 261,4 183,4 131,14 261,4 183,4 131,15 261,4 183,4
131,16 261,4 183,3 131,18 261,4 183,3 131,19 261,3 183,4 131,20 261,3 183,4 131,21 261,3 183,4
131,19 261,3 183,4 131,18 261,3 183,3 131,18 261,3 183,3 131,16 261,3 183,3 131,15 261,3 183,3
131,14 261,3 183,3 131,13 261,3 183,3 131,13 -131,1 -183,1 -131,1 -183,2 -131,1 -183,3 -131,1 -183,4
-131,1 -183,4 -131,2 -183,5 -131,2 -183,4 -131,4 -183,3 -131,6 -183,2 -131,8 -183,2 -131,9 -183,3
-131,9 -183,4 -131,5 261,3 183,1 -183,4 -131,3 261,3 183,3 131,1 -183,4 -131,1 261,4 183,4 131,2
-183,2 261,6 183,4 131,4 261,7 183,4 131,6 261,6 183,4 131,8 261,6 183,4 131,9 261,5 183,4 131,11
261,5 183,4 131,12 261,4 183,4 131,14 261,4 183,4 131,15 261,4 183,4 131,16 261,4 183,4 131,17 261,4
183,3 131,19 261,3 183,4 131,20 261,3 183,4 131,21 261,3 183,4 131,20 261,3 183,4 131,19 261,3 183,4
131,17 261,3 183,4 131,16 261,3 183,3 131,16 261,3 183,3 131,15 261,3 183,3 131,14 261,3 183,3
131,13 -131,1 -183,1 -131,1 -183,2 -131,1 -183,3 -131,1 -183,4 -131,1 -183,5 -131,1 -183,5 -131,2
-183,5 -131,3 -183,4 -131,5 -183,4 -131,6 -183,3 -131,8 -183,3 -131,8 261,1 -183,4 -131,4 261,4
183,1 -183,4 -131,2 261,4 183,4 -183,4 261,5 183,4 131,2 -183,1 261,7 183,4 131,4 261,7 183,4 131,6
261,6 183,4 131,8 261,6 183,4 131,9 261,5 183,4 131,11 261,5 183,4 131,12 261,4 183,5 131,13 261,4
183,4 131,15 261,4 183,4 131,16 261,4 183,4 131,17 261,4 183,4 131,18 261,3 183,4 131,20 261,3 183,4
131,21 261,3 183,4 131,21 261,3 183,4 131,19 261,3 183,4 131,18 261,3 183,4 131,17 261,3 183,4
131,16 261,3 183,4 131,15 261,3 183,4 131,14 261,3 183,4 131,13 -131,1 -183,1 -131,1 -183,2 -131,1
-183,3 -131,1 -183,4 -131,1 -183,5 -131,1 -183,5 -131,2 -183,5 -131,3 -183,5 -131,4 -183,4 -131,6
-183,4 -131,7 -183,3 -131,7 261,2 -183,4 -131,3 261,5 183,1 -183,5 261,5 183,4 -183,2 261,7 183,4
131,2 261,8 183,4 131,4 261,7 183,4 131,6 261,6 183,5 131,7 261,6 183,4 131,9 261,5 183,5 131,10
261,5 183,4 131,12 261,4 183,5 131,13 261,4 183,5 131,14 261,4 183,4 131,16 261,4 183,4 131,17 261,4
183,4 131,18 261,3 183,5 131,19 261,3 183,4 131,21 261,3 183,4 131,22 261,3 183,4 131,20 261,3 183,4
131,19 261,3 183,4 131,18 261,3 183,4 131,17 261,3 183,4 131,15 261,3 183,4 131,15 261,3 183,4
131,14 -131,1 -183,4 -131,1 -183,3 -131,1 -183,4 -131,1 -183,5 -131,1 -183,5 -131,2 -183,6 -131,2
-183,5 -131,4 -183,5 -131,5 -183,4 -131,7 -183,4 -131,5 261,3 -183,4 -131,3 261,5 183,1 -183,4 261,6
183,4 -183,1 261,8 183,4 131,2 261,8 183,5 131,3 261,7 183,5 131,5 261,6 183,5 131,7 261,6 183,4
131,9 261,5 183,5 131,10 261,5 183,4 131,12 261,4 183,5 131,13 261,4 183,5 131,14 261,4 183,4 131,16
261,4 183,4 131,17 261,4 183,4 131,18 261,3 183,5 131,19 261,3 183,5 131,20 261,3 183,4 131,22 261,3
183,4 131,21 261,3 183,4 131,20 261,3 183,4 131,18 261,3 183,4 131,17 261,3 183,4 131,16 261,3 183,4
131,15 261,3 183,4 131,14 -131,1 -183,5 -261,1 -183,7 -131,1 -183,5 -131,1 -183,6 -131,1 -183,6
-131,2 -183,6 -131,3 -183,5 -131,5 -183,5 -131,6 -183,4 -131,5 261,3 -183,4 -131,2 261,6 183,1
-183,3 261,7 183,4 261,9 183,5 131,1 261,8 183,5 131,3 261,7 183,5 131,5 261,6 183,5 131,7 261,6
183,5 131,8 261,5 183,5 131,10 261,5 183,5 131,11 261,4 183,5 131,13 261,4 183,5 131,14 261,4 183,5
131,15 261,4 183,4 131,17 261,4 183,4 131,18 261,4 183,4 131,19 261,3 183,5 131,20 261,3 183,5
131,21 261,3 183,5 131,21 261,3 183,5 131,19 261,3 183,4 131,19 261,3 183,4 131,18 261,3 183,4
131,17 261,3 183,4 131,16 261,3 183,4 131,15 -183,3 -261,1 -183,2 -261,1 -183,7 -131,1 -183,5 -131,1
-183,6 -131,1 -183,6 -131,2 -183,6 -131,3 -183,6 -131,4 -261,1 -183,4 -131,6 -261,1 -183,4 -131,3
261,4 -183,5 261,7 183,1 -183,2 261,9 183,3 261,9 183,5 131,1 261,8 183,5 131,3 261,7 183,6 131,4
261,7 183,5 131,6 261,6 183,5 131,8 261,5 183,6 131,9 261,5 183,5 131,11 261,5 183,5 131,12 261,4
183,5 131,14 261,4 183,5 131,15 261,4 183,5 131,16 261,4 183,5 131,17 261,4 183,4 131,19 261,4 183,4
131,20 261,4 183,4 131,21 261,4 183,4 131,22 261,4 183,4 131,20 261,4 183,4 131,19 261,3 183,5
131,18 261,3 183,5 131,17 261,3 183,5 131,16 -183,3 -261,1 -183,2 -261,1 -183,3 -261,1 -183,9 -131,1
-183,6 -131,1 -183,7 -131,1 -183,7 -131,2 -261,1 -183,6 -131,3 -261,1 -183,5 -131,5 -261,2 -183,4
-131,2 261,4 -183,5 261,7 183,1 -183,2 261,9 183,3 261,10 183,5 261,9 183,5 131,2 261,8 183,5 131,4
261,7 183,5 131,6 261,6 183,6 131,7 261,6 183,5 131,9 261,5 183,6 131,10 261,5 183,5 131,12 261,5
183,5 131,13 261,5 183,5 131,14 261,4 183,5 131,16 261,4 183,5 131,17 261,4 183,5 131,18 261,4 183,5
131,19 261,4 183,5 131,20 261,4 183,4 131,22 261,4 183,5 131,20 261,4 183,4 131,20 261,4 183,4
131,19 261,4 183,4 131,18 261,4 183,4 131,17 -183,1 -261,1 -183,1 -261,1 -183,2 -261,2 -183,2 -261,2
-183,3 -261,1 -183,11 -131,1 -183,7 -131,1 -183,7 -131,2 -261,1 -183,7 -131,2 -261,2 -183,5 -131,4
-261,2 -183,5 -131,1 261,4 -261,2 -183,3 261,8 -261,1 -183,1 261,10 183,2 261,10 183,5 261,9 183,5
131,2 261,8 183,6 131,3 261,8 183,5 131,5 261,7 183,5 131,7 261,6 183,6 131,8 261,6 183,5 131,10
261,6 183,5 131,11 261,5 183,6 131,12 261,5 183,5 131,14 261,5 183,5 131,15 261,5 183,5 131,16 261,4
183,6 131,17 261,4 183,5 131,19 261,4 183,5 131,20 261,4 183,5 131,21 261,4 183,5 131,22 261,4 183,5
131,20 261,4 183,5 131,19 261,4 183,5 131,18 -183,1 -261,1 -183,1 -261,2 -183,1 -261,2 -183,2 -261,3
-183,2 -261,2 -183,18 -131,1 -183,8 -131,1 -261,1 -183,7 -131,2 -261,2 -183,6 -131,3 -261,3 -183,5
261,4 -261,3 -183,2 261,8 -261,1 339,1 261,10 183,2 261,11 183,4 261,10 183,5 131,1 261,9 183,5
131,3 261,8 183,6 131,4 261,7 183,6 131,6 261,7 183,5 131,8 261,6 183,6 131,9 261,6 183,6 131,10
261,6 183,5 131,12 261,5 183,6 131,13 261,5 183,6 131,14 261,5 183,5 131,16 261,5 183,5 131,17 261,5
183,5 131,18 261,5 183,5 131,19 261,5 183,5 131,20 261,5 183,4 131,22 261,5 183,4 131,21 261,5 183,4
131,20 261,5 183,4 131,19 -183,1 -261,1 -183,1 -261,2 -183,1 -261,3 -183,1 -261,4 -183,1 -261,4
-183,2 -261,2 -183,12 -131,1 -183,8 -131,1 -261,1 -183,8 -131,1 -261,2 -183,7 -131,2 -261,3 -183,5
261,4 -261,3 -183,1 339,1 261,8 339,2 261,11 183,1 261,11 183,4 261,10 183,6 261,9 183,6 131,2 261,9
183,5 131,4 261,8 183,6 131,5 261,7 183,6 131,7 261,7 183,6 131,8 261,6 183,6 131,10 261,6 183,6
131,11 261,6 183,5 131,13 261,6 183,5 131,14 261,5 183,6 131,15 261,5 183,6 131,16 261,5 183,5
131,18 261,5 183,5 131,19 261,5 183,5 131,20 261,5 183,5 131,21 261,5 183,5 131,21 261,5 183,5
131,20 -183,1 -261,4 -183,1 -261,3 -183,1 -261,4 -183,1 -261,4 -183,2 -261,4 -183,3 -261,2 -183,14
-131,1 -261,1 -183,8 -131,1 -261,2 -183,7 -131,2 -261,3 -183,4 339,1 261,4 -261,3 339,2 261,8 339,2
261,11 183,1 261,12 183,3 261,11 183,5 261,10 183,5 131,2 261,9 183,6 131,3 261,8 183,6 131,5 261,8
183,5 131,7 261,7 183,6 131,8 261,7 183,6 131,9 261,7 183,5 131,11 261,6 183,6 131,12 261,6 183,6
131,13 261,6 183,5 131,15 261,6 183,5 131,16 261,6 183,5 131,17 261,5 183,6 131,18 261,5 183,5
131,20 261,5 183,5 131,21 261,5 183,5 131,21 261,5 183,5 131,20 -261,5 -183,1 -261,3 -183,1 -261,4
-183,1 -261,5 -183,1 -261,5 -183,2 -261,4 -183,4 -261,3 -183,5 -131,1 -261,1 -183,8 -131,1 -261,2
-183,8 339,1 -261,3 -183,3 339,2 261,4 -261,1 339,4 261,8 339,2 261,25 183,2 261,11 183,5 261,10
183,6 131,1 261,9 183,6 131,3 261,9 183,6 131,4 261,8 183,6 131,6 261,8 183,6 131,7 261,7 183,6
131,9 261,7 183,6 131,10 261,7 183,5 131,12 261,6 183,6 131,13 261,6 183,6 131,14 261,6 183,6 131,15
261,6 183,5 131,17 261,6 183,5 131,18 261,6 183,5 131,19 261,6 183,5 131,20 261,6 183,5 131,20 261,6
183,4 131,20 -261,9 -183,1 -261,4 -183,1 -261,5 -183,1 -261,5 -183,2 -261,5 -183,3 -261,4 -183,5
-261,3 -183,6 -131,1 -261,2 -183,7 339,2 -261,3 -183,2 339,3 261,4 339,5 261,8 339,2 261,25 183,2
261,12 183,4 261,11 183,5 131,1 261,10 183,6 131,2 261,9 183,6 131,4 261,9 183,5 131,6 261,8 183,6
131,7 261,8 183,6 131,8 261,7 183,6 131,10 261,7 183,6 131,11 261,7 183,6 131,12 261,7 183,5 131,14
261,6 183,6 131,15 261,6 183,6 131,16 261,6 183,6 131,17 261,6 183,5 131,19 261,6 183,5 131,20 261,6
183,5 131,20 -261,14 -183,1 -261,5 -183,1 -261,5 -183,2 -261,6 -183,2 -261,5 -183,4 -261,4 -183,6
-261,3 -183,6 339,2 -261,3 -183,1 339,4 261,4 339,5 261,8 339,2 261,26 183,1 261,13 183,3 261,11
183,6 261,10 183,6 131,2 261,10 183,6 131,3 261,9 183,6 131,5 261,8 183,6 131,7 261,8 183,6 131,8
261,8 183,6 131,9 261,7 183,6 131,11 261,7 183,6 131,12 261,7 183,6 131,13 261,7 183,5 131,15 261,7
183,5 131,16 261,7 183,5 131,17 261,6 183,6 131,18 261,6 183,6 131,19 261,6 183,5 131,20 -261,14
-183,1 -261,5 -183,1 -261,6 -183,1 -261,6 -183,2 -261,6 -183,3 -261,5 -183,5 -261,4 -183,4 339,3
-261,2 339,6 261,4 339,5 261,8 339,2 261,26 183,1 261,13 183,3 261,12 183,5 261,11 183,6 131,1
261,10 183,6 131,3 261,9 183,6 131,5 261,9 183,6 131,6 261,8 183,7 131,7 261,8 183,6 131,9 261,8
183,6 131,10 261,8 183,5 131,12 261,7 183,6 131,13 261,7 183,6 131,14 261,7 183,6 131,15 261,7 183,5
131,17 261,7 183,5 131,18 261,7 183,5 131,19 261,7 183,5 131,19 -261,20 -183,1 -261,6 -183,1 -261,6
-183,2 -261,6 -183,3 -261,6 -183,4 -261,5 -183,2 339,12 261,4 339,5 261,8 339,2 261,26 183,1 261,13
183,3 261,12 183,5 261,11 183,6 131,1 261,10 183,7 131,2 261,10 183,6 131,4 261,9 183,6 131,6 261,9
183,6 131,7 261,8 183,7 131,8 261,8 183,6 131,10 261,8 183,6 131,11 261,8 183,6 131,12 261,7 183,6
131,14 261,7 183,6 131,15 261,7 183,6 131,16 261,7 183,6 131,17 261,7 183,6 131,18 -261,20 -183,1
-261,6 -183,1 -261,7 -183,1 -261,7 -183,2 -261,6 -183,4 -261,5 339,14 261,4 339,5 261,8 339,2 261,41
183,2 261,13 183,4 261,12 183,6 261,11 183,6 131,2 261,10 183,6 131,4 261,10 183,6 131,5 261,9 183,6
131,7 261,9 183,6 131,8 261,9 183,6 131,9 261,8 183,6 131,11 261,8 183,6 131,12 261,8 183,6 131,13
261,8 183,6 131,14 261,8 183,5 131,16 261,7 183,6 131,17 261,7 183,6 131,18 -261,27 -183,1 -261,7
-183,1 -261,7 -183,2 -261,7 -183,2 339,1 -261,4 339,15 261,4 339,5 261,8 339,2 261,41 183,2 261,13
183,4 261,12 183,6 261,12 183,5 131,2 261,11 183,6 131,3 261,10 183,6 131,5 261,10 183,6 131,6 261,9
183,6 131,8 261,9 183,6 131,9 261,9 183,6 131,10 261,8 183,6 131,12 261,8 183,6 131,13 261,8 183,6
131,14 261,8 183,6 131,15 261,8 183,6 131,16 261,8 183,5 131,18 -261,3 -339,1 -261,23 -183,1 -261,7
-183,1 -261,7 -183,2 -261,8 -183,1 339,1 -261,3 339,16 261,4 339,5 261,8 339,2 261,42 183,1 261,14
183,3 261,13 183,5 261,12 183,6 131,1 261,11 183,6 131,3 261,11 183,6 131,4 261,10 183,6 131,6
261,10 183,6 131,7 261,9 183,7 131,8 261,9 183,6 131,10 261,9 183,6 131,11 261,9 183,6 131,12 261,8
183,6 131,14 261,8 183,6 131,15 261,8 183,6 131,16 261,8 183,6 131,17 -261,1 -339,1 -261,1 -339,1
-261,2 -339,1 -261,28 -183,1 -261,8 -183,1 -339,1 -261,7 -183,1 339,1 -261,3 339,17 261,3 339,6
261,7 339,4 261,10 339,1 261,29 183,1 261,15 183,2 261,14 183,4 261,13 183,6 261,12 183,6 131,2
261,12 183,6 131,3 261,11 183,6 131,5 261,11 183,6 131,6 261,10 183,6 131,8 261,10 183,6 131,9 261,9
183,7 131,10 261,9 183,6 131,12 261,9 183,6 131,13 261,9 183,6 131,14 261,9 183,6 131,15 261,9 183,5
131,17 -261,1 -339,1 -261,1 -339,1 -261,2 -339,1 -261,37 -183,1 -339,1 -261,8 339,1 -339,1 -261,2
339,18 261,2 339,7 261,6 339,5 261,9 339,2 261,44 183,2 261,14 183,4 261,14 183,5 261,13 183,6 131,1
261,12 183,6 131,3 261,12 183,6 131,4 261,11 183,6 131,6 261,11 183,6 131,7 261,11 183,6 131,8
261,10 183,6 131,10 261,10 183,6 131,11 261,10 183,6 131,12 261,10 183,6 131,13 261,9 183,6 131,15
261,9 183,6 131,16 -261,1 -339,1 -261,1 -339,2 -261,1 -339,2 -261,2 -339,1 -261,33 -183,1 -339,1
-261,8 339,1 -339,2 -261,1 339,19 261,1 339,8 261,5 339,6 261,8 339,3 261,12 339,1 261,31 183,1
261,15 183,3 261,14 183,5 261,14 183,6 261,13 183,6 131,2 261,12 183,6 131,4 261,12 183,6 131,5
261,11 183,7 131,6 261,11 183,6 131,8 261,11 183,6 131,9 261,11 183,6 131,10 261,10 183,6 131,12
261,10 183,6 131,13 261,10 183,6 131,14 261,10 183,6 131,15 -339,2 -261,1 -339,2 -261,1 -339,2
-261,2 -339,2 -261,3 -339,1 -261,29 -339,1 -261,8 339,1 -339,2 -261,1 339,19 261,1 339,9 261,4 339,7
261,7 339,4 261,11 339,2 261,47 183,2 261,15 183,4 261,14 183,6 261,14 183,6 131,1 261,13 183,6
131,3 261,13 183,6 131,4 261,12 183,6 131,6 261,12 183,6 131,7 261,11 183,7 131,8 261,11 183,6
131,10 261,11 183,6 131,11 261,11 183,6 131,12 261,11 183,6 131,13 261,10 183,6 131,15 -339,5 -261,1
-339,2 -261,2 -339,3 -261,2 -339,1 -261,29 -339,1 -261,8 339,1 -339,2 -261,1 339,30 261,3 339,7
261,7 339,5 261,10 339,3 261,13 339,1 261,32 183,2 261,16 183,3 261,15 183,5 261,14 183,6 131,1
261,14 183,6 131,2 261,13 183,6 131,4 261,13 183,6 131,5 261,12 183,7 131,6 261,12 183,6 131,8
261,12 183,6 131,9 261,11 183,7 131,10 261,11 183,6 131,12 261,11 183,6 131,13 261,11 183,6 131,14
-339,5 -261,1 -339,3 -261,1 -339,3 -261,2 -339,2 -261,28 -339,1 -261,8 339,1 -339,2 -261,1 339,31
261,2 339,8 261,6 339,6 261,9 339,4 261,12 339,2 261,15 339,1 261,16 183,1 261,16 183,3 261,16 183,4
261,15 183,6 261,14 183,6 131,2 261,14 183,6 131,3 261,13 183,7 131,4 261,13 183,6 131,6 261,13
183,6 131,7 261,12 183,6 131,9 261,12 183,6 131,10 261,12 183,6 131,11 261,12 183,6 131,12 261,12
183,6 131,13 261,11 183,6 131,14 -339,9 -261,1 -339,4 -261,1 -339,4 -261,2 -339,2 -261,22 -339,1
-261,8 339,1 -339,2 -261,1 339,31 261,2 339,9 261,5 339,7 261,8 339,5 261,11 339,3 261,14 339,2
261,33 183,2 261,16 183,4 261,15 183,6 261,15 183,6 131,1 261,14 183,7 131,2 261,14 183,6 131,4
261,13 183,7 131,5 261,13 183,6 131,7 261,13 183,6 131,8 261,13 183,6 131,9 261,12 183,7 131,10
261,12 183,6 131,12 261,12 183,6 131,13 261,12 183,6 131,13 -339,9 -261,1 -339,4 -261,1 -339,4
-261,2 -339,3 -261,21 -339,1 -261,8 339,1 -339,2 -261,1 339,32 261,1 339,10 261,4 339,8 261,7 339,6
261,10 339,4 261,13 339,3 261,15 339,1 261,17 183,1 261,17 183,3 261,16 183,5 261,15 183,7 261,15
183,6 131,2 261,14 183,7 131,3 261,14 183,6 131,5 261,14 183,6 131,6 261,13 183,7 131,7 261,13 183,6
131,9 261,13 183,6 131,10 261,13 183,6 131,11 261,13 183,6 131,12 261,12 183,6 131,13 -339,9 -261,1
-339,4 -261,1 -339,4 -261,2 -339,4 -261,3 -339,2 -261,15 -339,1 -261,8 339,1 -339,2 -261,1 339,43
261,4 339,8 261,7 339,7 261,9 339,5 261,12 339,3 261,15 339,2 261,16 183,1 339,1 261,16 183,3 261,17
183,4 261,16 183,6 261,16 183,6 131,1 261,15 183,6 131,3 261,15 183,6 131,4 261,14 183,7 131,5
261,14 183,6 131,7 261,14 183,6 131,8 261,13 183,7 131,9 261,13 183,6 131,11 261,13 183,6 131,12
261,13 183,6 131,12 -339,14 -261,1 -339,5 -261,1 -339,4 -261,3 -339,3 -261,5 -339,1 -261,8 -339,1
-261,8 339,1 -339,2 -261,1 339,44 261,3 339,9 261,6 339,7 261,9 339,6 261,11 339,4 261,14 339,3
261,16 339,2 261,16 183,2 339,1 261,16 183,4 261,17 183,5 261,16 183,6 131,1 261,16 183,6 131,2
261,15 183,7 131,3 261,15 183,6 131,5 261,14 183,7 131,6 261,14 183,7 131,7 261,14 183,6 131,9
261,14 183,6 131,10 261,14 183,6 131,11 261,13 183,7 131,11 -339,14 -261,1 -339,5 -261,1 -339,5
-261,2 -339,4 -261,4 -339,3 -261,6 -339,1 -261,8 339,1 -339,2 -261,1 339,45 261,2 339,10 261,5 339,8
261,8 339,6 261,11 339,5 261,13 339,4 261,15 339,3 261,16 183,1 339,2 261,16 183,3 339,1 261,16
183,5 261,17 183,6 261,16 183,7 131,1 261,16 183,6 131,3 261,15 183,7 131,4 261,15 183,6 131,6
261,15 183,6 131,7 261,14 183,7 131,8 261,14 183,7 131,9 261,14 183,6 131,11 -339,14 -261,1 -339,5
-261,1 -339,5 -261,2 -339,5 -261,3 -339,4 -261,5 -339,2 -261,7 339,1 -339,2 -261,1 339,45 261,2
339,10 261,5 339,9 261,7 339,7 261,10 339,6 261,12 339,4 261,15 339,3 261,16 183,1 339,2 261,16
183,3 339,2 261,16 183,4 339,1 261,16 183,6 339,1 261,16 183,6 131,1 261,16 183,7 131,2 261,16 183,6
131,4 261,15 183,7 131,5 261,15 183,7 131,6 261,15 183,6 131,8 339,1 261,14 183,6 131,9 339,1 261,13
183,7 131,10 -339,20 -261,1 -339,5 -261,2 -339,5 -261,3 -339,4 -261,5 -339,3 -261,6 339,1 -339,2
-261,1 339,46 261,1 339,11 261,4 339,9 261,7 339,8 261,9 339,6 261,12 339,5 261,14 339,4 261,16
339,3 261,16 183,2 339,2 261,16 183,4 339,2 261,16 183,5 339,2 261,15 183,7 339,1 261,16 183,6 131,2
339,1 261,15 183,7 131,3 339,1 261,15 183,6 131,5 339,1 261,15 183,6 131,6 339,1 261,14 183,7 131,7
339,1 261,14 183,7 131,8 -339,20 -261,1 -339,6 -261,1 -339,6 -261,2 -339,5 -261,4 -339,4 -261,5
339,1 -339,3 339,59 261,3 339,10 261,6 339,8 261,9 339,7 261,11 339,6 261,13 339,5 261,15 339,4
261,16 183,1 339,3 261,16 183,3 339,3 261,15 183,5 339,2 261,16 183,6 339,2 261,15 183,7 131,1 339,2
261,15 183,6 131,3 339,2 261,14 183,7 131,4 339,1 261,15 183,7 131,5 339,1 261,15 183,6 131,7
-339,20 -261,1 -339,6 -261,1 -339,6 -261,2 -339,6 -261,3 -339,5 -261,4 339,1 -339,3 339,60 261,2
339,11 261,5 339,9 261,8 339,8 261,10 339,6 261,13 339,5 261,15 339,5 261,15 183,1 339,4 261,15
183,3 339,3 261,16 183,4 339,3 261,15 183,6 339,2 261,16 183,6 131,1 339,2 261,15 183,7 131,2 339,2
261,15 183,7 131,3 339,2 261,15 183,6 131,5 -339,27 -261,1 -339,6 -261,2 -339,6 -261,3 -339,5 -261,4
339,1 -339,3 339,60 261,2 339,11 261,5 339,10 261,7 339,8 261,10 339,7 261,12 339,6 261,14 339,5
261,16 339,4 261,16 183,2 339,4 261,15 183,4 339,3 261,16 183,5 339,3 261,15 183,7 339,3 261,15
183,6 131,2 339,3 261,14 183,7 131,3 339,2 261,15 183,7 131,4 -339,27 -261,1 -339,7 -261,1 -339,7
-261,2 -339,6 -261,3 339,1 -339,3 339,61 261,1 339,12 261,4 339,10 261,7 339,9 261,9 339,8 261,11
339,7 261,13 339,6 261,15 339,5 261,15 183,2 339,4 261,16 183,3 339,4 261,15 183,5 339,4 261,15
183,6 339,3 261,15 183,7 131,1 339,3 261,15 183,7 131,2 -339,27 -261,1 -339,7 -261,1 -339,7 -261,2
-339,6 -261,3 339,1 -339,3 339,61 261,1 339,13 261,3 339,11 261,6 339,9 261,9 339,8 261,11 339,7
261,13 339,6 261,15 339,6 261,15 183,1 339,5 261,15 183,3 339,4 261,16 183,4 339,4 261,15 183,6
339,4 261,15 183,6 131,1 -339,27 -261,1 -339,7 -261,1 -339,7 -261,2 -339,7 -261,2 339,1 -339,3
339,75 261,3 339,11 261,6 339,10 261,8 339,9 261,10 339,8 261,12 339,7 261,14 339,6 261,15 183,1
339,5 261,16 183,2 339,5 261,15 183,4 339,5 261,15 183,5 339,4 261,15 183,7 -339,35 -261,1 -339,7
-261,2 -339,7 -261,2 339,1 -339,3 339,76 261,2 339,12 261,5 339,11 261,7 339,9 261,10 339,8 261,12
339,7 261,14 339,7 261,15 339,6 261,15 183,2 339,5 261,16 183,3 339,5 261,15 183,5 -339,35 -261,1
-339,8 -261,1 -339,8 -261,1 339,1 -339,3 339,76 261,2 339,13 261,4 339,11 261,7 339,10 261,9 339,9
261,11 339,8 261,13 339,7 261,15 339,6 261,16 183,1 339,6 261,15 183,3 -339,35 -261,1 -339,8 -261,1
-339,8 -261,1 339,1 -339,3 339,77 261,1 339,13 261,4 339,12 261,6 339,10 261,9 339,9 261,11 339,8
261,13 339,8 261,14 339,7 261,15 183,1 339,6 261,16 183,2 -339,44 -261,1 -339,8 -261,1 339,1 -339,3
339,77 261,1 339,14 261,3 339,12 261,6 339,11 261,8 339,10 261,10 339,9 261,12 339,8 261,14 339,7
261,16 -339,44 -261,1 -339,8 -261,1 339,1 -339,3 339,92 261,3 339,13 261,5 339,12 261,7 339,10
261,10 339,9 261,12 339,9 261,13 -339,44 -261,1 -339,9 339,1 -339,3 339,93 261,2 339,13 261,5 339,12
261,7 339,11 261,9 339,10 261,11 339,9 261,13 -339,44 -261,1 -339,9 339,1 -339,3 339,93 261,2 339,14
261,4 339,13 261,6 339,12 261,8 339,10 261,11 -339,54 339,1 -339,3 339,94 261,1 339,14 261,4 339,13
261,6 339,12 261,8 -339,54 339,1 -339,3 339,94 261,1 339,15 261,3 339,14 261,5 339,12 261,8 -339,54
339,1 -339,3 339,94 261,1 339,15 261,3 339,14 261,5 -339,54 339,1 -339,3 339,111 261,2 339,14 261,5
1,324 41,1622 57,1 41,3 57,1 41,3 81,1 41,3 81,1 41,2 81,1 41,2 81,1 41,2 105,1 41,2 105,1 41,2
105,1 41,1 105,1 41,432 57,1 41,4 81,1 41,3 81,1 41,3 81,1 41,3 81,1 41,3 105,1 41,2 105,1 41,2
105,1 41,2 105,1 57,1 41,1 105,1 57,1 41,439 57,1 41,4 81,1 41,4 81,1 41,4 81,1 41,4 105,1 41,3
105,1 57,1 41,2 105,1 57,1 41,2 105,1 57,1 41,2 105,1 57,1 41,1 105,1 57,1 41,434 57,1 41,5 57,1
41,5 81,1 41,5 81,1 41,4 81,1 57,1 41,3 105,1 57,1 41,3 105,1 57,1 41,3 105,1 57,1 41,2 105,1 57,1
41,2 105,1 81,1 41,2 105,1 81,1 41,438 57,1 41,6 57,1 41,5 81,1 41,5 81,1 41,5 81,1 57,1 41,4 105,1
57,1 41,4 105,1 81,1 41,3 105,1 81,1 41,3 105,1 81,1 41,3 105,1 81,1 41,3 105,1 81,1 41,2 105,1 81,1
41,431 57,1 41,7 57,1 41,7 57,1 41,6 81,1 41,6 81,1 41,6 81,1 57,1 41,4 105,1 57,1 41,4 105,1 81,1
41,4 105,1 81,1 41,4 105,1 81,1 41,3 105,1 81,1 57,1 41,2 105,1 81,1 57,1 41,2 105,1 81,1 57,1
41,421 57,1 41,8 57,1 41,8 57,1 41,7 57,1 41,7 81,1 41,7 81,1 57,1 41,5 81,1 57,1 41,5 81,1 57,1
41,5 105,1 81,1 41,5 105,1 81,1 57,1 41,3 105,1 81,1 57,1 41,3 105,1 81,1 57,1 41,3 105,1 81,1 57,1
41,3 105,1 81,1 57,1 41,405 57,1 41,10 57,1 41,9 57,1 41,9 57,1 41,8 81,1 41,8 81,1 41,7 81,1 57,1
41,6 81,1 57,1 41,6 81,1 57,1 41,5 105,1 81,1 41,5 105,1 81,1 57,1 41,4 105,1 81,1 57,1 41,4 105,1
81,1 57,1 41,3 105,1 81,1 57,1 41,3 105,1 81,1 57,1 41,3 57,1 41,397 57,1 41,11 57,1 41,10 57,1
41,10 57,1 41,9 81,1 41,9 81,1 57,1 41,7 81,1 57,1 41,7 81,1 57,1 41,6 81,1 57,1 41,6 81,2 57,1 41,5
105,1 81,1 57,1 41,4 105,1 81,1 57,1 41,4 105,1 81,1 57,1 41,4 105,1 81,2 41,4 105,1 81,2 41,3 105,2
81,1 41,3 57,3 41,2 57,1 41,382 57,1 41,12 57,1 41,11 57,1 41,11 57,1 41,10 81,1 57,1 41,8 81,1 57,1
41,8 81,1 57,1 41,7 81,1 57,1 41,7 81,1 57,1 41,7 81,2 57,1 41,5 105,1 81,1 57,1 41,5 105,1 81,1
57,1 41,5 105,1 81,1 57,1 41,5 105,1 81,2 41,4 105,2 81,1 41,4 105,2 81,1 41,4 57,3 41,2 57,1 41,2
57,1 41,367 57,1 41,13 57,1 41,12 57,1 41,11 57,1 41,11 57,1 41,10 81,1 57,1 41,9 81,1 57,1 41,8
81,1 57,1 41,8 81,1 57,1 41,7 81,1 57,2 41,6 81,2 57,1 41,6 105,1 81,1 57,1 41,5 105,1 81,1 57,1
41,5 105,1 81,1 57,1 41,5 105,1 81,2 41,5 105,1 81,2 41,4 57,4 41,1 57,1 41,2 57,1 41,370 57,1 41,13
57,1 41,12 57,1 41,12 57,1 41,11 57,1 41,10 81,1 57,1 41,9 81,1 57,1 41,8 81,1 57,1 41,8 81,1 57,1
41,7 81,1 57,2 41,6 81,2 57,1 41,6 81,2 57,1 41,5 105,1 81,1 57,1 41,5 57,4 41,1 57,1 41,2 57,1
41,371 57,1 41,13 57,1 41,13 57,1 41,12 57,1 41,11 57,2 41,10 81,1 57,1 41,9 81,1 57,1 41,8 81,1
57,1 41,8 81,1 57,1 41,8 81,1 57,2 41,6 81,2 57,1 41,6 81,1 57,6 41,1 57,1 41,3 57,1 41,353 57,1
41,14 57,1 41,14 57,1 41,13 57,1 41,12 57,2 41,10 57,2 41,10 81,1 57,1 41,9 81,1 57,1 41,9 81,1 57,1
41,8 81,1 57,2 41,7 81,1 57,2 41,6 81,1 57,10 41,1 57,1 41,356 57,1 41,15 57,1 41,14 57,1 41,13 57,2
41,11 57,2 41,11 81,1 57,1 41,10 81,1 57,1 41,10 81,1 57,1 41,9 81,1 57,2 41,8 81,1 57,2 41,7 81,1
57,10 41,1 57,1 41,4 57,1 41,336 57,1 41,16 57,1 41,15 57,1 41,14 57,2 41,12 57,2 41,12 81,1 57,1
41,11 81,1 57,1 41,10 81,1 57,1 41,10 81,1 57,2 41,8 81,1 57,2 41,8 81,2 57,3 81,1 57,8 41,1 57,1
41,1 57,1 41,5 57,1 41,313 57,1 41,17 57,1 41,16 57,1 41,15 57,1 41,14 57,2 41,13 57,2 41,12 81,1
57,1 41,11 81,1 57,2 41,10 81,1 57,2 41,9 81,1 57,2 41,9 81,3 57,2 81,1 57,8 41,1 57,4 41,2 57,1
41,1 57,1 41,295 57,1 41,19 57,1 41,17 57,1 41,16 57,1 41,16 57,2 41,14 57,2 41,13 81,1 57,1 41,12
81,1 57,2 41,11 81,1 57,2 41,10 81,1 57,2 41,9 81,3 57,2 81,1 57,13 41,2 57,3 41,4 57,1 41,1 57,1
41,267 57,1 41,20 57,1 41,19 57,1 41,18 57,1 41,17 57,2 41,15 57,2 41,14 57,2 41,13 81,1 57,2 41,12
81,1 57,2 41,11 81,1 57,2 41,10 81,4 57,1 81,1 57,13 41,2 57,4 41,3 57,3 41,5 57,1 41,1 57,1 41,6
57,1 41,230 57,1 41,22 57,1 41,20 57,1 41,19 57,1 41,18 57,2 41,16 57,2 41,15 57,2 41,14 81,1 57,2
41,13 81,1 57,2 41,12 81,1 57,2 41,11 81,1 57,2 41,11 81,4 57,1 81,1 57,2 81,1 57,11 41,1 57,4 41,3
57,4 41,4 57,1 41,1 57,1 41,6 57,1 41,1 57,1 41,7 57,1 41,197 57,1 41,22 57,1 41,22 57,1 41,21 57,1
41,20 57,2 41,17 57,2 41,16 57,2 41,15 57,3 41,14 81,1 57,2 41,13 81,1 57,2 41,12 81,1 57,2 41,11
81,6 57,2 81,1 57,11 41,1 57,4 41,3 57,4 41,4 57,3 41,6 57,3 41,7 57,1 41,1 57,1 41,8 57,1 41,11
57,1 41,131 57,1 41,20 57,1 41,21 57,1 41,22 57,1 41,22 57,1 41,21 57,2 41,19 57,2 41,18 57,2 41,17
57,3 41,15 57,3 41,14 81,1 57,2 41,13 81,1 57,2 41,12 81,7 57,1 81,1 57,11 41,1 57,5 41,2 57,4 41,4
57,4 41,5 57,3 41,7 57,3 41,8 57,1 41,1 57,1 41,9 57,1 41,12 57,1 41,13 57,1 41,14 57,1 41,15 57,1
41,16 57,1 41,17 57,1 41,18 57,1 41,19 57,1 41,20 57,1 41,21 57,1 41,22 57,1 41,23 57,2 41,20 57,2
41,19 57,2 41,18 57,3 41,16 57,3 41,15 81,1 57,2 41,14 81,1 57,2 41,13 81,1 57,2 41,13 81,7 57,1
81,2 57,2 81,1 57,13 41,2 57,5 41,3 57,4 41,5 57,4 41,6 57,3 41,8 57,3 41,9 57,1 41,1 57,1 41,10
57,1 41,13 57,1 41,14 57,1 41,15 57,1 41,16 57,1 41,17 57,1 41,18 57,1 41,19 57,1 41,20 57,1 41,21
57,1 41,22 57,2 41,22 57,2 41,21 57,2 41,20 57,3 41,17 57,3 41,16 57,3 41,15 81,1 57,2 41,15 81,1
57,2 41,14 81,11 57,1 81,1 57,13 41,2 57,5 41,3 57,4 41,5 57,4 41,6 57,4 41,7 57,3 41,9 57,3 41,10
57,3 41,11 57,1 41,14 57,1 41,15 57,1 41,16 57,1 41,17 57,1 41,18 57,1 41,19 57,1 41,20 57,2 41,20
57,2 41,21 57,2 41,22 57,2 41,21 57,3 41,19 57,3 41,18 57,3 41,17 81,1 57,2 41,16 81,1 57,2 41,15
81,1 57,3 41,13 105,1 81,10 57,1 81,1 57,4 81,1 57,9 41,1 57,5 41,3 57,5 41,4 57,4 41,6 57,4 41,7
57,4 41,8 57,3 41,10 57,3 41,11 57,3 41,12 57,3 41,13 57,3 41,14 57,3 41,15 57,2 41,17 57,2 41,18
57,2 41,19 57,3 41,19 57,3 41,20 57,3 41,21 57,3 41,20 57,3 41,19 57,3 41,18 57,3 41,17 81,1 57,2
41,16 81,1 57,3 41,14 105,1 81,13 57,1 81,1 57,1 81,1 57,9 41,1 57,6 41,2 57,5 41,4 57,5 41,5 57,4
41,7 57,4 41,8 57,4 41,9 57,4 41,10 57,3 41,12 57,3 41,13 57,3 41,14 57,3 41,15 57,3 41,16 57,3
41,17 57,3 41,18 57,3 41,19 57,3 41,20 57,3 41,21 57,3 41,21 57,3 41,20 57,3 41,19 81,1 57,2 41,17
81,1 57,3 41,15 105,1 81,13 57,1 81,4 57,2 81,1 57,1 81,1 57,10 41,2 57,6 41,3 57,5 41,5 57,5 41,6
57,4 41,8 57,4 41,9 57,4 41,10 57,4 41,11 57,4 41,12 57,3 41,14 57,3 41,15 57,3 41,16 57,3 41,17
57,3 41,18 57,3 41,19 57,3 41,20 57,3 41,21 57,3 41,21 57,3 41,20 81,1 57,3 41,18 81,1 57,3 41,17
81,1 57,3 41,16 105,1 81,18 57,2 81,3 57,4 81,1 57,1 81,1 57,3 41,2 57,6 41,3 57,6 41,4 57,5 41,6
57,5 41,7 57,5 41,8 57,4 41,10 57,4 41,11 57,4 41,12 57,4 41,13 57,4 41,14 57,4 41,15 57,4 41,16
57,4 41,17 57,4 41,18 57,4 41,19 57,4 41,20 57,4 41,21 81,1 57,3 41,20 81,1 57,3 41,18 81,1 57,3
41,17 81,1 57,3 41,16 105,1 81,19 57,1 81,4 57,3 81,1 57,1 81,1 57,4 41,1 81,1 57,1 81,1 57,3 41,3
57,6 41,4 57,6 41,5 57,5 41,7 57,5 41,8 57,5 41,9 57,4 41,11 57,4 41,12 57,4 41,13 57,4 41,14 57,4
41,15 57,4 41,16 57,4 41,17 57,4 41,18 57,4 41,19 57,4 41,20 81,1 57,3 41,21 81,1 57,3 41,20 81,1
57,3 41,19 81,1 57,3 41,18 105,3 81,17 57,1 81,4 57,3 81,4 57,3 41,1 81,1 57,1 81,1 57,4 41,2 81,1
57,1 81,1 57,3 41,4 81,1 57,5 41,5 57,6 41,6 57,5 41,8 57,5 41,9 57,5 41,10 57,5 41,11 57,5 41,12
57,4 41,14 57,4 41,15 57,4 41,16 57,4 41,17 57,4 41,18 81,1 57,3 41,19 81,1 57,3 41,20 81,1 57,3
41,21 81,1 57,3 41,20 81,1 57,3 41,19 81,2 57,3 41,17 105,3 81,2 105,1 81,14 57,1 81,5 57,2 81,4
57,4 81,3 57,4 41,2 81,3 57,4 41,3 81,1 57,1 81,1 57,3 41,5 81,1 57,5 41,6 81,1 57,5 41,7 57,5 41,9
57,5 41,10 57,5 41,11 57,5 41,12 57,5 41,13 57,5 41,14 57,5 41,15 81,1 57,4 41,16 81,1 57,3 41,18
81,1 57,3 41,19 81,1 57,4 41,19 81,1 57,4 41,20 81,1 57,4 41,20 81,2 57,3 41,19 105,3 81,2 105,1
81,20 57,2 81,4 57,4 81,4 57,4 41,1 81,3 57,4 41,3 81,3 57,4 41,4 81,1 57,1 81,1 57,3 41,6 81,1 57,5
41,7 81,1 57,5 41,8 81,1 57,5 41,9 81,1 57,4 41,11 81,1 57,4 41,12 81,1 57,4 41,13 81,1 57,4 41,14
81,1 57,4 41,15 81,1 57,4 41,16 81,1 57,4 41,17 81,1 57,4 41,18 81,1 57,4 41,19 81,2 57,3 41,20 81,2
57,3 41,20 81,2 57,3 41,19 105,4 81,1 105,1 81,20 57,2 81,5 57,3 81,4 57,4 41,1 81,4 57,3 41,3 81,3
57,4 41,4 81,3 57,4 41,5 81,3 57,3 41,7 81,1 57,1 81,1 57,3 41,8 81,1 57,5 41,9 81,1 57,5 41,10 81,1
57,5 41,11 81,1 57,4 41,13 81,1 57,4 41,14 81,1 57,4 41,15 81,1 57,4 41,16 81,1 57,4 41,17 81,2 57,3
41,18 81,2 57,3 41,19 81,2 57,3 41,20 81,2 57,3 41,21 105,4 81,1 105,1 81,21 57,1 81,5 57,3 81,5
57,3 41,1 81,4 57,4 41,2 81,4 57,3 41,4 81,3 57,4 41,5 81,3 57,4 41,6 81,3 57,4 41,7 81,3 57,3 41,9
81,3 57,3 41,10 81,1 57,5 41,11 81,1 57,5 41,12 81,1 57,5 41,13 81,2 57,4 41,14 81,2 57,3 41,16 81,2
57,3 41,17 81,2 57,3 41,18 81,2 57,3 41,19 81,3 57,2 41,20 105,6 81,2 105,1 81,18 57,1 81,6 57,2
81,5 57,4 81,5 57,3 41,2 81,4 57,4 41,3 81,4 57,3 41,5 81,3 57,4 41,6 81,3 57,4 41,7 81,3 57,4 41,8
81,3 57,3 41,10 81,3 57,3 41,11 81,3 57,3 41,12 81,3 57,3 41,13 81,3 57,3 41,14 81,3 57,3 41,15 81,3
57,3 41,16 81,3 57,3 41,17 81,3 57,3 41,18 105,6 81,2 105,1 81,25 57,2 81,5 57,4 81,5 57,3 41,2 81,4
57,4 41,3 81,4 57,4 41,4 81,4 57,3 41,6 81,4 57,3 41,7 81,3 57,4 41,8 81,3 57,4 41,9 81,3 57,3 41,11
81,3 57,3 41,12 81,3 57,3 41,13 81,3 57,3 41,14 81,3 57,3 41,15 81,3 57,3 41,16 81,3 57,3 41,17 81,3
57,3 41,18 105,7 81,1 105,1 81,25 57,2 81,6 57,3 81,5 57,4 41,1 81,5 57,3 41,3 81,4 57,4 41,4 81,4
57,4 41,5 81,4 57,3 41,7 81,4 57,3 41,8 81,3 57,4 41,9 81,3 57,4 41,10 81,3 57,4 41,11 81,3 57,3
41,13 81,3 57,3 41,14 81,3 57,3 41,15 81,3 57,3 41,16 81,3 57,3 41,17 105,7 81,1 105,2 81,25 57,1
81,6 57,3 81,6 57,3 41,1 81,5 57,4 41,2 81,5 57,3 41,4 81,4 57,4 41,5 81,4 57,4 41,6 81,4 57,4 41,7
81,4 57,3 41,9 81,4 57,3 41,10 81,4 57,3 41,11 81,3 57,4 41,12 81,3 57,4 41,13 81,3 57,4 41,14 81,3
57,4 41,15 105,10 81,25 57,1 81,6 57,3 81,6 57,3 41,1 81,5 57,4 41,2 81,5 57,4 41,3 81,5 57,3 41,5
81,4 57,4 41,6 81,4 57,4 41,7 81,4 57,4 41,8 81,4 57,3 41,10 81,4 57,3 41,11 81,4 57,3 41,12 81,4
57,3 41,13 81,4 57,3 41,14 81,4 57,3 41,15 105,10 81,2 105,1 81,22 57,1 81,7 57,2 81,6 57,4 81,6
57,3 41,2 81,5 57,4 41,3 81,5 57,4 41,4 81,5 57,3 41,6 81,4 57,4 41,7 81,4 57,4 41,8 81,4 57,4 41,9
81,4 57,4 41,10 81,4 57,3 41,12 81,4 57,3 41,13 81,4 57,3 41,14 105,11 81,1 105,1 81,22 57,1 81,7
57,2 81,6 57,4 81,6 57,4 41,1 81,6 57,3 41,3 81,5 57,4 41,4 81,5 57,4 41,5 81,5 57,3 41,7 81,5 57,3
41,8 81,4 57,4 41,9 81,4 57,4 41,10 81,4 57,4 41,11 81,4 57,4 41,12 81,4 57,3 41,14 105,11 81,1
105,1 81,30 57,2 81,7 57,3 81,6 57,4 41,1 81,6 57,4 41,2 81,6 57,3 41,4 81,5 57,4 41,5 81,5 57,4
41,6 81,5 57,3 41,8 81,5 57,3 41,9 81,5 57,3 41,10 81,4 57,4 41,11 81,4 57,4 41,12 105,14 81,29 57,2
81,7 57,3 81,7 57,3 41,1 81,6 57,4 41,2 81,6 57,4 41,3 81,6 57,3 41,5 81,5 57,4 41,6 81,5 57,4 41,7
81,5 57,4 41,8 81,5 57,3 41,10 81,5 57,3 41,11 105,14 81,1 105,1 81,1 105,1 81,26 57,1 81,7 57,3
81,7 57,4 81,7 57,3 41,2 81,6 57,4 41,3 81,6 57,4 41,4 81,6 57,3 41,6 81,5 57,4 41,7 81,5 57,4 41,8
81,5 57,4 41,9 81,5 57,3 41,11 105,14 81,1 105,1 81,1 105,1 81,26 57,1 81,8 57,2 81,7 57,4 81,7 57,3
41,2 81,6 57,4 41,3 81,6 57,4 41,4 81,6 57,4 41,5 81,6 57,3 41,7 81,5 57,4 41,8 81,5 57,4 41,9
105,14 81,1 105,1 81,1 105,1 81,26 57,1 81,8 57,2 81,7 57,4 81,7 57,4 41,1 81,7 57,3 41,3 81,6 57,4
41,4 81,6 57,4 41,5 81,6 57,4 41,6 81,6 57,3 41,8 81,6 57,3 41,9 105,19 81,2 105,1 81,1 105,1 81,29
57,2 81,8 57,3 81,7 57,4 41,1 81,7 57,4 41,2 81,7 57,3 41,4 81,6 57,4 41,5 81,6 57,4 41,6 81,6 57,4
41,7 105,19 81,2 105,1 81,1 105,1 81,29 57,2 81,8 57,3 81,8 57,3 41,1 81,7 57,4 41,2 81,7 57,4 41,3
81,7 57,3 41,5 81,6 57,4 41,6 81,6 57,4 41,7 105,19 81,2 105,1 81,1 105,1 81,30 57,1 81,8 57,3 81,8
57,4 81,7 57,4 41,2 81,7 57,4 41,3 81,7 57,4 41,4 81,7 57,3 41,6 105,19 81,2 105,3 81,30 57,1 81,8
57,3 81,8 57,4 81,8 57,3 41,2 81,7 57,4 41,3 81,7 57,4 41,4 81,7 57,4 41,5 105,19 81,2 105,4 81,3
105,1 81,1 105,1 81,23 57,1 81,9 57,2 81,8 57,4 81,8 57,4 41,1 81,8 57,3 41,3 81,7 57,4 41,4 105,20
81,1 105,4 81,3 105,1 81,1 105,1 81,23 57,1 81,9 57,2 81,9 57,3 81,8 57,4 41,1 81,8 57,4 41,2 81,8
57,3 41,4 105,20 81,1 105,4 81,3 105,3 81,5 105,1 81,27 57,2 81,9 57,3 81,8 57,4 41,1 81,8 57,4 41,2
105,20 81,1 105,4 81,3 105,3 81,5 105,1 81,1 105,1 81,25 57,2 81,9 57,3 81,9 57,3 41,1 81,8 57,4
41,2 105,20 81,1 105,4 81,3 105,4 81,4 105,1 81,1 105,1 81,26 57,1 81,9 57,3 81,9 57,4 81,9 57,3
41,2 105,26 81,2 105,4 81,4 105,3 81,6 105,1 81,19 57,1 81,9 57,3 81,9 57,4 105,26 81,2 105,4 81,4
105,3 81,6 105,1 81,1 105,1 81,17 57,1 81,10 57,2 81,9 57,4 105,26 81,2 105,4 81,4 105,3 81,6 105,1
81,1 105,1 81,7 105,1 81,9 57,1 81,10 57,2 105,26 81,2 105,4 81,4 105,4 81,5 105,3 81,7 105,1 81,20
57,2 1,262
"""
schedule = prices_to_try()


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
        # Base 100 digits from low to high: outgoing numerator,
        # incoming numerator, lower bound on forbidden endpoints.
        rate = 0
        if p == 55:
            rate = boost(e)
        if p == 56:
            rate = boost(f) * 100 + up(e) + 10000 * (f if boost(f) > 32 else 0)
        if p == 57:
            rate = up(f) * 100 + 10000 * (f // 4 * 4 if up(f) > 32 else 0)
        code = next(schedule)
        rough, i = code > 0, abs(code) - 1
        charge, iso, w = charge_at(
            p, m, e, width + 10 * (not (f <= 18 and e > 32)), a, i, rate, rough
        )
        val = min(val, charge + c * max(iso, free) - 2 * f * w)
        best = max(best, e * weight(p, 2) + val)
    return best


# Starting values for maxima, in units of m! times the Sperner bound divided by 10**11.
FLOORS = {
    54: [
        5349813318,
        5307260024,
        5293397153,
        5279534282,
        5255143314,
        5243502103,
        5232404652,
        5221850959,
        5210847680,
        5200208668,
        5188744826,
        5179589566,
        5169578642,
        5160018894,
        5155166889,
        5150314884,
        5145462879,
        5138904177,
        5131972741,
        5125041305,
        5118109870,
        5111178434,
        5104246999,
        5097315563,
        5090384128,
        5083452692,
        5076521257,
        5069589821,
        5062658385,
        5054421017,
        5045410151,
        5036399285,
        5027388418,
        5018377552,
        5009366686,
        5000355820,
        4991344954,
        4982334087,
        4973323221,
        4964312355,
        4955301489,
        4946290622,
        4937279756,
        4928268890,
        4919258024,
        4910247158,
        4901236291,
        4892225425,
        4883214559,
        4874203693,
        4865192826,
        4856181960,
        4847171094,
        4838160228,
        4829149362,
        4820138495,
        4811127629,
        4802116763,
        4793105897,
        4784095030,
        4775084164,
        4766073298,
        4757062432,
        4748051566,
    ],
    55: [
        5349813318,
        5325732555,
        5301651792,
        5277571029,
        5250472343,
        5226391579,
        5208039254,
        5194911289,
        5179590523,
        5163360208,
        5146503674,
        5129647140,
        5112790606,
        5095934071,
        5079077537,
        5062221003,
        5045364469,
        5028507935,
        5010987997,
        4991803667,
        4967722904,
        4943642141,
        4919561378,
        4895480615,
        4871399851,
        4847319088,
        4823238325,
        4799157562,
        4775076799,
        4750996035,
        4726915272,
        4702834509,
        4676065071,
        4644760079,
        4613455087,
        4582150094,
        4550845102,
        4519540110,
        4488235118,
        4456930126,
        4425625134,
        4394320142,
        4363015149,
        4331710157,
        4300405165,
        4269100173,
        4237795181,
        4206490189,
        4175185197,
        4143880205,
        4112575212,
        4081270220,
        4049965228,
        4018660236,
        3987355244,
        3956050252,
        3924745260,
        3893440268,
        3862135275,
        3830830283,
        3799525291,
        3768220299,
        3736915307,
    ],
    56: [
        5345359209,
        5316417961,
        5299975324,
        5282547382,
        5264608093,
        5245015922,
        5225410811,
        5205409143,
        5185714261,
        5164296245,
        5142846470,
        5119290020,
        5094843594,
        5068539534,
        5041727315,
        5012808422,
        4983518055,
        4954351186,
        4924376467,
        4939633209,
        4907184506,
        4875827646,
        4841995175,
        4807504368,
        4773013560,
        4737864417,
        4813371683,
        4782729147,
        4752086612,
        4719796440,
        4690801540,
        4660159005,
        4623472011,
        4586700968,
        4549929925,
        4513158882,
        4476387840,
        4439616797,
        4402427153,
        4362591857,
        4322756561,
        4282921264,
        4243085968,
        4203250672,
        4163415375,
        4121393115,
        4079985145,
        4036643114,
        3990679310,
        3944715507,
        3898751703,
        3852787900,
        3806824096,
        3760860293,
        3714896489,
        3668932686,
        3622968882,
        3577005079,
        3531041275,
        3485077472,
        3439113668,
        3393149865,
    ],
    57: [
        5273452466,
        5265698717,
        5250377449,
        5230290223,
        5212361104,
        5197097900,
        5180819053,
        5164203249,
        5141233280,
        5123039274,
        5104304213,
        5085453536,
        5058122828,
        5038013664,
        5017404732,
        4995380410,
        4961865136,
        4938623693,
        4915513618,
        4891574137,
        4852313389,
        4827039775,
        4801185135,
        4774688733,
        4727767350,
        4699997552,
        4670756849,
        4641071892,
        4588405034,
        4557581200,
        4525981085,
        4494380970,
        4436375575,
        4517935359,
        4483072172,
        4446301129,
        4409530087,
        4372759044,
        4335988001,
        4299216958,
        4261051401,
        4221216105,
        4181380808,
        4141545512,
        4101710216,
        4061874919,
        4020608239,
        3974644436,
        3928680632,
        3882716829,
        3836753025,
        3790789222,
        3744825418,
        4090313961,
        4063501742,
        4036689523,
        4005660447,
        3978848228,
        3952036010,
        3913959551,
        3858105217,
    ],
    58: [
        5037139749,
        5026829217,
        5016178110,
        5005527004,
        4994875897,
        4984224790,
        4973573683,
        4962922576,
        4952271470,
        4939125013,
        4924213463,
        4909301914,
        4894390364,
        4879478815,
        4864567265,
        4849655716,
        4834744166,
        4819832617,
        4804921067,
        4790009518,
        4769548023,
        4748245809,
        4726943595,
        4705797001,
        4684494787,
        4663192574,
        4641890360,
        4620588147,
        4599285933,
        4577983720,
        4556681506,
        4535379292,
        4514077079,
        4492774865,
        4471472652,
        4450170438,
        4426693164,
        4399000286,
        4371307409,
        4343614531,
        4315921653,
        4288228776,
        4260535898,
        4232843021,
        4205150143,
        4177457265,
        4149764388,
        4122071510,
        4094378632,
        4066685755,
        4038992877,
        4011299999,
        3983607122,
        3955914244,
        3928221366,
        3900528489,
        3872835611,
        3845142733,
        3817449856,
        3789756978,
    ],
    59: [
        4834227416,
        4822861714,
        4809517325,
        4796172936,
        4782828548,
        4769484159,
        4756139770,
        4742795382,
        4729450993,
        4716106604,
        4702762215,
        4688788048,
        4675473916,
        4661009788,
        4646998143,
        4633042386,
        4617671513,
        4602797637,
        4587162459,
        4571562828,
        4554403226,
        4537765566,
        4520808737,
        4503783581,
        4487336443,
        4469268821,
        4452207037,
        4435145254,
        4417125118,
        4400063334,
        4383001550,
        4364947290,
        4347695947,
        4330557358,
        4312965450,
        4295570138,
        4278287579,
        4260632798,
        4243054538,
        4225589032,
        4208338046,
        4190581050,
        4172936808,
        4155795502,
        4138415799,
        4120625990,
        4103395978,
        4086121080,
        4068339599,
        4050857389,
        4033856118,
        4016523057,
        3998775813,
        3981531130,
        3964393388,
        3946902780,
        3929420715,
        3912045591,
        3894829547,
    ],
    60: [
        4486291115,
        4505046011,
        4504183708,
        4503321404,
        4502459101,
        4501596797,
        4500734493,
        4499872190,
        4499009886,
        4498147583,
        4497285279,
        4496422975,
        4495560672,
        4494698368,
        4493836065,
        4492973761,
        4492111458,
        4491249154,
        4490386850,
        4489524547,
        4488662243,
        4487799940,
        4486937636,
        4486075332,
        4485213029,
        4484350725,
        4483488422,
        4482626118,
        4481763814,
        4480901511,
        4480039207,
        4479176904,
        4478314600,
        4477452296,
        4476589993,
        4475727689,
        4474865386,
        4474003082,
        4473140779,
        4472278475,
        4471416171,
        4470553868,
        4469691564,
        4468829261,
        4467966957,
        4467104653,
        4466242350,
        4465380046,
        4464517743,
        4463655439,
        4462793135,
        4461930832,
        4461068528,
        4460206225,
        4458009820,
        4457147516,
        4456285212,
        4454983849,
        4454121545,
        4453259242,
        4449779079,
        4448916775,
        4446119150,
        4444825821,
        4443963517,
        4439189541,
        4438327238,
        4437464934,
        4433592619,
        4432730316,
        4431868012,
        4425793639,
        4424931336,
        4424069032,
        4418240720,
        4417378416,
        4416516113,
        4409130719,
        4408268415,
        4407406112,
        4400924504,
        4400062201,
        4399199897,
        4390496484,
        4389634181,
        4388771877,
        4380308501,
        4379446198,
        4378583894,
        4368551162,
        4367688859,
        4366826555,
        4357699621,
        4356837317,
        4355975014,
        4344865846,
        4343738742,
        4342876438,
        4335661000,
        4330882477,
        4330020173,
        4326456154,
        4316426171,
        4315563867,
        4314701564,
        4302895394,
        4302033090,
        4301170787,
        4289299934,
        4286220031,
        4285357728,
        4280095088,
        4270650864,
        4269788560,
        4268926257,
        4253468227,
    ],
}


@cache
def general(p, f=0):
    # Only a vertex incident to neither graph needs general recursion.
    # At each transfer the child retains just the current pair graph.
    m = N - p
    if m <= 2:
        return 0
    if f and not 54 <= p <= 60:
        return general(p)
    width = (5 if p == 60 else 3) if f else 1
    best = 0
    if 54 <= p <= 60 and f < len(FLOORS[p]):
        best = FLOORS[p][f] * comb(N, 58) * factorial(m) // 10**11
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e if p <= 58 else e + f)
        scores = [[adjmax(p, m, g, j) if g or j else free for j in range(width)] for g in range(3)]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 53 <= p <= 60 and e >= 3:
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
    assert tuple(TRANSFER) == tuple(range(53, 59))
    assert all(0 < x <= 32 for x in TRANSFER.values())
    assert all(32 <= boost(e) <= 64 and 27 <= up(e) <= 48 for e in range(N + 1))
    for p in TRANSFER:
        assert all(weight(p + 2, s) % 32 == 0 for s in range(2, N - p - 2))
    endpoints()
    # Compute each retained layer once. Release its auxiliary tables before
    # entering the next layer. No general child returns to a smaller depth.
    for p in reversed(range(54, 61)):
        top = N - p if p < 60 else 2 * (N - p)
        for f in range(top + 1):
            general(p, f)
            if p in (56, 57) and f in (8, 16, 24, 32):
                ranked.cache_clear()
                charge_at.cache_clear()
        for fn in (by_degree, ranked, charge_at, limited, score_grid):
            fn.cache_clear()
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )

    assert next(schedule, None) is None
    assert total * 625000000 == 205339850219917358289412568891106599210031 * factorial(N)
    assert cases == (
        328543760351867773263060110225770,
        117056421849972871784161491253519,
        67583659905380661519634161288670,
    )
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 200 * 10**18 <= lo == 213023922159598971136 <= hi
    assert lo**24 > 15120**N
    sperner = comb(N, 58)
    assert sperner == 6141219157058215937976400809912720
    assert 53498133179 * sperner < 10**12 * hi < 53498133180 * sperner
    assert 2000 * hi < 107 * sperner
    print(json.dumps({"interval": [str(lo), str(hi)]}))
