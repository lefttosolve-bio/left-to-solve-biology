"""Exact finite ESS bounds for 121 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd

comb = cache(comb)

N = 121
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
GAME61 = (
    (4, 3, 3, 3, 3),
    (7, 7, 7, 11, 11, 11, 13, 13, 14, 19, 21, 21, 22, 25, 25, 26, 28, 28, 30, 51),
    (23000, -9500, 8000, 8000, -29500),
    {
        7: ((8110781, 8135781, 8095781), (10000000, 10000000, 9992500)),
        11: ((8110781, 8135781, 8095781), (10000000, 10000000, 10000000)),
        13: ((8053281, 8135781, 8090781), (10000000, 9910000, 10000000)),
        14: ((8123281, 8108281, 8120781), (10000000, 9865000, 9925000)),
        19: ((8835781, 8843281, 8465781), (10000000, 8375000, 8590000)),
        21: ((8375781, 8383281, 8308281), (10000000, 9752500, 10000000)),
        22: ((8717031, 8575781, 8679531), (9566250, 10000000, 9671250)),
        25: ((8375781, 8383281, 8308281), (10000000, 9760000, 10000000)),
        26: ((8690156, 8535781, 8652656), (9493125, 10000000, 9638125)),
        28: ((8420781, 8383281, 8308281), (10000000, 9760000, 10000000)),
        30: (
            (10000000, 9407344, 9317344, 9621563, 9584063, 8991406),
            (8258281, 10000000, 7044219, 6601094),
        ),
        51: ((8525781, 8533281, 8465781), (10000000, 9755000, 9970000)),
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
                assert abs(gap) > 100 * L, gap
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
            [sum(full[i][j] for i in g for j in h) * (144 // (len(g) * len(h))) for h in groups]
            for g in groups
        ]
        z, det = stationary(A, range(len(groups)))
        active = [0] * n
        for val, group in zip(z, groups):
            u = [DATA[COLUMNS[keep[i] // 5]][1][keep[i] % 5] for i in group]
            for i, shift in zip(group, u):
                active[i] = (12 // len(group)) * (M * val + det * (len(group) * shift - sum(u)))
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
        s = [
            keep.index(5 * c + i) for c, mask in zip(labels, masks) for i in ROWS if mask & BITS[i]
        ]
        assert len(set(s)) == len(s) == w + 4
        return grouped(A, s, keep)

    def certify():
        reps = []
        assert w == 20 and all(0 < c and (c % 32).bit_count() in (3, 4) for c in COLUMNS)
        assert sum((c % 32).bit_count() == 4 for c in COLUMNS) <= 1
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
        counts = [0] * 6
        totals = [0] * 6
        trees = classes = 0
        shapes = set()
        for tree in combinations(pairs, 4):
            steps = layout(tree)
            if steps is None:
                continue
            trees += 1
            shape = tuple(sorted(sum(bool(e & b) for e in tree) for b in BITS))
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
                    if shape not in shapes:
                        reps.append(witness(A, keep, tree, cols))
                        shapes.add(shape)
                    checked = True
            assert checked
        assert trees == 125 and len(shapes) == 3
        if order == 60:
            assert (len(table), classes) == (510, 8535)
            assert counts == [119259, 5405, 60, 0, 0, 0]
            assert totals == [33637655484, 1484849420, 15541416, 0, 0, 0]
        if order == 61:
            assert (len(table), classes) == (862, 22428)
            assert counts == [144179, 8565, 116, 0, 0, 0]
            assert totals == [48543138478, 2749726850, 34229792, 0, 0, 0]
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
    right, ys, b = block(61, *GAME61)
    A = tuple(row + (0,) * 61 for row in left) + tuple((0,) * 60 + row for row in right)
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert max(map(max, left)) < 0 and max(map(max, right)) < 0
    assert len(xs) == len(ys) == 3
    # Check one pair of witnesses for each tree shape.
    for (x, u), (y, v) in zip(xs, ys):
        z = [v * w for w in x] + [u * w for w in y]
        support = [i for i, w in enumerate(z) if w]
        assert min(z) == 0 and len(support) == 48
        for i, row in enumerate(A):
            pay = sum(row[j] * z[j] for j in support)
            assert pay == -u * v if z[i] else pay < -u * v
    return a * b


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
    if 51 <= p <= 67:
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
TRANSFER = {55: 8, 56: 26, 57: 32, 58: 32, 59: 23, 60: 15}


@cache
def limited(p, c, slots):
    # At most slots isolates in any large member. Charge positive excess
    # over d/6 using only the two separating sides.
    m = N - p - 2
    assert 1 <= slots <= c <= m
    # For rounded limits, take independent upper bounds on the
    # number of isolates and the size of their complement.
    outside = m - (max(15, c - 4) if c >= 15 else c)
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


def adjusted(p, g, j, k, x, units=6, c=64, rate=0, leaves=False, skip=False):
    a = TRANSFER.get(p, 0) if g else 0
    # Unranked estimates may use the largest outgoing and smallest
    # incoming transfer. Ranked estimates use the actual edge count.
    if a and p in (57, 58):
        a = (rate % 100) or 76
    b = TRANSFER.get(p - 1, 0) if j else 0
    h = max(0, k + g - 2)
    n = N - p - 1 - g - j
    cap = n - h
    if p in (57, 58, 59, 60) and c < 39 and g and leaves <= 2 and cap >= 7:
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
    if p in (57, 58, 59, 60) and g == 2 and units == 1 and leaves <= 4:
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
    if a and c < 64 and c and units < 6 and y:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if p in (57, 58, 59) and a and c < 64 and 6 <= units <= 8 and y:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if path and 0 < c <= 19 and p in (57, 58, 59, 60):
        # Only vertices outside the partner path can accompany an isolate.
        bonus = min(bonus, 6 * c * link_max(p + 2, N - p - 4 - j - k))
    if a and 1 <= c <= 12 and y:
        bonus = min(bonus, 6 * c * link_max(p + 2, N - p - 2 - g - j))
    if a and units == 1 and 0 < c < 64 and y:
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
    if p in (57, 58, 59, 60) and a and 1 <= units <= 8 and c < 64 and y:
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
    if p == 58 and 1 <= c <= 7 and y and g and j == 0:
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
    if p == 58 and not j and c <= 14 and not skip:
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
    if p == 59 and j:
        b = rate // 100 or 27
    if p in (58, 59) and j and rate // 100 > 32:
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
    if g == 1 and p in (57, 58, 59, 60) and not leaves:
        return [0] * (N - p + 3)
    if j and p == 58 and limit <= 14 and rate % 10000 // 100 == 64:
        assert rate % 100 <= 32
        return [0] * (N - p + 3)
    if j and p in (58, 59) and rate % 10000 // 100 > 32:
        # No positive score if even the full bonus is canceled.
        if (rate % 100 if p == 58 else TRANSFER[p]) <= rate % 10000 // 100 - 32:
            return [0] * (N - p + 3)
    if j and limit >= 100 and rate % 10000 // 100 != 64:
        return by_degree(p, g, j, limit - 100, rate, leaves)
    if not j and p in (58, 59) and rate // 10000 == 0 and rate >= 100:
        return by_degree(p, g, j, limit, rate % 100, leaves)
    if j and rate >= 10000:
        return by_degree(p, g, j, limit, rate % 10000, leaves)

    skip = limit >= 100
    if skip:
        limit -= 100
    f, rate = divmod(rate, 10000)
    grid = score_grid(p, g, limit, rate % 100, leaves, skip) if not j and p in (58, 59) else None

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
    if p == 59 and j and not limit and rate // 100 >= 32:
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
        ceiling = 9 if 6 <= limit < 64 else 6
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
    t = 3 * z // 2 if a == 0 and p == 57 else z if a == 0 else (42 if p == 58 else 39) * z // 50
    limit = m - e - a // 2 if p in TRANSFER else 64
    flag = min(6, a) if p in (57, 58, 59, 60) else 0
    if p in (60,) and a:
        flag = 6
    # Round isolate counts of at least 15 up to multiples of five.
    # If the result reaches the universe size use the loose estimate.
    if p in (55, 56):
        limit = 64
    if 15 <= limit < 64:
        limit = min(m - 2, (limit + 4) // 5 * 5)
        if limit >= m - 2:
            limit = 64
    if p == 58 and width >= 10 and limit <= 14:
        limit += 100
    if rough:
        limit = 64
        flag = 6 if a else 0
    width = width % 10
    one, two = ranked(p, m, width, i, t, limit, rate, flag)

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted((one[r] - two[r] for r in caps), reverse=True)
        return sum(two[r] for r in caps) + sum(gains[:leaves])

    # Saturations in the negative prefixes cannot be consecutive.
    if p in (57, 58, 59, 60) and 2 <= a <= e // 2:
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
1,302 12,29896 1,386 76,300 151,1 76,9 151,1 76,8 151,1 76,8 151,1 76,7 151,1 76,7 151,1 76,6 151,1
76,6 106,1 76,318 106,1 76,10 151,1 76,10 151,1 76,9 151,1 76,9 151,1 76,8 151,1 76,8 151,1 76,7
151,1 76,7 151,1 76,6 151,1 76,6 151,1 76,5 106,1 76,286 106,1 76,12 106,1 76,11 151,1 76,11 151,1
76,10 151,1 76,10 151,1 76,9 151,1 76,9 151,1 76,8 196,1 76,8 151,1 76,7 151,1 76,7 151,1 76,6 151,1
76,5 151,1 76,5 106,1 76,272 106,1 76,13 106,1 76,12 151,1 76,12 151,1 76,11 151,1 76,11 151,1 76,10
151,1 106,1 76,9 196,1 106,1 76,8 196,1 106,1 76,8 196,1 106,1 76,7 196,1 106,1 76,6 151,1 76,7
151,1 76,6 151,1 76,6 151,1 76,5 151,1 76,5 106,1 76,4 106,1 76,249 106,1 76,14 106,1 76,13 151,1
76,13 151,1 76,12 151,1 106,1 76,11 151,1 106,1 76,10 151,1 106,1 76,10 196,1 106,1 76,9 196,1 106,1
76,9 196,1 106,1 76,8 196,1 106,1 76,7 196,1 106,1 76,7 196,1 106,1 76,6 151,1 106,1 76,6 151,1
106,1 76,5 151,1 76,6 151,1 76,5 151,1 76,5 106,1 76,4 106,1 76,214 106,1 76,16 106,1 76,15 151,1
76,14 151,1 106,1 76,13 151,1 106,1 76,12 151,1 106,1 76,12 151,1 106,1 76,11 151,1 106,1 76,11
196,1 151,1 76,10 196,1 151,1 76,10 196,1 151,1 76,9 196,1 151,1 76,8 196,1 151,1 76,8 196,1 151,1
76,7 196,1 151,1 76,7 196,1 106,1 76,6 151,1 106,1 76,6 151,1 106,1 76,5 151,1 106,1 76,5 151,1 76,5
151,1 76,5 106,1 76,193 106,1 76,17 106,1 76,16 106,1 76,15 151,1 106,1 76,14 151,1 106,1 76,13
151,1 106,1 76,13 151,1 106,1 76,12 151,2 76,12 196,1 151,1 106,1 76,10 196,1 151,1 106,1 76,10
196,1 151,1 106,1 76,9 196,1 151,1 106,1 76,8 196,1 151,1 106,1 76,8 196,1 151,1 106,1 76,7 196,1
151,1 106,1 76,7 196,1 151,1 76,7 196,1 151,1 76,7 196,1 151,1 76,6 151,1 106,1 76,6 151,1 106,1
76,5 151,1 106,1 76,5 151,1 106,1 76,4 151,1 76,175 106,1 76,18 106,1 76,17 151,1 106,1 76,16 151,1
106,1 76,15 151,1 106,1 76,14 151,1 106,1 76,14 151,2 106,1 76,12 151,2 106,1 76,12 196,1 151,1
106,1 76,11 196,1 151,1 106,1 76,11 196,1 151,1 106,1 76,10 196,1 151,1 106,1 76,9 196,1 151,1 106,1
76,9 196,1 151,1 106,1 76,8 196,1 151,1 106,1 76,8 196,1 151,1 106,1 76,7 196,1 151,1 106,1 76,7
196,1 151,1 106,1 76,6 196,1 151,1 106,1 76,6 196,1 151,1 76,6 151,2 76,6 151,1 106,1 76,5 151,1
106,1 76,5 151,1 106,1 76,157 106,1 76,17 106,1 76,18 106,2 76,17 151,1 106,1 76,16 151,1 106,1
76,15 151,2 106,1 76,14 151,2 106,1 76,13 151,2 106,1 76,13 196,1 151,1 106,1 76,12 196,1 151,1
106,1 76,12 196,1 151,1 106,1 76,11 196,1 151,1 106,1 76,11 196,1 151,2 76,10 196,1 151,2 76,9 196,1
151,2 76,9 196,1 151,1 106,1 76,8 196,1 151,1 106,1 76,8 196,1 151,1 106,1 76,7 196,1 151,1 106,1
76,7 196,1 151,1 106,1 76,6 196,1 151,1 106,1 76,6 196,1 151,1 106,1 76,5 151,2 76,6 151,1 106,1
76,141 106,1 76,16 106,1 76,17 106,2 76,17 151,1 106,1 76,17 151,1 106,2 76,15 151,2 106,1 76,15
151,2 106,1 76,14 151,2 106,1 76,14 196,1 151,1 106,1 76,13 196,1 151,2 76,13 196,1 151,2 76,12
196,1 151,2 76,12 196,1 151,2 76,11 196,1 151,2 106,1 76,9 196,1 151,2 106,1 76,9 196,1 151,2 106,1
76,8 196,1 151,2 76,9 196,1 151,2 76,8 196,1 151,2 76,8 196,1 151,2 76,7 196,1 151,1 106,1 76,7
196,1 151,1 106,1 76,6 196,1 151,1 106,1 76,6 151,2 106,1 76,5 151,2 106,1 76,124 106,1 76,15 106,1
76,16 106,2 76,16 151,1 106,1 76,17 151,1 106,2 76,17 151,2 106,1 76,16 151,2 106,1 76,15 151,2
106,1 76,15 196,1 151,2 76,14 196,1 151,2 76,14 196,1 151,2 106,1 76,12 196,1 151,2 106,1 76,12
196,1 151,2 106,1 76,11 196,1 151,2 106,1 76,11 196,1 151,2 106,1 76,10 196,1 151,2 106,1 76,9 196,1
151,2 106,1 76,9 196,1 151,2 106,1 76,8 196,1 151,2 106,1 76,8 196,1 151,2 106,1 76,7 196,1 151,2
106,1 76,7 196,1 151,2 76,7 196,1 151,2 76,7 196,1 151,1 106,1 76,6 196,1 151,1 106,1 76,110 106,1
76,14 106,1 76,15 106,2 76,15 151,1 106,1 76,16 151,1 106,2 76,16 151,2 106,1 76,17 151,2 106,1
76,16 151,2 106,1 76,16 196,1 151,2 76,15 196,1 151,2 106,1 76,14 196,1 151,2 106,1 76,13 196,1
151,2 106,1 76,13 196,1 151,2 106,1 76,12 196,1 151,2 106,1 76,12 196,1 151,2 106,1 76,11 196,2
151,1 106,1 76,10 196,2 151,1 106,1 76,10 196,2 151,1 106,1 76,9 196,2 151,1 106,1 76,9 196,1 151,2
106,1 76,8 196,1 151,2 106,1 76,8 196,1 151,2 106,1 76,7 196,1 151,2 106,1 76,7 196,1 151,2 106,1
76,6 196,1 151,2 106,1 76,6 196,1 151,1 106,1 76,111 106,1 76,14 106,2 76,14 151,1 106,2 76,14 151,1
106,2 76,15 151,2 106,1 76,16 151,2 106,1 76,17 151,2 106,1 76,17 196,1 151,2 106,1 76,15 196,1
151,2 106,1 76,15 196,1 151,2 106,1 76,14 196,1 151,2 106,1 76,14 196,1 151,2 106,1 76,13 196,1
151,2 106,1 76,13 196,2 151,1 106,1 76,12 196,2 151,1 106,1 76,12 196,2 151,1 106,1 76,11 196,2
151,1 106,1 76,10 196,2 151,1 106,1 76,10 196,2 151,1 106,1 76,9 196,2 151,1 106,1 76,9 196,2 151,1
106,1 76,8 196,1 151,2 106,1 76,8 196,1 151,2 106,1 76,7 196,1 151,2 106,1 76,7 196,1 151,2 106,1
76,6 196,1 151,2 106,1 76,96 106,1 76,13 106,2 76,13 106,3 76,13 151,1 106,2 76,14 151,2 106,1 76,15
151,2 106,1 76,16 151,2 106,2 76,16 196,1 151,2 106,1 76,17 196,1 151,2 106,1 76,16 196,1 151,2
106,1 76,15 196,1 151,2 106,1 76,15 196,1 151,2 106,1 76,14 196,1 151,2 106,1 76,14 196,2 151,2
106,1 76,12 196,2 151,2 106,1 76,12 196,2 151,2 106,1 76,11 196,2 151,2 106,1 76,10 196,2 151,2
106,1 76,10 196,2 151,2 106,1 76,9 196,2 151,2 106,1 76,9 196,2 151,2 106,1 76,8 196,2 151,2 106,1
76,8 196,2 151,1 106,1 76,8 196,1 151,2 106,1 76,8 196,1 151,2 106,1 76,7 196,1 151,2 106,1 76,85
106,1 76,12 106,2 76,12 106,3 76,12 151,1 106,2 76,13 151,2 106,1 76,14 151,2 106,1 76,15 151,2
106,2 76,15 151,3 106,1 76,16 196,1 151,2 106,1 76,17 196,1 151,2 106,1 76,16 196,1 151,2 106,1
76,16 196,1 151,2 106,2 76,14 196,1 151,3 106,1 76,14 196,2 151,2 106,1 76,13 196,2 151,2 106,1
76,13 196,2 151,2 106,1 76,12 196,2 151,2 106,1 76,12 196,2 151,2 106,1 76,11 196,2 151,2 106,1
76,10 196,2 151,2 106,1 76,10 196,2 151,2 106,1 76,9 196,2 151,2 106,1 76,9 196,2 151,2 106,1 76,8
196,2 151,2 106,1 76,8 196,2 151,2 106,1 76,7 196,2 151,1 106,2 76,7 196,1 151,2 106,1 76,73 106,1
76,11 106,2 76,11 106,3 76,11 151,1 106,2 76,12 151,1 106,2 76,13 151,2 106,1 76,14 151,2 106,2
76,14 151,3 106,1 76,15 196,1 151,2 106,1 76,16 196,1 151,2 106,1 76,17 196,1 151,2 106,2 76,16
196,1 151,2 106,2 76,15 196,1 151,3 106,1 76,15 196,2 151,2 106,1 76,14 196,2 151,2 106,1 76,14
196,2 151,2 106,1 76,13 196,2 151,2 106,1 76,13 196,2 151,2 106,1 76,12 196,2 151,2 106,1 76,11
196,2 151,2 106,1 76,11 196,2 151,2 106,1 76,10 196,2 151,2 106,1 76,10 196,2 151,2 106,1 76,9 196,2
151,2 106,1 76,9 196,2 151,2 106,1 76,8 196,2 151,2 106,1 76,8 196,2 151,2 106,1 76,7 196,1 151,3
106,1 76,61 106,1 76,10 106,2 76,10 106,3 76,10 106,3 76,11 151,1 106,2 76,12 151,2 106,1 76,13
151,2 106,2 76,13 151,3 106,1 76,14 151,3 106,1 76,15 196,1 151,2 106,1 76,16 196,1 151,2 106,2
76,16 196,1 151,3 106,1 76,16 196,1 151,3 106,1 76,16 196,2 151,2 106,1 76,15 196,2 151,2 106,1
76,15 196,2 151,2 106,1 76,14 196,2 151,2 106,1 76,14 196,2 151,2 106,1 76,13 196,2 151,2 106,1
76,13 196,2 151,2 106,2 76,11 196,2 151,2 106,2 76,10 196,2 151,2 106,2 76,10 196,2 151,2 106,1
76,10 196,2 151,2 106,1 76,10 196,2 151,2 106,1 76,9 196,2 151,2 106,1 76,9 196,2 151,2 106,1 76,8
196,2 151,2 106,1 76,63 106,2 76,9 106,2 76,10 106,3 76,10 151,1 106,2 76,11 151,2 106,2 76,11 151,2
106,2 76,12 151,3 106,1 76,13 151,3 106,1 76,14 196,1 151,2 106,2 76,14 196,1 151,2 106,2 76,15
196,1 151,3 106,1 76,16 196,1 151,3 106,1 76,17 196,2 151,2 106,1 76,16 196,2 151,2 106,1 76,16
196,2 151,2 106,1 76,15 196,2 151,2 106,2 76,14 196,2 151,2 106,2 76,13 196,2 151,2 106,2 76,13
196,3 151,2 106,1 76,12 196,3 151,2 106,1 76,11 196,3 151,2 106,1 76,11 196,3 151,2 106,1 76,10
196,3 151,2 106,1 76,10 196,2 151,2 106,2 76,9 196,2 151,2 106,2 76,9 196,2 151,2 106,2 76,8 196,2
151,2 106,2 76,8 196,2 151,2 106,1 76,53 106,2 76,8 106,2 76,9 106,3 76,9 151,1 106,2 76,10 151,2
106,2 76,10 151,2 106,2 76,11 151,3 106,1 76,12 151,3 106,1 76,13 196,1 151,2 106,2 76,13 196,1
151,2 106,2 76,14 196,1 151,3 106,1 76,15 196,1 151,3 106,1 76,16 196,2 151,2 106,1 76,17 196,2
151,2 106,2 76,16 196,2 151,2 106,2 76,15 196,2 151,2 106,2 76,15 196,2 151,3 106,1 76,14 196,3
151,2 106,1 76,14 196,3 151,2 106,1 76,13 196,3 151,2 106,1 76,13 196,3 151,2 106,1 76,12 196,3
151,2 106,1 76,11 196,3 151,2 106,1 76,11 196,3 151,2 106,1 76,10 196,3 151,2 106,1 76,10 196,3
151,2 106,1 76,9 196,2 151,3 106,1 76,9 196,2 151,2 106,2 76,44 106,1 76,8 106,2 76,8 106,3 76,8
106,3 76,9 151,1 106,2 76,10 151,2 106,2 76,10 151,3 106,1 76,11 151,3 106,1 76,12 151,3 106,2 76,12
196,1 151,2 106,2 76,13 196,1 151,3 106,1 76,14 196,1 151,3 106,1 76,15 196,1 151,3 106,1 76,16
196,2 151,2 106,2 76,16 196,2 151,2 106,2 76,16 196,2 151,3 106,1 76,16 196,2 151,3 106,1 76,15
196,3 151,2 106,1 76,15 196,3 151,2 106,1 76,14 196,3 151,2 106,1 76,14 196,3 151,2 106,1 76,13
196,3 151,2 106,1 76,12 196,3 151,2 106,1 76,12 196,3 151,2 106,1 76,11 196,3 151,2 106,1 76,11
196,3 151,2 106,1 76,10 196,3 151,2 106,1 76,10 196,3 151,2 106,1 76,9 196,2 151,3 106,1 76,45 106,2
76,7 106,3 76,7 106,3 76,8 151,1 106,2 76,9 151,2 106,2 76,9 151,3 106,1 76,10 151,3 106,1 76,11
151,3 106,2 76,11 196,1 151,2 106,2 76,12 196,1 151,3 106,1 76,13 196,1 151,3 106,1 76,14 196,1
151,3 106,2 76,14 196,2 151,2 106,2 76,15 196,2 151,2 106,2 76,16 196,2 151,3 106,1 76,17 196,2
151,3 106,1 76,16 196,3 151,2 106,1 76,16 196,3 151,2 106,1 76,15 196,3 151,2 106,2 76,14 196,3
151,2 106,2 76,13 196,3 151,2 106,2 76,13 196,3 151,2 106,2 76,12 196,3 151,2 106,2 76,11 196,3
151,2 106,2 76,11 196,3 151,2 106,2 76,10 196,3 151,2 106,2 76,10 196,3 151,2 106,2 76,9 196,3 151,2
106,1 76,10 196,3 151,2 106,1 76,37 106,2 76,6 106,3 76,6 106,3 76,7 151,1 106,2 76,8 151,2 106,2
76,8 151,2 106,2 76,9 151,3 106,1 76,10 151,3 106,2 76,10 151,3 106,2 76,11 196,1 151,3 106,1 76,12
196,1 151,3 106,1 76,13 196,1 151,3 106,2 76,13 196,2 151,2 106,2 76,14 196,2 151,2 106,2 76,15
196,2 151,3 106,1 76,16 196,2 151,3 106,1 76,17 196,3 151,2 106,1 76,17 196,3 151,2 106,2 76,15
196,3 151,2 106,2 76,15 196,3 151,2 106,2 76,14 196,3 151,2 106,2 76,14 196,3 151,2 106,2 76,13
196,3 151,2 106,2 76,12 196,3 151,2 106,2 76,12 196,3 151,2 106,2 76,11 196,3 151,2 106,2 76,11
196,3 151,2 106,2 76,10 196,3 151,2 106,2 76,10 196,3 151,2 106,2 76,30 106,2 76,5 106,3 76,5 106,3
76,6 106,3 76,7 151,1 106,3 76,7 151,2 106,2 76,8 151,3 106,1 76,9 151,3 106,2 76,9 151,3 106,2
76,10 196,1 151,3 106,1 76,11 196,1 151,3 106,2 76,11 196,1 151,3 106,2 76,12 196,2 151,2 106,2
76,13 196,2 151,3 106,1 76,14 196,2 151,3 106,1 76,15 196,2 151,3 106,2 76,15 196,3 151,2 106,2
76,16 196,3 151,2 106,2 76,16 196,3 151,2 106,2 76,16 196,3 151,2 106,2 76,15 196,3 151,2 106,2
76,15 196,3 151,3 106,1 76,14 196,3 151,3 106,1 76,14 196,3 151,3 106,1 76,13 196,3 151,3 106,1
76,12 196,3 151,3 106,1 76,12 196,3 151,3 106,1 76,11 196,3 151,3 106,1 76,11 196,3 151,3 106,1
76,10 196,3 151,2 106,2 76,31 106,2 76,5 106,3 76,5 106,3 76,6 151,1 106,3 76,6 151,2 106,2 76,7
151,3 106,1 76,8 151,3 106,2 76,8 151,3 106,2 76,9 196,1 151,3 106,1 76,10 196,1 151,3 106,2 76,10
196,1 151,3 106,2 76,11 196,1 151,3 106,2 76,12 196,2 151,3 106,1 76,13 196,2 151,3 106,1 76,14
196,2 151,3 106,2 76,14 196,3 151,2 106,2 76,15 196,3 151,2 106,2 76,16 196,3 151,2 106,2 76,17
196,3 151,3 106,1 76,16 196,3 151,3 106,1 76,16 196,3 151,3 106,1 76,15 196,3 151,3 106,1 76,15
196,3 151,3 106,1 76,14 196,3 151,3 106,1 76,14 196,3 151,3 106,1 76,13 196,3 151,3 106,1 76,12
196,3 151,3 106,1 76,12 196,3 151,3 106,1 76,11 196,3 151,3 106,1 76,11 196,3 151,3 106,1 76,25
106,2 76,4 106,3 76,4 106,3 76,5 151,1 106,3 76,5 151,2 106,2 76,6 151,2 106,2 76,7 151,3 106,2 76,7
151,3 106,2 76,8 151,3 106,2 76,9 196,1 151,3 106,2 76,9 196,1 151,3 106,2 76,10 196,1 151,3 106,2
76,11 196,2 151,3 106,1 76,12 196,2 151,3 106,2 76,12 196,2 151,3 106,2 76,13 196,2 151,3 106,2
76,14 196,3 151,2 106,2 76,15 196,3 151,2 106,2 76,16 196,3 151,3 106,1 76,17 196,3 151,3 106,1
76,17 196,3 151,3 106,2 76,15 196,3 151,3 106,2 76,15 196,3 151,3 106,2 76,14 196,3 151,3 106,2
76,14 196,3 151,3 106,2 76,13 196,3 151,3 106,2 76,12 196,3 151,3 106,2 76,12 196,3 151,3 106,2
76,11 196,3 151,3 106,2 76,11 196,3 151,3 106,2 76,20 106,2 76,3 106,3 76,3 106,3 76,4 106,4 76,4
151,1 106,3 76,5 151,2 106,2 76,6 151,3 106,2 76,6 151,3 106,2 76,7 151,3 106,2 76,8 196,1 151,3
106,2 76,8 196,1 151,3 106,2 76,9 196,1 151,3 106,2 76,10 196,1 151,4 106,1 76,11 196,2 151,3 106,2
76,11 196,2 151,3 106,2 76,12 196,2 151,3 106,2 76,13 196,3 151,2 106,2 76,14 196,3 151,3 106,1
76,15 196,3 151,3 106,1 76,16 196,3 151,3 106,2 76,16 196,3 151,3 106,2 76,16 196,3 151,3 106,2
76,16 196,3 151,3 106,2 76,15 196,3 151,3 106,2 76,15 196,3 151,3 106,2 76,14 196,3 151,3 106,2
76,14 196,4 151,2 106,2 76,13 196,3 151,3 106,2 76,12 196,3 151,3 106,2 76,12 196,3 151,3 106,2
76,11 196,3 151,3 106,2 76,21 106,3 76,2 106,3 76,3 106,3 76,4 151,1 106,3 76,4 151,2 106,2 76,5
151,3 106,2 76,5 151,3 106,2 76,6 151,3 106,2 76,7 151,4 106,2 76,7 196,1 151,3 106,2 76,8 196,1
151,3 106,2 76,9 196,1 151,4 106,1 76,10 196,2 151,3 106,2 76,10 196,2 151,3 106,2 76,11 196,2 151,3
106,2 76,12 196,3 151,2 106,2 76,13 196,3 151,3 106,1 76,14 196,3 151,3 106,2 76,14 196,3 151,3
106,2 76,15 196,3 151,3 106,2 76,16 196,3 151,3 106,2 76,17 196,3 151,3 106,2 76,16 196,3 151,3
106,2 76,16 196,4 151,2 106,2 76,15 196,4 151,2 106,2 76,15 196,4 151,2 106,2 76,14 196,4 151,2
106,2 76,13 196,4 151,2 106,2 76,13 196,4 151,2 106,2 76,12 196,4 151,2 106,2 76,18 106,2 76,2 106,3
76,2 106,3 76,3 106,4 76,3 151,2 106,2 76,4 151,2 106,3 76,4 151,3 106,2 76,5 151,3 106,2 76,6 151,4
106,2 76,6 196,1 151,3 106,2 76,7 196,1 151,3 106,2 76,8 196,1 151,3 106,2 76,9 196,2 151,3 106,2
76,9 196,2 151,3 106,2 76,10 196,2 151,3 106,2 76,11 196,3 151,2 106,2 76,12 196,3 151,3 106,2 76,12
196,3 151,3 106,2 76,13 196,3 151,3 106,2 76,14 196,3 151,3 106,2 76,15 196,3 151,3 106,2 76,16
196,3 151,3 106,2 76,17 196,3 151,3 106,2 76,17 196,4 151,3 106,1 76,16 196,4 151,3 106,1 76,16
196,4 151,3 106,1 76,15 196,4 151,3 106,1 76,15 196,4 151,3 106,1 76,14 196,4 151,3 106,1 76,13
196,4 151,3 106,1 76,16 106,2 76,1 106,3 76,1 106,3 76,2 106,4 76,2 151,1 106,3 76,3 151,2 106,3
76,3 151,3 106,2 76,4 151,3 106,2 76,5 151,3 106,3 76,5 151,4 106,2 76,6 196,1 151,3 106,2 76,7
196,1 151,3 106,3 76,7 196,1 151,4 106,2 76,8 196,2 151,3 106,2 76,9 196,2 151,3 106,2 76,10 196,3
151,2 106,2 76,11 196,3 151,3 106,2 76,11 196,3 151,3 106,2 76,12 196,3 151,3 106,2 76,13 196,3
151,3 106,2 76,14 196,3 151,3 106,2 76,15 196,3 151,3 106,2 76,16 196,3 151,4 106,1 76,17 196,4
151,3 106,2 76,16 196,4 151,3 106,2 76,16 196,4 151,3 106,2 76,15 196,4 151,3 106,2 76,15 196,4
151,3 106,2 76,14 196,4 151,3 106,2 76,14 196,4 151,3 106,2 76,16 106,6 76,1 106,4 76,1 151,1 106,3
76,2 151,2 106,2 76,3 151,3 106,2 76,3 151,3 106,2 76,4 151,3 106,3 76,4 151,4 106,2 76,5 196,1
151,3 106,2 76,6 196,1 151,3 106,3 76,6 196,1 151,4 106,2 76,7 196,2 151,3 106,2 76,8 196,2 151,3
106,2 76,9 196,2 151,3 106,3 76,9 196,3 151,3 106,2 76,10 196,3 151,3 106,2 76,11 196,3 151,3 106,2
76,12 196,3 151,3 106,2 76,13 196,3 151,3 106,2 76,14 196,3 151,4 106,2 76,14 196,4 151,3 106,2
76,15 196,4 151,3 106,2 76,16 196,4 151,3 106,2 76,17 196,4 151,3 106,2 76,16 196,4 151,3 106,2
76,16 196,4 151,3 106,2 76,15 196,4 151,3 106,2 76,15 196,4 151,3 106,2 76,14 196,4 151,3 106,2
76,14 106,8 76,1 106,4 76,1 151,2 106,2 76,2 151,2 106,3 76,2 151,3 106,2 76,3 151,3 106,3 76,3
151,4 106,2 76,4 196,1 151,3 106,2 76,5 196,1 151,3 106,3 76,5 196,1 151,4 106,2 76,6 196,2 151,3
106,2 76,7 196,2 151,3 106,2 76,8 196,2 151,3 106,3 76,8 196,3 151,3 106,2 76,9 196,3 151,3 106,2
76,10 196,3 151,3 106,2 76,11 196,3 151,3 106,2 76,12 196,3 151,3 106,3 76,12 196,3 151,4 106,2
76,13 196,4 151,3 106,2 76,14 196,4 151,3 106,2 76,15 196,4 151,3 106,2 76,16 196,4 151,3 106,2
76,17 196,4 151,3 106,2 76,17 196,4 151,3 106,2 76,16 196,4 151,3 106,2 76,16 196,4 151,3 106,2
76,15 196,4 151,3 106,2 76,15 106,10 151,1 106,3 76,1 151,2 106,3 76,1 151,3 106,2 76,2 151,3 106,2
76,3 151,4 106,2 76,3 151,4 106,2 76,4 196,1 151,3 106,3 76,4 196,1 151,4 106,2 76,5 196,1 151,4
106,2 76,6 196,2 151,3 106,2 76,7 196,2 151,3 106,3 76,7 196,3 151,3 106,2 76,8 196,3 151,3 106,2
76,9 196,3 151,3 106,2 76,10 196,3 151,3 106,2 76,11 196,3 151,4 106,2 76,11 196,3 151,4 106,2 76,12
196,4 151,3 106,2 76,13 196,4 151,3 106,2 76,14 196,4 151,3 106,2 76,15 196,4 151,3 106,2 76,16
196,4 151,3 106,2 76,17 196,4 151,3 106,2 76,17 196,4 151,3 106,2 76,17 196,4 151,3 106,3 76,15
196,4 151,4 106,2 76,15 106,6 151,1 106,3 151,2 106,3 151,3 106,2 76,1 151,3 106,2 76,2 151,3 106,3
76,2 151,4 106,2 76,3 151,4 106,2 76,4 196,1 151,3 106,3 76,4 196,1 151,4 106,2 76,5 196,2 151,3
106,2 76,6 196,2 151,3 106,3 76,6 196,2 151,4 106,2 76,7 196,3 151,3 106,2 76,8 196,3 151,3 106,2
76,9 196,3 151,3 106,3 76,9 196,3 151,4 106,2 76,10 196,3 151,4 106,2 76,11 196,3 151,4 106,2 76,12
196,4 151,3 106,2 76,13 196,4 151,3 106,2 76,14 196,4 151,3 106,2 76,15 196,4 151,3 106,3 76,15
196,4 151,3 106,3 76,16 196,4 151,4 106,2 76,17 196,4 151,4 106,2 76,16 196,4 151,4 106,2 76,16
106,6 151,1 106,3 151,2 106,3 151,3 106,2 76,1 151,3 106,3 76,1 151,4 106,2 76,2 151,4 106,2 76,3
196,1 151,3 106,3 76,3 196,1 151,4 106,2 76,4 196,1 151,4 106,2 76,5 196,2 151,3 106,3 76,5 196,2
151,4 106,2 76,6 196,3 151,3 106,2 76,7 196,3 151,3 106,2 76,8 196,3 151,3 106,3 76,8 196,3 151,4
106,2 76,9 196,3 151,4 106,2 76,10 196,4 151,3 106,2 76,11 196,4 151,3 106,2 76,12 196,4 151,3 106,2
76,13 196,4 151,3 106,3 76,13 196,4 151,4 106,2 76,14 196,4 151,4 106,2 76,15 196,4 151,4 106,2
76,16 196,4 151,4 106,2 76,17 196,4 151,4 106,2 76,17 106,3 151,1 106,2 151,2 106,2 151,3 106,2
151,3 106,3 151,4 106,2 76,1 151,4 106,2 76,2 196,1 151,3 106,3 76,2 196,1 151,4 106,2 76,3 196,1
151,4 106,2 76,4 196,2 151,3 106,3 76,4 196,2 151,4 106,2 76,5 196,2 151,4 106,2 76,6 196,3 151,3
106,2 76,7 196,3 151,3 106,3 76,7 196,3 151,4 106,2 76,8 196,3 151,4 106,2 76,9 196,3 151,4 106,2
76,10 196,4 151,3 106,2 76,11 196,4 151,3 106,3 76,11 196,4 151,3 106,3 76,12 196,4 151,4 106,2
76,13 196,4 151,4 106,2 76,14 196,4 151,4 106,2 76,15 196,4 151,4 106,2 76,16 196,4 151,4 106,2
76,17 196,4 151,4 106,2 76,17 106,3 151,2 106,1 151,3 106,1 151,3 106,2 151,3 106,3 151,4 106,2 76,1
151,4 106,3 76,1 196,1 151,4 106,2 76,2 196,1 151,4 106,2 76,3 196,1 151,4 106,3 76,3 196,2 151,4
106,2 76,4 196,2 151,4 106,2 76,5 196,3 151,3 106,3 76,5 196,3 151,3 106,3 76,6 196,3 151,4 106,2
76,7 196,3 151,4 106,2 76,8 196,3 151,4 106,2 76,9 196,4 151,3 106,3 76,9 196,4 151,3 106,3 76,10
196,4 151,4 106,2 76,11 196,4 151,4 106,2 76,12 196,4 151,4 106,2 76,13 196,4 151,4 106,2 76,14
196,4 151,4 106,2 76,15 196,4 151,4 106,2 76,16 196,4 151,4 106,2 76,17 106,1 151,1 106,1 151,2
106,1 151,3 106,1 151,3 106,2 151,4 106,2 151,4 106,3 196,1 151,4 106,2 76,1 196,1 151,4 106,2 76,2
196,1 151,4 106,3 76,2 196,2 151,4 106,2 76,3 196,2 151,4 106,2 76,4 196,3 151,3 106,3 76,4 196,3
151,3 106,3 76,5 196,3 151,4 106,2 76,6 196,3 151,4 106,2 76,7 196,3 151,4 106,2 76,8 196,4 151,3
106,3 76,8 196,4 151,3 106,3 76,9 196,4 151,4 106,2 76,10 196,4 151,4 106,2 76,11 196,4 151,4 106,2
76,12 196,4 151,4 106,2 76,13 196,4 151,4 106,2 76,14 196,4 151,4 106,3 76,14 196,5 151,3 106,3
76,15 151,9 106,1 151,4 106,1 151,4 106,2 151,4 106,3 196,1 151,4 106,2 76,1 196,1 151,4 106,3 76,1
196,2 151,3 106,3 76,2 196,2 151,4 106,2 76,3 196,3 151,3 106,3 76,3 196,3 151,3 106,3 76,4 196,3
151,4 106,2 76,5 196,3 151,4 106,2 76,6 196,3 151,4 106,3 76,6 196,3 151,4 106,3 76,7 196,4 151,3
106,3 76,8 196,4 151,4 106,2 76,9 196,4 151,4 106,2 76,10 196,4 151,4 106,2 76,11 196,4 151,4 106,3
76,11 196,4 151,4 106,3 76,12 196,5 151,3 106,3 76,13 196,5 151,3 106,3 76,14 151,9 106,1 151,4
106,1 151,4 106,2 196,1 151,4 106,2 196,1 151,4 106,3 196,1 151,4 106,3 76,1 196,2 151,4 106,2 76,2
196,2 151,4 106,3 76,2 196,3 151,3 106,3 76,3 196,3 151,4 106,2 76,4 196,3 151,4 106,2 76,5 196,3
151,4 106,3 76,5 196,3 151,4 106,3 76,6 196,4 151,3 106,3 76,7 196,4 151,4 106,2 76,8 196,4 151,4
106,2 76,9 196,4 151,4 106,2 76,10 196,4 151,4 106,3 76,10 196,4 151,4 106,3 76,11 196,4 151,4 106,3
76,12 196,5 151,4 106,2 76,13 196,5 151,4 106,2 76,14 151,14 106,1 151,5 106,1 196,1 151,4 106,2
196,1 151,4 106,3 196,2 151,4 106,2 76,1 196,2 151,4 106,3 76,1 196,3 151,3 106,3 76,2 196,3 151,4
106,2 76,3 196,3 151,4 106,2 76,4 196,3 151,4 106,3 76,4 196,3 151,4 106,3 76,5 196,4 151,4 106,2
76,6 196,4 151,4 106,2 76,7 196,4 151,4 106,2 76,8 196,4 151,4 106,3 76,8 196,4 151,4 106,3 76,9
196,4 151,4 106,3 76,10 196,5 151,4 106,2 76,11 196,5 151,4 106,2 76,12 196,5 151,4 106,2 76,13
151,15 196,1 151,4 106,1 196,1 151,4 106,2 196,1 151,5 106,2 196,2 151,4 106,3 196,2 151,4 106,3
76,1 196,3 151,4 106,2 76,2 196,3 151,4 106,2 76,3 196,3 151,4 106,3 76,3 196,3 151,4 106,3 76,4
196,4 151,4 106,2 76,5 196,4 151,4 106,2 76,6 196,4 151,4 106,3 76,6 196,4 151,4 106,3 76,7 196,4
151,4 106,3 76,8 196,4 151,4 106,3 76,9 196,5 151,4 106,2 76,10 196,5 151,4 106,2 76,11 196,5 151,4
106,2 76,12 151,15 196,1 151,4 106,1 196,1 151,5 106,1 196,2 151,4 106,2 196,2 151,4 106,3 196,3
151,3 106,3 76,1 196,3 151,4 106,2 76,2 196,3 151,4 106,3 76,2 196,3 151,4 106,3 76,3 196,4 151,4
106,2 76,4 196,4 151,4 106,2 76,5 196,4 151,4 106,3 76,5 196,4 151,4 106,3 76,6 196,4 151,4 106,3
76,7 196,4 151,5 106,2 76,8 196,5 151,4 106,2 76,9 196,5 151,4 106,2 76,10 196,5 151,4 106,3 76,10
151,10 196,1 151,4 196,1 151,4 106,1 196,2 151,4 106,1 196,2 151,4 106,2 196,3 151,3 106,3 196,3
151,4 106,3 196,3 151,4 106,3 76,1 196,3 151,4 106,3 76,2 196,3 151,5 106,2 76,3 196,4 151,4 106,3
76,3 196,4 151,4 106,3 76,4 196,4 151,4 106,3 76,5 196,4 151,4 106,3 76,6 196,4 151,5 106,2 76,7
196,5 151,4 106,2 76,8 196,5 151,4 106,3 76,8 196,5 151,4 106,3 76,9 196,5 151,4 106,3 76,10 151,10
196,1 151,4 196,1 151,5 196,2 151,4 106,1 196,2 151,4 106,2 196,3 151,4 106,2 196,3 151,4 106,3
196,3 151,4 106,3 76,1 196,3 151,5 106,2 76,2 196,4 151,4 106,3 76,2 196,4 151,4 106,3 76,3 196,4
151,4 106,3 76,4 196,4 151,4 106,3 76,5 196,4 151,5 106,2 76,6 196,5 151,4 106,3 76,6 196,5 151,4
106,3 76,7 196,5 151,4 106,3 76,8 196,5 151,4 106,3 76,9 151,6 196,1 151,3 196,1 151,4 196,2 151,4
196,2 151,4 106,1 196,3 151,4 106,1 196,3 151,4 106,2 196,3 151,4 106,3 196,3 151,5 106,2 76,1 196,4
151,4 106,3 76,1 196,4 151,4 106,3 76,2 196,4 151,4 106,3 76,3 196,4 151,5 106,2 76,4 196,4 151,5
106,2 76,5 196,5 151,4 106,3 76,5 196,5 151,4 106,3 76,6 196,5 151,4 106,3 76,7 196,5 151,4 106,3
76,8 151,3 196,1 151,2 196,1 151,3 196,2 151,3 196,2 151,4 196,3 151,4 196,3 151,4 106,1 196,3 151,4
106,2 196,3 151,5 106,2 196,4 151,4 106,3 196,4 151,4 106,3 76,1 196,4 151,4 106,3 76,2 196,4 151,5
106,2 76,3 196,4 151,5 106,3 76,3 196,5 151,4 106,3 76,4 196,5 151,4 106,3 76,5 196,5 151,4 106,3
76,6 196,5 151,4 106,3 76,7 151,3 196,1 151,2 196,1 151,3 196,2 151,3 196,3 151,3 196,3 151,4 196,3
151,4 106,1 196,3 151,5 106,1 196,4 151,4 106,2 196,4 151,4 106,3 196,4 151,4 106,3 76,1 196,4 151,5
106,2 76,2 196,4 151,5 106,3 76,2 196,5 151,4 106,3 76,3 196,5 151,4 106,3 76,4 196,5 151,4 106,3
76,5 196,5 151,5 106,2 76,6 196,5 151,5 106,2 76,7 151,1 196,1 151,1 196,1 151,2 196,2 151,2 196,2
151,3 196,3 151,3 196,3 151,4 196,3 151,5 196,3 151,5 106,1 196,4 151,4 106,2 196,4 151,4 106,3
196,4 151,5 106,3 196,4 151,5 106,3 76,1 196,5 151,4 106,3 76,2 196,5 151,4 106,3 76,3 196,5 151,4
106,3 76,4 196,5 151,5 106,2 76,5 196,5 151,5 106,3 76,5 196,2 151,1 196,2 151,1 196,2 151,2 196,3
151,2 196,3 151,3 196,3 151,4 196,3 151,5 196,4 151,4 106,1 196,4 151,4 106,2 196,4 151,5 106,2
196,4 151,5 106,3 196,4 151,5 106,3 76,1 196,5 151,4 106,3 76,2 196,5 151,4 106,3 76,3 196,5 151,5
106,3 76,3 196,5 151,5 106,3 76,4 196,2 151,1 196,2 151,1 196,3 151,1 196,3 151,2 196,3 151,3 196,3
151,4 196,4 151,4 196,4 151,4 106,1 196,4 151,5 106,1 196,4 151,5 106,2 196,5 151,4 106,3 196,5
151,4 106,3 76,1 196,5 151,5 106,3 76,1 196,5 151,5 106,3 76,2 196,5 151,5 106,3 76,3 196,5 151,5
106,3 76,4 196,5 151,1 196,3 151,1 196,3 151,2 196,3 151,3 196,4 151,3 196,4 151,4 196,4 151,5 196,4
151,5 106,1 196,4 151,5 106,2 196,5 151,4 106,3 196,5 151,5 106,3 196,5 151,5 106,3 76,1 196,5 151,5
106,3 76,2 196,5 151,5 106,3 76,3 196,9 151,1 196,3 151,2 196,4 151,2 196,4 151,3 196,4 151,4 196,4
151,5 196,4 151,5 106,1 196,5 151,4 106,2 196,5 151,5 106,2 196,5 151,5 106,3 196,5 151,5 106,3 76,1
196,5 151,5 106,3 76,2 196,9 151,1 196,3 151,2 196,4 151,2 196,4 151,3 196,4 151,4 196,4 151,5 196,5
151,4 106,1 196,5 151,5 106,1 196,5 151,5 106,2 196,5 151,5 106,3 196,5 151,5 106,3 76,1 196,5 151,5
106,3 76,2 196,9 151,1 196,4 151,1 196,4 151,2 196,4 151,3 196,4 151,4 196,5 151,4 196,5 151,5 196,5
151,5 106,1 196,5 151,5 106,2 196,5 151,5 106,3 196,6 151,5 106,3 196,14 151,1 196,4 151,2 196,4
151,3 196,5 151,3 196,5 151,4 196,5 151,5 196,5 151,5 106,1 196,5 151,5 106,2 196,6 151,5 106,2
196,14 151,1 196,4 151,2 196,5 151,2 196,5 151,3 196,5 151,4 196,5 151,5 196,5 151,5 106,1 196,6
151,5 106,1 196,14 151,1 196,5 151,1 196,5 151,2 196,5 151,3 196,5 151,4 196,5 151,5 196,6 151,5
196,6 151,5 106,1 196,14 151,1 196,5 151,1 196,5 151,2 196,5 151,3 196,5 151,4 196,6 151,4 196,6
151,5 12,105 196,20 151,1 196,5 151,2 196,5 151,3 196,6 151,3 196,6 151,4 12,91 196,20 151,1 196,5
151,2 196,6 151,2 196,6 151,3 196,6 151,4 12,91 196,20 151,1 196,6 151,1 196,6 151,2 196,6 151,3
1,91 -1,1 1,13 -1,1 1,14 -1,1 1,15 -1,1 1,16 -1,1 1,17 -1,1 1,18 -1,1 1,19 -1,1 1,20 -1,1 1,21 -1,1
1,20 -1,1 1,19 -1,1 1,18 -1,1 1,16 -1,1 1,15 -1,1 1,14 -1,1 1,13 -1,1 1,12 -1,1 1,11 -1,1 1,10 -1,1
1,9 -1,1 1,9 -1,1 1,69 -116,5 116,1 -116,1 116,3 -116,1 116,4 -116,1 116,5 -116,1 116,6 -116,1 116,7
-116,1 116,8 -116,1 116,9 -116,1 116,10 -116,1 116,11 -116,2 116,11 -116,2 116,12 -116,2 116,13
-116,2 116,14 -116,1 162,1 116,15 -116,2 116,16 -116,2 116,17 -116,2 116,18 -116,2 116,19 -162,1
-116,1 116,20 -162,1 -116,1 116,20 -162,1 162,1 116,19 -162,1 162,1 116,17 -231,1 162,1 116,16
-231,1 162,1 116,15 -231,1 162,1 116,14 -231,1 162,1 116,13 -231,1 162,1 116,12 -231,1 116,12 -231,1
116,11 -231,1 116,10 -231,1 116,9 -231,1 116,9 231,1 116,8 231,1 116,7 231,1 116,6 231,1 116,6 231,1
116,5 162,1 116,5 162,1 116,27 -116,5 116,1 -116,2 116,2 -116,2 116,3 -116,2 116,4 -116,2 116,5
-116,2 116,6 -116,2 116,7 -116,2 116,8 -116,2 116,9 -116,2 116,10 -116,2 116,11 -116,2 116,12 -116,2
116,13 -116,2 116,14 -116,2 116,15 -116,2 116,16 -116,2 116,17 -162,1 -116,1 116,18 -162,1 -116,1
116,19 -162,2 116,20 -162,2 116,21 -231,1 231,1 116,19 -231,1 231,1 116,18 -231,1 231,1 116,17
-231,1 231,1 116,16 -231,1 162,1 116,15 -231,1 162,1 116,14 -231,1 162,1 116,13 231,1 162,1 116,12
231,1 162,1 116,11 231,1 162,1 116,10 231,1 162,1 116,9 231,1 162,1 116,8 231,1 116,8 231,1 116,8
231,1 116,7 231,1 116,6 231,1 116,6 162,1 116,5 162,1 116,5 162,1 116,4 162,1 116,4 162,1 116,10
-116,8 116,2 -116,2 116,3 -116,2 116,4 -116,2 116,5 -116,2 116,6 -116,2 116,7 -116,2 116,8 -116,2
116,9 -116,2 116,10 -116,2 116,11 -116,2 116,12 -116,2 116,13 -116,2 116,14 -162,1 -116,1 116,15
-162,2 116,16 -162,2 116,17 -162,2 116,18 -162,2 116,19 -231,1 -162,1 116,20 -231,1 231,1 116,21
-231,1 231,1 116,20 -231,1 231,1 116,19 -231,1 231,1 116,18 231,2 116,16 231,2 116,15 231,2 116,14
231,2 116,13 231,1 162,1 116,12 231,1 162,1 116,11 231,1 162,1 116,10 231,1 162,1 116,10 231,1 162,1
116,9 231,1 162,1 116,8 231,1 162,1 116,7 231,1 162,1 116,7 231,1 162,1 116,6 231,1 116,6 231,1
116,6 231,1 116,5 162,1 116,5 162,1 116,4 162,1 116,4 162,1 116,3 -116,9 116,1 -116,3 116,2 -116,3
116,3 -116,3 116,4 -116,3 116,5 -116,3 116,6 -116,3 116,7 -116,3 116,8 -116,2 162,1 116,9 -116,2
162,1 116,10 -116,1 -162,1 162,1 116,11 -162,2 162,1 116,12 -162,2 162,1 116,13 -162,2 162,1 116,14
-162,2 162,1 116,15 -162,2 162,1 116,16 -162,2 162,1 116,17 -162,2 162,1 116,18 -231,1 -162,1 162,1
116,19 -231,1 231,1 162,1 116,20 -231,1 231,1 162,1 116,20 -231,1 231,1 162,1 116,19 -231,1 231,1
162,1 116,17 231,2 162,1 116,16 231,2 162,1 116,15 231,2 162,1 116,14 231,2 116,14 231,2 116,13
231,2 116,12 231,2 116,11 231,2 116,10 231,1 162,1 116,10 231,1 162,1 116,9 231,1 162,1 116,8 231,1
162,1 116,7 231,1 162,1 116,7 231,1 162,1 116,6 231,1 162,1 116,5 231,1 162,1 116,5 231,1 162,1
116,4 231,1 116,5 -116,13 116,2 -116,3 116,3 -116,3 116,4 -116,3 116,5 -116,3 116,6 -116,3 116,7
-116,1 -162,1 -116,1 116,8 -116,1 -162,1 -116,1 116,9 -162,2 162,1 116,10 -162,2 162,1 116,11 -162,2
162,1 116,12 -162,2 162,1 116,13 -162,2 162,1 116,14 -162,2 162,1 116,15 -162,2 162,1 116,16 -231,1
-162,1 162,1 116,17 -231,2 162,1 116,18 -231,1 231,1 162,1 116,19 -231,1 231,1 162,1 116,20 -231,1
231,1 162,1 116,21 231,2 162,1 116,19 231,2 162,1 116,18 231,2 162,1 116,17 231,2 162,1 116,16 231,2
162,1 116,15 231,2 162,1 116,14 231,2 162,1 116,13 231,2 162,1 116,12 231,2 162,1 116,11 231,2 162,1
116,10 231,2 116,10 231,2 116,9 231,1 162,1 116,9 231,1 162,1 116,8 231,1 162,1 116,7 231,1 162,1
116,7 231,1 162,1 116,6 231,1 162,1 116,5 231,1 162,1 116,5 -116,14 116,1 -116,4 116,2 -116,4 116,3
-116,4 116,4 -116,1 -162,1 -116,1 162,1 116,5 -116,1 -162,1 -116,1 162,1 116,6 -116,1 -162,1 -116,1
162,1 116,7 -162,2 -116,1 116,9 -162,2 -116,1 116,10 -162,2 162,2 116,10 -162,2 162,2 116,11 -162,2
162,1 116,13 -162,2 162,2 116,13 -162,2 162,2 116,14 -231,1 -162,1 162,2 116,15 -231,2 162,1 116,17
-231,1 231,1 162,1 116,18 -231,1 231,1 162,1 116,19 -231,1 231,1 162,1 116,20 231,2 162,1 116,21
231,2 162,1 116,20 231,2 162,1 116,19 231,2 162,1 116,17 231,2 162,1 116,16 231,2 162,1 116,15 231,2
162,1 116,14 231,2 162,1 116,13 231,2 162,1 116,12 231,2 162,1 116,11 231,2 162,1 116,11 231,2 162,1
116,10 231,2 162,1 116,9 231,2 162,1 116,8 231,1 162,1 116,8 231,1 162,1 116,8 231,1 162,1 116,7
231,1 162,1 116,7 -116,14 116,1 -116,1 -162,1 -116,2 116,2 -116,1 -162,1 -116,2 116,3 -116,1 -162,1
-116,2 116,4 -116,1 -162,1 -116,2 116,5 -162,2 -116,1 162,1 116,6 -162,2 -116,1 162,1 116,7 -162,2
-116,1 162,1 116,8 -162,3 162,1 116,9 -162,3 162,1 116,10 -162,3 162,1 116,11 -162,2 162,2 116,12
-162,2 162,2 116,13 -231,2 162,2 116,14 -231,2 162,2 116,15 -231,1 231,1 162,2 116,16 -231,1 231,1
162,2 116,17 -231,1 231,1 162,2 116,18 231,2 162,2 116,19 231,2 162,2 116,20 231,2 162,2 116,20
231,2 162,2 116,18 231,2 162,2 116,17 231,2 162,1 116,17 231,2 162,1 116,16 231,2 162,1 116,15 231,2
162,1 116,14 231,2 162,1 116,13 231,2 162,1 116,12 231,2 162,1 116,11 231,2 162,1 116,10 231,2 162,1
116,10 231,2 162,1 116,9 231,2 162,1 116,8 231,1 162,2 116,7 231,1 162,2 116,7 -116,4 -162,1 -116,2
-162,1 -116,3 -162,1 -116,4 -162,1 -116,3 116,1 -116,1 -162,1 -116,2 116,3 -116,1 -162,1 -116,2
116,4 -162,2 -116,2 116,5 -162,3 162,1 116,6 -162,3 162,1 116,7 -162,3 162,1 116,8 -162,3 162,1
116,9 -162,3 162,1 116,10 -162,3 162,1 116,11 -162,1 -231,1 -162,1 162,1 116,12 -231,2 231,1 162,1
116,13 -231,2 231,1 162,1 116,14 -231,1 231,2 162,1 116,15 -231,1 231,2 162,1 116,16 -231,1 231,2
162,1 116,17 231,2 162,2 116,18 231,2 162,2 116,19 231,2 162,2 116,20 231,2 162,2 116,20 231,2 162,2
116,19 231,2 162,2 116,18 231,2 162,2 116,17 231,2 162,2 116,16 231,2 162,2 116,15 231,2 162,2
116,14 231,2 162,2 116,13 231,2 162,1 116,13 231,2 162,1 116,12 231,2 162,1 116,11 231,2 162,1
116,10 231,2 162,1 116,9 231,2 162,1 116,9 -116,4 -162,1 -116,2 -162,1 -116,3 -162,1 -116,4 -162,1
-116,3 116,1 -116,1 -162,1 -116,2 162,1 116,2 -162,3 -116,1 162,1 116,3 -162,3 -116,1 162,1 116,4
-162,3 162,2 116,5 -162,3 162,2 116,6 -162,3 162,2 116,7 -162,3 162,1 116,9 -162,3 162,1 116,10
-162,3 162,1 116,11 -162,1 -231,1 231,1 162,1 116,12 -231,2 231,1 162,1 116,13 -231,1 231,2 162,1
116,14 -231,1 231,2 162,1 116,15 -231,1 231,2 162,1 116,16 231,3 162,1 116,17 231,2 162,2 116,18
231,2 162,2 116,19 231,2 162,2 116,20 231,2 162,2 116,21 231,2 162,2 116,20 231,2 162,2 116,18 231,2
162,2 116,17 231,2 162,2 116,16 231,2 162,2 116,15 231,2 162,2 116,14 231,2 162,2 116,13 231,2 162,2
116,12 231,2 162,2 116,11 231,2 162,1 116,12 231,2 162,1 116,11 231,2 162,1 116,10 -116,4 -162,1
-116,2 -162,1 -116,3 -162,1 -116,4 -162,1 -116,3 116,1 -162,3 -116,1 162,1 116,2 -162,3 -116,1 162,1
116,3 -162,3 -116,1 162,1 116,4 -162,3 162,2 116,5 -162,3 162,2 116,6 -162,3 162,2 116,7 -162,3
162,2 116,8 -162,3 162,2 116,9 -162,2 231,1 162,2 116,10 -162,1 -231,1 231,1 162,2 116,11 -231,1
231,2 162,2 116,12 -231,1 231,2 162,2 116,13 231,3 162,2 116,14 231,3 162,2 116,15 231,3 162,2
116,16 231,2 162,2 116,18 231,2 162,2 116,19 231,2 162,2 116,20 231,2 162,2 116,21 231,2 162,2
116,20 231,2 162,2 116,19 231,2 162,2 116,18 231,2 162,2 116,17 231,2 162,2 116,16 231,2 162,2
116,15 231,2 162,2 116,14 231,2 162,2 116,13 231,2 162,2 116,12 231,2 162,2 116,11 231,2 162,2
116,10 -116,4 -162,1 -116,2 -162,1 -116,2 -162,3 -116,2 -162,3 -116,2 116,1 -162,3 -116,1 162,1
116,2 -162,3 -116,1 162,1 116,3 -162,3 -116,1 162,1 116,4 -162,3 162,2 116,5 -162,3 162,2 116,6
-162,3 162,2 116,7 -162,3 162,2 116,8 -162,2 231,1 162,2 116,9 -162,2 231,1 162,2 116,10 -162,1
231,2 162,2 116,11 -231,1 231,2 162,2 116,12 231,3 162,2 116,13 231,3 162,2 116,14 231,3 162,2
116,15 231,3 162,2 116,16 231,2 162,3 116,17 231,2 162,3 116,18 231,2 162,3 116,19 231,2 162,3
116,20 231,2 162,2 116,21 231,2 162,2 116,20 231,2 162,2 116,18 231,2 162,2 116,17 231,2 162,2
116,16 231,2 162,2 116,15 231,2 162,2 116,14 231,2 162,2 116,13 231,2 162,2 116,12 -116,2 -162,1
-116,1 -162,1 -116,1 -162,3 -116,1 -162,3 -116,2 -162,3 -116,2 162,1 -162,3 -116,1 162,2 116,1
-162,3 -116,1 162,1 116,3 -162,3 -116,1 162,1 116,4 -162,3 162,2 116,5 -162,3 162,2 116,6 -162,3
162,2 116,7 -162,2 231,1 162,2 116,8 -162,2 231,1 162,2 116,9 -162,2 231,1 162,2 116,10 -162,1 231,2
162,2 116,11 231,3 162,2 116,12 231,3 162,2 116,13 231,3 162,2 116,14 231,3 162,2 116,15 231,3 162,2
116,16 231,2 162,3 116,17 231,2 162,3 116,18 231,2 162,3 116,19 231,2 162,3 116,20 231,2 162,3
116,20 231,2 162,3 116,19 231,2 162,2 116,19 231,2 162,2 116,18 231,2 162,2 116,17 231,2 162,2
116,16 231,2 162,2 116,15 231,2 162,2 116,14 -116,2 -162,3 -116,1 -162,3 -116,1 -162,3 -116,2 -162,3
-116,2 162,1 -162,3 -116,1 162,2 116,1 -162,3 -116,1 162,2 116,2 -162,4 162,2 116,3 -162,3 162,3
116,4 -162,3 162,2 116,6 -162,3 162,2 116,7 -162,2 231,1 162,2 116,8 -162,2 231,1 162,2 116,9 -162,1
231,2 162,2 116,10 231,3 162,2 116,11 231,3 162,2 116,12 231,3 162,2 116,13 231,3 162,2 116,14 231,3
162,2 116,15 231,3 162,2 116,16 231,2 162,3 116,17 231,2 162,3 116,18 231,2 162,3 116,19 231,2 162,3
116,20 231,2 162,3 116,21 231,2 162,3 116,20 231,2 162,3 116,19 231,2 162,3 116,18 231,2 162,2
116,17 231,2 162,2 116,16 231,2 162,2 116,15 -116,2 -162,3 -116,1 -162,3 -116,1 -162,3 -116,2 -162,4
-116,1 162,1 -162,4 162,2 116,1 -162,4 162,2 116,2 -162,4 162,2 116,3 -162,3 162,3 116,4 -162,3
162,3 116,5 -162,2 231,1 162,3 116,6 -162,2 231,1 162,2 116,8 -162,1 231,2 162,2 116,9 231,3 162,2
116,10 231,3 162,2 116,11 231,3 162,2 116,12 231,3 162,2 116,13 231,3 162,2 116,14 231,3 162,2
116,15 231,3 162,2 116,16 231,2 162,3 116,17 231,2 162,3 116,18 231,2 162,3 116,19 231,2 162,3
116,20 231,2 162,3 116,21 231,2 162,3 116,20 231,2 162,3 116,19 231,2 162,3 116,18 231,2 162,3
116,17 231,2 162,3 116,16 -116,2 -162,7 -116,1 -162,4 -116,1 -162,4 -116,1 162,1 -162,4 162,2 116,1
-162,4 162,2 116,2 -162,4 162,2 116,3 -162,3 162,3 116,4 -162,2 231,1 162,3 116,5 -162,2 231,1 162,3
116,6 -162,1 231,2 162,3 116,7 231,3 162,3 116,8 231,3 162,3 116,9 231,3 162,3 116,10 231,3 162,3
116,11 231,3 162,3 116,12 231,3 162,3 116,13 231,3 162,2 116,15 231,3 162,2 116,16 231,2 162,3
116,17 231,2 162,3 116,18 231,2 162,3 116,19 231,2 162,3 116,20 231,2 162,3 116,21 231,2 162,3
116,21 231,2 162,3 116,20 231,2 162,3 116,19 231,2 162,3 116,18 -116,1 -162,8 -116,1 -162,4 -116,1
-162,4 -116,1 162,1 -162,4 162,2 116,1 -162,4 162,2 116,2 -162,3 231,1 162,2 116,3 -162,3 162,3
116,4 -162,2 231,1 162,3 116,5 -162,1 231,2 162,3 116,6 231,3 162,3 116,7 231,3 162,3 116,8 231,3
162,3 116,9 231,3 162,3 116,10 231,3 162,3 116,11 231,3 162,3 116,12 231,3 162,3 116,13 231,3 162,3
116,14 231,3 162,3 116,15 231,2 162,4 116,16 231,2 162,4 116,17 231,2 162,3 116,19 231,2 162,3
116,20 231,2 162,3 116,21 231,2 162,3 116,22 231,2 162,3 116,20 231,2 162,3 116,19 -116,1 -162,8
-116,1 -162,4 -116,1 -162,4 -116,1 162,1 -162,4 162,3 -162,4 162,3 116,1 -162,3 231,1 162,2 116,3
-162,2 231,1 162,3 116,4 -162,2 231,1 162,3 116,5 -162,1 231,2 162,3 116,6 231,3 162,3 116,7 231,3
162,3 116,8 231,3 162,3 116,9 231,3 162,3 116,10 231,3 162,3 116,11 231,3 162,3 116,12 231,3 162,3
116,13 231,3 162,3 116,14 231,3 162,3 116,15 231,2 162,4 116,16 231,2 162,4 116,17 231,2 162,4
116,18 231,2 162,4 116,19 231,2 162,3 116,21 231,2 162,3 116,22 -116,1 -162,6 -231,1 -162,6 -116,1
-162,4 -116,1 162,1 -162,4 162,3 -162,3 231,1 162,3 116,1 -162,3 231,1 162,3 116,2 -162,2 231,2
162,3 116,3 -162,1 231,2 162,4 116,4 231,3 162,3 116,6 231,3 162,3 116,7 231,3 162,3 116,8 231,3
162,3 116,9 231,3 162,3 116,10 231,3 162,3 116,11 231,3 162,3 116,12 231,3 162,3 116,13 231,3 162,3
116,14 231,3 162,3 116,15 231,3 162,3 116,16 231,3 162,3 116,17 231,3 162,3 116,18 231,3 162,3
116,19 231,2 162,4 116,20 231,2 162,4 116,21 -162,4 -231,1 -162,2 -231,1 -162,3 -231,1 -162,2 -116,1
-162,1 -231,1 -162,3 162,1 -162,1 -231,1 -162,2 231,1 162,2 -162,1 -231,1 -162,1 231,1 162,3 116,1
-162,2 231,2 162,3 116,2 -162,2 231,2 162,3 116,3 -231,1 231,3 162,3 116,4 231,3 162,4 116,5 231,3
162,4 116,6 231,3 162,4 116,7 231,3 162,4 116,8 231,3 162,4 116,9 231,3 162,4 116,10 231,3 162,3
116,12 231,3 162,3 116,13 231,3 162,3 116,14 231,3 162,3 116,15 231,3 162,3 116,16 231,3 162,3
116,17 231,3 162,3 116,18 231,3 162,3 116,19 231,3 162,3 116,20 -162,3 -231,2 -162,1 -231,2 -162,3
-231,1 -162,4 -231,1 -162,3 162,1 -162,1 -231,1 -162,2 231,1 162,2 -162,1 -231,1 -162,1 231,2 162,3
-162,1 -231,1 231,3 162,3 116,1 -231,2 231,2 162,4 116,2 -231,1 231,3 162,3 116,4 231,4 162,3 116,5
231,4 162,3 116,6 231,4 162,3 116,7 231,3 162,4 116,8 231,3 162,4 116,9 231,3 162,4 116,10 231,3
162,4 116,11 231,3 162,4 116,12 231,3 162,4 116,13 231,3 162,4 116,14 231,3 162,4 116,15 231,3 162,4
116,16 231,3 162,4 116,17 231,3 162,4 116,18 -162,1 -231,4 -162,1 -231,2 -162,2 -231,3 -162,2 -231,2
-162,3 231,1 -231,2 -162,2 231,1 162,2 -231,2 -162,1 231,2 162,3 -231,2 231,3 162,3 116,1 -231,2
231,3 162,3 116,2 -231,1 231,3 162,4 116,3 231,4 162,4 116,4 231,4 162,4 116,5 231,4 162,4 116,6
231,4 162,4 116,7 231,4 162,3 116,9 231,4 162,3 116,10 231,4 162,3 116,11 231,4 162,3 116,12 231,3
162,4 116,13 231,3 162,4 116,14 231,3 162,4 116,15 231,3 162,4 116,16 231,3 162,4 116,17 -162,1
-231,4 -162,1 -231,3 -162,1 -231,3 -162,2 -231,3 -162,2 231,1 -231,3 -162,1 231,2 162,1 -231,3 231,3
162,2 -231,2 231,3 162,4 -231,2 231,3 162,3 116,2 -231,1 231,4 162,3 116,3 231,5 162,3 116,4 231,4
162,4 116,5 231,4 162,4 116,6 231,4 162,4 116,7 231,4 162,4 116,8 231,4 162,4 116,9 231,4 162,4
116,10 231,4 162,4 116,11 231,4 162,4 116,12 231,4 162,4 116,13 231,4 162,4 116,14 231,4 162,3
116,16 231,4 162,3 116,17 -231,9 -162,1 -231,3 -162,2 -231,3 -162,2 231,1 -231,3 -162,1 231,2 162,1
-231,3 231,3 162,2 -231,2 231,4 162,3 -231,2 231,3 162,4 116,1 -231,1 231,4 162,4 116,2 231,5 162,4
116,3 231,5 162,4 116,4 231,5 162,3 116,6 231,4 162,4 116,7 231,4 162,4 116,8 231,4 162,4 116,9
231,4 162,4 116,10 231,4 162,4 116,11 231,4 162,4 116,12 231,4 162,4 116,13 231,4 162,4 116,14 231,4
162,4 116,15 -231,9 -162,1 -231,3 -162,2 -231,4 -162,1 231,1 -231,3 -162,1 231,3 -231,3 231,3 162,2
-231,2 231,4 162,3 -231,2 231,4 162,3 116,1 -231,1 231,4 162,4 116,2 231,5 162,4 116,3 231,5 162,4
116,4 231,5 162,4 116,5 231,5 162,4 116,6 231,5 162,4 116,7 231,5 162,4 116,8 231,4 162,5 116,9
231,4 162,4 116,11 231,4 162,4 116,12 231,4 162,4 116,13 231,4 162,4 116,14 -231,9 -162,1 -231,4
-162,1 -231,4 -162,1 231,1 -231,4 231,3 -231,3 231,4 162,1 -231,2 231,4 162,3 -231,2 231,4 162,4
-231,1 231,5 162,4 116,1 231,6 162,4 116,2 231,5 162,4 116,4 231,5 162,4 116,5 231,5 162,4 116,6
231,5 162,4 116,7 231,5 162,4 116,8 231,5 162,4 116,9 231,5 162,4 116,10 231,5 162,4 116,11 231,5
162,4 116,12 231,5 162,4 116,13 -231,14 -162,1 -231,4 -162,1 231,1 -231,4 231,3 -231,3 231,4 162,1
-231,2 231,5 162,2 -231,2 231,4 162,4 300,1 231,5 162,4 116,1 231,6 162,4 116,2 231,6 162,4 116,3
231,6 162,4 116,4 231,5 162,5 116,5 231,5 162,4 116,7 231,5 162,4 116,8 231,5 162,4 116,9 231,5
162,4 116,10 231,5 162,4 116,11 231,5 162,4 116,12 -231,14 -162,1 -231,4 -162,1 231,1 -231,4 231,3
-231,3 231,4 162,1 -231,2 231,5 162,2 -231,1 300,1 231,5 162,3 300,1 231,5 162,4 116,1 231,6 162,4
116,2 231,6 162,4 116,3 231,6 162,4 116,4 231,6 162,4 116,5 231,6 162,4 116,6 231,5 162,5 116,7
231,5 162,5 116,8 231,5 162,5 116,9 231,5 162,4 116,11 -231,14 -162,1 -231,5 231,1 -231,4 231,3
-231,3 231,5 -231,2 231,5 162,2 -231,1 300,1 231,5 162,3 300,1 231,6 162,4 231,7 162,4 116,1 231,6
162,5 116,2 231,6 162,4 116,4 231,6 162,4 116,5 231,6 162,4 116,6 231,6 162,4 116,7 231,6 162,4
116,8 231,6 162,4 116,9 231,5 162,5 116,10 -231,20 231,1 -231,4 231,3 -231,3 231,5 -231,2 231,6
162,1 300,2 231,5 162,3 300,1 231,6 162,4 231,7 162,4 116,1 231,7 162,4 116,2 231,7 162,4 116,3
231,6 162,5 116,4 231,6 162,5 116,5 231,6 162,5 116,6 231,6 162,4 116,8 231,6 162,4 116,9 -231,20
231,1 -231,3 300,1 231,3 -231,2 300,1 231,5 -231,1 300,1 231,6 162,1 300,2 231,6 162,2 300,1 231,6
162,4 231,7 162,5 231,7 162,4 116,2 231,7 162,4 116,3 231,7 162,4 116,4 231,7 162,4 116,5 231,6
162,5 116,6 231,6 162,5 116,7 -231,19 300,1 231,1 -231,3 300,1 231,3 -231,2 300,1 231,5 300,2 231,6
162,1 300,2 231,6 162,2 300,1 231,7 162,3 231,8 162,4 231,7 162,5 116,1 231,7 162,5 116,2 231,7
162,4 116,4 231,7 162,4 116,5 231,7 162,4 116,6 231,7 162,4 116,7 -231,4 -300,1 -231,2 -300,1
-231,11 300,1 231,1 -231,3 300,1 231,3 -231,2 300,1 231,5 300,3 231,6 300,2 231,6 162,2 300,1 231,7
162,3 231,8 162,4 231,8 162,4 116,1 231,8 162,4 116,2 231,7 162,5 116,3 231,7 162,5 116,4 231,7
162,5 116,5 -231,3 -300,2 -231,2 -300,1 -231,11 300,1 231,1 -231,2 300,2 231,3 -231,1 300,2 231,5
300,3 231,6 300,2 231,7 162,1 300,1 231,7 162,3 231,8 162,4 231,8 162,5 231,8 162,4 116,2 231,8
162,5 116,2 231,7 162,5 116,4 231,7 162,5 116,5 -231,1 -300,1 -231,1 -300,2 -231,2 -300,1 -231,6
300,1 -231,3 300,2 231,1 -231,2 300,2 231,3 -231,1 300,2 231,5 300,3 231,6 300,2 231,7 162,1 300,1
231,8 162,2 300,1 231,8 162,3 231,8 162,5 231,8 162,5 116,1 231,8 162,5 116,2 231,8 162,5 116,3
-300,5 -231,1 -300,2 -231,6 300,1 -231,3 300,2 231,1 -231,2 300,2 231,3 300,4 231,4 300,3 231,6
300,2 231,8 300,2 231,7 162,2 300,1 231,8 162,3 231,9 162,4 231,9 162,5 231,9 162,4 116,2 231,8
162,5 116,3 -300,5 -231,1 -300,2 -231,3 -300,1 -231,2 300,1 -231,3 300,3 -231,2 300,3 231,2 300,4
231,4 300,3 231,6 300,3 231,7 300,2 231,8 162,1 300,2 231,8 162,2 300,1 231,8 162,4 231,9 162,5
231,9 162,5 116,1 -300,5 -231,1 -300,2 -231,2 -300,2 -231,2 300,1 -231,1 -300,1 -231,1 300,3 -231,2
300,3 231,2 300,5 231,3 300,4 231,5 300,3 231,7 300,3 231,7 162,1 300,2 231,8 162,2 300,1 231,9
162,3 300,1 231,9 162,4 231,10 162,4 116,1 -300,5 -231,1 -300,3 -231,1 -300,3 -231,1 300,1 -300,2
-231,1 300,3 -231,1 -300,1 300,4 231,1 300,5 231,3 300,4 231,5 300,4 231,6 300,3 231,8 300,2 231,9
162,1 300,2 231,9 162,2 300,1 231,9 162,4 300,1 231,9 162,5 -300,9 -231,1 -300,3 -231,1 300,1 -300,3
300,3 -300,2 300,4 231,1 300,5 231,3 300,5 231,4 300,4 231,6 300,3 231,8 300,3 231,8 162,1 300,2
231,9 162,2 300,2 231,9 162,3 -300,9 -231,1 -300,3 -231,1 300,1 -300,3 300,3 -300,2 300,4 231,1
300,6 231,2 300,5 231,4 300,4 231,6 300,4 231,7 300,3 231,9 300,3 231,8 162,2 300,2 231,9 162,3
-300,9 -231,1 -300,3 -231,1 300,1 -300,3 300,3 -300,2 300,11 231,2 300,5 231,4 300,5 231,5 300,4
231,7 300,4 231,8 300,3 231,9 162,1 300,3 231,9 162,2 -300,9 -231,1 -300,4 300,1 -300,3 300,3 -300,2
300,11 231,2 300,6 231,3 300,5 231,5 300,5 231,6 300,4 231,8 300,3 231,9 162,1 -300,14 300,1 -300,3
300,3 -300,2 300,12 231,1 300,6 231,3 300,5 231,5 300,5 231,6 300,4 231,8 300,4 231,9 -300,14 300,1
-300,3 300,3 -300,2 300,12 231,1 300,6 231,3 300,6 231,4 300,5 231,6 300,5 231,7 300,4 231,9 -300,14
300,1 -300,3 300,3 -300,2 300,12 231,1 300,7 231,2 300,6 231,4 300,6 231,5 300,5 231,7 -300,14 300,1
-300,3 300,3 -300,2 300,20 231,2 300,7 231,3 300,6 231,5 300,5 231,7 -300,14 300,1 -300,3 300,3
-300,2 300,20 231,2 300,7 231,3 300,6 231,5 300,6 231,6 -300,14 300,1 -300,3 300,3 -300,2 300,21
231,1 300,7 231,3 300,7 231,4 -300,14 300,1 -300,3 300,3 -300,2 300,21 231,1 300,7 231,3 300,7 231,4
-300,14 300,1 -300,3 300,3 -300,2 300,21 231,1 300,8 231,2 300,7 231,4 -300,14 300,1 -300,3 300,3
-300,2 300,30 231,2 -300,14 300,1 -300,3 300,3 -300,2 300,30 231,2 -300,14 300,1 -300,3 300,3 -300,2
300,22 -300,14 300,1 -300,3 300,3 -300,2 300,22 -300,14 300,1 -300,3 300,3 -300,2 300,13 -300,14
300,1 -300,3 300,3 -300,2 300,5 -300,14 300,1 -300,3 300,3 -300,2 300,5 -300,14 300,1 -300,3 300,3
-300,14 300,1 -300,3 300,3 -300,14 300,1 -300,14 300,1 -300,10 -1,35 1,1 -1,7 1,2 -1,6 1,4 -1,6 1,5
-1,6 1,6 -1,5 1,8 -1,5 1,9 -1,5 1,10 -1,4 1,12 -1,4 1,13 -1,4 1,14 -1,3 1,16 -1,3 1,17 -1,3 1,18
-1,3 1,19 -1,3 1,20 -1,2 1,21 -1,2 1,20 -1,2 1,18 -1,2 1,17 -1,2 1,15 -1,2 1,14 -1,2 1,13 -1,2 1,12
-1,1 1,12 -1,1 1,11 -1,1 1,10 -1,1 1,9 -1,1 1,63 -161,44 161,1 -161,8 161,2 -161,7 161,4 -161,6
161,6 -161,6 161,7 -161,6 161,8 -161,5 161,10 -161,5 161,11 -161,4 193,1 161,12 -161,4 161,14 -161,4
161,15 -161,4 161,16 -161,3 193,1 161,17 -161,3 161,19 -161,3 161,20 -193,1 -161,2 161,21 -193,1
-161,1 257,1 161,20 -193,1 -161,1 225,1 161,18 -257,1 -161,1 193,1 161,17 -289,1 -161,1 193,1 161,16
-289,1 -161,1 161,15 -257,1 -161,1 161,14 -257,1 289,1 161,13 -289,1 257,1 161,12 -289,1 225,1
161,11 -257,1 193,1 161,10 321,1 161,10 289,1 161,9 289,1 161,8 225,1 161,7 225,1 161,7 193,1 161,39
-161,53 161,2 -161,8 161,3 -161,7 161,5 -161,7 161,6 -161,6 161,8 -161,6 161,9 -161,5 193,1 161,10
-193,1 -161,4 161,12 -193,1 -161,4 161,13 -193,1 -161,3 193,1 161,14 -193,1 -161,3 161,16 -193,1
-161,2 225,1 161,17 -225,1 -161,2 225,1 161,18 -225,1 -193,1 -161,1 193,1 161,19 -225,1 -193,1
-161,1 193,1 161,20 -257,1 -193,1 257,1 161,21 -257,1 -193,1 257,1 161,20 -289,1 -193,1 257,1 161,18
-289,1 -225,1 225,1 161,17 -289,1 -225,1 225,1 161,15 -289,1 321,1 225,1 161,14 -289,1 289,1 193,1
161,13 -289,1 289,1 161,13 -289,1 257,1 161,12 321,1 257,1 161,11 321,1 225,1 161,10 289,1 193,1
161,9 289,1 193,1 161,8 257,1 161,8 257,1 161,7 225,1 161,7 225,1 161,6 193,1 161,5 193,1 161,5
193,1 161,13 -151,11 -171,1 -151,4 -171,1 -151,5 -171,1 -151,6 -171,1 -151,7 -171,1 -151,8 -171,1
-151,6 151,2 -171,2 -151,6 151,3 -171,2 -151,5 171,1 151,4 -191,1 -171,1 -151,5 151,6 -191,1 -171,1
-151,4 191,1 151,7 -191,1 -171,1 -151,3 251,1 171,1 151,8 -191,1 -171,1 -151,3 211,1 151,10 -231,1
-171,1 -151,2 271,1 191,1 151,11 -211,1 -191,1 -151,2 251,1 171,1 151,12 -231,1 -191,1 -151,2 231,1
171,1 151,13 -231,1 -191,1 -151,1 271,1 211,1 151,15 -231,1 -191,1 -151,1 251,1 191,1 151,16 -251,1
-191,1 311,1 251,1 191,1 151,17 -251,1 -231,1 291,1 231,1 171,1 151,18 -251,1 -231,1 291,1 231,1
151,20 -251,1 -231,1 271,1 211,1 151,21 -251,1 331,1 271,1 211,1 151,20 -291,1 331,1 271,1 191,1
151,18 -291,1 331,1 251,1 191,1 151,17 -291,1 311,1 251,1 171,1 151,16 351,1 311,1 231,1 171,1
151,14 351,1 291,1 231,1 151,14 331,1 291,1 211,1 151,13 331,1 271,1 191,1 151,12 311,1 251,1 191,1
151,11 311,1 251,1 171,1 151,10 291,1 231,1 151,10 291,1 231,1 151,9 271,1 211,1 151,8 271,1 211,1
151,8 251,1 191,1 151,7 251,1 171,1 151,6 231,1 171,1 151,5 231,1 171,1 151,5 231,1 151,5 211,1
151,5 -151,7 -171,1 -151,2 -171,2 -151,4 -171,1 -151,4 -171,2 -151,5 -171,2 -151,6 -171,2 -151,7
-171,2 -151,6 171,1 151,1 -171,2 -151,5 211,1 151,3 -191,1 -171,1 -151,5 171,1 151,4 -191,1 -171,1
-151,4 211,1 151,6 -191,1 -171,1 -151,3 251,1 191,1 151,7 -191,1 -171,1 -151,3 231,1 171,1 151,8
-211,1 -191,1 -151,2 271,1 211,1 151,10 -211,1 -191,1 -151,2 251,1 191,1 151,11 -211,1 -191,1 -151,1
271,1 231,1 171,1 151,12 -211,1 -191,1 -171,1 271,1 211,1 171,1 151,13 -231,1 -191,1 291,1 251,1
211,1 151,15 -231,1 -191,1 291,1 251,1 191,1 151,16 -231,1 -191,1 271,1 231,1 191,1 151,17 -251,1
311,1 271,1 231,1 171,1 151,18 -251,1 311,1 271,1 211,1 171,1 151,19 -251,1 311,1 251,1 211,1 151,21
331,1 291,1 251,1 211,1 151,21 331,1 291,1 251,1 191,1 151,19 331,1 291,1 251,1 191,1 151,18 331,1
291,1 231,1 191,1 151,16 311,1 271,1 231,1 171,1 151,15 311,1 271,1 211,1 171,1 151,14 311,1 271,1
211,1 151,14 311,1 251,1 191,1 151,13 291,1 251,1 191,1 151,12 291,1 231,1 171,1 151,11 271,1 231,1
171,1 151,10 271,1 211,1 151,10 251,1 211,1 151,9 251,1 211,1 151,8 251,1 191,1 151,8 231,1 191,1
151,7 231,1 171,1 151,6 231,1 171,1 151,6 211,1 171,1 151,5 -151,6 -171,2 -151,2 -171,2 -151,3
-171,2 -151,4 -171,2 -151,5 -171,2 -151,6 -171,2 -151,6 191,1 -171,2 -151,6 171,1 151,1 -171,2
-151,5 191,1 151,3 -191,1 -171,1 -151,4 231,1 171,1 151,4 -191,1 -171,1 -151,4 211,1 171,1 151,5
-191,1 -171,1 -151,3 231,1 191,1 151,7 -191,1 -171,1 -151,2 251,1 211,1 171,1 151,8 -191,1 -171,1
-151,2 231,1 211,1 171,1 151,9 -211,1 -191,1 -151,1 271,1 231,1 191,1 151,11 -211,1 -191,1 291,1
251,1 211,1 171,1 151,12 -211,1 -191,1 271,1 251,1 211,1 171,1 151,13 -211,1 311,1 271,1 231,1 191,1
151,15 -211,1 291,1 271,1 231,1 191,1 151,16 331,1 291,1 251,1 231,1 191,1 151,17 311,1 291,1 251,1
211,1 171,1 151,18 311,1 291,1 251,1 211,1 171,1 151,19 311,1 271,1 251,1 211,1 151,21 311,1 271,1
231,1 191,1 151,21 311,1 271,1 231,1 191,1 151,20 311,1 271,1 231,1 191,1 151,18 291,1 271,1 231,1
191,1 151,17 291,1 251,1 211,1 171,1 151,16 291,1 251,1 211,1 171,1 151,15 291,1 251,1 211,1 151,14
271,1 231,1 191,1 151,13 271,1 231,1 191,1 151,12 271,1 231,1 171,1 151,11 251,1 211,1 171,1 151,10
251,1 211,1 171,1 151,10 251,1 211,1 151,10 231,1 191,1 151,9 231,1 191,1 151,8 231,1 191,1 151,7
211,1 171,1 151,7 -151,6 -171,2 -151,2 -171,2 -151,3 -171,2 -151,4 -171,2 -151,5 -171,2 -151,6
-171,2 -151,6 191,1 -171,2 -151,5 231,1 171,1 151,1 -171,2 -151,4 251,1 191,1 151,3 -191,1 -171,1
-151,4 211,1 171,1 151,4 -191,1 -171,1 -151,3 231,1 191,1 171,1 151,5 -191,1 -171,1 -151,2 251,1
211,1 191,1 151,7 -191,1 -171,1 -151,1 271,1 231,1 211,1 171,1 151,8 -191,1 -171,1 -151,1 251,1
231,1 191,1 171,1 151,9 -211,1 -191,1 271,1 251,1 231,1 191,1 151,11 -211,1 311,1 271,1 251,1 211,1
171,1 151,12 -211,1 291,1 271,1 231,1 211,1 171,1 151,13 311,1 291,1 251,1 231,1 191,1 171,1 151,14
311,1 271,1 251,1 231,1 191,1 151,16 291,1 271,1 251,1 211,1 191,1 151,17 291,1 271,1 251,1 211,1
171,1 151,18 291,1 271,1 231,1 211,1 171,1 151,19 291,1 271,1 231,1 191,1 171,1 151,20 291,1 251,1
231,1 191,1 151,22 291,1 251,1 231,1 191,1 151,21 291,1 251,1 231,1 191,1 151,19 271,1 251,1 211,1
191,1 151,18 271,1 251,1 211,1 171,1 151,17 271,1 251,1 211,1 171,1 151,15 271,1 231,1 191,1 171,1
151,14 251,1 231,1 191,1 151,14 251,1 231,1 191,1 151,13 251,1 211,1 171,1 151,12 251,1 211,1 171,1
151,11 231,1 211,1 171,1 151,10 231,1 191,1 171,1 151,9 231,1 191,1 151,9 231,1 191,1 151,9 -151,3
-171,1 -151,2 -191,1 -171,1 -151,2 -171,1 -191,1 -151,1 -171,1 -151,1 -171,3 -151,3 -171,3 -151,4
-171,3 -151,5 -171,3 -151,5 191,1 -171,3 -151,4 211,1 171,1 151,1 -191,1 -171,2 -151,3 231,1 191,1
171,1 151,2 -191,1 -171,2 -151,2 251,1 211,1 171,1 151,4 -191,1 -171,2 -151,1 271,1 231,1 191,1
171,1 151,5 -191,1 -171,2 271,1 251,1 211,1 191,1 151,7 -191,1 -171,1 291,1 251,1 231,1 211,1 171,1
151,8 -191,2 271,1 251,1 231,1 191,1 171,1 151,9 -211,1 291,1 271,1 251,1 211,1 191,1 171,1 151,10
311,1 271,1 251,1 231,1 211,1 191,1 151,12 291,1 271,1 251,1 231,1 211,1 171,1 151,13 291,1 271,1
251,1 231,1 191,1 171,1 151,14 291,1 271,1 251,1 211,1 191,1 151,16 271,2 231,1 211,1 191,1 151,17
271,1 251,1 231,1 211,1 171,1 151,18 271,1 251,1 231,1 211,1 171,1 151,19 271,1 251,1 231,1 191,1
171,1 151,20 271,1 251,1 231,1 191,1 171,1 151,21 271,1 251,1 211,1 191,1 151,21 271,1 251,1 211,1
191,1 151,20 271,1 251,1 211,1 191,1 151,19 271,1 231,1 211,1 171,1 151,17 251,1 231,1 211,1 171,1
151,16 251,1 231,1 191,1 171,1 151,15 251,1 231,1 191,1 151,15 251,1 211,1 191,1 151,14 231,1 211,1
191,1 151,13 231,1 211,1 171,1 151,12 231,1 211,1 171,1 151,11 231,1 191,1 171,1 151,10 -151,3
-171,1 -151,2 -191,1 -171,1 -151,2 -191,2 -171,2 -151,1 -171,3 -151,3 -171,3 -151,4 -171,3 -151,5
-191,1 -171,2 -151,4 211,1 191,1 -191,1 -171,2 -151,3 231,1 191,1 171,1 151,1 -191,1 -171,2 -151,2
251,1 211,1 191,1 151,3 -191,1 -171,2 -151,1 251,1 231,1 191,1 171,1 151,4 -191,1 -171,2 271,1 251,1
211,1 191,1 171,1 151,5 -191,1 -171,1 291,1 251,1 231,1 211,1 191,1 151,7 -191,2 271,1 251,1 231,1
191,1 171,1 151,8 -191,1 291,1 251,1 231,1 211,1 191,1 171,1 151,9 291,1 271,1 251,1 231,1 211,1
191,1 151,11 291,1 271,1 251,1 231,1 211,1 171,1 151,12 291,1 271,1 251,1 231,1 191,1 171,1 151,13
271,2 231,1 211,1 191,1 171,1 151,14 271,1 251,1 231,1 211,1 191,1 151,16 271,1 251,1 231,1 211,1
171,1 151,17 271,1 251,1 231,1 211,1 171,1 151,18 271,1 251,1 231,1 191,1 171,1 151,19 271,1 251,1
211,1 191,1 171,1 151,20 271,1 251,1 211,1 191,1 171,1 151,21 271,1 231,1 211,1 191,1 151,22 251,1
231,1 211,1 191,1 151,21 251,1 231,1 211,1 191,1 151,20 251,1 231,1 211,1 171,1 151,18 251,1 231,1
191,1 171,1 151,17 251,1 231,1 191,1 171,1 151,16 251,1 211,1 191,1 171,1 151,15 231,1 211,1 191,1
151,15 231,1 211,1 191,1 151,14 231,1 211,1 171,1 151,13 231,1 211,1 171,1 151,12 -151,3 -191,1
-171,1 -151,1 -211,1 -191,1 -151,2 -191,2 -171,2 -151,1 -191,2 -171,2 -151,2 -191,2 -171,2 -151,3
-191,1 -171,3 -151,3 251,1 -191,1 -171,2 -151,3 251,1 211,1 191,1 -191,1 -171,2 -151,2 271,1 231,1
191,1 171,1 151,1 -191,2 -171,1 -151,1 271,1 231,1 211,1 191,1 171,1 151,2 -191,2 -171,1 271,1 251,1
231,1 191,1 171,1 151,4 -191,2 291,1 251,1 231,1 211,1 191,1 171,1 151,5 -191,2 271,1 251,1 231,1
211,1 191,1 171,1 151,6 311,1 271,1 251,1 231,1 211,1 191,1 171,1 151,8 291,1 271,1 251,1 231,1
211,1 191,1 171,1 151,9 291,1 271,1 251,1 231,1 211,1 191,1 171,1 151,10 271,2 251,1 231,1 211,1
171,1 151,12 271,1 251,1 231,1 211,1 191,1 171,1 151,13 271,1 251,1 231,1 211,1 191,1 171,1 151,14
271,1 251,1 231,1 211,1 191,1 171,1 151,15 271,1 251,1 231,1 211,1 191,1 151,17 271,1 251,1 231,1
211,1 171,1 151,18 251,2 231,1 191,1 171,1 151,19 251,1 231,1 211,1 191,1 171,1 151,20 251,1 231,1
211,1 191,1 171,1 151,21 251,1 231,1 211,1 191,1 171,1 151,22 251,1 231,1 211,1 191,1 151,22 251,1
231,1 211,1 191,1 151,20 251,1 231,1 211,1 171,1 151,19 251,1 231,1 191,1 171,1 151,18 251,1 231,1
191,1 171,1 151,17 231,1 211,1 191,1 171,1 151,15 231,1 211,1 191,1 171,1 151,14 231,1 211,1 191,1
151,14 -151,1 -171,1 -151,1 -211,1 -171,1 -151,1 -211,1 -191,1 -171,1 -151,1 -191,2 -171,2 -151,1
-191,2 -171,2 -151,2 -191,2 -171,2 -151,3 -191,2 -171,2 -151,3 231,1 -191,2 -171,2 -151,2 251,1
211,1 191,1 -191,2 -171,2 -151,1 251,1 231,1 211,1 171,1 151,1 -191,2 -171,2 251,1 231,1 211,1 191,1
171,1 151,2 -191,2 -171,1 271,1 251,1 231,1 211,1 191,1 151,4 -191,2 271,1 251,1 231,1 211,1 191,1
171,1 151,5 311,1 291,1 271,1 251,1 231,1 211,1 191,1 171,1 151,6 291,1 271,1 251,1 231,1 211,2
191,1 171,1 151,7 271,2 251,1 231,1 211,1 191,1 171,1 151,9 271,2 251,1 231,1 211,1 191,1 171,1
151,10 271,1 251,2 231,1 211,1 191,1 171,1 151,11 271,1 251,1 231,1 211,1 191,1 171,1 151,13 271,1
251,1 231,1 211,1 191,1 171,1 151,14 271,1 251,1 231,1 211,1 191,1 171,1 151,15 251,2 231,1 211,1
191,1 171,1 151,16 251,2 231,1 211,1 191,1 171,1 151,17 251,1 231,2 211,1 171,1 151,19 251,1 231,1
211,1 191,1 171,1 151,20 251,1 231,1 211,1 191,1 171,1 151,21 251,1 231,1 211,1 191,1 171,1 151,22
251,1 231,1 211,1 191,1 171,1 151,22 251,1 231,1 211,1 191,1 171,1 151,20 251,1 231,1 211,1 191,1
151,20 251,1 231,1 211,1 171,1 151,19 251,1 231,1 191,1 171,1 151,17 231,1 211,1 191,1 171,1 151,16
231,1 211,1 191,1 171,1 151,15 -151,1 -191,1 -151,1 -211,1 -191,1 -151,1 -211,1 -191,1 -171,1 -151,1
-211,1 -191,1 -171,2 -151,1 -191,3 -171,1 -151,2 -191,2 -171,2 -151,3 -191,2 -171,2 -151,2 271,1
231,1 -191,2 -171,2 -151,1 271,1 251,1 211,1 191,1 -191,2 -171,2 271,1 251,1 231,1 211,1 191,1 171,1
-191,2 -171,1 271,1 251,1 231,1 211,1 191,1 171,1 151,2 -191,2 291,1 251,2 231,1 211,1 191,1 171,1
151,3 -191,1 291,1 271,1 251,1 231,1 211,1 191,1 171,1 151,5 291,1 271,1 251,2 231,1 211,1 191,1
171,1 151,6 271,2 251,1 231,1 211,2 191,1 171,1 151,7 271,2 251,1 231,1 211,1 191,1 171,1 151,9
271,1 251,2 231,1 211,1 191,1 171,1 151,10 271,1 251,1 231,2 211,1 191,1 171,1 151,11 271,1 251,1
231,1 211,2 191,1 171,1 151,12 251,2 231,1 211,1 191,1 171,1 151,14 251,2 231,1 211,1 191,1 171,1
151,15 251,2 231,1 211,1 191,1 171,1 151,16 251,2 231,1 211,1 191,1 171,1 151,17 251,1 231,2 211,1
191,1 171,1 151,18 251,1 231,1 211,1 191,1 171,1 151,20 251,1 231,1 211,1 191,1 171,1 151,21 251,1
231,1 211,1 191,1 171,1 151,22 251,1 231,1 211,1 191,1 171,1 151,22 251,1 231,1 211,1 191,1 171,1
151,21 251,1 231,1 211,1 191,1 171,1 151,20 251,1 231,1 211,1 191,1 151,19 231,2 211,1 171,1 151,18
231,1 211,1 191,1 171,1 151,17 -151,1 -191,1 -171,1 -231,1 -191,1 -151,1 -231,1 -191,1 -171,1 -151,1
-211,2 -191,2 -151,1 -191,3 -171,2 -151,1 -191,3 -171,2 -151,2 -191,3 -171,1 -151,2 251,1 231,1
-191,3 -171,1 291,1 251,1 231,1 211,1 191,1 -191,2 -171,1 291,1 251,1 231,1 211,1 191,1 171,1 151,1
-191,2 291,1 271,1 251,1 231,1 211,1 191,1 171,1 151,2 -191,1 291,1 271,1 251,1 231,1 211,2 191,1
171,1 151,3 291,1 271,1 251,2 231,1 211,1 191,1 171,1 151,5 291,1 271,1 251,1 231,2 211,1 191,1
171,1 151,6 271,2 251,1 231,1 211,2 191,1 171,1 151,7 271,1 251,2 231,1 211,1 191,1 171,1 151,9
271,1 251,1 231,2 211,1 191,1 171,1 151,10 271,1 251,1 231,2 211,1 191,1 171,1 151,11 271,1 251,1
231,1 211,1 191,2 171,1 151,12 251,2 231,1 211,1 191,1 171,1 151,14 251,2 231,1 211,1 191,1 171,1
151,15 251,1 231,2 211,1 191,1 171,1 151,16 251,1 231,2 211,1 191,1 171,1 151,17 251,1 231,1 211,2
191,1 171,1 151,18 251,1 231,1 211,1 191,1 171,1 151,20 251,1 231,1 211,1 191,1 171,1 151,21 251,1
231,1 211,1 191,1 171,1 151,22 251,1 231,1 211,1 191,1 171,1 151,23 251,1 231,1 211,1 191,1 171,1
151,22 251,1 231,1 211,1 191,1 171,1 151,21 251,1 231,1 211,1 191,1 171,1 151,20 231,2 211,1 191,1
151,19 -171,1 -211,1 -171,1 -231,1 -191,1 -171,1 -231,1 -211,1 -171,2 -211,2 -191,2 -151,1 -211,2
-191,2 -171,1 -151,1 -211,1 -191,3 -171,1 -151,1 271,1 -191,4 -171,1 271,1 251,1 231,1 -191,3 -171,1
271,1 251,1 231,1 211,1 191,1 -191,3 271,1 251,1 231,2 211,1 191,1 171,1 -191,2 271,1 251,2 231,1
211,1 191,1 171,1 151,2 311,1 291,1 271,1 251,1 231,2 211,1 191,1 171,1 151,3 291,1 271,1 251,2
231,1 211,1 191,2 171,1 151,4 271,2 251,1 231,2 211,1 191,1 171,1 151,6 271,1 251,2 231,1 211,2
191,1 171,1 151,7 271,1 251,2 231,1 211,1 191,2 171,1 151,8 271,1 251,1 231,2 211,1 191,1 171,1
151,10 271,1 251,1 231,2 211,1 191,1 171,1 151,11 251,2 231,1 211,2 191,1 171,1 151,12 251,2 231,1
211,1 191,2 171,1 151,13 251,2 231,1 211,1 191,1 171,2 151,14 251,1 231,2 211,1 191,1 171,1 151,16
251,1 231,2 211,1 191,1 171,1 151,17 251,1 231,2 211,1 191,1 171,1 151,18 251,1 231,1 211,2 191,1
171,1 151,19 251,1 231,1 211,1 191,2 171,1 151,20 251,1 231,1 211,1 191,1 171,2 151,21 251,1 231,1
211,1 191,1 171,1 151,23 251,1 231,1 211,1 191,1 171,1 151,23 251,1 231,1 211,1 191,1 171,1 151,22
251,1 231,1 211,1 191,1 171,1 151,20 -191,1 -231,1 -191,1 -231,1 -211,1 -171,1 -231,1 -211,1 -191,1
-171,1 -211,2 -191,2 -151,1 -211,2 -191,2 -171,1 -151,1 -211,2 -191,2 -171,1 -151,1 271,1 -211,1
-191,3 -171,1 271,1 251,1 231,1 -211,1 -191,2 311,1 271,1 251,1 231,1 211,1 191,1 -211,1 -191,1
291,1 271,1 251,1 231,2 211,1 191,1 171,1 -211,1 291,1 271,1 251,2 231,1 211,1 191,2 171,1 151,1
291,1 271,2 251,1 231,2 211,1 191,1 171,1 151,3 291,1 271,1 251,2 231,1 211,2 191,1 171,1 151,4
271,2 251,1 231,2 211,1 191,2 171,1 151,5 271,1 251,2 231,2 211,1 191,1 171,1 151,7 271,1 251,2
231,1 211,2 191,1 171,1 151,8 271,1 251,1 231,2 211,1 191,2 171,1 151,9 251,2 231,2 211,1 191,1
171,2 151,10 251,2 231,2 211,1 191,1 171,1 151,12 251,2 231,1 211,2 191,1 171,1 151,13 251,2 231,1
211,1 191,2 171,1 151,14 251,1 231,2 211,1 191,1 171,2 151,15 251,1 231,2 211,1 191,1 171,1 151,17
251,1 231,2 211,1 191,1 171,1 151,18 251,1 231,2 211,1 191,1 171,1 151,19 251,1 231,1 211,2 191,1
171,1 151,20 251,1 231,1 211,2 191,1 171,1 151,21 251,1 231,1 211,1 191,2 171,1 151,22 251,1 231,1
211,1 191,1 171,2 151,23 251,1 231,1 211,1 191,1 171,1 151,23 -211,1 -231,1 -191,1 -251,1 -211,1
-171,1 -231,1 -211,1 -191,1 -171,1 -231,1 -211,1 -191,2 -171,1 -211,2 -191,3 -151,1 -211,2 -191,2
-171,2 271,1 -211,2 -191,2 291,1 271,1 251,1 231,1 -211,2 -191,1 291,1 271,1 251,1 231,1 211,2
-211,2 291,1 271,1 251,1 231,2 211,1 191,1 171,1 311,1 291,1 271,1 251,2 231,1 211,2 191,1 171,1
151,1 291,1 271,2 251,1 231,2 211,1 191,1 171,2 151,2 271,2 251,2 231,1 211,2 191,1 171,1 151,4
271,1 251,2 231,2 211,1 191,2 171,1 151,5 271,1 251,2 231,2 211,1 191,1 171,2 151,6 271,1 251,2
231,1 211,2 191,1 171,1 151,8 271,1 251,1 231,2 211,2 191,1 171,1 151,9 251,2 231,2 211,1 191,2
171,1 151,10 251,2 231,2 211,1 191,1 171,2 151,11 251,2 231,1 211,2 191,1 171,1 151,13 251,2 231,1
211,2 191,1 171,1 151,14 251,1 231,2 211,1 191,2 171,1 151,15 251,1 231,2 211,1 191,2 171,1 151,16
251,1 231,2 211,1 191,1 171,2 151,17 251,1 231,2 211,1 191,1 171,1 151,19 251,1 231,1 211,2 191,1
171,1 151,20 251,1 231,1 211,2 191,1 171,1 151,21 251,1 231,1 211,2 191,1 171,1 151,22 251,1 231,1
211,2 191,1 171,1 151,23 -211,1 -251,1 -191,1 -251,1 -211,1 -171,1 -231,1 -211,1 -191,2 -231,1
-211,2 -191,1 -171,1 -211,3 -191,2 -151,1 -211,2 -191,2 -171,1 271,1 251,1 -211,2 -191,2 271,1 251,1
231,2 -211,2 311,1 271,1 251,2 231,1 211,1 191,1 -211,1 291,1 271,2 251,1 231,2 211,1 191,1 171,1
291,2 271,1 251,2 231,1 211,2 191,1 171,1 151,1 291,1 271,1 251,2 231,2 211,1 191,1 171,2 151,2
271,2 251,2 231,1 211,2 191,1 171,1 151,4 271,1 251,2 231,2 211,1 191,2 171,1 151,5 271,1 251,2
231,2 211,1 191,2 171,1 151,6 271,1 251,2 231,1 211,2 191,1 171,2 151,7 271,1 251,1 231,2 211,2
191,1 171,1 151,9 251,2 231,2 211,1 191,2 171,1 151,10 251,2 231,2 211,1 191,1 171,2 151,11 251,2
231,1 211,2 191,1 171,2 151,12 251,2 231,1 211,2 191,1 171,1 151,14 251,2 231,1 211,2 191,1 171,1
151,15 251,1 231,2 211,1 191,2 171,1 151,16 251,1 231,2 211,1 191,2 171,1 151,17 251,1 231,2 211,1
191,1 171,2 151,18 251,1 231,2 211,1 191,1 171,1 151,20 251,1 231,1 211,2 191,1 171,1 151,21 251,1
231,1 211,2 191,1 171,1 151,22 -231,1 -251,1 -211,1 -251,1 -211,1 -191,1 -251,1 -231,1 -211,1 -191,1
-231,2 -211,2 -171,1 -231,1 -211,2 -191,2 -151,1 -211,3 -191,1 311,1 271,1 251,1 -211,3 291,1 271,1
251,2 231,1 -211,2 291,1 271,1 251,2 231,1 211,2 311,1 291,1 271,2 251,1 231,2 211,1 191,2 291,1
271,2 251,2 231,1 211,2 191,1 171,2 291,1 271,1 251,2 231,2 211,1 191,2 171,1 151,2 271,2 251,2
231,1 211,2 191,1 171,2 151,3 271,1 251,2 231,2 211,2 191,1 171,1 151,5 271,1 251,2 231,2 211,1
191,2 171,1 151,6 271,1 251,2 231,2 211,1 191,2 171,1 151,7 271,1 251,2 231,1 211,2 191,1 171,2
151,8 251,2 231,2 211,2 191,1 171,1 151,10 251,2 231,2 211,1 191,2 171,1 151,11 251,2 231,2 211,1
191,2 171,1 151,12 251,2 231,1 211,2 191,1 171,2 151,13 251,2 231,1 211,2 191,1 171,1 151,15 251,2
231,1 211,2 191,1 171,1 151,16 251,1 231,2 211,1 191,2 171,1 151,17 251,1 231,2 211,1 191,2 171,1
151,18 251,1 231,2 211,1 191,1 171,2 151,19 251,1 231,2 211,1 191,1 171,2 151,20 -231,1 -251,1
-211,1 -251,1 -231,1 -191,1 -251,1 -231,1 -211,1 -191,1 -231,2 -211,2 -171,1 -231,2 -211,2 -191,1
311,1 -231,1 -211,3 291,1 271,1 251,1 -211,3 291,1 271,1 251,2 231,1 -211,1 311,1 291,1 271,1 251,2
231,2 211,1 311,1 291,1 271,2 251,1 231,2 211,2 191,1 291,1 271,2 251,2 231,2 211,1 191,1 171,2
271,2 251,2 231,2 211,2 191,1 171,2 151,1 271,2 251,2 231,2 211,1 191,2 171,1 151,3 271,1 251,2
231,2 211,2 191,1 171,2 151,4 271,1 251,2 231,2 211,2 191,1 171,2 151,5 271,1 251,2 231,2 211,1
191,2 171,1 151,7 271,1 251,2 231,1 211,2 191,2 171,1 151,8 251,2 231,2 211,2 191,1 171,2 151,9
251,2 231,2 211,2 191,1 171,1 151,11 251,2 231,2 211,1 191,2 171,1 151,12 251,2 231,2 211,1 191,2
171,1 151,13 251,2 231,1 211,2 191,1 171,2 151,14 251,2 231,1 211,2 191,1 171,2 151,15 251,1 231,2
211,2 191,1 171,1 151,17 251,1 231,2 211,2 191,1 171,1 151,18 251,1 231,2 211,1 191,2 171,1 151,19
-251,1 -271,1 -211,1 -251,1 -231,1 -211,1 -251,1 -231,1 -211,1 -191,1 -251,1 -231,1 -211,2 -191,1
-231,2 -211,2 -191,1 291,1 -231,2 -211,2 291,1 271,1 251,1 -231,1 -211,1 311,1 291,1 271,1 251,2
231,1 331,1 311,1 291,1 271,1 251,2 231,2 211,1 311,1 291,1 271,2 251,2 231,1 211,2 191,1 291,1
271,2 251,2 231,2 211,1 191,2 171,1 271,2 251,2 231,2 211,2 191,2 171,1 151,1 271,2 251,2 231,2
211,2 191,1 171,2 151,2 271,1 251,3 231,2 211,1 191,2 171,1 151,4 271,1 251,2 231,2 211,2 191,2
171,1 151,5 271,1 251,2 231,2 211,2 191,1 171,2 151,6 271,1 251,2 231,2 211,1 191,2 171,1 151,8
251,3 231,1 211,2 191,2 171,1 151,9 251,2 231,2 211,2 191,2 171,1 151,10 251,2 231,2 211,2 191,1
171,2 151,11 251,2 231,2 211,2 191,1 171,1 151,13 251,2 231,2 211,1 191,2 171,1 151,14 251,2 231,2
211,1 191,2 171,1 151,15 251,2 231,1 211,2 191,1 171,2 151,16 251,2 231,1 211,2 191,1 171,2 151,17
-271,2 -231,1 -251,1 -231,1 -211,1 -251,1 -231,1 -211,2 -251,1 -231,1 -211,2 -191,1 -231,2 -211,2
331,1 291,1 -231,2 -211,1 311,1 291,1 271,1 251,1 -231,1 331,1 311,1 291,1 271,1 251,2 231,1 311,2
291,1 271,1 251,2 231,2 211,1 291,2 271,2 251,2 231,1 211,2 191,1 291,1 271,2 251,2 231,2 211,1
191,2 171,1 271,2 251,2 231,2 211,2 191,2 171,1 151,1 271,2 251,2 231,2 211,2 191,1 171,2 151,2
271,2 251,2 231,2 211,1 191,2 171,1 151,4 271,1 251,2 231,2 211,2 191,2 171,1 151,5 271,1 251,2
231,2 211,2 191,1 171,2 151,6 271,1 251,2 231,2 211,2 191,1 171,2 151,7 251,3 231,2 211,1 191,2
171,1 151,9 251,3 231,1 211,2 191,2 171,1 151,10 251,2 231,2 211,2 191,1 171,2 151,11 251,2 231,2
211,2 191,1 171,2 151,12 251,2 231,2 211,1 191,2 171,1 151,14 251,2 231,2 211,1 191,2 171,1 151,15
251,2 231,2 211,1 191,2 171,1 151,16 251,2 231,1 211,2 191,1 171,2 151,17 -271,2 -231,1 -271,1
-251,1 -211,1 -251,1 -231,2 -211,1 -251,1 -231,2 -211,1 -191,1 -231,3 -211,1 311,1 291,1 -231,2
-211,1 311,1 291,1 271,1 251,1 -231,1 331,1 291,2 271,1 251,2 231,1 311,1 291,2 271,1 251,2 231,2
211,1 291,2 271,2 251,2 231,2 211,1 191,1 291,1 271,2 251,2 231,2 211,2 191,1 171,1 271,3 251,2
231,2 211,1 191,2 171,2 271,2 251,2 231,2 211,2 191,2 171,1 151,2 271,2 251,2 231,2 211,2 191,1
171,2 151,3 271,1 251,3 231,2 211,1 191,2 171,2 151,4 271,1 251,2 231,2 211,2 191,2 171,1 151,6
271,1 251,2 231,2 211,2 191,1 171,2 151,7 271,1 251,2 231,2 211,2 191,1 171,2 151,8 251,3 231,2
211,1 191,2 171,1 151,10 251,3 231,1 211,2 191,2 171,1 151,11 251,2 231,2 211,2 191,2 171,1 151,12
251,2 231,2 211,2 191,1 171,2 151,13 251,2 231,2 211,2 191,1 171,2 151,14 251,2 231,2 211,1 191,2
171,1 151,16 -271,2 -231,1 -271,1 -251,1 -211,1 -271,1 -251,1 -231,1 -211,1 -251,2 -231,2 -191,1
-251,1 -231,2 -211,1 311,1 291,1 -231,2 331,1 311,1 291,1 271,1 251,1 331,1 311,1 291,2 271,1 251,2
231,1 311,1 291,2 271,2 251,2 231,1 211,1 291,2 271,2 251,2 231,2 211,2 291,1 271,2 251,2 231,2
211,2 191,2 271,3 251,2 231,2 211,2 191,1 171,2 271,2 251,3 231,2 211,1 191,2 171,2 151,1 271,2
251,2 231,2 211,2 191,2 171,1 151,3 271,2 251,2 231,2 211,2 191,1 171,2 151,4 271,1 251,3 231,2
211,1 191,2 171,2 151,5 271,1 251,2 231,2 211,2 191,2 171,1 151,7 271,1 251,2 231,2 211,2 191,2
171,1 151,8 271,1 251,2 231,2 211,2 191,1 171,2 151,9 251,3 231,2 211,1 191,2 171,2 151,10 251,3
231,1 211,2 191,2 171,1 151,12 251,2 231,2 211,2 191,2 171,1 151,13 251,2 231,2 211,2 191,2 171,1
151,14 -291,2 -251,1 -271,1 -251,1 -231,1 -271,1 -251,1 -231,1 -211,1 -251,2 -231,2 -211,1 -251,2
-231,1 331,1 311,1 291,1 -251,1 351,1 311,2 291,1 271,2 331,1 311,1 291,2 271,2 251,2 311,1 291,2
271,2 251,2 231,2 291,2 271,2 251,2 231,2 211,2 291,1 271,3 251,2 231,2 211,2 191,1 271,3 251,2
231,2 211,2 191,2 171,1 271,2 251,3 231,2 211,2 191,1 171,2 151,1 271,2 251,2 231,3 211,1 191,2
171,2 151,2 271,2 251,2 231,2 211,2 191,2 171,1 151,4 271,1 251,3 231,2 211,2 191,2 171,1 151,5
271,1 251,3 231,2 211,2 191,1 171,2 151,6 271,1 251,2 231,2 211,2 191,2 171,2 151,7 271,1 251,2
231,2 211,2 191,2 171,1 151,9 271,1 251,2 231,2 211,2 191,2 171,1 151,10 271,1 251,2 231,2 211,2
191,1 171,2 151,11 251,3 231,2 211,1 191,2 171,2 151,12 251,3 231,1 211,2 191,2 171,1 151,14 -291,2
-251,1 -271,1 -251,1 -231,1 -271,1 -251,1 -231,2 -271,1 -251,1 -231,2 331,1 -251,2 -231,1 331,1
291,2 -251,1 331,1 311,1 291,2 271,1 251,1 331,1 311,1 291,2 271,2 251,2 311,1 291,2 271,2 251,2
231,2 291,2 271,2 251,2 231,2 211,2 291,1 271,3 251,2 231,2 211,2 191,1 291,1 271,2 251,2 231,2
211,2 191,2 171,1 271,3 251,2 231,2 211,2 191,2 171,1 151,1 271,2 251,3 231,2 211,2 191,1 171,2
151,2 271,2 251,2 231,2 211,2 191,2 171,2 151,3 271,2 251,2 231,2 211,2 191,2 171,1 151,5 271,1
251,3 231,2 211,2 191,1 171,2 151,6 271,1 251,3 231,2 211,1 191,2 171,2 151,7 271,1 251,2 231,2
211,2 191,2 171,2 151,8 271,1 251,2 231,2 211,2 191,2 171,1 151,10 271,1 251,2 231,2 211,2 191,1
171,2 151,11 271,1 251,2 231,2 211,2 191,1 171,2 151,12 251,3 231,2 211,1 191,2 171,2 151,13 -311,1
-291,1 -251,1 -271,2 -231,1 -271,1 -251,2 -231,1 -271,1 -251,2 -231,1 331,1 -251,2 351,1 311,2 291,1
371,1 331,1 311,1 291,2 271,2 331,1 311,1 291,2 271,2 251,2 311,1 291,2 271,2 251,2 231,2 291,2
271,3 251,2 231,2 211,1 291,2 271,2 251,2 231,2 211,2 191,1 291,1 271,2 251,3 231,2 211,2 191,1
171,1 271,3 251,2 231,2 211,2 191,2 171,2 271,3 251,2 231,2 211,2 191,2 171,1 151,2 271,2 251,3
231,2 211,2 191,1 171,2 151,3 271,2 251,2 231,2 211,2 191,2 171,2 151,4 271,2 251,2 231,2 211,2
191,2 171,1 151,6 271,2 251,2 231,2 211,2 191,2 171,1 151,7 271,1 251,3 231,2 211,2 191,1 171,2
151,8 271,1 251,2 231,3 211,1 191,2 171,2 151,9 271,1 251,2 231,2 211,2 191,2 171,2 151,10 271,1
251,2 231,2 211,2 191,2 171,1 151,12 -311,1 -291,1 -271,1 -291,1 -271,1 -251,1 -271,2 -251,1 -231,1
-271,2 -251,2 331,1 -271,1 -251,1 351,1 311,2 291,1 351,1 331,1 311,2 291,1 271,2 331,1 311,1 291,2
271,2 251,2 311,1 291,2 271,3 251,2 231,1 291,3 271,2 251,2 231,2 211,1 291,2 271,2 251,3 231,2
211,2 291,1 271,3 251,2 231,2 211,2 191,2 291,1 271,2 251,3 231,2 211,2 191,1 171,2 271,3 251,2
231,2 211,2 191,2 171,2 151,1 271,3 251,2 231,2 211,2 191,2 171,2 151,2 271,2 251,3 231,2 211,2
191,2 171,1 151,4 271,2 251,2 231,3 211,2 191,1 171,2 151,5 271,2 251,2 231,2 211,2 191,2 171,2
151,6 271,2 251,2 231,2 211,2 191,2 171,2 151,7 271,1 251,3 231,2 211,2 191,2 171,1 151,9 271,1
251,3 231,2 211,2 191,1 171,2 151,10 -311,2 -271,1 -291,1 -271,1 -251,1 -291,1 -271,1 -251,1 -231,1
-271,2 -251,1 351,1 331,1 -271,1 371,1 331,1 311,2 291,1 351,1 331,1 311,2 291,1 271,2 331,1 311,2
291,2 271,2 251,1 311,2 291,2 271,2 251,2 231,1 291,3 271,2 251,3 231,2 291,2 271,3 251,2 231,2
211,2 291,1 271,3 251,3 231,2 211,2 191,1 291,1 271,3 251,2 231,2 211,2 191,2 171,1 271,3 251,3
231,2 211,2 191,2 171,2 271,3 251,2 231,3 211,2 191,1 171,2 151,2 271,3 251,2 231,2 211,2 191,2
171,2 151,3 271,2 251,3 231,2 211,2 191,2 171,2 151,4 271,2 251,3 231,2 211,2 191,2 171,1 151,6
271,2 251,2 231,3 211,1 191,2 171,2 151,7 271,2 251,2 231,2 211,2 191,2 171,2 151,8 271,2 251,2
231,2 211,2 191,2 171,2 151,9 -331,1 -311,1 -271,1 -291,1 -271,1 -251,1 -291,1 -271,1 -251,2 -271,2
-251,1 351,1 331,1 -271,1 371,1 331,1 311,2 291,1 351,1 331,1 311,2 291,2 271,1 331,1 311,2 291,2
271,2 251,1 311,2 291,2 271,2 251,2 231,1 311,1 291,2 271,2 251,3 231,2 291,2 271,3 251,2 231,2
211,2 291,2 271,2 251,3 231,2 211,2 191,1 291,1 271,3 251,2 231,2 211,2 191,2 171,1 291,1 271,2
251,3 231,2 211,2 191,2 171,2 271,3 251,3 231,2 211,2 191,2 171,1 151,2 271,3 251,2 231,2 211,2
191,2 171,2 151,3 271,3 251,2 231,2 211,2 191,2 171,2 151,4 271,2 251,3 231,2 211,2 191,2 171,2
151,5 271,2 251,3 231,2 211,2 191,1 171,2 151,7 271,2 251,2 231,2 211,2 191,2 171,2 151,8 271,2
251,2 231,2 211,2 191,2 171,2 151,9 -331,1 -311,1 -291,3 -251,1 -291,1 -271,2 -251,1 -291,1 -271,1
-251,1 351,1 331,1 -271,1 351,1 331,2 311,1 291,1 351,1 331,1 311,2 291,2 271,1 331,1 311,2 291,2
271,2 251,1 311,2 291,2 271,3 251,2 311,1 291,2 271,3 251,2 231,2 291,3 271,2 251,3 231,2 211,1
291,2 271,3 251,2 231,2 211,2 191,1 291,2 271,2 251,3 231,2 211,2 191,2 291,1 271,3 251,2 231,3
211,2 191,1 171,2 291,1 271,3 251,2 231,2 211,2 191,2 171,2 151,1 271,3 251,3 231,2 211,2 191,2
171,2 151,2 271,3 251,2 231,3 211,2 191,1 171,2 151,4 271,3 251,2 231,2 211,2 191,2 171,2 151,5
271,3 251,2 231,2 211,2 191,2 171,2 151,6 271,2 251,3 231,2 211,2 191,2 171,2 151,7 271,2 251,3
231,2 211,2 191,1 171,2 151,9 -331,1 -311,1 -291,1 -311,1 -291,1 -271,1 -291,2 -271,1 -251,1 -291,1
-271,1 371,1 351,1 331,1 371,1 351,1 331,2 311,1 291,1 351,1 331,1 311,2 291,2 271,1 331,1 311,2
291,2 271,3 311,2 291,3 271,2 251,2 311,1 291,3 271,2 251,3 231,1 311,1 291,2 271,3 251,2 231,2
211,1 291,2 271,3 251,3 231,2 211,2 291,2 271,3 251,2 231,2 211,2 191,2 291,1 271,3 251,3 231,2
211,2 191,2 171,1 291,1 271,3 251,2 231,3 211,2 191,1 171,2 151,1 291,1 271,3 251,2 231,2 211,2
191,2 171,2 151,2 271,3 251,3 231,2 211,2 191,2 171,2 151,3 271,3 251,3 231,2 211,2 191,2 171,2
151,4 271,3 251,2 231,3 211,2 191,1 171,2 151,6 271,3 251,2 231,2 211,2 191,2 171,2 151,7 -351,1
-331,1 -291,1 -311,1 -291,1 -271,1 -311,1 -291,1 -271,1 -251,1 -291,2 371,1 351,1 331,1 371,1 351,1
331,2 311,2 351,1 331,2 311,2 291,2 331,2 311,2 291,2 271,2 311,3 291,2 271,2 251,2 311,2 291,2
271,3 251,2 231,1 311,1 291,3 271,2 251,3 231,2 291,3 271,3 251,2 231,2 211,2 291,2 271,3 251,3
231,2 211,2 191,1 291,2 271,3 251,2 231,3 211,2 191,2 291,1 271,3 251,3 231,2 211,2 191,2 171,2
291,1 271,3 251,3 231,2 211,2 191,2 171,2 151,1 291,1 271,3 251,2 231,3 211,2 191,2 171,1 151,3
291,1 271,3 251,2 231,2 211,2 191,2 171,2 151,4 271,3 251,3 231,2 211,2 191,2 171,2 151,5 271,3
251,3 231,2 211,2 191,2 171,2 151,6 -351,1 -331,1 -291,1 -311,1 -291,1 -271,1 -311,1 -291,1 -271,2
-291,2 371,1 351,1 331,1 371,1 351,1 331,2 311,2 351,1 331,2 311,2 291,2 331,2 311,2 291,2 271,2
331,1 311,2 291,2 271,3 251,1 311,2 291,2 271,3 251,2 231,1 311,1 291,3 271,2 251,3 231,2 291,3
271,3 251,2 231,2 211,2 291,3 271,2 251,3 231,2 211,2 191,1 291,2 271,3 251,2 231,3 211,2 191,2
291,2 271,3 251,2 231,2 211,2 191,2 171,2 291,2 271,2 251,3 231,2 211,2 191,2 171,2 151,1 291,1
271,3 251,3 231,2 211,2 191,2 171,1 151,3 291,1 271,3 251,2 231,2 211,2 191,2 171,2 151,4 291,1
271,3 251,2 231,2 211,2 191,2 171,2 151,5 291,1 271,2 251,3 231,2 211,2 191,2 171,2 151,6 -385,2
-321,1 -385,1 -321,2 -385,1 -321,2 -289,1 -321,3 -289,2 -321,2 -289,3 -257,1 -321,2 -289,3 -257,2
-289,5 -257,2 -225,1 -289,5 -257,1 385,2 321,1 -321,1 -289,2 385,3 321,3 289,1 385,4 321,3 289,4
385,2 321,4 289,4 257,2 321,5 289,4 257,4 321,3 289,5 257,4 225,2 321,2 289,5 257,5 225,3 321,1
289,6 257,4 225,4 193,1 -385,5 -321,1 -385,1 -321,2 -289,1 -385,1 -321,2 -289,2 -321,3 -289,2 -257,1
-321,2 -289,4 -257,1 -321,2 -289,4 -257,2 -289,5 -257,1 385,2 321,1 -321,1 -289,2 385,4 321,2 289,1
385,5 321,3 289,3 385,3 321,4 289,4 257,1 385,1 321,4 289,5 257,3 321,4 289,5 257,4 225,1 321,3
289,5 257,4 225,3 321,2 289,5 257,5 225,3 193,1 -385,5 -321,1 -385,2 -321,1 -289,1 -385,2 -321,2
-289,1 -321,4 -289,2 -321,3 -289,3 -257,1 -321,2 -289,4 -257,2 -321,2 -289,4 385,3 -321,1 -289,2
385,4 321,3 385,5 321,4 289,2 385,3 321,4 289,4 257,1 385,2 321,4 289,5 257,2 321,5 289,5 257,4
321,4 289,5 257,4 225,2 -385,5 -321,1 -385,2 -321,2 -385,2 -321,2 -289,1 -385,1 -321,3 -289,2 -321,4
-289,2 -257,1 -321,3 -289,4 -257,1 -321,2 -289,4 385,3 -385,1 -321,1 -289,1 385,4 321,3 385,6 321,3
289,2 385,4 321,4 289,4 385,2 321,5 289,4 257,2 321,6 289,4 257,4 321,4 289,6 257,4 225,1 -385,5
-321,1 -385,2 -321,2 -385,2 -321,2 -289,1 -385,2 -321,2 -289,2 -321,4 -289,3 -321,4 -289,3 -257,1
-321,3 -289,3 385,3 -385,1 -321,1 -289,1 385,5 321,2 385,6 321,4 289,1 385,4 321,5 289,3 385,3 321,4
289,5 257,1 385,1 321,5 289,5 257,3 321,5 289,5 257,5 -385,1 -417,1 -385,7 -321,1 -385,2 -321,2
-289,1 -385,2 -321,3 -289,1 -385,1 -321,4 -289,2 -321,4 -289,3 -257,1 -321,4 -289,2 385,3 -385,1
-321,2 385,5 321,2 385,7 321,3 289,1 385,5 321,4 289,3 385,3 321,5 289,5 385,2 321,5 289,5 257,2
-417,2 -385,7 -321,1 -385,3 -321,2 -385,3 -321,2 -289,1 -385,2 -321,3 -289,2 -321,5 -289,3 -321,5
-289,1 385,3 -385,1 -321,2 417,1 385,5 321,1 417,1 385,6 321,4 385,6 321,4 289,2 385,4 321,5 289,4
385,2 321,6 289,5 257,1 -417,2 -385,1 -417,1 -385,5 -321,1 -385,3 -321,2 -385,3 -321,2 -289,1 -385,3
-321,3 -289,1 -385,2 -321,4 -289,2 -321,5 -289,1 385,3 -385,1 -321,2 417,1 385,5 321,1 417,1 385,7
321,3 385,6 321,5 289,1 385,5 321,5 289,3 385,3 321,6 289,5 -417,2 -385,1 -417,1 -385,2 -417,1
-385,2 -321,1 -385,4 -321,1 -385,4 -321,2 -385,3 -321,3 -289,1 -385,2 -321,4 -289,2 -385,1 -321,5
417,1 385,2 -385,1 -321,2 417,1 385,6 417,2 385,7 321,2 385,7 321,4 289,1 385,6 321,4 289,3 385,4
321,5 289,5 -417,2 -385,1 -417,1 -385,2 -417,1 -385,7 -321,1 -385,4 -321,2 -385,4 -321,2 -289,1
-385,3 -321,4 -289,1 -385,2 -321,4 417,1 385,2 -385,1 -321,2 417,2 385,5 417,2 385,7 321,2 385,8
321,4 385,6 321,5 289,2 385,5 321,5 289,4 -417,2 -385,1 -417,1 -385,2 -417,1 -385,7 -321,1 -385,4
-321,2 -385,4 -321,3 -385,4 -321,3 -289,1 -385,3 -321,3 417,1 385,2 -385,2 -321,1 417,2 385,5 417,2
385,8 321,1 385,8 321,4 385,7 321,5 289,1 -417,2 -385,1 -417,1 -385,2 -417,1 -385,7 -321,1 -385,5
-321,1 -385,5 -321,2 -385,4 -321,3 -289,1 -385,4 -321,2 417,1 385,2 -385,3 417,2 385,5 417,2 385,8
321,1 385,9 321,3 385,8 321,4 289,1 -481,1 -417,3 -385,2 -417,1 -385,13 -321,1 -385,5 -321,2 -385,5
-321,2 -289,1 -385,4 -321,1 481,1 417,2 385,1 -385,2 481,1 417,2 385,5 417,3 385,18 321,2 385,8
321,5 -481,2 -417,1 -481,1 -417,1 -385,1 -417,2 -385,2 -417,1 -385,9 -321,1 -385,5 -321,2 -385,5
-321,3 -385,5 481,1 417,2 385,1 -385,2 481,1 417,3 385,4 417,4 385,7 417,1 385,9 321,2 385,9 321,4
-481,2 -417,1 -481,1 -417,1 -385,1 -481,1 -417,1 -385,2 -417,2 -385,15 -321,1 -385,6 -321,2 -385,5
481,2 417,2 -417,1 -385,1 481,2 417,3 385,3 481,1 417,4 385,6 417,2 385,9 321,1 385,10 321,3 -481,2
-417,1 -481,1 -417,1 -385,1 -481,1 -417,1 -385,2 -417,2 -385,3 -417,1 -385,11 -321,1 -385,6 -321,2
-385,5 481,2 417,2 -417,1 -385,1 481,3 417,2 385,3 481,2 417,3 385,6 417,3 385,20 321,2 -481,4
-417,2 -481,1 -417,2 -385,1 -417,2 -385,3 -417,2 -385,4 -417,1 -385,13 -321,1 -385,5 481,2 417,2
-417,1 -385,1 481,3 417,3 385,2 481,2 417,4 385,5 417,4 385,8 417,1 385,11 321,1 -481,5 -417,1
-481,1 -417,2 -385,1 -481,1 -417,2 -385,2 -417,3 -385,3 -417,2 -385,12 -321,1 -385,5 481,3 417,1
-417,1 -385,1 481,4 417,3 385,1 481,3 417,4 385,4 417,5 385,7 417,2 385,11 -481,5 -417,1 -481,2
-417,1 -385,1 -481,1 -417,2 -385,2 -417,3 -385,3 -417,2 -385,5 -417,1 -385,12 481,3 417,1 -417,1
-385,1 481,4 417,3 385,1 481,3 417,4 385,4 417,5 385,7 417,3 385,10 -481,5 -417,1 -481,2 -417,1
-385,1 -481,2 -417,1 -385,2 -417,3 -385,3 -417,3 -385,4 -417,2 -385,11 481,4 -481,1 -385,1 481,4
417,4 481,4 417,4 385,3 481,1 417,5 385,6 -281,22 -1,54 1,1 -1,9 1,2 -1,10 1,2 -1,9 1,4 -1,8 1,6
-1,7 1,8 -1,6 1,10 -1,6 1,11 -1,5 1,13 -1,4 1,15 -1,4 1,16 -1,3 1,18 -1,3 1,19 -1,3 1,20 -1,2 1,22
-1,2 1,21 -1,2 1,19 -1,2 1,17 -1,2 1,16 -1,2 1,14 -1,1 1,14 -1,1 1,13 -1,1 1,10 -1,2 1,8 -1,2 1,7
-1,1 1,8 -1,1 1,7 -1,1 1,6 -1,1 1,6 -1,1 1,5 -1,1 1,4 -1,1 1,4 -1,1 1,4 -1,1 1,3 -1,1 1,3 -1,1 1,3
-1,1 1,2 -1,1 1,2 -1,1 1,1 -1,1 1,1 -1,1 1,1 -1,1 1,3 -1,1 1,4 -137,64 137,2 -137,11 137,1 -137,10
137,3 -137,9 137,5 -137,8 137,7 -137,7 161,1 137,8 -137,6 197,1 137,10 -137,5 245,1 137,12 -137,4
317,1 173,1 137,13 -137,4 233,1 137,15 -137,3 305,1 161,1 137,16 -137,3 245,1 137,18 -137,3 185,1
137,19 -137,2 293,1 149,1 137,20 -137,2 257,1 137,22 -137,2 233,1 137,20 -137,2 197,1 137,18 -137,2
173,1 137,16 -137,2 161,1 137,15 -137,1 317,1 137,15 -137,1 317,1 137,13 -137,1 305,1 149,1 137,10
-137,2 209,1 137,9 -137,2 149,1 137,8 -137,1 269,1 137,8 -137,1 221,1 137,7 -137,1 317,1 137,7
-137,1 269,1 137,6 -137,1 221,1 137,5 -137,1 185,1 137,5 -221,1 269,1 137,4 -209,1 233,1 137,4
-185,1 185,1 137,3 -185,1 149,1 137,3 -281,1 221,1 137,3 -281,1 185,1 137,2 -257,1 149,1 137,2
-245,1 137,2 -317,1 173,1 137,1 -305,1 137,2 -281,1 137,2 317,1 137,1 -317,1 137,1 317,1 137,1 281,1
137,1 245,1 137,1 -137,65 137,1 -137,11 197,1 -137,10 197,1 137,2 -137,9 209,1 137,4 -137,8 221,1
137,6 -137,7 245,1 161,1 137,7 -137,6 257,1 185,1 137,9 -137,5 281,1 221,1 137,11 -137,4 317,1 245,1
173,1 137,12 -137,4 281,1 209,1 137,14 -137,3 317,1 245,1 173,1 137,15 -137,3 281,1 209,1 137,17
-137,3 257,1 185,1 137,18 -137,2 305,1 233,1 149,1 137,19 -137,2 293,1 221,1 137,21 -137,2 281,1
197,1 137,20 -137,2 257,1 173,1 137,19 -149,1 -137,1 245,1 161,1 137,17 -161,1 -137,1 245,1 149,1
137,15 -185,1 317,1 233,1 137,15 -197,1 317,1 233,1 137,14 -137,1 317,1 233,1 149,1 137,10 -185,1
-137,1 269,1 173,1 137,9 -173,1 -137,1 233,1 149,1 137,8 -161,1 293,1 209,1 137,8 -161,1 269,1 185,1
137,7 -221,1 317,1 221,1 137,7 -221,1 293,1 197,1 137,6 -209,1 269,1 173,1 137,5 -209,1 257,1 149,1
137,5 -269,1 293,1 185,1 137,4 -269,1 281,1 161,1 137,4 -257,1 257,1 137,4 -257,1 233,1 137,4 -305,1
269,1 149,1 137,3 -305,1 257,1 137,3 -293,1 233,1 137,3 -281,1 221,1 137,3 -317,1 245,1 137,2 -317,1
221,1 137,2 -305,1 209,1 137,2 317,1 197,1 137,1 -317,1 209,1 137,1 317,1 197,1 137,1 305,1 173,1
137,1 -137,65 185,1 -137,22 245,1 185,1 137,1 -137,9 245,1 185,1 137,3 -137,8 257,1 197,1 137,5
-137,7 269,1 209,1 161,1 137,6 -137,6 281,1 233,1 173,1 137,8 -137,5 293,1 257,1 197,1 137,10 -137,4
317,1 269,1 221,1 161,1 137,11 -137,4 293,1 245,1 185,1 137,13 -137,3 317,1 269,1 221,1 161,1 137,14
-149,1 -137,2 293,1 245,1 197,1 137,16 -149,1 -137,2 281,1 233,1 173,1 137,17 -161,1 -137,1 317,1
269,1 209,1 149,1 137,18 -161,1 -149,1 305,1 257,1 197,1 137,20 -173,1 -149,1 293,1 233,1 185,1
137,21 -197,1 -149,1 281,1 221,1 173,1 137,19 -209,1 -173,1 269,1 221,1 149,1 137,17 -209,1 -185,1
269,1 209,1 149,1 137,16 -233,1 317,1 257,1 197,1 137,15 -233,1 317,1 257,1 197,1 137,14 -185,1
317,1 269,1 209,1 149,1 137,11 -233,1 -197,1 281,1 221,1 161,1 137,10 -221,1 -185,1 269,1 209,1
137,10 -221,1 305,1 245,1 185,1 137,9 -209,1 293,1 233,1 161,1 137,8 -257,1 317,1 257,1 185,1 137,7
-257,1 305,1 233,1 173,1 137,6 -245,1 293,1 221,1 149,1 137,6 -245,1 281,1 209,1 137,6 -293,1 305,1
233,1 161,1 137,5 -281,1 293,1 221,1 137,5 -281,1 281,1 197,1 137,4 -281,1 269,1 185,1 137,4 -305,1
293,1 209,1 137,4 -305,1 281,1 197,1 137,3 -305,1 269,1 185,1 137,3 -293,1 257,1 173,1 137,3 -317,1
269,1 185,1 137,2 -317,1 257,1 173,1 137,2 -305,1 245,1 161,1 137,2 317,1 233,1 149,1 137,1 -317,1
245,1 161,1 137,1 317,1 233,1 149,1 137,1 305,1 221,1 137,2 -137,36 -149,1 -137,8 -161,1 -137,9
-173,1 -149,1 -137,8 221,1 -137,23 209,1 161,1 -137,9 257,1 209,1 161,1 137,2 -137,8 269,1 221,1
173,1 137,4 -149,1 -137,6 269,1 233,1 185,1 137,6 -161,1 -137,5 281,1 245,1 197,1 161,1 137,7 -173,1
-161,1 -137,3 293,1 257,1 221,1 173,1 137,9 -161,1 -149,1 -137,2 317,1 281,1 233,1 197,1 149,1
137,10 -161,1 -149,1 -137,2 293,1 257,1 209,1 173,1 137,12 -161,1 -149,1 -137,1 305,1 269,1 233,1
197,1 149,1 137,13 -197,1 -149,1 -137,1 293,1 257,1 221,1 173,1 137,15 -197,1 -173,1 317,1 281,1
245,1 197,1 161,1 137,16 -197,1 -185,1 305,1 269,1 233,1 185,1 137,18 -209,1 -185,1 305,1 257,1
221,1 173,1 137,19 -209,1 -185,1 293,1 257,1 209,1 161,1 137,20 -233,1 -197,1 281,1 245,1 197,1
149,1 137,20 -233,1 317,1 281,1 233,1 185,1 137,19 -245,1 317,1 269,1 233,1 185,1 137,17 -257,1
317,1 269,1 221,1 173,1 137,16 -257,1 317,1 269,1 221,1 173,1 137,15 -221,1 317,1 269,1 233,1 185,1
137,12 -257,1 -221,1 293,1 245,1 197,1 149,1 137,10 -245,1 317,1 269,1 221,1 173,1 137,10 -245,1
305,1 257,1 209,1 161,1 137,9 -245,1 293,1 245,1 197,1 137,9 -269,1 317,1 269,1 209,1 161,1 137,7
-269,1 305,1 257,1 197,1 149,1 137,7 -269,1 293,1 245,1 185,1 137,7 -269,1 281,1 233,1 173,1 137,6
-293,1 305,1 245,1 185,1 137,6 -293,1 293,1 233,1 173,1 137,5 -293,1 281,1 233,1 161,1 137,5 -293,1
281,1 221,1 149,1 137,4 -317,1 293,1 233,1 173,1 137,4 -317,1 281,1 221,1 161,1 137,3 -305,1 281,1
209,1 149,1 137,3 -305,1 269,1 209,1 137,4 -317,1 281,1 209,1 149,1 137,2 -317,1 269,1 209,1 137,3
-317,1 257,1 197,1 137,3 317,1 257,1 185,1 137,2 -317,1 269,1 197,1 137,2 317,1 257,1 185,1 137,2
317,1 245,1 173,1 137,2 -137,15 -149,1 -137,5 -149,1 -137,6 -173,1 -149,1 -137,6 -185,1 -161,1
-137,7 -197,1 -173,1 -149,1 -137,7 -197,1 -185,1 -161,1 -137,31 233,1 197,1 -137,9 281,1 233,1 197,1
161,1 137,1 -137,8 281,1 245,1 209,1 161,1 137,3 -185,1 -137,6 281,1 245,1 221,1 173,1 137,5 -197,1
-173,1 -137,4 293,1 257,1 221,1 185,1 149,1 137,6 -197,1 -185,1 -161,1 -137,2 305,1 269,1 233,1
209,1 161,1 137,8 -197,1 -185,1 -173,1 -137,1 317,1 281,1 257,1 221,1 185,1 149,1 137,9 -197,1
-185,1 -173,1 -137,1 293,1 269,1 233,1 197,1 161,1 137,11 -197,1 -185,1 -161,1 317,1 281,1 257,1
221,1 185,1 149,1 137,12 -221,1 -185,1 -161,1 305,1 269,1 233,1 209,1 161,1 137,14 -221,1 -209,1
317,1 293,1 257,1 221,1 185,1 149,1 137,15 -221,1 -209,1 317,1 281,1 245,1 209,1 173,1 137,17 -233,1
-209,1 305,1 269,1 233,1 209,1 161,1 137,18 -233,1 -209,1 305,1 269,1 233,1 197,1 149,1 137,19
-245,1 -221,1 293,1 257,1 221,1 185,1 149,1 137,20 -257,1 317,1 293,1 257,1 209,1 173,1 137,19
-257,1 317,1 281,1 245,1 209,1 173,1 137,18 -269,1 317,1 281,1 245,1 209,1 161,1 137,16 -269,1 317,1
281,1 245,1 197,1 161,1 137,15 -245,1 317,1 281,1 245,1 209,1 173,1 137,13 -269,1 -245,1 293,1 257,1
221,1 185,1 137,12 -269,1 317,1 281,1 245,1 209,1 161,1 137,10 -257,1 305,1 269,1 233,1 197,1 149,1
137,9 -257,1 305,1 257,1 221,1 173,1 137,9 -281,1 317,1 281,1 233,1 185,1 149,1 137,8 -281,1 305,1
269,1 221,1 185,1 137,8 -281,1 305,1 257,1 209,1 173,1 137,7 -281,1 293,1 245,1 209,1 161,1 137,6
-305,1 305,1 257,1 221,1 173,1 137,6 -305,1 305,1 257,1 209,1 161,1 137,5 -293,1 293,1 245,1 197,1
149,1 137,5 -293,1 281,1 233,1 185,1 137,5 -317,1 305,1 245,1 197,1 149,1 137,4 -317,1 293,1 245,1
197,1 137,5 -305,1 281,1 233,1 185,1 137,4 -305,1 281,1 233,1 173,1 137,4 -317,1 293,1 233,1 185,1
137,3 -317,1 281,1 233,1 173,1 137,3 -317,1 269,1 221,1 161,1 137,3 317,1 269,1 209,1 161,1 137,2
-317,1 281,1 221,1 161,1 137,2 317,1 269,1 209,1 149,1 137,2 -137,10 -161,1 -149,1 -137,3 -185,1
-161,1 -137,4 -185,1 -173,1 -149,1 -137,4 -209,1 -173,1 -149,1 -137,5 -209,1 -185,1 -161,1 -137,6
-221,1 -197,1 -173,1 -137,7 -221,1 -197,1 -173,1 -137,8 -161,1 -149,1 -137,10 -161,2 -137,9 245,1
209,1 -173,1 -161,1 -149,1 -137,6 281,1 245,1 209,1 173,1 149,1 -161,2 -149,1 -137,4 317,1 281,1
245,1 221,1 185,1 149,1 137,2 -209,1 -161,1 -149,1 -137,3 317,1 281,1 257,1 221,1 197,1 161,1 137,4
-221,1 -197,1 -149,1 -137,2 317,1 293,1 257,1 233,1 209,1 173,1 137,6 -221,1 -209,1 -185,1 -137,1
317,1 293,1 269,1 245,1 221,1 185,1 149,1 137,7 -221,1 -209,1 -197,1 -161,1 305,1 281,1 257,1 233,1
197,1 161,1 137,9 -221,1 -209,1 -197,1 317,1 293,1 269,1 245,1 209,1 185,1 149,1 137,10 -221,1
-209,1 -185,1 305,1 281,1 257,1 233,1 197,1 161,1 137,12 -233,1 -209,1 -185,1 293,1 269,1 245,1
221,1 185,1 149,1 137,13 -233,1 -221,1 317,1 293,1 257,1 233,1 209,1 173,1 137,15 -245,1 -221,1
305,1 281,1 257,1 221,1 197,1 161,1 137,16 -245,1 -233,1 305,1 281,1 245,1 221,1 185,1 149,1 137,17
-245,1 -233,1 293,1 269,1 245,1 209,1 173,1 137,19 -257,1 317,1 293,1 269,1 233,1 197,1 161,1 137,20
-269,1 317,1 293,1 257,1 221,1 197,1 161,1 137,20 -269,1 317,1 281,1 257,1 221,1 185,1 149,1 137,18
-269,1 317,1 281,1 245,1 221,1 185,1 149,1 137,17 -281,1 317,1 281,1 245,1 209,1 173,1 137,16 -257,1
317,1 281,1 257,1 221,1 185,1 161,1 137,13 -281,1 -257,1 293,1 269,1 233,1 197,1 161,1 137,12 -269,1
317,1 293,1 257,1 221,1 185,1 149,1 137,11 -269,1 305,1 281,1 245,1 209,1 173,1 137,11 -269,1 305,1
269,1 233,1 197,1 161,1 137,10 -293,1 317,1 281,1 245,1 209,1 173,1 137,9 -293,1 305,1 269,1 233,1
197,1 161,1 137,8 -281,1 305,1 269,1 233,1 185,1 149,1 137,7 -281,1 293,1 257,1 221,1 173,1 137,8
-305,1 305,1 269,1 233,1 185,1 149,1 137,6 -305,1 305,1 269,1 221,1 185,1 137,7 -305,1 293,1 257,1
209,1 173,1 137,6 -305,1 293,1 245,1 209,1 161,1 137,5 -317,1 305,1 257,1 221,1 173,1 137,5 -317,1
293,1 257,1 209,1 161,1 137,5 -317,1 293,1 245,1 197,1 161,1 137,4 -305,1 281,1 245,1 197,1 149,1
137,4 -317,1 293,1 245,1 197,1 161,1 137,4 -317,1 281,1 245,1 197,1 149,1 137,3 -317,1 281,1 233,1
185,1 137,4 317,1 281,1 233,1 185,1 137,4 -317,1 281,1 233,1 185,1 137,3 317,1 269,1 221,1 173,1
137,3 -137,6 -161,1 -137,3 -173,1 -161,1 -137,3 -197,1 -173,1 -149,1 -137,3 -197,1 -173,1 -161,1
-137,4 -209,1 -185,1 -161,1 -137,5 -209,1 -185,1 -173,1 -137,6 -221,1 -197,1 -173,1 -149,1 -137,6
-221,1 -209,1 -185,1 -149,1 -137,6 269,1 -173,1 -161,1 -137,10 -173,1 -161,1 -149,1 -137,7 269,1
233,1 209,1 -173,1 -161,2 -137,5 305,1 269,1 233,1 209,1 185,1 161,1 -173,1 -161,2 -137,4 293,1
269,1 245,1 221,1 185,1 161,1 137,2 -209,1 -173,1 -161,1 -137,2 317,1 293,1 269,1 245,1 221,1 197,1
173,1 137,4 -221,1 -197,1 -161,1 -137,1 317,1 293,1 281,1 257,1 233,1 209,1 173,1 149,1 137,5 -221,1
-209,1 -185,1 -137,1 305,1 281,1 269,1 245,1 221,1 185,1 161,1 137,7 -221,1 -209,1 -197,1 317,1
293,1 269,1 257,1 221,1 197,1 173,1 149,1 137,8 -221,1 -209,1 -197,1 305,1 281,1 257,1 233,1 209,1
185,1 161,1 137,10 -221,1 -209,1 317,1 293,1 269,1 245,1 221,1 197,1 173,1 137,12 -233,1 -209,1
305,1 281,1 269,1 245,1 221,1 185,1 161,1 137,13 -233,1 317,1 305,1 281,1 257,1 233,1 209,1 173,1
149,1 137,14 -233,1 317,1 293,1 269,1 245,1 221,1 197,1 161,1 137,16 -245,1 317,1 293,1 269,1 245,1
221,1 185,1 161,1 137,17 -245,1 305,1 281,1 257,1 233,1 209,1 185,1 149,1 137,18 -257,1 305,1 281,1
257,1 233,1 197,1 173,1 137,20 -257,1 305,1 281,1 257,1 221,1 197,1 161,1 137,21 -257,1 305,1 281,1
245,1 221,1 185,1 161,1 137,19 -269,1 305,1 269,1 245,1 221,1 185,1 149,1 137,18 -269,1 305,1 269,1
245,1 209,1 185,1 149,1 137,16 -245,1 305,1 281,1 245,1 221,1 197,1 161,1 137,14 -269,1 317,1 281,1
257,1 233,1 197,1 173,1 137,13 -269,1 305,1 281,1 245,1 221,1 185,1 161,1 137,12 317,1 293,1 269,1
233,1 209,1 173,1 149,1 137,11 317,1 293,1 257,1 233,1 197,1 173,1 137,11 -281,1 305,1 269,1 245,1
209,1 173,1 137,10 -281,1 293,1 269,1 233,1 197,1 161,1 137,9 317,1 293,1 257,1 221,1 197,1 161,1
137,8 317,1 281,1 245,1 221,1 185,1 149,1 137,7 -293,1 293,1 257,1 233,1 197,1 161,1 137,7 -293,1
293,1 257,1 221,1 185,1 149,1 137,6 317,1 281,1 245,1 209,1 173,1 137,7 317,1 281,1 245,1 209,1
173,1 137,6 -305,1 293,1 257,1 221,1 173,1 137,6 317,1 281,1 245,1 209,1 173,1 137,5 317,1 281,1
245,1 209,1 161,1 137,5 317,1 269,1 233,1 197,1 161,1 137,4 317,1 281,1 245,1 209,1 161,1 137,4
317,1 281,1 233,1 197,1 161,1 137,4 305,1 269,1 233,1 185,1 149,1 137,3 -137,3 -149,1 -137,2 -173,1
-149,1 -137,2 -197,1 -161,1 -137,3 -209,1 -173,1 -149,1 -137,3 -209,1 -185,1 -161,1 -137,4 -209,1
-185,1 -173,1 -137,5 -209,1 -197,1 -173,1 -149,1 -137,5 -221,1 -197,1 -185,1 -149,1 -137,6 -221,1
-209,1 -185,1 -149,1 -137,5 293,1 233,1 -173,1 -161,1 -137,8 293,1 257,1 -173,2 -149,1 -137,5 305,1
281,1 257,1 221,1 197,1 -185,1 -173,1 -161,1 -137,3 317,1 293,1 269,1 245,1 233,1 209,1 185,1 161,1
-185,1 -173,1 -161,1 -137,2 317,1 293,1 269,1 257,1 233,1 209,1 185,1 161,1 137,2 -209,1 -173,1
-161,1 -137,1 317,1 293,1 281,1 257,1 233,1 221,1 197,1 161,1 137,4 -221,1 -209,1 -161,1 317,1 305,1
281,1 269,1 245,1 221,1 197,1 173,1 149,1 137,5 -221,1 -209,1 -197,1 305,1 293,1 269,1 257,1 233,1
209,1 185,1 161,1 137,7 -221,1 -209,1 317,1 293,1 281,1 257,1 245,1 221,1 197,1 173,1 149,1 137,8
-221,1 -209,1 305,1 293,1 269,1 245,1 233,1 209,1 185,1 161,1 137,10 -221,1 317,1 305,1 281,1 257,1
245,1 221,1 197,1 173,1 149,1 137,11 -233,1 317,1 293,1 269,1 257,1 233,1 209,1 185,1 161,1 137,13
-233,1 305,1 293,1 269,1 245,1 221,1 197,1 173,1 149,1 137,14 317,1 305,1 281,1 257,1 245,1 221,1
197,1 161,1 137,16 317,1 305,1 281,1 257,1 233,1 209,1 185,1 161,1 137,17 317,1 293,1 281,1 257,1
233,1 209,1 173,1 149,1 137,18 317,1 293,1 269,1 245,1 221,1 197,1 173,1 137,20 317,1 293,1 269,1
245,1 221,1 197,1 161,1 137,21 317,1 293,1 269,1 245,1 209,1 185,1 161,1 137,21 317,1 293,1 269,1
233,1 209,1 185,1 149,1 137,19 317,1 293,1 269,1 233,1 209,1 185,1 149,1 137,17 317,1 293,1 269,1
245,1 221,1 197,1 173,1 137,15 -257,1 305,1 281,1 257,1 221,1 197,1 173,1 137,14 317,1 293,1 269,1
245,1 221,1 185,1 161,1 137,13 317,1 293,1 257,1 233,1 209,1 185,1 149,1 137,12 305,1 281,1 257,1
233,1 197,1 173,1 137,12 317,1 293,1 269,1 233,1 209,1 173,1 149,1 137,10 317,1 281,1 257,1 233,1
197,1 173,1 137,10 305,1 281,1 257,1 221,1 197,1 161,1 137,9 305,1 281,1 245,1 221,1 185,1 149,1
137,8 317,1 281,1 257,1 221,1 197,1 161,1 137,8 317,1 281,1 245,1 221,1 185,1 149,1 137,7 305,1
281,1 245,1 209,1 185,1 149,1 137,7 305,1 269,1 245,1 209,1 173,1 137,7 317,1 281,1 245,1 209,1
185,1 149,1 137,6 305,1 281,1 245,1 209,1 173,1 137,6 305,1 269,1 233,1 209,1 173,1 137,6 305,1
269,1 233,1 197,1 161,1 137,5 305,1 269,1 245,1 209,1 173,1 137,5 305,1 269,1 233,1 197,1 161,1
137,5 -137,3 -173,1 -137,2 -197,1 -161,1 -137,2 -209,1 -173,1 -149,1 -137,2 -221,1 -185,1 -161,1
-137,3 -209,1 -185,1 -173,1 -137,4 -221,1 -197,1 -173,1 -149,1 -137,4 -221,1 -197,1 -185,1 -149,1
-137,5 -221,1 -197,1 -185,1 -161,1 -137,6 -221,1 -209,1 -185,1 -161,1 -137,5 269,1 233,1 -185,1
-173,1 -149,1 -137,6 317,1 281,1 257,1 -185,1 -173,1 -161,1 -137,4 317,1 293,1 269,1 245,1 221,1
209,1 -185,1 -173,2 -137,2 317,1 305,1 281,1 269,1 245,1 233,1 209,1 185,1 173,1 -185,1 -173,2
-149,1 317,1 305,1 281,1 269,1 245,1 233,1 209,1 185,1 161,1 149,1 137,1 -209,1 -173,2 317,1 305,1
281,1 269,1 257,1 233,1 221,1 197,1 173,1 149,1 137,3 -221,1 -209,1 317,1 305,1 293,1 281,1 257,1
245,1 221,1 197,1 185,1 161,1 137,5 -221,1 -209,1 317,1 293,1 281,1 269,1 245,1 233,1 209,1 185,1
161,1 137,7 -221,1 317,1 305,1 293,1 269,1 257,1 233,1 221,1 197,1 173,1 149,1 137,8 -221,1 317,1
305,1 281,1 269,1 245,1 233,1 209,1 185,1 161,1 137,10 317,1 305,1 293,1 281,1 257,1 245,1 221,1
197,1 173,1 149,1 137,11 317,1 305,1 281,1 269,1 245,1 233,1 209,1 185,1 161,1 137,13 317,1 293,1
281,1 257,1 245,1 221,1 197,1 185,1 161,1 137,14 317,1 293,1 281,1 257,1 233,1 221,1 197,1 173,1
149,1 137,15 305,1 293,1 269,1 257,1 233,1 209,1 185,1 161,1 137,17 305,1 293,1 269,1 245,1 233,1
209,1 185,1 161,1 137,18 305,1 293,1 269,1 245,1 221,1 197,1 173,1 149,1 137,19 305,1 281,1 269,1
245,1 221,1 197,1 173,1 149,1 137,20 305,1 281,1 257,1 245,1 221,1 197,1 161,1 137,22 305,1 281,1
257,1 233,1 209,1 185,1 161,1 137,20 305,1 281,1 257,1 233,1 209,1 185,1 161,1 137,18 305,1 281,1
257,1 245,1 221,1 197,1 173,1 149,1 137,15 317,1 293,1 269,1 245,1 221,1 197,1 173,1 149,1 137,14
305,1 281,1 269,1 245,1 221,1 197,1 173,1 137,14 305,1 281,1 257,1 233,1 209,1 185,1 161,1 137,13
293,1 281,1 257,1 233,1 197,1 173,1 149,1 137,12 305,1 281,1 257,1 233,1 209,1 185,1 161,1 137,11
305,1 281,1 257,1 233,1 197,1 173,1 149,1 137,10 305,1 269,1 245,1 221,1 197,1 173,1 137,10 293,1
269,1 245,1 221,1 185,1 161,1 137,9 305,1 281,1 257,1 221,1 197,1 173,1 137,9 305,1 281,1 245,1
221,1 185,1 161,1 137,8 293,1 269,1 245,1 209,1 185,1 149,1 137,7 293,1 269,1 233,1 209,1 173,1
149,1 137,7 305,1 269,1 245,1 221,1 185,1 149,1 137,7 305,1 269,1 245,1 209,1 185,1 149,1 137,6
293,1 269,1 233,1 209,1 173,1 149,1 137,5 293,1 269,1 233,1 197,1 173,1 137,6 305,1 269,1 233,1
209,1 173,1 137,6 -137,3 -197,1 -137,2 -209,1 -173,1 -137,2 -221,1 -185,1 -149,1 -137,2 -221,1
-185,1 -161,1 -137,3 -209,1 -197,1 -173,1 -149,1 -137,3 -221,1 -197,1 -173,1 -149,1 -137,4 -221,1
-197,1 -185,1 -161,1 -137,5 -221,1 -209,1 -185,1 -161,1 -137,5 269,1 -221,1 -209,1 -197,1 -161,1
-149,1 -137,3 281,1 257,1 221,1 -185,1 -173,1 -149,1 -137,5 305,1 281,1 257,1 245,1 -185,2 -173,1
-137,3 305,1 293,1 269,1 257,1 233,1 221,1 197,1 -185,2 -173,1 -149,1 317,1 305,1 293,1 269,1 257,1
233,1 221,1 197,1 185,1 173,1 -185,2 -173,1 317,1 305,1 293,1 269,1 257,1 245,1 221,1 209,1 185,1
173,1 149,1 137,1 -221,1 -185,1 317,1 305,1 293,1 281,1 257,1 245,1 233,1 209,1 197,1 173,1 149,1
137,3 -221,1 317,1 305,1 293,1 281,1 269,1 257,1 233,1 221,1 197,1 185,1 161,1 149,1 137,4 -221,1
317,1 305,1 293,1 269,1 257,1 245,1 221,1 209,1 185,1 173,1 149,1 137,6 -221,1 317,1 293,1 281,1
269,1 245,1 233,1 209,1 197,1 173,1 161,1 137,8 317,1 305,1 293,1 281,1 257,1 245,1 221,1 209,1
185,1 161,1 149,1 137,9 317,1 305,1 281,1 269,1 257,1 233,1 221,1 197,1 173,1 161,1 137,11 317,1
293,1 281,1 257,1 245,1 221,1 209,1 185,1 173,1 149,1 137,12 305,1 293,1 281,1 257,1 245,1 221,1
197,1 185,1 161,1 137,14 305,1 293,1 269,1 257,1 233,1 209,1 197,1 173,1 149,1 137,15 305,1 281,1
269,1 245,1 233,1 209,1 185,1 161,1 149,1 137,16 305,1 281,1 269,1 245,1 221,1 209,1 185,1 161,1
137,18 305,1 281,1 257,1 245,1 221,1 197,1 173,1 149,1 137,19 293,1 281,1 257,1 245,1 221,1 197,1
173,1 149,1 137,20 293,1 281,1 257,1 233,1 209,1 197,1 173,1 149,1 137,21 293,1 281,1 257,1 233,1
209,1 185,1 161,1 137,21 293,1 281,1 257,1 233,1 209,1 185,1 161,1 137,20 305,1 281,1 257,1 245,1
221,1 197,1 173,1 161,1 137,17 305,1 293,1 269,1 245,1 221,1 209,1 185,1 161,1 137,15 305,1 281,1
257,1 245,1 221,1 197,1 173,1 149,1 137,14 293,1 281,1 257,1 233,1 209,1 185,1 161,1 137,14 293,1
269,1 245,1 233,1 209,1 185,1 161,1 137,13 305,1 281,1 257,1 233,1 209,1 185,1 161,1 137,12 305,1
281,1 257,1 233,1 209,1 185,1 149,1 137,11 293,1 269,1 245,1 221,1 197,1 173,1 149,1 137,10 293,1
269,1 245,1 221,1 197,1 173,1 137,10 305,1 281,1 257,1 221,1 197,1 173,1 149,1 137,9 293,1 269,1
245,1 221,1 197,1 173,1 137,9 293,1 269,1 245,1 221,1 185,1 161,1 137,8 293,1 269,1 233,1 209,1
185,1 161,1 137,8 293,1 269,1 245,1 221,1 185,1 161,1 137,7 293,1 269,1 245,1 209,1 185,1 161,1
137,7 293,1 269,1 233,1 209,1 185,1 149,1 137,6 -137,1 -161,1 -137,1 -197,1 -149,1 -137,1 -209,1
-173,1 -137,2 -209,1 -185,1 -161,1 -137,2 -221,1 -197,1 -173,1 -149,1 -137,2 -209,1 -197,1 -173,1
-149,1 -137,3 -221,1 -197,1 -185,1 -161,1 -137,4 -221,1 -197,1 -185,1 -161,1 -137,5 -221,1 -209,1
-185,1 -161,1 -149,1 -137,3 293,1 269,1 -221,1 -209,1 -197,1 -173,1 -149,1 -137,2 305,1 269,1 245,1
221,1 -185,2 -161,1 -137,3 317,1 305,1 293,1 269,1 257,1 233,1 -197,1 -185,1 -173,1 -149,1 317,1
305,1 293,1 281,1 269,1 257,1 233,1 221,1 197,1 -197,1 -185,1 -173,1 317,1 305,1 293,1 281,1 269,1
257,1 233,1 221,1 209,1 185,1 173,1 -197,1 -185,1 317,1 305,1 293,1 281,1 269,1 257,1 245,1 221,1
209,1 185,1 173,1 161,1 137,1 -209,1 317,1 305,1 293,1 281,1 269,1 257,1 245,1 233,1 209,1 197,1
173,1 161,1 137,3 317,2 305,1 293,1 281,1 257,1 245,1 233,1 221,1 197,1 185,1 161,1 149,1 137,4
317,1 305,1 293,1 281,1 269,1 257,1 245,1 221,1 209,1 185,1 173,1 149,1 137,6 317,1 305,1 293,1
281,1 257,1 245,1 233,1 209,1 197,1 185,1 161,1 137,8 305,1 293,1 281,1 269,1 257,1 245,1 221,1
209,1 185,1 173,1 149,1 137,9 305,1 293,1 281,1 269,1 245,1 233,1 221,1 197,1 185,1 161,1 137,11
305,1 293,1 269,1 257,1 245,1 221,1 209,1 185,1 173,1 149,1 137,12 293,1 281,1 269,1 257,1 233,1
221,1 197,1 185,1 161,1 137,14 293,1 281,1 269,1 245,1 233,1 209,1 197,1 173,1 161,1 137,15 293,1
281,1 269,1 245,1 233,1 209,1 185,1 173,1 149,1 137,16 293,1 281,1 257,1 245,1 221,1 209,1 185,1
161,1 149,1 137,17 293,1 281,1 257,1 245,1 221,1 197,1 185,1 161,1 137,19 293,1 269,1 257,1 233,1
221,1 197,1 173,1 149,1 137,20 293,1 269,1 257,1 233,1 209,1 197,1 173,1 149,1 137,21 293,1 269,1
257,1 233,1 209,1 185,1 173,1 149,1 137,21 293,1 269,1 257,1 233,1 209,1 185,1 161,1 137,21 293,1
269,1 257,1 233,1 221,1 197,1 185,1 161,1 137,18 305,1 281,1 257,1 245,1 221,1 209,1 185,1 161,1
149,1 137,15 293,1 281,1 257,1 233,1 221,1 197,1 173,1 149,1 137,15 293,1 269,1 257,1 233,1 209,1
185,1 173,1 149,1 137,14 281,1 269,1 245,1 221,1 209,1 185,1 161,1 137,14 293,1 281,1 257,1 233,1
209,1 185,1 161,1 149,1 137,12 293,1 269,1 245,1 233,1 209,1 185,1 161,1 137,12 293,1 269,1 245,1
221,1 197,1 173,1 149,1 137,11 281,1 269,1 245,1 221,1 197,1 173,1 149,1 137,10 293,1 269,1 245,1
221,1 197,1 173,1 149,1 137,10 293,1 269,1 245,1 221,1 197,1 173,1 149,1 137,9 281,1 269,1 245,1
221,1 197,1 161,1 137,9 281,1 257,1 233,1 209,1 185,1 161,1 137,9 293,1 269,1 245,1 221,1 197,1
161,1 137,8 293,1 269,1 233,1 209,1 185,1 161,1 137,8 -137,1 -173,1 -137,1 -209,1 -149,1 -137,1
-209,1 -185,1 -137,2 -209,1 -197,1 -161,1 -137,2 -221,1 -197,1 -173,1 -149,1 -137,2 -209,1 -197,1
-185,1 -149,1 -137,3 -221,1 -197,1 -185,1 -161,1 -137,4 -221,1 -197,1 -185,1 -161,1 -149,1 -137,3
293,1 -221,1 -209,1 -185,1 -161,1 -149,1 -137,2 293,1 269,1 245,1 -221,1 -209,1 -197,1 -173,1 -149,1
-137,1 305,1 281,1 257,1 233,1 209,1 -197,1 -185,1 -161,1 -137,2 317,1 305,1 293,1 269,1 257,1 245,1
233,1 -197,1 -185,1 -173,1 317,1 305,1 293,1 281,1 269,1 257,1 245,1 233,1 209,1 197,1 -197,1 -185,1
317,1 305,1 293,1 281,1 269,1 257,1 245,1 233,1 221,1 197,1 185,1 173,1 -197,1 317,1 305,1 293,1
281,1 269,1 257,1 245,1 233,1 221,1 197,1 185,1 173,1 161,1 137,1 317,1 305,2 293,1 281,1 269,1
245,1 233,1 221,1 209,1 185,1 173,1 161,1 137,3 317,1 305,1 293,1 281,1 269,1 257,1 245,1 233,1
209,1 197,1 185,1 161,1 149,1 137,4 317,1 305,1 293,1 281,1 257,1 245,1 233,1 221,1 197,1 185,1
173,1 149,1 137,6 305,1 293,1 281,1 269,1 257,1 245,1 221,1 209,1 197,1 173,1 161,1 137,8 305,1
293,1 281,1 269,1 245,1 233,1 221,1 209,1 185,1 173,1 149,1 137,9 305,1 293,1 269,1 257,1 245,1
233,1 209,1 197,1 173,1 161,1 137,11 293,1 281,1 269,1 257,1 233,1 221,1 209,1 185,1 173,1 149,1
137,12 293,1 281,1 269,1 245,1 233,1 221,1 197,1 185,1 161,1 149,1 137,13 293,1 281,1 257,1 245,1
233,1 209,1 197,1 173,1 161,1 137,15 293,1 281,1 257,1 245,1 221,1 209,1 185,1 173,1 149,1 137,16
293,1 269,1 257,1 245,1 221,1 209,1 185,1 161,1 149,1 137,17 281,1 269,1 257,1 233,1 221,1 197,1
185,1 161,1 137,19 281,1 269,1 257,1 233,1 221,1 197,1 173,1 161,1 137,20 281,1 269,1 245,1 233,1
209,1 197,1 173,1 149,1 137,21 281,1 269,1 245,1 233,1 209,1 185,1 173,1 149,1 137,22 281,1 269,1
245,1 233,1 209,1 185,1 161,1 149,1 137,21 293,1 269,1 257,1 233,1 221,1 209,1 185,1 161,1 149,1
137,18 293,1 281,1 257,1 245,1 221,1 209,1 185,1 173,1 149,1 137,17 293,1 269,1 257,1 233,1 221,1
197,1 185,1 161,1 137,16 293,1 269,1 257,1 233,1 209,1 197,1 173,1 149,1 137,15 281,1 269,1 245,1
233,1 209,1 185,1 173,1 149,1 137,14 293,1 269,1 257,1 233,1 209,1 197,1 173,1 149,1 137,13 293,1
269,1 245,1 233,1 209,1 185,1 161,1 149,1 137,12 281,1 269,1 245,1 221,1 209,1 185,1 161,1 137,12
281,1 257,1 245,1 221,1 197,1 173,1 149,1 137,11 293,1 269,1 245,1 221,1 209,1 185,1 161,1 137,11
293,1 269,1 245,1 221,1 197,1 173,1 149,1 137,10 281,1 269,1 245,1 221,1 197,1 173,1 149,1 137,9
281,1 257,1 233,1 209,1 185,1 161,1 137,10 293,1 269,1 245,1 221,1 197,1 173,1 149,1 137,8 -149,1
-185,1 -137,1 -221,1 -161,1 -137,1 -221,1 -185,1 -149,1 -137,1 -221,1 -197,1 -173,1 -149,1 -137,1
-221,1 -197,1 -185,1 -161,1 -137,2 -221,1 -197,1 -185,1 -161,1 -137,3 -221,1 -197,1 -185,1 -161,1
-149,1 -137,3 -221,1 -209,1 -185,1 -173,1 -149,1 -137,2 305,1 281,1 -221,1 -209,1 -197,1 -173,1
-149,1 -137,1 317,1 293,1 269,1 245,1 -221,1 -209,1 -197,1 -173,1 -161,1 317,1 293,1 269,1 257,1
233,1 209,1 -197,1 -185,1 -173,1 -149,1 317,1 305,1 293,1 281,1 269,1 257,1 245,1 233,1 -197,2 317,1
305,2 293,1 281,1 269,1 257,1 245,1 233,1 209,1 197,1 -197,1 317,1 305,1 293,2 281,1 269,1 257,1
245,1 233,1 221,1 197,1 185,1 173,1 317,1 305,2 293,1 281,1 269,1 257,1 245,1 233,1 221,1 209,1
185,1 173,1 161,1 149,1 317,1 305,1 293,1 281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1 173,1
161,1 149,1 137,2 305,2 293,1 281,1 269,1 257,1 245,1 233,1 209,1 197,1 185,1 173,1 161,1 137,4
305,1 293,1 281,1 269,1 257,1 245,1 233,1 221,1 209,1 185,1 173,1 161,1 149,1 137,5 305,1 293,1
281,1 269,1 257,1 245,1 221,1 209,1 197,1 185,1 161,1 149,1 137,7 293,1 281,1 269,1 257,1 245,1
233,1 221,1 209,1 185,1 173,1 161,1 137,9 293,1 281,1 269,1 257,1 245,1 233,1 209,1 197,1 185,1
161,1 149,1 137,10 293,1 281,1 269,1 257,1 233,1 221,1 209,1 185,1 173,1 161,1 137,12 293,1 281,1
257,1 245,1 233,1 221,1 197,1 185,1 173,1 149,1 137,13 281,1 269,1 257,1 245,1 233,1 209,1 197,1
185,1 161,1 149,1 137,14 281,1 269,1 257,1 245,1 221,1 209,1 197,1 173,1 161,1 137,16 281,1 269,1
257,1 233,1 221,1 209,1 185,1 173,1 149,1 137,17 281,1 269,1 257,1 233,1 221,1 197,1 185,1 161,1
149,1 137,18 281,1 269,1 245,1 233,1 221,1 197,1 185,1 161,1 137,20 281,1 269,1 245,1 233,1 209,1
197,1 173,1 161,1 137,21 281,1 269,1 245,1 233,1 209,1 197,1 173,1 149,1 137,22 281,1 269,1 245,1
233,1 209,1 185,1 173,1 149,1 137,22 281,1 269,1 257,1 233,1 221,1 209,1 185,1 173,1 149,1 137,19
293,1 281,1 257,1 245,1 221,1 209,1 185,1 173,1 149,1 137,18 293,1 269,1 257,1 233,1 221,1 197,1
185,1 161,1 149,1 137,16 281,1 269,1 245,1 233,1 209,1 197,1 173,1 161,1 137,16 281,1 257,1 245,1
233,1 209,1 185,1 173,1 149,1 137,15 293,1 269,1 257,1 233,1 209,1 197,1 173,1 161,1 137,14 281,1
269,1 245,1 233,1 209,1 185,1 173,1 149,1 137,13 281,1 257,1 245,1 221,1 209,1 185,1 161,1 149,1
137,12 281,1 257,1 245,1 221,1 197,1 185,1 161,1 137,12 281,1 269,1 245,1 221,1 209,1 185,1 161,1
137,11 281,1 269,1 245,1 221,1 197,1 185,1 161,1 137,11 281,1 257,1 245,1 221,1 197,1 173,1 149,1
137,10 -161,1 -197,1 -149,1 -233,1 -173,1 -137,1 -221,1 -197,1 -161,1 -137,1 -221,1 -197,1 -173,1
-149,1 -137,1 -221,1 -197,1 -185,1 -161,1 -137,2 -221,1 -197,1 -185,1 -161,1 -149,1 -137,2 -221,1
-209,1 -185,1 -173,1 -149,1 -137,2 317,1 -221,1 -209,1 -197,1 -173,1 -149,1 -137,1 317,1 293,1 269,1
-221,1 -209,1 -197,1 -173,1 -161,1 317,1 293,1 281,1 257,1 233,1 -221,1 -209,1 -197,1 -173,1 -161,1
305,1 281,1 269,1 245,1 233,1 209,1 -197,1 -185,1 -173,1 317,1 305,1 293,1 281,1 269,1 257,1 245,1
233,1 221,1 -197,1 317,2 305,1 293,1 281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1 317,2 305,1
293,1 281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 317,1 305,1 293,1 281,2 269,1
257,1 245,1 233,1 209,1 197,1 185,1 173,1 161,1 149,1 305,2 293,1 281,1 269,1 257,1 245,1 233,1
221,1 209,1 197,1 173,1 161,1 149,1 137,2 305,1 293,1 281,1 269,1 257,1 245,1 233,1 221,1 209,1
197,1 185,1 161,2 137,4 305,1 293,1 281,1 269,1 257,1 245,1 233,1 221,1 197,1 185,1 173,1 161,1
149,1 137,5 293,2 281,1 269,1 257,1 233,1 221,1 209,1 197,1 185,1 161,1 149,1 137,7 293,1 281,1
269,1 257,1 245,1 233,1 221,1 209,1 185,1 173,1 161,1 137,9 293,1 281,1 269,1 257,1 245,1 221,1
209,1 197,1 185,1 161,1 149,1 137,10 293,1 281,1 269,1 245,1 233,1 221,1 209,1 185,1 173,1 161,1
137,12 281,1 269,1 257,1 245,1 233,1 221,1 197,1 185,1 173,1 149,1 137,13 281,1 269,1 257,1 245,1
233,1 209,1 197,1 185,1 161,1 149,1 137,14 281,1 269,1 257,1 245,1 221,1 209,1 197,1 173,1 161,1
137,16 281,1 269,1 257,1 233,1 221,1 209,1 185,1 173,1 149,1 137,17 281,1 269,1 257,1 233,1 221,1
197,1 185,1 161,1 149,1 137,18 281,1 269,1 245,1 233,1 221,1 197,1 185,1 161,1 149,1 137,19 281,1
269,1 245,1 233,1 209,1 197,1 173,1 161,1 137,21 281,1 269,1 245,1 233,1 209,1 197,1 173,1 161,1
137,22 281,1 269,1 245,1 233,1 209,1 197,1 173,1 149,1 137,23 281,1 269,1 257,1 245,1 221,1 209,1
197,1 173,1 161,1 137,21 293,1 281,1 257,1 245,1 233,1 209,1 197,1 173,1 161,1 137,19 293,1 269,1
257,1 233,1 221,1 209,1 185,1 173,1 149,1 137,18 281,1 269,1 257,1 233,1 221,1 197,1 185,1 161,1
149,1 137,16 281,1 269,1 245,1 233,1 209,1 197,1 173,1 161,1 137,16 293,1 269,1 257,1 233,1 221,1
197,1 185,1 161,1 137,15 281,1 269,1 245,1 233,1 209,1 197,1 173,1 161,1 137,14 281,1 269,1 245,1
233,1 209,1 185,1 173,1 149,1 137,13 281,1 257,1 245,1 221,1 209,1 185,1 161,1 149,1 137,12 281,1
269,1 245,1 233,1 209,1 185,1 173,1 149,1 137,12 281,1 269,1 245,1 221,1 209,1 185,1 161,1 137,12
281,1 257,1 245,1 221,1 197,1 185,1 161,1 137,11 -173,1 -209,1 -161,1 -233,1 -185,1 -149,1 -221,1
-197,1 -161,1 -137,1 -221,1 -209,1 -185,1 -161,1 -137,1 -221,1 -209,1 -185,1 -161,1 -149,1 -137,1
-221,1 -209,1 -197,1 -173,1 -149,1 -137,2 -221,1 -209,1 -197,1 -173,1 -161,1 -137,2 305,1 -221,1
-209,1 -197,1 -173,1 -161,1 -137,1 305,1 281,1 269,1 -221,1 -209,1 -197,1 -173,1 -161,1 305,1 293,1
269,1 257,1 233,1 -221,1 -209,1 -197,1 -185,1 317,1 293,1 281,1 257,1 245,1 233,1 209,1 -209,1
-197,1 317,1 305,2 293,1 281,1 269,1 257,1 245,1 233,1 221,1 317,2 305,1 293,2 281,1 269,1 257,1
245,1 233,1 221,1 209,1 197,1 317,1 305,1 293,2 281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1
185,1 173,1 305,2 293,1 281,1 269,1 257,2 245,1 233,1 221,1 209,1 185,1 173,1 161,1 149,1 305,1
293,1 281,2 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 161,2 137,2 305,1 293,1 281,1 269,1
257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,3 293,2 281,1 269,1 257,1 245,1
233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,5 293,1 281,1 269,1 257,1 245,1 233,1 221,1 209,1
197,1 185,1 173,1 149,1 137,7 293,1 281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1 173,1 161,1
149,1 137,8 293,1 281,1 269,1 257,1 245,1 233,1 209,1 197,1 185,1 173,1 149,1 137,10 281,1 269,1
257,1 245,1 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,11 281,1 269,1 257,1 245,1 233,1 221,1
209,1 185,1 173,1 161,1 137,13 281,1 269,1 257,1 245,1 233,1 209,1 197,1 185,1 173,1 149,1 137,14
281,1 269,1 257,1 245,1 221,1 209,1 197,1 185,1 161,1 149,1 137,15 281,1 269,1 257,1 233,1 221,1
209,1 197,1 173,1 161,1 137,17 281,1 269,1 245,1 233,1 221,1 209,1 185,1 173,1 149,1 137,18 281,1
269,1 245,1 233,1 221,1 197,1 185,1 173,1 149,1 137,19 281,1 257,1 245,1 233,1 221,1 197,1 185,1
161,1 149,1 137,20 281,1 257,1 245,1 233,1 209,1 197,1 185,1 161,1 149,1 137,21 281,1 257,1 245,1
233,1 209,1 197,1 173,1 161,1 137,23 281,1 269,1 257,1 245,1 221,1 209,1 197,1 185,1 161,1 149,1
137,21 281,1 269,1 257,1 245,1 233,1 209,1 197,1 185,1 161,1 149,1 137,19 281,1 269,1 257,1 233,1
221,1 209,1 197,1 173,1 161,1 137,19 281,1 269,1 245,1 233,1 221,1 197,1 185,1 173,1 149,1 137,17
281,1 257,1 245,1 233,1 209,1 197,1 185,1 161,1 149,1 137,16 281,1 269,1 257,1 233,1 221,1 197,1
185,1 161,1 149,1 137,15 281,1 269,1 245,1 233,1 209,1 197,1 185,1 161,1 137,15 281,1 257,1 245,1
233,1 209,1 197,1 173,1 161,1 137,14 281,1 257,1 245,1 221,1 209,1 185,1 173,1 149,1 137,13 281,1
269,1 245,1 233,1 209,1 197,1 173,1 149,1 137,13 281,1 257,1 245,1 221,1 209,1 185,1 173,1 149,1
137,12 -197,1 -221,1 -173,1 -245,1 -185,1 -149,1 -233,1 -209,1 -173,1 -137,1 -233,1 -209,1 -185,1
-161,1 -137,1 -233,1 -209,1 -197,1 -173,1 -149,1 -137,1 -221,1 -209,1 -197,1 -173,1 -161,1 -137,2
-221,1 -209,1 -197,1 -173,1 -161,1 -137,1 305,1 293,1 -221,1 -209,1 -197,1 -185,1 -161,1 317,1 293,1
281,1 257,1 -233,1 -209,1 -197,1 -185,1 317,1 293,1 281,1 269,1 245,1 233,1 -233,1 -221,1 -209,1
-185,1 305,1 293,1 269,1 257,1 245,1 221,1 209,1 -209,1 317,2 305,1 293,1 281,2 269,1 257,1 245,1
233,1 221,1 317,1 305,2 293,1 281,2 269,1 257,1 245,1 233,1 221,1 209,1 197,1 317,1 305,1 293,1
281,2 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 305,1 293,2 281,1 269,1 257,1 245,1
233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 305,1 293,1 281,2 269,1 257,1 245,1 233,1 221,1
209,1 197,1 185,1 161,1 149,1 137,2 293,2 281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1
173,1 161,1 149,1 137,3 293,1 281,2 269,1 257,1 245,1 233,1 221,1 209,1 185,1 173,1 161,1 149,1
137,5 293,1 281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 149,1 137,7 293,1 281,1
269,1 257,1 245,1 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,8 281,2 269,1 257,1 245,1 233,1
209,1 197,1 185,1 173,1 161,1 149,1 137,9 281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1
161,1 149,1 137,11 281,1 269,1 257,1 245,1 233,1 221,1 209,1 185,1 173,1 161,1 149,1 137,12 281,1
269,1 257,1 245,1 233,1 221,1 197,1 185,1 173,1 149,1 137,14 281,1 269,1 257,1 245,1 221,1 209,1
197,1 185,1 161,1 149,1 137,15 281,1 269,1 257,1 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,16
281,1 269,1 245,1 233,1 221,1 209,1 185,1 173,1 161,1 137,18 281,1 269,1 245,1 233,1 221,1 209,1
185,1 173,1 149,1 137,19 281,1 257,1 245,1 233,1 221,1 197,1 185,1 173,1 149,1 137,20 281,1 257,1
245,1 233,1 221,1 197,1 185,1 161,1 149,1 137,21 281,1 257,1 245,1 233,1 209,1 197,1 185,1 161,1
149,1 137,22 281,1 269,1 257,1 245,1 233,1 209,1 197,1 185,1 173,1 149,1 137,22 293,1 269,1 257,1
245,1 233,1 221,1 197,1 185,1 173,1 149,1 137,21 281,1 269,1 257,1 245,1 221,1 209,1 197,1 185,1
161,1 149,1 137,19 281,1 269,1 257,1 233,1 221,1 209,1 185,1 173,1 161,1 137,19 281,1 269,1 245,1
233,1 221,1 197,1 185,1 173,1 149,1 137,18 281,1 269,1 257,1 233,1 221,1 209,1 185,1 173,1 149,1
137,17 281,1 269,1 245,1 233,1 221,1 197,1 185,1 161,1 149,1 137,16 281,1 269,1 245,1 233,1 209,1
197,1 185,1 161,1 137,16 281,1 257,1 245,1 233,1 209,1 197,1 173,1 161,1 137,15 281,1 269,1 245,1
233,1 209,1 197,1 173,1 161,1 137,14 281,1 269,1 245,1 233,1 209,1 197,1 173,1 149,1 137,13 -209,1
-245,1 -173,1 -257,1 -197,1 -161,1 -233,1 -209,1 -173,1 -137,1 -233,1 -221,1 -197,1 -173,1 -137,1
-233,1 -221,1 -197,1 -173,1 -161,1 -137,1 -233,1 -209,1 -197,1 -185,1 -161,1 -137,2 -233,1 -209,1
-197,1 -185,1 -161,1 -149,1 305,1 293,1 -233,1 -221,1 -197,1 -185,1 -173,1 305,1 293,1 281,1 257,1
-233,1 -221,1 -209,1 -185,1 305,1 293,1 281,1 269,1 245,1 233,1 -233,1 -221,1 -209,1 317,1 305,1
281,1 269,1 257,1 245,1 233,1 209,1 317,2 305,2 293,1 281,1 269,2 257,1 245,1 233,1 221,1 317,1
305,2 293,1 281,1 269,2 257,1 245,1 233,1 221,1 209,1 197,1 305,2 293,1 281,2 269,1 257,1 245,1
233,1 221,1 209,1 197,1 185,2 305,1 293,2 281,1 269,1 257,1 245,2 233,1 221,1 209,1 197,1 185,1
173,1 161,1 305,1 293,1 281,1 269,2 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1
137,1 293,2 281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,3 293,1
281,1 269,2 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,5 293,1 281,1 269,1 257,1
245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,6 293,1 281,1 269,1 257,1 245,1 233,1
221,1 209,1 197,1 185,1 173,1 149,1 137,8 281,1 269,2 257,1 245,1 233,1 221,1 209,1 185,1 173,1
161,1 149,1 137,9 281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,11 281,1
269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 161,1 149,1 137,12 281,1 269,1 257,1 245,1 233,1
221,1 209,1 185,1 173,1 161,1 149,1 137,13 281,1 269,1 257,1 245,1 233,1 209,1 197,1 185,1 173,1
161,1 137,15 281,1 269,1 257,1 233,1 221,1 209,1 197,1 185,1 161,1 149,1 137,16 281,1 269,1 245,1
233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,17 281,1 257,1 245,1 233,1 221,1 209,1 185,1 173,1
161,1 149,1 137,18 269,1 257,1 245,1 233,1 221,1 209,1 185,1 173,1 161,1 137,20 281,1 257,1 245,1
233,1 221,1 197,1 185,1 173,1 149,1 137,21 269,1 257,1 245,1 233,1 221,1 197,1 185,1 173,1 149,1
137,22 281,1 269,1 257,1 245,1 233,1 221,1 197,1 185,1 173,1 161,1 149,1 137,21 281,1 269,1 257,1
245,1 233,1 221,1 209,1 185,1 173,1 161,1 137,22 281,1 269,1 257,1 245,1 233,1 209,1 197,1 185,1
173,1 149,1 137,20 281,1 269,1 257,1 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,19 281,1 269,1
245,1 233,1 221,1 209,1 185,1 173,1 161,1 137,19 281,1 269,1 257,1 245,1 221,1 209,1 197,1 173,1
161,1 137,18 281,1 269,1 257,1 233,1 221,1 209,1 185,1 173,1 149,1 137,17 281,1 269,1 245,1 233,1
221,1 197,1 185,1 161,1 149,1 137,16 281,1 257,1 245,1 233,1 209,1 197,1 185,1 161,1 149,1 137,15
281,1 269,1 245,1 233,1 221,1 197,1 185,1 161,1 149,1 137,14 -221,1 -245,1 -185,1 -257,1 -209,1
-161,1 -245,1 -221,1 -185,1 -149,1 -233,1 -221,1 -197,1 -173,1 -137,1 -233,1 -221,1 -197,1 -185,1
-161,1 -137,1 -233,1 -221,1 -197,1 -185,1 -161,1 -149,1 305,1 -233,1 -221,1 -197,1 -185,1 -173,1
317,1 293,1 281,1 -233,1 -221,1 -209,1 -185,1 317,1 293,1 281,1 269,1 257,1 -233,1 -221,1 -209,1
317,1 305,1 293,1 281,1 257,1 245,1 233,1 -233,1 -221,1 -209,1 305,1 293,1 281,1 269,1 257,1 245,1
221,1 209,1 317,2 305,1 293,2 281,1 269,1 257,1 245,2 233,1 221,1 317,1 305,1 293,2 281,1 269,1
257,2 245,1 233,1 221,1 209,1 197,1 305,1 293,2 281,1 269,2 257,1 245,1 233,1 221,1 209,1 197,1
185,1 173,1 305,1 293,1 281,2 269,1 257,1 245,1 233,1 221,1 209,2 185,1 173,2 161,1 293,2 281,1
269,1 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,1 293,1 281,2 269,1 257,1
245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,3 293,1 281,1 269,2 257,1 245,1 233,1
221,1 209,1 197,1 185,1 173,1 161,1 137,5 293,1 281,1 269,1 257,1 245,1 233,1 221,1 209,1 197,1
185,1 173,1 161,1 149,1 137,6 281,2 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 149,1
137,8 281,1 269,2 257,1 245,1 233,1 221,1 209,1 185,1 173,1 161,1 149,1 137,9 281,1 269,1 257,1
245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,10 281,1 269,1 257,1 245,1 233,1 221,1
209,1 197,1 185,1 161,1 149,1 137,12 281,1 269,1 257,1 245,1 233,1 221,1 209,1 185,1 173,1 161,1
149,1 137,13 281,1 269,1 257,1 245,1 233,1 209,1 197,1 185,1 173,1 161,1 149,1 137,14 281,1 269,1
257,1 245,1 221,1 209,1 197,1 185,1 173,1 149,1 137,16 281,1 269,1 245,1 233,1 221,1 209,1 197,1
185,1 161,1 149,1 137,17 281,1 257,1 245,1 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,18 269,1
257,1 245,1 233,1 221,1 209,1 185,1 173,1 161,1 149,1 137,19 269,1 257,1 245,1 233,1 221,1 197,1
185,1 173,1 161,1 137,21 269,1 257,1 245,1 233,1 221,1 197,1 185,1 173,1 149,1 137,22 281,1 269,1
257,1 245,1 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,21 293,1 269,1 257,1 245,1 233,1 221,1
209,1 197,1 173,1 161,1 149,1 137,21 281,1 269,1 257,1 245,1 233,1 221,1 197,1 185,1 173,1 161,1
137,21 281,1 269,1 257,1 245,1 221,1 209,1 197,1 185,1 173,1 149,1 137,20 281,1 269,1 257,1 233,1
221,1 209,1 197,1 173,1 161,1 149,1 137,19 281,1 269,1 257,1 245,1 221,1 209,1 197,1 185,1 161,1
149,1 137,18 281,1 269,1 257,1 233,1 221,1 209,1 197,1 173,1 161,1 137,18 281,1 269,1 245,1 233,1
221,1 209,1 185,1 173,1 149,1 137,17 281,1 257,1 245,1 233,1 221,1 197,1 185,1 161,1 149,1 137,16
281,1 269,1 257,1 233,1 221,1 197,1 185,1 173,1 149,1 137,15 281,1 269,1 245,1 233,1 221,1 197,1
185,1 161,1 149,1 137,14 -233,1 -269,1 -209,1 -257,1 -233,1 -197,1 -257,1 -233,1 -209,1 -185,1
-245,1 -233,1 -221,1 -209,1 -173,1 -245,1 -233,1 -221,1 -209,1 -197,1 -161,1 -245,1 -233,1 -221,1
-209,1 -197,1 -173,1 305,1 -233,2 -221,1 -209,1 317,1 305,1 281,1 269,1 -233,2 -221,1 317,1 305,1
293,1 269,1 257,1 245,1 -233,2 317,1 305,1 293,1 281,1 269,1 257,1 245,1 221,1 -233,1 317,1 305,1
293,1 281,1 269,1 257,1 245,1 233,1 221,1 209,1 305,1 293,2 281,2 269,1 257,2 245,1 233,1 221,1
209,1 293,2 281,2 269,1 257,2 245,1 233,1 221,1 209,2 197,1 281,2 269,2 257,2 245,1 233,1 221,2
209,1 197,1 185,1 173,1 281,2 269,1 257,2 245,1 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1
281,1 269,2 257,1 245,2 233,1 221,1 209,1 197,1 185,1 173,1 161,2 149,1 137,1 269,2 257,2 245,1
233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,3 269,2 257,1 245,2 233,1 221,1 209,1 197,1
185,1 173,1 161,1 149,1 137,5 269,1 257,2 245,1 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1
137,6 269,1 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,8 269,1 257,1 245,1
233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,9 269,1 257,1 245,1 233,1 221,1 209,1 197,1
185,1 173,1 161,1 149,1 137,11 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,12
257,1 245,2 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,13 257,1 245,2 233,1 221,1 209,1
197,1 185,1 161,1 149,1 137,15 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,16
257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,17 257,1 245,1 233,1 221,1 209,1
197,1 185,1 173,1 161,1 137,19 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 149,1 137,20 257,1
245,1 233,1 221,1 209,1 197,1 185,1 161,1 149,1 137,21 257,1 245,1 233,1 221,1 209,1 197,1 173,1
161,1 149,1 137,22 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,22 257,1 245,1
233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,22 257,1 245,1 233,1 221,1 209,1 197,1 185,1
173,1 149,1 137,22 257,1 245,1 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,21 257,1 245,1 233,1
209,1 197,1 185,1 173,1 161,1 149,1 137,19 -245,1 -281,1 -221,1 -257,1 -233,1 -197,1 -257,1 -245,1
-221,1 -197,1 -257,1 -245,1 -221,1 -209,1 -173,1 -245,2 -221,1 -209,1 -197,1 -161,1 -245,1 -233,1
-221,1 -209,1 -197,1 317,1 293,1 -245,1 -233,1 -221,1 -209,1 317,1 293,1 281,1 269,1 -245,1 -233,1
-221,1 317,1 305,1 281,1 269,1 257,1 245,1 -245,1 -233,1 317,1 305,1 293,1 281,1 269,1 257,1 245,1
221,1 -245,1 317,1 305,1 293,1 281,1 269,1 257,1 245,1 233,1 221,1 209,1 305,1 293,2 281,2 269,1
257,2 245,1 233,1 221,1 209,1 293,2 281,1 269,2 257,2 245,1 233,1 221,1 209,2 197,1 293,1 281,1
269,2 257,2 245,1 233,1 221,2 209,1 197,1 185,1 173,1 281,2 269,1 257,2 245,1 233,2 221,1 209,1
197,1 185,1 173,2 161,1 281,1 269,2 257,1 245,2 233,1 221,1 209,1 197,2 185,1 173,1 161,1 149,1
137,1 281,1 269,1 257,2 245,1 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,3 269,2 257,1
245,2 233,1 221,1 209,1 197,1 185,1 173,1 161,2 149,1 137,4 269,2 257,1 245,1 233,2 221,1 209,1
197,1 185,1 173,1 161,1 149,1 137,6 269,1 257,2 245,1 233,1 221,1 209,1 197,2 185,1 173,1 149,2
137,7 269,1 257,1 245,2 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,9 269,1 257,1 245,1
233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,10 257,2 245,1 233,1 221,1 209,1 197,1 185,1
173,1 161,1 149,1 137,12 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,13 257,2
245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,14 257,1 245,2 233,1 221,1 209,1 197,1
185,1 161,1 149,1 137,16 257,1 245,1 233,1 221,2 197,1 185,1 173,1 161,1 149,1 137,17 257,1 245,1
233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,18 257,1 245,1 233,1 221,1 209,1 197,1 185,1
173,1 161,1 149,1 137,19 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,21 257,1 245,1
233,1 221,1 209,1 197,1 185,1 173,1 149,1 137,22 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1
161,1 149,1 137,22 257,1 245,2 233,1 209,1 197,1 185,1 173,1 161,1 149,1 137,22 257,1 245,1 233,1
221,1 209,1 197,1 185,1 173,1 161,1 137,22 257,1 245,1 233,1 221,1 209,1 197,1 185,1 161,1 149,1
137,21 257,1 245,1 233,1 221,1 209,1 185,1 173,1 161,1 149,1 137,20 257,1 245,1 233,1 221,1 209,1
197,1 173,1 161,1 149,1 137,19 -257,1 -293,1 -233,1 -269,1 -245,1 -209,1 -269,1 -245,1 -221,1 -197,1
-257,1 -245,1 -233,1 -221,1 -185,1 -257,1 -245,1 -233,1 -221,1 -197,1 -173,1 -245,2 -233,1 -221,1
-209,1 317,1 293,1 -245,1 -233,2 -221,1 317,1 293,1 281,1 269,1 -245,1 -233,1 -221,1 317,1 293,1
281,1 269,1 257,1 245,1 -245,1 -233,1 317,1 305,1 293,1 281,1 269,1 257,1 245,1 233,1 -245,1 317,1
305,1 293,1 281,1 269,1 257,1 245,1 233,1 221,1 209,1 305,1 293,2 281,2 269,2 257,1 245,1 233,2
221,1 293,2 281,2 269,1 257,2 245,1 233,2 221,1 209,1 197,1 293,1 281,2 269,1 257,2 245,1 233,2
221,1 209,1 197,1 185,2 281,2 269,2 257,1 245,2 233,1 221,1 209,2 197,1 185,1 173,1 161,1 281,1
269,2 257,2 245,1 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,1 281,1 269,2 257,1 245,2
233,1 221,1 209,1 197,1 185,2 173,1 161,1 149,1 137,2 269,2 257,2 245,1 233,1 221,2 209,1 197,1
185,1 173,1 161,1 149,1 137,4 269,2 257,1 245,2 233,1 221,1 209,1 197,1 185,1 173,2 161,1 149,1
137,5 269,1 257,2 245,1 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,7 269,1 257,2 245,1
233,1 221,1 209,1 197,2 185,1 173,1 161,1 149,1 137,8 269,1 257,1 245,2 233,1 221,1 209,1 197,1
185,1 173,1 161,1 149,1 137,10 269,1 257,1 245,1 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1
137,11 269,1 257,1 245,1 233,1 221,1 209,2 197,1 185,1 173,1 149,1 137,13 257,2 245,1 233,1 221,1
209,1 197,1 185,1 173,1 161,1 149,1 137,14 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1
149,1 137,15 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,16 257,1 245,2 233,1
221,1 209,1 197,1 185,1 161,1 149,1 137,18 257,1 245,1 233,2 221,1 209,1 185,1 173,1 161,1 149,1
137,19 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,20 257,1 245,1 233,1 221,1
209,1 197,1 185,1 173,1 161,1 149,1 137,21 257,1 245,1 233,2 221,1 209,1 197,1 185,1 173,1 161,1
137,22 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,22 257,1 245,2 233,1 221,1
197,1 185,1 173,1 161,1 149,1 137,21 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1
137,20 -281,1 -293,1 -233,1 -269,1 -245,1 -221,1 -269,1 -257,1 -233,1 -209,1 -257,2 -233,1 -221,1
-185,1 -257,1 -245,1 -233,1 -221,1 -209,1 -173,1 -257,1 -245,1 -233,1 -221,1 -209,1 305,1 293,1
-245,2 -233,1 -221,1 305,1 293,1 281,1 269,1 -245,2 -233,1 305,1 293,1 281,1 269,1 257,1 245,1
-245,1 -233,1 317,1 305,1 293,1 281,1 269,1 257,1 245,1 233,1 -245,1 317,1 305,1 293,1 281,1 269,1
257,1 245,1 233,1 221,1 209,1 305,1 293,2 281,2 269,2 257,1 245,1 233,2 221,1 293,2 281,2 269,1
257,2 245,1 233,2 221,1 209,1 197,1 293,1 281,2 269,2 257,1 245,2 233,1 221,1 209,1 197,2 185,1
281,2 269,2 257,1 245,2 233,1 221,1 209,2 197,1 185,1 173,1 161,1 281,1 269,2 257,2 245,1 233,2
221,1 209,1 197,1 185,1 173,2 161,1 149,1 281,1 269,2 257,1 245,2 233,1 221,1 209,2 197,1 185,1
173,1 161,1 149,1 137,2 281,1 269,1 257,2 245,1 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1
137,4 269,2 257,2 245,1 233,1 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,5 269,2 257,1 245,1
233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,7 269,1 257,2 245,1 233,1 221,2 209,1 197,1
185,1 173,1 161,1 149,1 137,8 269,1 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,2 137,10
269,1 257,1 245,2 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,11 269,1 257,1 245,1 233,2
221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,12 269,1 257,1 245,1 233,1 221,1 209,2 197,1 185,1
173,1 161,1 137,14 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,15 257,2
245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,16 257,2 245,1 233,1 221,1 209,1 197,1
185,1 173,1 161,1 149,1 137,17 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 149,1 137,19 257,2
245,1 233,1 221,1 209,1 197,1 173,1 161,1 149,1 137,20 257,1 245,2 233,1 221,1 209,1 185,1 173,1
161,1 149,1 137,21 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,21 269,1 257,1
245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,21 257,2 245,1 233,1 221,1 209,1 197,1
185,1 173,1 149,1 137,21 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,20 257,1
245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,19 257,2 245,1 221,1 209,1 197,1 185,1
173,1 161,1 149,1 137,18 -293,1 -305,1 -245,1 -281,1 -257,1 -221,1 -281,1 -257,1 -233,1 -209,1
-269,1 -257,1 -245,1 -233,1 -197,1 -269,1 -257,1 -245,1 -233,1 -209,1 -185,1 -257,1 -245,1 -233,2
-209,1 305,1 293,1 -257,1 -245,1 -233,1 -221,1 305,1 293,1 281,1 269,1 -257,1 -245,1 -233,1 305,1
293,1 281,2 269,1 257,1 -257,1 -245,1 317,1 305,1 293,1 281,1 269,1 257,1 245,1 233,1 -245,1 317,1
305,1 293,1 281,1 269,2 257,1 245,1 233,1 221,1 305,1 293,2 281,2 269,2 257,2 245,1 233,1 221,1
293,2 281,2 269,2 257,1 245,2 233,1 221,1 209,2 293,1 281,2 269,2 257,2 245,1 233,1 221,2 209,1
197,1 185,1 281,2 269,2 257,2 245,1 233,2 221,1 209,1 197,1 185,2 173,1 281,2 269,2 257,1 245,2
233,1 221,1 209,2 197,1 185,1 173,1 161,1 149,1 281,1 269,2 257,2 245,1 233,1 221,2 209,1 197,1
185,1 173,2 161,1 149,1 137,1 281,1 269,2 257,1 245,2 233,1 221,1 209,1 197,2 185,1 173,1 161,1
149,1 137,3 281,1 269,1 257,2 245,1 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,5 269,2
257,1 245,2 233,1 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,6 269,2 257,1 245,1 233,2 221,1
209,1 197,1 185,1 173,2 161,1 137,8 269,1 257,2 245,1 233,1 221,2 209,1 197,1 185,1 173,1 161,1
149,1 137,9 269,1 257,2 245,1 233,1 221,1 209,1 197,2 185,1 173,1 161,1 149,1 137,10 269,1 257,1
245,2 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,12 269,1 257,1 245,2 233,1 221,1 209,1
197,1 185,1 173,1 161,1 149,1 137,13 269,1 257,1 245,1 233,2 221,1 209,1 197,1 185,1 173,1 161,1
149,1 137,14 269,1 257,1 245,1 233,1 221,1 209,1 197,2 185,1 161,1 149,1 137,16 269,1 257,1 245,1
233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,17 269,1 257,1 245,1 233,1 221,1 209,1 197,1
185,1 173,1 161,1 149,1 137,18 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1
137,19 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 137,21 269,1 257,1 245,1 233,1
221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,21 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1
173,1 161,1 149,1 137,21 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,20
257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,19 -305,2 -257,1 -281,1 -257,1
-233,1 -281,1 -257,1 -245,1 -221,1 -269,1 -257,1 -245,1 -233,1 -197,1 -269,1 -257,1 -245,1 -233,1
-221,1 317,1 -257,2 -245,1 -233,1 317,1 305,1 293,1 -257,1 -245,2 317,1 305,1 293,1 281,1 269,1
-257,1 -245,1 317,1 305,1 293,1 281,2 269,1 257,1 -257,1 -245,1 317,1 305,1 293,1 281,1 269,1 257,1
245,1 233,1 -257,1 317,1 305,1 293,1 281,1 269,2 257,1 245,1 233,1 221,1 305,1 293,2 281,2 269,2
257,2 245,1 233,1 221,1 293,2 281,2 269,2 257,2 245,1 233,1 221,2 209,1 293,1 281,2 269,2 257,2
245,1 233,1 221,2 209,1 197,1 185,1 281,2 269,2 257,2 245,1 233,2 221,1 209,1 197,2 185,1 173,1
281,2 269,2 257,1 245,2 233,1 221,1 209,2 197,1 185,1 173,1 161,1 149,1 281,1 269,2 257,2 245,1
233,2 221,1 209,1 197,1 185,2 173,1 161,1 149,1 137,1 281,1 269,2 257,1 245,2 233,1 221,1 209,2
197,1 185,1 173,1 161,1 149,1 137,3 281,1 269,2 257,1 245,1 233,2 221,1 209,1 197,1 185,1 173,2
161,1 149,1 137,4 269,2 257,2 245,1 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,6 269,2
257,1 245,2 233,1 221,1 209,1 197,2 185,1 173,1 161,1 149,1 137,7 269,2 257,1 245,1 233,2 221,1
209,1 197,1 185,1 173,1 161,1 149,1 137,9 269,1 257,2 245,1 233,1 221,2 209,1 197,1 185,1 173,1
161,1 149,1 137,10 269,1 257,2 245,1 233,1 221,1 209,1 197,1 185,2 173,1 161,1 149,1 137,11 269,1
257,1 245,2 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,13 269,1 257,1 245,2 233,1 221,1
209,1 197,1 185,1 173,1 161,1 149,1 137,14 269,1 257,1 245,1 233,2 221,1 209,1 197,1 185,1 173,1
161,1 149,1 137,15 269,1 257,1 245,1 233,1 221,1 209,2 197,1 185,1 161,1 149,1 137,17 269,1 257,1
245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,18 269,1 257,1 245,1 233,1 221,1 209,1
197,1 185,1 173,1 161,1 149,1 137,19 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1
149,1 137,20 269,1 257,1 245,1 233,1 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,20 269,1 257,1
245,1 233,2 221,1 209,1 197,1 185,1 173,1 161,1 137,21 269,1 257,1 245,1 233,1 221,1 209,1 197,1
185,1 173,1 161,1 149,1 137,20 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1
137,19 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,18 269,1 257,1 245,1 233,1
221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,17 -305,2 -257,1 -281,1 -269,1 -233,1 -281,1 -269,1
-245,1 -221,1 -281,1 -269,1 -245,1 -233,1 -209,1 -269,1 -257,1 -245,1 -233,1 -221,1 317,1 -269,1
-257,1 -245,1 -233,1 317,1 305,1 293,1 -257,2 -245,1 317,1 305,1 293,1 281,1 269,1 -257,1 -245,1
317,1 305,1 293,2 281,1 269,1 257,1 -257,1 317,2 305,1 293,1 281,1 269,1 257,1 245,2 -257,1 317,1
305,1 293,1 281,2 269,1 257,1 245,1 233,1 221,1 305,1 293,2 281,3 269,1 257,2 245,1 233,2 293,2
281,2 269,2 257,2 245,1 233,2 221,1 209,1 293,1 281,2 269,2 257,2 245,1 233,2 221,1 209,1 197,2
293,1 281,2 269,2 257,1 245,2 233,1 221,2 209,1 197,1 185,1 173,1 281,2 269,2 257,2 245,1 233,2
221,1 209,1 197,1 185,2 173,1 161,1 281,2 269,2 257,1 245,2 233,1 221,1 209,2 197,1 185,1 173,1
161,1 149,1 137,1 281,1 269,2 257,2 245,1 233,2 221,1 209,1 197,1 185,2 173,1 161,1 149,1 137,2
281,1 269,2 257,1 245,2 233,1 221,1 209,2 197,1 185,1 173,1 161,1 149,1 137,4 281,1 269,1 257,2
245,1 233,2 221,1 209,1 197,1 185,1 173,2 161,1 149,1 137,5 269,2 257,2 245,1 233,1 221,2 209,1
197,1 185,1 173,1 161,1 149,1 137,7 269,2 257,1 245,2 233,1 221,1 209,1 197,2 185,1 173,1 161,1
149,1 137,8 269,2 257,1 245,1 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,10 269,1 257,2
245,1 233,1 221,2 209,1 197,1 185,1 173,1 161,1 149,1 137,11 269,1 257,2 245,1 233,1 221,1 209,2
197,1 185,1 173,1 161,1 149,1 137,12 269,1 257,2 245,1 233,1 221,1 209,1 197,1 185,1 173,2 149,1
137,14 269,1 257,1 245,2 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,15 269,1 257,1 245,2
233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,16 269,1 257,1 245,1 233,2 221,1 209,1 197,1
185,1 173,1 161,1 149,1 137,17 269,1 257,1 245,1 233,1 221,2 209,1 197,1 185,1 173,1 149,1 137,19
269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,20 269,1 257,1 245,1 233,2
221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,20 269,1 257,2 245,1 233,1 221,1 209,1 197,1 185,1
173,1 161,1 149,1 137,20 269,1 257,1 245,1 233,2 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,19
269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,19 269,1 257,1 245,1 233,1
221,1 209,1 197,1 185,1 173,1 161,1 149,1 137,18 269,1 257,1 245,1 233,1 221,1 209,1 197,1 185,1
173,1 161,1 149,1 137,17 -245,1 -269,1 -233,1 -281,1 -257,1 -233,1 -281,1 -269,1 -245,1 -221,1
-281,1 -269,1 -257,1 -245,1 -209,1 -281,1 -269,1 -257,1 -245,1 -233,1 -209,1 -269,1 -257,2 -245,1
-233,1 -221,1 -197,1 -269,1 -257,1 -245,2 -233,1 -221,1 -209,1 -185,1 -257,2 -245,2 -233,1 -221,1
-209,1 -197,1 -173,1 -317,1 -257,1 -245,2 -233,1 -221,1 -209,1 -197,1 -185,1 305,1 -317,1 -281,1
-245,1 -233,2 -221,1 -209,1 317,1 305,1 281,1 269,1 -269,1 -257,1 -245,1 -221,1 -209,2 -197,2 317,1
305,1 293,1 281,1 -257,1 -245,2 -233,1 317,1 305,2 293,1 281,2 269,1 257,2 317,1 305,2 293,2 281,2
269,2 257,2 245,2 233,1 293,3 281,2 269,2 257,2 245,2 233,2 221,1 209,1 281,3 269,3 257,2 245,2
233,1 221,2 209,1 197,1 185,1 281,1 269,3 257,2 245,2 233,2 221,2 209,1 197,2 185,1 173,1 269,3
257,2 245,2 233,2 221,2 209,1 197,2 185,1 173,1 161,1 149,1 269,2 257,2 245,3 233,1 221,2 209,1
197,2 185,1 173,1 161,1 149,1 137,2 257,4 245,2 233,2 221,1 209,2 197,1 185,1 173,2 161,1 149,1
137,3 257,3 245,2 233,2 221,2 209,1 197,2 185,1 173,1 161,1 149,1 137,5 257,2 245,3 233,1 221,2
209,2 197,1 185,1 173,2 161,1 149,1 137,6 257,2 245,2 233,2 221,2 209,1 197,1 185,2 173,1 161,1
149,1 137,8 257,2 245,2 233,2 221,1 209,2 197,1 185,2 173,1 161,1 149,1 137,9 257,1 245,3 233,1
221,2 209,1 197,2 185,1 173,1 161,1 149,2 137,10 257,1 245,2 233,2 221,2 209,1 197,1 185,2 173,1
161,1 149,1 137,12 257,1 245,2 233,2 221,1 209,2 197,1 185,2 173,1 161,1 149,1 137,13 257,1 245,2
233,2 221,1 209,2 197,1 185,1 173,1 161,1 149,2 137,14 257,1 245,2 233,2 221,1 209,1 197,2 185,1
173,1 161,1 149,1 137,16 257,1 245,2 233,1 221,2 209,1 197,2 185,1 173,1 161,1 149,1 137,17 257,1
245,2 233,1 221,2 209,1 197,1 185,2 173,1 161,1 149,1 137,18 -257,1 -281,1 -245,1 -281,1 -269,1
-233,1 -293,1 -269,1 -245,1 -233,1 -281,2 -257,1 -245,1 -221,1 -281,1 -269,1 -257,1 -245,1 -233,1
-209,1 -269,2 -257,2 -233,1 -221,1 -197,1 -269,2 -257,1 -245,1 -233,2 -209,1 -197,1 -269,1 -257,2
-245,1 -233,2 -221,1 -209,1 -185,1 -317,1 -257,1 -245,2 -233,1 -221,2 -209,1 -197,1 305,1 -317,1
-281,1 -245,2 -233,1 -221,2 317,1 305,1 281,1 269,1 -269,1 -257,1 -245,1 -221,2 -209,2 -197,1 317,1
305,1 293,1 281,1 -257,2 -245,1 -233,1 317,1 305,2 293,2 281,1 269,2 257,1 317,1 305,3 293,2 281,2
269,2 257,2 245,2 293,3 281,3 269,2 257,2 245,2 233,2 221,1 281,4 269,2 257,2 245,2 233,2 221,2
209,1 197,1 281,2 269,3 257,2 245,2 233,2 221,2 209,1 197,1 185,1 173,1 269,3 257,3 245,2 233,2
221,1 209,2 197,1 185,1 173,1 161,2 269,2 257,3 245,2 233,2 221,2 209,1 197,2 185,1 173,1 161,1
149,1 137,1 269,1 257,3 245,2 233,2 221,2 209,1 197,2 185,1 173,1 161,1 149,1 137,3 257,3 245,3
233,2 221,1 209,2 197,1 185,1 173,2 161,1 149,1 137,4 257,3 245,2 233,2 221,2 209,1 197,2 185,1
173,1 161,1 149,1 137,6 257,2 245,3 233,2 221,1 209,2 197,1 185,1 173,2 161,1 149,1 137,7 257,2
245,2 233,2 221,2 209,1 197,2 185,1 173,1 161,1 149,1 137,9 257,2 245,2 233,2 221,2 209,1 197,1
185,2 173,1 161,1 149,1 137,10 257,2 245,2 233,2 221,1 209,2 197,1 185,1 173,2 161,1 149,1 137,11
257,2 245,2 233,1 221,2 209,1 197,2 185,1 173,1 161,1 149,1 137,13 257,2 245,1 233,2 221,2 209,1
197,1 185,2 173,1 161,1 149,1 137,14 257,1 245,2 233,2 221,2 209,1 197,1 185,2 173,1 161,1 149,1
137,15 257,1 245,2 233,2 221,1 209,2 197,1 185,1 173,1 161,2 149,1 137,16 257,1 245,2 233,2 221,1
209,2 197,1 185,1 173,1 161,1 149,1 137,18 -257,1 -281,1 -257,1 -293,1 -269,1 -245,1 -293,1 -281,1
-257,1 -233,1 -293,1 -281,1 -269,1 -257,1 -221,1 -281,2 -269,1 -257,1 -245,1 -221,1 -281,1 -269,1
-257,2 -245,1 -233,1 -209,1 -269,2 -257,2 -245,1 -233,1 -221,1 -197,1 -269,2 -257,2 -245,1 -233,1
-221,1 -209,1 -185,1 -317,1 -257,2 -245,2 -233,1 -221,1 -209,1 -197,1 305,1 -317,1 -293,1 -257,1
-245,1 -233,2 -221,1 317,1 305,1 293,1 281,1 -281,1 -257,1 -245,1 -221,3 -209,2 317,1 305,1 293,2
-269,1 -257,2 -245,1 317,1 305,2 293,2 281,2 269,1 257,1 317,2 305,2 293,2 281,2 269,3 257,1 245,2
293,4 281,2 269,3 257,2 245,1 233,2 221,1 293,1 281,3 269,3 257,2 245,2 233,2 221,1 209,1 197,1
281,2 269,3 257,3 245,2 233,1 221,2 209,1 197,2 185,1 281,1 269,3 257,3 245,2 233,1 221,2 209,2
197,1 185,1 173,1 161,1 269,3 257,3 245,2 233,1 221,2 209,2 197,1 185,1 173,1 161,1 149,1 137,1
269,2 257,3 245,2 233,2 221,1 209,2 197,1 185,2 173,1 161,1 149,1 137,2 269,1 257,3 245,2 233,2
221,2 209,1 197,2 185,1 173,1 161,1 149,1 137,4 269,1 257,2 245,3 233,2 221,1 209,2 197,1 185,1
173,2 161,1 149,1 137,5 257,3 245,2 233,2 221,2 209,1 197,2 185,1 173,1 161,1 149,1 137,7 257,3
245,2 233,2 221,1 209,2 197,1 185,2 173,1 161,1 149,1 137,8 257,2 245,3 233,1 221,2 209,1 197,2
185,1 173,1 161,2 149,1 137,9 257,2 245,2 233,2 221,2 209,1 197,2 185,1 173,1 161,1 149,1 137,11
257,2 245,2 233,2 221,1 209,2 197,1 185,2 173,1 161,1 149,1 137,12 257,2 245,2 233,2 221,1 209,2
197,1 185,1 173,1 161,2 149,1 137,13 257,2 245,2 233,1 221,2 209,1 197,2 185,1 173,1 161,1 149,1
137,15 257,2 245,2 233,1 221,2 209,1 197,2 185,1 173,1 161,1 149,1 137,16 257,2 245,2 233,1 221,2
209,1 197,1 185,2 173,1 161,1 149,1 137,17 -269,1 -293,1 -257,1 -293,1 -269,1 -245,1 -293,1 -281,1
-257,1 -245,1 -293,1 -281,1 -269,1 -257,1 -233,1 -293,1 -281,1 -269,1 -257,1 -245,1 -221,1 -281,2
-269,1 -257,1 -245,1 -233,1 -209,1 -281,1 -269,2 -257,1 -245,1 -233,1 -221,1 -197,1 -269,2 -257,2
-245,1 -233,1 -221,1 -209,1 -197,1 -317,1 -269,1 -257,2 -245,1 -233,2 -221,1 -209,1 317,1 -317,1
-293,1 -257,1 -245,2 -233,1 -221,1 317,1 305,1 293,1 281,1 -281,1 -269,1 -257,1 -233,1 -221,3 -209,1
317,1 305,1 293,2 -269,2 -257,1 -245,1 317,2 305,2 293,1 281,2 269,2 317,2 305,2 293,3 281,2 269,2
257,2 245,1 305,1 293,3 281,3 269,2 257,2 245,2 233,2 293,2 281,3 269,2 257,3 245,1 233,2 221,2
209,1 281,3 269,3 257,2 245,2 233,2 221,2 209,1 197,1 185,1 281,2 269,3 257,2 245,2 233,2 221,2
209,1 197,1 185,2 173,1 269,4 257,2 245,2 233,2 221,2 209,1 197,2 185,1 173,1 161,1 149,1 269,3
257,2 245,2 233,2 221,2 209,2 197,1 185,1 173,1 161,1 149,1 137,2 269,2 257,3 245,2 233,2 221,1
209,2 197,1 185,2 173,1 161,1 149,1 137,3 269,1 257,3 245,2 233,2 221,2 209,1 197,2 185,1 173,1
161,1 149,1 137,5 269,1 257,3 245,2 233,2 221,1 209,2 197,1 185,2 173,1 161,1 149,1 137,6 257,3
245,2 233,2 221,2 209,1 197,2 185,1 173,1 161,1 149,2 137,7 257,3 245,2 233,2 221,1 209,2 197,2
185,1 173,1 161,1 149,1 137,9 257,3 245,2 233,2 221,1 209,2 197,1 185,1 173,2 161,1 149,1 137,10
257,3 245,2 233,1 221,2 209,1 197,2 185,1 173,1 161,1 149,2 137,11 257,2 245,2 233,2 221,2 209,1
197,2 185,1 173,1 161,1 149,1 137,13 257,2 245,2 233,2 221,1 209,2 197,1 185,2 173,1 161,1 149,1
137,14 257,2 245,2 233,2 221,1 209,2 197,1 185,1 173,1 161,2 149,1 137,15 257,2 245,2 233,2 221,1
209,2 197,1 185,1 173,1 161,1 149,1 137,17 -289,1 -321,1 -289,1 -321,1 -289,1 -257,1 -321,1 -289,2
-257,1 -321,1 -289,2 -257,2 -289,4 -257,1 -225,1 -289,4 -257,2 -225,1 -289,4 -257,2 -225,2 -289,3
-257,4 -225,1 -193,1 -321,1 -289,1 -257,5 -225,1 385,1 321,1 -321,2 -257,4 385,1 321,3 289,1 -289,2
-257,2 -225,2 385,2 321,3 289,1 385,3 321,6 289,4 321,6 289,6 257,2 321,3 289,7 257,5 289,8 257,6
225,2 289,7 257,5 225,4 193,1 289,5 257,6 225,4 193,3 289,4 257,6 225,4 193,4 161,1 289,3 257,6
225,5 193,3 161,3 289,3 257,6 225,4 193,3 161,5 289,2 257,6 225,4 193,4 161,6 289,2 257,6 225,4
193,3 161,8 289,1 257,6 225,5 193,3 161,9 289,1 257,6 225,4 193,4 161,10 289,1 257,6 225,4 193,3
161,12 289,1 257,5 225,5 193,3 161,13 289,1 257,5 225,4 193,4 161,14 257,6 225,4 193,3 161,16 289,1
257,5 225,4 193,3 161,17 -289,1 -321,1 -289,1 -321,1 -289,1 -257,1 -321,1 -289,2 -257,1 -321,2
-289,2 -257,1 -321,1 -289,3 -257,2 -289,4 -257,2 -225,1 -289,4 -257,3 -225,1 -289,4 -257,3 -225,2
-385,1 -289,3 -257,3 -225,1 385,1 321,1 -385,1 -321,1 -289,1 -257,3 385,2 321,2 289,1 -321,1 -289,2
-257,3 385,2 321,4 385,4 321,6 289,3 321,7 289,6 257,1 321,4 289,7 257,4 321,2 289,7 257,5 225,2
289,8 257,5 225,4 289,6 257,6 225,4 193,2 289,5 257,6 225,4 193,3 161,1 289,4 257,6 225,4 193,4
161,2 289,4 257,5 225,5 193,3 161,4 289,3 257,6 225,4 193,4 161,5 289,2 257,6 225,5 193,3 161,7
289,2 257,6 225,4 193,4 161,8 289,2 257,6 225,4 193,3 161,10 289,2 257,5 225,4 193,4 161,11 289,2
257,5 225,4 193,4 161,12 289,1 257,6 225,4 193,3 161,14 289,1 257,6 225,4 193,3 161,15 289,1 257,5
225,4 193,4 161,16 289,1 257,5 225,4 193,4 161,17 -289,1 -321,1 -289,1 -321,2 -289,1 -321,2 -289,2
-321,2 -289,2 -257,1 -321,2 -289,3 -257,1 -321,2 -289,3 -257,1 -225,1 -321,1 -289,4 -257,2 -225,1
-289,5 -257,3 -225,1 -385,1 -289,3 -257,4 385,2 -385,1 -321,1 -289,2 -257,2 385,2 321,3 -321,1
-289,2 -257,3 385,3 321,3 385,5 321,5 289,3 385,1 321,7 289,6 321,5 289,7 257,3 321,3 289,7 257,5
225,1 321,1 289,8 257,5 225,3 289,7 257,6 225,4 193,1 289,6 257,6 225,4 193,3 289,6 257,5 225,4
193,3 161,2 289,5 257,5 225,5 193,3 161,3 289,4 257,6 225,4 193,3 161,5 289,3 257,6 225,4 193,4
161,6 289,3 257,6 225,4 193,3 161,8 289,3 257,5 225,5 193,3 161,9 289,3 257,5 225,4 193,4 161,10
289,2 257,6 225,4 193,3 161,12 289,2 257,5 225,5 193,3 161,13 289,2 257,5 225,4 193,4 161,14 289,2
257,5 225,4 193,3 161,16 289,2 257,5 225,4 193,3 161,17 -321,2 -289,1 -321,2 -289,1 -385,1 -321,1
-289,2 -321,2 -289,2 -257,1 -321,3 -289,2 -257,1 -321,2 -289,3 -257,2 -321,2 -289,3 -257,2 -225,1
-321,1 -289,4 -257,3 -225,1 -385,1 -289,4 -257,3 385,2 -385,1 -321,1 -289,3 -257,1 385,3 321,2
-321,2 -289,1 -257,3 385,4 321,2 385,6 321,5 289,2 385,2 321,7 289,5 321,7 289,6 257,2 321,4 289,7
257,5 321,2 289,8 257,5 225,2 289,8 257,6 225,3 193,1 289,7 257,6 225,4 193,2 289,6 257,6 225,4
193,3 161,1 289,6 257,5 225,4 193,4 161,2 289,5 257,5 225,5 193,3 161,4 289,4 257,6 225,4 193,4
161,5 289,4 257,5 225,5 193,3 161,7 289,4 257,5 225,4 193,4 161,8 289,3 257,6 225,4 193,3 161,10
289,3 257,5 225,5 193,3 161,11 289,3 257,5 225,4 193,4 161,12 289,3 257,5 225,4 193,3 161,14 289,3
257,5 225,4 193,3 161,15 289,3 257,5 225,4 193,3 161,16 -321,1 -385,1 -321,1 -385,1 -321,1 -289,1
-385,1 -321,2 -289,1 -385,1 -321,2 -289,2 -321,3 -289,2 -257,1 -321,3 -289,3 -257,1 -321,2 -289,4
-257,2 -321,2 -289,4 -257,2 -225,1 -385,1 -289,5 -257,2 385,2 -385,2 -289,3 -257,1 385,3 321,2
-321,2 -289,1 -257,3 385,4 321,2 385,7 321,5 289,1 385,3 321,7 289,4 321,8 289,6 257,1 321,5 289,7
257,4 321,4 289,7 257,5 225,1 321,2 289,7 257,6 225,3 289,8 257,6 225,3 193,2 289,7 257,6 225,4
193,3 289,7 257,5 225,4 193,3 161,2 289,6 257,5 225,4 193,4 161,3 289,5 257,6 225,4 193,3 161,5
289,5 257,5 225,4 193,4 161,6 289,4 257,6 225,4 193,3 161,8 289,4 257,5 225,5 193,3 161,9 289,4
257,5 225,4 193,4 161,10 289,4 257,5 225,4 193,3 161,12 289,4 257,5 225,4 193,3 161,13 289,3 257,5
225,4 193,4 161,14 289,3 257,5 225,4 193,4 161,15 -321,1 -385,1 -321,1 -385,1 -321,1 -289,1 -385,1
-321,2 -289,1 -385,1 -321,3 -289,1 -385,1 -321,3 -289,1 -257,1 -321,4 -289,2 -257,1 -321,3 -289,3
-257,2 -321,3 -289,3 -257,3 -385,1 -321,1 -289,4 -257,2 385,2 -385,2 -289,4 385,3 321,2 -385,1
-321,2 -289,1 -257,2 385,5 321,1 385,8 321,5 385,4 321,7 289,3 321,9 289,6 321,6 289,7 257,3 321,5
289,7 257,4 225,1 321,3 289,7 257,5 225,3 321,2 289,7 257,5 225,4 193,1 289,8 257,6 225,3 193,3
289,7 257,6 225,4 193,3 161,1 289,7 257,5 225,4 193,3 161,3 289,6 257,6 225,4 193,3 161,4 289,6
257,5 225,4 193,3 161,6 289,5 257,6 225,4 193,3 161,7 289,5 257,5 225,4 193,4 161,8 289,5 257,5
225,4 193,3 161,10 289,4 257,5 225,5 193,3 161,11 289,4 257,5 225,4 193,4 161,12 289,4 257,5 225,4
193,3 161,14 289,4 257,5 225,4 193,3 161,15 -385,2 -321,1 -385,1 -321,2 -385,2 -321,1 -289,1 -385,2
-321,2 -289,1 -385,1 -321,3 -289,2 -321,4 -289,2 -257,1 -321,4 -289,3 -257,1 -321,4 -289,3 -257,2
-385,1 -321,2 -289,4 -257,1 385,2 -385,2 -289,4 385,4 321,1 -385,1 -321,2 -289,2 -257,1 385,15 321,4
385,5 321,7 289,2 385,2 321,7 289,6 321,7 289,7 257,2 321,6 289,7 257,4 321,4 289,7 257,5 225,2
321,3 289,7 257,5 225,4 321,1 289,8 257,5 225,4 193,2 289,8 257,6 225,3 193,4 289,7 257,6 225,4
193,3 161,2 289,7 257,5 225,4 193,4 161,3 289,6 257,6 225,4 193,3 161,5 289,6 257,5 225,4 193,4
161,6 289,6 257,5 225,4 193,3 161,8 289,5 257,6 225,3 193,4 161,9 289,5 257,5 225,4 193,4 161,10
289,5 257,5 225,4 193,3 161,12 289,5 257,5 225,4 193,3 161,13 289,5 257,5 225,3 193,4 161,14 -385,2
-321,1 -385,2 -321,1 -385,2 -321,2 -385,2 -321,2 -289,1 -385,2 -321,2 -289,2 -385,1 -321,3 -289,2
-257,1 -321,4 -289,3 -257,1 -321,4 -289,3 -257,2 -385,1 -321,3 -289,3 -257,1 385,2 -417,1 -385,1
-321,1 -289,3 385,4 321,1 -385,1 -321,2 -289,2 417,1 385,15 321,4 385,6 321,6 289,2 385,3 321,7
289,5 321,8 289,7 257,1 321,7 289,7 257,3 321,5 289,7 257,5 225,1 321,4 289,7 257,5 225,3 321,2
289,8 257,5 225,4 193,1 321,1 289,8 257,5 225,4 193,3 289,8 257,6 225,3 193,4 161,1 289,8 257,5
225,4 193,3 161,3 289,7 257,5 225,4 193,4 161,4 289,7 257,5 225,4 193,3 161,6 289,6 257,5 225,4
193,4 161,7 289,6 257,5 225,4 193,4 161,8 289,6 257,5 225,4 193,3 161,10 289,6 257,5 225,3 193,4
161,11 289,5 257,5 225,4 193,4 161,12 289,5 257,5 225,4 193,3 161,14 -385,2 -321,1 -385,2 -321,1
-385,2 -321,2 -385,2 -321,2 -289,1 -385,2 -321,3 -289,1 -385,2 -321,3 -289,2 -385,1 -321,4 -289,2
-257,1 -385,1 -321,4 -289,3 -257,1 -417,1 -321,3 -289,4 385,2 -417,1 -385,1 -321,2 -289,2 385,5
-385,2 -321,1 -289,2 417,1 385,16 321,3 385,7 321,7 385,4 321,7 289,4 385,1 321,8 289,7 321,8 289,6
257,3 321,6 289,7 257,5 321,5 289,7 257,5 225,2 321,4 289,7 257,5 225,4 321,3 289,7 257,5 225,4
193,2 321,2 289,7 257,5 225,4 193,4 321,1 289,8 257,5 225,4 193,3 161,2 289,8 257,5 225,4 193,4
161,3 289,8 257,5 225,4 193,3 161,5 289,7 257,5 225,4 193,4 161,6 289,7 257,5 225,4 193,3 161,8
289,6 257,6 225,3 193,4 161,9 289,6 257,5 225,4 193,4 161,10 289,6 257,5 225,4 193,3 161,12 289,6
257,5 225,4 193,3 161,13 -385,5 -321,1 -385,3 -321,1 -385,3 -321,2 -385,3 -321,2 -289,1 -385,3
-321,2 -289,2 -385,2 -321,3 -289,3 -385,1 -321,4 -289,3 -257,1 -417,1 -321,4 -289,3 417,1 385,1
-417,1 -385,1 -321,3 -289,1 417,1 385,4 -385,2 -321,1 -289,2 417,2 385,16 321,2 385,8 321,6 385,6
321,6 289,3 385,3 321,8 289,5 321,9 289,6 257,2 321,7 289,7 257,4 321,6 289,7 257,4 225,2 321,5
289,7 257,5 225,3 321,4 289,7 257,5 225,4 193,1 321,3 289,7 257,5 225,4 193,3 321,2 289,7 257,5
225,4 193,4 161,1 321,1 289,8 257,5 225,4 193,3 161,3 321,1 289,7 257,5 225,4 193,4 161,4 321,1
289,7 257,5 225,4 193,3 161,6 289,8 257,5 225,4 193,3 161,7 289,7 257,5 225,4 193,4 161,8 289,7
257,5 225,4 193,3 161,10 289,7 257,5 225,4 193,3 161,11 289,7 257,4 225,4 193,4 161,12 -385,5 -321,1
-385,3 -321,1 -385,3 -321,2 -385,3 -321,2 -289,1 -385,3 -321,3 -289,1 -385,3 -321,3 -289,2 -385,2
-321,4 -289,2 -257,1 -417,1 -321,5 -289,2 417,1 385,1 -417,1 -385,1 -321,3 -289,1 417,1 385,4 -385,3
-289,2 417,2 385,17 321,1 385,9 321,5 385,7 321,7 289,1 385,4 321,8 289,4 385,2 321,8 289,6 257,1
321,8 289,7 257,3 321,7 289,7 257,4 225,1 321,6 289,7 257,4 225,3 321,5 289,7 257,5 225,3 193,1
321,4 289,7 257,5 225,4 193,2 321,3 289,7 257,5 225,4 193,4 321,3 289,7 257,5 225,4 193,3 161,2
321,2 289,7 257,5 225,4 193,4 161,3 321,2 289,7 257,5 225,4 193,3 161,5 321,1 289,7 257,5 225,4
193,4 161,6 321,1 289,7 257,5 225,4 193,3 161,8 321,1 289,7 257,5 225,4 193,3 161,9 321,1 289,6
257,5 225,4 193,4 161,10 321,1 289,6 257,5 225,4 193,3 161,12 -385,9 -321,1 -385,4 -321,1 -385,4
-321,2 -385,4 -321,2 -289,1 -385,3 -321,3 -289,2 -385,3 -321,3 -289,3 -417,1 -385,1 -321,4 -289,2
417,1 385,1 -417,1 -385,1 -321,4 417,1 385,4 -417,1 -385,2 -321,1 -289,1 417,2 385,5 417,2 385,21
321,4 385,8 321,7 385,5 321,8 289,3 385,3 321,8 289,6 321,9 289,7 257,2 321,8 289,7 257,4 321,7
289,7 257,4 225,2 321,6 289,7 257,4 225,4 321,5 289,7 257,5 225,3 193,2 321,4 289,7 257,5 225,4
193,3 321,3 289,7 257,5 225,4 193,4 161,1 321,3 289,7 257,5 225,4 193,3 161,3 321,3 289,6 257,5
225,4 193,4 161,4 321,2 289,7 257,5 225,4 193,3 161,6 321,2 289,7 257,5 225,3 193,4 161,7 321,2
289,6 257,5 225,4 193,4 161,8 321,2 289,6 257,5 225,4 193,3 161,10 321,2 289,6 257,5 225,4 193,3
161,11 -385,3 -417,1 -385,2 -417,1 -385,2 -321,1 -385,4 -321,1 -385,4 -321,2 -385,4 -321,2 -289,1
-385,4 -321,3 -289,1 -385,4 -321,3 -289,2 -417,1 -385,2 -321,4 -289,1 417,1 385,1 -417,1 -385,1
-321,4 417,1 385,4 -417,1 -385,2 -321,2 417,3 385,4 417,2 385,22 321,3 385,9 321,6 385,6 321,8 289,2
385,4 321,8 289,5 385,2 321,8 289,6 257,2 321,9 289,6 257,4 321,8 289,6 257,5 225,1 321,7 289,6
257,5 225,3 321,6 289,7 257,4 225,4 193,1 321,5 289,7 257,5 225,4 193,2 321,4 289,7 257,5 225,4
193,3 161,1 321,4 289,7 257,4 225,4 193,4 161,2 321,4 289,6 257,5 225,4 193,4 161,3 321,3 289,7
257,5 225,4 193,3 161,5 321,3 289,6 257,5 225,4 193,4 161,6 321,3 289,6 257,5 225,4 193,3 161,8
321,3 289,6 257,5 225,4 193,3 161,9 321,3 289,6 257,4 225,4 193,4 161,10 -385,1 -417,1 -385,1 -417,1
-385,2 -417,1 -385,7 -321,1 -385,4 -321,2 -385,4 -321,2 -289,1 -385,4 -321,3 -289,1 -385,4 -321,3
-289,2 -417,1 -385,2 -321,4 -289,1 417,1 385,1 -417,1 -385,2 -321,3 417,1 385,4 -417,1 -385,2 -321,2
417,3 385,4 417,3 385,22 321,2 385,9 321,6 385,7 321,8 289,1 385,5 321,8 289,4 385,3 321,8 289,6
257,1 385,1 321,9 289,6 257,3 321,9 289,6 257,5 321,8 289,6 257,5 225,2 321,7 289,6 257,5 225,4
321,6 289,7 257,4 225,4 193,2 321,5 289,7 257,5 225,4 193,3 321,5 289,6 257,5 225,4 193,4 161,1
321,4 289,7 257,5 225,4 193,3 161,3 321,4 289,7 257,4 225,4 193,4 161,4 321,4 289,6 257,5 225,4
193,3 161,6 321,4 289,6 257,4 225,4 193,4 161,7 321,3 289,7 257,4 225,4 193,4 161,8 321,3 289,6
257,5 225,4 193,3 161,10 -385,1 -417,1 -385,1 -417,1 -385,2 -417,1 -385,3 -417,1 -385,3 -321,1
-385,5 -321,1 -385,5 -321,2 -385,5 -321,2 -289,1 -385,5 -321,3 -289,1 -417,1 -385,3 -321,4 417,2
-481,1 -385,3 -321,2 417,2 385,3 -417,1 -385,2 -321,3 417,3 385,3 417,4 385,22 321,1 385,11 321,4
385,8 321,8 385,6 321,8 289,3 385,4 321,9 289,5 385,3 321,8 289,6 257,2 385,1 321,9 289,6 257,4
321,9 289,6 257,5 225,1 321,8 289,6 257,5 225,3 321,7 289,6 257,5 225,4 193,1 321,6 289,7 257,4
225,4 193,3 321,6 289,6 257,5 225,4 193,3 161,1 321,5 289,7 257,4 225,4 193,4 161,2 321,5 289,6
257,5 225,4 193,3 161,4 321,5 289,6 257,5 225,4 193,3 161,5 321,4 289,7 257,4 225,4 193,4 161,6
321,4 289,6 257,5 225,4 193,3 161,8 321,4 289,6 257,5 225,4 193,3 161,9 -417,2 -385,1 -417,1 -385,2
-417,1 -385,3 -417,1 -385,9 -321,1 -385,5 -321,2 -385,5 -321,3 -385,5 -321,3 -289,1 -481,1 -385,4
-321,3 417,2 -481,1 -385,3 -321,1 481,1 417,2 385,3 -417,1 -385,2 -321,3 417,3 385,3 417,5 385,34
321,3 385,10 321,6 385,8 321,7 289,2 385,6 321,8 289,4 385,4 321,8 289,6 257,1 385,2 321,9 289,6
257,3 385,1 321,9 289,6 257,4 225,1 321,9 289,6 257,5 225,2 321,8 289,6 257,5 225,4 321,7 289,7
257,4 225,4 193,2 321,7 289,6 257,5 225,4 193,3 321,6 289,7 257,4 225,4 193,4 161,1 321,6 289,6
257,5 225,4 193,3 161,3 321,6 289,6 257,4 225,4 193,4 161,4 321,5 289,6 257,5 225,4 193,3 161,6
321,5 289,6 257,5 225,4 193,3 161,7 321,5 289,6 257,4 225,4 193,4 161,8 -417,2 -385,1 -417,1 -385,2
-417,1 -385,3 -417,1 -385,4 -417,1 -385,4 -321,1 -385,6 -321,1 -385,6 -321,2 -385,6 -321,2 -289,1
-481,1 -385,4 -321,3 417,2 -481,1 -417,1 -385,3 481,1 417,3 385,2 -481,1 -385,2 -321,2 481,1 417,4
385,2 417,6 385,34 321,2 385,10 321,6 385,8 321,8 289,1 385,7 321,7 289,4 385,5 321,8 289,6 385,3
321,9 289,6 257,2 385,2 321,9 289,6 257,4 385,1 321,9 289,6 257,4 225,2 321,9 289,6 257,5 225,3
321,8 289,6 257,5 225,4 193,1 321,8 289,6 257,4 225,4 193,3 321,7 289,6 257,5 225,4 193,3 161,1
321,7 289,6 257,4 225,4 193,4 161,2 321,6 289,6 257,5 225,4 193,3 161,4 321,6 289,6 257,5 225,4
193,3 161,5 321,6 289,6 257,4 225,4 193,4 161,6 321,6 289,5 257,5 225,4 193,3 161,8 -417,2 -385,1
-417,2 -385,1 -481,1 -417,1 -385,2 -417,2 -385,3 -417,1 -385,11 -321,1 -385,6 -321,2 -385,6 -321,3
-481,1 -385,5 -321,2 481,1 417,1 -481,1 -417,1 -385,3 481,2 417,2 385,2 -481,1 -385,2 -321,2 481,2
417,4 385,1 481,1 417,6 385,6 417,2 385,26 321,1 385,12 321,4 385,10 321,7 385,8 321,7 289,3 385,6
321,8 289,5 385,5 321,8 289,5 257,2 385,3 321,9 289,6 257,3 385,2 321,9 289,6 257,4 225,1 385,1
321,9 289,6 257,4 225,3 321,9 289,6 257,5 225,4 321,9 289,6 257,4 225,4 193,2 321,8 289,6 257,5
225,4 193,3 321,8 289,6 257,4 225,4 193,4 161,1 321,7 289,6 257,5 225,4 193,3 161,3 321,7 289,6
257,4 225,4 193,4 161,4 321,7 289,5 257,5 225,4 193,4 161,5 321,6 289,6 257,5 225,4 193,3 161,7
321,7 289,6 257,5 225,5 193,4 161,5 321,7 289,6 257,5 225,4 193,4 161,6 -417,1 -481,1 -417,1 -481,1
-417,1 -385,1 -481,1 -417,1 -385,2 -417,2 -385,3 -417,2 -385,4 -417,1 -385,5 -321,1 -385,7 -321,1
-385,7 -321,2 -481,1 -385,6 -321,1 481,1 417,1 -481,1 -417,1 -385,3 481,2 417,3 385,1 -481,1 -417,1
-385,3 481,3 417,4 481,3 417,5 385,5 417,4 385,38 321,3 385,11 321,6 385,9 321,7 289,2 385,8 321,7
289,4 385,6 321,8 289,5 257,1 385,5 321,8 289,5 257,3 385,4 321,8 289,6 257,4 385,3 321,8 289,6
257,4 225,2 385,2 321,8 289,6 257,5 225,3 385,1 321,9 289,5 257,5 225,4 193,1 321,9 289,6 257,4
225,4 193,3 321,9 289,5 257,5 225,4 193,3 161,1 321,8 289,6 257,4 225,4 193,4 161,2 321,8 289,6
257,4 225,4 193,4 161,3 321,7 289,6 257,5 225,4 193,3 161,5 321,7 289,6 257,4 225,4 193,4 161,6
321,8 289,6 257,5 225,5 193,4 161,4 -481,2 -417,1 -481,1 -417,1 -385,1 -481,1 -417,1 -385,2 -481,1
-417,1 -385,3 -417,2 -385,4 -417,2 -385,5 -417,1 -385,6 -321,1 -385,7 -321,2 -481,1 -385,6 -321,1
481,2 -481,1 -417,1 -385,3 481,3 417,2 385,1 -481,1 -417,1 -385,3 481,4 417,3 481,4 417,5 385,4
417,5 385,38 321,2 385,12 321,5 385,10 321,7 289,1 385,9 321,7 289,3 385,7 321,8 289,5 385,6 321,8
289,5 257,2 385,5 321,8 289,5 257,4 385,4 321,8 289,6 257,4 225,1 385,3 321,8 289,6 257,4 225,3
385,2 321,9 289,5 257,5 225,4 385,2 321,8 289,6 257,4 225,4 193,2 385,1 321,8 289,6 257,5 225,4
193,3 385,1 321,8 289,6 257,4 225,4 193,4 161,1 321,9 289,5 257,5 225,4 193,3 161,3 321,8 289,6
257,4 225,4 193,4 161,4 321,8 289,6 257,4 225,4 193,4 161,5 321,9 289,6 257,5 225,4 193,4 161,4
-481,2 -417,1 -481,1 -417,1 -385,1 -481,1 -417,2 -385,1 -481,1 -417,2 -385,2 -417,3 -385,3 -417,2
-385,5 -417,1 -385,6 -321,1 -417,1 -385,7 -321,1 -481,1 -385,7 481,2 -481,1 -417,1 -385,3 481,3
417,3 -481,1 -417,1 -385,3 481,4 417,3 481,5 417,5 385,3 417,7 385,7 417,2 385,28 321,1 385,14 321,3
385,12 321,6 385,10 321,7 289,2 385,9 321,7 289,4 385,7 321,8 289,5 257,1 385,6 321,8 289,5 257,3
385,5 321,8 289,6 257,4 385,4 321,8 289,6 257,4 225,2 385,4 321,8 289,5 257,5 225,3 385,3 321,8
289,6 257,4 225,4 193,1 385,2 321,8 289,6 257,4 225,4 193,3 385,2 321,8 289,5 257,5 225,4 193,3
161,1 385,2 321,8 289,5 257,5 225,4 193,3 161,2 385,1 321,8 289,6 257,4 225,4 193,4 161,3 385,1
321,8 289,5 257,5 225,4 193,3 161,5 -481,2 -417,1 -481,1 -417,2 -481,1 -417,2 -385,1 -481,1 -417,2
-385,2 -481,1 -417,2 -385,3 -417,3 -385,4 -417,2 -385,6 -417,1 -385,7 -321,1 -481,1 -385,7 481,2
-481,2 -385,3 481,3 417,3 -481,1 -417,2 -385,2 481,5 417,2 481,6 417,5 385,2 417,8 385,6 417,4
385,42 321,2 385,13 321,5 385,11 321,7 289,1 385,10 321,7 289,3 385,8 321,8 289,5 385,7 321,8 289,5
257,2 385,6 321,8 289,5 257,4 385,5 321,8 289,6 257,4 225,1 385,5 321,8 289,5 257,4 225,3 385,4
321,8 289,5 257,5 225,4 385,3 321,8 289,6 257,4 225,4 193,2 385,3 321,8 289,5 257,5 225,4 193,3
385,3 321,7 289,6 257,4 225,4 193,4 161,1 385,2 321,8 289,5 257,5 225,4 193,3 161,3 385,2 321,8
289,5 257,5 225,3 193,4 161,4 -481,2 -417,1 -481,1 -417,2 -481,2 -417,1 -385,1 -481,2 -417,1 -385,2
-481,1 -417,2 -385,3 -417,3 -385,4 -417,3 -385,5 -417,2 -385,6 -321,1 -481,1 -385,7 481,2 -481,2
-385,3 481,4 417,2 -481,2 -417,1 -385,2 481,5 417,2 481,6 417,6 385,1 481,1 417,8 385,5 417,5 385,10
417,1 385,31 321,1 385,14 321,4 385,12 321,7 385,11 321,7 289,2 385,9 321,8 289,4 385,8 321,8 289,5
257,1 385,7 321,8 289,5 257,3 385,6 321,8 289,5 257,5 385,6 321,7 289,6 257,4 225,2 385,5 321,8
289,5 257,5 225,3 385,5 321,7 289,5 257,5 225,4 193,1 385,4 321,8 289,5 257,4 225,4 193,3 385,4
321,7 289,6 257,4 225,4 193,3 161,1 385,3 321,8 289,5 257,5 225,4 193,3 161,2 -481,2 -417,1 -481,2
-417,1 -481,2 -417,1 -385,1 -481,2 -417,2 -385,1 -481,1 -417,3 -385,2 -417,4 -385,3 -417,3 -385,5
-417,2 -385,7 -481,1 -417,1 -385,6 481,2 -481,2 -385,3 481,4 417,2 -481,2 -417,1 -385,2 481,6 417,1
481,7 417,6 481,2 417,7 385,5 417,6 385,9 417,3 385,45 321,3 385,13 321,6 385,12 321,7 289,1 385,10
321,8 289,3 385,9 321,8 289,5 385,8 321,8 289,5 257,2 385,7 321,8 289,5 257,4 385,7 321,7 289,5
257,5 225,1 385,6 321,7 289,6 257,4 225,3 385,5 321,8 289,5 257,5 225,4 385,5 321,7 289,6 257,4
225,4 193,2 385,5 321,7 289,5 257,5 225,4 193,3 -481,5 -417,1 -481,2 -417,2 -481,2 -417,2 -385,1
-481,2 -417,2 -385,2 -481,1 -417,3 -385,3 -417,3 -385,5 -417,3 -385,6 -481,1 -417,1 -385,6 481,2
-481,2 -385,3 481,5 417,1 -481,2 -417,1 -385,2 481,15 417,5 481,4 417,6 385,4 417,7 385,8 417,4
385,45 321,2 385,14 321,5 385,13 321,6 289,1 385,12 321,6 289,3 385,10 321,7 289,5 385,9 321,8 289,5
257,1 385,8 321,8 289,5 257,3 385,8 321,7 289,5 257,5 385,7 321,7 289,6 257,4 225,2 385,6 321,8
289,5 257,4 225,4 385,6 321,7 289,5 257,5 225,4 193,1 385,6 321,7 289,5 257,4 225,4 193,3 -481,5
-417,1 -481,2 -417,2 -481,2 -417,2 -385,1 -481,2 -417,2 -385,2 -481,1 -417,3 -385,3 -417,4 -385,4
-417,3 -385,6 -481,1 -417,2 -385,5 481,2 -481,2 -385,3 481,5 417,1 -481,2 -417,1 -385,2 481,15 417,5
481,4 417,7 385,3 417,8 385,7 417,5 385,11 417,2 385,32 321,1 385,15 321,4 385,14 321,6 385,13 321,6
289,2 385,12 321,6 289,4 385,10 321,7 289,5 257,1 385,9 321,7 289,6 257,2 385,9 321,7 289,5 257,4
385,8 321,7 289,5 257,5 225,1 385,7 321,7 289,6 257,4 225,3 385,7 321,7 289,5 257,5 225,3 193,1
-481,5 -417,1 -481,2 -417,2 -481,2 -417,2 -385,1 -481,2 -417,2 -385,2 -481,2 -417,2 -385,3 -481,1
-417,3 -385,4 -417,4 -385,5 -481,1 -417,2 -385,5 481,2 -481,2 -417,1 -385,2 481,5 417,1 -481,2
-417,1 -385,2 481,16 417,4 481,5 417,7 385,2 417,9 385,6 417,6 385,10 417,3 385,48 321,3 385,15
321,5 385,14 321,6 289,1 385,12 321,7 289,3 385,11 321,7 289,5 385,10 321,7 289,5 257,2 385,9 321,7
289,6 257,3 385,9 321,7 289,5 257,4 225,1 385,8 321,7 289,5 257,5 225,2 -481,5 -417,1 -481,2 -417,2
-481,3 -417,1 -385,1 -481,3 -417,2 -385,1 -481,2 -417,3 -385,2 -481,1 -417,4 -385,3 -417,4 -385,5
-481,1 -417,3 -385,4 481,2 -481,2 -417,1 -385,2 481,6 -481,2 -417,1 -385,2 481,17 417,3 481,6 417,7
385,1 481,1 417,9 385,5 417,7 385,9 417,4 385,13 417,1 385,34 321,2 385,16 321,4 385,14 321,7 385,13
321,7 289,2 385,12 321,7 289,4 385,11 321,7 289,5 257,1 385,11 321,6 289,5 257,3 385,10 321,6 289,6
257,4 385,9 321,7 289,5 257,4 225,2 -481,5 -417,1 -481,3 -417,1 -481,3 -417,2 -481,3 -417,2 -385,1
-481,2 -417,3 -385,2 -481,1 -417,4 -385,3 -481,1 -417,4 -385,4 -481,1 -417,3 -385,4 481,2 -481,2
-417,1 -385,2 481,6 -481,3 -385,2 481,17 417,3 481,7 417,6 385,1 481,3 417,8 385,4 417,8 385,8 417,5
385,12 417,3 385,33 321,1 385,17 321,3 385,15 321,6 385,14 321,6 289,2 385,13 321,7 289,3 385,12
321,7 289,5 385,11 321,7 289,5 257,2 385,11 321,6 289,5 257,4 -481,9 -417,1 -481,3 -417,2 -481,3
-417,2 -385,1 -481,3 -417,2 -385,2 -481,2 -417,3 -385,3 -481,1 -417,4 -385,4 -481,1 -417,3 -385,4
481,2 -481,2 -417,2 -385,1 481,6 -481,3 -385,2 481,18 417,2 481,7 417,7 481,3 417,8 385,4 417,9
385,7 417,6 385,11 417,4 385,14 417,1 385,35 321,3 385,16 321,5 385,15 321,6 289,1 385,14 321,6
289,3 385,13 321,6 289,5 385,12 321,7 289,5 257,1 385,11 321,7 289,5 257,3 -481,9 -417,1 -481,3
-417,2 -481,3 -417,2 -385,1 -481,3 -417,2 -385,2 -481,2 -417,3 -385,3 -481,1 -417,4 -385,4 -481,1
-417,4 -385,3 481,2 -481,2 -417,2 -385,1 481,6 -481,3 -385,2 481,18 417,2 481,8 417,6 481,4 417,8
385,3 417,10 385,6 417,7 385,10 417,5 385,13 417,2 385,35 321,2 385,17 321,4 385,16 321,6 385,15
321,6 289,2 385,14 321,6 289,4 385,13 321,6 289,5 257,1 -481,9 -417,1 -481,3 -417,2 -481,3 -417,2
-385,1 -481,3 -417,3 -385,1 -481,3 -417,3 -385,2 -481,2 -417,4 -385,3 -481,1 -417,4 -385,3 481,2
-481,2 -417,3 481,6 -481,3 -385,2 481,19 417,1 481,9 417,5 481,5 417,8 385,2 481,1 417,9 385,6 417,8
385,9 417,6 385,12 417,3 385,16 417,1 385,18 321,1 385,18 321,3 385,16 321,6 385,15 321,7 289,1
385,15 321,6 289,3 385,14 321,6 289,5 -481,9 -417,1 -481,3 -417,2 -481,3 -417,3 -481,3 -417,3 -385,1
-481,3 -417,3 -385,2 -481,2 -417,4 -385,3 -481,1 -417,5 -385,2 481,2 -481,2 -417,3 481,6 -481,3
-385,2 481,29 417,5 481,6 417,8 385,1 481,2 417,9 385,5 417,9 385,8 417,6 385,12 417,4 385,15 417,2
385,17 321,1 385,18 321,3 385,17 321,5 385,16 321,6 289,1 385,15 321,6 289,3 -481,9 -417,1 -481,4
-417,1 -481,4 -417,2 -481,4 -417,2 -385,1 -481,3 -417,3 -385,2 -481,2 -417,4 -385,3 -481,2 -417,4
-385,2 481,2 -481,2 -417,3 481,6 -481,3 -417,1 -385,1 481,30 417,4 481,6 417,8 385,1 481,3 417,9
385,4 417,9 385,8 417,7 385,11 417,5 385,14 417,3 385,17 417,1 385,18 321,2 385,18 321,4 385,17
321,6 -481,14 -417,1 -481,4 -417,2 -481,4 -417,2 -385,1 -481,3 -417,3 -385,2 -481,3 -417,3 -385,3
-481,2 -417,4 -385,2 481,2 -481,2 -417,3 481,6 -481,3 -417,1 -385,1 481,30 417,4 481,7 417,8 481,4
417,8 385,4 417,10 385,7 417,8 385,10 417,6 385,13 417,4 385,16 417,2 385,18 321,1 385,19 321,3
385,18 321,5 -1,11 1,406 -131,34 131,2 -131,3 131,450 339,1 -131,42 131,3 -131,4 131,6 -131,2 183,1
131,426 183,1 131,32 183,1 131,3 339,1 183,1 -131,44 131,1 -131,7 131,3 -131,5 131,6 -131,3 183,1
131,8 183,3 131,10 183,2 131,12 183,1 131,345 183,1 131,11 183,1 131,10 183,1 131,10 183,1 131,9
261,1 131,8 261,1 183,1 131,7 183,1 131,11 183,1 131,4 183,1 131,4 183,1 131,4 183,1 131,4 261,1
131,4 339,1 261,1 131,1 -131,54 131,1 -131,7 131,4 -131,5 183,1 131,6 -131,4 183,1 131,8 -131,2
183,2 131,10 -131,1 183,2 131,12 183,3 131,13 183,2 131,15 183,2 131,16 183,1 131,18 183,1 131,19
183,1 131,20 183,1 131,21 183,1 131,70 183,1 131,21 183,1 131,20 183,1 131,18 183,1 131,17 183,1
131,16 183,1 131,15 183,1 131,14 183,2 131,12 261,1 183,1 131,11 261,1 183,1 131,10 261,1 183,1
131,10 261,1 183,1 131,9 261,1 183,1 131,9 261,2 131,8 261,1 183,1 131,5 183,1 131,6 261,1 183,1
131,5 261,1 183,1 131,4 261,1 183,1 131,4 261,1 183,1 131,4 261,1 183,1 131,4 339,1 261,1 183,1
131,1 -131,65 131,1 -131,9 131,3 -131,7 183,1 131,5 -131,6 183,1 131,7 -131,5 183,1 131,9 -131,4
183,2 131,10 -131,3 183,2 131,12 -131,2 261,1 183,2 131,13 -131,1 261,1 183,2 131,15 261,2 183,2
131,16 261,2 183,2 131,17 261,2 183,1 131,19 261,1 183,2 131,20 261,1 183,2 131,21 261,1 183,2
131,22 261,1 183,2 131,22 261,1 183,2 131,20 261,1 183,2 131,18 261,2 183,1 131,17 261,2 183,1
131,16 261,2 183,1 131,15 261,2 183,1 131,14 261,2 183,1 131,13 261,2 183,1 131,12 339,1 261,1 183,2
131,10 339,1 261,2 183,1 131,10 339,1 261,2 183,1 131,9 339,1 261,2 183,1 131,8 339,1 261,2 183,1
131,8 261,2 183,1 131,6 261,2 183,1 131,6 261,2 183,1 131,5 261,2 183,1 131,5 339,1 261,1 183,1
131,5 339,1 261,1 183,1 131,4 339,1 261,2 183,1 131,3 261,2 183,1 131,3 339,2 261,1 183,1 131,1
-131,77 131,1 -131,10 131,3 -131,8 183,1 131,5 -131,7 183,1 131,7 -131,6 183,2 131,8 -131,5 183,2
131,10 -131,4 261,1 183,2 131,11 -131,3 261,1 183,2 131,13 -131,2 261,2 183,2 131,14 -131,1 261,3
183,2 131,15 -131,1 261,3 183,1 131,17 261,3 183,2 131,18 261,3 183,2 131,19 261,3 183,2 131,20
261,3 183,2 131,21 261,3 183,2 131,20 261,3 183,2 131,19 261,3 183,2 131,17 261,3 183,2 131,16 339,1
261,2 183,2 131,15 339,1 261,2 183,2 131,14 339,1 261,2 183,2 131,13 339,1 261,3 183,1 131,12 339,2
261,2 183,1 131,11 339,2 261,2 183,1 131,10 339,2 261,2 183,1 131,10 339,2 261,2 183,1 131,9 339,2
261,2 183,1 131,8 339,1 261,2 183,2 131,6 339,1 261,2 183,1 131,6 339,1 261,2 183,2 131,5 339,1
261,2 183,2 131,5 339,2 261,2 183,1 131,4 339,2 261,1 183,2 131,4 339,2 261,2 183,1 131,4 339,1
261,2 183,1 131,3 339,1 261,2 183,1 131,3 339,1 261,2 183,1 131,3 339,1 261,2 183,1 131,3 339,1
261,2 183,1 131,3 339,1 261,2 183,1 131,3 339,1 261,2 183,1 131,3 339,1 261,2 183,1 131,2 339,2
261,1 183,1 131,2 339,2 261,1 183,1 131,2 339,2 261,1 183,1 131,2 -131,89 183,1 131,1 -131,10 183,1
131,3 -131,9 183,1 131,5 -131,8 183,2 131,6 -131,7 183,2 131,8 -131,5 261,2 183,1 131,10 -131,4
261,2 183,2 131,11 -131,3 261,3 183,2 131,12 -183,1 -131,2 261,2 183,2 131,14 -183,2 261,3 183,2
131,15 -183,2 261,3 183,2 131,16 -183,2 261,3 183,2 131,17 -183,1 261,4 183,1 131,19 -183,1 261,3
183,2 131,20 -261,1 261,3 183,2 131,21 -261,1 261,3 183,2 131,19 -261,1 339,1 261,2 183,2 131,18
339,2 261,2 183,2 131,17 339,2 261,2 183,2 131,15 339,2 261,2 183,2 131,14 339,2 261,3 183,1 131,13
339,2 261,3 183,1 131,12 339,2 261,3 183,1 131,12 339,3 261,2 183,1 131,11 339,3 261,2 183,1 131,10
339,3 261,2 183,1 131,9 339,3 261,2 183,1 131,9 339,2 261,2 183,2 131,6 339,2 261,2 183,2 131,6
339,2 261,2 183,2 131,6 339,2 261,2 183,2 131,5 339,2 261,3 183,1 131,5 339,2 261,2 183,2 131,4
-339,1 339,2 261,2 183,1 131,4 339,2 261,2 183,1 131,4 339,2 261,2 183,1 131,4 339,2 261,2 183,1
131,3 339,2 261,2 183,1 131,3 339,2 261,2 183,1 131,3 339,2 261,2 183,1 131,3 339,2 261,2 183,1
131,3 339,2 261,2 183,1 131,3 339,2 261,2 183,1 131,3 339,2 261,2 183,1 131,3 339,2 261,2 183,1
131,2 339,2 261,2 183,1 131,2 339,2 261,2 183,1 131,2 -131,55 -183,1 -131,10 -183,2 -131,10 -183,2
-131,10 183,1 -183,3 -131,8 183,1 131,2 -183,3 -131,7 183,1 131,4 -183,3 -131,6 183,2 131,5 -183,2
-131,5 261,1 183,2 131,7 -183,3 -131,3 261,2 183,2 131,8 -183,3 -131,2 261,2 183,2 131,10 -183,3
-131,1 261,3 183,2 131,11 -183,3 261,3 183,2 131,13 -183,3 261,3 183,2 131,14 -183,2 261,4 183,2
131,15 -261,1 -183,1 261,4 183,2 131,16 -261,1 -183,1 261,3 183,2 131,18 -261,2 261,3 183,2 131,19
-261,1 339,1 261,3 183,2 131,20 -261,1 339,1 261,3 183,2 131,20 -261,1 339,1 261,3 183,2 131,18
339,2 261,3 183,2 131,17 339,2 261,3 183,2 131,16 339,2 261,3 183,2 131,15 339,2 261,3 183,2 131,14
339,3 261,2 183,2 131,13 339,3 261,2 183,2 131,12 339,3 261,2 183,2 131,11 339,3 261,2 183,2 131,10
339,3 261,2 183,2 131,10 339,3 261,2 183,2 131,9 339,2 261,3 183,2 131,7 339,2 261,3 183,1 131,7
339,3 261,2 183,2 131,6 339,2 261,3 183,2 131,5 339,3 261,2 183,2 131,5 339,3 261,2 183,2 131,5
-339,1 339,2 261,2 183,2 131,4 339,2 261,2 183,2 131,4 339,2 261,3 183,1 131,4 339,2 261,2 183,2
131,4 339,2 261,3 183,1 131,3 339,2 261,2 183,2 131,3 339,2 261,3 183,1 131,3 339,2 261,2 183,2
131,3 339,2 261,3 183,1 131,3 339,2 261,2 183,2 131,3 339,2 261,3 183,1 131,3 339,2 261,2 183,2
131,2 339,3 261,1 183,2 131,2 339,3 261,1 183,2 131,1 -131,55 -183,1 -131,10 -183,2 -131,10 -183,3
-131,9 183,1 -183,3 -131,8 183,1 131,2 -183,3 -131,7 183,2 131,3 -183,3 -131,5 261,1 183,2 131,5
-183,3 -131,4 261,1 183,2 131,7 -183,3 -131,2 261,3 183,2 131,8 -183,3 -131,1 261,3 183,2 131,10
-183,3 261,4 183,2 131,11 -183,3 261,3 183,3 131,12 -183,2 261,4 183,2 131,14 -183,2 261,4 183,2
131,15 -261,1 -183,1 261,4 183,2 131,16 -261,1 261,4 183,3 131,17 -261,1 261,4 183,2 131,19 339,1
261,4 183,2 131,20 339,1 261,4 183,2 131,21 339,2 261,3 183,2 131,19 339,2 261,3 183,2 131,18 339,2
261,3 183,2 131,17 339,2 261,3 183,2 131,15 339,2 261,3 183,2 131,14 339,2 261,3 183,2 131,13 339,2
261,3 183,2 131,13 339,3 261,2 183,2 131,12 339,3 261,2 183,2 131,11 339,3 261,2 183,2 131,10 339,3
261,2 183,2 131,10 339,2 261,3 183,2 131,7 339,2 261,3 183,2 131,7 339,2 261,3 183,2 131,6 339,2
261,3 183,2 131,6 339,2 261,3 183,2 131,6 339,2 261,3 183,2 131,5 339,3 261,2 183,2 131,5 339,2
261,2 183,2 131,5 339,2 261,3 183,1 131,4 339,2 261,2 183,2 131,4 339,2 261,3 183,1 131,4 339,2
261,2 183,2 131,4 339,2 261,3 183,1 131,4 339,2 261,3 183,1 131,3 -131,55 -183,2 -131,9 -183,2
-131,10 -183,3 -131,9 183,1 -183,3 -131,8 183,2 131,1 -183,3 -131,6 261,1 183,2 131,3 -183,3 -131,4
261,2 183,2 131,5 -183,3 -131,3 261,2 183,3 131,6 -183,3 -131,2 261,3 183,2 131,8 -183,3 -131,1
261,3 183,3 131,9 -183,3 261,4 183,2 131,11 -183,2 261,4 183,3 131,12 -183,2 261,4 183,3 131,13
-183,1 261,5 183,2 131,15 -261,1 261,5 183,2 131,16 339,1 261,4 183,3 131,17 339,1 261,4 183,3
131,18 339,1 261,4 183,3 131,19 339,1 261,4 183,2 131,21 339,1 261,4 183,2 131,20 339,1 261,4 183,2
131,19 339,1 261,4 183,2 131,17 339,1 261,4 183,2 131,16 339,2 261,3 183,2 131,15 339,2 261,3 183,2
131,14 339,2 261,3 183,2 131,13 339,2 261,3 183,2 131,12 339,2 261,3 183,2 131,12 339,2 261,3 183,2
131,11 339,3 261,2 183,2 131,10 339,2 261,3 183,2 131,8 339,2 261,3 183,2 131,7 339,2 261,3 183,2
131,7 339,2 261,3 183,2 131,6 339,2 261,3 183,2 131,6 339,2 261,3 183,2 131,6 339,2 261,3 183,2
131,6 -131,45 -183,1 -131,9 -183,2 -131,9 -183,3 -131,9 -183,3 -131,9 183,1 -183,4 -131,6 261,1
183,2 131,1 -183,4 -131,4 261,2 183,2 131,3 -183,4 -131,3 261,2 183,2 131,5 -183,4 -131,1 261,3
183,3 131,6 -183,4 261,4 183,2 131,8 -183,3 261,4 183,3 131,9 -183,2 261,5 183,2 131,11 -183,2 261,4
183,3 131,12 -183,1 261,5 183,3 131,13 261,6 183,2 131,15 261,6 183,2 131,16 261,5 183,3 131,17
261,5 183,3 131,18 261,5 183,3 131,19 261,5 183,3 131,20 261,5 183,3 131,20 339,1 261,4 183,2 131,19
339,1 261,4 183,2 131,18 339,1 261,4 183,2 131,17 339,1 261,4 183,2 131,16 339,2 261,3 183,2 131,15
339,2 261,3 183,2 131,14 339,2 261,3 183,2 131,13 339,2 261,3 183,2 131,12 339,2 261,3 183,3 131,11
339,2 261,3 183,3 131,10 339,1 261,4 183,2 131,9 339,1 261,4 183,2 131,8 339,1 261,4 183,2 131,8
339,1 261,4 183,2 131,7 339,2 261,3 183,2 131,7 339,2 261,3 183,2 131,6 339,2 261,3 183,2 131,6
-131,3 -183,1 -131,2 -183,1 -131,3 -183,2 -131,33 -183,1 -131,9 -183,2 -131,9 -183,3 -131,9 -183,3
-131,8 261,1 183,1 -183,4 -131,5 261,2 183,3 -183,4 -131,4 261,2 183,2 131,3 -183,4 -131,2 261,3
183,3 131,4 -183,4 261,4 183,3 131,6 -183,3 261,5 183,3 131,7 -183,2 261,5 183,3 131,9 -183,1 261,6
183,3 131,10 -183,1 261,5 183,3 131,12 261,6 183,3 131,13 261,6 183,3 131,14 261,6 183,2 131,16
261,5 183,3 131,17 261,5 183,3 131,18 261,5 183,3 131,19 261,5 183,3 131,20 261,5 183,3 131,21 261,5
183,3 131,19 261,5 183,3 131,18 339,1 261,4 183,3 131,17 339,1 261,4 183,3 131,16 339,1 261,4 183,3
131,15 339,1 261,4 183,3 131,14 339,1 261,4 183,3 131,13 339,2 261,3 183,3 131,12 339,2 261,3 183,3
131,11 339,2 261,3 183,3 131,11 339,1 261,4 183,3 131,8 339,1 261,4 183,2 131,9 339,1 261,4 183,2
131,8 339,1 261,4 183,2 131,8 339,1 261,4 183,2 131,7 339,1 261,4 183,2 131,7 339,2 261,3 183,2
131,7 -131,3 -183,1 -131,2 -183,2 -131,2 -183,3 -131,2 -183,4 -131,26 -183,1 -131,9 -183,2 -131,9
-183,3 -131,9 -183,4 -131,7 261,1 183,1 -183,4 -131,5 261,2 183,3 -183,4 -131,3 261,3 183,3 131,2
-183,5 261,4 183,3 131,4 -183,4 261,4 183,3 131,6 -183,2 261,6 183,3 131,7 -183,1 261,6 183,3 131,9
261,7 183,3 131,10 261,6 183,4 131,11 261,6 183,3 131,13 261,6 183,3 131,14 261,6 183,3 131,15 261,5
183,3 131,17 261,5 183,3 131,18 261,5 183,3 131,19 261,5 183,3 131,20 261,5 183,3 131,21 261,5 183,3
131,20 261,5 183,3 131,19 261,5 183,3 131,17 261,5 183,3 131,16 339,1 261,4 183,3 131,15 339,1 261,4
183,3 131,14 339,1 261,4 183,3 131,13 339,1 261,4 183,3 131,13 339,1 261,4 183,3 131,12 339,2 261,3
183,3 131,11 261,5 183,3 131,9 261,5 183,2 131,9 339,1 261,4 183,3 131,8 339,1 261,4 183,3 131,7
-131,3 -183,1 -131,2 -183,2 -131,2 -183,4 -131,1 -183,4 -131,2 -183,4 -131,4 -183,1 -131,7 -183,1
-131,7 -183,2 -131,8 -183,2 -131,9 -183,3 -131,9 -183,4 -131,6 261,2 183,1 -183,4 -131,4 261,3 183,3
-183,5 -131,1 261,4 183,3 131,2 -183,4 261,5 183,3 131,4 -183,3 261,5 183,4 131,5 -183,2 261,6 183,3
131,7 -183,1 261,6 183,4 131,8 261,7 183,3 131,10 261,6 183,4 131,11 261,6 183,3 131,13 261,6 183,3
131,14 261,6 183,3 131,15 261,5 183,4 131,16 261,5 183,3 131,18 261,5 183,3 131,19 261,5 183,3
131,20 261,5 183,3 131,21 261,5 183,3 131,21 261,5 183,3 131,19 261,5 183,3 131,18 261,5 183,3
131,17 261,5 183,3 131,16 339,1 261,4 183,3 131,15 339,1 261,4 183,3 131,14 339,1 261,4 183,3 131,13
339,1 261,4 183,3 131,12 339,1 261,4 183,3 131,12 261,5 183,3 131,10 -131,3 -183,1 -131,2 -183,2
-131,2 -183,4 -131,1 -183,4 -131,2 -183,4 -131,3 -183,4 -131,4 -183,3 -131,6 -183,3 -131,7 -183,3
-131,8 -183,3 -131,8 261,1 -183,4 -131,5 261,3 183,1 -183,4 -131,3 261,4 183,3 -183,5 261,5 183,3
131,2 -183,3 261,6 183,3 131,4 -183,2 261,6 183,4 131,5 261,8 183,3 131,7 261,7 183,4 131,8 261,7
183,3 131,10 261,6 183,4 131,11 261,6 183,4 131,12 261,6 183,3 131,14 261,6 183,3 131,15 261,5 183,4
131,16 261,5 183,4 131,17 261,5 183,4 131,18 261,5 183,3 131,20 261,5 183,3 131,21 261,5 183,3
131,22 261,5 183,3 131,20 261,5 183,3 131,19 261,5 183,3 131,18 261,5 183,3 131,17 261,5 183,3
131,16 261,5 183,3 131,15 261,5 183,3 131,14 339,1 261,4 183,3 131,13 339,1 261,4 183,3 131,12
-131,3 -183,2 -131,1 -183,3 -131,1 -183,4 -131,1 -183,5 -131,1 -183,5 -131,2 -183,5 -131,3 -183,4
-131,5 -183,4 -131,6 -183,3 -131,8 -261,1 -183,2 -131,8 261,1 -183,4 -131,5 261,3 183,1 -183,5
-131,1 261,5 183,3 -183,4 261,6 183,4 131,1 -183,3 261,6 183,4 131,3 -183,1 261,7 183,4 131,5 261,8
183,4 131,6 261,7 183,4 131,8 261,7 183,4 131,9 261,6 183,4 131,11 261,6 183,4 131,12 261,6 183,4
131,13 261,6 183,3 131,15 261,5 183,4 131,16 261,5 183,4 131,17 261,5 183,4 131,18 261,5 183,4
131,19 261,5 183,4 131,20 261,5 183,3 131,22 261,5 183,3 131,21 261,5 183,3 131,20 261,5 183,3
131,18 261,5 183,4 131,16 261,5 183,3 131,16 261,5 183,3 131,15 261,5 183,3 131,15 261,5 183,3
131,14 261,6 183,2 131,13 -131,1 -183,1 -131,1 -183,2 -131,1 -183,3 -131,1 -183,4 -131,1 -183,5
-131,1 -183,5 -131,2 -183,5 -131,3 -183,5 -131,4 -183,4 -131,6 -261,1 -183,3 -131,7 -261,1 -183,3
-131,6 261,2 -183,4 -131,4 261,5 -183,5 -131,1 261,5 183,3 -183,4 261,6 183,4 131,1 -183,2 261,7
183,4 131,3 261,8 183,4 131,5 261,8 183,4 131,6 261,7 183,4 131,8 261,7 183,4 131,9 261,6 183,5
131,10 261,6 183,4 131,12 261,6 183,4 131,13 261,6 183,4 131,14 261,6 183,3 131,16 261,5 183,4
131,17 261,5 183,4 131,18 261,5 183,4 131,19 261,5 183,4 131,20 261,5 183,4 131,21 261,5 183,4
131,21 261,5 183,4 131,19 261,5 183,4 131,18 261,5 183,4 131,17 261,5 183,4 131,16 261,6 183,3
131,15 261,6 183,3 131,14 261,6 183,3 131,14 261,6 183,3 131,13 -131,1 -183,4 -131,1 -183,3 -131,1
-183,4 -131,1 -183,5 -131,1 -183,6 -131,1 -183,6 -131,2 -183,6 -131,3 -183,6 -131,4 -261,1 -183,4
-131,6 -261,2 -183,3 -131,5 261,2 -261,2 -183,3 -131,3 261,5 -183,5 -131,1 261,6 183,2 -183,4 261,7
183,4 -183,2 261,8 183,4 131,2 261,9 183,4 131,4 261,8 183,5 131,5 261,8 183,4 131,7 261,7 183,4
131,9 261,7 183,4 131,10 261,7 183,4 131,11 261,6 183,4 131,13 261,6 183,4 131,14 261,6 183,4 131,15
261,6 183,4 131,16 261,6 183,4 131,17 261,6 183,3 131,19 261,6 183,3 131,20 261,6 183,3 131,21 261,6
183,3 131,22 261,6 183,3 131,20 261,6 183,3 131,19 261,6 183,3 131,18 261,6 183,3 131,17 261,6 183,3
131,16 261,6 183,3 131,15 261,6 183,3 131,14 261,6 183,3 131,14 -131,1 -183,5 -261,1 -183,7 -131,1
-183,5 -131,1 -183,6 -131,1 -183,7 -131,1 -183,7 -131,2 -261,1 -183,5 -131,4 -261,2 -183,4 -131,5
-261,2 -183,4 -131,4 261,2 -261,2 -183,4 -131,2 261,5 -261,3 -183,3 261,6 183,2 -261,1 -183,3 261,7
183,4 -183,1 339,1 261,8 183,4 131,2 261,9 183,5 131,3 261,9 183,4 131,5 261,8 183,5 131,6 261,8
183,4 131,8 261,7 183,5 131,9 261,7 183,5 131,10 261,7 183,4 131,12 261,6 183,5 131,13 261,6 183,4
131,15 261,6 183,4 131,16 261,6 183,4 131,17 261,6 183,4 131,18 261,6 183,4 131,19 261,6 183,4
131,20 261,6 183,4 131,21 261,6 183,4 131,21 261,6 183,4 131,19 261,6 183,4 131,18 261,6 183,4
131,17 261,6 183,4 131,16 261,6 183,3 131,16 261,6 183,3 131,15 261,6 183,3 131,15 -183,3 -261,1
-183,2 -261,1 -183,3 -261,1 -183,9 -131,1 -183,6 -131,1 -183,7 -131,1 -183,7 -131,2 -261,1 -183,6
-131,3 -261,2 -183,5 -131,4 -261,3 -183,4 -131,3 261,2 -261,3 -183,4 -131,1 261,5 -261,3 -183,3
261,7 183,1 -261,3 339,1 261,8 183,3 339,2 261,9 183,4 131,1 261,10 183,4 131,3 261,9 183,5 131,4
261,9 183,4 131,6 261,8 183,5 131,7 261,8 183,4 131,9 261,7 183,5 131,10 261,7 183,5 131,11 261,7
183,4 131,13 261,7 183,4 131,14 261,7 183,4 131,15 261,6 183,5 131,16 261,6 183,5 131,17 261,6 183,4
131,19 261,6 183,4 131,20 261,6 183,4 131,21 261,6 183,4 131,22 261,6 183,4 131,20 261,6 183,4
131,19 261,6 183,4 131,18 261,6 183,4 131,17 261,6 183,4 131,16 261,6 183,4 131,15 261,6 183,4
131,14 -183,3 -261,1 -183,2 -261,2 -183,2 -261,2 -183,3 -261,1 -183,11 -131,1 -183,7 -131,1 -183,8
-131,1 -261,1 -183,7 -131,2 -261,2 -183,6 -131,3 -261,3 -183,5 -131,2 261,2 -261,3 -183,4 -131,1
261,5 -261,3 -183,2 339,1 261,8 -261,2 339,2 261,8 183,3 339,2 261,9 183,5 261,10 183,5 131,2 261,10
183,4 131,4 261,9 183,5 131,5 261,8 183,5 131,7 261,8 183,5 131,8 261,8 183,4 131,10 261,7 183,5
131,11 261,7 183,5 131,12 261,7 183,5 131,13 261,7 183,4 131,15 261,7 183,4 131,16 261,7 183,4
131,17 261,7 183,4 131,18 261,7 183,4 131,19 261,7 183,4 131,20 261,7 183,4 131,21 261,7 183,3
131,21 261,7 183,3 131,20 261,7 183,3 131,19 261,7 183,3 131,18 261,7 183,3 131,17 261,7 183,3
131,16 261,7 183,3 131,15 -183,1 -261,1 -183,1 -261,1 -183,2 -261,2 -183,2 -261,3 -183,2 -261,4
-183,16 -131,1 -183,8 -131,1 -261,1 -183,7 -131,2 -261,2 -183,7 -131,2 -261,3 -183,5 -131,2 261,2
-261,4 -183,3 339,1 261,5 -261,4 339,2 261,8 339,4 261,9 183,2 339,2 261,10 183,4 261,11 183,4 131,2
261,10 183,5 131,3 261,9 183,5 131,5 261,9 183,5 131,6 261,8 183,5 131,8 261,8 183,5 131,9 261,8
183,5 131,10 261,8 183,4 131,12 261,7 183,5 131,13 261,7 183,5 131,14 261,7 183,5 131,15 261,7 183,4
131,17 261,7 183,4 131,18 261,7 183,4 131,19 261,7 183,4 131,20 261,7 183,4 131,21 261,7 183,4
131,21 261,7 183,4 131,20 261,7 183,4 131,19 261,7 183,4 131,18 261,7 183,4 131,17 261,7 183,4
131,16 261,7 183,4 131,15 -183,1 -261,1 -183,1 -261,2 -183,1 -261,2 -183,2 -261,4 -183,1 -261,4
-183,2 -261,4 -183,4 -261,1 -183,5 -131,1 -183,8 -131,1 -261,1 -183,8 -131,1 -261,2 -183,7 -131,2
-261,3 -183,6 -131,1 261,2 -261,4 -183,3 339,1 261,5 -261,3 339,3 261,8 339,4 261,9 183,2 339,2
261,10 183,4 261,11 183,5 131,1 261,10 183,5 131,3 261,10 183,5 131,4 261,9 183,5 131,6 261,9 183,5
131,7 261,8 183,5 131,9 261,8 183,5 131,10 261,8 183,5 131,11 261,8 183,5 131,12 261,8 183,4 131,14
261,7 183,5 131,15 261,7 183,5 131,16 261,7 183,5 131,17 261,7 183,5 131,18 261,7 183,4 131,20 261,7
183,4 131,21 261,7 183,4 131,22 261,7 183,4 131,21 261,7 183,4 131,20 261,7 183,4 131,19 261,7 183,4
131,18 261,7 183,4 131,17 261,7 183,4 131,16 -183,1 -261,1 -183,1 -261,2 -183,1 -261,3 -183,1 -261,4
-183,1 -261,4 -183,2 -261,4 -183,3 -261,4 -183,4 -261,3 -183,5 -131,1 -261,2 -183,7 -131,1 -261,2
-183,7 -131,2 -261,3 -183,6 339,1 261,2 -261,4 -183,2 339,2 261,5 -261,2 339,4 261,8 339,4 261,10
183,1 339,2 261,10 183,4 261,12 183,4 131,1 261,11 183,5 131,2 261,10 183,5 131,4 261,10 183,5 131,5
261,9 183,5 131,7 261,9 183,5 131,8 261,9 183,5 131,9 261,8 183,5 131,11 261,8 183,5 131,12 261,8
183,5 131,13 261,8 183,4 131,15 261,8 183,4 131,16 261,8 183,4 131,17 261,7 183,5 131,18 261,7 183,5
131,19 261,7 183,5 131,20 261,7 183,5 131,21 261,7 183,5 131,20 261,7 183,5 131,19 261,7 183,4
131,19 261,7 183,4 131,18 261,8 183,3 131,17 -183,1 -261,4 -183,1 -261,3 -183,1 -261,4 -183,1 -261,5
-183,1 -261,5 -183,2 -261,5 -183,3 -261,4 -183,5 -261,3 -183,6 -131,1 -261,3 -183,7 -131,1 -261,3
-183,5 339,2 261,2 -261,4 -183,1 339,3 261,5 339,6 261,8 339,4 261,10 183,1 339,2 261,11 183,3
261,12 183,5 261,11 183,5 131,2 261,11 183,5 131,3 261,10 183,5 131,5 261,10 183,5 131,6 261,9 183,5
131,8 261,9 183,5 131,9 261,9 183,5 131,10 261,8 183,5 131,12 261,8 183,5 131,13 261,8 183,5 131,14
261,8 183,5 131,15 261,8 183,5 131,16 261,8 183,4 131,18 261,8 183,4 131,19 261,8 183,4 131,20 261,8
183,4 131,21 261,8 183,4 131,20 261,8 183,4 131,19 261,8 183,4 131,18 261,8 183,4 131,17 261,8 183,4
131,16 -261,9 -183,1 -261,4 -183,1 -261,5 -183,1 -261,5 -183,2 -261,5 -183,3 -261,5 -183,4 -261,4
-183,5 -131,1 -261,4 -183,6 -131,1 -261,3 -183,4 339,3 261,2 -261,4 339,4 261,5 339,6 261,8 339,4
261,11 339,2 261,12 183,2 261,12 183,5 261,12 183,5 131,1 261,11 183,5 131,3 261,10 183,6 131,4
261,10 183,5 131,6 261,10 183,5 131,7 261,9 183,5 131,9 261,9 183,5 131,10 261,9 183,5 131,11 261,9
183,5 131,12 261,8 183,5 131,14 261,8 183,5 131,15 261,8 183,5 131,16 261,8 183,5 131,17 261,8 183,5
131,18 261,8 183,5 131,19 261,8 183,4 131,21 261,8 183,4 131,20 261,8 183,4 131,19 261,8 183,4
131,18 261,8 183,4 131,17 -261,14 -183,1 -261,5 -183,1 -261,6 -183,1 -261,6 -183,2 -261,6 -183,3
-261,5 -183,5 -261,4 -183,6 339,1 -261,4 -183,2 339,4 261,2 -261,2 339,6 261,5 339,6 261,8 339,4
261,11 339,2 261,12 183,2 261,13 183,4 261,12 183,5 131,1 261,11 183,6 131,2 261,11 183,5 131,4
261,10 183,6 131,5 261,10 183,5 131,7 261,10 183,5 131,8 261,9 183,6 131,9 261,9 183,5 131,11 261,9
183,5 131,12 261,9 183,5 131,13 261,9 183,5 131,14 261,8 183,5 131,16 261,8 183,5 131,17 261,8 183,5
131,18 261,8 183,5 131,19 261,8 183,5 131,20 261,8 183,5 131,19 261,8 183,5 131,18 261,8 183,5
131,17 -261,14 -183,1 -261,5 -183,1 -261,6 -183,1 -261,6 -183,2 -261,6 -183,3 -261,6 -183,4 -261,5
-183,4 339,2 -261,5 339,5 261,2 339,8 261,5 339,6 261,8 339,4 261,11 339,2 261,12 183,2 261,13 183,4
261,13 183,5 261,12 183,5 131,2 261,11 183,6 131,3 261,11 183,5 131,5 261,10 183,6 131,6 261,10
183,5 131,8 261,10 183,5 131,9 261,9 183,6 131,10 261,9 183,5 131,12 261,9 183,5 131,13 261,9 183,5
131,14 261,9 183,5 131,15 261,9 183,5 131,16 261,9 183,4 131,18 261,9 183,4 131,19 261,9 183,4
131,20 261,9 183,4 131,19 261,9 183,4 131,18 261,9 183,4 131,17 -261,20 -183,1 -261,6 -183,1 -261,6
-183,2 -261,7 -183,2 -261,6 -183,4 -261,6 -183,2 339,3 -261,4 339,6 261,2 339,8 261,5 339,6 261,8
339,4 261,11 339,2 261,13 183,1 261,14 183,3 261,13 183,5 261,12 183,5 131,2 261,11 183,6 131,3
261,11 183,6 131,4 261,11 183,5 131,6 261,10 183,6 131,7 261,10 183,5 131,9 261,10 183,5 131,10
261,9 183,6 131,11 261,9 183,6 131,12 261,9 183,5 131,14 261,9 183,5 131,15 261,9 183,5 131,16 261,9
183,5 131,17 261,9 183,5 131,18 261,9 183,5 131,19 261,9 183,5 131,18 261,9 183,4 131,18 -261,20
-183,1 -261,6 -183,1 -261,7 -183,1 -261,7 -183,2 -261,7 -183,3 -339,1 -261,6 -183,1 339,3 -261,3
339,7 261,2 339,8 261,5 339,6 261,8 339,4 261,11 339,2 261,13 183,1 261,14 183,3 261,13 183,5 261,13
183,5 131,1 261,12 183,5 131,3 261,11 183,6 131,4 261,11 183,6 131,5 261,11 183,5 131,7 261,10 183,6
131,8 261,10 183,5 131,10 261,10 183,5 131,11 261,10 183,5 131,12 261,9 183,6 131,13 261,9 183,6
131,14 261,9 183,5 131,16 261,9 183,5 131,17 261,9 183,5 131,18 261,9 183,5 131,19 261,9 183,5
131,18 261,9 183,5 131,17 -261,27 -183,1 -261,7 -183,1 -261,7 -183,2 -339,1 -261,7 -183,2 -339,1
-261,6 339,4 -261,2 339,9 261,1 339,8 261,5 339,6 261,8 339,4 261,11 339,2 261,14 339,1 261,14 183,2
261,14 183,4 261,13 183,5 131,1 261,13 183,5 131,2 261,12 183,5 131,4 261,12 183,5 131,5 261,11
183,6 131,6 261,11 183,5 131,8 261,10 183,6 131,9 261,10 183,6 131,10 261,10 183,5 131,12 261,10
183,5 131,13 261,10 183,5 131,14 261,10 183,5 131,15 261,10 183,5 131,16 261,10 183,5 131,17 261,10
183,4 131,19 261,10 183,4 131,18 -261,3 -339,1 -261,31 -183,1 -261,8 -183,1 -339,1 -261,7 -183,2
-339,1 -261,6 339,4 -339,1 -261,1 339,9 261,1 339,9 261,4 339,7 261,7 339,5 261,10 339,3 261,13
339,2 261,13 183,2 261,15 183,3 261,14 183,5 261,13 183,6 131,1 261,13 183,5 131,3 261,12 183,6
131,4 261,12 183,5 131,6 261,11 183,6 131,7 261,11 183,6 131,8 261,11 183,5 131,10 261,11 183,5
131,11 261,11 183,5 131,12 261,10 183,6 131,13 261,10 183,5 131,15 261,10 183,5 131,16 261,10 183,5
131,17 261,10 183,5 131,18 261,10 183,5 131,17 -261,3 -339,1 -261,2 -339,1 -261,28 -183,1 -261,8
-183,1 -339,1 -261,8 -183,1 -339,2 -261,5 339,4 -339,2 339,20 261,3 339,8 261,6 339,6 261,9 339,4
261,12 339,3 261,13 183,1 339,2 261,13 183,3 261,15 183,4 261,14 183,5 131,1 261,13 183,6 131,2
261,13 183,5 131,4 261,12 183,6 131,5 261,12 183,6 131,6 261,12 183,5 131,8 261,12 183,5 131,9
261,11 183,6 131,10 261,11 183,5 131,12 261,11 183,5 131,13 261,11 183,5 131,14 261,11 183,5 131,15
261,11 183,5 131,16 261,11 183,5 131,17 261,11 183,5 131,16 -261,1 -339,1 -261,1 -339,1 -261,2
-339,1 -261,3 -339,1 -261,33 -183,1 -339,1 -261,8 -183,1 -339,2 -261,5 339,4 -339,2 339,21 261,2
339,9 261,5 339,7 261,8 339,5 261,11 339,4 261,13 339,2 261,14 183,2 339,1 261,14 183,4 261,15 183,5
261,14 183,5 131,2 261,13 183,6 131,3 261,13 183,6 131,4 261,13 183,5 131,6 261,12 183,6 131,7
261,12 183,6 131,8 261,12 183,5 131,10 261,12 183,5 131,11 261,11 183,6 131,12 261,11 183,6 131,13
261,11 183,5 131,15 261,11 183,5 131,16 261,11 183,5 131,17 339,1 261,10 183,5 131,16 339,1 261,10
183,5 131,15 -261,1 -339,1 -261,1 -339,1 -261,2 -339,2 -261,2 -339,1 -261,34 -339,1 -261,8 -183,1
-339,2 -261,5 339,4 -339,2 339,21 261,2 339,9 261,5 339,7 261,8 339,6 261,10 339,4 261,13 339,3
261,14 183,1 339,2 261,14 183,3 339,1 261,14 183,5 339,1 261,14 183,5 131,1 261,14 183,6 131,2
261,14 183,5 131,4 261,13 183,6 131,5 261,13 183,5 131,7 261,13 183,5 131,8 261,12 183,6 131,9
261,12 183,6 131,10 261,12 183,5 131,12 261,12 183,5 131,13 261,12 183,5 131,14 261,12 183,5 131,15
339,1 261,11 183,5 131,16 339,1 261,11 183,5 131,15 339,1 261,10 183,6 131,14 -261,1 -339,1 -261,1
-339,2 -261,1 -339,2 -261,2 -339,2 -261,3 -339,1 -261,29 -339,1 -261,8 -183,1 -339,2 -261,5 339,4
-339,2 339,22 261,1 339,10 261,4 339,8 261,7 339,7 261,9 339,5 261,12 339,4 261,13 183,1 339,3
261,13 183,3 339,2 261,14 183,4 339,1 261,14 183,6 339,1 261,14 183,5 131,2 261,14 183,6 131,3
261,14 183,5 131,5 261,13 183,6 131,6 261,13 183,6 131,7 261,13 183,5 131,9 261,13 183,5 131,10
261,13 183,5 131,11 339,1 261,11 183,6 131,12 339,1 261,11 183,6 131,13 339,1 261,11 183,5 131,15
339,1 261,11 183,5 131,16 339,1 261,11 183,5 131,15 339,2 261,10 183,5 131,14 -339,5 -261,1 -339,2
-261,2 -339,3 -261,2 -339,2 -261,28 -339,1 -261,9 -339,2 -261,5 339,4 -339,2 339,22 261,1 339,11
261,3 339,9 261,6 339,7 261,9 339,6 261,11 339,5 261,13 339,4 261,13 183,2 339,3 261,13 183,4 339,2
261,14 183,5 339,2 261,13 183,6 131,1 339,1 261,14 183,5 131,3 339,1 261,13 183,6 131,4 339,1 261,13
183,6 131,5 339,1 261,13 183,5 131,7 339,1 261,12 183,6 131,8 339,1 261,12 183,6 131,9 339,1 261,12
183,6 131,10 339,1 261,12 183,5 131,12 339,1 261,12 183,5 131,13 339,1 261,12 183,5 131,14 339,2
261,10 183,6 131,15 339,2 261,10 183,6 131,14 339,2 261,10 183,6 131,13 -339,5 -261,1 -339,3 -261,1
-339,3 -261,2 -339,3 -261,3 -339,2 -261,22 -339,1 -261,9 -339,2 -261,5 339,4 -339,2 339,34 261,3
339,9 261,6 339,8 261,8 339,6 261,11 339,5 261,13 339,4 261,14 183,1 339,3 261,14 183,3 339,3 261,13
183,5 339,2 261,14 183,5 131,1 339,2 261,13 183,6 131,2 339,1 261,14 183,6 131,3 339,1 261,13 183,6
131,5 339,1 261,13 183,6 131,6 339,1 261,13 183,6 131,7 339,1 261,13 183,5 131,9 339,1 261,12 183,6
131,10 339,2 261,11 183,6 131,11 339,2 261,11 183,6 131,12 339,2 261,11 183,6 131,13 339,2 261,11
183,5 131,15 339,2 261,11 183,5 131,14 339,2 261,11 183,5 131,13 -339,5 -261,1 -339,3 -261,1 -339,4
-261,1 -339,4 -261,2 -339,3 -261,21 -339,1 -261,9 -339,2 -261,5 339,4 -339,2 339,35 261,2 339,10
261,5 339,9 261,7 339,7 261,10 339,6 261,12 339,5 261,13 183,1 339,4 261,14 183,2 339,3 261,14 183,4
339,3 261,13 183,6 339,2 261,14 183,6 131,1 339,2 261,13 183,6 131,3 339,2 261,13 183,6 131,4 339,2
261,13 183,5 131,6 339,2 261,12 183,6 131,7 339,2 261,12 183,6 131,8 339,2 261,12 183,6 131,9 339,2
261,12 183,5 131,11 339,2 261,12 183,5 131,12 339,2 261,12 183,5 131,13 339,2 261,11 183,6 131,14
339,3 261,10 183,6 131,13 339,3 261,10 183,6 131,12 -339,9 -261,1 -339,4 -261,1 -339,4 -261,2 -339,4
-261,3 -339,3 -261,14 -339,1 -261,9 -339,2 -261,5 339,4 -339,2 339,35 261,2 339,11 261,4 339,9 261,7
339,8 261,9 339,7 261,11 339,6 261,13 339,5 261,13 183,2 339,4 261,13 183,4 339,3 261,14 183,5 339,3
261,13 183,6 131,1 339,3 261,13 183,6 131,2 339,2 261,14 183,5 131,4 339,2 261,13 183,6 131,5 339,2
261,13 183,6 131,6 339,2 261,13 183,5 131,8 339,2 261,12 183,6 131,9 339,2 261,12 183,6 131,10 339,3
261,11 183,6 131,11 339,3 261,11 183,6 131,12 339,3 261,11 183,5 131,14 339,3 261,11 183,5 131,13
339,3 261,11 183,5 131,12 -339,9 -261,1 -339,4 -261,1 -339,4 -261,2 -339,4 -261,3 -339,4 -261,4
-339,2 -261,7 -339,1 -261,9 -339,2 -261,5 339,4 -339,2 339,36 261,1 339,11 261,4 339,10 261,6 339,8
261,9 339,7 261,11 339,6 261,13 339,5 261,14 183,1 339,5 261,13 183,3 339,4 261,13 183,5 339,4
261,13 183,6 339,3 261,13 183,6 131,2 339,3 261,13 183,6 131,3 339,3 261,13 183,6 131,4 339,3 261,12
183,6 131,6 339,3 261,12 183,6 131,7 339,3 261,12 183,6 131,8 339,3 261,12 183,5 131,10 339,3 261,12
183,5 131,11 339,3 261,11 183,6 131,12 339,3 261,11 183,6 131,13 339,3 261,11 183,6 131,12 339,3
261,11 183,6 131,11 -339,14 -261,1 -339,5 -261,1 -339,5 -261,2 -339,4 -261,4 -339,3 -261,6 -339,2
-261,8 -339,2 -261,5 339,4 -339,2 339,49 261,3 339,10 261,6 339,9 261,8 339,8 261,10 339,7 261,12
339,6 261,13 183,1 339,5 261,14 183,2 339,5 261,13 183,4 339,4 261,13 183,6 339,4 261,13 183,6 131,1
339,3 261,14 183,5 131,3 339,3 261,13 183,6 131,4 339,3 261,13 183,6 131,5 339,3 261,13 183,5 131,7
339,3 261,12 183,6 131,8 339,3 261,12 183,6 131,9 339,3 261,12 183,6 131,10 339,3 261,12 183,6
131,11 339,3 261,12 183,5 131,13 339,4 261,11 183,5 131,12 -339,14 -261,1 -339,5 -261,1 -339,5
-261,2 -339,5 -261,3 -339,4 -261,5 -339,3 -261,7 -339,2 -261,5 339,4 -339,2 339,49 261,3 339,11
261,5 339,10 261,7 339,8 261,10 339,7 261,12 339,6 261,14 339,6 261,13 183,2 339,5 261,14 183,3
339,5 261,13 183,5 339,4 261,13 183,6 131,1 339,4 261,13 183,6 131,2 339,4 261,13 183,6 131,3 339,4
261,12 183,6 131,5 339,4 261,12 183,6 131,6 339,4 261,12 183,6 131,7 339,4 261,12 183,6 131,8 339,4
261,11 183,6 131,10 339,4 261,11 183,6 131,11 339,4 261,11 183,6 131,12 339,4 261,11 183,6 131,11
-339,14 -261,1 -339,5 -261,1 -339,5 -261,2 -339,5 -261,3 -339,5 -261,4 -339,4 -261,6 -339,3 -261,4
339,4 -339,2 339,50 261,2 339,11 261,5 339,10 261,7 339,9 261,9 339,8 261,11 339,7 261,13 339,6
261,14 183,1 339,6 261,13 183,3 339,5 261,13 183,5 339,5 261,13 183,6 339,4 261,14 183,6 131,1 339,4
261,13 183,6 131,3 339,4 261,13 183,6 131,4 339,4 261,13 183,6 131,5 339,4 261,12 183,6 131,7 339,4
261,12 183,6 131,8 339,4 261,12 183,6 131,9 339,4 261,12 183,6 131,10 339,4 261,12 183,5 131,12
-339,20 -261,1 -339,6 -261,1 -339,6 -261,2 -339,5 -261,4 -339,4 -261,6 -339,3 -261,4 339,4 -339,2
339,51 261,1 339,12 261,4 339,11 261,6 339,9 261,9 339,8 261,11 339,8 261,12 339,7 261,13 183,1
339,6 261,14 183,2 339,6 261,13 183,4 339,5 261,13 183,6 339,5 261,13 183,6 131,1 339,5 261,13 183,6
131,2 339,5 261,12 183,6 131,4 339,4 261,13 183,6 131,5 339,4 261,13 183,6 131,6 339,4 261,13 183,6
131,7 339,4 261,12 183,6 131,9 339,4 261,12 183,6 131,10 339,4 261,12 183,6 131,11 -339,20 -261,1
-339,6 -261,1 -339,6 -261,2 -339,6 -261,3 -339,5 -261,5 -339,4 -261,3 339,4 -339,2 339,51 261,1
339,13 261,3 339,11 261,6 339,10 261,8 339,9 261,10 339,8 261,12 339,7 261,14 339,7 261,13 183,2
339,6 261,13 183,4 339,6 261,13 183,5 339,5 261,14 183,6 339,5 261,13 183,6 131,2 339,5 261,13 183,6
131,3 339,5 261,12 183,7 131,4 339,5 261,12 183,6 131,6 339,5 261,12 183,6 131,7 339,5 261,12 183,6
131,8 339,5 261,12 183,6 131,9 -339,20 -261,1 -339,6 -261,1 -339,6 -261,2 -339,6 -261,3 -339,6
-261,4 -339,5 -261,2 339,4 -339,2 339,65 261,3 339,12 261,5 339,10 261,8 339,9 261,10 339,9 261,11
339,8 261,13 339,7 261,14 183,1 339,7 261,13 183,3 339,6 261,13 183,5 339,6 261,13 183,6 339,6
261,13 183,6 131,1 339,5 261,13 183,6 131,3 339,5 261,13 183,6 131,4 339,5 261,13 183,6 131,5 339,5
261,12 183,6 131,7 339,5 261,12 183,6 131,8 -339,27 -261,1 -339,7 -261,1 -339,7 -261,2 -339,6 -261,4
-339,5 -261,2 339,4 -339,2 339,66 261,2 339,12 261,5 339,11 261,7 339,10 261,9 339,9 261,11 339,8
261,13 339,8 261,13 183,1 339,7 261,13 183,3 339,7 261,13 183,4 339,6 261,13 183,6 339,6 261,13
183,6 131,1 339,6 261,13 183,6 131,2 339,6 261,12 183,7 131,3 339,6 261,12 183,6 131,5 339,5 261,13
183,6 131,6 -339,27 -261,1 -339,7 -261,1 -339,7 -261,2 -339,7 -261,3 -339,6 -261,1 339,4 -339,2
339,66 261,2 339,13 261,4 339,12 261,6 339,10 261,9 339,10 261,10 339,9 261,12 339,8 261,13 183,1
339,8 261,13 183,2 339,7 261,13 183,4 339,7 261,13 183,5 339,6 261,14 183,6 339,6 261,13 183,6 131,2
339,6 261,13 183,6 131,3 339,6 261,13 183,6 131,4 339,6 261,12 183,6 131,6 -339,27 -261,1 -339,7
-261,1 -339,7 -261,2 -339,7 -261,3 -339,6 -261,1 339,4 -339,2 339,67 261,1 339,14 261,3 339,12 261,6
339,11 261,8 339,10 261,10 339,9 261,12 339,9 261,13 339,8 261,13 183,2 339,7 261,14 183,3 339,7
261,13 183,5 339,7 261,13 183,6 339,7 261,13 183,6 131,1 339,6 261,13 183,6 131,3 339,6 261,13 183,6
131,4 -339,35 -261,1 -339,7 -261,2 -339,7 -261,3 -339,7 339,4 -339,2 339,67 261,1 339,14 261,3
339,13 261,5 339,11 261,8 339,10 261,10 339,10 261,11 339,9 261,13 339,8 261,14 183,1 339,8 261,13
183,3 339,7 261,14 183,4 339,7 261,13 183,6 339,7 261,13 183,6 131,1 339,7 261,13 183,6 131,2
-339,35 -261,1 -339,8 -261,1 -339,8 -261,2 -339,7 339,4 -339,2 339,82 261,3 339,13 261,5 339,12
261,7 339,11 261,9 339,10 261,11 339,9 261,13 339,9 261,13 183,1 339,8 261,14 183,2 339,8 261,13
183,4 339,8 261,13 183,5 339,7 261,13 183,7 -339,35 -261,1 -339,8 -261,1 -339,8 -261,2 -339,7 339,4
-339,2 339,83 261,2 339,14 261,4 339,13 261,6 339,11 261,9 339,11 261,10 339,10 261,12 339,9 261,14
339,9 261,13 183,2 339,8 261,14 183,3 339,8 261,13 183,5 -339,35 -261,1 -339,8 -261,1 -339,8 -261,2
-339,7 339,4 -339,2 339,83 261,2 339,14 261,4 339,13 261,6 339,12 261,8 339,11 261,10 339,10 261,12
339,10 261,13 339,9 261,14 183,1 339,9 261,13 183,3 339,8 261,14 183,4 -339,44 -261,1 -339,8 -261,2
-339,7 339,4 -339,2 339,84 261,1 339,15 261,3 339,13 261,6 339,13 261,7 339,11 261,10 339,11 261,11
339,10 261,13 339,9 261,14 183,1 339,9 261,14 183,2 -339,44 -261,1 -339,9 -261,1 -339,7 339,4 -339,2
339,84 261,1 339,15 261,3 339,14 261,5 339,13 261,7 339,12 261,9 339,11 261,11 339,10 261,13 339,10
261,14 -339,44 -261,1 -339,9 -261,1 -339,7 339,4 -339,2 339,84 261,1 339,15 261,3 339,14 261,5
339,13 261,7 339,12 261,9 339,12 261,10 339,11 261,12 339,10 261,14 -339,44 -261,1 -339,9 -261,1
-339,7 339,4 -339,2 339,101 261,2 339,15 261,4 339,14 261,6 339,13 261,8 339,12 261,10 339,11 261,12
-339,54 -261,1 -339,7 339,4 -339,2 339,101 261,2 339,15 261,4 339,14 261,6 339,13 261,8 339,12
261,10 -339,54 -261,1 -339,7 339,4 -339,2 339,101 261,2 339,15 261,4 339,14 261,6 339,14 261,7
339,13 261,9 -339,54 -261,1 -339,7 339,4 -339,2 339,102 261,1 339,16 261,3 339,15 261,5 339,14 261,7
-339,62 339,4 -339,2 339,102 261,1 339,16 261,3 339,15 261,5 -339,62 339,4 -339,2 339,120 261,2
339,16 261,4 -339,62 339,4 -339,2 339,120 261,2 -339,62 339,4 -339,2 339,120 261,2 1,178 41,738
105,1 41,307 105,1 41,353 105,1 41,408 105,1 57,1 41,454 57,1 41,3 81,1 41,3 81,1 41,3 81,1 41,3
105,1 57,1 41,2 105,1 81,1 41,464 57,1 41,4 57,1 41,4 81,1 41,4 81,1 41,4 105,1 57,1 41,3 105,1 81,1
41,2 105,1 81,1 41,2 105,1 81,1 41,473 57,1 41,5 57,1 41,4 81,1 41,4 81,1 57,1 41,3 105,1 57,1 41,3
105,1 81,1 41,3 105,1 81,1 41,3 105,1 81,1 41,3 105,1 81,1 41,474 57,1 41,5 57,1 41,5 81,1 41,5 81,1
57,1 41,4 81,1 57,1 41,4 105,1 81,1 41,3 105,1 81,1 41,3 105,1 81,1 57,1 41,2 105,1 81,1 57,1 41,478
57,1 41,6 57,1 41,6 81,1 41,5 81,1 57,1 41,4 81,1 57,1 41,4 105,1 81,1 41,4 105,1 81,1 41,4 105,1
81,1 57,1 41,3 105,1 81,1 57,1 41,473 57,1 41,7 57,1 41,7 57,1 41,6 81,1 41,6 81,1 57,1 41,5 81,1
57,1 41,5 105,1 81,1 41,4 105,1 81,1 57,1 41,3 105,1 81,1 57,1 41,3 105,1 81,2 41,465 57,1 41,8 57,1
41,8 57,1 41,7 57,1 41,7 81,1 57,1 41,6 81,1 57,1 41,5 81,1 57,1 41,5 81,2 41,5 105,1 81,1 57,1 41,4
105,1 81,1 57,1 41,4 105,1 81,1 57,1 41,4 105,2 81,1 41,456 57,1 41,9 57,1 41,9 57,1 41,9 57,1 41,8
81,1 57,1 41,7 81,1 57,1 41,6 81,1 57,1 41,6 81,1 57,1 41,6 81,2 57,1 41,5 105,1 81,1 57,1 41,4
105,1 81,1 57,1 41,4 105,1 81,2 41,4 105,2 81,1 57,1 41,451 57,1 41,10 57,1 41,10 57,1 41,10 81,1
57,1 41,8 81,1 57,1 41,8 81,1 57,1 41,7 81,1 57,1 41,7 81,2 57,1 41,6 105,1 81,1 57,1 41,5 105,1
81,1 57,1 41,5 105,1 81,1 57,1 41,5 105,1 81,2 41,5 105,2 81,1 57,1 41,4 105,2 81,1 57,1 41,433 57,1
41,12 57,1 41,11 57,1 41,11 81,1 57,1 41,9 81,1 57,1 41,9 81,1 57,1 41,9 81,1 57,1 41,8 81,1 57,2
41,7 81,2 57,1 41,6 105,1 81,1 57,1 41,6 105,1 81,1 57,1 41,6 105,1 81,2 41,6 105,1 81,2 57,1 41,4
105,2 81,1 57,1 41,4 105,2 81,1 57,1 41,426 57,1 41,13 57,1 41,13 57,1 41,12 81,1 57,1 41,11 81,1
57,1 41,10 81,1 57,2 41,9 81,1 57,2 41,8 81,2 57,1 41,8 81,2 57,1 41,7 105,1 81,1 57,1 41,7 105,1
81,2 41,7 105,1 81,2 57,1 41,5 105,1 81,2 57,1 41,5 105,2 81,1 57,1 41,5 105,2 81,1 57,1 41,399 57,1
41,15 57,1 41,14 57,1 41,14 57,2 41,12 81,1 57,1 41,12 81,1 57,2 41,10 81,1 57,2 41,10 81,2 57,1
41,9 81,2 57,1 41,9 81,2 57,1 41,8 105,1 81,1 57,1 41,8 105,1 81,2 57,1 41,6 105,1 81,2 57,1 41,6
105,1 81,2 57,1 41,6 105,2 81,1 57,1 41,6 105,2 81,1 57,1 41,5 105,2 81,2 41,386 57,1 41,17 57,1
41,16 57,1 41,15 57,2 41,13 81,1 57,1 41,13 81,1 57,2 41,11 81,1 57,2 41,11 81,2 57,1 41,10 81,2
57,1 41,9 81,2 57,1 41,9 105,1 81,2 57,1 41,8 105,1 81,2 57,1 41,7 105,1 81,2 57,1 41,7 105,1 81,2
57,1 41,6 105,2 81,1 57,1 41,6 105,2 81,2 41,6 105,2 81,2 57,1 41,349 57,1 41,19 57,1 41,18 57,1
41,17 57,2 41,15 57,2 41,15 81,1 57,2 41,13 81,1 57,2 41,12 81,2 57,1 41,12 81,2 57,1 41,11 81,2
57,2 41,10 81,3 57,1 41,9 105,1 81,2 57,1 41,9 105,1 81,2 57,1 41,8 105,1 81,2 57,1 41,8 105,1 81,2
57,1 41,7 105,2 81,1 57,2 41,6 105,2 81,2 57,1 41,6 105,2 81,2 57,1 41,5 105,2 81,2 57,1 41,5 57,3
41,2 57,1 41,2 57,1 41,291 57,1 41,22 57,1 41,21 57,1 41,20 57,1 41,19 57,2 41,17 57,2 41,16 81,1
57,2 41,14 81,1 57,2 41,13 81,1 57,2 41,13 81,2 57,1 41,12 81,2 57,2 41,10 81,3 57,1 41,10 105,1
81,2 57,1 41,9 105,1 81,2 57,1 41,9 105,1 81,2 57,1 41,8 105,1 81,2 57,1 41,8 105,2 81,2 57,1 41,7
105,2 81,2 57,1 41,6 105,2 81,2 57,1 41,6 105,2 81,2 57,1 41,6 57,11 41,1 57,1 41,2 57,1 41,1 57,1
41,5 57,1 41,186 57,1 41,20 57,1 41,21 57,1 41,22 57,1 41,23 57,1 41,23 57,2 41,21 57,2 41,19 57,3
41,17 81,1 57,2 41,16 81,1 57,2 41,15 81,1 57,2 41,15 81,2 57,1 41,14 81,2 57,2 41,12 81,3 57,1
41,12 81,3 57,1 41,11 105,1 81,2 57,1 41,10 105,1 81,2 57,1 41,10 105,1 81,2 57,2 41,8 105,1 81,3
57,1 41,8 105,2 81,2 57,1 41,8 105,2 81,2 57,1 41,7 105,2 81,2 57,1 41,7 105,3 81,1 57,1 41,7 105,3
81,1 57,1 41,6 81,1 57,13 41,1 57,4 41,2 57,3 41,4 57,1 41,1 57,1 41,5 57,1 41,1 57,1 41,6 57,1 41,9
57,1 41,10 57,1 41,53 57,1 41,15 57,1 41,16 57,1 41,17 57,1 41,18 57,1 41,19 57,1 41,20 57,1 41,21
57,1 41,22 57,2 41,22 57,2 41,22 57,3 41,20 57,3 41,19 81,1 57,2 41,18 81,1 57,2 41,17 81,1 57,2
41,16 81,2 57,2 41,14 81,2 57,2 41,13 81,3 57,1 41,13 81,3 57,1 41,12 105,1 81,2 57,1 41,11 105,1
81,2 57,2 41,10 105,1 81,3 57,1 41,9 105,1 81,3 57,1 41,9 105,2 81,2 57,1 41,8 105,2 81,2 57,1 41,8
105,2 81,2 57,1 41,8 105,2 81,2 57,1 41,7 105,3 81,1 57,2 41,6 81,4 57,1 81,1 57,2 81,1 57,11 41,1
57,4 41,3 57,4 41,4 57,4 41,5 57,3 41,7 57,3 41,8 57,3 41,9 57,3 41,10 57,3 41,11 57,1 41,1 57,1
41,12 57,1 41,15 57,2 41,15 57,2 41,16 57,2 41,17 57,2 41,18 57,3 41,18 57,3 41,19 57,3 41,20 57,3
41,21 57,3 41,22 81,1 57,2 41,21 81,1 57,2 41,19 81,1 57,2 41,18 81,2 57,2 41,16 81,2 57,2 41,15
81,2 57,2 41,15 81,3 57,1 41,14 81,3 57,1 41,13 105,1 81,2 57,2 41,12 105,1 81,3 57,1 41,11 105,1
81,3 57,1 41,10 105,2 81,2 57,1 41,10 105,2 81,2 57,1 41,9 105,2 81,2 57,1 41,9 105,2 81,2 57,2 41,7
105,3 81,1 57,2 41,7 105,3 81,2 57,1 41,7 81,7 57,1 81,3 57,1 81,1 57,7 41,1 57,5 41,2 57,5 41,3
57,4 41,5 57,4 41,6 57,4 41,7 57,4 41,8 57,3 41,10 57,3 41,11 57,3 41,12 57,3 41,13 57,3 41,14 57,3
41,15 57,3 41,16 57,3 41,17 57,3 41,18 57,3 41,19 57,3 41,20 81,1 57,2 41,21 81,1 57,2 41,22 81,1
57,3 41,20 81,1 57,3 41,19 81,2 57,2 41,18 81,2 57,2 41,17 81,3 57,1 41,16 81,3 57,1 41,15 81,3 57,2
41,13 105,1 81,2 57,2 41,13 105,1 81,3 57,1 41,12 105,1 81,3 57,1 41,11 105,2 81,2 57,1 41,11 105,2
81,2 57,2 41,9 105,2 81,2 57,2 41,9 105,2 81,2 57,2 41,8 105,3 81,2 57,1 41,8 105,3 81,2 57,1 41,8
81,11 57,1 81,1 57,2 81,1 57,1 81,1 57,8 41,2 57,5 41,3 57,5 41,4 57,4 41,6 57,4 41,7 57,4 41,8 57,4
41,9 57,4 41,10 57,3 41,12 57,3 41,13 57,3 41,14 57,3 41,15 57,3 41,16 57,3 41,17 57,3 41,18 57,3
41,19 81,1 57,2 41,20 81,1 57,3 41,20 81,1 57,3 41,21 81,1 57,3 41,21 81,2 57,2 41,19 81,2 57,2
41,18 81,3 57,1 41,17 81,3 57,1 41,16 81,3 57,2 41,14 81,3 57,2 41,14 105,1 81,2 57,2 41,13 105,1
81,3 57,1 41,12 105,1 81,3 57,1 41,12 105,2 81,2 57,2 41,10 105,2 81,2 57,2 41,10 105,2 81,2 57,2
41,9 105,2 81,3 57,1 41,9 105,3 81,2 57,1 41,8 81,11 57,1 81,1 57,2 81,1 57,1 81,1 57,9 41,1 57,5
41,3 57,5 41,4 57,5 41,5 57,4 41,7 57,4 41,8 57,4 41,9 57,4 41,10 57,4 41,11 57,4 41,12 57,4 41,13
57,3 41,15 57,3 41,16 57,3 41,17 57,4 41,17 81,1 57,3 41,18 81,1 57,3 41,19 81,1 57,3 41,20 81,1
57,3 41,21 81,1 57,3 41,21 81,2 57,2 41,20 81,2 57,2 41,19 81,3 57,1 41,18 81,3 57,2 41,16 81,3 57,2
41,15 81,3 57,2 41,14 105,1 81,3 57,1 41,13 105,1 81,3 57,1 41,13 105,1 81,3 57,2 41,11 105,2 81,2
57,2 41,10 105,2 81,2 57,2 41,10 105,2 81,2 57,2 41,9 105,2 81,3 57,1 41,9 105,1 81,13 57,1 81,1
57,1 81,1 57,3 81,1 57,1 81,1 57,3 41,1 57,5 41,3 57,5 41,4 57,5 41,5 57,5 41,6 57,4 41,8 57,4 41,9
57,4 41,10 57,4 41,11 57,4 41,12 57,4 41,13 57,4 41,14 57,4 41,15 57,4 41,16 81,1 57,3 41,17 81,1
57,3 41,18 81,1 57,3 41,19 81,1 57,3 41,20 81,1 57,3 41,21 81,2 57,2 41,21 81,2 57,2 41,20 81,3 57,1
41,19 81,3 57,2 41,17 81,3 57,2 41,16 81,3 57,2 41,15 81,3 57,2 41,14 105,1 81,3 57,1 41,14 105,1
81,3 57,1 41,13 105,1 81,3 57,2 41,11 105,2 81,2 57,2 41,11 105,2 81,2 57,2 41,10 105,2 81,3 57,1
41,10 105,1 81,13 57,1 81,4 57,2 81,1 57,1 81,1 57,3 41,1 81,1 57,1 81,1 57,3 41,2 81,1 57,5 41,3
57,5 41,5 57,5 41,6 57,5 41,7 57,5 41,8 57,4 41,10 57,4 41,11 57,4 41,12 57,4 41,13 57,4 41,14 81,1
57,3 41,15 81,1 57,3 41,16 81,1 57,3 41,17 81,1 57,3 41,18 81,1 57,3 41,19 81,1 57,3 41,20 81,2 57,2
41,21 81,2 57,2 41,22 81,3 57,2 41,19 81,3 57,2 41,18 81,3 57,2 41,17 81,3 57,2 41,16 81,3 57,2
41,15 81,4 57,1 41,15 105,1 81,3 57,1 41,14 105,1 81,3 57,2 41,12 105,1 81,3 57,2 41,12 105,2 81,2
57,2 41,11 105,2 81,3 57,1 41,10 105,1 81,18 57,2 81,4 57,3 81,1 57,1 81,1 57,3 41,2 81,1 57,1 81,1
57,3 41,3 81,1 57,5 41,4 81,1 57,4 41,6 81,1 57,4 41,7 81,1 57,4 41,8 81,1 57,4 41,9 81,1 57,4 41,10
81,1 57,4 41,11 81,1 57,3 41,13 81,1 57,3 41,14 81,1 57,3 41,15 81,1 57,3 41,16 81,1 57,3 41,17 81,1
57,3 41,18 81,1 57,3 41,19 81,2 57,2 41,20 81,2 57,3 41,20 81,3 57,2 41,21 81,3 57,2 41,20 81,3 57,2
41,19 81,3 57,2 41,18 81,3 57,2 41,17 81,4 57,1 41,16 81,4 57,2 41,14 105,1 81,3 57,2 41,13 105,1
81,3 57,2 41,13 105,2 81,2 57,2 41,12 105,2 81,3 57,1 41,11 105,1 81,18 57,2 81,4 57,3 81,3 57,4
41,1 81,3 57,3 41,3 81,1 57,1 81,1 57,3 41,4 81,1 57,1 81,1 57,3 41,5 81,1 57,5 41,6 81,1 57,4 41,8
81,1 57,4 41,9 81,1 57,4 41,10 81,1 57,4 41,11 81,1 57,4 41,12 81,1 57,4 41,13 81,1 57,4 41,14 81,1
57,4 41,15 81,1 57,4 41,16 81,2 57,3 41,17 81,2 57,3 41,18 81,2 57,3 41,19 81,3 57,2 41,20 81,3 57,2
41,21 81,3 57,2 41,20 81,3 57,2 41,19 81,3 57,2 41,18 81,4 57,1 41,17 81,4 57,2 41,15 105,1 81,3
57,2 41,14 105,1 81,3 57,2 41,14 105,1 81,3 57,2 41,13 105,2 81,3 57,1 41,12 105,2 81,18 57,1 81,4
57,3 81,4 57,3 41,1 81,4 57,3 41,2 81,3 57,3 41,4 81,3 57,3 41,5 81,1 57,1 81,1 57,3 41,6 81,1 57,1
81,1 57,3 41,7 81,1 57,4 41,9 81,1 57,4 41,10 81,1 57,4 41,11 81,1 57,4 41,12 81,1 57,4 41,13 81,2
57,3 41,14 81,2 57,3 41,15 81,2 57,3 41,16 81,3 57,2 41,17 81,3 57,2 41,18 81,3 57,2 41,19 81,3 57,2
41,20 81,3 57,2 41,21 81,3 57,2 41,21 81,3 57,2 41,19 81,4 57,2 41,17 81,4 57,2 41,16 81,4 57,2
41,16 105,1 81,3 57,2 41,15 105,1 81,3 57,2 41,14 105,1 81,4 57,1 41,13 105,3 81,2 105,1 81,14 57,1
81,5 57,2 81,4 57,3 41,1 81,4 57,3 41,2 81,4 57,3 41,3 81,3 57,3 41,5 81,3 57,3 41,6 81,3 57,3 41,7
81,3 57,3 41,8 81,3 57,3 41,9 81,3 57,3 41,10 81,3 57,2 41,12 81,3 57,2 41,13 81,3 57,2 41,14 81,3
57,2 41,15 81,3 57,2 41,16 81,3 57,2 41,17 81,3 57,2 41,18 81,3 57,2 41,19 81,3 57,2 41,20 81,3 57,2
41,21 81,3 57,3 41,20 81,4 57,2 41,19 81,4 57,2 41,18 81,4 57,2 41,17 81,4 57,2 41,16 105,1 81,3
57,2 41,15 105,1 81,4 57,1 41,14 105,3 81,2 105,1 81,14 57,1 81,5 57,2 81,5 57,3 81,4 57,3 41,2 81,4
57,3 41,3 81,4 57,3 41,4 81,3 57,4 41,5 81,3 57,3 41,7 81,3 57,3 41,8 81,3 57,3 41,9 81,3 57,3 41,10
81,3 57,3 41,11 81,3 57,3 41,12 81,3 57,3 41,13 81,3 57,3 41,14 81,3 57,3 41,15 81,3 57,3 41,16 81,3
57,3 41,17 81,3 57,3 41,18 81,3 57,3 41,19 81,3 57,3 41,20 81,4 57,2 41,20 81,4 57,2 41,19 81,4 57,2
41,18 81,4 57,2 41,17 81,4 57,2 41,16 105,1 81,3 57,2 41,15 105,4 81,1 105,1 81,20 57,2 81,5 57,3
81,5 57,3 41,1 81,4 57,3 41,3 81,4 57,3 41,4 81,4 57,3 41,5 81,4 57,3 41,6 81,3 57,3 41,8 81,3 57,3
41,9 81,3 57,3 41,10 81,3 57,3 41,11 81,3 57,3 41,12 81,3 57,3 41,13 81,3 57,3 41,14 81,3 57,3 41,15
81,3 57,3 41,16 81,3 57,3 41,17 81,3 57,3 41,18 81,4 57,2 41,19 81,4 57,2 41,20 81,4 57,2 41,21 81,4
57,2 41,20 81,4 57,2 41,19 81,4 57,2 41,18 105,1 81,3 57,2 41,17 105,4 81,1 105,1 81,21 57,1 81,5
57,3 81,5 57,3 41,1 81,5 57,3 41,2 81,4 57,3 41,4 81,4 57,3 41,5 81,4 57,3 41,6 81,4 57,3 41,7 81,4
57,3 41,8 81,3 57,3 41,10 81,3 57,3 41,11 81,3 57,3 41,12 81,3 57,3 41,13 81,3 57,3 41,14 81,3 57,3
41,15 81,3 57,3 41,16 81,4 57,2 41,17 81,4 57,2 41,18 81,4 57,2 41,19 81,4 57,2 41,20 81,4 57,2
41,21 81,4 57,2 41,20 81,4 57,2 41,19 81,4 57,3 41,17 105,6 81,2 105,1 81,18 57,1 81,6 57,2 81,5
57,3 41,1 81,5 57,3 41,2 81,5 57,3 41,3 81,4 57,3 41,5 81,4 57,3 41,6 81,4 57,3 41,7 81,4 57,3 41,8
81,4 57,3 41,9 81,4 57,3 41,10 81,4 57,3 41,11 81,4 57,2 41,13 81,4 57,2 41,14 81,4 57,2 41,15 81,4
57,2 41,16 81,4 57,2 41,17 81,4 57,2 41,18 81,4 57,2 41,19 81,4 57,2 41,20 81,4 57,3 41,20 81,4 57,3
41,19 81,4 57,3 41,18 81,5 57,2 41,17 105,7 81,1 105,1 81,18 57,1 81,6 57,2 81,6 57,3 81,5 57,3 41,2
81,5 57,3 41,3 81,5 57,3 41,4 81,4 57,4 41,5 81,4 57,3 41,7 81,4 57,3 41,8 81,4 57,3 41,9 81,4 57,3
41,10 81,4 57,3 41,11 81,4 57,3 41,12 81,4 57,3 41,13 81,4 57,3 41,14 81,4 57,3 41,15 81,4 57,3
41,16 81,4 57,3 41,17 81,4 57,3 41,18 81,4 57,3 41,19 81,4 57,3 41,20 81,5 57,2 41,20 81,5 57,2
41,19 105,7 81,1 105,1 81,25 57,2 81,6 57,3 81,5 57,4 41,1 81,5 57,3 41,3 81,5 57,3 41,4 81,5 57,3
41,5 81,5 57,3 41,6 81,4 57,3 41,8 81,4 57,3 41,9 81,4 57,3 41,10 81,4 57,3 41,11 81,4 57,3 41,12
81,4 57,3 41,13 81,4 57,3 41,14 81,4 57,3 41,15 81,4 57,3 41,16 81,4 57,3 41,17 81,4 57,3 41,18 81,4
57,3 41,19 81,5 57,2 41,20 81,5 57,2 41,20 105,9 81,3 105,1 81,21 57,2 81,6 57,3 81,6 57,3 41,1 81,5
57,4 41,2 81,5 57,3 41,4 81,5 57,3 41,5 81,5 57,3 41,6 81,5 57,3 41,7 81,5 57,3 41,8 81,4 57,3 41,10
81,4 57,3 41,11 81,4 57,3 41,12 81,4 57,3 41,13 81,4 57,3 41,14 81,4 57,3 41,15 81,4 57,3 41,16 81,4
57,3 41,17 81,5 57,2 41,18 81,5 57,2 41,19 81,5 57,2 41,20 105,11 81,1 105,1 81,22 57,1 81,6 57,3
81,6 57,3 41,1 81,6 57,3 41,2 81,5 57,4 41,3 81,5 57,3 41,5 81,5 57,3 41,6 81,5 57,3 41,7 81,5 57,3
41,8 81,5 57,3 41,9 81,5 57,3 41,10 81,5 57,3 41,11 81,5 57,2 41,13 81,5 57,2 41,14 81,5 57,2 41,15
81,5 57,2 41,16 81,5 57,2 41,17 81,5 57,2 41,18 81,5 57,2 41,19 81,5 57,2 41,20 105,11 81,1 105,1
81,22 57,1 81,7 57,2 81,6 57,4 81,6 57,3 41,2 81,6 57,3 41,3 81,6 57,3 41,4 81,5 57,3 41,6 81,5 57,3
41,7 81,5 57,3 41,8 81,5 57,3 41,9 81,5 57,3 41,10 81,5 57,3 41,11 81,5 57,3 41,12 81,5 57,3 41,13
81,5 57,3 41,14 81,5 57,3 41,15 81,5 57,3 41,16 81,5 57,3 41,17 81,5 57,3 41,18 105,11 81,1 105,1
81,2 105,1 81,19 57,1 81,7 57,2 81,7 57,3 81,6 57,3 41,2 81,6 57,3 41,3 81,6 57,3 41,4 81,6 57,3
41,5 81,5 57,4 41,6 81,5 57,3 41,8 81,5 57,3 41,9 81,5 57,3 41,10 81,5 57,3 41,11 81,5 57,3 41,12
81,5 57,3 41,13 81,5 57,3 41,14 81,5 57,3 41,15 81,5 57,3 41,16 81,5 57,3 41,17 105,14 81,1 105,1
81,1 105,1 81,25 57,2 81,7 57,3 81,7 57,3 41,1 81,6 57,3 41,3 81,6 57,3 41,4 81,6 57,3 41,5 81,6
57,3 41,6 81,6 57,3 41,7 81,5 57,4 41,8 81,5 57,3 41,10 81,5 57,3 41,11 81,5 57,3 41,12 81,5 57,3
41,13 81,5 57,3 41,14 81,5 57,3 41,15 81,5 57,3 41,16 105,14 81,1 105,1 81,1 105,1 81,25 57,2 81,7
57,3 81,7 57,3 41,1 81,7 57,3 41,2 81,6 57,4 41,3 81,6 57,3 41,5 81,6 57,3 41,6 81,6 57,3 41,7 81,6
57,3 41,8 81,6 57,3 41,9 81,6 57,3 41,10 81,5 57,3 41,12 81,5 57,3 41,13 81,5 57,3 41,14 81,5 57,3
41,15 81,6 57,2 41,16 105,14 81,1 105,1 81,1 105,1 81,3 105,1 81,22 57,1 81,7 57,3 81,7 57,3 41,1
81,7 57,3 41,2 81,7 57,3 41,3 81,6 57,4 41,4 81,6 57,3 41,6 81,6 57,3 41,7 81,6 57,3 41,8 81,6 57,3
41,9 81,6 57,3 41,10 81,6 57,3 41,11 81,6 57,3 41,12 81,6 57,3 41,13 81,6 57,3 41,14 105,14 81,1
105,3 81,3 105,1 81,1 105,1 81,20 57,1 81,8 57,2 81,7 57,4 81,7 57,3 41,2 81,7 57,3 41,3 81,7 57,3
41,4 81,6 57,4 41,5 81,6 57,3 41,7 81,6 57,3 41,8 81,6 57,3 41,9 81,6 57,3 41,10 81,6 57,3 41,11
81,6 57,3 41,12 81,6 57,3 41,13 105,14 81,1 105,4 81,2 105,1 81,1 105,1 81,4 105,1 81,15 57,1 81,8
57,2 81,8 57,3 81,7 57,4 41,1 81,7 57,3 41,3 81,7 57,3 41,4 81,7 57,3 41,5 81,6 57,4 41,6 81,6 57,4
41,7 81,6 57,3 41,9 81,6 57,3 41,10 81,6 57,3 41,11 81,6 57,3 41,12 81,6 57,3 41,13 105,19 81,2
105,3 81,4 105,1 81,15 57,1 81,8 57,2 81,8 57,3 81,7 57,4 41,1 81,7 57,4 41,2 81,7 57,3 41,4 81,7
57,3 41,5 81,7 57,3 41,6 81,7 57,3 41,7 81,6 57,4 41,8 81,6 57,3 41,10 81,6 57,3 41,11 81,6 57,3
41,12 105,19 81,2 105,3 81,4 105,1 81,1 105,1 81,22 57,2 81,8 57,3 81,8 57,3 41,1 81,7 57,4 41,2
81,7 57,4 41,3 81,7 57,3 41,5 81,7 57,3 41,6 81,7 57,3 41,7 81,7 57,3 41,8 81,7 57,3 41,9 81,7 57,3
41,10 81,6 57,4 41,11 105,19 81,2 105,4 81,3 105,1 81,1 105,1 81,5 105,1 81,17 57,1 81,8 57,3 81,8
57,3 41,1 81,8 57,3 41,2 81,7 57,4 41,3 81,7 57,4 41,4 81,7 57,3 41,6 81,7 57,3 41,7 81,7 57,3 41,8
81,7 57,3 41,9 81,7 57,3 41,10 105,19 81,2 105,4 81,3 105,3 81,5 105,1 81,1 105,1 81,6 105,1 81,8
57,1 81,8 57,3 81,8 57,4 81,8 57,3 41,2 81,8 57,3 41,3 81,7 57,4 41,4 81,7 57,4 41,5 81,7 57,3 41,7
81,7 57,3 41,8 81,7 57,3 41,9 105,20 81,1 105,4 81,3 105,3 81,5 105,1 81,1 105,1 81,6 105,1 81,8
57,1 81,9 57,2 81,8 57,4 81,8 57,4 41,1 81,8 57,3 41,3 81,8 57,3 41,4 81,8 57,3 41,5 81,7 57,4 41,6
81,7 57,4 41,7 81,7 57,3 41,9 105,20 81,1 105,4 81,3 105,4 81,4 105,3 81,6 105,1 81,8 57,1 105,1
81,8 57,2 81,9 57,3 81,8 57,4 41,1 81,8 57,4 41,2 81,8 57,3 41,4 81,8 57,3 41,5 81,8 57,3 41,6 81,7
57,4 41,7 105,20 81,1 105,4 81,3 105,4 81,4 105,3 81,6 105,1 81,1 105,1 81,6 57,1 105,1 81,8 57,2
105,1 81,8 57,3 81,9 57,3 41,1 81,8 57,4 41,2 81,8 57,4 41,3 81,8 57,3 41,5 81,8 57,3 41,6 81,8 57,3
41,7 105,20 81,1 105,5 81,2 105,4 81,4 105,3 81,6 105,3 81,7 105,1 81,8 57,2 105,1 81,8 57,3 105,1
81,8 57,3 41,1 81,9 57,3 41,2 81,8 57,4 41,3 81,8 57,4 41,4 81,8 57,3 41,6 105,20 81,1 105,5 81,2
105,4 81,4 105,4 81,5 105,3 81,7 105,1 81,1 105,1 81,7 57,1 105,1 81,8 57,3 105,1 81,8 57,3 41,1
105,1 81,8 57,3 41,2 81,9 57,3 41,3 81,8 57,4 41,4 81,8 57,4 41,5 105,26 81,2 105,4 81,4 105,4 81,5
105,3 81,7 105,3 81,7 57,1 105,1 81,8 57,3 105,1 81,8 57,4 105,1 81,8 57,3 41,2 105,1 81,8 57,3 41,3
105,1 81,8 57,3 41,4 105,26 81,2 105,4 81,4 105,4 81,5 105,3 81,7 105,3 81,7 57,1 105,1 81,1 105,1
81,7 57,2 105,1 81,8 57,4 105,1 81,8 57,4 41,1 105,1 81,8 57,3 41,3 105,1 81,8 57,3 41,4 105,26 81,2
105,5 81,3 105,4 81,5 105,4 81,6 105,3 81,7 57,1 105,3 81,7 57,2 105,1 81,1 105,1 81,7 57,3 105,1
81,8 57,4 41,1 105,1 81,8 57,4 41,2 105,26 81,2 105,5 81,3 105,4 81,5 105,4 81,6 105,3 81,7 57,1
105,3 81,7 57,2 105,3 81,7 57,3 105,1 81,9 57,3 41,1 105,1 81,8 57,4 41,2 105,27 81,1 105,5 81,3
105,4 81,5 105,4 81,6 105,4 81,7 105,3 81,7 57,2 105,3 81,7 57,3 105,3 81,7 57,3 41,1 105,27 81,1
105,5 81,3 105,5 81,4 105,4 81,6 105,4 81,7 105,3 81,7 57,2 105,3 81,7 57,3 105,3 81,7 57,4 105,27
81,1 105,5 81,3 105,5 81,4 105,4 81,6 105,4 81,7 105,4 81,7 57,1 105,3 81,7 57,3 105,3 81,7 57,4
105,27 81,1 105,5 81,3 105,5 81,4 105,4 81,6 105,4 81,7 105,4 81,7 57,1 105,3 81,8 57,2 105,27 81,1
105,6 81,2 105,5 81,4 105,5 81,5 105,4 81,7 105,4 81,7 57,1 105,4 81,7 57,2 1,14
"""
schedule = prices_to_try()


def sharp(p, m, e, f, free, width, scores, floor):
    # Include the case of at most one positive direction.
    best = max(ordered(p, m, 0)[e], floor)
    s0, s1, s2 = map(max, scores)
    pair = e * weight(p, 2)
    # Base 100 digits from low to high: outgoing numerator,
    # incoming numerator, lower bound on forbidden endpoints.
    rate = 0
    if p == 57:
        rate = boost(e)
    if p == 58:
        rate = boost(f) * 100 + up(e) + 10000 * (f // 2 * 2 if boost(f) > 32 else 0)
    if p == 59:
        rate = up(f) * 100 + 10000 * (f // 4 * 4 if up(f) > 32 else 0)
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
            p,
            m,
            e,
            width + 10 * (p == 58 and not rough and not (f <= 18 and e > 32)),
            a,
            i,
            rate,
            rough,
        )
        val = min(val, charge + c * max(iso, free) - 2 * f * w)
        best = max(best, pair + val)
    return best


# Starting values for maxima, in units of m! times the Sperner bound divided by 10**11.
FLOORS = {
    56: [
        5179316591,
        5133975457,
        5088634322,
        5062449099,
        5035046133,
        4998285256,
        4963985687,
        4932121509,
        4917488084,
        4907174390,
        4898150005,
        4888712736,
        4877042325,
        4867362740,
        4855142976,
        4842835809,
        4831318940,
        4819121448,
        4808072090,
        4797266111,
        4785465281,
        4775868536,
        4763498513,
        4754541808,
        4742213089,
        4731269472,
        4725361402,
        4719453331,
        4713081203,
        4705400711,
        4697720220,
        4690039728,
        4682359237,
        4674678745,
        4666998254,
        4659317762,
        4651637271,
        4643956779,
        4636276287,
        4628595796,
        4620915304,
        4613234813,
        4605554321,
        4597873830,
        4590193338,
        4582512847,
        4574832355,
        4567151863,
        4559471372,
        4551790880,
        4544110389,
        4536429897,
        4528749406,
        4521068914,
        4513388423,
        4505707931,
        4498027439,
        4490346948,
        4482666456,
        4474985965,
        4467305473,
        4459624982,
        4451944490,
        4444263999,
        4436583507,
        4428903016,
        4421222524,
    ],
    57: [
        5179316591,
        5121667974,
        5094626244,
        5067584513,
        5040208686,
        5001782594,
        4964765533,
        4929201339,
        4902221222,
        4887660290,
        4873099358,
        4858538426,
        4843977495,
        4829416563,
        4814855631,
        4800294699,
        4784868232,
        4768853746,
        4748052415,
        4727251084,
        4706449753,
        4685648421,
        4664847090,
        4644045759,
        4623244427,
        4602443096,
        4581641765,
        4560840434,
        4540039102,
        4519237771,
        4498207194,
        4474572848,
        4447531117,
        4420489387,
        4393447656,
        4366405925,
        4339364195,
        4312322464,
        4285280733,
        4258239003,
        4231197272,
        4204155541,
        4177113810,
        4150072080,
        4123030349,
        4095988618,
        4068946888,
        4041905157,
        4014863426,
        3987821696,
        3960779965,
        3933738234,
        3906696504,
        3879654773,
        3852613042,
        3825571312,
        3798529581,
        3771487850,
        3744446120,
        3717404389,
        3690362658,
        3663320928,
        3636279197,
        3609237466,
        3582195736,
        3555154005,
    ],
    58: [
        5179316591,
        5152791615,
        5126266639,
        5099741662,
        5071537890,
        5045012914,
        5016069027,
        4998754911,
        4976386639,
        4958158874,
        4933484452,
        4916317723,
        4890464265,
        4872241648,
        4843144808,
        4823670775,
        4791437892,
        4770769520,
        4736927836,
        4758544587,
        4725253054,
        4701039266,
        4665564208,
        4640046510,
        4602955583,
        4577437885,
        4653704557,
        4627179581,
        4600654605,
        4574129628,
        4545925856,
        4514941819,
        4482708937,
        4450476054,
        4418243172,
        4386010289,
        4353777406,
        4321315014,
        4286396058,
        4251477102,
        4216558146,
        4181639190,
        4146720234,
        4111801277,
        4075372238,
        4036540326,
        4001207868,
        3960916765,
        3920625662,
        3880334559,
        3840043455,
        3799752352,
        3759461249,
        3719170146,
        3678879042,
        3638587939,
        3598296836,
        3558005733,
        3517714630,
        3477423526,
        3437132423,
        3396841320,
        3356550217,
        3316259113,
        3275968010,
    ],
    59: [
        5171553122,
        5147982574,
        5124681523,
        5099709376,
        5081277334,
        5067028757,
        5052528833,
        5037168768,
        5016698288,
        5000150838,
        4982239168,
        4964327498,
        4938521226,
        4918903682,
        4899286139,
        4879597906,
        4849315079,
        4827991663,
        4806668246,
        4783960028,
        4748212174,
        4725182884,
        4702153594,
        4677520242,
        4635726345,
        4610363543,
        4583922506,
        4557481470,
        4509244832,
        4481097922,
        4452951012,
        4423348211,
        4369570325,
        4444060056,
        4411307288,
        4378554520,
        4345801753,
        4313048985,
        4279777680,
        4245303134,
        4209820968,
        4174338803,
        4138856638,
        4103374473,
        4067892308,
        4032146109,
        3991205149,
        3950264189,
        3909323230,
        3868382270,
        3827441310,
        3786500351,
        3745559391,
        4070700470,
        4044922030,
        4021039803,
        3997157577,
        3967239673,
        3943357447,
        3915439867,
        3874246496,
        3833053125,
        3791859754,
        3738928471,
    ],
    60: [
        5049939788,
        5030641820,
        5015044823,
        4999683793,
        4981894763,
        4965821588,
        4951097967,
        4935167399,
        4918750368,
        4905236061,
        4891721753,
        4878207446,
        4864693138,
        4851178831,
        4837664523,
        4824150215,
        4810635908,
        4797121600,
        4781955463,
        4764535191,
        4745229038,
        4725922884,
        4706616731,
        4687310577,
        4668004423,
        4648698270,
        4629392116,
        4610085962,
        4590779809,
        4571473655,
        4552167502,
        4532861348,
        4511337508,
        4491387088,
        4470811267,
        4446892153,
        4421794153,
        4396696153,
        4371598153,
        4346500154,
        4321402154,
        4296304154,
        4271206155,
        4246108155,
        4221010155,
        4195912155,
        4170814156,
        4145716156,
        4120618156,
        4095520157,
        4070422157,
        4045324157,
        4020226157,
        3995128158,
        3970030158,
        3944932158,
        3919834159,
        3894736159,
        3869638159,
        3844540159,
        3819442160,
        3794344160,
        3769246160,
    ],
    61: [
        4974100609,
        4961666582,
        4949232556,
        4936686554,
        4922538305,
        4908741029,
        4893381944,
        4879029114,
        4863186681,
        4847739968,
        4832034433,
        4816108491,
        4800182548,
        4783748320,
        4767822378,
        4751487156,
        4735561214,
        4719635272,
        4702862516,
        4686793723,
        4670856891,
        4654288511,
        4638362568,
        4621453658,
        4605164408,
        4589111591,
        4572100681,
        4555883859,
        4539957917,
        4522849062,
        4506359868,
        4489320697,
        4472670984,
        4456745042,
        4439419192,
        4422713003,
        4406517795,
        4389523664,
        4372360503,
        4356385188,
        4339128433,
        4321399211,
        4304908731,
        4286790829,
        4270919044,
        4252133473,
        4233334775,
        4217490069,
        4198550224,
        4182392927,
        4163616010,
        4146948023,
        4128396173,
        4110290292,
        4092823772,
        4074307537,
        4056371245,
        4039560731,
        4021675671,
        4001926865,
        3986204012,
        3966852473,
    ],
    62: [
        4708514748,
        4725041449,
        4724229090,
        4723416730,
        4722604370,
        4721792010,
        4720979651,
        4720167291,
        4719354931,
        4718542572,
        4717730212,
        4716917852,
        4716105493,
        4715293133,
        4714480773,
        4713668414,
        4712856054,
        4712043694,
        4711231335,
        4710418975,
        4709606615,
        4708794256,
        4707981896,
        4707169536,
        4706357177,
        4705544817,
        4704732457,
        4703920097,
        4703107738,
        4702295378,
        4701483018,
        4700670659,
        4699858299,
        4699045939,
        4698233580,
        4697421220,
        4696608860,
        4695796501,
        4694984141,
        4694171781,
        4693359422,
        4692547062,
        4691734702,
        4690922343,
        4690109983,
        4689297623,
        4688485263,
        4687672904,
        4686860544,
        4684777469,
        4683965110,
        4682129553,
        4681317193,
        4680504833,
        4677218313,
        4676405954,
        4675566369,
        4673147915,
        4672335556,
        4667840320,
        4667027960,
        4666215600,
        4661963622,
        4661151263,
        4660338903,
        4654620248,
        4653807888,
        4649718561,
        4648131557,
        4647319197,
        4640383288,
        4639570929,
        4638758569,
        4632059258,
        4631246898,
        4630434538,
        4622262252,
        4621449892,
        4620637532,
        4613319899,
        4612507540,
        4611695180,
        4602288386,
        4601476027,
        4600663667,
        4591488326,
        4590675966,
        4589863607,
        4579204611,
        4578392251,
        4577579892,
        4567777411,
        4566965051,
        4566152691,
        4554242997,
        4553430637,
        4552618277,
        4540934382,
        4540122022,
        4539309662,
        4526387590,
        4525312684,
        4524500325,
        4515175684,
        4511373496,
        4510561136,
        4503963778,
        4495288360,
        4494476000,
        4492751871,
        4479438648,
        4478626288,
        4477813929,
        4462540148,
        4461258303,
        4460445943,
        4451328241,
        4444766067,
        4443953707,
        4440116335,
        4426107989,
        4425295629,
    ],
}


@cache
def general(p, f=0):
    # Only a vertex incident to neither graph needs general recursion.
    # At each transfer the child retains just the current pair graph.
    m = N - p
    if m <= 2:
        return 0
    if f and not 56 <= p <= 62:
        return general(p)
    width = (5 if p == 62 else 3) if f else 1
    best = 0
    if 56 <= p <= 62 and f < len(FLOORS[p]):
        best = FLOORS[p][f] * comb(N, 60) * factorial(m) // 10**11
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e if p <= 60 else e + f)
        scores = [[adjmax(p, m, g, j) if g or j else free for j in range(width)] for g in range(3)]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 55 <= p <= 62 and e >= 3:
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
    assert tuple(TRANSFER) == tuple(range(55, 61))
    assert all(0 < x <= 32 for x in TRANSFER.values())
    assert all(32 <= boost(e) <= 64 and 27 <= up(e) <= 48 for e in range(N + 1))
    for p in TRANSFER:
        assert all(weight(p + 2, s) % 32 == 0 for s in range(2, N - p - 2))
    endpoints()
    # Compute each retained layer once. Release its auxiliary tables before
    # entering the next layer. No general child returns to a smaller depth.
    for p in reversed(range(56, 63)):
        top = N - p if p < 62 else 2 * (N - p)
        for f in range(top + 1):
            general(p, f)
            if p in (58, 59) and f in (8, 16, 24, 32):
                ranked.cache_clear()
                charge_at.cache_clear()
        for fn in (by_degree, ranked, charge_at, limited, score_grid):
            fn.cache_clear()
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )

    assert next(schedule, None) is None

    assert (
        22844577888984600 * total
        == 226754168765301310306367116006940652495950557405319 * factorial(N)
    )
    assert cases == (
        9925951351223680732601167857377463,
        3230482509092494802949289373708065,
        1867992837330539352781179095560796,
    )
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo == 1632877368235068113352 <= hi
    assert lo**24 > 15120**N
    sperner = comb(N, 60)
    assert sperner == 191645966716130525165099506263706416
    assert 51793165915 * sperner < 10**12 * hi < 51793165916 * sperner
    assert 250 * hi < 13 * sperner
    print(json.dumps({"interval": [str(lo), str(hi)]}))
