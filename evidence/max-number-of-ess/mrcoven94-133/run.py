"""Exact finite ESS bounds for 130 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd

comb = cache(comb)

N = 130
BITS = (1, 2, 4, 8, 16)
L = 10**15
R = 10**20
ROWS = range(5)
PAIRS = tuple(combinations(ROWS, 2))

GAME57 = (
    (3, 3, 3, 3, 3),
    (7, 13, 14, 14, 19, 21, 22, 22, 25, 25, 25, 25, 26, 26, 26, 39, 45, 46, 53),
    (-235000, -585000, -960000, 890000, 890000),
    {
        7: ((99370000, 93331667, 100000000), (100000000, 100000000, 100000000)),
        13: ((81431667, 84721667, 85446667), (100000000, 94580000, 90778333)),
        14: ((74971667, 80521667, 79046667), (76838333, 100000000, 87238333)),
        19: ((78271667, 80171667, 80521667), (100000000, 75828333, 86228333)),
        21: ((78871667, 81521667, 82246667), (100000000, 97140000, 87578333)),
        22: ((74971667, 80521667, 79046667), (76838333, 100000000, 87238333)),
        25: ((71521667, 71521667, 69346667), (100000000, 77578333, 77578333)),
        26: ((70121667, 70121667, 69346667), (100000000, 100000000, 100000000)),
        39: ((84470000, 77403333, 62585000), (100000000, 71926667, 98608333)),
        45: ((78871667, 81521667, 82246667), (100000000, 97140000, 87578333)),
        46: ((79371667, 91668333, 94126667), (35733333, 63295000, 100000000)),
        53: ((81431667, 84721667, 85446667), (100000000, 94580000, 90778333)),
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
        A = [[sum(full[i][j] for i in g for j in h) * (9 // (len(g) * len(h)))
              for h in groups] for g in groups]
        z, det = stationary(A, range(len(groups)))
        active = [0] * n
        for val, group in zip(z, groups):
            u = [DATA[COLUMNS[keep[i] // 5]][1][keep[i] % 5] for i in group]
            for i, shift in zip(group, u):
                active[i] = (3 // len(group)) * (
                    M * val + det * (len(group) * shift - sum(u))
                )
        z = active
        assert sum(z) == 3 * M * det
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
        assert w == 19 and all(c > 0 and (c % 32).bit_count() == 3 for c in COLUMNS)
        assert len(Q) == 5 and sum(Q) == w - 4 and set(Q) == {3} and L % 5 == 0
        assert len(D) == 5 and sum(D) == 0 and sum(TARGET) == w * L
        for q, t in zip(Q, TARGET):
            assert abs(5 * t - (5 * q + 4) * L) * 20000 <= (5 * w) * L
            assert (q + 1) * 5 * (20000 - w) > (5 * q + 4) * 20000 + 10 * w
        assert 2 * 26 * (5 * w) < 20000 <= R
        assert M % (w * L) == 0 and M >= 43 * L * R**2
        assert M > 42 * L * 25 * 26 and 20 * 26 * w * L < R
        keep = [i for i in range(5 * w) if COLUMNS[i // 5] & BITS[i % 5]]
        A = matrix(keep)
        assert len(A) == order and A == tuple(zip(*A))
        assert all(type(x) is int for row in A for x in row)
        table = singleton_table()
        assert sum(copies for copies, _ in table.values()) == comb(w, 4)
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
        assert trees == 125
        assert (classes, len(table)) == (15610, 744)
        assert counts == [97690, 4643, 59, 0, 0]
        assert totals == [10167803988, 458232840, 5584868, 0, 0]
        assert sum(totals) == 10631621696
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
                a = poly(tuple(left[:7]))
                b = poly(tuple(left[7:]))
                ways = sum(v * b.get(target - k, 0) for k, v in a.items())
                assert ways > 0
                table[key] = [0, ways]
            table[key][0] += 1
        poly.cache_clear()
        return table

    return certify()


def four(allowed):
    w = len(allowed)
    M4 = 16000000
    assert w in (7, 15) and M4 >= 2000**2 and (w + 4) * (4 * w) < 2000
    q = (w - 3) // 4
    assert 4 * q + 3 == w
    assert (q + 1) * (2000 - w) * 4 > (2000 + 4) * w
    grid = range(4 * w)
    bits = BITS[:4]
    full = tuple(
        tuple(int(i == j) - M4 * ((i % 4 == j % 4) + (i // 4 == j // 4))
              for j in grid)
        for i in grid
    )
    keep = [i for i in grid if allowed[i // 4] & bits[i % 4]]
    A = tuple(tuple(full[i][j] for j in keep) for i in keep)
    reps, counts = [], []
    for tree in combinations([u | v for u, v in combinations(bits, 2)], 3):
        reached = 1
        for _ in tree:
            for edge in tree:
                if reached & edge:
                    reached |= edge
        if reached != 15:
            continue
        masks = bits + tree

        @cache
        def place(left):
            c = w - sum(left)
            if c == w:
                return 1, ()
            total = 0
            witness = ()
            for i, m in enumerate(masks):
                if left[i] and allowed[c] & m == m:
                    count, rest = place(left[:i] + (left[i] - 1,) + left[i + 1:])
                    if count:
                        total += count
                        witness = (m,) + rest
            return total, witness

        ways, labels = place((q,) * 4 + (1,) * 3)
        place.cache_clear()
        assert ways > 0 and len(labels) == w
        counts.append(ways)
        s = [i for i in grid if labels[i // 4] & bits[i % 4]]
        assert len(s) == w + 3 and set(s) <= set(keep)
        z, det = stationary(full, s)
        assert sum(z) == det and all((x > 0) == (i in s) for i, x in enumerate(z))
        pay = [sum(row[j] * z[j] for j in s) for row in full]
        level = pay[s[0]]
        assert level < 0 and all(v == level if z[i] else v < level for i, v in enumerate(pay))
        reps.append(primitive([z[i] for i in keep], -level))
    assert len(reps) == 16
    if w == 15:
        assert sorted(counts) == [4094208] * 3 + [4515264] * 6 + [5192640] * 6 + [5613696]
    else:
        assert counts == [factorial(7)] * 16
    return A, reps, sum(counts)


def lower():
    x, xs, a = four((14,) * 4 + (13,) * 4 + (11,) * 4 + (7,) * 3)
    y, ys, b = block(57, *GAME57)
    z, zs, c = four((15,) * 7)
    A = (tuple(row + (0,) * 85 for row in x)
         + tuple((0,) * 45 + row + (0,) * 28 for row in y)
         + tuple((0,) * 102 + row for row in z))
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(v) is int and v <= 0 for row in A for v in row)
    assert all(A[i][i] < 0 for i in range(N))
    assert (len(xs), len(ys), len(zs)) == (16, 125, 16)
    assert a == 76143744 and b == 10167803988 and c == 80640

    # Include every row tree from each block among the 125 full checks.
    for i, (y, v) in enumerate(ys):
        x, u = xs[i % 16]
        z, w = zs[(i + i // 16) % 16]
        vec = [v * w * t for t in x] + [u * w * t for t in y] + [u * v * t for t in z]
        active = [j for j, t in enumerate(vec) if t]
        assert min(vec) == 0 and len(active) == 51
        level = -u * v * w
        for t, row in zip(vec, A):
            pay = sum(row[j] * vec[j] for j in active if row[j])
            assert pay == level if t else pay < level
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
                # For each subset size the balanced partition uses the fewest occurrences.
                a = r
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
        # Deduct unused pairs, including destroyed pairs for five or more slots.
        loss = saving(h, k) * cost.get(2, 0)
        extra = max(weight(p, 3), extra - excess - loss)
    return extra


@cache
def ordered(p, m, b):
    if m < 2 or p >= N - 2:
        return (0,)
    counts = range(min(m - int(b > 0), comb(m, 2)) + 1)
    pair = weight(p, 2)
    if 56 <= p <= 71:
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
TRANSFER = {60: 8, 61: 26, 62: 32, 63: 32, 64: 16, 65: 12}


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
    if a and p in (62, 63):
        a = (rate % 100) or 64
    b = TRANSFER.get(p - 1, 0) if j else 0
    if p not in TRANSFER and not b:
        return x
    h = max(0, k + g - 2)
    n = N - p - 1 - g - j
    cap = n - h
    if p in (62, 63, 64, 65) and c < 39 and g and leaves <= 2 and cap >= 7:
        # A forbidden edge absent from the exchange list has both
        # endpoints among participants. With no leaves each exception
        # adds at most one nonisolate to the partner pool.
        touched = 2 * h
        if not leaves and units < 9:
            touched = min(touched, max(0, k + units + g - 2 - c))
        lost = max(0, N - p - c - leaves // 2 - 2 * (g + j) - touched)
        assert x == k * weight(p + 1, 2) + occurrences(p + 1, n, h)
        x = max(k * weight(p + 1, 2) + weight(p + 1, 3), x - lost * prices(p + 1, cap)[0][2])
    if p in (62, 63, 64, 65) and g == 2 and units == 1 and leaves <= 4:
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
    if p in (62, 63, 64) and a and c < 70 and 6 <= units <= 8 and y:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if path and 0 < c <= 19 and p in (62, 63, 64, 65):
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
    if p in (62, 63, 64, 65) and a and 1 <= units <= 8 and c < 70 and y:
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
    if p == 63 and 1 <= c <= 7 and y and g and j == 0:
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
    if p == 63 and not j and c <= 14 and not skip:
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
    if p == 64 and j:
        b = rate // 100 or 25
    if p in (63, 64) and j and rate // 100 > 32:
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
    if g == 1 and p in (62, 63, 64, 65) and not leaves:
        return [0] * (N - p + 3)
    if j and p == 63 and limit <= 14 and rate % 10000 // 100 == 64:
        assert rate % 100 <= 32
        return [0] * (N - p + 3)
    if j and p in (63, 64) and rate % 10000 // 100 > 32:
        # No positive score if even the full bonus is canceled.
        if (rate % 100 if p == 63 else TRANSFER[p]) <= rate % 10000 // 100 - 32:
            return [0] * (N - p + 3)
    if j and limit >= 100 and rate % 10000 // 100 != 64:
        return by_degree(p, g, j, limit - 100, rate, leaves)
    if not j and p in (63, 64) and rate // 10000 == 0 and rate >= 100:
        return by_degree(p, g, j, limit, rate % 100, leaves)
    if j and rate >= 10000:
        return by_degree(p, g, j, limit, rate % 10000, leaves)

    skip = limit >= 100
    if skip:
        limit -= 100
    f, rate = divmod(rate, 10000)
    grid = score_grid(p, g, limit, rate % 100, leaves, skip) if not j and p in (63, 64) else None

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
    if p == 64 and j and not limit and rate // 100 >= 32:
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
    t = 3 * z // 2 if a == 0 and p == 62 else z if a == 0 else (42 if p == 63 else 39) * z // 50
    limit = m - e - a // 2 if p in TRANSFER else 70
    flag = min(6, a) if p in (62, 63, 64, 65) else 0
    if p == 65 and a:
        flag = 6
    # Share one upper estimate for all c >= 55 at transfer depths.
    if p in (60, 61):
        limit = 70
    if 55 <= limit < 70:
        limit = m - 2
        flag = 0 if not flag else 6
    if p == 63 and width >= 10 and limit <= 14:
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
    if p in (62, 63, 64, 65) and 2 <= a <= e // 2:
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


# Price choices with run lengths. Each choice supplies an independent bound.
PLAN = """
1,10423 17,1 1,342 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,334 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,331
17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,329 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1
1,2 17,1 1,323 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,2 17,1 1,317 17,1
1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,2 17,1 1,317 17,1 1,4 17,1 1,4
17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,2 17,1 1,316 17,1 1,4 17,1 1,4 17,1 1,4 17,1
1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,2 17,1 1,310 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3
17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,311 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1
1,3 17,1 1,2 17,1 1,306 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3
17,1 1,2 17,1 1,306 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1
1,308 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,308 17,1
1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,303 17,1 1,5 17,1 1,5 17,1 1,5
17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,304 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,5 17,1
1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,304 17,1 1,6 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4
17,1 1,4 17,1 1,305 17,1 1,6 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 33,1 1,4 17,1 1,4 17,1 1,298
17,1 1,6 17,1 1,6 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 33,1 1,4 17,1 1,4 17,1 1,299 17,1 1,6 17,1
1,6 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 33,1 1,4 17,1 1,301 17,1 1,6 17,1 1,6 17,1 1,5 17,1 1,5
17,1 1,5 17,1 1,4 33,1 1,4 17,1 1,302 17,1 1,6 17,1 1,6 17,1 1,5 17,1 1,5 33,1 1,5 33,1 1,4 33,1
1,296 17,1 1,6 17,1 1,6 17,1 1,6 17,1 1,5 17,1 1,5 33,1 1,5 33,1 1,4 33,1 1,297 17,1 1,6 17,1
1,6 17,1 1,6 17,1 1,5 33,1 1,5 33,1 1,5 33,1 1,5 33,1 17,1 1,297 17,1 1,7 17,1 1,6 17,1 1,6 17,1
1,6 33,1 1,5 33,1 1,5 33,1 17,1 1,290 17,1 1,7 17,1 1,7 17,1 1,6 17,1 1,6 33,1 1,6 33,1 1,5 33,1
17,1 1,4 33,1 17,1 1,292 17,1 1,7 17,1 1,7 17,1 1,6 17,1 1,6 33,1 1,6 33,1 17,1 1,4 33,1 17,1
1,4 33,1 17,1 1,293 17,1 1,7 17,1 1,7 17,1 1,6 33,1 1,6 49,1 17,1 1,5 33,1 17,1 1,4 33,1 17,1
1,287 17,1 1,7 17,1 1,7 17,1 1,7 17,1 1,6 33,1 17,1 1,5 49,1 17,1 1,5 33,1 17,1 1,4 33,1 17,1
1,288 17,1 1,7 17,1 1,7 17,1 1,7 33,1 1,6 33,1 17,1 1,5 49,1 17,1 1,5 33,1 17,1 1,5 33,1 17,1
1,279 17,1 1,8 17,1 1,8 17,1 1,7 17,1 1,7 33,1 17,1 1,6 33,1 17,1 1,5 49,1 17,1 1,5 33,1 17,1
1,282 17,1 1,8 17,1 1,8 17,1 1,7 33,1 17,1 1,6 65,1 17,1 1,6 49,1 17,1 1,5 49,1 17,1 1,5 49,1
17,1 1,283 17,1 1,8 17,1 1,8 17,1 1,7 33,1 17,1 1,6 49,1 17,1 1,6 49,1 17,1 1,5 49,1 17,1 1,276
17,1 1,8 17,1 1,8 17,1 1,8 33,1 17,1 1,6 65,1 17,1 1,6 65,1 17,1 1,6 49,1 17,1 1,6 49,1 17,1
1,276 17,1 1,8 17,1 1,8 17,1 1,8 33,1 17,1 1,7 49,1 17,1 1,6 49,1 17,1 1,6 49,1 17,1 1,6 49,1
17,1 1,268 17,1 1,9 17,1 1,9 17,1 1,8 33,1 17,1 1,7 81,1 17,1 1,7 65,1 17,1 1,6 65,1 17,1 1,6
49,1 17,1 1,270 17,1 1,9 17,1 1,9 17,2 1,7 33,1 17,1 1,7 65,1 17,1 1,7 65,1 17,1 1,6 49,1 17,1
1,6 49,1 17,1 1,271 17,1 1,9 17,1 1,9 33,1 17,1 1,7 65,1 17,1 1,7 65,1 17,1 1,7 65,1 17,1 1,7
65,1 17,1 1,6 49,1 17,2 1,260 17,1 1,10 17,1 1,9 17,2 1,8 33,1 17,1 1,8 49,1 17,1 1,7 65,1 17,1
1,7 49,1 17,1 1,7 49,1 17,1 1,264 17,1 1,10 17,1 1,9 33,1 17,1 1,8 97,1 17,1 1,8 65,1 17,1 1,7
65,1 17,1 1,7 65,1 17,2 1,6 65,1 33,1 17,1 1,253 17,1 1,10 17,1 1,10 17,2 1,8 33,1 17,1 1,8 65,1
17,1 1,8 65,1 17,1 1,7 65,1 17,1 1,7 65,1 17,2 1,6 65,1 33,1 17,1 1,255 17,1 1,10 17,2 1,9 33,1
17,1 1,9 97,1 17,1 1,8 81,1 17,1 1,8 65,1 17,2 1,7 65,1 33,1 17,1 1,6 65,1 33,1 17,1 1,6 65,1
33,1 17,1 1,245 17,1 1,11 17,1 1,10 17,2 1,9 33,1 17,1 1,9 65,1 17,1 1,8 65,1 17,1 1,8 65,1 17,2
1,7 65,1 33,1 17,1 1,6 65,1 33,1 17,1 1,246 17,1 1,11 17,2 1,10 33,1 17,1 1,9 113,1 17,1 1,9
81,1 17,1 1,9 81,1 17,2 1,7 65,1 33,1 17,1 1,7 65,1 33,1 17,1 1,7 65,1 33,1 17,1 1,247 17,1 1,11
17,2 1,10 33,1 17,1 1,9 81,1 17,1 1,9 81,1 17,2 1,8 81,1 33,1 17,1 1,7 65,1 33,1 17,1 1,7 65,1
33,1 17,1 1,7 65,1 33,1 17,1 1,237 17,1 1,11 17,2 1,10 33,1 17,1 1,10 113,1 17,1 1,9 81,1 17,2
1,8 81,1 33,1 17,1 1,8 81,1 33,1 17,1 1,7 65,1 49,1 17,1 1,7 65,1 49,1 17,1 1,238 17,1 1,11 17,2
1,10 33,1 17,1 1,10 81,1 17,1 1,9 81,1 17,2 1,8 81,1 33,1 17,1 1,8 81,1 33,1 17,1 1,8 65,1 49,1
17,1 1,7 65,1 49,1 17,1 1,227 17,1 1,12 17,2 1,11 33,1 17,1 1,10 129,1 17,1 1,10 97,1 17,2 1,9
81,1 33,1 17,1 1,8 81,1 49,1 17,1 1,8 81,1 49,1 17,1 1,8 81,1 49,1 17,1 1,7 81,1 49,1 17,1 1,227
17,1 1,12 17,2 1,11 33,1 17,1 1,10 81,1 17,1 1,10 81,1 33,1 17,1 1,9 81,1 33,1 17,1 1,8 81,1
49,1 17,1 1,8 81,1 49,1 17,1 1,8 65,1 49,1 17,1 1,217 17,1 1,13 17,2 1,11 33,1 17,1 1,11 129,1
17,1 1,11 97,1 33,1 17,1 1,9 97,1 49,1 17,1 1,9 81,1 65,1 17,1 1,9 81,1 65,1 17,1 1,8 81,1 65,1
17,1 1,8 81,1 65,1 33,1 17,1 1,216 17,1 1,13 17,2 1,11 33,1 17,1 1,11 81,1 17,2 1,10 81,1 33,1
17,1 1,9 81,1 49,1 17,1 1,9 81,1 49,1 17,1 1,9 81,1 65,1 17,1 1,8 81,1 65,1 17,2 1,7 81,1 65,1
33,1 17,1 1,204 17,1 1,13 17,2 1,12 33,1 17,1 1,12 145,1 17,2 1,10 113,1 49,1 17,1 1,10 97,1
65,1 17,1 1,10 97,1 65,1 17,1 1,9 97,1 65,1 17,1 1,9 81,1 65,1 33,1 17,1 1,8 81,1 65,1 33,1 17,1
1,7 81,1 65,1 33,1 17,1 1,204 17,1 1,13 17,2 1,12 33,1 17,1 1,12 97,1 17,2 1,10 97,1 49,1 17,1
1,10 97,1 65,1 17,1 1,10 81,1 65,1 17,1 1,9 81,1 65,1 17,2 1,8 81,1 65,1 33,1 17,1 1,8 81,1 65,1
33,1 17,1 1,190 17,1 1,14 17,2 1,13 33,1 17,1 1,12 145,1 17,2 1,11 113,1 65,1 17,1 1,11 97,1
81,1 17,1 1,10 97,1 81,1 17,1 1,10 97,1 81,1 33,1 17,1 1,9 97,1 81,1 33,1 17,1 1,8 81,1 65,1
33,1 17,1 1,8 81,1 65,1 49,1 17,1 1,191 17,1 1,14 17,2 1,13 33,1 17,1 1,12 97,1 17,2 1,11 97,1
49,1 17,1 1,11 97,1 65,1 17,1 1,10 97,1 65,1 17,1 1,10 81,1 65,1 33,1 17,1 1,9 81,1 65,1 33,1
17,1 1,8 81,1 65,1 33,1 17,1 1,8 81,1 65,1 49,1 17,1 1,176 17,1 1,15 17,2 1,13 33,1 17,1 1,13
177,1 17,2 1,12 113,2 17,1 1,11 113,1 97,1 17,1 1,11 97,1 81,1 17,1 1,11 97,1 81,1 33,1 17,1 1,9
97,1 81,1 49,1 17,1 1,9 97,1 81,1 49,1 17,1 1,9 81,2 49,1 17,1 1,176 17,1 1,15 17,2 1,13 33,1
17,1 1,13 113,1 33,1 17,1 1,12 97,1 81,1 17,1 1,11 97,1 81,1 17,1 1,11 97,1 81,1 33,1 17,1 1,10
97,1 81,1 33,1 17,1 1,9 97,1 81,1 49,1 17,1 1,9 81,2 49,1 17,1 1,9 81,2 49,1 17,1 1,161 17,1
1,15 17,2 1,14 33,1 17,1 1,14 161,1 33,1 17,1 1,12 129,1 145,1 17,1 1,12 113,2 17,1 1,12 113,1
97,1 33,1 17,1 1,10 97,2 49,1 17,1 1,10 97,1 81,1 49,1 17,1 1,10 97,1 81,1 65,1 17,1 1,9 97,1
81,1 65,1 17,1 1,9 97,1 81,1 65,1 17,2 1,161 17,1 1,15 17,2 1,14 33,1 17,2 1,13 97,1 33,1 17,1
1,12 97,2 17,1 1,12 97,2 17,1 1,12 97,1 81,1 33,1 17,1 1,10 97,1 81,1 49,1 17,1 1,10 97,1 81,1
49,1 17,1 1,10 97,1 81,1 49,1 17,1 1,9 97,1 81,1 49,1 17,2 1,8 81,2 65,1 33,1 17,1 1,144 17,1
1,16 17,2 1,15 17,2 1,14 145,1 33,1 17,1 1,13 113,1 145,1 17,1 1,13 113,2 17,1 1,12 113,1 97,1
33,1 17,1 1,11 97,2 49,1 17,1 1,11 97,2 65,1 17,1 1,10 97,2 65,1 17,1 1,10 97,1 81,1 65,1 17,2
1,9 97,1 81,1 65,1 33,1 17,1 1,144 17,1 1,16 17,2 1,15 17,3 1,13 97,1 33,1 17,1 1,13 97,2 17,1
1,13 97,2 17,1 1,12 97,2 33,1 17,1 1,11 97,2 49,1 17,1 1,11 97,1 81,1 65,1 17,1 1,10 97,1 81,1
65,1 17,1 1,10 97,1 81,1 65,1 17,2 1,9 97,1 81,1 65,1 33,1 17,1 1,145 17,2 1,15 17,2 1,15 113,1
33,1 17,1 1,14 113,1 161,1 17,1 1,13 113,2 17,1 1,13 113,2 33,1 17,1 1,12 113,1 97,1 65,1 17,1
1,11 97,2 65,1 17,1 1,11 97,2 65,1 17,2 1,10 97,2 65,1 33,1 17,1 1,9 97,1 81,1 65,1 33,1 17,1
1,9 97,1 81,1 65,1 33,1 17,1 1,129 17,1 1,15 17,2 1,15 17,3 1,14 81,1 33,1 17,1 1,14 97,2 17,1
1,13 97,2 17,2 1,12 97,2 33,1 17,1 1,12 97,2 49,1 17,1 1,11 97,2 65,1 17,1 1,11 97,2 65,1 17,2
1,10 97,1 81,1 65,1 33,1 17,1 1,9 97,1 81,1 65,1 33,1 17,1 1,129 17,2 1,14 17,2 1,15 113,1 33,1
17,1 1,14 113,1 161,1 17,1 1,14 113,1 129,1 17,1 1,14 113,2 49,1 17,1 1,12 113,2 65,1 17,1 1,12
97,2 65,1 17,1 1,12 97,2 81,1 17,2 1,10 97,2 81,1 33,1 17,1 1,10 97,2 81,1 33,1 17,1 1,10 97,2
81,1 49,1 17,1 1,129 17,2 1,14 17,3 1,14 81,1 33,1 17,1 1,14 97,2 17,1 1,14 97,2 17,2 1,13 97,2
49,1 17,1 1,12 97,2 65,1 17,1 1,12 97,2 65,1 17,1 1,12 97,2 65,1 17,2 1,10 97,2 65,1 33,1 17,1
1,10 97,2 65,1 33,1 17,1 1,10 97,1 81,1 65,1 49,1 17,1 1,115 17,2 1,13 17,2 1,14 81,1 33,1 17,1
1,14 113,1 177,1 17,1 1,15 113,1 129,1 17,2 1,13 113,2 65,1 17,1 1,13 113,2 81,1 17,1 1,13 113,2
81,1 17,1 1,12 113,1 97,1 81,1 33,1 17,1 1,11 97,2 81,1 33,1 17,1 1,11 97,2 81,1 49,1 17,1 1,10
97,2 81,1 49,1 17,1 1,10 97,2 81,1 49,1 17,2 1,114 17,2 1,13 17,3 1,13 65,1 33,1 17,1 1,14 97,1
113,1 17,1 1,15 97,1 113,1 33,1 17,1 1,13 97,2 49,1 17,1 1,13 97,2 65,1 17,1 1,13 97,2 65,1 17,2
1,12 97,2 81,1 33,1 17,1 1,11 97,2 81,1 33,1 17,1 1,11 97,2 81,1 49,1 17,1 1,11 97,2 81,1 49,1
17,1 1,101 17,2 1,12 17,3 1,12 65,1 33,1 17,1 1,13 97,1 177,1 17,1 1,14 113,1 129,1 33,1 17,1
1,14 113,2 65,1 17,1 1,14 113,2 81,1 17,1 1,13 113,2 81,1 17,2 1,12 113,2 81,1 33,1 17,1 1,12
113,1 97,1 81,1 49,1 17,1 1,12 97,2 81,1 49,1 17,1 1,11 97,2 81,1 49,1 17,2 1,10 97,2 81,1 49,1
33,1 17,1 1,101 17,2 1,12 17,3 1,12 49,1 33,1 17,1 1,13 81,1 113,1 17,1 1,14 97,1 113,1 33,1
17,1 1,14 97,1 113,1 65,1 17,1 1,14 97,1 113,1 81,1 17,1 1,14 97,2 81,1 17,2 1,12 97,2 81,1 33,1
17,1 1,12 97,2 81,1 49,1 17,1 1,12 97,2 81,1 49,1 17,1 1,11 97,2 81,1 49,1 17,2 1,10 97,2 81,1
49,1 33,1 17,1 1,88 17,2 1,11 17,3 1,11 33,2 17,1 1,12 97,1 193,1 17,1 1,13 113,1 129,1 33,1
17,1 1,13 113,1 129,1 81,1 17,1 1,14 113,2 81,1 17,1 1,14 113,2 97,1 17,2 1,13 113,2 97,1 33,1
17,1 1,13 113,2 97,1 49,1 17,1 1,12 113,2 97,1 49,1 17,1 1,12 113,1 97,1 81,1 65,1 17,2 1,11
97,2 81,1 65,1 33,1 17,1 1,10 97,2 81,1 65,1 33,1 17,1 1,88 17,2 1,11 17,3 1,11 33,2 17,1 1,12
81,1 113,1 17,1 1,13 97,1 113,1 33,1 17,1 1,13 97,1 113,1 65,1 17,1 1,14 97,1 113,1 81,1 17,1
1,14 113,2 81,1 33,1 17,1 1,13 97,1 113,1 81,1 33,1 17,1 1,13 97,2 81,1 49,1 17,1 1,12 97,2 81,1
49,1 17,2 1,11 97,2 81,1 65,1 33,1 17,1 1,11 97,2 81,1 65,1 33,1 17,1 1,76 17,2 1,10 17,3 1,10
33,2 17,1 1,11 81,1 193,1 17,1 1,12 113,1 145,1 33,1 17,1 1,12 113,1 129,1 81,1 17,1 1,13 113,1
129,1 97,1 17,1 1,14 113,2 97,1 33,1 17,1 1,14 113,2 97,1 49,1 17,1 1,13 113,2 97,1 49,1 17,1
1,13 113,2 97,1 65,1 17,2 1,12 113,2 97,1 65,1 33,1 17,1 1,11 113,1 97,2 65,1 33,1 17,1 1,11
113,1 97,2 65,1 49,1 17,1 1,77 17,2 1,10 17,3 1,10 33,2 17,1 1,11 81,1 113,1 17,1 1,12 97,1
113,1 33,1 17,1 1,12 97,1 113,1 81,1 17,1 1,13 113,2 81,1 17,1 1,14 113,2 97,1 33,1 17,1 1,14
113,2 97,1 49,1 17,1 1,13 113,2 97,1 49,1 17,1 1,13 113,2 97,1 65,1 17,2 1,12 97,3 65,1 33,1
17,1 1,11 97,3 65,1 33,1 17,1 1,11 97,2 81,1 65,1 49,1 17,1 1,67 17,1 1,9 17,3 1,9 17,1 33,1
17,1 1,10 81,1 209,1 17,1 1,11 97,1 145,1 65,1 17,1 1,11 113,1 129,1 97,1 17,1 1,12 113,1 129,1
97,1 17,2 1,12 113,1 129,1 97,1 33,1 17,1 1,13 113,2 97,1 49,1 17,1 1,14 113,2 97,1 65,1 17,1
1,14 113,2 97,1 65,1 33,1 17,1 1,12 113,2 97,1 65,1 33,1 17,1 1,12 113,2 97,1 81,1 49,1 17,1
1,12 113,2 97,1 81,1 49,1 17,2 1,10 113,1 97,2 81,1 49,1 17,2 1,65 17,2 1,9 17,3 1,9 17,1 33,1
17,1 1,10 81,1 129,1 17,1 1,11 97,1 113,1 49,1 17,1 1,11 97,1 113,1 81,1 17,1 1,12 113,2 97,1
17,2 1,12 113,2 97,1 33,1 17,1 1,13 113,2 97,1 49,1 17,1 1,14 113,2 97,1 65,1 17,2 1,13 113,2
97,1 65,1 33,1 17,1 1,12 113,2 97,1 65,1 33,1 17,1 1,12 113,2 97,1 65,1 49,1 17,1 1,12 113,1
97,2 65,1 49,1 17,2 1,57 17,1 1,8 17,3 1,8 17,1 33,1 17,1 1,9 81,1 209,1 17,1 1,10 97,1 145,1
81,1 17,1 1,10 113,1 145,1 113,1 17,1 1,11 113,1 129,1 113,1 17,2 1,11 113,1 129,1 113,1 49,1
17,1 1,12 113,1 129,1 113,1 65,1 17,1 1,13 113,3 65,1 17,2 1,13 113,2 97,1 81,1 33,1 17,1 1,13
113,2 97,1 81,1 33,1 17,1 1,13 113,2 97,1 81,1 49,1 17,1 1,13 113,2 97,1 81,1 49,1 17,2 1,11
113,2 97,1 81,1 49,1 33,1 17,1 1,57 17,1 1,8 17,3 1,8 17,1 33,1 17,1 1,9 65,1 129,1 17,1 1,10
97,1 129,1 65,1 17,1 1,10 97,1 129,1 97,1 17,1 1,11 113,2 97,1 17,2 1,11 113,2 97,1 49,1 17,1
1,12 113,2 97,1 65,1 17,1 1,13 113,2 97,1 65,1 17,2 1,13 113,2 97,1 65,1 33,1 17,1 1,13 113,2
97,1 81,1 33,1 17,1 1,13 113,2 97,1 81,1 49,1 17,1 1,13 113,2 97,1 81,1 49,1 17,2 1,11 113,2
97,1 81,1 49,1 33,1 17,1 1,48 17,1 1,7 17,3 1,7 17,1 33,1 17,1 1,8 65,1 225,1 17,1 1,9 97,1
161,1 97,1 17,1 1,9 113,1 145,1 113,1 17,1 1,10 113,1 129,1 113,1 17,2 1,10 113,1 129,1 113,1
49,1 17,1 1,11 113,1 129,1 113,1 65,1 17,1 1,12 113,1 129,1 113,1 81,1 17,2 1,12 113,1 129,1
113,1 81,1 33,1 17,1 1,13 113,3 81,1 49,1 17,1 1,14 113,3 81,1 49,1 17,2 1,12 113,2 97,1 81,1
65,1 33,1 17,1 1,12 113,2 97,1 81,1 65,1 33,1 17,1 1,12 113,2 97,1 81,1 65,1 33,1 17,1 1,48 17,1
1,7 17,3 1,7 17,1 33,1 17,1 1,8 65,1 129,1 17,2 1,8 97,1 129,1 65,1 17,1 1,9 97,1 129,1 97,1
17,1 1,10 113,1 129,1 97,1 33,1 17,1 1,10 113,1 129,1 113,1 49,1 17,1 1,11 113,3 65,1 17,1 1,12
113,3 65,1 33,1 17,1 1,12 113,3 81,1 33,1 17,1 1,13 113,2 97,1 81,1 49,1 17,1 1,14 113,2 97,1
81,1 49,1 17,2 1,12 113,2 97,1 81,1 65,1 33,1 17,1 1,12 113,2 97,1 81,1 65,1 33,1 17,1 1,12
113,2 97,1 81,1 65,1 33,1 17,1 1,40 17,1 1,6 17,3 1,6 17,1 33,1 17,1 1,7 65,1 225,1 17,1 1,8
97,1 161,1 113,1 17,1 1,8 113,1 145,1 129,1 17,1 1,9 113,1 145,1 129,1 33,1 17,1 1,9 113,1 129,1
113,1 65,1 17,1 1,10 113,1 129,1 113,1 81,1 17,1 1,11 113,1 129,1 113,1 81,1 33,1 17,1 1,11
113,1 129,1 113,1 81,1 49,1 17,1 1,12 113,1 129,1 113,1 81,1 49,1 17,1 1,13 113,3 97,1 65,1 17,2
1,13 113,3 97,1 65,1 33,1 17,1 1,13 113,3 97,1 65,1 33,1 17,1 1,13 113,3 97,1 65,1 49,1 17,2
1,40 17,1 1,6 17,3 1,6 17,1 33,1 17,1 1,7 49,1 129,1 17,2 1,7 81,1 129,1 81,1 17,1 1,8 97,1
129,1 97,1 17,1 1,9 113,1 129,1 113,1 33,1 17,1 1,9 113,1 129,1 113,1 49,1 17,1 1,10 113,1 129,1
113,1 65,1 17,2 1,10 113,1 129,1 113,1 81,1 33,1 17,1 1,11 113,3 81,1 49,1 17,1 1,12 113,3 81,1
49,1 17,2 1,12 113,3 81,1 65,1 17,2 1,13 113,3 81,1 65,1 33,1 17,1 1,13 113,2 97,1 81,1 65,1
33,1 17,1 1,13 113,2 97,1 81,1 65,1 49,1 17,2 1,33 17,1 1,5 17,3 1,5 17,1 33,1 17,1 1,6 65,1
241,1 17,2 1,6 97,1 161,1 145,1 17,1 1,7 113,1 161,1 129,1 17,1 1,8 113,1 145,1 129,1 33,1 17,1
1,8 113,1 145,1 129,1 65,1 17,1 1,9 113,1 129,2 81,1 17,2 1,9 129,3 81,1 33,1 17,1 1,10 129,2
113,1 97,1 49,1 17,1 1,11 129,2 113,1 97,1 65,1 17,2 1,11 113,1 129,1 113,1 97,1 65,1 33,1 17,1
1,12 113,1 129,1 113,1 97,1 65,1 33,1 17,1 1,13 113,3 97,1 81,1 49,1 17,1 1,13 113,3 97,1 81,1
49,1 17,2 1,12 113,3 97,1 81,1 49,1 33,1 17,1 1,34 17,1 1,5 17,3 1,5 17,1 33,1 17,1 1,6 49,1
145,1 17,2 1,6 81,1 129,1 97,1 17,1 1,7 97,1 129,1 113,1 17,1 1,8 113,1 129,1 113,1 33,1 17,1
1,8 113,1 129,1 113,1 65,1 17,1 1,9 113,1 129,1 113,1 81,1 17,2 1,9 113,1 129,1 113,1 81,1 33,1
17,1 1,10 113,1 129,1 113,1 81,1 49,1 17,1 1,11 113,1 129,1 113,1 97,1 65,1 17,2 1,11 113,3 97,1
65,1 33,1 17,1 1,12 113,3 97,1 65,1 33,1 17,1 1,13 113,3 97,1 65,1 49,1 17,2 1,12 113,3 97,1
81,1 49,1 17,2 1,12 113,3 97,1 81,1 49,1 33,1 17,1 1,28 17,1 1,4 17,3 1,4 17,1 33,1 17,1 1,5
49,1 241,1 17,2 1,5 97,1 177,1 161,1 17,1 1,6 113,1 161,1 145,1 17,1 1,7 113,1 145,1 129,1 49,1
17,1 1,7 113,1 145,1 129,1 81,1 17,1 1,8 129,1 145,1 129,1 81,1 17,2 1,8 129,1 145,1 129,1 97,1
49,1 17,1 1,9 129,3 97,1 65,1 17,1 1,10 129,3 97,1 65,1 17,2 1,10 129,3 97,1 65,1 33,1 17,1 1,11
129,2 113,1 97,1 81,1 49,1 17,1 1,12 129,2 113,1 97,1 81,1 49,1 17,2 1,12 113,1 129,1 113,1 97,1
81,1 65,1 33,1 17,1 1,13 113,3 97,1 81,1 65,1 33,1 17,1 1,13 113,3 97,1 81,1 65,1 33,1 17,1 1,28
17,1 1,4 17,3 1,4 17,1 33,1 17,1 1,5 49,1 145,1 17,2 1,5 81,1 145,1 97,1 17,1 1,6 97,1 145,1
113,1 17,2 1,6 113,1 129,1 113,1 49,1 17,1 1,7 113,1 129,2 65,1 17,1 1,8 113,1 129,2 81,1 17,2
1,8 113,1 129,1 113,1 97,1 49,1 17,1 1,9 113,1 129,1 113,1 97,1 49,1 17,1 1,10 113,1 129,1 113,1
97,1 65,1 33,1 17,1 1,10 113,1 129,1 113,1 97,1 65,1 33,1 17,1 1,11 113,1 129,1 113,1 97,1 81,1
49,1 17,1 1,12 113,3 97,1 81,1 49,1 17,2 1,12 113,3 97,1 81,1 49,1 33,1 17,1 1,13 113,3 97,1
81,1 65,1 33,1 17,1 1,24 17,1 1,3 17,3 1,3 17,1 33,1 17,1 1,4 49,1 257,1 17,2 1,4 81,1 177,2
17,1 1,5 113,1 161,1 145,1 17,2 1,5 113,1 161,1 145,1 49,1 17,1 1,6 129,1 145,2 81,1 17,1 1,7
129,1 145,1 129,1 97,1 33,1 17,1 1,7 129,1 145,1 129,1 97,1 49,1 17,1 1,8 129,1 145,1 129,1 97,1
65,1 17,2 1,8 129,3 113,1 81,1 33,1 17,1 1,9 129,3 113,1 81,1 49,1 17,1 1,10 129,3 113,1 81,1
49,1 17,2 1,10 129,3 113,1 81,1 65,1 33,1 17,1 1,11 129,2 113,1 97,1 81,1 65,1 33,1 17,1 1,12
129,2 113,1 97,1 81,1 65,1 33,1 17,1 1,13 129,2 113,1 97,1 81,1 65,1 49,1 17,2 1,23 17,1 1,3
17,3 1,3 17,1 33,1 17,1 1,4 49,1 145,1 17,2 1,4 81,1 145,1 113,1 17,1 1,5 97,1 145,1 129,1 17,2
1,5 113,1 145,1 129,1 49,1 17,1 1,6 113,1 145,1 129,1 81,1 17,1 1,7 113,1 129,2 97,1 33,1 17,1
1,7 129,3 97,1 49,1 17,1 1,8 129,3 97,1 65,1 17,2 1,8 129,3 97,1 65,1 33,1 17,1 1,9 129,3 97,1
81,1 49,1 17,1 1,10 129,2 113,1 97,1 81,1 49,1 17,2 1,10 129,2 113,1 97,1 81,1 65,1 33,1 17,1
1,11 113,1 129,1 113,1 97,1 81,1 65,1 33,1 17,1 1,12 113,3 97,1 81,1 65,1 33,1 17,1 1,13 113,3
97,1 81,1 65,1 49,1 17,2 1,19 17,1 1,2 17,3 1,2 17,1 33,1 17,1 1,3 33,1 257,1 17,2 1,3 81,1
177,1 193,1 17,1 1,4 113,1 161,2 17,2 1,4 113,1 161,1 145,1 65,1 17,1 1,5 129,1 161,1 145,1 97,1
17,2 1,5 129,1 145,2 97,1 33,1 17,1 1,6 129,1 145,2 113,1 65,1 17,1 1,7 129,1 145,1 129,1 113,1
65,1 17,2 1,7 129,1 145,1 129,1 113,1 81,1 33,1 17,1 1,8 129,1 145,1 129,1 113,1 81,1 49,1 17,1
1,9 129,3 113,1 81,1 65,1 17,2 1,9 129,3 113,1 97,1 65,1 33,1 17,1 1,10 129,3 113,1 97,1 65,1
33,1 17,1 1,11 129,3 113,1 97,1 65,1 49,1 17,2 1,11 129,2 113,2 97,1 81,1 49,1 17,2 1,12 129,2
113,2 97,1 81,1 49,1 33,1 17,1 1,20 17,1 1,2 17,3 1,2 17,1 33,1 17,1 1,3 33,1 145,1 17,2 1,3
81,1 145,1 113,1 17,1 1,4 97,1 145,1 129,1 17,2 1,4 113,1 145,1 129,1 65,1 17,1 1,5 113,1 145,1
129,1 81,1 17,2 1,5 113,1 145,1 129,1 97,1 33,1 17,1 1,6 129,1 145,1 129,1 97,1 49,1 17,1 1,7
129,3 97,1 65,1 17,2 1,7 129,3 113,1 81,1 33,1 17,1 1,8 129,3 113,1 81,1 49,1 17,1 1,9 129,3
113,1 81,1 65,1 17,2 1,9 129,3 113,1 81,1 65,1 33,1 17,1 1,10 129,2 113,2 97,1 65,1 33,1 17,1
1,11 129,2 113,2 97,1 65,1 49,1 17,2 1,11 129,2 113,1 97,2 65,1 49,1 17,2 1,16 17,1 1,1 17,3 1,1
17,1 33,1 17,1 1,2 33,1 257,1 17,2 1,2 81,1 193,1 209,1 17,1 1,3 97,1 177,1 161,1 17,2 1,3 113,1
161,2 81,1 17,1 1,4 129,1 161,1 145,1 97,1 17,2 1,4 129,1 161,1 145,1 113,1 49,1 17,1 1,5 129,1
145,2 113,1 65,1 17,1 1,6 129,1 145,2 113,1 81,1 33,1 17,1 1,6 129,1 145,2 113,1 81,1 49,1 17,1
1,7 129,1 145,1 129,1 113,1 97,1 65,1 17,2 1,7 129,1 145,1 129,1 113,1 97,1 65,1 33,1 17,1 1,8
129,3 113,1 97,1 65,1 33,1 17,1 1,9 129,3 113,1 97,1 81,1 49,1 17,2 1,9 129,3 113,1 97,1 81,1
49,1 17,2 1,10 129,3 113,1 97,1 81,1 65,1 33,1 17,1 1,11 129,3 113,1 97,1 81,1 65,1 33,1 17,1
1,16 17,1 1,1 17,3 1,1 17,1 33,1 17,1 1,2 33,1 161,1 17,2 1,2 81,1 145,1 129,1 17,1 1,3 97,1
145,1 129,1 17,2 1,3 113,1 145,2 65,1 17,1 1,4 113,1 145,2 97,1 17,2 1,4 113,1 145,1 129,1 97,1
49,1 17,1 1,5 129,1 145,1 129,1 113,1 65,1 17,1 1,6 129,1 145,1 129,1 113,1 81,1 33,1 17,1 1,6
129,1 145,1 129,1 113,1 81,1 49,1 17,1 1,7 129,3 113,1 81,1 49,1 17,2 1,7 129,3 113,1 97,1 65,1
33,1 17,1 1,8 129,3 113,1 97,1 65,1 33,1 17,1 1,9 129,3 113,1 97,1 81,1 49,1 17,2 1,9 129,3
113,1 97,1 81,1 49,1 17,2 1,10 129,3 113,1 97,1 81,1 49,1 33,1 17,1 1,11 129,2 113,2 97,1 81,1
65,1 33,1 17,1 1,14 17,1 1,1 17,3 33,1 17,1 1,1 17,1 257,1 17,2 1,1 81,1 193,1 225,1 17,1 1,2
97,1 177,2 17,2 1,2 113,1 161,2 81,1 17,1 1,3 129,1 161,2 113,1 17,2 1,3 129,1 161,1 145,1 113,1
49,1 17,1 1,4 129,1 161,1 145,1 113,1 81,1 17,2 1,4 129,1 145,2 129,1 81,1 33,1 17,1 1,5 129,1
145,2 129,1 97,1 49,1 17,1 1,6 129,1 145,2 129,1 97,1 65,1 17,2 1,6 129,1 145,2 129,1 97,1 65,1
33,1 17,1 1,7 129,1 145,1 129,1 113,1 97,1 81,1 49,1 17,1 1,8 129,1 145,1 129,1 113,1 97,1 81,1
49,1 17,2 1,8 129,3 113,1 97,1 81,1 65,1 33,1 17,1 1,9 129,3 113,1 97,1 81,1 65,1 33,1 17,1 1,10
129,3 113,1 97,1 81,1 65,1 49,1 17,2 1,10 129,3 113,1 97,1 81,1 65,1 49,1 17,2 1,13 17,1 1,1
17,3 33,1 17,1 1,1 33,1 161,1 33,1 17,1 1,1 65,1 161,1 145,1 17,1 1,2 97,1 161,1 145,1 33,1 17,1
1,2 113,1 145,2 81,1 17,1 1,3 113,1 145,2 97,1 17,2 1,3 129,1 145,2 113,1 49,1 17,1 1,4 129,1
145,2 113,1 65,1 17,2 1,4 129,1 145,2 113,1 81,1 33,1 17,1 1,5 129,1 145,1 129,1 113,1 97,1 49,1
17,1 1,6 129,1 145,1 129,1 113,1 97,1 65,1 17,2 1,6 129,1 145,1 129,1 113,1 97,1 65,1 33,1 17,1
1,7 129,3 113,1 97,1 81,1 49,1 17,1 1,8 129,3 113,1 97,1 81,1 49,1 17,2 1,8 129,3 113,1 97,1
81,1 65,1 33,1 17,1 1,9 129,3 113,1 97,1 81,1 65,1 33,1 17,1 1,10 129,3 113,1 97,1 81,1 65,1
49,1 17,2 1,10 129,3 113,1 97,1 81,1 65,1 49,1 17,2 1,13 17,5 257,1 17,2 65,1 193,1 241,1 17,1
1,1 97,1 177,2 33,1 17,1 1,1 113,1 177,1 161,1 97,1 17,1 1,2 129,1 161,2 113,1 17,2 1,2 129,1
161,2 129,1 65,1 17,1 1,3 129,1 161,1 145,1 129,1 81,1 17,2 1,3 129,1 161,1 145,1 129,1 97,1
33,1 17,1 1,4 129,1 145,2 129,1 97,1 65,1 17,1 1,5 129,1 145,2 129,1 97,1 65,1 33,1 17,1 1,5
129,1 145,2 129,1 113,1 81,1 33,1 17,1 1,6 129,1 145,2 129,1 113,1 81,1 49,1 17,2 1,6 129,1
145,2 129,1 113,1 81,1 65,1 17,2 1,7 129,1 145,1 129,2 113,1 97,1 65,1 33,1 17,1 1,8 129,1 145,1
129,2 113,1 97,1 65,1 49,1 17,1 1,9 129,3 113,2 97,1 65,1 49,1 17,2 1,9 129,3 113,2 97,1 81,1
49,1 33,1 17,1 1,10 129,3 113,2 97,1 81,1 49,1 33,1 17,1 1,13 17,2 33,1 17,2 161,1 33,1 17,1
65,1 161,1 145,1 17,1 1,1 97,1 161,1 145,1 33,1 17,1 1,1 113,1 161,1 145,1 81,1 17,1 1,2 113,1
161,1 145,1 113,1 33,1 17,1 1,2 129,1 145,2 113,1 65,1 17,1 1,3 129,1 145,2 113,1 81,1 17,2 1,3
129,1 145,2 129,1 97,1 49,1 17,1 1,4 129,1 145,2 129,1 97,1 65,1 17,2 1,4 129,1 145,2 129,1 97,1
65,1 33,1 17,1 1,5 129,1 145,2 129,1 97,1 81,1 33,1 17,1 1,6 129,1 145,1 129,2 97,1 81,1 49,1
17,2 1,6 129,1 145,1 129,1 113,1 97,1 81,1 65,1 33,1 17,1 1,7 129,3 113,2 81,1 65,1 33,1 17,1
1,8 129,3 113,2 97,1 65,1 49,1 17,2 1,8 129,3 113,2 97,1 65,1 49,1 17,2 1,9 129,3 113,1 97,2
81,1 49,1 33,1 17,1 1,11 17,3 257,1 33,1 65,1 193,1 241,1 17,1 97,1 177,1 193,1 33,1 17,1 113,1
177,2 97,1 17,1 1,1 129,1 161,2 129,1 33,1 17,1 1,1 129,1 161,2 129,1 65,1 17,1 1,2 129,1 161,2
129,1 81,1 17,2 1,2 129,1 161,2 129,1 97,1 49,1 17,1 1,3 129,1 161,1 145,1 129,1 113,1 65,1 17,2
1,3 145,3 129,1 113,1 81,1 33,1 17,1 1,4 145,3 129,1 113,1 81,1 49,1 17,1 1,5 145,3 129,1 113,1
97,1 65,1 17,2 1,5 145,3 129,1 113,1 97,1 65,1 33,1 17,1 1,6 129,1 145,2 129,1 113,1 97,1 65,1
33,1 17,1 1,7 129,1 145,1 129,2 113,1 97,1 81,1 49,1 17,2 1,7 129,1 145,1 129,2 113,1 97,1 81,1
49,1 33,1 17,1 1,8 129,4 113,1 97,1 81,1 65,1 33,1 17,1 1,9 129,3 113,2 97,1 81,1 65,1 33,1 17,2
1,10 17,1 33,1 17,1 161,1 33,1 65,1 161,2 17,1 97,1 161,2 33,1 17,1 113,1 161,2 97,1 17,1 1,1
113,1 161,1 145,1 113,1 33,1 17,1 1,1 129,1 161,1 145,1 113,1 65,1 17,1 1,2 129,1 161,1 145,1
129,1 81,1 33,1 17,1 1,2 129,1 145,2 129,1 97,1 49,1 17,1 1,3 129,1 145,2 129,1 97,1 65,1 17,2
1,3 129,1 145,2 129,1 113,1 81,1 33,1 17,1 1,4 129,1 145,2 129,1 113,1 81,1 49,1 17,1 1,5 129,1
145,2 129,1 113,1 81,1 65,1 17,2 1,5 129,1 145,2 129,1 113,1 97,1 65,1 33,1 17,1 1,6 129,1 145,1
129,2 113,1 97,1 65,1 49,1 17,1 1,7 129,1 145,1 129,2 113,1 97,1 81,1 49,1 17,2 1,7 129,4 113,1
97,1 81,1 49,1 33,1 17,1 1,8 129,3 113,2 97,1 81,1 65,1 33,1 17,1 1,9 129,3 113,2 97,1 81,1 65,1
33,1 17,2 1,455 97,348 129,1 97,10 129,1 97,9 145,1 97,9 145,1 97,8 145,1 97,8 113,1 97,384
113,1 97,11 129,1 97,11 145,1 97,10 145,1 97,10 145,1 97,9 145,1 97,9 145,1 97,8 129,1 97,7
129,1 97,371 113,1 97,12 129,1 97,12 129,1 97,11 145,1 97,11 145,1 97,10 145,1 97,9 145,1 97,9
145,1 97,8 145,1 97,8 129,1 97,7 113,1 97,7 113,1 97,348 113,1 97,13 113,1 97,13 129,1 97,12
145,1 97,12 145,1 97,11 145,1 97,10 145,1 97,10 145,1 97,9 145,1 97,9 145,1 97,8 145,1 97,7
129,1 97,7 113,1 97,335 113,1 97,14 113,1 97,14 129,1 97,13 129,1 97,13 145,1 97,12 145,1 97,11
145,1 97,11 145,1 97,10 145,1 97,10 145,1 97,9 145,1 97,8 145,1 97,8 129,1 97,7 129,1 97,7 113,1
97,332 113,1 97,15 129,1 97,14 129,1 97,13 145,1 113,1 97,12 145,1 113,1 97,11 145,1 113,1 97,11
145,1 113,1 97,10 145,1 113,1 97,9 145,1 113,1 97,9 145,1 113,1 97,8 145,1 97,9 145,1 97,8 129,1
97,8 129,1 97,7 129,1 97,6 113,1 97,313 113,1 97,16 113,1 97,15 129,1 97,14 129,1 113,1 97,13
145,1 113,1 97,12 145,1 113,1 97,12 161,1 113,1 97,11 145,1 113,1 97,10 145,1 113,1 97,10 145,1
113,1 97,9 145,1 113,1 97,9 145,1 113,1 97,8 145,1 113,1 97,8 145,1 97,8 129,1 97,7 129,1 97,7
113,1 97,6 113,1 97,288 113,1 97,17 113,1 97,16 129,1 113,1 97,14 129,1 113,1 97,14 145,1 113,1
97,13 145,1 113,1 97,13 161,1 129,1 97,12 161,1 129,1 97,11 161,1 129,1 97,11 161,1 129,1 97,10
161,1 129,1 97,10 145,1 113,1 97,9 145,1 113,1 97,8 145,1 113,1 97,8 145,1 113,1 97,7 145,1 97,8
129,1 97,7 129,1 97,7 113,1 97,6 113,1 97,265 113,1 97,18 113,1 97,17 129,1 113,1 97,15 129,1
113,1 97,15 145,1 113,1 97,14 145,1 129,1 97,14 161,1 129,1 97,13 161,1 129,1 97,12 161,1 129,1
97,12 161,1 129,1 97,11 161,1 129,1 97,11 161,1 129,1 97,10 161,1 129,1 97,9 145,1 129,1 97,9
145,1 113,1 97,8 145,1 113,1 97,8 145,1 113,1 97,7 129,1 97,7 129,1 97,7 129,1 97,6 113,1 97,268
113,1 97,18 113,2 97,16 129,1 113,1 97,16 145,1 113,1 97,15 145,1 129,1 97,15 145,1 129,1 97,14
161,1 129,1 97,13 161,1 129,1 97,13 161,1 129,1 97,12 161,1 129,1 97,12 161,1 129,1 97,11 161,1
129,1 97,10 161,1 129,1 97,10 145,1 129,1 97,9 145,1 129,1 97,9 145,1 113,1 97,8 145,1 113,1
97,7 145,1 113,1 97,7 129,1 97,7 129,1 97,7 113,1 97,6 113,1 97,237 113,1 97,19 113,2 97,17
129,1 113,1 97,17 129,1 113,1 97,16 145,1 129,1 97,16 145,1 129,1 97,15 161,1 129,1 113,1 97,13
161,1 129,1 113,1 97,13 161,1 129,1 113,1 97,12 161,1 129,1 113,1 97,12 161,1 129,1 113,1 97,11
161,1 129,1 113,1 97,10 161,1 129,1 113,1 97,10 161,1 129,1 113,1 97,9 161,1 129,1 97,10 145,1
129,1 97,9 145,1 129,1 97,8 145,1 113,1 97,8 145,1 113,1 97,7 129,1 113,1 97,7 129,1 97,7 129,1
97,7 113,1 97,216 113,1 97,20 113,2 97,18 129,1 113,1 97,18 129,1 113,1 97,17 145,1 129,1 97,17
145,1 129,1 113,1 97,15 161,1 129,1 113,1 97,14 161,1 129,1 113,1 97,14 161,1 129,1 113,1 97,13
161,1 129,1 113,1 97,13 161,1 145,1 113,1 97,12 161,1 145,1 113,1 97,11 161,1 145,1 113,1 97,11
161,1 145,1 113,1 97,10 161,1 129,1 113,1 97,10 161,1 129,1 113,1 97,9 161,1 129,1 97,9 145,1
129,1 97,9 145,1 129,1 97,8 145,1 113,1 97,8 145,1 113,1 97,7 129,1 113,1 97,6 129,1 97,7 113,1
97,216 113,1 97,20 113,2 97,19 129,1 113,1 97,18 129,2 97,18 145,1 129,1 113,1 97,16 145,1 129,1
113,1 97,15 161,1 129,1 113,1 97,15 161,1 129,1 113,1 97,14 161,1 145,1 113,1 97,14 161,1 145,1
113,1 97,13 161,1 145,1 113,1 97,12 161,1 145,1 113,1 97,12 161,1 145,1 113,1 97,11 161,1 145,1
113,1 97,11 161,1 145,1 113,1 97,10 161,1 129,1 113,1 97,9 161,1 129,1 113,1 97,9 145,1 129,1
113,1 97,8 145,1 129,1 97,9 145,1 129,1 97,8 145,1 113,1 97,7 129,1 113,1 97,7 129,1 113,1
97,196 113,1 97,19 113,2 97,19 129,1 113,1 97,19 129,1 113,1 97,19 145,1 129,1 113,1 97,17 145,1
129,1 113,1 97,16 161,1 129,1 113,1 97,16 161,1 129,1 113,1 97,15 161,1 145,1 113,1 97,15 161,1
145,1 113,1 97,14 161,1 145,1 129,1 97,13 161,1 145,1 129,1 97,13 161,1 145,1 129,1 97,12 161,1
145,1 129,1 97,12 161,1 145,1 113,1 97,11 161,1 145,1 113,1 97,10 161,1 145,1 113,1 97,10 161,1
129,1 113,1 97,9 145,1 129,1 113,1 97,9 145,1 129,1 113,1 97,8 145,1 129,1 97,8 145,1 113,1 97,8
145,1 113,1 97,7 129,1 113,1 97,197 113,2 97,18 129,1 113,1 97,19 129,1 113,1 97,20 145,1 129,1
113,1 97,18 145,1 129,1 113,1 97,17 161,1 129,1 113,1 97,17 161,1 129,1 113,1 97,16 161,1 145,1
113,1 97,16 161,1 145,1 129,1 97,15 177,1 145,1 129,1 97,14 177,1 145,1 129,1 97,14 161,1 145,1
129,1 97,13 161,1 145,1 129,1 97,13 161,1 145,1 129,1 97,12 161,1 145,1 129,1 97,11 161,1 145,1
129,1 97,11 161,1 145,1 129,1 97,10 161,1 145,1 113,1 97,10 161,1 129,1 113,1 97,9 145,1 129,1
113,1 97,8 145,1 129,1 113,1 97,8 145,1 129,1 97,8 145,1 113,1 97,8 129,1 113,1 97,178 113,2
97,17 113,2 97,18 129,1 113,1 97,19 129,2 113,1 97,19 145,1 129,1 113,1 97,18 145,1 129,1 113,1
97,18 161,1 129,1 113,1 97,17 161,1 145,1 129,1 97,17 161,1 145,1 129,1 97,16 161,1 145,1 129,1
97,15 177,1 145,1 129,1 97,15 177,1 145,1 129,1 97,14 177,1 145,1 129,1 97,14 161,1 145,1 129,1
97,13 161,1 145,1 129,1 97,12 161,1 145,1 129,1 97,12 161,1 145,1 129,1 97,11 161,1 145,1 129,1
97,11 161,1 145,1 129,1 97,10 161,1 145,1 113,1 97,9 161,1 129,1 113,1 97,9 145,1 129,1 113,1
97,8 145,1 129,1 113,1 97,8 145,1 129,1 97,161 113,1 97,17 113,2 97,17 129,1 113,1 97,18 129,1
113,2 97,18 145,1 129,1 113,1 97,19 145,1 129,1 113,1 97,19 145,1 129,1 113,1 97,18 161,1 145,1
129,1 97,18 161,1 145,1 129,1 97,17 177,1 145,1 129,1 97,16 177,1 145,1 129,1 113,1 97,15 177,1
145,1 129,1 113,1 97,14 177,1 145,1 129,1 113,1 97,14 177,1 145,1 129,1 113,1 97,13 161,1 145,1
129,1 113,1 97,12 161,1 145,1 129,1 113,1 97,12 161,1 145,1 129,1 113,1 97,11 161,1 145,1 129,1
97,12 161,1 145,1 129,1 97,11 161,1 145,1 129,1 97,10 161,1 145,1 129,1 97,10 161,1 145,1 113,1
97,9 145,1 129,1 113,1 97,9 145,1 129,1 113,1 97,8 145,1 129,1 113,1 97,160 113,2 97,16 113,2
97,17 129,1 113,2 97,17 129,2 113,1 97,18 145,1 129,1 113,1 97,19 161,1 129,1 113,1 97,19 161,1
145,1 129,1 97,19 161,1 145,1 129,1 97,18 177,1 145,1 129,1 113,1 97,16 177,1 145,1 129,1 113,1
97,16 177,1 145,1 129,1 113,1 97,15 177,1 145,1 129,1 113,1 97,15 177,1 145,1 129,1 113,1 97,14
177,1 145,1 129,1 113,1 97,13 177,1 145,1 129,1 113,1 97,13 177,1 145,1 129,1 113,1 97,12 161,1
145,1 129,1 113,1 97,12 161,1 145,1 129,1 113,1 97,11 161,1 145,1 129,1 113,1 97,10 161,1 145,1
129,1 113,1 97,10 161,1 145,1 129,1 97,10 161,1 145,1 129,1 97,10 161,1 145,1 113,1 97,9 145,1
129,1 113,1 97,8 145,1 129,1 113,1 97,144 113,2 97,15 113,2 97,16 129,1 113,2 97,16 129,2 113,1
97,17 145,1 129,1 113,1 97,18 145,1 129,1 113,1 97,19 161,1 129,2 97,20 161,1 145,1 129,1 113,1
97,18 177,1 145,1 129,1 113,1 97,18 177,1 145,1 129,1 113,1 97,17 177,1 145,1 129,1 113,1 97,16
177,1 145,1 129,1 113,1 97,16 177,1 145,1 129,1 113,1 97,15 177,1 145,2 113,1 97,14 177,1 145,2
113,1 97,14 177,1 161,1 145,1 113,1 97,13 177,1 161,1 145,1 113,1 97,13 161,1 145,2 113,1 97,12
161,1 145,1 129,1 113,1 97,11 161,1 145,1 129,1 113,1 97,11 161,1 145,1 129,1 113,1 97,10 161,1
145,1 129,1 113,1 97,10 161,1 145,1 129,1 113,1 97,9 161,1 145,1 129,1 97,10 145,2 113,1 97,9
145,1 129,1 113,1 97,128 113,2 97,14 113,2 97,15 129,1 113,2 97,15 129,2 113,1 97,16 129,2 113,1
97,17 145,1 129,1 113,1 97,18 145,1 129,2 97,19 161,1 145,1 129,1 113,1 97,19 161,1 145,1 129,1
113,1 97,19 177,1 145,1 129,1 113,1 97,18 177,1 145,1 129,1 113,1 97,17 177,1 145,1 129,1 113,1
97,17 177,1 145,2 113,1 97,16 177,1 161,1 145,1 113,1 97,16 177,1 161,1 145,1 113,1 97,15 177,1
161,1 145,1 113,1 97,14 177,1 161,1 145,1 113,1 97,14 177,1 161,1 145,1 113,1 97,13 177,1 161,1
145,1 113,1 97,13 161,2 145,1 113,1 97,12 161,1 145,2 113,1 97,11 161,1 145,1 129,1 113,1 97,11
161,1 145,1 129,1 113,1 97,10 161,1 145,1 129,1 113,1 97,10 161,1 145,1 129,1 113,1 97,9 161,1
145,1 129,1 97,129 113,2 97,14 113,2 97,15 129,1 113,2 97,15 129,2 113,1 97,16 145,1 129,1 113,1
97,17 145,1 129,2 97,18 161,1 145,1 129,1 113,1 97,18 161,1 145,1 129,1 113,1 97,19 177,1 145,1
129,1 113,1 97,19 177,1 145,1 129,1 113,1 97,18 177,1 145,2 113,1 97,18 177,1 145,2 113,1 97,17
177,1 161,1 145,1 113,1 97,17 177,1 161,1 145,1 129,1 97,16 177,1 161,1 145,1 129,1 97,15 177,1
161,1 145,1 129,1 97,15 177,1 161,1 145,1 129,1 97,14 177,1 161,1 145,1 129,1 97,14 177,1 161,1
145,1 129,1 97,13 177,1 161,1 145,1 129,1 97,12 161,2 145,1 113,1 97,12 161,1 145,2 113,1 97,11
161,1 145,1 129,1 113,1 97,11 161,1 145,1 129,1 113,1 97,10 161,1 145,1 129,1 113,1 97,9 161,1
145,1 129,1 113,1 97,114 113,2 97,13 113,2 97,14 129,1 113,2 97,14 129,2 113,1 97,15 145,1 129,1
113,1 97,16 145,1 129,2 97,17 161,1 129,2 113,1 97,17 161,1 145,1 129,1 113,1 97,18 177,1 145,1
129,1 113,1 97,19 177,1 145,1 129,1 113,1 97,20 177,1 145,1 129,1 113,1 97,19 177,1 145,2 113,1
97,18 177,1 161,1 145,1 129,1 97,18 177,1 161,1 145,1 129,1 97,17 177,1 161,1 145,1 129,1 113,1
97,15 177,1 161,1 145,1 129,1 113,1 97,15 177,1 161,1 145,1 129,1 113,1 97,14 177,1 161,1 145,1
129,1 113,1 97,14 177,1 161,1 145,1 129,1 113,1 97,13 177,1 161,1 145,1 129,1 113,1 97,12 177,1
161,1 145,1 129,1 97,13 161,2 145,1 129,1 97,12 161,2 145,1 129,1 97,12 161,1 145,2 113,1 97,11
161,1 145,1 129,1 113,1 97,10 161,1 145,1 129,1 113,1 97,10 161,1 145,1 129,1 113,1 97,100 113,2
97,12 113,2 97,13 113,3 97,13 129,2 113,1 97,14 129,2 113,1 97,15 145,1 129,1 113,1 97,16 145,1
129,2 113,1 97,16 161,1 145,1 129,1 113,1 97,17 161,1 145,1 129,1 113,1 97,18 177,1 145,1 129,1
113,1 97,19 177,1 145,2 113,1 97,20 177,1 145,2 129,1 97,19 177,1 161,1 145,1 129,1 113,1 97,18
177,1 161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1 129,1
113,1 97,16 177,1 161,1 145,1 129,1 113,1 97,15 177,1 161,1 145,1 129,1 113,1 97,15 177,1 161,1
145,1 129,1 113,1 97,14 177,1 161,1 145,1 129,1 113,1 97,13 177,1 161,1 145,1 129,1 113,1 97,13
177,1 161,1 145,1 129,1 113,1 97,12 177,1 161,1 145,1 129,1 113,1 97,12 161,2 145,1 129,1 113,1
97,11 161,2 145,1 129,1 97,11 161,1 145,2 113,1 97,11 161,1 145,1 129,1 113,1 97,10 161,1 145,1
129,1 113,1 97,101 113,2 97,12 113,3 97,12 129,1 113,2 97,13 129,2 113,1 97,14 145,1 129,1 113,1
97,15 145,1 129,2 113,1 97,15 161,1 145,1 129,1 113,1 97,16 161,1 145,1 129,1 113,1 97,17 161,1
145,1 129,1 113,1 97,18 177,1 145,1 129,1 113,1 97,19 177,1 145,2 129,1 97,20 177,1 161,1 145,1
129,1 113,1 97,19 177,1 161,1 145,1 129,1 113,1 97,18 193,1 161,1 145,1 129,1 113,1 97,18 177,1
161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,16 177,1 161,1 145,1 129,1 113,1
97,16 177,1 161,1 145,1 129,1 113,1 97,15 177,1 161,1 145,1 129,1 113,1 97,14 177,1 161,1 145,1
129,1 113,1 97,14 177,1 161,1 145,1 129,1 113,1 97,13 177,1 161,1 145,1 129,1 113,1 97,13 177,1
161,1 145,1 129,1 113,1 97,12 161,2 145,1 129,1 113,1 97,11 161,2 145,1 129,1 113,1 97,11 161,2
145,1 129,1 113,1 97,10 161,1 145,2 113,1 97,89 113,2 97,11 113,3 97,11 129,1 113,2 97,12 129,2
113,1 97,13 145,1 129,1 113,1 97,14 145,1 129,2 113,1 97,14 161,1 145,1 129,1 113,1 97,15 161,1
145,1 129,1 113,1 97,16 161,1 145,1 129,1 113,1 97,17 177,1 145,2 113,1 97,18 177,1 145,2 129,1
113,1 97,18 177,1 161,1 145,1 129,1 113,1 97,19 193,1 161,1 145,1 129,1 113,1 97,19 193,1 161,1
145,1 129,1 113,1 97,19 193,1 161,1 145,1 129,1 113,1 97,18 177,1 161,1 145,1 129,1 113,1 97,17
177,1 161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,16 177,1 161,1 145,1 129,1
113,1 97,16 177,1 161,1 145,1 129,1 113,1 97,15 177,1 161,1 145,1 129,1 113,1 97,14 177,1 161,1
145,1 129,1 113,1 97,14 177,1 161,1 145,1 129,1 113,1 97,13 177,1 161,1 145,1 129,1 113,1 97,13
177,1 161,1 145,1 129,1 113,1 97,12 161,2 145,1 129,1 113,1 97,11 161,2 145,1 129,1 113,1 97,11
161,2 145,1 129,1 113,1 97,77 113,1 97,10 113,2 97,11 113,3 97,11 129,2 113,1 97,12 129,2 113,1
97,13 145,1 129,2 113,1 97,13 145,1 129,2 113,1 97,14 161,1 145,1 129,1 113,1 97,15 161,1 145,1
129,1 113,1 97,16 177,1 145,1 129,1 113,1 97,17 177,1 145,2 129,1 113,1 97,17 177,1 161,1 145,1
129,1 113,1 97,18 177,1 161,1 145,1 129,1 113,1 97,19 193,1 161,1 145,1 129,1 113,1 97,20 193,1
161,1 145,1 129,1 113,1 97,19 193,1 161,1 145,1 129,1 113,1 97,19 177,1 161,1 145,1 129,1 113,1
97,18 177,1 161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1
129,1 113,1 97,16 177,1 161,1 145,1 129,1 113,1 97,15 177,1 161,1 145,1 129,1 113,1 97,15 177,1
161,1 145,1 129,1 113,1 97,14 177,1 161,1 145,1 129,1 113,1 97,14 177,1 161,1 145,1 129,1 113,1
97,13 177,1 161,1 145,1 129,1 113,1 97,12 161,2 145,1 129,1 113,1 97,12 161,2 145,1 129,1 113,1
97,77 113,2 97,10 113,3 97,10 129,1 113,2 97,11 129,2 113,1 97,12 145,1 129,2 113,1 97,12 145,1
129,2 113,1 97,13 161,1 145,1 129,1 113,1 97,14 161,1 145,1 129,1 113,1 97,15 177,1 145,1 129,1
113,1 97,16 177,1 145,2 129,1 113,1 97,16 177,1 161,1 145,1 129,1 113,1 97,17 193,1 161,1 145,1
129,1 113,1 97,18 193,1 161,1 145,1 129,1 113,1 97,19 193,1 161,1 145,1 129,1 113,1 97,20 193,1
161,1 145,1 129,1 113,1 97,20 193,1 161,1 145,1 129,1 113,1 97,19 193,1 161,1 145,1 129,2 97,18
193,1 161,2 145,1 129,1 113,1 97,17 177,1 161,2 145,1 129,1 113,1 97,16 177,1 161,2 145,1 129,1
113,1 97,16 177,1 161,2 145,1 129,1 113,1 97,15 177,1 161,2 145,1 129,1 113,1 97,14 177,1 161,2
145,1 129,1 113,1 97,14 177,1 161,1 145,2 129,1 97,14 177,1 161,1 145,1 129,1 113,1 97,14 177,1
161,1 145,1 129,1 113,1 97,13 177,1 161,1 145,1 129,1 113,1 97,67 113,2 97,9 113,3 97,9 129,1
113,2 97,10 129,2 113,1 97,11 145,1 129,1 113,2 97,11 145,1 129,2 113,1 97,12 161,1 145,1 129,1
113,1 97,13 161,1 145,1 129,1 113,1 97,14 161,1 145,1 129,1 113,1 97,15 177,1 145,2 129,1 113,1
97,15 177,1 161,1 145,1 129,1 113,1 97,16 177,1 161,1 145,1 129,1 113,1 97,17 193,1 161,1 145,1
129,1 113,1 97,18 193,1 161,1 145,1 129,1 113,1 97,19 193,1 161,1 145,1 129,1 113,1 97,20 193,1
161,1 145,1 129,2 113,1 97,19 193,1 161,2 145,1 129,1 113,1 97,19 193,1 161,2 145,1 129,1 113,1
97,18 193,1 161,2 145,1 129,1 113,1 97,17 177,1 161,2 145,1 129,1 113,1 97,17 177,1 161,2 145,1
129,1 113,1 97,16 177,1 161,2 145,1 129,1 113,1 97,15 177,1 161,2 145,1 129,1 113,1 97,15 177,1
161,2 145,1 129,1 113,1 97,14 177,1 161,2 145,1 129,1 113,1 97,14 177,1 161,2 145,1 129,1 113,1
97,13 177,1 161,1 145,2 129,1 113,1 97,12 177,1 161,1 145,1 129,1 113,1 97,58 113,2 97,8 113,3
97,8 113,3 97,9 129,2 113,1 97,10 129,2 113,1 97,11 145,1 129,2 113,1 97,11 145,2 129,1 113,1
97,12 161,1 145,1 129,1 113,1 97,13 161,1 145,1 129,1 113,2 97,13 177,1 145,2 129,1 113,1 97,14
177,1 161,1 145,1 129,1 113,1 97,15 177,1 161,1 145,1 129,1 113,1 97,16 193,1 161,1 145,1 129,1
113,1 97,17 193,1 161,1 145,1 129,1 113,1 97,18 193,1 161,1 145,1 129,1 113,2 97,18 193,1 161,1
145,2 129,1 113,1 97,19 193,1 161,2 145,1 129,1 113,1 97,20 193,1 161,2 145,1 129,1 113,1 97,19
193,1 161,2 145,1 129,1 113,1 97,18 193,1 161,2 145,1 129,1 113,1 97,18 193,1 177,1 161,1 145,1
129,1 113,1 97,17 193,1 161,2 145,1 129,1 113,1 97,17 177,1 161,2 145,1 129,1 113,1 97,16 177,1
161,2 145,1 129,1 113,1 97,15 177,1 161,2 145,1 129,1 113,1 97,15 177,1 161,2 145,1 129,1 113,1
97,14 177,1 161,2 145,1 129,1 113,1 97,13 177,1 161,2 145,1 129,1 113,1 97,50 113,1 97,7 113,2
97,8 113,3 97,8 129,1 113,2 97,9 129,2 113,1 97,10 145,1 129,2 113,1 97,10 145,1 129,2 113,1
97,11 161,1 145,1 129,1 113,1 97,12 161,1 145,1 129,1 113,2 97,12 161,1 145,2 129,1 113,1 97,13
177,1 161,1 145,1 129,1 113,1 97,14 177,1 161,1 145,1 129,1 113,1 97,15 193,1 161,1 145,1 129,1
113,1 97,16 193,1 161,1 145,1 129,1 113,1 97,17 193,1 161,1 145,1 129,2 113,1 97,17 193,1 161,2
145,1 129,1 113,1 97,18 193,1 161,2 145,1 129,1 113,1 97,19 193,1 161,2 145,1 129,1 113,1 97,20
193,1 177,1 161,1 145,1 129,1 113,1 97,20 193,1 177,1 161,1 145,1 129,1 113,1 97,19 193,1 177,1
161,1 145,1 129,1 113,1 97,18 193,1 177,1 161,1 145,1 129,1 113,1 97,18 193,1 177,1 161,1 145,1
129,1 113,1 97,17 177,2 161,1 145,1 129,1 113,1 97,16 177,2 161,1 145,1 129,1 113,1 97,16 177,1
161,2 145,1 129,1 113,1 97,15 177,1 161,2 145,1 129,1 113,1 97,15 177,1 161,2 145,1 129,1 113,1
97,50 113,2 97,7 113,3 97,7 129,1 113,2 97,8 129,2 113,1 97,9 145,1 129,2 113,1 97,9 145,1 129,2
113,1 97,10 161,1 145,1 129,1 113,1 97,11 161,1 145,1 129,1 113,2 97,11 161,1 145,2 129,1 113,1
97,12 177,1 161,1 145,1 129,1 113,1 97,13 177,1 161,1 145,1 129,1 113,1 97,14 193,1 161,1 145,1
129,1 113,1 97,15 193,1 161,1 145,1 129,1 113,2 97,15 193,1 161,1 145,1 129,2 113,1 97,16 193,1
161,2 145,1 129,1 113,1 97,17 193,1 177,1 161,1 145,1 129,1 113,1 97,18 193,1 177,1 161,1 145,1
129,1 113,1 97,19 193,1 177,1 161,1 145,1 129,1 113,1 97,20 193,1 177,1 161,1 145,1 129,1 113,1
97,20 193,1 177,1 161,1 145,1 129,1 113,1 97,19 193,1 177,1 161,1 145,1 129,1 113,1 97,19 193,1
177,1 161,1 145,1 129,1 113,1 97,18 193,1 177,1 161,1 145,1 129,1 113,1 97,18 193,1 177,1 161,1
145,1 129,1 113,1 97,17 177,2 161,1 145,1 129,1 113,1 97,16 177,2 161,1 145,1 129,1 113,1 97,16
177,1 161,2 145,1 129,1 113,1 97,15 177,1 161,2 145,1 129,1 113,1 97,42 113,2 97,6 113,3 97,6
129,1 113,2 97,7 129,2 113,1 97,8 129,2 113,2 97,8 145,1 129,2 113,1 97,9 145,2 129,1 113,1
97,10 161,1 145,1 129,1 113,2 97,10 161,1 145,2 129,1 113,1 97,11 177,1 145,2 129,1 113,1 97,12
177,1 161,1 145,1 129,1 113,1 97,13 193,1 161,1 145,1 129,1 113,1 97,14 193,1 161,1 145,1 129,1
113,2 97,14 193,1 161,1 145,1 129,2 113,1 97,15 193,1 161,2 145,1 129,1 113,1 97,16 193,1 177,1
161,1 145,1 129,1 113,1 97,17 193,1 177,1 161,1 145,1 129,1 113,1 97,18 193,1 177,1 161,1 145,1
129,1 113,1 97,19 193,1 177,1 161,1 145,1 129,1 113,1 97,20 193,1 177,1 161,1 145,1 129,1 113,1
97,21 193,1 177,1 161,1 145,1 129,1 113,2 97,19 193,1 177,1 161,1 145,1 129,1 113,2 97,18 193,1
177,1 161,1 145,1 129,2 113,1 97,18 193,1 177,1 161,1 145,1 129,2 113,1 97,17 193,1 177,1 161,1
145,1 129,2 113,1 97,16 177,2 161,1 145,1 129,2 113,1 97,16 177,2 161,1 145,1 129,1 113,2 97,15
177,2 161,1 145,1 129,1 113,2 97,36 113,2 97,5 113,3 97,5 113,3 97,6 129,2 113,1 97,7 129,2
113,2 97,7 145,1 129,2 113,1 97,8 145,2 129,1 113,1 97,9 161,1 145,1 129,1 113,2 97,9 161,1
145,1 129,2 113,1 97,10 177,1 145,2 129,1 113,1 97,11 177,1 161,1 145,1 129,1 113,1 97,12 177,1
161,1 145,1 129,1 113,1 97,13 193,1 161,1 145,1 129,1 113,2 97,13 193,1 161,1 145,1 129,2 113,1
97,14 193,1 161,2 145,1 129,1 113,1 97,15 209,1 177,1 161,1 145,1 129,1 113,1 97,16 193,1 177,1
161,1 145,1 129,1 113,1 97,17 193,1 177,1 161,1 145,1 129,1 113,1 97,18 193,1 177,1 161,1 145,1
129,1 113,2 97,18 193,1 177,1 161,1 145,1 129,1 113,2 97,19 193,1 177,1 161,1 145,1 129,2 113,1
97,20 193,1 177,1 161,1 145,1 129,2 113,1 97,20 193,1 177,1 161,1 145,1 129,2 113,1 97,19 193,1
177,1 161,1 145,2 129,1 113,1 97,18 193,1 177,1 161,1 145,2 129,1 113,1 97,18 193,1 177,1 161,1
145,2 129,1 113,1 97,17 193,1 177,1 161,1 145,1 129,2 113,1 97,16 177,2 161,1 145,2 129,1 113,1
97,32 113,1 97,4 113,3 97,4 113,3 97,5 129,2 113,1 97,6 129,2 113,2 97,6 145,1 129,2 113,1 97,7
145,1 129,2 113,1 97,8 161,1 145,1 129,1 113,2 97,8 161,1 145,1 129,2 113,1 97,9 161,1 145,2
129,1 113,1 97,10 177,1 161,1 145,1 129,1 113,1 97,11 177,1 161,1 145,1 129,1 113,2 97,11 193,1
161,1 145,1 129,1 113,2 97,12 193,1 161,1 145,1 129,2 113,1 97,13 193,1 161,2 145,1 129,1 113,1
97,14 209,1 177,1 161,1 145,1 129,1 113,1 97,15 193,1 177,1 161,1 145,1 129,1 113,1 97,16 209,1
177,1 161,1 145,1 129,1 113,2 97,16 193,1 177,1 161,1 145,1 129,1 113,2 97,17 193,1 177,1 161,1
145,1 129,2 113,1 97,18 193,1 177,1 161,1 145,1 129,2 113,1 97,19 193,1 177,1 161,1 145,2 129,1
113,1 97,20 193,1 177,1 161,1 145,2 129,1 113,1 97,20 193,1 177,1 161,1 145,2 129,1 113,1 97,19
193,1 177,1 161,1 145,2 129,1 113,1 97,19 193,1 177,1 161,1 145,2 129,1 113,1 97,18 193,1 177,1
161,1 145,2 129,1 113,1 97,17 193,1 177,1 161,1 145,2 129,1 113,1 97,32 113,2 97,4 113,3 97,4
129,1 113,2 97,5 129,2 113,2 97,5 145,1 129,2 113,1 97,6 145,1 129,2 113,1 97,7 145,2 129,1
113,2 97,7 161,1 145,1 129,2 113,1 97,8 161,1 145,2 129,1 113,1 97,9 177,1 161,1 145,1 129,1
113,1 97,10 177,1 161,1 145,1 129,1 113,2 97,10 193,1 161,1 145,1 129,1 113,2 97,11 193,1 161,1
145,2 129,1 113,1 97,12 193,1 161,2 145,1 129,1 113,1 97,13 209,1 177,1 161,1 145,1 129,1 113,1
97,14 193,1 177,1 161,1 145,1 129,1 113,1 97,15 209,1 177,1 161,1 145,1 129,1 113,2 97,15 193,1
177,1 161,1 145,1 129,2 113,1 97,16 193,1 177,1 161,1 145,1 129,2 113,1 97,17 193,1 177,1 161,1
145,1 129,2 113,1 97,18 193,1 177,1 161,1 145,2 129,1 113,1 97,19 193,1 177,1 161,1 145,2 129,1
113,1 97,20 193,1 177,1 161,1 145,2 129,1 113,1 97,21 193,1 177,1 161,1 145,2 129,1 113,1 97,20
193,1 177,1 161,2 145,1 129,1 113,1 97,19 193,1 177,1 161,2 145,1 129,1 113,1 97,19 193,1 177,1
161,2 145,1 129,1 113,1 97,18 193,1 177,1 161,2 145,1 129,1 113,1 97,27 113,2 97,3 113,3 97,3
129,1 113,2 97,4 129,2 113,2 97,4 145,1 129,2 113,1 97,5 145,1 129,2 113,1 97,6 145,2 129,1
113,2 97,6 161,1 145,1 129,1 113,2 97,7 161,1 145,2 129,1 113,1 97,8 177,1 145,2 129,1 113,1
97,9 177,1 161,1 145,1 129,1 113,2 97,9 177,1 161,1 145,1 129,1 113,2 97,10 193,1 161,1 145,1
129,2 113,1 97,11 193,1 161,2 145,1 129,1 113,1 97,12 209,1 177,1 161,1 145,1 129,1 113,1 97,13
193,1 177,1 161,1 145,1 129,1 113,2 97,13 209,1 177,1 161,1 145,1 129,1 113,2 97,14 193,1 177,1
161,1 145,1 129,2 113,1 97,15 209,1 177,1 161,1 145,1 129,2 113,1 97,16 193,1 177,1 161,1 145,2
129,1 113,1 97,17 193,1 177,1 161,1 145,2 129,1 113,1 97,18 193,1 177,1 161,1 145,2 129,1 113,1
97,19 193,1 177,1 161,2 145,1 129,1 113,1 97,20 193,1 177,1 161,2 145,1 129,1 113,1 97,21 193,1
177,1 161,2 145,1 129,1 113,1 97,20 193,1 177,1 161,2 145,1 129,1 113,2 97,19 193,1 177,1 161,2
145,1 129,1 113,2 97,18 193,1 177,1 161,2 145,1 129,1 113,2 97,24 113,2 97,2 113,3 97,2 129,1
113,2 97,3 129,2 113,1 97,4 129,3 113,1 97,4 145,1 129,2 113,1 97,5 145,2 129,1 113,2 97,5 161,1
145,1 129,1 113,2 97,6 161,1 145,2 129,1 113,1 97,7 177,1 145,2 129,1 113,1 97,8 177,1 161,1
145,1 129,1 113,2 97,8 177,1 161,1 145,1 129,2 113,1 97,9 193,1 161,1 145,2 129,1 113,1 97,10
193,1 161,2 145,1 129,1 113,1 97,11 209,1 177,1 161,1 145,1 129,1 113,1 97,12 209,1 177,1 161,1
145,1 129,1 113,2 97,12 209,1 177,1 161,1 145,1 129,2 113,1 97,13 209,1 177,1 161,1 145,1 129,2
113,1 97,14 209,1 177,1 161,1 145,2 129,1 113,1 97,15 209,1 177,1 161,1 145,2 129,1 113,1 97,16
209,1 177,1 161,1 145,2 129,1 113,1 97,17 193,1 177,1 161,2 145,1 129,1 113,1 97,18 193,1 177,2
161,1 145,1 129,1 113,2 97,18 193,1 177,1 161,2 145,1 129,1 113,2 97,19 193,1 177,2 161,1 145,1
129,1 113,2 97,20 193,1 177,1 161,2 145,1 129,1 113,2 97,20 193,1 177,2 161,1 145,1 129,1 113,2
97,19 193,1 177,1 161,2 145,1 129,1 113,2 97,22 113,2 97,1 113,3 97,1 113,3 97,2 129,2 113,1
97,3 129,3 113,1 97,3 145,1 129,2 113,1 97,4 145,2 129,1 113,2 97,4 161,1 145,1 129,1 113,2 97,5
161,1 145,2 129,1 113,1 97,6 161,1 145,2 129,1 113,1 97,7 177,1 161,1 145,1 129,1 113,2 97,7
177,1 161,1 145,1 129,2 113,1 97,8 193,1 161,1 145,2 129,1 113,1 97,9 193,1 161,2 145,1 129,1
113,1 97,10 209,1 177,1 161,1 145,1 129,1 113,2 97,10 193,1 177,1 161,1 145,1 129,1 113,2 97,11
209,1 177,1 161,1 145,1 129,2 113,1 97,12 209,1 177,1 161,1 145,1 129,2 113,1 97,13 209,1 177,1
161,1 145,2 129,1 113,1 97,14 209,1 177,1 161,1 145,2 129,1 113,1 97,15 209,1 177,1 161,2 145,1
129,1 113,2 97,15 193,1 177,1 161,2 145,1 129,1 113,2 97,16 209,1 177,2 161,1 145,1 129,1 113,2
97,17 193,1 177,2 161,1 145,1 129,1 113,2 97,18 193,1 177,2 161,1 145,1 129,2 113,1 97,19 193,1
177,2 161,1 145,1 129,2 113,1 97,20 193,1 177,2 161,1 145,1 129,2 113,1 97,21 193,1 177,2 161,1
145,1 129,2 113,1 97,20 193,1 177,2 161,1 145,1 129,2 113,1 97,21 113,7 97,1 129,2 113,1 97,2
129,3 113,1 97,2 145,1 129,2 113,1 97,3 145,2 129,1 113,2 97,3 161,1 145,1 129,1 113,2 97,4
161,1 145,2 129,1 113,1 97,5 161,1 145,2 129,1 113,1 97,6 177,1 161,1 145,1 129,1 113,2 97,6
177,1 161,1 145,1 129,2 113,1 97,7 193,1 161,2 145,1 129,1 113,1 97,8 193,1 161,2 145,1 129,1
113,1 97,9 209,1 177,1 161,1 145,1 129,1 113,2 97,9 209,1 177,1 161,1 145,1 129,1 113,2 97,10
209,1 177,1 161,1 145,1 129,2 113,1 97,11 209,1 177,1 161,1 145,1 129,2 113,1 97,12 209,1 177,1
161,1 145,2 129,1 113,1 97,13 209,1 177,1 161,1 145,2 129,1 113,1 97,14 209,1 177,2 161,1 145,1
129,1 113,2 97,14 209,1 177,2 161,1 145,1 129,1 113,2 97,15 209,1 177,2 161,1 145,1 129,2 113,1
97,16 209,1 177,2 161,1 145,1 129,2 113,1 97,17 193,1 177,2 161,1 145,1 129,2 113,1 97,18 193,1
177,2 161,1 145,1 129,2 113,1 97,19 193,1 177,2 161,1 145,1 129,2 113,1 97,20 193,1 177,2 161,1
145,1 129,2 113,1 97,21 193,1 177,2 161,1 145,2 129,1 113,1 97,21 113,5 129,2 113,1 97,1 129,2
113,2 97,1 145,1 129,2 113,1 97,2 145,1 129,2 113,1 97,3 145,2 129,1 113,2 97,3 161,1 145,2
129,1 113,1 97,4 161,1 145,2 129,1 113,1 97,5 177,1 161,1 145,1 129,1 113,2 97,5 177,1 161,1
145,1 129,2 113,1 97,6 193,1 161,2 145,1 129,1 113,1 97,7 193,1 161,2 145,1 129,1 113,1 97,8
209,1 177,1 161,1 145,1 129,1 113,2 97,8 193,1 177,1 161,1 145,1 129,1 113,2 97,9 209,1 177,1
161,1 145,1 129,2 113,1 97,10 209,1 177,1 161,1 145,1 129,2 113,1 97,11 209,1 177,1 161,1 145,2
129,1 113,1 97,12 209,1 177,1 161,2 145,1 129,1 113,2 97,12 209,1 177,2 161,1 145,1 129,1 113,2
97,13 209,1 177,2 161,1 145,1 129,1 113,2 97,14 209,1 177,2 161,1 145,1 129,2 113,1 97,15 209,1
177,2 161,1 145,1 129,2 113,1 97,16 209,1 177,2 161,1 145,1 129,2 113,1 97,17 193,1 177,2 161,1
145,1 129,2 113,1 97,18 193,1 177,2 161,1 145,2 129,1 113,1 97,19 193,1 177,2 161,1 145,2 129,1
113,1 97,20 193,1 177,2 161,1 145,2 129,1 113,1 97,21 113,3 129,1 113,2 129,2 113,2 145,1 129,2
113,1 97,1 145,1 129,2 113,2 97,1 145,2 129,1 113,2 97,2 161,1 145,2 129,1 113,1 97,3 161,1
145,2 129,1 113,1 97,4 177,1 161,1 145,1 129,1 113,2 97,4 177,1 161,1 145,1 129,2 113,1 97,5
193,1 161,2 145,1 129,1 113,1 97,6 193,1 161,2 145,1 129,1 113,2 97,6 209,1 177,1 161,1 145,1
129,1 113,2 97,7 209,1 177,1 161,1 145,1 129,2 113,1 97,8 209,1 177,1 161,1 145,1 129,2 113,1
97,9 209,1 177,1 161,1 145,2 129,1 113,1 97,10 209,1 177,1 161,1 145,2 129,1 113,2 97,10 209,1
177,1 161,2 145,1 129,1 113,2 97,11 209,1 177,2 161,1 145,1 129,1 113,2 97,12 209,1 177,2 161,1
145,1 129,2 113,1 97,13 209,1 177,2 161,1 145,1 129,2 113,1 97,14 209,1 177,2 161,1 145,1 129,2
113,1 97,15 209,1 193,1 177,1 161,1 145,2 129,1 113,1 97,16 209,1 177,2 161,1 145,2 129,1 113,1
97,17 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,17 193,1 177,2 161,1 145,2 129,1 113,2 97,18
193,1 177,2 161,1 145,2 129,1 113,2 97,19 193,1 177,2 161,1 145,2 129,1 113,2 97,20 113,1 129,1
113,1 129,2 113,1 129,3 113,1 145,1 129,2 113,1 97,1 145,2 129,1 113,2 97,1 161,1 145,2 129,1
113,1 97,2 161,1 145,2 129,1 113,1 97,3 177,1 161,1 145,1 129,1 113,2 97,3 177,1 161,1 145,1
129,2 113,1 97,4 193,1 161,2 145,1 129,1 113,1 97,5 193,1 161,2 145,1 129,1 113,2 97,5 193,1
177,1 161,1 145,1 129,1 113,2 97,6 209,1 177,1 161,1 145,1 129,2 113,1 97,7 209,1 177,1 161,1
145,1 129,2 113,1 97,8 209,1 177,1 161,1 145,2 129,1 113,1 97,9 209,1 177,1 161,1 145,2 129,1
113,2 97,9 209,1 177,2 161,1 145,1 129,1 113,2 97,10 209,1 177,2 161,1 145,1 129,1 113,2 97,11
209,1 177,2 161,1 145,1 129,2 113,1 97,12 209,1 177,2 161,1 145,1 129,2 113,1 97,13 209,1 177,2
161,1 145,1 129,2 113,1 97,14 209,1 193,1 177,1 161,1 145,2 129,1 113,1 97,15 209,1 193,1 177,1
161,1 145,2 129,1 113,2 97,15 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,16 193,1 177,2 161,1
145,2 129,1 113,2 97,17 193,2 177,1 161,1 145,2 129,1 113,2 97,18 193,1 177,2 161,1 145,2 129,1
113,2 97,19 129,6 145,1 129,2 113,1 145,2 129,1 113,2 161,1 145,2 129,1 113,1 97,1 161,1 145,2
129,1 113,1 97,2 177,1 161,1 145,1 129,1 113,2 97,2 177,1 161,1 145,1 129,2 113,1 97,3 193,1
161,2 145,1 129,1 113,1 97,4 193,1 161,2 145,1 129,1 113,2 97,4 193,1 177,1 161,1 145,1 129,1
113,2 97,5 209,1 177,1 161,1 145,1 129,2 113,1 97,6 209,1 177,1 161,1 145,1 129,2 113,1 97,7
209,1 177,1 161,1 145,2 129,1 113,2 97,7 209,1 177,2 161,1 145,1 129,1 113,2 97,8 209,1 177,2
161,1 145,1 129,1 113,2 97,9 209,1 177,2 161,1 145,1 129,2 113,1 97,10 209,1 177,2 161,1 145,1
129,2 113,1 97,11 209,1 193,1 177,1 161,1 145,1 129,2 113,1 97,12 209,1 193,1 177,1 161,1 145,2
129,1 113,1 97,13 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,13 209,1 193,1 177,1 161,1 145,2
129,1 113,2 97,14 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,15 209,1 193,1 177,1 161,1 145,2
129,1 113,2 97,16 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,17 193,2 177,1 161,2 145,1 129,2
113,1 97,18 129,3 145,1 129,2 145,2 129,1 113,1 161,1 145,2 129,1 113,1 161,1 145,2 129,1 113,2
177,1 161,1 145,1 129,1 113,2 97,1 177,1 161,1 145,1 129,2 113,1 97,2 177,1 161,2 145,1 129,1
113,1 97,3 193,1 161,2 145,1 129,1 113,2 97,3 193,1 177,1 161,1 145,1 129,1 113,2 97,4 193,1
177,1 161,1 145,1 129,2 113,1 97,5 209,1 177,1 161,1 145,1 129,2 113,1 97,6 209,1 177,1 161,1
145,2 129,1 113,2 97,6 209,1 177,2 161,1 145,1 129,1 113,2 97,7 209,1 177,2 161,1 145,1 129,1
113,2 97,8 209,1 177,2 161,1 145,1 129,2 113,1 97,9 209,1 177,2 161,1 145,1 129,2 113,1 97,10
209,1 193,1 177,1 161,1 145,1 129,2 113,1 97,11 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,11
209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,12 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,13
209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,14 209,1 193,1 177,1 161,1 145,2 129,2 113,1 97,15
209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,16 193,2 177,1 161,2 145,1 129,2 113,1 97,17 193,2
177,1 161,2 145,1 129,2 113,1 97,18 129,1 145,1 129,1 145,2 129,1 161,1 145,2 129,1 161,1 145,2
129,1 113,1 161,2 145,1 129,1 113,2 177,1 161,1 145,1 129,2 113,1 97,1 177,1 161,2 145,1 129,1
113,1 97,2 193,1 161,2 145,1 129,1 113,2 97,2 193,1 177,1 161,1 145,1 129,1 113,2 97,3 209,1
177,1 161,1 145,1 129,2 113,1 97,4 209,1 177,1 161,1 145,2 129,1 113,1 97,5 209,1 177,1 161,1
145,2 129,1 113,2 97,5 209,1 177,2 161,1 145,1 129,1 113,2 97,6 209,1 177,2 161,1 145,1 129,2
113,1 97,7 209,1 193,1 177,1 161,1 145,1 129,2 113,1 97,8 209,1 193,1 177,1 161,1 145,1 129,2
113,1 97,9 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,9 209,1 193,1 177,1 161,1 145,2 129,1
113,2 97,10 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,11 209,1 193,1 177,1 161,1 145,2 129,1
113,2 97,12 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,13 209,1 193,1 177,1 161,2 145,1 129,2
113,1 97,14 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,15 209,1 193,1 177,1 161,2 145,1 129,2
113,1 97,16 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,17 145,3 161,1 145,2 161,1 145,2 129,1
161,1 145,2 129,1 113,1 177,1 161,1 145,1 129,2 113,1 177,1 161,2 145,1 129,1 113,1 97,1 193,1
161,2 145,1 129,1 113,2 97,1 193,1 177,1 161,1 145,1 129,1 113,2 97,2 193,1 177,1 161,1 145,1
129,2 113,1 97,3 209,1 177,1 161,1 145,2 129,1 113,2 97,3 209,1 177,1 161,1 145,2 129,1 113,2
97,4 209,1 177,2 161,1 145,1 129,1 113,2 97,5 209,1 177,2 161,1 145,1 129,2 113,1 97,6 209,1
193,1 177,1 161,1 145,1 129,2 113,1 97,7 209,1 193,1 177,1 161,1 145,1 129,2 113,1 97,8 209,1
193,1 177,1 161,1 145,2 129,1 113,2 97,8 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,9 209,1
193,1 177,1 161,1 145,2 129,1 113,2 97,10 209,1 193,1 177,1 161,1 145,2 129,2 113,1 97,11 209,1
193,1 177,1 161,2 145,1 129,2 113,1 97,12 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,13 209,1
193,1 177,1 161,2 145,1 129,2 113,1 97,14 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,15 209,1
193,1 177,1 161,2 145,1 129,2 113,2 97,15 145,3 161,1 145,2 161,1 145,2 129,1 177,1 161,1 145,1
129,2 177,1 161,2 145,1 129,1 113,1 193,1 161,2 145,1 129,1 113,2 193,1 177,1 161,1 145,1 129,2
113,1 97,1 193,1 177,1 161,1 145,1 129,2 113,1 97,2 209,1 177,1 161,1 145,2 129,1 113,2 97,2
209,1 177,1 161,1 145,2 129,1 113,2 97,3 209,1 177,2 161,1 145,1 129,1 113,2 97,4 209,1 177,2
161,1 145,1 129,2 113,1 97,5 225,1 193,1 177,1 161,1 145,1 129,2 113,1 97,6 209,1 193,1 177,1
161,1 145,1 129,2 113,2 97,6 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,7 209,1 193,1 177,1
161,1 145,2 129,1 113,2 97,8 209,1 193,1 177,1 161,1 145,2 129,2 113,1 97,9 209,1 193,1 177,1
161,2 145,1 129,2 113,1 97,10 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,11 209,1 193,1 177,1
161,2 145,1 129,2 113,1 97,12 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,12 209,1 193,1 177,1
161,2 145,1 129,2 113,2 97,13 209,1 193,1 177,1 161,2 145,2 129,1 113,2 97,14 209,1 193,1 177,1
161,2 145,2 129,1 113,2 97,15 145,1 161,1 145,1 161,1 145,2 177,1 161,1 145,1 129,1 177,1 161,2
145,1 129,1 177,1 161,2 145,1 129,1 113,1 193,1 161,2 145,1 129,2 113,1 193,1 177,1 161,1 145,1
129,2 113,1 97,1 209,1 177,1 161,1 145,2 129,1 113,2 97,1 209,1 177,1 161,2 145,1 129,1 113,2
97,2 209,1 177,2 161,1 145,1 129,1 113,2 97,3 209,1 177,2 161,1 145,1 129,2 113,1 97,4 209,1
193,1 177,1 161,1 145,1 129,2 113,2 97,4 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,5 209,1
193,1 177,1 161,1 145,2 129,1 113,2 97,6 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,7 209,1
193,1 177,1 161,2 145,1 129,2 113,1 97,8 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,9 209,1
193,1 177,1 161,2 145,1 129,2 113,1 97,10 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,10 209,1
193,1 177,1 161,2 145,1 129,2 113,2 97,11 209,1 193,1 177,1 161,2 145,2 129,1 113,2 97,12 209,1
193,1 177,2 161,1 145,2 129,1 113,2 97,13 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,14 161,2
145,1 177,1 161,1 145,1 177,1 161,2 145,1 193,1 161,2 145,1 129,1 193,1 177,1 161,1 145,1 129,2
193,1 177,1 161,1 145,1 129,2 113,1 209,1 177,1 161,1 145,2 129,1 113,2 209,1 177,1 161,2 145,1
129,1 113,2 97,1 209,1 177,2 161,1 145,1 129,2 113,1 97,2 209,1 177,2 161,1 145,1 129,2 113,1
97,3 225,1 193,1 177,1 161,1 145,1 129,2 113,2 97,3 209,1 193,1 177,1 161,1 145,2 129,1 113,2
97,4 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,5 209,1 193,1 177,1 161,1 145,2 129,2 113,1
97,6 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,7 209,1 193,1 177,1 161,2 145,1 129,2 113,1
97,8 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,8 209,1 193,1 177,1 161,2 145,1 129,2 113,2
97,9 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,10 209,1 193,1 177,2 161,1 145,2 129,1 113,2
97,11 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,12 209,1 193,1 177,2 161,1 145,2 129,1 113,2
97,13 161,1 177,1 161,1 177,1 161,2 177,1 161,2 145,1 193,1 161,2 145,1 129,1 193,1 177,1 161,1
145,1 129,2 209,1 177,1 161,1 145,2 129,1 113,1 209,1 177,2 161,1 145,1 129,1 113,2 209,1 177,2
161,1 145,1 129,2 113,1 97,1 209,1 177,2 161,1 145,1 129,2 113,1 97,2 225,1 193,1 177,1 161,1
145,1 129,2 113,2 97,2 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,3 209,1 193,1 177,1 161,1
145,2 129,1 113,2 97,4 209,1 193,1 177,1 161,1 145,2 129,2 113,1 97,5 209,1 193,1 177,1 161,2
145,1 129,2 113,1 97,6 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,6 209,1 193,1 177,2 161,1
145,1 129,2 113,2 97,7 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,8 209,1 193,1 177,2 161,1
145,2 129,1 113,2 97,9 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,10 209,1 193,1 177,2 161,1
145,2 129,2 113,1 97,11 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,12 209,1 193,1 177,2 161,1
145,2 129,2 113,1 97,13 177,2 161,1 177,1 161,2 193,1 177,1 161,1 145,1 193,1 177,1 161,1 145,1
129,1 209,1 177,1 161,1 145,2 129,1 209,1 177,2 161,1 145,1 129,1 113,1 209,1 177,2 161,1 145,1
129,2 113,1 209,1 177,2 161,1 145,1 129,2 113,2 225,1 193,1 177,1 161,1 145,2 129,1 113,2 97,1
209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,2 225,1 193,1 177,1 161,1 145,2 129,1 113,2 97,3
209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,4 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,4
209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,5 209,1 193,1 177,2 161,1 145,1 129,2 113,2 97,6
209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,7 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,8
209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,9 209,1 193,2 177,1 161,1 145,2 129,2 113,1 97,10
209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,11 209,1 193,2 177,1 161,1 145,2 129,2 113,2 97,11
177,2 161,1 193,1 177,1 161,1 193,1 177,1 161,1 145,1 209,1 177,1 161,1 145,2 209,1 177,2 161,1
145,1 129,1 209,1 177,2 161,1 145,1 129,2 209,1 177,2 161,1 145,1 129,2 113,1 225,1 193,1 177,1
161,1 145,2 129,1 113,2 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,1 225,1 193,1 177,1 161,1
145,2 129,2 113,1 97,2 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,3 209,1 193,1 177,1 161,2
145,1 129,2 113,2 97,3 209,1 193,1 177,2 161,1 145,1 129,2 113,2 97,4 209,1 193,1 177,2 161,1
145,2 129,1 113,2 97,5 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,6 209,1 193,2 177,1 161,1
145,2 129,2 113,1 97,7 209,1 193,2 177,1 161,1 145,2 129,2 113,1 97,8 209,1 193,2 177,1 161,1
145,2 129,2 113,1 97,9 209,1 193,2 177,1 161,1 145,2 129,2 113,2 97,9 209,1 193,2 177,1 161,2
145,1 129,2 113,2 97,10 209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,11 193,2 177,1 193,1 177,1
161,1 209,1 177,1 161,2 209,1 177,2 161,1 145,1 209,1 177,2 161,1 145,1 129,1 209,1 193,1 177,1
161,1 145,1 129,2 225,1 193,1 177,1 161,1 145,2 129,1 113,1 225,1 193,1 177,1 161,1 145,2 129,1
113,2 225,1 193,1 177,1 161,2 145,1 129,2 113,1 97,1 209,1 193,1 177,1 161,2 145,1 129,2 113,2
97,1 225,1 193,1 177,1 161,2 145,1 129,2 113,2 97,2 209,1 193,1 177,2 161,1 145,1 129,2 113,2
97,3 209,1 193,2 177,1 161,1 145,2 129,1 113,2 97,4 209,1 193,2 177,1 161,1 145,2 129,1 113,2
97,5 209,1 193,2 177,1 161,1 145,2 129,2 113,1 97,6 209,1 193,2 177,1 161,1 145,2 129,2 113,1
97,7 209,1 193,2 177,1 161,1 145,2 129,2 113,2 97,7 209,1 193,2 177,1 161,2 145,1 129,2 113,2
97,8 209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,9 209,1 193,2 177,1 161,2 145,1 129,2 113,2
97,10 193,2 177,1 209,1 177,1 161,1 209,1 177,2 161,1 209,1 177,2 161,1 145,1 209,1 177,2 161,1
145,1 129,1 225,1 193,1 177,1 161,1 145,2 129,1 209,1 193,1 177,1 161,1 145,2 129,1 113,1 225,1
193,1 177,1 161,2 145,1 129,2 113,1 209,1 193,1 177,1 161,2 145,1 129,2 113,2 225,1 193,1 177,2
161,1 145,1 129,2 113,2 97,1 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,2 209,1 193,2 177,1
161,1 145,2 129,1 113,2 97,3 209,1 193,2 177,1 161,1 145,2 129,2 113,1 97,4 209,1 193,2 177,1
161,1 145,2 129,2 113,1 97,5 209,1 193,2 177,1 161,1 145,2 129,2 113,2 97,5 209,1 193,2 177,1
161,2 145,1 129,2 113,2 97,6 209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,7 209,1 193,2 177,1
161,2 145,1 129,2 113,2 97,8 209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,9 193,1 209,1 177,1
209,1 177,2 209,1 177,2 161,1 209,1 193,1 177,1 161,1 145,1 225,1 193,1 177,1 161,1 145,2 225,1
193,1 177,1 161,1 145,2 129,1 225,1 193,1 177,1 161,2 145,1 129,2 209,1 193,1 177,1 161,2 145,1
129,2 113,1 225,1 193,2 177,1 161,1 145,1 129,2 113,2 209,1 193,2 177,1 161,1 145,2 129,1 113,2
97,1 209,1 193,2 177,1 161,1 145,2 129,2 113,1 97,2 209,1 193,2 177,1 161,1 145,2 129,2 113,1
97,3 209,1 193,2 177,1 161,1 145,2 129,2 113,2 97,3 209,1 193,2 177,1 161,1 145,2 129,2 113,2
97,4 209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,5 209,1 193,2 177,1 161,2 145,1 129,2 113,2
97,6 209,1 193,2 177,1 161,2 145,2 129,1 113,2 97,7 209,1 193,2 177,1 161,2 145,2 129,1 113,2
97,8 209,1 193,2 177,1 161,2 145,2 129,2 113,1 97,9 209,2 177,1 209,1 177,2 209,1 193,1 177,1
161,1 225,1 193,1 177,1 161,1 145,1 209,1 193,1 177,1 161,2 145,1 225,1 193,1 177,1 161,2 145,1
129,1 209,1 193,1 177,1 161,2 145,1 129,2 225,1 193,2 177,1 161,1 145,1 129,2 113,1 209,1 193,2
177,1 161,1 145,2 129,1 113,2 209,1 193,2 177,1 161,1 145,2 129,2 113,1 97,1 209,1 193,2 177,1
161,1 145,2 129,2 113,2 97,1 209,1 193,2 177,1 161,1 145,2 129,2 113,2 97,2 209,1 193,2 177,1
161,2 145,1 129,2 113,2 97,3 209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,4 209,1 193,2 177,1
161,2 145,1 129,2 113,2 97,5 209,1 193,2 177,1 161,2 145,2 129,1 113,2 97,6 209,1 193,2 177,1
161,2 145,2 129,2 113,1 97,7 209,1 193,2 177,1 161,2 145,2 129,2 113,1 97,8 209,2 177,1 209,1
193,1 177,1 225,1 193,1 177,1 161,1 225,1 193,1 177,1 161,2 225,1 193,1 177,1 161,2 145,1 225,1
193,1 177,2 161,1 145,1 129,1 225,1 193,2 177,1 161,1 145,2 129,1 209,1 193,2 177,1 161,1 145,2
129,1 113,1 209,1 193,2 177,1 161,1 145,2 129,2 113,1 209,1 193,2 177,1 161,1 145,2 129,2 113,2
209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,1 209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,2
209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,3 209,1 193,2 177,1 161,2 145,2 129,1 113,2 97,4
209,1 193,2 177,1 161,2 145,2 129,2 113,1 97,5 209,1 193,2 177,1 161,2 145,2 129,2 113,1 97,6
209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,6 209,2 193,1 225,1 193,1 177,1 209,1 193,1 177,1
161,1 225,1 193,1 177,1 161,2 209,1 193,1 177,2 161,1 145,1 225,1 193,2 177,1 161,1 145,2 209,1
193,2 177,1 161,1 145,2 129,1 209,1 193,2 177,1 161,1 145,2 129,2 209,1 193,2 177,1 161,1 145,2
129,2 113,1 209,1 193,2 177,1 161,2 145,1 129,2 113,2 209,1 193,2 177,1 161,2 145,1 129,2 113,2
97,1 209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,2 209,1 193,2 177,1 161,2 145,2 129,1 113,2
97,3 209,1 193,2 177,1 161,2 145,2 129,2 113,1 97,4 209,1 193,2 177,1 161,2 145,2 129,2 113,2
97,4 209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,5 209,1 193,2 177,1 161,2 145,2 129,2 113,2
97,6 209,2 193,1 209,1 193,1 177,1 209,1 193,1 177,1 161,1 209,1 193,1 177,2 161,1 209,1 193,2
177,1 161,1 145,1 209,1 193,2 177,1 161,1 145,2 209,1 193,2 177,1 161,1 145,2 129,1 209,1 193,2
177,1 161,1 145,2 129,2 209,1 193,2 177,1 161,2 145,1 129,2 113,1 209,1 193,2 177,1 161,2 145,1
129,2 113,2 209,1 193,2 177,1 161,2 145,2 129,1 113,2 97,1 209,1 193,2 177,1 161,2 145,2 129,2
113,1 97,2 209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,2 209,1 193,2 177,1 161,2 145,2 129,2
113,2 97,3 209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,4 209,1 193,2 177,1 161,2 145,2 129,2
113,2 97,5 225,1 209,1 193,1 209,1 193,1 177,1 209,1 193,2 177,1 209,1 193,2 177,1 161,1 209,1
193,2 177,1 161,1 145,1 209,1 193,2 177,1 161,1 145,2 209,1 193,2 177,1 161,2 145,1 129,1 209,1
193,2 177,1 161,2 145,1 129,2 209,1 193,2 177,1 161,2 145,1 129,2 113,1 209,1 193,2 177,1 161,2
145,2 129,2 113,1 209,1 193,2 177,1 161,2 145,2 129,2 113,2 209,1 193,2 177,1 161,2 145,2 129,2
113,2 97,1 209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,2 209,1 193,2 177,1 161,2 145,2 129,2
113,2 97,3 209,1 193,2 177,2 161,1 145,2 129,2 113,2 97,4 209,1 193,2 177,2 161,1 145,2 129,2
113,2 97,5 225,2 193,1 225,1 193,2 209,1 193,2 177,1 209,1 193,2 177,1 161,1 209,1 193,2 177,1
161,2 209,1 193,2 177,1 161,2 145,1 209,1 193,2 177,1 161,2 145,1 129,1 209,1 193,2 177,1 161,2
145,2 129,1 209,1 193,2 177,1 161,2 145,2 129,2 209,1 193,2 177,1 161,2 145,2 129,2 113,1 209,1
193,2 177,1 161,2 145,2 129,2 113,2 209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,1 209,1 193,2
177,2 161,1 145,2 129,2 113,2 97,2 209,1 193,2 177,2 161,1 145,2 129,2 113,2 97,3 209,1 193,2
177,2 161,1 145,2 129,2 113,2 97,4 225,2 193,1 225,1 193,2 225,1 193,2 177,1 225,1 193,2 177,1
161,1 209,1 193,2 177,1 161,2 209,1 193,2 177,1 161,2 145,1 209,1 193,2 177,1 161,2 145,2 209,1
193,2 177,1 161,2 145,2 129,1 209,1 193,2 177,1 161,2 145,2 129,2 209,1 193,2 177,2 161,1 145,2
129,2 113,1 209,1 193,2 177,2 161,1 145,2 129,2 113,2 209,1 193,2 177,2 161,1 145,2 129,2 113,2
97,1 209,1 193,2 177,2 161,1 145,2 129,2 113,2 97,2 209,1 193,2 177,2 161,2 145,1 129,2 113,2
97,3 209,1 193,2 177,2 161,2 145,2 129,2 113,2 97,3 481,1 337,1 481,1 97,1 273,1 481,1 129,1
225,1 273,1 257,1 129,1 209,1 225,1 193,1 33,1 145,1 193,1 209,1 177,1 97,1 17,1 145,1 193,2
161,1 113,1 17,2 145,1 177,2 161,1 129,1 65,1 17,1 1,1 145,1 177,2 161,1 129,1 81,1 17,2 1,1
145,1 177,2 161,1 129,1 97,1 33,1 17,1 1,2 145,1 161,2 145,1 129,1 97,1 65,1 17,1 1,3 145,1
161,2 145,1 129,1 113,1 81,1 33,1 17,1 1,3 145,1 161,2 145,1 129,1 113,1 81,1 49,1 17,1 1,4
145,1 161,2 145,1 129,1 113,1 81,1 49,1 17,2 1,4 145,1 161,1 145,2 129,1 113,1 97,1 65,1 33,1
17,1 1,5 145,4 129,1 113,1 97,1 65,1 33,1 17,1 1,6 145,3 129,2 113,1 97,1 65,1 49,1 17,2 1,6
145,3 129,2 113,1 97,1 81,1 49,1 17,2 1,7 145,3 129,2 113,1 97,1 81,1 49,1 33,1 17,1 1,8 145,3
129,1 113,2 97,1 81,1 65,1 33,1 17,1 1,9 241,1 225,1 193,1 225,1 193,2 225,1 193,2 177,1 225,1
193,2 177,1 161,1 225,1 193,2 177,1 161,2 209,1 193,2 177,1 161,2 145,1 209,1 193,2 177,2 161,1
145,2 209,1 193,2 177,2 161,1 145,2 129,1 209,1 193,2 177,2 161,1 145,2 129,2 209,1 193,2 177,2
161,1 145,2 129,2 113,1 209,1 193,2 177,2 161,2 145,1 129,2 113,2 209,1 193,2 177,2 161,2 145,2
129,2 113,2 209,1 193,2 177,2 161,2 145,2 129,2 113,2 97,1 209,1 193,2 177,2 161,2 145,2 129,2
113,2 97,2 481,1 417,1 481,1 161,1 385,1 481,1 177,1 273,1 369,2 177,1 241,1 273,1 257,1 241,1
177,1 225,1 241,1 225,1 193,1 113,1 177,1 209,1 225,1 209,1 177,1 129,1 17,1 177,1 209,2 193,1
177,1 129,1 49,1 17,1 161,1 193,2 177,1 161,1 129,1 81,1 17,1 1,1 161,1 193,2 177,1 161,1 129,1
97,1 33,1 17,1 1,1 161,1 177,3 161,1 129,1 97,1 49,1 17,1 1,2 161,1 177,2 161,2 129,1 113,1 65,1
17,2 1,2 161,1 177,2 161,1 145,1 129,1 113,1 81,1 33,1 17,1 1,3 161,1 177,1 161,2 145,1 129,1
113,1 81,1 49,1 17,1 1,4 161,4 145,1 129,1 113,1 81,1 49,1 17,2 1,4 161,3 145,2 129,1 113,1 97,1
65,1 33,1 17,1 1,5 161,3 145,2 129,1 113,1 97,1 65,1 33,1 17,1 1,6 145,1 161,2 145,1 129,2 113,1
97,1 65,1 49,1 17,2 1,6 145,1 161,1 145,2 129,2 113,1 97,1 81,1 49,1 17,2 1,7 145,4 129,2 113,1
97,1 81,1 49,1 33,1 17,1 1,8 145,4 129,1 113,2 97,1 81,1 65,1 33,1 17,1 1,9 241,1 225,1 209,1
225,1 209,1 193,1 225,1 209,1 193,1 177,1 225,1 209,1 193,1 177,2 225,1 209,1 193,1 177,2 161,1
225,1 209,1 193,1 177,2 161,1 145,1 209,2 193,1 177,2 161,1 145,2 209,2 193,1 177,2 161,2 145,1
129,1 209,2 193,1 177,2 161,2 145,1 129,2 209,2 193,1 177,2 161,2 145,2 129,2 209,1 193,2 177,2
161,2 145,2 129,2 113,1 209,1 193,2 177,2 161,2 145,2 129,2 113,2 209,1 193,2 177,2 161,2 145,2
129,2 113,2 97,1 209,1 193,2 177,2 161,2 145,2 129,2 113,2 97,2 481,1 433,1 481,1 209,1 417,1
481,1 209,1 353,1 417,2 193,1 273,1 337,2 321,1 193,1 241,1 273,1 257,2 241,1 193,1 241,3 225,1
209,1 145,1 193,1 225,3 209,1 193,1 145,1 33,1 193,1 209,1 225,1 209,1 193,1 177,1 145,1 81,1
17,1 177,1 209,2 193,2 161,1 145,1 97,1 17,2 177,1 193,3 177,1 161,1 145,1 97,1 49,1 17,1 1,1
177,1 193,2 177,2 161,1 145,1 113,1 65,1 17,1 1,2 177,1 193,2 177,1 161,2 129,1 113,1 81,1 17,2
1,2 177,4 161,1 145,1 129,1 113,1 81,1 33,1 17,1 1,3 161,1 177,3 161,1 145,1 129,1 113,1 81,1
49,1 17,1 1,4 161,1 177,2 161,2 145,1 129,1 113,1 81,1 65,1 17,2 1,4 161,1 177,1 161,2 145,2
129,1 113,1 97,1 65,1 33,1 17,1 1,5 161,4 145,2 129,1 113,1 97,1 65,1 33,1 17,1 1,6 161,4 145,1
129,2 113,1 97,1 65,1 49,1 17,2 1,6 161,3 145,2 129,2 113,1 97,1 81,1 49,1 17,2 1,7 161,3 145,2
129,1 113,2 97,1 81,1 49,1 33,1 17,1 1,8 481,1 337,1 225,1 289,1 225,1 209,1 273,1 225,1 209,1
193,1 257,1 225,1 209,1 193,1 177,1 257,1 225,1 209,1 193,1 177,2 241,1 225,1 209,1 193,1 177,2
161,1 241,1 209,2 193,1 177,2 161,1 145,1 241,1 209,2 193,1 177,2 161,1 145,2 225,1 209,2 193,1
177,2 161,1 145,2 129,1 225,1 209,2 193,1 177,2 161,2 145,1 129,2 225,1 209,2 193,1 177,2 161,2
145,2 129,2 225,1 209,2 193,1 177,2 161,2 145,2 129,2 113,1 225,1 209,2 193,1 177,2 161,2 145,2
129,2 113,2 1,362 -1,1 1,35 -1,1 1,15 -1,1 1,14 -1,1 1,13 -1,1 1,12 -1,1 1,11 -1,1 1,11 -1,1
1,89 113,5 129,1 113,2 129,315 -129,1 129,21 -129,1 129,19 -129,1 129,18 -145,1 129,17 -161,1
129,16 -161,1 129,15 -177,1 129,14 -177,1 129,13 -177,1 129,12 193,1 129,11 193,1 129,10 161,1
129,9 161,1 129,9 145,1 129,65 113,5 129,1 113,2 129,2 113,2 129,3 113,2 129,214 145,1 129,21
145,1 129,22 -129,1 129,23 -129,1 129,22 -145,1 129,21 -145,1 129,20 -161,1 129,19 -161,1 129,18
-177,1 129,16 -177,1 129,15 -177,1 129,14 -177,1 129,13 193,1 129,13 193,1 129,12 193,1 129,11
177,1 129,10 177,1 129,9 161,1 129,8 161,1 129,8 145,1 129,51 113,5 129,1 113,2 129,2 113,2
129,3 113,2 129,4 113,2 129,5 113,2 129,6 113,2 129,7 113,1 129,125 -129,1 129,18 -129,1 129,19
-129,1 129,20 -129,1 145,1 129,20 -129,1 145,1 129,21 -145,1 145,1 129,22 -145,1 145,1 129,22
-161,1 145,1 129,21 -161,1 145,1 129,20 -177,1 161,1 129,18 -177,1 161,1 129,17 -177,1 161,1
129,16 -177,1 161,1 129,15 -193,1 145,1 129,14 193,1 145,1 129,13 193,1 145,1 129,12 193,1 145,1
129,11 193,1 145,1 129,10 177,1 129,11 177,1 129,10 177,1 129,9 177,1 129,8 161,1 129,8 145,1
129,7 145,1 129,40 113,2 97,1 113,1 97,1 113,2 97,1 129,2 113,2 129,3 113,2 129,4 113,2 129,5
113,2 129,6 113,2 129,7 113,2 129,8 113,2 129,9 113,2 129,10 113,2 129,11 113,1 -129,1 129,12
-129,2 129,13 -129,2 129,14 -129,2 129,15 -129,2 129,16 -129,1 -145,1 129,17 -129,1 -145,1
129,18 -129,1 -145,1 129,19 -145,2 129,20 -145,1 161,1 129,21 -161,1 161,1 129,22 -161,1 161,1
129,23 -161,1 161,1 129,21 -161,1 161,1 129,20 -177,1 161,1 129,19 -177,1 161,1 129,18 -177,1
161,1 129,17 -177,1 161,1 129,16 -193,1 161,1 129,15 193,1 161,1 129,14 193,1 161,1 129,13 193,1
145,1 129,12 193,1 145,1 129,11 177,1 145,1 129,10 177,1 145,1 129,9 177,1 129,10 177,1 129,9
161,1 129,8 161,1 129,7 145,1 129,7 145,1 129,32 97,5 113,1 97,2 113,1 129,1 97,2 113,1 129,2
97,1 -129,1 129,4 97,1 -129,1 129,5 97,1 -129,1 129,6 97,1 -129,1 129,7 -129,2 129,8 -129,2
129,9 -129,2 129,10 -129,2 129,11 -129,2 129,12 -129,2 129,13 -129,1 -145,1 129,14 -129,1 -145,1
129,15 -129,1 -145,1 129,16 -129,1 -145,1 129,17 -145,1 -161,1 129,18 -145,1 -161,1 129,19
-145,1 -161,1 129,20 -161,2 129,21 -161,2 129,22 -161,1 161,1 129,23 -177,1 161,1 129,22 -177,1
161,1 129,21 -177,1 161,1 129,20 -177,1 161,1 129,18 -177,1 161,1 129,17 -177,1 161,1 129,16
193,1 161,1 129,15 193,1 161,1 129,14 193,1 161,1 129,13 193,1 161,1 129,12 193,1 161,1 129,11
177,1 145,1 129,11 177,1 145,1 129,10 177,1 145,1 129,9 177,1 145,1 129,8 161,1 129,9 161,1
129,8 161,1 129,7 161,1 129,7 145,1 129,23 97,2 -129,1 97,1 -129,1 113,1 97,1 -129,1 113,1 129,1
97,1 -129,1 113,1 129,2 97,1 -129,1 113,1 129,3 -129,2 129,5 -129,2 129,6 -129,2 129,7 -129,2
129,8 -129,2 129,9 -129,2 129,10 -129,2 129,11 -129,1 -145,1 129,12 -129,1 -145,1 129,13 -129,1
-145,1 129,14 -129,1 -145,1 129,15 -129,1 -145,1 129,16 -145,1 -161,1 129,17 -145,1 -161,1
129,18 -145,1 -161,1 129,19 -161,2 129,20 -161,2 129,21 -161,1 161,1 129,22 -161,1 161,1 129,23
-177,1 161,1 129,23 -177,1 161,1 129,21 -177,1 161,1 129,20 -177,1 161,1 129,19 193,1 161,1
129,18 193,1 161,1 129,17 193,1 161,1 129,16 177,1 161,1 129,15 193,1 161,1 129,14 177,1 161,1
129,13 177,1 161,1 129,12 177,1 161,1 129,11 177,1 145,1 129,10 177,1 145,1 129,10 177,1 145,1
129,9 161,1 145,1 129,8 161,1 129,8 161,1 129,8 161,1 129,7 145,1 129,6 145,1 129,12 97,2 -129,1
97,1 -129,1 113,1 81,1 -113,1 113,1 129,1 -129,2 113,1 129,2 -129,2 113,1 129,3 -129,2 129,5
-129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,1 -145,1 129,11 -129,1
-145,1 129,12 -129,1 -145,1 129,13 -129,1 -145,1 129,14 -129,1 -145,1 129,15 -129,1 -145,1
129,16 -145,1 -161,1 129,17 -145,1 -161,1 129,18 -145,1 -161,1 129,19 -161,1 161,1 129,20 -161,1
161,1 129,21 -161,1 161,1 129,22 -161,1 161,1 129,23 -161,1 161,1 129,23 -161,1 161,1 129,22
193,1 161,1 129,21 177,1 161,1 129,19 177,1 161,1 129,18 177,1 161,1 129,17 177,1 161,1 129,16
177,1 161,1 129,15 177,1 161,1 129,14 177,1 161,1 129,13 177,1 161,1 129,12 177,1 161,1 129,12
177,1 145,1 129,11 177,1 145,1 129,10 177,1 145,1 129,9 161,1 145,1 129,8 161,1 129,9 161,1
129,8 161,1 129,7 145,1 129,7 145,1 129,6 81,2 -129,3 113,1 -129,1 -113,1 113,1 129,1 -129,1
-113,1 113,1 129,2 -129,1 -113,1 113,1 129,3 -129,2 113,1 129,4 -129,2 129,6 -129,2 129,7 -129,2
129,8 -129,2 129,9 -129,1 -145,1 129,10 -129,1 -145,1 129,11 -129,1 -145,1 129,12 -129,1 -145,1
129,13 -129,1 -145,1 129,14 -129,1 -145,1 129,15 -145,2 129,16 -145,2 129,17 -145,1 -161,1
129,18 -145,1 161,1 129,19 -145,1 161,1 129,20 -161,1 161,1 129,21 -161,1 161,1 129,22 177,1
161,1 129,23 177,1 161,1 129,23 177,1 161,1 129,22 177,1 161,1 129,21 177,1 161,1 129,20 177,1
161,1 129,19 177,1 161,1 129,18 177,1 161,1 129,17 177,1 161,1 129,16 177,1 161,1 129,15 177,1
161,1 129,14 177,1 161,1 129,13 177,1 145,1 129,12 177,1 145,1 129,11 161,1 145,1 129,10 161,1
145,1 129,10 161,1 145,1 129,9 161,1 145,1 129,8 161,1 129,9 161,1 129,8 145,1 129,7 81,1 -129,4
97,1 -129,1 -113,1 113,1 129,1 -129,1 -113,1 113,1 129,2 -129,2 113,1 129,3 -129,2 113,1 129,4
-129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2 129,9 -129,1 -145,1 129,10 -129,1 -145,1 129,11
-129,1 -145,1 129,12 -129,1 -145,1 129,13 -129,1 -145,1 129,14 -129,1 -145,1 129,15 -145,2
129,16 -145,1 161,1 129,17 -145,1 161,1 129,18 -145,1 161,1 129,19 -145,1 161,1 129,20 177,1
161,1 129,21 177,1 161,1 129,22 161,2 129,23 177,1 161,1 129,24 161,2 129,23 177,1 161,1 129,21
177,1 161,1 129,20 177,1 161,1 129,19 177,1 161,1 129,18 177,1 161,1 129,17 177,1 161,1 129,16
177,1 161,1 129,15 177,1 161,1 129,14 177,1 145,1 129,13 161,1 145,1 129,12 161,1 145,1 129,12
161,1 145,1 129,11 161,1 145,1 129,10 161,1 145,1 129,9 161,1 145,1 129,9 161,1 129,9 145,1
129,8 -129,7 -113,1 -129,1 129,1 -129,2 113,1 129,2 -129,2 113,1 129,3 -129,2 129,5 -129,2 129,6
-129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,1 -145,1 129,11 -129,1 -145,1 129,12
-129,1 -145,1 129,13 -129,1 -145,1 129,14 -129,1 -145,1 129,15 -129,1 161,1 129,16 -145,1 161,1
129,17 -145,1 161,1 129,18 161,1 145,1 129,19 161,1 145,1 129,20 161,2 129,21 161,2 129,22 161,2
129,23 161,2 129,24 161,2 129,23 161,2 129,22 161,2 129,21 161,2 129,20 161,2 129,18 161,2
129,17 161,2 129,16 161,2 129,15 161,1 145,1 129,15 161,1 145,1 129,14 161,1 145,1 129,13 161,1
145,1 129,12 161,1 145,1 129,11 161,1 145,1 129,10 161,1 145,1 129,10 161,1 145,1 129,9 145,1
129,9 -129,9 129,1 -129,3 129,2 -129,3 129,3 -129,2 129,5 -129,2 129,6 -129,2 129,7 -129,2 129,8
-129,2 129,9 -129,2 129,10 -129,1 -145,1 129,11 -129,1 -145,1 129,12 -129,1 -145,1 129,13 -129,1
-145,1 129,14 -129,1 161,1 129,15 -129,1 145,1 129,16 161,1 145,1 129,17 161,1 145,1 129,18
161,1 145,1 129,19 161,1 145,1 129,20 161,1 145,1 129,21 161,1 145,1 129,22 161,1 145,1 129,23
161,2 129,24 161,2 129,24 161,2 129,22 161,2 129,21 161,2 129,20 161,2 129,19 161,2 129,18 161,1
145,1 129,17 161,1 145,1 129,16 161,1 145,1 129,15 161,1 145,1 129,14 161,1 145,1 129,13 161,1
145,1 129,12 161,1 145,1 129,12 161,1 145,1 129,11 161,1 145,1 129,10 161,1 129,10 -129,9 129,1
-129,3 129,2 -129,3 129,3 -129,2 129,5 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2 129,9
-129,2 129,10 -129,1 -145,1 129,11 -129,1 -145,1 129,12 -129,1 -145,1 129,13 -129,1 161,1 129,14
161,1 145,1 129,15 161,1 145,1 129,16 161,1 145,1 129,17 161,1 145,1 129,18 161,1 145,1 129,19
161,1 145,1 129,20 161,1 145,1 129,21 161,1 145,1 129,22 161,1 145,1 129,23 161,1 145,1 129,24
161,1 145,1 129,24 161,1 145,1 129,23 161,1 145,1 129,22 161,1 145,1 129,20 161,1 145,1 129,19
161,1 145,1 129,18 161,1 145,1 129,17 161,1 145,1 129,16 161,1 145,1 129,15 161,1 145,1 129,14
161,1 145,1 129,14 161,1 145,1 129,13 161,1 145,1 129,12 161,1 145,1 129,11 161,1 145,1 129,10
-129,9 129,1 -129,3 129,2 -129,3 129,3 -129,2 129,5 -129,2 129,6 -129,2 129,7 -129,2 129,8
-129,2 129,9 -129,2 129,10 -129,1 -145,1 129,11 -129,1 -145,1 129,12 -129,1 145,1 129,13 -129,1
145,1 129,14 161,1 145,1 129,15 161,1 145,1 129,16 161,1 145,1 129,17 161,1 145,1 129,18 145,2
129,19 161,1 145,1 129,20 161,1 145,1 129,21 161,1 145,1 129,22 161,1 145,1 129,23 161,1 145,1
129,24 161,1 145,1 129,24 161,1 145,1 129,23 161,1 145,1 129,22 161,1 145,1 129,21 161,1 145,1
129,20 161,1 145,1 129,19 161,1 145,1 129,18 161,1 145,1 129,17 161,1 145,1 129,16 161,1 145,1
129,15 161,1 145,1 129,14 161,1 145,1 129,13 161,1 145,1 129,12 161,1 145,1 129,12 145,2 129,11
-129,9 129,1 -129,3 129,2 -129,3 129,3 -129,2 129,5 -129,2 129,6 -129,2 129,7 -129,2 129,8
-129,2 129,9 -129,2 129,10 -129,1 -145,1 129,11 -129,1 161,1 129,12 161,1 145,1 129,13 161,1
145,1 129,14 145,2 129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 161,1
145,1 129,21 161,1 145,1 129,22 161,1 145,1 129,23 161,1 145,1 129,24 161,1 145,1 129,25 161,1
145,1 129,24 161,1 145,1 129,22 161,1 145,1 129,21 161,1 145,1 129,20 161,1 145,1 129,19 161,1
145,1 129,18 161,1 145,1 129,17 161,1 145,1 129,16 161,1 145,1 129,15 161,1 145,1 129,14 161,1
145,1 129,14 161,1 145,1 129,13 161,1 145,1 129,12 -129,9 129,1 -129,3 129,2 -129,3 129,3 -129,2
129,5 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,1 161,1 129,11
161,1 145,1 129,12 161,1 145,1 129,13 161,1 145,1 129,14 145,2 129,15 145,2 129,16 145,2 129,17
145,2 129,18 145,2 129,19 145,2 129,20 145,2 129,21 161,1 145,1 129,22 145,2 129,23 161,1 145,1
129,24 161,1 145,1 129,25 161,1 145,1 129,24 161,1 145,1 129,23 161,1 145,1 129,22 161,1 145,1
129,21 161,1 145,1 129,19 161,1 145,1 129,18 161,1 145,1 129,17 161,1 145,1 129,17 161,1 145,1
129,16 161,1 145,1 129,15 161,1 145,1 129,14 161,1 145,1 129,13 -129,7 -145,1 -129,1 129,1
-129,1 -145,1 -129,1 129,2 -129,1 -145,1 -129,1 129,3 -129,2 145,1 129,4 -129,2 129,6 -129,2
129,7 -129,2 129,8 -129,2 129,9 -129,1 161,1 129,10 161,1 145,1 129,11 161,1 145,1 129,12 161,1
145,1 129,13 145,2 129,14 145,2 129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2
129,20 145,2 129,21 145,2 129,22 145,2 129,23 161,1 145,1 129,24 161,1 145,1 129,25 161,1 145,1
129,24 161,1 145,1 129,23 161,1 145,1 129,22 161,1 145,1 129,21 161,1 145,1 129,20 161,1 145,1
129,19 161,1 145,1 129,18 161,1 145,1 129,17 161,1 145,1 129,16 161,1 145,1 129,15 161,1 145,1
129,14 -129,7 -145,1 -129,1 129,1 -129,1 -145,1 -129,1 129,2 -129,1 -145,1 -129,1 129,3 -129,1
-145,1 145,1 129,4 -129,1 -145,1 145,1 129,5 -129,1 -145,1 129,7 -129,1 -145,1 129,8 -129,1
-145,1 129,9 -129,1 161,1 129,10 161,1 145,1 129,11 161,1 145,1 129,12 161,1 145,1 129,13 145,2
129,14 145,2 129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2
129,21 145,2 129,22 145,2 129,23 161,1 145,1 129,24 161,1 145,1 129,25 161,1 145,1 129,25 161,1
145,1 129,24 161,1 145,1 129,23 161,1 145,1 129,21 161,1 145,1 129,20 161,1 145,1 129,19 161,1
145,1 129,18 161,1 145,1 129,17 161,1 145,1 129,16 161,1 145,1 129,16 -129,4 -145,1 -129,2
-145,1 -129,1 129,1 -129,1 -145,1 -129,1 129,2 -129,1 -145,1 -129,1 129,3 -129,1 -145,1 145,1
129,4 -129,1 -145,1 145,1 129,5 -129,1 -145,1 129,7 -129,1 -145,1 129,8 -129,1 -145,1 129,9
-129,1 161,1 129,10 161,1 145,1 129,11 161,1 145,1 129,12 161,1 145,1 129,13 145,2 129,14 145,2
129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2 129,21 145,2
129,22 145,2 129,23 161,1 145,1 129,24 161,1 145,1 129,25 161,1 145,1 129,25 161,1 145,1 129,24
161,1 145,1 129,23 161,1 145,1 129,22 161,1 145,1 129,21 161,1 145,1 129,20 161,1 145,1 129,19
161,1 145,1 129,18 161,1 145,1 129,17 -129,4 -145,1 -129,2 -145,1 -129,1 129,1 -129,1 -145,1
-129,1 129,2 -129,1 -145,1 -129,1 129,3 -129,1 -145,1 145,1 129,4 -129,1 -145,1 145,1 129,5
-129,1 -145,1 145,1 129,6 -129,1 -145,1 129,8 -129,1 161,1 129,9 161,2 129,10 161,1 145,1 129,11
161,1 145,1 129,12 161,1 145,1 129,13 145,2 129,14 145,2 129,15 145,2 129,16 145,2 129,17 145,2
129,18 145,2 129,19 145,2 129,20 145,2 129,21 145,2 129,22 145,2 129,23 161,1 145,1 129,24 161,1
145,1 129,25 161,1 145,1 129,26 161,1 145,1 129,25 161,1 145,1 129,24 161,1 145,1 129,22 161,1
145,1 129,21 161,1 145,1 129,20 161,1 145,1 129,19 161,1 145,1 129,18 161,1 145,1 129,17 -129,2
-145,1 -129,1 -145,1 -129,2 -161,1 -129,1 129,1 -129,1 -145,1 -129,1 129,2 -129,1 -145,1 -129,1
129,3 -129,1 -145,1 145,1 129,4 -129,1 -145,1 145,1 129,5 -129,1 -145,1 145,1 129,6 -129,1
-145,1 145,1 129,7 -129,1 161,1 129,9 161,2 129,10 161,2 129,11 161,1 145,1 129,12 161,1 145,1
129,13 161,1 145,1 129,14 145,2 129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2
129,20 145,2 129,21 145,2 129,22 145,3 129,22 161,1 145,1 129,24 161,1 145,1 129,25 161,1 145,2
129,25 161,1 145,2 129,24 161,1 145,1 129,24 161,1 145,1 129,23 161,1 145,1 129,22 161,1 145,1
129,21 161,1 145,1 129,20 161,1 145,1 129,19 -129,2 -145,1 -129,1 -145,1 -129,2 -161,1 -129,1
129,1 -129,1 -145,1 -129,1 129,2 -129,1 -145,1 -129,1 129,3 -129,1 -145,1 161,1 129,4 -129,1
-145,1 145,1 129,5 -129,1 -145,1 145,1 129,6 -129,1 -145,1 145,1 129,7 177,1 161,1 145,1 129,8
161,2 145,1 129,9 161,2 145,1 129,10 161,1 145,1 129,12 161,1 145,1 129,13 161,1 145,1 129,14
145,2 129,15 145,2 129,16 145,2 129,17 145,3 129,17 145,3 129,18 145,3 129,19 145,3 129,20 161,1
145,2 129,21 161,1 145,2 129,22 161,1 145,2 129,23 161,1 145,2 129,24 161,1 145,2 129,25 161,1
145,2 129,25 161,1 145,2 129,24 161,1 145,2 129,22 161,1 145,2 129,21 161,1 145,2 129,20 161,1
145,1 129,20 -129,2 -145,1 -129,1 -161,1 -129,2 -161,1 -129,1 145,1 -129,1 -161,1 -129,1 129,2
-129,1 -145,1 -129,1 129,3 -129,1 -145,1 161,1 129,4 -129,1 -145,1 145,1 129,5 -129,1 -145,1
145,1 129,6 -129,1 177,1 145,1 129,7 177,1 161,1 145,1 129,8 161,2 145,1 129,9 161,2 145,1
129,10 161,2 145,1 129,11 161,1 145,2 129,12 161,1 145,2 129,13 161,1 145,2 129,14 161,1 145,2
129,15 161,1 145,2 129,16 161,1 145,2 129,17 145,3 129,18 161,1 145,2 129,19 161,1 145,2 129,20
161,1 145,2 129,21 161,1 145,2 129,22 161,1 145,2 129,23 161,1 145,2 129,24 161,1 145,2 129,25
161,1 145,2 129,25 161,1 145,2 129,24 161,1 145,2 129,23 161,1 145,2 129,22 161,1 145,2 129,21
161,1 145,2 129,20 -129,2 -145,1 -129,1 -161,1 -129,2 -161,1 -129,1 145,1 -129,1 -161,1 -129,1
145,1 129,1 -129,1 -161,1 -129,1 145,1 129,2 -129,1 -145,1 161,1 129,4 -129,1 -145,1 161,1 129,5
-129,1 -145,1 145,1 129,6 -145,1 177,1 145,1 129,7 177,1 161,1 145,1 129,8 161,2 145,1 129,9
161,2 145,1 129,10 161,2 145,1 129,11 161,2 145,1 129,12 161,1 145,2 129,13 161,1 145,2 129,14
161,1 145,2 129,15 161,1 145,2 129,16 161,1 145,2 129,17 161,1 145,2 129,18 161,1 145,2 129,19
161,1 145,2 129,20 161,1 145,2 129,21 161,1 145,2 129,22 161,1 145,2 129,23 161,1 145,2 129,24
161,1 145,2 129,25 161,1 145,2 129,26 161,1 145,2 129,25 161,1 145,2 129,23 161,1 145,2 129,22
161,1 145,2 129,21 -129,2 -161,1 -129,1 -161,1 -129,1 -145,1 -161,1 -129,1 145,1 -129,1 -161,1
-145,1 145,1 129,1 -145,1 -161,1 -145,1 145,1 129,2 -145,1 -161,1 161,1 145,1 129,3 -145,2 161,1
129,5 -145,2 145,1 129,6 -145,1 177,1 145,1 129,7 177,1 161,1 145,1 129,8 161,2 145,1 129,9
161,2 145,1 129,10 161,2 145,1 129,11 161,2 145,1 129,12 161,2 145,1 129,13 161,1 145,2 129,14
161,1 145,2 129,15 161,1 145,2 129,16 161,1 145,2 129,17 161,1 145,2 129,18 161,1 145,2 129,19
161,1 145,2 129,20 161,1 145,2 129,21 161,1 145,2 129,22 161,1 145,2 129,23 161,2 145,1 129,24
161,2 145,1 129,25 161,2 145,1 129,26 161,2 145,1 129,25 161,2 145,1 129,24 161,2 145,1 129,23
-129,2 -161,1 -145,1 -161,1 -129,1 -145,1 -177,1 -145,1 161,1 -145,1 -161,1 -145,1 145,1 129,1
-145,1 -161,1 -145,1 145,1 129,2 -145,1 -161,1 161,1 145,1 129,3 -145,1 -161,1 161,1 145,1 129,4
-145,1 -161,1 161,1 145,1 129,5 -145,1 177,1 145,1 129,7 177,1 161,1 145,1 129,8 177,1 161,1
145,1 129,9 161,2 145,1 129,10 161,2 145,1 129,11 161,2 145,1 129,12 161,2 145,1 129,13 161,2
145,1 129,14 161,2 145,1 129,15 161,2 145,1 129,16 161,2 145,1 129,17 161,2 145,1 129,18 161,2
145,1 129,19 161,2 145,1 129,20 161,2 145,1 129,21 161,2 145,1 129,22 161,2 145,1 129,23 161,2
145,1 129,24 161,2 145,1 129,25 161,2 145,1 129,26 161,2 145,1 129,26 161,2 145,1 129,25 161,2
145,1 129,23 -129,2 -161,1 -145,1 -177,1 -145,2 -177,1 -145,1 161,1 -145,1 -161,1 -145,1 161,1
129,1 -145,1 -161,1 -145,1 145,1 129,2 -145,1 -161,1 177,1 145,1 129,3 -145,1 -161,1 161,1 145,1
129,4 -145,1 193,1 161,1 145,1 129,5 193,1 177,1 161,1 145,1 129,6 177,2 145,2 129,7 177,1 161,1
145,1 129,9 161,2 145,1 129,10 161,2 145,1 129,11 161,2 145,1 129,12 161,2 145,1 129,13 161,2
145,1 129,14 161,2 145,1 129,15 161,2 145,1 129,16 161,2 145,1 129,17 161,2 145,1 129,18 161,2
145,1 129,19 161,2 145,1 129,20 161,2 145,1 129,21 161,2 145,1 129,22 161,2 145,1 129,23 161,2
145,1 129,24 161,2 145,1 129,25 161,2 145,1 129,26 161,2 145,1 129,26 161,2 145,1 129,25 -129,1
-145,1 -177,1 -145,1 -177,1 -145,1 -161,1 -177,1 -145,1 177,1 -145,1 -177,1 -145,1 161,1 145,1
-145,1 -161,1 -145,1 161,1 129,2 -145,1 -161,1 177,1 145,1 129,3 -145,1 -161,1 161,1 145,1 129,4
-145,1 193,1 161,1 145,1 129,5 193,1 177,1 161,1 145,1 129,6 177,2 161,1 145,1 129,7 177,1 161,1
145,2 129,8 161,2 145,2 129,9 161,2 145,2 129,10 161,2 145,2 129,11 161,2 145,2 129,12 161,2
145,1 129,14 161,2 145,2 129,14 161,2 145,2 129,15 161,2 145,1 129,17 161,2 145,1 129,18 161,2
145,2 129,18 161,2 145,2 129,19 161,2 145,2 129,20 161,2 145,2 129,21 161,2 145,2 129,22 161,2
145,2 129,23 161,2 145,1 129,25 161,2 145,1 129,26 161,2 145,1 129,27 161,2 145,1 129,26 -129,1
-145,1 -177,1 -161,1 -177,1 -145,1 -161,1 -177,1 -145,1 177,1 -161,1 -177,1 -145,1 161,1 145,1
-161,2 -145,1 161,1 145,1 129,1 -145,1 -161,1 177,1 145,1 129,3 -145,1 -161,1 161,1 145,1 129,4
-145,1 193,1 161,1 145,1 129,5 193,1 177,1 161,1 145,1 129,6 177,2 161,1 145,1 129,7 177,1 161,2
145,1 129,8 161,2 145,2 129,9 161,2 145,2 129,10 161,2 145,2 129,11 161,2 145,2 129,12 161,2
145,2 129,13 161,2 145,2 129,14 161,2 145,2 129,15 161,2 145,2 129,16 161,2 145,2 129,17 161,2
145,2 129,18 161,2 145,2 129,19 161,2 145,2 129,20 161,2 145,2 129,21 161,2 145,2 129,22 161,2
145,2 129,23 161,2 145,2 129,24 161,2 145,2 129,25 161,2 145,2 129,26 -145,2 -177,1 -161,1
-177,1 -145,1 -161,1 -193,1 -145,1 177,1 -161,1 -177,1 -161,1 161,1 145,1 -161,1 -177,1 -145,1
161,1 145,1 129,1 -161,2 177,1 161,1 145,1 129,2 -161,2 177,1 145,2 129,3 -161,1 193,1 161,1
145,1 129,5 193,1 177,1 161,1 145,1 129,6 177,2 161,1 145,1 129,7 177,2 161,1 145,1 129,8 177,1
161,2 145,1 129,9 161,3 145,1 129,10 161,2 145,2 129,11 161,2 145,2 129,12 161,2 145,2 129,13
161,2 145,2 129,14 161,2 145,2 129,15 161,2 145,2 129,16 161,2 145,2 129,17 161,2 145,2 129,18
161,2 145,2 129,19 161,2 145,2 129,20 161,2 145,2 129,21 161,2 145,2 129,22 161,2 145,2 129,23
161,2 145,2 129,24 161,2 145,2 129,25 161,2 145,2 129,26 -145,1 -161,1 -177,1 -161,1 -193,1
-161,2 -193,1 -161,1 -145,1 -161,1 -177,1 -161,1 177,1 145,1 -161,1 -177,1 -161,1 161,1 145,1
129,1 -161,1 -177,1 177,1 161,1 145,1 129,2 -161,2 177,1 161,1 145,1 129,3 -161,1 193,1 161,1
145,2 129,4 193,1 177,1 161,1 145,2 129,5 177,2 161,1 145,2 129,6 177,2 161,1 145,1 129,8 177,2
161,1 145,1 129,9 177,1 161,2 145,1 129,10 161,3 145,1 129,11 161,3 145,1 129,12 161,2 145,2
129,13 161,2 145,2 129,14 161,2 145,2 129,15 161,2 145,2 129,16 161,2 145,2 129,17 161,2 145,2
129,18 161,2 145,2 129,19 161,2 145,2 129,20 161,2 145,2 129,21 161,2 145,2 129,22 161,2 145,2
129,23 161,2 145,2 129,24 161,2 145,2 129,25 -145,1 -161,1 -193,1 -177,1 -193,1 -161,1 -177,1
-193,1 -161,1 -145,1 -161,1 -177,1 -161,1 177,1 161,1 -161,1 -177,1 -161,1 161,1 145,1 129,1
-161,1 -177,1 177,1 161,1 145,1 129,2 -161,1 -177,1 177,1 161,1 145,1 129,3 209,1 193,1 177,1
161,1 145,1 129,4 193,1 177,1 161,2 145,1 129,5 177,2 161,1 145,2 129,6 177,2 161,1 145,2 129,7
177,2 161,1 145,2 129,8 177,1 161,2 145,2 129,9 177,1 161,2 145,2 129,10 177,1 161,2 145,2
129,11 161,3 145,1 129,13 161,3 145,1 129,14 161,3 145,1 129,15 161,3 145,1 129,16 161,3 145,1
129,17 161,2 145,2 129,18 161,2 145,2 129,19 161,3 145,1 129,20 161,3 145,1 129,21 161,3 145,1
129,22 161,2 145,2 129,23 161,3 145,1 129,24 161,3 145,1 129,25 -161,2 -193,1 -177,1 -193,1
-161,1 -177,1 -193,1 -161,1 -145,1 -177,2 -161,1 177,1 161,1 -161,1 -177,1 -161,1 177,1 161,1
145,1 -161,1 -177,1 193,1 161,1 145,2 129,1 -161,1 -177,1 177,1 161,1 145,1 129,3 209,1 193,1
177,1 161,1 145,1 129,4 193,2 161,2 145,1 129,5 177,2 161,2 145,1 129,6 177,2 161,1 145,2 129,7
177,2 161,1 145,2 129,8 177,2 161,1 145,2 129,9 177,1 161,2 145,2 129,10 177,1 161,2 145,2
129,11 161,3 145,2 129,12 161,3 145,2 129,13 161,3 145,2 129,14 161,3 145,2 129,15 161,3 145,2
129,16 161,3 145,2 129,17 161,3 145,2 129,18 161,3 145,2 129,19 161,3 145,2 129,20 161,3 145,2
129,21 161,3 145,2 129,22 161,3 145,2 129,23 -161,1 -177,1 -193,1 -177,1 -193,1 -161,1 -177,1
-193,1 -161,1 -145,1 -177,1 -193,1 -161,1 177,1 161,1 -177,2 -161,1 177,1 161,1 145,1 -161,1
-177,1 193,1 161,2 145,1 129,1 -161,1 209,1 177,1 161,1 145,2 129,2 209,1 193,1 177,1 161,1
145,2 129,3 193,2 177,1 161,1 145,1 129,5 193,1 177,1 161,2 145,1 129,6 177,2 161,2 145,1 129,7
177,2 161,1 145,2 129,8 177,2 161,1 145,2 129,9 177,2 161,1 145,2 129,10 177,2 161,1 145,2
129,11 177,1 161,2 145,2 129,12 177,1 161,2 145,2 129,13 161,3 145,2 129,14 161,3 145,2 129,15
161,3 145,2 129,16 161,3 145,2 129,17 161,3 145,2 129,18 161,3 145,2 129,19 161,3 145,2 129,20
161,3 145,2 129,21 161,3 145,2 129,22 161,3 145,2 129,23 -161,1 -177,1 -193,1 -177,1 -193,1
-161,1 -177,1 -193,1 -161,1 -145,1 -177,1 -193,1 -177,1 177,1 161,1 -177,2 209,1 177,1 161,1
145,1 -177,2 193,1 177,1 161,1 145,1 129,1 -177,1 209,1 177,1 161,2 145,1 129,2 209,1 193,1
177,1 161,1 145,2 129,3 193,2 177,1 161,1 145,2 129,4 193,1 177,2 161,1 145,2 129,5 177,2 161,2
145,2 129,6 177,2 161,2 145,1 129,8 177,2 161,2 145,1 129,9 177,2 161,2 145,1 129,10 177,2 161,1
145,2 129,11 177,2 161,1 145,2 129,12 177,1 161,2 145,2 129,13 177,1 161,2 145,2 129,14 177,1
161,2 145,2 129,15 161,3 145,2 129,16 161,3 145,2 129,17 161,3 145,2 129,18 161,3 145,2 129,19
161,3 145,2 129,20 161,3 145,2 129,21 161,3 145,2 129,22 -177,2 -193,2 -209,1 -177,1 -193,1
-209,1 -177,1 -161,1 -177,1 -193,1 -177,1 193,1 161,1 -177,1 -193,1 209,1 177,1 161,1 145,1
-177,2 193,1 177,1 161,1 145,1 129,1 -177,1 209,1 193,1 177,1 161,1 145,1 129,2 209,1 193,1
177,1 161,2 145,1 129,3 193,2 177,1 161,1 145,2 129,4 193,2 177,1 161,1 145,2 129,5 193,1 177,2
161,1 145,2 129,6 177,2 161,2 145,2 129,7 177,2 161,2 145,2 129,8 177,2 161,2 145,2 129,9 177,2
161,2 145,2 129,10 177,2 161,2 145,2 129,11 177,2 161,2 145,1 129,13 177,1 161,2 145,2 129,14
177,1 161,2 145,2 129,15 177,1 161,2 145,2 129,16 177,1 161,2 145,2 129,17 177,1 161,2 145,2
129,18 177,1 161,2 145,2 129,19 161,3 145,2 129,20 177,1 161,2 145,2 129,21 161,3 145,2 129,22
-177,1 -193,1 -209,1 -193,1 -209,1 -177,1 -193,1 -209,1 -177,1 -161,1 -177,1 -193,1 -177,1 193,1
177,1 -177,1 -193,1 209,1 177,1 161,2 -177,2 193,1 177,1 161,1 145,2 -177,1 209,1 193,1 177,1
161,1 145,2 129,1 209,1 193,1 177,2 161,1 145,2 129,2 193,2 177,1 161,2 145,1 129,4 193,2 177,1
161,2 145,1 129,5 193,1 177,2 161,1 145,2 129,6 177,3 161,1 145,2 129,7 177,2 161,2 145,2 129,8
177,2 161,2 145,2 129,9 177,2 161,2 145,2 129,10 177,2 161,2 145,2 129,11 177,2 161,2 145,2
129,12 177,2 161,2 145,2 129,13 177,2 161,2 145,2 129,14 177,2 161,2 145,2 129,15 177,1 161,3
145,2 129,16 177,1 161,3 145,2 129,17 177,1 161,3 145,2 129,18 177,1 161,3 145,2 129,19 177,1
161,3 145,2 129,20 177,1 161,3 145,1 129,22 -177,1 -193,1 -209,1 -193,1 -209,1 -177,1 -193,1
-209,1 -177,1 -161,1 -193,2 -177,1 193,1 177,1 -177,1 -193,1 209,1 193,1 177,1 161,1 -177,1
-193,1 193,1 177,1 161,2 145,1 -177,1 209,1 193,1 177,1 161,1 145,2 129,1 209,1 193,1 177,2
161,1 145,2 129,2 193,2 177,2 161,1 145,2 129,3 193,2 177,1 161,2 145,2 129,4 193,2 177,1 161,2
145,2 129,5 193,1 177,2 161,2 145,1 129,7 177,3 161,1 145,2 129,8 177,2 161,2 145,2 129,9 177,2
161,2 145,2 129,10 177,2 161,2 145,2 129,11 177,2 161,2 145,2 129,12 177,2 161,2 145,2 129,13
177,2 161,2 145,2 129,14 177,2 161,2 145,2 129,15 177,2 161,2 145,2 129,16 177,2 161,2 145,2
129,17 177,2 161,2 145,2 129,18 177,2 161,2 145,2 129,19 177,2 161,2 145,2 129,20 -193,2 -209,3
-177,1 -193,1 -209,1 -177,1 -161,1 -193,2 -177,1 193,1 177,1 -193,2 209,1 193,1 177,1 161,1
-177,1 -193,1 193,1 177,2 161,1 145,1 225,1 209,1 193,1 177,1 161,2 145,1 129,1 209,2 193,1
177,1 161,1 145,2 129,2 193,2 177,2 161,1 145,2 129,3 193,2 177,2 161,1 145,2 129,4 193,2 177,1
161,2 145,2 129,5 193,1 177,2 161,2 145,2 129,6 193,1 177,2 161,2 145,2 129,7 177,3 161,2 145,2
129,8 177,3 161,1 145,3 129,9 177,2 161,2 145,2 129,11 177,2 161,2 145,2 129,12 177,2 161,2
145,2 129,13 177,2 161,2 145,2 129,14 177,2 161,2 145,2 129,15 177,2 161,2 145,2 129,16 177,2
161,2 145,2 129,17 177,2 161,2 145,2 129,18 177,2 161,2 145,2 129,19 177,2 161,2 145,2 129,20
-193,1 -209,3 -225,1 -177,1 -193,1 -209,1 -177,1 -161,1 -193,1 -209,1 -177,1 193,1 177,1 -193,2
209,1 193,1 177,1 161,1 -177,1 -193,1 209,1 193,1 177,1 161,1 145,1 225,1 209,1 193,1 177,2
161,1 145,2 209,2 193,1 177,1 161,2 145,1 129,2 209,1 193,1 177,2 161,2 145,1 129,3 193,2 177,2
161,1 145,2 129,4 193,2 177,2 161,1 145,2 129,5 193,2 177,1 161,2 145,2 129,6 193,1 177,2 161,2
145,2 129,7 177,3 161,2 145,2 129,8 177,3 161,2 145,2 129,9 177,3 161,2 145,2 129,10 177,2 161,3
145,2 129,11 177,2 161,3 145,2 129,12 177,2 161,2 145,3 129,13 177,2 161,2 145,3 129,14 177,2
161,2 145,2 129,16 177,2 161,2 145,2 129,17 177,2 161,2 145,2 129,18 177,2 161,2 145,2 129,19
177,2 161,2 145,2 129,20 -193,1 -209,3 -225,1 -193,1 -209,2 -193,1 -177,1 -193,1 -209,1 -193,1
209,1 193,1 -193,2 225,1 193,1 177,1 161,1 -193,1 241,1 209,1 193,1 177,1 161,1 145,1 225,1
209,1 193,1 177,2 161,1 145,2 209,2 193,1 177,2 161,1 145,2 129,1 209,1 193,2 177,1 161,2 145,2
129,2 193,2 177,2 161,2 145,2 129,3 193,2 177,2 161,2 145,1 129,5 193,2 177,2 161,1 145,2 129,6
193,2 177,1 161,2 145,2 129,7 193,1 177,2 161,2 145,2 129,8 177,3 161,2 145,2 129,9 177,3 161,2
145,2 129,10 177,3 161,2 145,2 129,11 177,3 161,2 145,2 129,12 177,3 161,2 145,2 129,13 177,2
161,3 145,2 129,14 177,2 161,3 145,2 129,15 177,2 161,3 145,2 129,16 177,2 161,3 145,2 129,17
177,2 161,3 145,2 129,18 -209,3 -225,2 -193,1 -209,2 -193,1 225,1 -193,1 -209,1 -193,1 209,1
193,1 -193,2 225,1 193,1 177,2 -193,1 225,1 209,1 193,1 177,1 161,2 225,1 209,1 193,2 177,1
161,2 145,1 209,2 193,1 177,2 161,1 145,2 129,1 209,1 193,2 177,1 161,2 145,2 129,2 193,3 177,1
161,2 145,2 129,3 193,2 177,2 161,2 145,2 129,4 193,2 177,2 161,2 145,2 129,5 193,2 177,2 161,2
145,2 129,6 193,1 177,2 161,2 145,3 129,7 193,1 177,2 161,2 145,2 129,9 177,3 161,2 145,2 129,10
177,3 161,2 145,2 129,11 177,3 161,2 145,2 129,12 177,3 161,2 145,2 129,13 177,3 161,2 145,2
129,14 177,3 161,2 145,2 129,15 177,2 161,3 145,2 129,16 177,2 161,3 145,2 129,17 177,2 161,3
145,2 129,18 -209,1 -225,4 -193,1 -209,1 -225,1 -193,1 225,1 -209,2 -193,1 209,1 193,1 -193,1
-209,1 225,1 193,1 177,2 -193,1 225,1 209,1 193,1 177,2 161,1 225,1 209,2 193,1 177,1 161,2
145,1 209,2 193,1 177,2 161,2 145,2 209,2 193,1 177,2 161,2 145,1 129,2 209,1 193,2 177,2 161,1
145,2 129,3 193,3 177,1 161,2 145,2 129,4 193,2 177,2 161,2 145,2 129,5 193,2 177,2 161,2 145,2
129,6 193,2 177,2 161,2 145,2 129,7 193,1 177,3 161,2 145,2 129,8 193,1 177,2 161,3 145,2 129,9
177,3 161,2 145,3 129,10 177,3 161,2 145,3 129,11 177,3 161,2 145,2 129,13 177,3 161,2 145,2
129,14 177,3 161,2 145,2 129,15 177,3 161,2 145,2 129,16 177,3 161,2 145,2 129,17 -209,1 -225,4
-193,1 -209,1 -225,1 -193,1 225,1 -209,2 -193,1 209,1 193,1 -193,1 -209,1 225,1 209,1 193,1
177,1 -193,1 225,1 209,1 193,1 177,2 161,1 225,2 209,1 193,1 177,2 161,1 145,1 209,2 193,2 177,1
161,2 145,2 209,2 193,1 177,2 161,2 145,2 129,1 209,1 193,2 177,2 161,2 145,2 129,2 193,3 177,2
161,2 145,2 129,3 193,2 177,2 161,2 145,2 129,5 193,2 177,2 161,2 145,2 129,6 193,2 177,2 161,2
145,2 129,7 193,2 177,2 161,2 145,2 129,8 193,1 177,3 161,2 145,2 129,9 193,1 177,3 161,2 145,2
129,10 177,3 161,3 145,2 129,11 177,3 161,3 145,2 129,12 177,3 161,3 145,2 129,13 177,3 161,3
145,2 129,14 177,3 161,2 145,3 129,15 -225,5 -193,1 -209,1 -225,1 -193,1 225,1 -209,2 -193,1
209,1 193,1 -209,2 225,1 209,1 193,1 177,1 -193,1 225,1 209,1 193,2 177,1 161,1 225,2 209,1
193,1 177,2 161,2 225,1 209,1 193,2 177,2 161,1 145,2 209,2 193,2 177,1 161,2 145,2 129,1 209,2
193,1 177,2 161,2 145,2 129,2 209,1 193,2 177,2 161,2 145,2 129,3 193,3 177,2 161,2 145,2 129,4
193,2 177,2 161,3 145,2 129,5 193,2 177,2 161,2 145,3 129,6 193,2 177,2 161,2 145,2 129,8 193,2
177,2 161,2 145,2 129,9 193,2 177,2 161,2 145,2 129,10 193,1 177,3 161,2 145,2 129,11 193,1
177,3 161,2 145,2 129,12 177,3 161,3 145,2 129,13 177,3 161,3 145,2 129,14 177,3 161,3 145,2
129,15 -225,5 -193,1 -225,2 -193,1 225,1 -209,2 241,1 209,1 193,1 -209,2 225,1 209,1 193,1 177,1
241,1 225,1 209,1 193,2 177,1 161,1 225,2 209,1 193,2 177,1 161,2 225,1 209,2 193,1 177,2 161,2
145,1 209,2 193,2 177,2 161,1 145,2 129,1 209,2 193,2 177,1 161,2 145,2 129,2 209,1 193,2 177,2
161,2 145,2 129,3 193,3 177,2 161,2 145,2 129,4 193,3 177,2 161,2 145,2 129,5 193,2 177,3 161,2
145,2 129,6 193,2 177,2 161,3 145,2 129,7 193,2 177,2 161,2 145,3 129,8 193,2 177,2 161,2 145,3
129,9 193,2 177,2 161,2 145,2 129,11 193,1 177,3 161,2 145,2 129,12 193,1 177,3 161,2 145,2
129,13 193,1 177,3 161,2 145,2 129,14 -225,1 -241,1 -225,1 -241,1 -225,1 -209,1 -225,2 -209,1
241,1 -209,1 -225,1 241,1 225,1 209,1 -209,1 257,1 225,1 209,1 193,1 177,1 241,2 209,2 193,1
177,2 225,2 209,1 193,2 177,1 161,2 225,1 209,2 193,1 177,2 161,2 145,1 209,2 193,2 177,2 161,2
145,2 209,2 193,2 177,2 161,2 145,2 129,1 209,2 193,1 177,2 161,3 145,2 129,2 209,1 193,2 177,2
161,2 145,2 129,4 193,3 177,2 161,2 145,2 129,5 193,3 177,2 161,2 145,2 129,6 193,2 177,3 161,2
145,2 129,7 193,2 177,3 161,2 145,2 129,8 193,2 177,2 161,3 145,2 129,9 193,2 177,2 161,3 145,2
129,10 193,2 177,2 161,3 145,2 129,11 193,2 177,2 161,2 145,3 129,12 193,1 177,3 161,2 145,3
129,13 -241,2 -225,1 -241,2 -209,1 -225,2 -209,1 241,1 -209,1 -225,1 241,1 225,1 209,1 -209,1
257,1 225,1 209,1 193,2 241,2 225,1 209,1 193,1 177,2 225,2 209,1 193,2 177,2 161,1 225,2 209,1
193,2 177,2 161,1 145,1 209,3 193,1 177,2 161,2 145,2 209,2 193,2 177,2 161,2 145,2 129,1 209,2
193,2 177,2 161,2 145,2 129,2 209,1 193,2 177,3 161,2 145,2 129,3 209,1 193,2 177,2 161,3 145,2
129,4 193,3 177,2 161,2 145,3 129,5 193,3 177,2 161,2 145,2 129,7 193,3 177,2 161,2 145,2 129,8
193,2 177,3 161,2 145,2 129,9 193,2 177,3 161,2 145,2 129,10 193,2 177,2 161,3 145,2 129,11
193,2 177,2 161,3 145,2 129,12 -241,5 -209,1 -225,2 -209,1 241,1 -225,2 241,1 225,1 209,1 -209,1
257,1 225,1 209,2 193,1 241,2 225,1 209,1 193,2 177,1 241,1 225,1 209,2 193,1 177,2 161,1 225,2
209,1 193,2 177,2 161,2 225,1 209,2 193,2 177,2 161,2 145,1 209,2 193,2 177,2 161,2 145,2 129,1
209,2 193,2 177,2 161,2 145,2 129,2 209,2 193,2 177,2 161,2 145,2 129,3 209,1 193,3 177,2 161,2
145,2 129,4 193,3 177,3 161,2 145,2 129,5 193,3 177,2 161,3 145,2 129,6 193,3 177,2 161,3 145,2
129,7 193,3 177,2 161,2 145,3 129,8 193,2 177,3 161,2 145,3 129,9 193,2 177,3 161,2 145,2 129,11
-241,5 -209,1 -225,1 -241,1 -209,1 241,1 -225,2 241,1 225,1 209,1 -209,1 257,1 225,2 209,1 193,1
241,2 225,1 209,1 193,2 177,1 241,1 225,1 209,2 193,2 177,1 161,1 225,2 209,1 193,2 177,2 161,2
225,1 209,2 193,2 177,2 161,2 145,1 209,3 193,2 177,2 161,2 145,2 209,2 193,2 177,2 161,3 145,2
129,1 209,2 193,2 177,2 161,2 145,3 129,2 209,2 193,2 177,2 161,2 145,2 129,4 209,1 193,3 177,2
161,2 145,2 129,5 193,3 177,3 161,2 145,2 129,6 193,3 177,2 161,3 145,2 129,7 193,3 177,2 161,3
145,2 129,8 193,3 177,2 161,3 145,2 129,9 193,3 177,2 161,3 145,2 129,10 -241,1 -257,1 -241,3
-209,1 -241,2 -209,1 241,1 -225,2 241,1 225,1 209,1 -225,1 257,1 241,1 225,1 209,1 193,1 257,1
241,1 225,1 209,2 193,1 177,1 241,1 225,2 209,1 193,2 177,2 225,2 209,2 193,2 177,1 161,2 225,2
209,1 193,2 177,2 161,2 145,1 225,1 209,2 193,2 177,2 161,2 145,2 209,3 193,2 177,2 161,2 145,2
129,1 209,2 193,2 177,3 161,2 145,2 129,2 209,2 193,2 177,2 161,3 145,2 129,3 209,2 193,2 177,2
161,2 145,3 129,4 209,1 193,3 177,2 161,2 145,3 129,5 193,3 177,3 161,2 145,2 129,7 193,3 177,3
161,2 145,2 129,8 193,3 177,3 161,2 145,2 129,9 -257,2 -241,3 -209,1 -241,2 -225,1 241,1 -225,2
257,1 225,1 209,1 -225,1 257,1 241,1 225,1 209,1 193,1 257,1 241,1 225,1 209,2 193,2 241,1 225,2
209,2 193,1 177,2 225,2 209,2 193,2 177,2 161,1 225,2 209,2 193,2 177,2 161,2 225,1 209,2 193,2
177,2 161,3 145,1 209,3 193,2 177,2 161,2 145,2 129,1 209,3 193,2 177,2 161,2 145,2 129,2 209,2
193,2 177,3 161,2 145,2 129,3 209,2 193,2 177,3 161,2 145,2 129,4 209,2 193,2 177,2 161,3 145,2
129,5 209,1 193,3 177,2 161,3 145,2 129,6 193,4 177,2 161,2 145,3 129,7 193,3 177,3 161,2 145,3
129,8 -257,2 -241,1 -257,1 -241,1 -225,1 -241,2 -225,1 241,1 -225,2 257,1 241,1 225,1 273,1
257,1 241,1 225,1 209,2 257,1 241,1 225,2 209,1 193,2 241,2 225,1 209,2 193,2 177,1 225,3 209,1
193,2 177,2 161,1 225,2 209,2 193,2 177,2 161,2 225,2 209,2 193,2 177,2 161,2 145,1 225,1 209,2
193,2 177,3 161,2 145,2 209,3 193,2 177,2 161,3 145,2 129,1 209,2 193,3 177,2 161,2 145,3 129,2
209,2 193,3 177,2 161,2 145,3 129,3 209,2 193,2 177,3 161,2 145,2 129,5 209,2 193,2 177,3 161,2
145,2 129,6 209,1 193,3 177,2 161,3 145,2 129,7 -257,2 -241,1 -257,1 -241,1 -225,1 -241,2 -225,1
241,1 -225,1 -241,1 257,1 241,1 225,1 273,1 257,1 241,1 225,1 209,2 257,1 241,1 225,2 209,1
193,2 241,2 225,1 209,2 193,2 177,1 241,1 225,2 209,2 193,2 177,2 225,2 209,2 193,2 177,2 161,2
225,2 209,2 193,2 177,2 161,2 145,1 225,1 209,2 193,3 177,2 161,2 145,2 209,3 193,2 177,3 161,2
145,2 129,1 209,3 193,2 177,2 161,3 145,2 129,2 209,2 193,3 177,2 161,3 145,2 129,3 209,2 193,3
177,2 161,2 145,3 129,4 209,2 193,2 177,3 161,2 145,3 129,5 209,2 193,2 177,3 161,2 145,3 129,6
-257,5 -225,1 -241,2 289,1 257,1 -241,1 289,1 257,1 241,1 225,1 273,1 257,1 241,1 225,2 209,1
257,1 241,2 225,1 209,2 193,1 241,2 225,2 209,1 193,2 177,1 241,1 225,2 209,2 193,2 177,2 225,3
209,2 193,2 177,2 161,1 225,2 209,2 193,2 177,2 161,3 225,2 209,2 193,2 177,2 161,2 145,2 225,1
209,2 193,3 177,2 161,2 145,3 209,3 193,2 177,3 161,2 145,2 129,2 209,3 193,2 177,3 161,2 145,2
129,3 209,2 193,3 177,2 161,3 145,2 129,4 209,2 193,3 177,2 161,3 145,2 129,5 -273,2 -257,3
-225,1 -241,2 273,1 257,1 -241,1 289,1 257,1 241,1 225,1 273,1 257,1 241,1 225,2 209,1 257,1
241,2 225,1 209,2 193,1 241,2 225,2 209,2 193,2 241,2 225,1 209,2 193,2 177,2 225,3 209,2 193,2
177,2 161,1 225,2 209,2 193,3 177,2 161,2 225,2 209,2 193,2 177,3 161,2 145,1 225,1 209,3 193,2
177,2 161,3 145,2 209,3 193,3 177,2 161,3 145,2 129,1 209,3 193,3 177,2 161,2 145,3 129,2 209,3
193,2 177,3 161,2 145,3 129,3 209,3 193,2 177,3 161,2 145,2 129,5 -273,2 -257,3 -225,1 -257,2
273,1 257,1 -241,1 289,1 257,1 241,1 225,1 273,1 257,1 241,2 225,1 209,1 257,2 241,1 225,2 209,1
193,1 241,2 225,2 209,2 193,2 241,2 225,2 209,2 193,2 177,1 241,1 225,2 209,2 193,2 177,3 225,3
209,2 193,2 177,2 161,2 225,2 209,3 193,2 177,2 161,2 145,1 225,2 209,2 193,2 177,3 161,2 145,2
225,1 209,3 193,2 177,3 161,2 145,2 129,1 209,3 193,3 177,2 161,3 145,2 129,2 209,3 193,3 177,2
161,3 145,2 129,3 -273,2 -257,3 -241,1 -257,2 273,1 257,1 -241,1 289,1 257,1 241,2 273,1 257,2
241,1 225,1 209,1 257,2 241,1 225,2 209,2 257,1 241,2 225,1 209,2 193,2 241,2 225,2 209,2 193,2
177,1 241,1 225,2 209,3 193,2 177,2 225,3 209,2 193,2 177,3 161,1 225,3 209,2 193,2 177,2 161,3
225,2 209,2 193,3 177,2 161,3 145,1 225,2 209,2 193,3 177,2 161,2 145,3 225,1 209,3 193,2 177,3
161,2 145,3 129,1 209,4 193,2 177,3 161,2 145,3 129,2 -273,2 -257,1 -273,1 -257,1 -241,1 -257,2
273,1 257,1 -241,1 289,1 257,1 241,2 273,1 257,2 241,1 225,2 257,2 241,2 225,1 209,2 257,1 241,2
225,2 209,2 193,1 241,2 225,2 209,2 193,2 177,1 241,2 225,2 209,2 193,2 177,2 241,1 225,2 209,3
193,2 177,2 161,1 225,3 209,2 193,3 177,2 161,2 225,2 209,3 193,2 177,3 161,2 145,1 225,2 209,2
193,3 177,2 161,3 145,2 225,2 209,2 193,3 177,2 161,3 145,2 129,1 -289,1 -273,1 -257,1 -273,1
-257,1 -241,1 -257,2 289,1 257,1 -257,1 289,1 273,1 257,1 241,1 273,2 257,1 241,1 225,2 257,2
241,2 225,2 209,1 257,2 241,1 225,2 209,2 193,1 241,3 225,2 209,2 193,2 241,2 225,2 209,2 193,2
177,2 241,1 225,3 209,2 193,2 177,2 161,1 225,3 209,3 193,2 177,2 161,2 225,3 209,2 193,3 177,2
161,2 145,1 225,2 209,3 193,2 177,3 161,2 145,2 225,2 209,3 193,2 177,3 161,2 145,3 -289,2
-273,3 -241,1 -257,2 289,1 257,1 -257,1 289,1 273,1 257,1 241,1 273,2 257,1 241,2 225,1 273,1
257,1 241,2 225,2 209,1 257,2 241,2 225,1 209,2 193,1 257,1 241,2 225,2 209,2 193,2 241,2 225,3
209,2 193,2 177,1 241,2 225,2 209,2 193,3 177,2 241,1 225,3 209,2 193,2 177,3 161,1 225,3 209,3
193,2 177,2 161,3 225,3 209,2 193,3 177,2 161,3 145,1 -289,2 -273,3 -241,1 -257,2 289,1 273,1
321,1 289,1 273,1 257,1 241,1 289,1 273,1 257,1 241,2 225,1 273,1 257,2 241,1 225,2 209,1 257,2
241,2 225,2 209,2 257,1 241,2 225,2 209,2 193,2 241,3 225,2 209,2 193,2 177,1 241,2 225,2 209,3
193,2 177,2 241,2 225,2 209,2 193,3 177,2 161,1 241,1 225,3 209,2 193,2 177,3 161,2 225,3 209,3
193,2 177,3 161,2 145,1 -305,1 -289,1 -273,3 -257,1 -273,2 289,1 273,1 305,1 289,1 273,1 257,1
241,1 289,1 273,1 257,2 241,1 225,1 273,1 257,2 241,2 225,2 257,2 241,2 225,2 209,2 257,2 241,2
225,2 209,2 193,1 241,3 225,2 209,2 193,3 241,2 225,3 209,2 193,2 177,2 241,2 225,2 209,3 193,2
177,2 161,1 241,1 225,3 209,2 193,3 177,2 161,2 -305,1 -289,1 -273,1 -289,1 -273,1 -257,1 -273,2
289,1 273,1 305,1 289,1 273,1 257,2 289,1 273,1 257,2 241,2 273,2 257,1 241,2 225,2 257,3 241,2
225,2 209,1 257,2 241,2 225,2 209,2 193,1 257,1 241,2 225,3 209,2 193,2 241,3 225,2 209,3 193,2
177,1 241,2 225,3 209,2 193,3 177,2 241,2 225,2 209,3 193,2 177,3 161,1 -321,1 -289,1 -273,1
-289,1 -273,1 -257,1 401,1 321,1 289,1 273,1 321,1 289,1 273,1 257,2 289,1 273,2 257,1 241,2
273,2 257,2 241,1 225,2 273,1 257,2 241,2 225,2 209,1 257,2 241,2 225,3 209,2 257,2 241,2 225,2
209,2 193,2 257,1 241,2 225,3 209,2 193,2 177,1 241,3 225,2 209,3 193,2 177,2 241,2 225,3 209,2
193,3 177,2 161,1 -321,1 -305,1 -289,3 -257,1 385,1 321,1 289,1 273,1 321,1 289,2 273,1 257,1
289,2 273,1 257,2 241,1 273,2 257,2 241,2 225,1 273,1 257,2 241,2 225,2 209,1 257,3 241,2 225,2
209,2 257,2 241,2 225,3 209,2 193,1 257,1 241,3 225,2 209,2 193,3 241,3 225,3 209,2 193,3 177,1
-481,1 -369,1 -305,1 -321,1 -305,1 -273,1 401,1 385,1 321,1 289,1 353,1 321,1 305,1 289,1 273,1
305,2 289,1 273,1 257,2 289,2 273,1 257,2 241,2 289,1 273,2 257,2 241,1 225,2 273,2 257,2 241,2
225,2 209,1 273,1 257,2 241,2 225,3 209,2 257,3 241,2 225,2 209,2 193,2 257,2 241,2 225,3 209,2
193,3 1,136 -1,1 1,16 -1,1 1,17 -1,1 1,18 -1,1 1,19 -1,1 1,20 -1,1 1,21 -1,1 1,22 -1,1 1,23 -1,1
1,24 -1,1 1,22 -1,1 1,21 -1,1 1,19 -1,1 1,18 -1,1 1,17 -1,1 1,16 -1,1 1,15 -1,1 1,129 133,1
145,4 157,1 145,2 169,1 181,1 145,1 157,1 169,1 193,1 205,1 145,1 157,1 181,1 193,1 217,1 229,1
145,1 169,1 193,1 205,1 217,1 229,1 253,1 157,1 169,1 193,1 217,1 229,1 241,1 253,2 145,1 169,1
205,1 217,1 241,1 253,4 -229,1 181,1 205,1 229,1 241,1 253,5 -229,1 181,1 217,1 241,1 253,7
-229,1 193,1 229,1 241,1 253,8 -229,1 193,1 229,1 253,10 -241,1 193,1 241,1 253,11 -241,1 205,1
241,1 253,12 -241,1 -253,1 253,14 -253,2 253,15 -253,2 253,16 -253,2 253,17 -253,2 253,18 -253,2
253,19 -253,2 253,20 -253,2 253,21 -253,1 265,1 253,22 -265,1 265,1 253,23 -265,1 253,23 -277,1
253,22 -289,1 253,21 -301,1 253,19 -289,1 253,18 -301,1 253,17 -289,1 253,16 325,1 253,15 289,1
253,14 265,1 253,114 -241,1 -229,1 -217,1 -229,1 -217,1 145,1 -229,1 -217,1 157,1 169,1 -229,1
-217,1 157,1 181,1 205,1 -229,2 169,1 193,1 205,1 217,1 -241,1 -229,1 169,1 193,1 217,1 229,1
241,1 -241,1 -229,1 181,1 205,1 229,1 241,1 253,2 -241,2 193,1 217,1 229,1 253,4 -229,1 -241,1
193,1 217,1 241,1 253,5 -229,2 205,1 229,1 253,7 -229,2 217,1 241,1 253,8 -229,2 217,1 253,10
-229,2 229,1 253,11 -241,2 241,1 253,12 -241,2 253,14 -241,1 -253,1 253,15 -253,2 253,16 -253,2
253,17 -253,2 253,18 -253,2 253,19 -253,2 253,20 -253,2 253,21 -265,1 -253,1 253,22 -277,1 277,1
253,23 -277,1 277,1 253,23 -277,1 265,1 253,22 -289,1 265,1 253,21 -301,1 265,1 253,19 -289,1
253,19 325,1 253,18 313,1 253,17 313,1 253,16 289,1 253,15 277,1 253,14 265,1 253,110 -229,2
-205,1 -229,1 -217,1 -229,2 -217,1 -229,1 193,1 -229,2 -241,1 217,1 241,1 -241,1 -229,1 -253,1
217,1 241,1 253,1 -241,2 -253,1 229,1 253,3 -253,3 241,1 253,4 -253,3 253,6 -253,3 253,7 -253,3
253,8 -253,3 253,9 -253,2 253,11 -253,2 253,12 -253,2 253,13 -253,2 253,14 -253,2 253,15 -265,1
-253,1 253,16 -277,1 -253,1 253,17 -289,1 -253,1 253,18 -301,1 -253,1 253,19 -301,1 -253,1
253,20 -313,1 -265,1 253,21 -313,1 -265,1 253,22 -325,1 325,1 253,23 -325,1 325,1 253,24 -325,1
325,1 253,23 -337,1 325,1 253,22 -337,1 313,1 253,21 361,1 313,1 253,20 361,1 313,1 253,18 349,1
301,1 253,17 349,1 289,1 253,16 337,1 289,1 253,15 325,1 277,1 253,14 325,1 265,1 253,13 313,1
253,13 301,1 253,12 289,1 253,11 277,1 253,72 -217,2 -205,1 -217,1 -205,1 -229,1 -217,2 -229,1
-253,1 -229,2 -241,2 229,1 -229,2 -253,2 241,1 253,1 -229,1 -241,1 -253,2 253,3 -241,1 -253,2
217,1 253,4 -241,1 -253,2 241,1 253,5 -253,3 253,7 -253,3 253,8 -253,3 253,9 -253,3 253,10
-253,3 253,11 -253,3 253,12 -253,2 277,1 253,13 -277,1 -253,1 265,1 253,14 -277,1 -253,1 265,1
253,15 -289,1 -253,1 265,1 253,16 -301,1 -253,1 265,1 253,17 -301,1 -265,1 277,1 253,18 -301,1
-265,1 277,1 253,19 -313,1 -277,1 265,1 253,20 -313,1 325,1 265,1 253,21 -325,1 325,1 265,1
253,22 -325,1 325,1 265,1 253,23 -325,1 325,1 265,1 253,24 361,1 325,1 265,1 253,22 361,1 313,1
265,1 253,21 349,1 313,1 253,21 349,1 313,1 253,19 349,1 301,1 253,18 337,1 301,1 253,17 337,1
289,1 253,16 325,1 289,1 253,15 325,1 277,1 253,14 313,1 265,1 253,13 301,1 265,1 253,12 289,1
253,12 289,1 253,11 277,1 253,63 -217,2 -193,1 -205,2 -229,1 -205,2 -229,1 -253,1 -217,2 -241,2
-253,1 -217,1 -229,1 -253,2 217,1 253,1 -229,1 -241,1 -253,2 241,1 253,2 -229,1 -241,1 -253,2
253,4 -229,1 -253,3 253,5 -241,1 -253,3 253,6 -241,1 -253,2 253,8 -253,3 253,9 -253,3 253,10
-253,3 253,11 -265,1 -253,2 253,12 -265,1 -253,2 253,13 -289,1 -253,1 277,1 253,14 -277,1 -253,1
277,1 253,15 -289,1 -253,1 277,1 253,16 -289,1 -265,1 277,1 253,17 -301,1 -265,1 277,1 253,18
-301,1 -265,1 277,1 253,19 -301,1 325,1 277,1 253,20 -313,1 325,1 277,1 253,21 -313,1 325,1
277,1 253,22 349,1 325,1 277,1 253,23 349,1 313,1 277,1 253,24 349,1 313,1 265,1 253,23 349,1
313,1 265,1 253,22 337,1 313,1 265,1 253,21 337,1 313,1 265,1 253,19 337,1 301,1 253,19 337,1
301,1 253,18 325,1 301,1 253,17 325,1 289,1 253,16 313,1 289,1 253,15 313,1 277,1 253,14 301,1
265,1 253,13 301,1 265,1 253,12 289,1 253,12 277,1 253,11 265,1 253,49 -217,1 -205,1 -193,2
-205,1 -229,1 -205,2 -241,1 -253,1 -205,1 -217,1 -241,2 -253,1 -217,1 -229,1 -253,3 253,1 -217,1
-241,1 -253,2 229,1 253,2 -217,1 -253,3 253,4 -229,1 -253,3 253,5 -241,1 -253,3 253,6 -241,1
-253,3 253,7 -253,3 253,9 -253,3 253,10 -253,3 253,11 -265,1 -253,2 253,12 -265,1 -253,1 289,1
253,13 -277,1 -253,1 277,1 253,14 -277,1 -253,1 277,1 253,15 -277,1 -253,1 277,1 253,16 -289,1
-265,1 277,1 253,17 -289,1 325,1 277,1 253,18 -289,1 313,1 277,1 253,19 -301,1 313,1 277,1
253,20 349,1 313,1 277,1 253,21 337,1 313,1 277,1 253,22 337,1 313,1 277,1 253,23 337,1 313,1
277,1 253,24 337,1 313,1 277,1 253,24 337,1 313,1 265,1 253,23 325,1 313,1 265,1 253,22 325,1
301,1 265,1 253,20 325,1 301,1 265,1 253,19 325,1 301,1 253,19 325,1 289,1 253,18 313,1 289,1
253,17 313,1 289,1 253,16 313,1 277,1 253,15 301,1 277,1 253,14 289,1 265,1 253,13 289,1 253,13
277,1 253,12 265,1 253,11 265,1 253,32 -217,1 -205,2 -193,1 -205,1 -241,1 -193,1 -217,1 -241,1
-253,1 -193,1 -229,1 -253,3 -217,1 -241,1 -253,3 253,1 -217,1 -253,4 253,2 -229,1 -253,3 253,4
-241,1 -253,3 253,5 -253,4 253,6 -253,3 253,8 -253,3 253,9 -253,3 253,10 -253,3 253,11 -253,2
277,1 253,12 -253,2 277,1 253,13 -265,1 -253,1 277,1 253,14 -265,1 -253,1 277,1 253,15 -277,1
313,1 277,1 253,16 -277,1 313,1 277,1 253,17 -277,1 301,1 277,1 253,18 325,1 301,1 277,1 253,19
325,1 301,1 277,1 253,20 325,1 301,1 277,1 253,21 325,1 301,1 277,1 253,22 325,1 301,1 277,1
253,23 325,1 301,1 265,1 253,24 325,1 301,1 265,1 253,25 325,1 301,1 265,1 253,24 313,1 301,1
265,1 253,23 313,1 301,1 265,1 253,21 313,1 289,1 265,1 253,20 313,1 289,1 253,20 313,1 289,1
253,19 301,1 289,1 253,18 301,1 277,1 253,17 301,1 277,1 253,16 289,1 265,1 253,15 289,1 265,1
253,14 277,1 253,14 277,1 253,13 265,1 253,12 265,1 253,23 -217,1 -205,1 -217,1 -193,1 -229,1
-253,1 -193,1 -229,1 -253,2 -205,1 -241,1 -253,3 -229,1 -253,4 253,1 -241,1 -253,3 241,1 253,2
-253,4 253,4 -253,4 253,5 -253,3 265,1 253,6 -253,3 253,8 -253,3 253,9 -253,3 253,10 -253,2
277,1 253,11 -253,2 265,1 253,12 -253,2 265,1 253,13 -253,1 313,1 265,1 253,14 -253,1 301,1
265,1 253,15 325,1 301,1 265,1 253,16 313,1 301,1 265,1 253,17 313,1 289,1 265,1 253,18 313,1
301,1 265,1 253,19 313,1 301,1 265,1 253,20 313,1 301,1 265,1 253,21 313,1 301,1 265,1 253,22
313,1 301,1 265,1 253,23 313,1 289,1 265,1 253,24 313,1 289,1 265,1 253,25 313,1 289,1 265,1
253,25 313,1 289,1 265,1 253,23 313,1 289,1 253,23 301,1 289,1 253,22 301,1 289,1 253,21 301,1
277,1 253,20 301,1 277,1 253,19 289,1 277,1 253,17 289,1 265,1 253,16 289,1 265,1 253,16 277,1
253,16 277,1 253,15 265,1 253,14 265,1 253,26 -229,1 -217,1 -229,1 -193,1 -241,1 -253,1 -205,1
-241,1 -253,2 -217,1 -253,4 -241,1 -253,4 253,1 -253,4 253,3 -253,4 253,4 -253,4 253,5 -253,3
253,7 -253,3 253,8 -253,3 253,9 -253,2 277,1 253,10 -253,2 265,1 253,11 -253,2 265,1 253,12
-253,1 301,1 265,1 253,13 325,1 289,1 265,1 253,14 313,1 289,1 265,1 253,15 301,1 289,1 265,1
253,16 301,1 289,1 265,1 253,17 301,1 289,1 265,1 253,18 301,1 289,1 265,1 253,19 301,1 289,1
265,1 253,20 301,1 289,1 265,1 253,21 301,1 289,1 265,1 253,22 301,1 289,1 265,1 253,23 301,1
289,1 265,1 253,24 301,1 289,1 265,1 253,25 301,1 289,1 265,1 253,25 301,1 289,1 253,25 301,1
277,1 253,24 301,1 277,1 253,23 301,1 277,1 253,22 289,1 277,1 253,20 289,1 277,1 253,19 289,1
265,1 253,18 289,1 265,1 253,17 277,1 265,1 253,16 277,1 253,16 265,1 253,15 265,1 253,14 265,1
253,14 -229,1 -217,1 -241,1 -205,1 -241,1 -253,1 -217,1 -253,3 -241,1 -253,9 253,1 -253,4 253,3
-253,4 253,4 -253,3 265,1 253,5 -253,3 253,7 -253,3 253,8 -253,2 277,1 253,9 -253,2 265,1 253,10
-253,1 301,1 265,1 253,11 -253,1 289,1 265,1 253,12 301,1 289,1 265,1 253,13 301,1 289,1 265,1
253,14 301,1 289,1 265,1 253,15 301,1 277,1 265,1 253,16 301,1 289,1 265,1 253,17 301,1 289,1
265,1 253,18 301,1 289,1 265,1 253,19 301,1 289,1 265,1 253,20 301,1 289,1 265,1 253,21 301,1
289,1 265,1 253,22 301,1 289,1 265,1 253,23 301,1 289,1 265,1 253,24 301,1 277,1 265,1 253,25
301,1 277,1 253,27 289,1 277,1 253,26 289,1 277,1 253,25 289,1 277,1 253,24 289,1 277,1 253,22
289,1 277,1 253,21 289,1 265,1 253,20 277,1 265,1 253,19 277,1 265,1 253,18 277,1 265,1 253,17
277,1 253,17 265,1 253,16 265,1 253,15 -229,2 -253,1 -217,1 -253,2 -229,1 -253,13 253,1 -253,4
253,3 -253,4 253,4 -253,3 265,1 253,5 -253,3 253,7 -253,2 277,1 253,8 -253,2 265,1 253,9 -253,1
313,1 265,1 253,10 -253,1 289,1 265,1 253,11 301,1 289,1 265,1 253,12 301,1 277,1 265,1 253,13
289,1 277,1 265,1 253,14 289,1 277,1 265,1 253,15 289,1 277,1 265,1 253,16 289,1 277,1 265,1
253,17 289,1 277,1 265,1 253,18 289,1 277,1 265,1 253,19 289,1 277,1 265,1 253,20 289,1 277,1
265,1 253,21 289,1 277,1 265,1 253,22 289,1 277,1 265,1 253,23 289,1 277,1 265,1 253,24 289,1
277,1 253,26 289,1 277,1 253,27 289,1 277,1 253,27 289,1 277,1 253,26 289,1 277,1 253,24 289,1
277,1 253,23 289,1 265,1 253,22 277,1 265,1 253,21 277,1 265,1 253,20 277,1 265,1 253,19 277,1
253,19 265,1 253,18 265,1 253,17 -241,1 -229,1 -253,1 -217,1 -253,16 253,1 -253,4 253,3 -253,4
253,4 -253,3 265,1 253,5 -253,3 253,7 -253,2 277,1 253,8 -253,2 265,1 253,9 -253,1 289,1 265,1
253,10 301,1 289,1 265,1 253,11 301,1 277,1 265,1 253,12 289,1 277,1 265,1 253,13 289,1 277,1
265,1 253,14 289,1 277,1 265,1 253,15 289,1 277,1 265,1 253,16 289,1 277,1 265,1 253,17 289,1
277,1 265,1 253,18 289,1 277,1 265,1 253,19 289,1 277,1 265,1 253,20 289,1 277,1 265,1 253,21
289,1 277,1 265,1 253,22 289,1 277,1 265,1 253,23 289,1 277,1 265,1 253,24 289,1 277,1 265,1
253,25 289,1 277,1 253,27 289,1 277,1 253,28 289,1 277,1 253,27 289,1 277,1 253,25 289,1 277,1
253,24 277,1 265,1 253,23 277,1 265,1 253,22 277,1 265,1 253,21 277,1 265,1 253,20 277,1 265,1
253,19 265,1 253,19 -241,1 -229,1 -253,1 -229,1 -253,16 253,1 -253,4 253,3 -253,4 253,4 -253,3
265,1 253,5 -253,2 301,1 253,7 -253,2 277,1 253,8 -253,1 301,1 265,1 253,9 313,1 289,1 265,1
253,10 301,1 289,1 265,1 253,11 289,1 277,1 265,1 253,12 289,1 277,1 265,1 253,13 289,1 277,1
265,1 253,14 289,1 277,1 265,1 253,15 289,1 277,1 265,1 253,16 289,1 277,1 265,1 253,17 289,1
277,1 265,1 253,18 289,1 277,1 265,1 253,19 289,1 277,1 265,1 253,20 289,1 277,1 265,1 253,21
289,1 277,1 265,1 253,22 289,1 277,1 265,1 253,23 289,1 277,1 265,1 253,24 289,1 277,1 265,1
253,25 289,1 277,1 265,1 253,26 289,1 277,1 253,28 289,1 277,1 253,27 289,1 277,1 253,26 289,1
277,1 253,25 277,1 265,1 253,24 277,1 265,1 253,23 277,1 265,1 253,22 277,1 265,1 253,21 277,1
265,1 253,20 -241,2 -253,1 -241,1 -253,16 253,1 -253,4 265,1 253,2 -253,4 253,4 -253,3 265,1
253,5 -253,2 289,1 265,1 253,6 -253,2 277,1 253,8 -253,1 301,1 277,1 253,9 313,1 289,1 265,1
253,10 301,1 289,1 265,1 253,11 289,1 277,1 265,1 253,12 289,1 277,1 265,1 253,13 289,1 277,1
265,1 253,14 289,1 277,1 265,1 253,15 289,1 277,1 265,1 253,16 289,1 277,1 265,1 253,17 289,1
277,1 265,1 253,18 289,1 277,1 265,1 253,19 289,1 277,1 265,1 253,20 289,1 277,1 265,1 253,21
289,1 277,1 265,1 253,22 289,1 277,1 265,1 253,23 289,1 277,1 265,1 253,24 289,1 277,1 265,1
253,25 289,1 277,1 265,1 253,26 289,1 277,1 265,1 253,27 289,1 277,1 265,1 253,27 289,1 277,1
253,27 289,1 277,1 253,26 289,1 277,1 253,25 277,1 265,1 253,24 277,1 265,1 253,23 277,1 265,1
253,22 -253,1 -241,1 -253,18 253,1 -253,4 277,1 253,2 -253,4 265,1 253,3 -253,3 277,1 253,5
-253,2 301,1 265,1 253,6 -253,2 289,1 265,1 253,7 337,1 301,1 277,1 253,9 313,1 289,1 277,1
253,10 301,1 289,1 265,1 253,11 301,1 289,1 265,1 253,12 289,1 277,1 265,1 253,13 289,1 277,1
265,1 253,14 289,1 277,1 265,1 253,15 289,1 277,1 265,1 253,16 289,1 277,1 265,1 253,17 289,1
277,1 265,1 253,18 289,1 277,1 265,1 253,19 289,2 265,1 253,20 289,2 265,1 253,21 289,1 277,1
265,1 253,22 289,1 277,1 265,1 253,23 289,1 277,1 265,1 253,24 289,1 277,1 265,1 253,25 289,1
277,1 265,1 253,26 289,1 277,1 265,1 253,27 289,1 277,1 265,1 253,28 289,1 277,1 265,1 253,27
289,1 277,1 265,1 253,26 289,1 277,1 253,26 289,1 277,1 253,25 277,1 265,1 253,24 -253,1 -241,1
-253,18 265,1 -253,4 289,1 253,2 -253,4 265,1 253,3 -253,3 289,1 265,1 253,4 -253,2 301,1 277,1
253,6 -253,1 337,1 289,1 265,1 253,7 325,1 301,1 277,1 265,1 253,8 313,1 301,1 277,1 265,1 253,9
301,1 289,1 277,1 265,1 253,10 301,1 289,1 277,1 253,12 289,2 277,1 253,13 289,2 277,1 253,14
289,2 277,1 253,15 289,2 265,1 253,16 289,2 265,1 253,17 289,2 277,1 253,18 289,2 277,1 253,19
289,2 277,1 253,20 289,2 277,1 253,21 289,2 277,1 253,22 289,2 265,1 253,23 289,2 265,1 253,24
289,2 265,1 253,25 289,1 277,1 265,1 253,26 289,1 277,1 265,1 253,27 289,1 277,1 265,1 253,28
289,1 277,1 265,1 253,28 289,1 277,1 265,1 253,27 289,1 277,1 265,1 253,26 289,1 277,1 265,1
253,25 -253,20 277,1 -253,4 301,1 265,1 253,1 -253,4 277,1 253,3 -253,3 289,1 265,1 253,4 -253,2
301,1 277,1 265,1 253,5 -253,1 325,1 289,1 277,1 253,7 325,1 313,1 289,1 265,1 253,8 313,1 301,1
277,1 265,1 253,9 301,1 289,1 277,1 265,1 253,10 301,1 289,1 277,1 265,1 253,11 301,1 289,1
277,1 265,1 253,12 301,1 289,1 277,1 265,1 253,13 289,2 277,1 265,1 253,14 289,2 277,1 265,1
253,15 289,2 277,1 265,1 253,16 289,2 277,1 265,1 253,17 289,2 277,1 265,1 253,18 289,2 277,1
265,1 253,19 289,2 277,1 265,1 253,20 301,1 289,1 277,1 265,1 253,21 289,2 277,1 265,1 253,22
289,2 277,1 253,24 289,2 277,1 253,25 289,2 277,1 253,26 289,2 265,1 253,27 289,2 265,1 253,28
289,1 277,1 265,1 253,29 289,1 277,1 265,1 253,28 289,1 277,1 265,1 253,27 289,1 277,1 265,1
253,26 -253,1 -265,1 -253,18 289,1 -253,4 313,1 277,1 253,1 -253,4 289,1 265,1 253,2 -253,3
301,1 277,1 253,4 -253,2 313,1 289,1 265,1 253,5 -253,1 325,1 301,1 277,1 265,1 253,6 325,1
313,1 289,1 277,1 265,1 253,7 313,1 301,1 289,1 265,1 253,9 301,2 277,1 265,1 253,10 301,1 289,1
277,1 265,1 253,11 301,1 289,1 277,1 265,1 253,12 301,1 289,1 277,1 265,1 253,13 301,1 289,1
277,1 265,1 253,14 301,1 289,1 277,1 265,1 253,15 301,1 289,1 277,1 265,1 253,16 301,1 289,1
277,1 265,1 253,17 301,1 289,1 277,1 265,1 253,18 301,1 289,1 277,1 265,1 253,19 301,1 289,1
277,1 265,1 253,20 301,1 289,1 277,1 265,1 253,21 301,1 289,1 277,1 265,1 253,22 301,1 289,1
277,1 265,1 253,23 301,1 289,1 277,1 265,1 253,24 301,1 289,1 277,1 265,1 253,25 289,2 277,1
265,1 253,26 289,2 277,1 253,28 289,2 277,1 253,29 289,2 265,1 253,29 289,1 277,1 265,1 253,28
-253,1 -265,1 -253,24 289,1 265,1 -253,4 289,1 277,1 253,2 -253,3 301,1 277,1 265,1 253,3 -253,2
325,1 289,1 277,1 253,5 -253,1 337,1 301,1 289,1 265,1 253,6 325,1 313,1 301,1 277,1 265,1 253,7
313,2 289,1 277,1 265,1 253,8 313,1 301,1 289,1 277,1 265,1 253,9 301,2 289,1 277,1 265,1 253,10
301,2 289,1 277,1 265,1 253,11 301,1 289,1 277,1 265,1 253,13 301,1 289,1 277,1 265,1 253,14
301,1 289,1 277,1 265,1 253,15 301,1 289,1 277,1 265,1 253,16 301,1 289,1 277,1 265,1 253,17
301,1 289,1 277,1 265,1 253,18 301,1 289,1 277,1 265,1 253,19 301,1 289,1 277,1 265,1 253,20
301,1 289,1 277,1 265,1 253,21 301,1 289,1 277,1 265,1 253,22 301,1 289,1 277,1 265,1 253,23
301,1 289,1 277,1 265,1 253,24 301,1 289,1 277,1 265,1 253,25 301,1 289,1 277,1 265,1 253,26
301,1 289,1 277,1 265,1 253,27 301,1 289,1 277,1 265,1 253,28 301,1 289,1 277,1 265,1 253,29
289,2 277,1 253,29 -265,1 -277,1 -253,1 -265,1 -253,22 301,1 277,1 -253,4 301,1 277,1 265,1
253,1 -253,3 313,1 289,1 277,1 253,3 -253,2 325,1 301,1 277,1 265,1 253,4 -253,1 337,1 313,1
289,1 277,1 265,1 253,5 337,1 325,1 301,1 289,1 277,1 265,1 253,6 325,1 313,1 301,1 277,1 265,1
253,8 313,1 301,1 289,1 277,1 265,1 253,9 313,1 301,1 289,1 277,1 265,1 253,10 301,2 289,1 277,1
265,1 253,11 301,2 289,1 277,1 265,1 253,12 301,2 289,1 277,1 265,1 253,13 301,2 289,1 277,1
265,1 253,14 301,2 289,1 277,1 265,1 253,15 301,2 289,1 277,1 265,1 253,16 301,2 289,1 277,1
265,1 253,17 301,2 289,1 277,1 265,1 253,18 301,2 289,1 277,1 265,1 253,19 301,2 289,1 277,1
265,1 253,20 301,2 289,1 277,1 265,1 253,21 301,2 289,1 277,1 253,23 301,1 289,1 277,2 253,24
301,1 289,1 277,1 265,1 253,25 301,1 289,1 277,1 265,1 253,26 301,1 289,1 277,1 265,1 253,27
301,1 289,1 277,1 265,1 253,28 301,1 289,1 277,1 265,1 253,29 -277,2 -253,1 -265,1 -253,22 301,1
277,1 -253,4 313,1 289,1 277,1 253,1 -253,3 325,1 301,1 277,1 265,1 253,2 -253,2 337,1 313,1
289,1 277,1 265,1 253,3 373,1 337,1 313,1 301,1 277,1 265,1 253,5 337,1 325,1 313,1 289,1 277,1
265,1 253,6 325,1 313,1 301,1 289,1 277,1 265,1 253,7 313,2 301,1 289,1 277,1 265,1 253,8 313,1
301,1 289,1 277,2 265,1 253,9 313,1 301,1 289,1 277,1 265,1 253,11 313,1 301,1 289,1 277,1 265,1
253,12 301,2 289,1 277,1 265,1 253,13 301,2 289,1 277,1 265,1 253,14 301,2 289,1 277,1 265,1
253,15 301,2 289,1 277,1 265,1 253,16 301,2 289,1 277,1 265,1 253,17 301,2 289,1 277,1 265,1
253,18 301,2 289,1 277,1 265,1 253,19 301,2 289,1 277,1 265,1 253,20 301,2 289,1 277,1 265,1
253,21 301,2 289,1 277,1 265,1 253,22 301,2 289,1 277,1 265,1 253,23 301,2 289,1 277,1 265,1
253,24 301,2 289,1 277,1 265,1 253,25 301,2 289,1 277,1 265,1 253,26 301,2 289,1 277,1 253,28
301,1 289,1 277,1 265,1 253,29 -277,2 -253,1 -265,1 -253,16 301,1 -253,4 301,1 289,1 265,1
-253,3 313,1 289,1 277,1 265,1 253,1 -253,1 361,1 325,1 301,1 289,1 265,1 253,3 337,1 325,1
313,1 289,1 277,1 265,1 253,4 325,1 313,1 301,1 289,1 277,1 265,1 253,5 313,2 289,1 277,1 265,2
253,6 313,1 301,1 289,1 277,1 265,1 253,8 301,2 289,1 277,1 265,1 253,9 301,2 289,1 277,1 265,1
253,10 301,1 289,2 277,1 265,1 253,11 301,1 289,2 277,1 265,1 253,12 301,1 289,1 277,2 265,1
253,13 301,1 289,1 277,2 265,1 253,14 301,1 289,1 277,2 265,1 253,15 301,1 289,1 277,2 265,1
253,16 301,1 289,1 277,2 265,1 253,17 301,1 289,1 277,2 265,1 253,18 301,1 289,1 277,2 265,1
253,19 301,1 289,1 277,1 265,2 253,20 301,1 289,1 277,1 265,2 253,21 301,1 289,1 277,1 265,1
253,23 301,1 289,1 277,1 265,1 253,24 301,1 289,1 277,1 265,1 253,25 301,1 289,1 277,1 265,1
253,26 301,1 289,1 277,1 265,1 253,27 -289,1 -277,1 -253,1 -277,1 -253,2 -265,1 -253,13 313,1
-253,4 313,1 289,1 277,1 -253,3 325,1 301,1 289,1 265,1 253,1 -253,1 361,1 325,1 313,1 289,1
277,1 265,1 253,2 349,1 337,1 313,1 301,1 289,1 277,1 265,1 253,3 325,2 301,1 289,1 277,1 265,1
253,5 325,1 313,1 301,1 289,1 277,1 265,1 253,6 313,2 301,1 289,1 277,1 265,1 253,7 313,1 301,1
289,1 277,2 265,1 253,8 301,2 289,1 277,1 265,2 253,9 301,2 289,1 277,1 265,1 253,11 301,2 289,1
277,1 265,1 253,12 301,2 289,1 277,1 265,1 253,13 301,2 289,1 277,1 265,1 253,14 301,2 289,1
277,1 265,1 253,15 301,1 289,2 277,1 265,1 253,16 301,2 289,1 277,1 265,1 253,17 301,2 289,1
277,1 265,1 253,18 301,2 289,1 277,1 265,1 253,19 301,2 289,1 277,1 265,1 253,20 301,2 289,1
277,1 265,1 253,21 301,1 289,2 277,1 265,1 253,22 301,1 289,2 277,1 265,1 253,23 301,1 289,2
277,1 265,1 253,24 301,1 289,2 277,1 265,1 253,25 301,1 289,1 277,2 265,1 253,26 -301,1 -289,1
-253,1 -277,1 -253,2 -265,1 -253,3 -265,1 -253,9 325,1 -253,4 325,1 301,1 289,1 -253,3 325,1
313,1 289,1 277,1 265,1 -253,1 373,1 337,1 313,1 301,1 289,1 277,1 265,1 253,1 349,1 337,1 325,1
301,1 289,1 277,1 265,1 253,3 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,4 325,1 313,1 301,1
289,1 277,2 265,1 253,5 325,1 313,1 301,1 289,1 277,1 265,1 253,7 313,2 301,1 289,1 277,1 265,1
253,8 313,1 301,1 289,2 277,1 265,1 253,9 313,1 301,1 289,2 277,1 265,1 253,10 313,1 301,1 289,1
277,2 265,1 253,11 301,2 289,1 277,2 265,1 253,12 301,2 289,1 277,2 265,1 253,13 301,2 289,1
277,1 265,2 253,14 301,2 289,1 277,1 265,2 253,15 301,2 289,1 277,1 265,2 253,16 301,2 289,1
277,1 265,2 253,17 301,2 289,1 277,1 265,1 253,19 301,2 289,1 277,1 265,1 253,20 301,2 289,1
277,1 265,1 253,21 301,2 289,1 277,1 265,1 253,22 301,2 289,1 277,1 265,1 253,23 301,2 289,1
277,1 265,1 253,24 301,2 289,1 277,1 265,1 253,25 -313,1 -289,1 -253,1 -277,1 -253,2 -265,1
-253,3 -265,1 -253,9 337,1 -253,4 337,1 313,1 289,1 -253,3 337,1 313,1 301,1 289,1 277,1 -253,1
373,1 337,1 325,1 301,1 289,1 277,1 265,1 253,1 361,1 349,1 325,1 313,1 301,1 289,1 277,1 265,1
253,2 337,2 313,1 301,1 289,1 277,1 265,2 253,3 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,5
325,1 313,1 301,2 289,1 277,1 265,1 253,6 325,1 313,1 301,1 289,1 277,2 265,1 253,7 313,2 301,1
289,1 277,2 265,1 253,8 313,2 301,1 289,1 277,1 265,2 253,9 313,1 301,2 289,1 277,1 265,1 253,11
313,1 301,2 289,1 277,1 265,1 253,12 313,1 301,1 289,2 277,1 265,1 253,13 313,1 301,1 289,2
277,1 265,1 253,14 313,1 301,1 289,2 277,1 265,1 253,15 301,2 289,2 277,1 265,1 253,16 313,1
301,1 289,2 277,1 265,1 253,17 313,1 301,1 289,2 277,1 265,1 253,18 313,1 301,1 289,2 277,1
265,1 253,19 313,1 301,1 289,2 277,1 265,1 253,20 313,1 301,1 289,1 277,2 265,1 253,21 313,1
301,1 289,1 277,2 265,1 253,22 313,1 301,1 289,1 277,2 265,1 253,23 301,2 289,1 277,1 265,1
253,25 -313,1 -301,1 -265,1 -289,1 -265,1 -253,1 -277,1 -265,1 -253,2 -265,1 -253,4 -265,1
-253,4 349,1 -265,1 -253,3 349,1 325,1 301,1 -253,3 349,1 325,1 313,1 289,1 277,1 -253,1 385,1
349,1 325,1 313,1 301,1 289,1 277,1 265,1 361,1 349,1 337,1 325,1 301,1 289,1 277,1 265,2 253,1
349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,3 337,1 325,1 313,1 301,2 289,1 277,1 265,1
253,4 325,2 313,1 301,1 289,1 277,2 265,1 253,5 325,2 313,1 301,1 289,1 277,1 265,1 253,7 325,1
313,1 301,2 289,1 277,1 265,1 253,8 313,2 301,1 289,2 277,1 265,1 253,9 313,2 301,1 289,2 277,1
265,1 253,10 313,2 301,1 289,1 277,2 265,1 253,11 313,2 301,1 289,1 277,2 265,1 253,12 313,1
301,2 289,1 277,2 265,1 253,13 313,1 301,2 289,1 277,1 265,2 253,14 313,1 301,2 289,1 277,1
265,2 253,15 313,1 301,2 289,1 277,1 265,1 253,17 313,1 301,2 289,1 277,1 265,1 253,18 313,1
301,2 289,1 277,1 265,1 253,19 313,1 301,2 289,1 277,1 265,1 253,20 313,1 301,2 289,1 277,1
265,1 253,21 313,1 301,2 289,1 277,1 265,1 253,22 313,1 301,2 289,1 277,1 265,1 253,23 313,1
301,2 289,1 277,1 265,1 253,24 -325,1 -301,1 -265,1 -289,1 -265,1 -253,1 -277,1 -265,1 -253,2
-277,1 -265,1 -253,3 -265,1 -253,4 361,1 -265,1 -253,3 361,1 337,1 313,1 -265,1 -253,2 361,1
337,1 313,1 301,1 289,1 -265,1 397,1 361,1 337,1 325,1 313,1 301,1 289,1 277,1 373,1 361,1 337,1
325,1 313,1 301,1 289,1 277,1 265,1 253,1 349,2 337,1 325,1 301,2 289,1 277,1 265,1 253,2 349,1
337,1 325,1 313,1 301,1 289,1 277,2 265,1 253,3 337,1 325,1 313,2 301,1 289,1 277,1 265,1 253,5
325,2 313,1 301,1 289,2 277,1 265,1 253,6 325,2 313,1 301,1 289,2 277,1 265,1 253,7 325,1 313,2
301,1 289,1 277,2 265,1 253,8 325,1 313,1 301,2 289,1 277,1 265,2 253,9 313,2 301,2 289,1 277,1
265,1 253,11 313,2 301,2 289,1 277,1 265,1 253,12 313,2 301,2 289,1 277,1 265,1 253,13 313,2
301,1 289,2 277,1 265,1 253,14 313,2 301,1 289,2 277,1 265,1 253,15 313,2 301,1 289,2 277,1
265,1 253,16 313,2 301,1 289,2 277,1 265,1 253,17 313,2 301,1 289,2 277,1 265,1 253,18 313,2
301,1 289,2 277,1 265,1 253,19 313,2 301,1 289,1 277,2 265,1 253,20 313,2 301,1 289,1 277,2
265,1 253,21 313,2 301,1 289,1 277,1 265,2 253,22 -325,1 -313,1 -277,1 -301,1 -277,1 -253,1
-289,1 -265,1 -253,2 -277,1 -265,1 -253,3 -277,1 -265,1 -253,4 -265,1 -253,3 373,1 349,1 325,1
-265,1 -253,2 373,1 349,1 325,1 313,1 301,1 -265,1 -253,1 373,1 349,1 337,1 313,1 301,1 289,1
277,1 385,1 373,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 361,1 349,1 337,1 325,1 313,1
301,1 289,1 277,2 265,1 253,1 349,2 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,3 349,1 337,1
325,1 313,1 301,1 289,2 277,1 265,1 253,4 337,2 325,1 313,1 301,1 289,1 277,2 265,1 253,5 337,1
325,1 313,2 301,1 289,1 277,1 265,2 253,6 325,2 313,1 301,2 289,1 277,1 265,1 253,8 325,2 313,1
301,2 289,1 277,1 265,1 253,9 325,1 313,2 301,1 289,2 277,1 265,1 253,10 325,1 313,2 301,1 289,2
277,1 265,1 253,11 325,1 313,2 301,1 289,1 277,2 265,1 253,12 325,1 313,2 301,1 289,1 277,2
265,1 253,13 325,1 313,2 301,1 289,1 277,2 265,1 253,14 313,2 301,2 289,1 277,1 265,2 253,15
313,2 301,2 289,1 277,1 265,2 253,16 325,1 313,1 301,2 289,1 277,1 265,1 253,18 313,2 301,2
289,1 277,1 265,1 253,19 313,2 301,2 289,1 277,1 265,1 253,20 313,2 301,2 289,1 277,1 265,1
253,21 313,2 301,2 289,1 277,1 265,1 253,22 -337,1 -313,1 -277,1 -301,1 -277,1 -253,1 -289,1
-277,1 -253,2 -289,1 -265,1 -253,3 -277,1 -265,1 -253,4 -277,1 -265,1 -253,2 397,1 361,1 337,1
-265,2 -253,1 385,1 361,1 337,1 325,1 313,1 -265,1 -253,1 385,1 361,1 337,1 325,1 313,1 301,1
289,1 385,1 373,1 361,1 349,1 325,1 313,1 301,1 289,2 277,1 373,1 361,1 349,1 337,1 325,1 313,1
301,1 289,1 277,1 265,1 253,1 361,1 349,1 337,1 325,1 313,1 301,2 289,1 277,1 265,1 253,2 349,2
337,1 325,1 313,1 301,1 289,1 277,2 265,1 253,3 337,2 325,1 313,2 301,1 289,1 277,1 265,2 253,4
337,2 325,1 313,1 301,2 289,1 277,1 265,1 253,6 337,1 325,2 313,1 301,1 289,2 277,1 265,1 253,7
337,1 325,1 313,2 301,1 289,2 277,1 265,1 253,8 325,2 313,2 301,1 289,1 277,2 265,1 253,9 325,2
313,1 301,2 289,1 277,1 265,2 253,10 325,2 313,1 301,2 289,1 277,1 265,1 253,12 325,2 313,1
301,2 289,1 277,1 265,1 253,13 325,2 313,1 301,2 289,1 277,1 265,1 253,14 325,1 313,2 301,1
289,2 277,1 265,1 253,15 325,1 313,2 301,1 289,2 277,1 265,1 253,16 325,1 313,2 301,1 289,2
277,1 265,1 253,17 325,1 313,2 301,1 289,2 277,1 265,1 253,18 325,1 313,2 301,1 289,2 277,1
265,1 253,19 325,1 313,2 301,1 289,1 277,2 265,1 253,20 325,1 313,2 301,1 289,1 277,2 265,1
253,21 -337,1 -313,1 -289,1 -313,1 -289,1 -265,1 -301,1 -289,1 -265,2 -301,1 -289,1 -265,2
-253,1 -289,1 -277,1 -265,2 -253,1 337,1 -289,1 -277,1 -265,1 373,1 337,1 313,1 301,1 -277,2
361,1 337,1 325,1 301,1 289,1 277,1 373,1 361,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 349,1
337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,2 337,1 325,1 313,1 301,1 289,2 277,1 265,1 253,3
325,2 313,1 301,1 289,1 277,1 265,2 253,4 325,1 313,1 301,1 289,2 277,1 265,1 253,6 313,2 301,1
289,1 277,2 265,1 253,7 313,1 301,2 289,1 277,2 265,1 253,8 301,2 289,2 277,1 265,2 253,9 301,2
289,2 277,1 265,2 253,10 301,2 289,1 277,2 265,1 253,12 301,2 289,1 277,2 265,1 253,13 301,2
289,1 277,2 265,1 253,14 301,1 289,2 277,2 265,1 253,15 301,1 289,2 277,2 265,1 253,16 301,1
289,2 277,1 265,2 253,17 301,1 289,2 277,1 265,2 253,18 301,1 289,2 277,1 265,2 253,19 301,1
289,2 277,1 265,2 253,20 -349,1 -325,1 -301,1 -313,1 -301,1 -277,1 -313,1 -289,1 -277,1 -265,1
-301,1 -289,1 -277,1 -265,1 -253,1 -289,2 -277,1 -265,1 -253,1 349,1 -289,1 -277,1 -265,1 373,1
349,1 325,1 313,1 -289,1 -277,1 361,1 349,1 325,1 313,1 301,1 289,1 373,1 361,1 349,1 325,1
313,1 301,1 289,1 277,1 265,1 349,2 325,1 313,2 301,1 289,1 277,1 265,1 253,1 337,2 325,1 313,1
301,1 289,1 277,1 265,2 253,2 325,2 313,1 301,1 289,2 277,1 265,1 253,4 325,1 313,2 301,1 289,1
277,2 265,1 253,5 313,2 301,2 289,1 277,1 265,2 253,6 313,2 301,1 289,2 277,1 265,2 253,7 313,1
301,2 289,1 277,2 265,1 253,9 313,1 301,2 289,1 277,2 265,1 253,10 301,2 289,2 277,2 265,1
253,11 301,2 289,2 277,1 265,2 253,12 301,2 289,2 277,1 265,2 253,13 301,2 289,2 277,1 265,2
253,14 301,2 289,2 277,1 265,1 253,16 301,2 289,1 277,2 265,1 253,17 301,2 289,1 277,2 265,1
253,18 301,2 289,1 277,2 265,1 253,19 -361,1 -325,1 -301,1 -325,1 -301,1 -277,1 -313,1 -301,1
-277,1 -265,1 -301,1 -289,1 -277,2 -253,1 -301,1 -289,1 -277,1 -265,1 -253,1 349,1 -289,2 -277,1
385,1 349,1 337,1 313,1 -289,1 -277,1 373,1 349,1 337,1 325,1 301,1 289,1 373,2 349,1 337,1
325,1 313,1 301,1 289,1 277,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,2 349,1 337,1
325,1 313,1 301,2 289,1 277,1 265,1 253,2 337,1 325,2 313,1 301,1 289,1 277,2 265,1 253,3 325,2
313,1 301,2 289,1 277,1 265,2 253,4 325,1 313,2 301,1 289,2 277,1 265,1 253,6 313,2 301,2 289,1
277,2 265,1 253,7 313,2 301,1 289,2 277,1 265,2 253,8 313,2 301,1 289,2 277,1 265,2 253,9 313,1
301,2 289,2 277,1 265,2 253,10 313,1 301,2 289,1 277,2 265,1 253,12 301,3 289,1 277,2 265,1
253,13 301,2 289,2 277,2 265,1 253,14 301,2 289,2 277,2 265,1 253,15 301,2 289,2 277,1 265,2
253,16 301,2 289,2 277,1 265,2 253,17 301,2 289,2 277,1 265,2 253,18 -361,1 -337,1 -313,1 -337,1
-313,1 -289,1 -325,1 -313,1 -289,1 -277,1 -313,1 -301,1 -289,1 -277,1 -265,1 -313,1 -301,1
-289,1 -277,1 -265,1 373,1 -301,1 -289,2 -277,1 361,1 337,1 325,1 -301,1 -289,1 385,1 361,1
337,1 325,1 313,1 289,1 397,1 373,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 361,1 349,1 337,1
325,1 313,1 301,1 289,1 277,1 265,2 349,1 337,1 325,1 313,1 301,2 289,1 277,1 265,1 253,2 337,1
325,1 313,2 301,1 289,1 277,1 265,2 253,3 325,2 313,1 301,1 289,2 277,1 265,1 253,5 325,1 313,1
301,2 289,1 277,2 265,1 253,6 313,2 301,1 289,2 277,1 265,2 253,7 313,2 301,1 289,2 277,1 265,2
253,8 313,1 301,2 289,1 277,2 265,1 253,10 301,2 289,2 277,2 265,1 253,11 301,2 289,2 277,1
265,2 253,12 301,2 289,2 277,1 265,2 253,13 301,2 289,1 277,2 265,2 253,14 301,2 289,1 277,2
265,1 253,16 301,1 289,2 277,2 265,1 253,17 301,1 289,2 277,2 265,1 253,18 -373,1 -337,1 -313,1
-337,1 -313,1 -301,1 -337,1 -313,1 -289,2 -325,1 -313,1 -301,1 -289,1 -265,1 -313,1 -301,1
-289,2 -277,1 385,1 -313,1 -301,1 -289,2 373,1 349,1 325,1 -301,1 -289,1 397,1 361,1 349,1 325,1
313,1 301,1 397,1 385,1 361,1 349,1 325,1 313,1 301,1 289,1 277,1 361,2 349,1 325,1 313,2 301,1
289,1 277,1 265,1 349,2 337,1 325,1 313,1 301,1 289,1 277,2 265,1 253,1 337,2 325,1 313,1 301,1
289,2 277,1 265,1 253,3 337,1 325,1 313,2 301,1 289,1 277,2 265,1 253,4 325,2 313,1 301,1 289,2
277,1 265,2 253,5 325,1 313,2 301,1 289,2 277,1 265,1 253,7 313,2 301,2 289,1 277,2 265,1 253,8
313,2 301,1 289,2 277,1 265,2 253,9 313,1 301,2 289,2 277,1 265,2 253,10 313,1 301,2 289,1 277,2
265,2 253,11 301,2 289,2 277,2 265,1 253,13 301,2 289,2 277,2 265,1 253,14 301,2 289,2 277,2
265,1 253,15 301,2 289,2 277,1 265,2 253,16 -373,1 -349,1 -325,1 -349,1 -325,1 -301,1 -337,1
-325,1 -301,1 -289,1 -325,1 -313,1 -301,1 -289,1 -277,1 -313,2 -301,1 -289,1 -277,1 385,1 -313,1
-301,1 -289,2 373,1 349,1 337,1 -313,1 -301,1 397,1 373,1 349,1 337,1 325,1 313,1 397,1 385,1
361,1 349,1 337,1 325,1 313,1 301,1 289,1 373,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,2
349,2 337,1 325,1 313,1 301,2 289,1 277,1 265,1 253,1 349,1 337,1 325,1 313,2 301,1 289,1 277,2
265,1 253,2 337,1 325,2 313,1 301,2 289,1 277,1 265,2 253,3 325,2 313,2 301,1 289,1 277,2 265,1
253,5 325,2 313,1 301,2 289,1 277,2 265,1 253,6 325,1 313,2 301,1 289,2 277,1 265,2 253,7 313,2
301,2 289,1 277,2 265,2 253,8 313,2 301,2 289,1 277,2 265,1 253,10 313,2 301,1 289,2 277,2 265,1
253,11 313,1 301,2 289,2 277,1 265,2 253,12 313,1 301,2 289,2 277,1 265,2 253,13 301,3 289,1
277,2 265,2 253,14 301,3 289,1 277,2 265,1 253,16 -373,1 -349,1 -325,1 -349,1 -325,1 -301,1
-337,1 -325,1 -301,1 -289,1 -337,1 -325,1 -301,2 -277,1 -325,1 -313,1 -301,1 -289,1 -277,1 385,1
-313,2 -301,1 -289,1 373,1 361,1 337,1 -313,1 -301,1 397,1 373,1 349,1 337,1 325,1 313,1 397,1
385,1 373,1 349,1 337,1 325,1 313,1 301,1 289,1 373,1 361,1 349,1 337,1 325,1 313,2 301,1 289,1
277,1 361,1 349,1 337,1 325,2 313,1 301,1 289,1 277,2 265,1 349,1 337,2 325,1 313,1 301,2 289,1
277,1 265,2 253,1 337,2 325,1 313,2 301,1 289,1 277,2 265,1 253,3 337,1 325,2 313,1 301,2 289,1
277,2 265,1 253,4 325,2 313,2 301,1 289,2 277,1 265,2 253,5 325,2 313,1 301,2 289,1 277,2 265,1
253,7 325,1 313,2 301,1 289,2 277,2 265,1 253,8 313,2 301,2 289,2 277,1 265,2 253,9 313,2 301,2
289,2 277,1 265,2 253,10 313,2 301,2 289,1 277,2 265,1 253,12 313,2 301,1 289,2 277,2 265,1
253,13 313,1 301,2 289,2 277,2 265,1 253,14 313,1 301,2 289,2 277,1 265,2 253,15 -385,1 -361,1
-337,1 -349,1 -325,1 -313,1 -349,1 -325,1 -313,1 -301,1 -337,1 -325,1 -313,1 -301,1 -277,1
-325,1 -313,2 -301,1 -289,1 397,1 -325,1 -313,1 -301,2 385,1 361,1 349,1 -313,2 397,1 373,1
361,1 349,1 337,1 325,1 397,1 385,1 373,1 361,1 349,1 337,1 325,1 313,1 301,1 373,2 361,1 349,1
337,1 325,1 313,1 301,1 289,2 361,2 349,1 337,1 325,1 313,1 301,2 289,1 277,1 265,1 349,2 337,1
325,1 313,2 301,1 289,2 277,1 265,1 253,1 349,1 337,1 325,2 313,1 301,2 289,1 277,2 265,1 253,2
337,2 325,1 313,2 301,1 289,2 277,1 265,2 253,3 337,1 325,2 313,1 301,2 289,1 277,2 265,1 253,5
325,2 313,2 301,1 289,2 277,2 265,1 253,6 325,2 313,1 301,2 289,2 277,1 265,2 253,7 325,1 313,2
301,2 289,1 277,2 265,1 253,9 313,3 301,1 289,2 277,2 265,1 253,10 313,2 301,2 289,2 277,2 265,1
253,11 313,2 301,2 289,2 277,1 265,2 253,12 313,2 301,2 289,2 277,1 265,2 253,13 313,2 301,2
289,1 277,2 265,1 253,15 -397,1 -385,2 -373,2 -349,1 -361,2 -337,1 -325,1 -349,2 -337,1 -313,1
-301,1 -337,1 -349,1 -337,1 -313,1 -301,1 -289,1 -337,2 -325,1 -313,1 397,1 361,1 349,1 -325,3
385,1 361,1 337,1 325,1 313,1 421,1 397,1 373,1 361,1 337,1 325,1 313,1 301,1 289,1 373,1 361,1
349,1 337,1 325,1 313,2 301,1 289,1 277,1 361,1 349,1 337,1 325,2 313,1 301,1 289,1 277,2 265,1
349,1 337,2 325,1 313,1 301,1 289,2 277,1 265,2 253,1 337,2 325,1 313,1 301,2 289,1 277,2 265,1
253,3 325,2 313,2 301,1 289,2 277,1 265,2 253,4 325,2 313,1 301,2 289,1 277,2 265,1 253,6 325,1
313,2 301,1 289,2 277,2 265,1 253,7 313,2 301,2 289,2 277,1 265,2 253,8 313,2 301,1 289,2 277,2
265,2 253,9 313,1 301,2 289,2 277,2 265,1 253,11 313,1 301,2 289,2 277,1 265,2 253,12 301,3
289,1 277,2 265,2 253,13 -409,1 -397,1 -385,2 -373,1 -349,1 -373,1 -361,1 -349,1 -325,1 -361,2
-337,1 -325,1 -313,1 -349,2 -337,1 -325,1 -313,1 -289,1 -337,2 -325,1 -313,1 397,1 373,1 349,1
-337,2 421,1 385,1 361,1 349,1 337,1 325,1 409,1 397,1 373,1 361,1 349,1 337,1 325,1 313,1 301,1
373,2 361,1 349,1 337,1 325,1 313,1 301,1 289,2 361,2 349,1 337,1 325,1 313,1 301,2 289,1 277,1
265,1 349,2 337,1 325,1 313,2 301,1 289,1 277,2 265,1 253,1 337,2 325,2 313,1 301,1 289,2 277,1
265,2 253,2 337,1 325,2 313,1 301,2 289,1 277,2 265,1 253,4 325,2 313,2 301,1 289,2 277,2 265,1
253,5 325,2 313,1 301,2 289,2 277,1 265,2 253,6 325,1 313,2 301,1 289,2 277,2 265,1 253,8 313,2
301,2 289,2 277,2 265,1 253,9 313,2 301,2 289,2 277,1 265,2 253,10 313,2 301,1 289,2 277,2 265,2
253,11 313,1 301,2 289,2 277,2 265,1 253,13 -409,1 -397,1 -385,2 -373,1 -361,1 -373,2 -349,1
-325,1 -361,2 -349,1 -325,1 -313,1 -349,2 -337,1 -325,1 -313,1 -301,1 -349,2 -337,1 -325,1 397,1
373,1 349,1 -337,2 421,1 385,1 373,1 349,1 337,1 325,1 409,1 397,1 385,1 361,1 349,1 337,1 325,1
313,1 301,1 385,1 373,1 361,1 349,1 337,1 325,1 313,2 301,1 289,1 361,2 349,1 337,1 325,2 313,1
301,1 289,2 277,1 349,2 337,1 325,2 313,1 301,2 289,1 277,1 265,2 349,1 337,2 325,1 313,2 301,1
289,2 277,1 265,1 253,2 337,2 325,1 313,2 301,1 289,2 277,2 265,1 253,3 337,1 325,2 313,1 301,2
289,2 277,1 265,2 253,4 325,2 313,2 301,1 289,2 277,2 265,1 253,6 325,2 313,1 301,2 289,2 277,1
265,2 253,7 325,1 313,2 301,2 289,1 277,2 265,2 253,8 313,2 301,2 289,2 277,2 265,1 253,10 313,2
301,2 289,2 277,2 265,1 253,11 -421,1 -409,1 -397,2 -385,1 -361,1 -385,1 -373,1 -361,1 -337,1
-373,2 -349,1 -337,1 -313,1 -361,2 -349,1 -337,1 -313,1 -301,1 -349,2 -337,1 -325,1 409,1 385,1
361,1 -337,1 -349,1 421,1 397,1 373,1 361,1 349,1 337,1 421,1 397,1 385,1 373,1 361,1 349,1
337,1 325,1 313,1 385,1 373,1 361,2 349,1 337,1 325,1 313,1 301,1 289,1 373,1 361,1 349,2 337,1
325,1 313,2 301,1 289,1 277,1 361,1 349,2 337,1 325,1 313,2 301,1 289,2 277,1 265,1 349,2 337,1
325,2 313,1 301,2 289,1 277,2 265,1 253,1 337,2 325,2 313,2 301,1 289,2 277,1 265,2 253,2 337,2
325,1 313,2 301,2 289,1 277,2 265,1 253,4 337,1 325,2 313,1 301,2 289,2 277,1 265,2 253,5 325,2
313,2 301,2 289,1 277,2 265,2 253,6 325,2 313,1 301,2 289,2 277,2 265,1 253,8 325,1 313,2 301,2
289,2 277,1 265,2 253,9 313,3 301,2 289,1 277,2 265,2 253,10 -433,1 -409,1 -397,2 -385,1 -361,1
-385,2 -361,1 -337,1 -373,2 -361,1 -337,1 -325,1 -361,2 -349,1 -337,1 -325,1 -313,1 -349,1
-361,1 -349,1 -337,1 409,1 385,1 361,1 -349,2 421,1 397,1 373,1 361,1 349,1 337,1 421,1 409,1
385,1 373,1 361,1 349,1 337,1 325,1 313,1 385,2 373,1 361,1 349,1 337,1 325,2 313,1 301,1 373,2
361,1 349,1 337,1 325,2 313,1 301,1 289,2 361,2 349,1 337,2 325,1 313,1 301,2 289,1 277,2 349,2
337,2 325,1 313,2 301,1 289,2 277,1 265,2 349,1 337,2 325,2 313,1 301,2 289,1 277,2 265,1 253,2
337,2 325,2 313,2 301,1 289,2 277,1 265,2 253,3 337,2 325,1 313,2 301,2 289,1 277,2 265,2 253,4
337,1 325,2 313,2 301,1 289,2 277,2 265,1 253,6 325,2 313,2 301,2 289,2 277,1 265,2 253,7 325,2
313,2 301,2 289,1 277,2 265,2 253,8 325,1 313,2 301,2 289,2 277,2 265,1 253,10 -433,1 -421,1
-397,1 -409,1 -397,1 -373,1 -397,1 -385,1 -361,1 -349,1 -373,2 -361,1 -349,1 -325,1 -373,2
-361,1 -337,1 -325,1 -313,1 -361,2 -349,1 -337,1 421,1 385,1 373,1 -349,2 421,1 397,1 385,1
373,1 361,1 349,1 421,1 409,1 397,1 385,1 373,1 361,1 349,1 337,1 325,1 397,1 385,1 373,1 361,1
349,2 337,1 325,1 313,1 301,1 373,2 361,1 349,2 337,1 325,1 313,2 301,1 289,1 361,2 349,2 337,1
325,2 313,1 301,2 289,1 277,1 361,1 349,2 337,1 325,2 313,1 301,2 289,1 277,2 265,1 349,2 337,2
325,1 313,2 301,1 289,2 277,2 265,1 253,1 349,1 337,2 325,2 313,1 301,2 289,2 277,1 265,2 253,2
337,2 325,2 313,2 301,1 289,2 277,2 265,1 253,4 337,2 325,1 313,2 301,2 289,2 277,1 265,2 253,5
337,1 325,2 313,2 301,2 289,1 277,2 265,2 253,6 325,2 313,2 301,2 289,2 277,2 265,1 253,8 325,2
313,2 301,2 289,2 277,1 265,2 253,9 -445,1 -421,1 -409,2 -397,1 -373,1 -397,1 -385,1 -373,1
-349,1 -385,2 -373,1 -349,1 -337,1 -373,2 -361,1 -349,1 -337,1 -325,1 -361,3 -349,1 421,1 397,1
373,1 -361,2 433,1 409,1 385,1 373,1 361,1 349,1 421,2 397,1 385,1 373,1 361,1 349,1 337,1 325,1
397,2 385,1 373,1 361,1 349,1 337,1 325,2 313,1 385,1 373,2 361,1 349,1 337,2 325,1 313,1 301,2
373,1 361,2 349,1 337,2 325,1 313,2 301,1 289,2 361,2 349,1 337,2 325,2 313,1 301,2 289,1 277,2
349,3 337,1 325,2 313,1 301,2 289,2 277,1 265,2 349,2 337,2 325,1 313,2 301,2 289,1 277,2 265,1
253,2 349,1 337,2 325,2 313,1 301,2 289,2 277,1 265,2 253,3 337,2 325,2 313,2 301,2 289,1 277,2
265,2 253,4 337,2 325,2 313,1 301,2 289,2 277,2 265,1 253,6 337,1 325,2 313,2 301,2 289,2 277,1
265,2 253,7 325,3 313,2 301,2 289,1 277,2 265,2 253,8 -457,1 -433,1 -409,1 -421,1 -409,1 -385,1
-409,1 -397,1 -373,1 -361,1 -385,2 -373,1 -361,1 -337,1 -373,3 -349,1 -337,1 -325,1 -373,2
-361,1 -349,1 433,1 409,1 385,1 -361,2 433,1 409,1 397,1 385,1 373,1 361,1 433,1 421,1 409,1
385,1 373,1 361,2 349,1 337,1 409,1 397,1 385,1 373,1 361,2 349,1 337,1 325,1 313,1 385,2 373,1
361,2 349,1 337,1 325,2 313,1 301,1 373,2 361,1 349,2 337,1 325,2 313,1 301,2 289,1 373,1 361,2
349,1 337,2 325,1 313,2 301,1 289,2 277,1 361,2 349,1 337,2 325,2 313,1 301,2 289,1 277,2 265,1
349,2 337,2 325,2 313,2 301,1 289,2 277,2 265,1 253,1 349,2 337,2 325,1 313,2 301,2 289,2 277,1
265,2 253,2 349,1 337,2 325,2 313,2 301,1 289,2 277,2 265,2 253,3 337,2 325,2 313,2 301,2 289,2
277,1 265,2 253,5 337,2 325,2 313,2 301,2 289,1 277,2 265,2 253,6 -457,1 -433,1 -421,2 -409,1
-385,1 -409,1 -397,1 -385,1 -361,1 -397,2 -373,1 -361,1 -349,1 -385,2 -373,1 -361,1 -349,1
-325,1 -373,2 -361,1 -349,1 433,1 409,1 397,1 -373,2 445,1 421,1 397,1 385,1 373,1 361,1 433,1
421,1 409,1 397,1 385,1 373,1 361,1 349,1 337,1 409,1 397,1 385,2 373,1 361,1 349,1 337,2 325,1
397,1 385,1 373,2 361,1 349,2 337,1 325,1 313,2 385,1 373,2 361,1 349,2 337,1 325,2 313,1 301,2
373,2 361,1 349,2 337,1 325,2 313,1 301,2 289,2 361,2 349,2 337,2 325,1 313,2 301,2 289,1 277,2
361,1 349,2 337,2 325,2 313,1 301,2 289,2 277,1 265,2 349,2 337,2 325,2 313,2 301,2 289,1 277,2
265,1 253,2 349,2 337,2 325,1 313,2 301,2 289,2 277,1 265,2 253,3 349,1 337,2 325,2 313,2 301,2
289,2 277,1 265,2 253,4 337,2 325,2 313,2 301,2 289,2 277,2 265,2 253,5 -469,1 -445,1 -421,1
-433,1 -421,1 -397,1 -421,1 -409,1 -385,1 -373,1 -397,2 -385,1 -361,1 -349,1 -385,2 -373,1
-361,1 -349,1 -337,1 -385,2 -373,1 -361,1 433,1 421,1 397,1 -373,1 481,1 445,1 421,1 409,1 397,1
385,1 373,1 445,1 433,1 409,1 397,1 385,1 373,2 361,1 349,1 409,2 397,1 385,1 373,1 361,2 349,1
337,1 325,1 397,2 385,1 373,1 361,2 349,1 337,2 325,1 313,1 385,2 373,1 361,2 349,1 337,2 325,1
313,2 301,1 373,2 361,2 349,1 337,2 325,2 313,1 301,2 289,1 373,1 361,2 349,2 337,1 325,2 313,2
301,1 289,2 277,1 361,2 349,2 337,2 325,1 313,2 301,2 289,1 277,2 265,1 361,1 349,2 337,2 325,2
313,2 301,1 289,2 277,2 265,1 253,1 349,2 337,2 325,2 313,2 301,2 289,2 277,1 265,2 253,2 349,2
337,2 325,2 313,2 301,1 289,2 277,2 265,1 253,4 349,1 337,2 325,2 313,2 301,2 289,2 277,1 265,2
253,5 -481,1 -445,1 -433,2 -421,1 -397,1 -421,1 -409,1 -397,1 -373,1 -409,2 -385,1 -373,1 -361,1
-397,2 -385,1 -373,1 -361,1 -337,1 -385,2 -373,1 -361,1 445,1 421,1 409,1 -385,1 481,1 445,1
433,1 409,1 397,1 385,1 373,1 445,1 433,1 421,1 409,1 397,1 385,1 373,1 361,1 349,1 421,1 409,1
397,2 385,1 373,1 361,1 349,2 337,1 397,2 385,2 373,1 361,1 349,2 337,1 325,2 385,2 373,2 361,1
349,2 337,1 325,2 313,1 301,1 385,1 373,2 361,1 349,2 337,2 325,1 313,2 301,1 289,1 373,2 361,2
349,1 337,2 325,2 313,1 301,2 289,1 277,1 361,3 349,2 337,1 325,2 313,2 301,1 289,2 277,2 361,2
349,2 337,2 325,2 313,1 301,2 289,2 277,1 265,2 361,1 349,2 337,2 325,2 313,2 301,2 289,1 277,2
265,1 253,2 349,3 337,2 325,1 313,2 301,2 289,2 277,2 265,1 253,3 349,2 337,2 325,2 313,2 301,2
289,2 277,1 265,2 253,4 -481,1 -457,1 -433,1 -445,1 -433,1 -409,1 -433,1 -421,1 -397,1 -385,1
-409,2 -397,1 -373,1 -361,1 -397,2 -385,1 -373,1 -361,1 -349,1 -397,1 -385,2 -373,1 445,1 433,1
409,1 -385,1 481,1 457,1 433,1 421,1 409,1 397,1 385,1 445,2 421,1 409,1 397,1 385,1 373,2 361,1
421,2 409,1 397,1 385,1 373,2 361,1 349,1 337,1 409,1 397,2 385,1 373,2 361,1 349,1 337,2 325,1
397,1 385,2 373,2 361,1 349,2 337,1 325,2 313,1 385,2 373,2 361,1 349,2 337,1 325,2 313,2 301,1
373,3 361,1 349,2 337,2 325,1 313,2 301,2 289,1 373,2 361,1 349,2 337,2 325,2 313,2 301,1 289,2
277,1 361,3 349,2 337,1 325,2 313,2 301,2 289,2 277,1 265,1 361,2 349,2 337,2 325,2 313,2 301,1
289,2 277,2 265,1 253,1 361,1 349,2 337,2 325,2 313,2 301,2 289,2 277,1 265,2 253,2 -481,1
-457,1 -445,2 -433,1 -409,1 -433,1 -421,1 -409,1 -385,1 -421,2 -397,1 -385,1 -373,1 -409,2
-397,1 -373,1 -361,1 -349,1 -397,2 -385,1 -373,1 457,1 433,1 421,1 -385,1 481,1 457,1 445,1
421,1 409,1 397,1 385,1 457,1 445,1 433,1 421,1 409,1 397,1 385,1 373,1 361,1 433,1 421,1 409,1
397,2 385,1 373,1 361,2 349,1 409,2 397,1 385,2 373,1 361,2 349,1 337,2 397,2 385,2 373,1 361,2
349,1 337,2 325,1 313,1 385,3 373,1 361,2 349,2 337,1 325,2 313,1 301,1 385,1 373,2 361,2 349,2
337,1 325,2 313,2 301,1 289,1 373,2 361,2 349,2 337,2 325,2 313,1 301,2 289,2 373,1 361,2 349,2
337,2 325,2 313,2 301,1 289,2 277,2 361,3 349,2 337,2 325,1 313,2 301,2 289,2 277,1 265,2 361,2
349,2 337,2 325,2 313,2 301,2 289,2 277,1 265,1 253,2 -481,1 -469,1 -445,1 -457,1 -433,1 -421,1
-445,1 -433,1 -409,1 -385,1 -421,2 -409,1 -385,1 -373,1 -409,2 -397,1 -385,1 -373,1 -361,1
-397,3 -385,1 457,1 433,1 421,1 -397,1 481,1 457,1 445,1 433,1 421,1 409,1 397,1 457,1 445,1
433,1 421,1 409,1 397,1 385,2 373,1 433,1 421,2 409,1 397,1 385,1 373,2 361,1 349,1 421,1 409,1
397,2 385,1 373,2 361,1 349,2 337,1 409,1 397,2 385,1 373,2 361,1 349,2 337,1 325,2 397,1 385,2
373,2 361,2 349,1 337,2 325,1 313,2 385,2 373,2 361,2 349,1 337,2 325,2 313,1 301,2 385,1 373,2
361,2 349,2 337,1 325,2 313,2 301,2 289,1 373,2 361,2 349,2 337,2 325,2 313,1 301,3 289,1 277,1
373,1 361,2 349,2 337,2 325,2 313,2 301,2 289,2 277,1 265,1 361,3 349,2 337,2 325,2 313,2 301,1
289,2 277,2 265,1 253,1 -481,1 -469,1 -445,1 -457,1 -445,1 -421,1 -445,1 -433,1 -409,1 -397,1
-433,1 -421,1 -409,1 -397,1 -373,1 -421,1 -409,2 -385,1 -373,1 -361,1 -409,2 -397,1 -385,1 457,1
445,1 433,1 -397,1 481,1 469,1 445,1 433,1 421,1 409,1 397,1 457,1 445,1 433,1 421,2 409,1 397,1
385,1 373,1 433,2 421,1 409,1 397,2 385,1 373,1 361,2 421,2 409,1 397,1 385,2 373,1 361,2 349,1
337,1 409,2 397,1 385,2 373,1 361,2 349,2 337,1 325,1 397,2 385,2 373,1 361,2 349,2 337,1 325,2
313,1 385,3 373,2 361,1 349,2 337,2 325,1 313,2 301,1 385,2 373,2 361,2 349,1 337,2 325,2 313,2
301,2 373,3 361,2 349,2 337,2 325,1 313,2 301,2 289,2 373,2 361,2 349,2 337,2 325,2 313,2 301,2
289,1 277,2 -409,1 -385,1 -361,1 -373,1 -361,1 -337,1 -349,2 -337,1 -313,1 -337,3 421,1 385,1
-325,1 421,1 397,1 373,1 361,1 349,1 397,1 385,1 373,1 361,1 349,1 337,1 325,1 373,1 361,1 349,2
337,1 325,1 313,1 301,1 349,2 337,2 325,1 313,1 301,2 289,1 337,2 325,2 313,2 301,1 289,2 277,1
-409,1 -385,1 -373,2 -361,1 -349,1 -361,2 -337,1 -325,1 -349,2 -337,1 421,1 397,1 -337,1 421,1
397,1 385,1 361,1 349,1 397,1 385,1 373,1 361,1 349,1 337,1 325,1 373,1 361,2 349,1 337,1 325,1
313,2 361,1 349,2 337,1 325,2 313,1 301,2 349,1 337,2 325,2 313,1 301,2 289,1 277,1 -421,1
-397,1 -373,1 -385,1 -373,1 -349,1 -361,2 -349,1 -325,1 -349,2 -337,1 421,1 397,1 -337,1 421,1
397,1 385,1 373,1 361,1 397,1 385,1 373,1 361,1 349,2 337,1 373,2 361,1 349,1 337,2 325,1 313,1
361,2 349,1 337,2 325,1 313,2 301,1 -421,1 -397,1 -385,2 -373,1 -349,1 -361,2 -349,1 -337,1
-349,3 421,1 397,1 445,1 421,1 397,1 385,1 373,1 361,1 397,2 385,1 373,1 361,1 349,1 337,1 373,2
361,1 349,2 337,1 325,2 361,2 349,2 337,1 325,2 313,1 301,1 -433,1 -409,1 -385,2 -373,1 -361,1
-373,2 -361,1 -337,1 -361,2 457,1 421,1 397,1 445,1 421,1 409,1 385,1 373,1 361,1 397,2 385,1
373,1 361,1 349,1 337,1 385,1 373,2 361,1 349,1 337,2 325,1 373,1 361,2 349,1 337,2 325,1 313,2
-433,1 -409,1 -385,1 -397,1 -385,1 -361,1 -373,2 -361,1 -337,1 -361,2 457,1 421,1 409,1 445,1
421,1 409,1 397,1 385,1 373,1 409,1 397,1 385,1 373,1 361,2 349,1 385,2 373,1 361,1 349,2 337,1
325,1 373,2 361,1 349,2 337,1 325,2 313,1 -445,1 -421,1 -397,2 -385,1 -373,1 -385,1 -373,1
-361,1 -349,1 -373,1 -361,1 457,1 421,1 409,1 445,1 433,1 409,1 397,1 385,1 373,1 409,1 397,1
385,2 373,1 361,1 349,1 385,2 373,2 361,1 349,1 337,2 -445,1 -421,1 -397,1 -409,1 -397,1 -373,1
-385,2 -373,1 -349,1 -373,2 457,1 433,1 409,1 445,1 433,1 409,1 397,1 385,2 409,2 397,1 385,1
373,1 361,2 397,1 385,2 373,1 361,1 349,2 337,1 -457,1 -421,1 -409,2 -397,1 -373,1 -397,1 -385,1
-373,1 -361,1 -373,2 457,1 433,1 421,1 445,1 433,1 421,1 409,1 397,1 385,1 421,1 409,1 397,1
385,2 373,1 361,1 397,2 385,1 373,2 361,1 349,1 337,1 -469,1 -433,1 -409,2 -397,1 -385,1 -397,2
-385,1 -361,1 -385,2 457,1 433,1 421,1 445,1 433,1 421,1 409,1 397,1 385,1 421,1 409,1 397,2
385,1 373,1 361,1 -469,1 -433,1 -409,1 -421,1 -409,1 -385,1 -397,2 -385,1 -361,1 -385,1 481,1
457,1 445,1 421,1 445,2 421,1 409,2 397,1 421,2 409,1 397,1 385,2 373,1 -481,1 -445,1 -421,2
-409,1 -397,1 -409,1 -397,1 -385,1 -373,1 -397,1 481,1 457,1 445,1 433,1 457,1 445,1 433,1 421,1
409,1 397,1 -481,1 -445,1 -421,1 -433,1 -421,1 -397,1 -409,2 -397,1 -373,1 -397,1 481,1 457,1
445,1 433,1 457,1 445,1 433,1 421,1 409,1 397,1 -481,1 -457,1 -433,2 -421,1 -409,1 -421,1 -409,1
-397,1 -385,1 -397,1 481,1 469,1 445,1 433,1 457,1 445,1 433,1 421,2 409,1 -481,1 -457,1 -433,1
-445,1 -421,1 -409,1 -421,2 -409,1 -385,1 -409,1 481,1 469,1 457,1 445,1 -1,54 1,1 -1,9 1,2 -1,8
1,4 -1,8 1,5 -1,8 1,6 -1,7 1,8 -1,8 1,8 -1,8 1,9 -1,7 1,11 -1,6 1,13 -1,6 1,14 -1,5 1,16 -1,5
1,17 -1,4 1,19 -1,4 1,20 -1,4 1,21 -1,4 1,22 -1,3 1,24 -1,3 1,22 -1,3 1,20 -1,3 1,19 -1,3 1,17
-1,3 1,15 -1,3 1,14 -1,2 1,14 -1,2 1,12 -1,2 1,11 -1,2 1,10 -1,2 1,9 -1,2 1,7 -1,2 1,6 -1,2 1,5
-1,1 1,6 -1,1 1,5 -1,1 1,5 -1,1 1,4 -1,1 1,4 -1,1 1,3 -1,1 1,2 -1,1 1,2 -1,1 1,2 -1,1 1,2 -1,1
1,9 -205,2 -217,1 -205,1 -217,1 -229,1 -205,1 -217,1 -229,1 -241,1 -217,2 -229,1 -241,1 -253,1
-217,2 -229,1 -241,1 -253,2 -229,2 -241,1 -253,4 -229,1 -241,2 -253,5 -241,2 -253,7 -241,2
-253,8 -241,1 -253,9 253,1 -241,1 -253,8 241,1 253,2 -241,1 -253,8 253,4 -241,1 -253,7 253,6
-241,1 -253,7 253,7 -253,9 253,7 -253,8 253,9 -253,7 253,11 -253,7 253,12 -253,6 253,14 -253,5
313,1 253,15 -253,5 253,17 -253,5 253,18 -253,4 277,1 253,19 -253,4 253,21 -253,3 349,1 253,22
-253,3 313,1 253,23 -289,1 -253,2 289,1 253,23 -313,1 -253,2 253,22 -337,1 -253,2 253,20 -265,1
-253,2 253,18 -277,1 -253,1 373,1 253,17 -301,1 -253,1 349,1 253,15 -325,1 -253,1 325,1 253,14
-337,1 -253,1 301,1 253,13 -289,1 -253,1 277,1 253,11 -313,1 -253,1 253,11 -337,1 445,1 253,10
-253,1 385,1 253,8 -253,1 373,1 253,7 -253,1 349,1 253,7 -253,1 325,1 253,6 -253,1 313,1 253,5
-253,1 301,1 253,5 -265,1 277,1 253,4 -277,1 265,1 253,4 433,1 253,4 409,1 253,4 397,1 253,3
385,1 253,3 361,1 253,3 337,1 253,2 325,1 253,2 301,1 253,2 277,1 253,5 -205,2 -217,1 -205,1
-217,1 -229,1 -205,1 -217,1 -229,1 -253,1 -217,2 -229,1 -241,1 -253,1 -217,2 -229,1 -241,1
-253,2 -229,2 -241,1 -253,4 -229,1 -241,2 -253,5 -241,2 -253,7 -241,1 -253,9 -241,1 -253,9 253,1
-241,1 -253,8 241,1 253,2 -253,9 253,4 -241,1 -253,7 253,6 -241,1 -253,7 253,7 -253,9 253,7
-253,8 253,9 -253,7 253,11 -253,6 277,1 253,12 -253,6 253,14 -253,5 277,1 253,15 -253,4 325,1
253,17 -253,4 289,1 253,18 -253,3 349,1 265,1 253,19 -253,3 325,1 253,21 -253,3 301,1 253,22
-253,2 361,1 277,1 253,23 -265,1 -253,1 349,1 265,1 253,24 -277,1 -253,1 337,1 253,23 -289,1
409,1 325,1 253,21 -253,1 409,1 325,1 253,19 -265,1 397,1 313,1 253,18 -277,1 385,1 301,1 253,16
-289,1 373,1 289,1 253,15 -289,1 373,1 277,1 253,14 445,1 361,1 265,1 253,12 433,1 349,1 253,12
433,1 349,1 253,11 397,1 313,1 253,9 397,1 313,1 253,8 385,1 301,1 253,8 385,1 289,1 253,7 373,1
277,1 253,6 373,1 277,1 253,6 373,1 265,1 253,5 361,1 253,6 337,1 253,5 325,1 253,4 325,1 253,4
313,1 253,4 301,1 253,3 289,1 253,3 289,1 253,3 277,1 253,2 265,1 253,2 -205,2 -217,1 -193,1
-217,1 -229,1 -205,2 -229,1 -253,1 -205,1 -217,1 -229,1 -241,1 -253,1 -217,2 -229,1 -253,3
-217,1 -229,1 -241,1 -253,4 -229,1 -241,2 -253,5 -229,1 -241,1 -253,7 -241,1 -253,9 -241,1
-253,9 253,1 -253,9 229,1 253,2 -253,9 253,4 -253,8 253,6 -253,8 253,7 -253,8 277,1 253,7 -253,7
301,1 253,9 -253,7 253,11 -253,6 277,1 253,12 -253,5 301,1 253,14 -253,4 325,1 277,1 253,15
-253,3 361,1 301,1 253,17 -253,3 337,1 277,1 253,18 -253,2 373,1 313,1 265,1 253,19 -253,2 349,1
301,1 253,21 -253,1 397,1 337,1 289,1 253,22 -253,1 385,1 325,1 277,1 253,23 -265,1 373,1 325,1
265,1 253,24 409,1 361,1 313,1 253,24 409,1 361,1 301,1 253,22 409,1 361,1 301,1 253,21 397,1
349,1 289,1 253,19 397,1 349,1 289,1 253,17 385,1 337,1 277,1 253,16 385,1 337,1 265,1 253,15
385,1 325,1 265,1 253,13 373,1 325,1 253,13 373,1 313,1 253,12 349,1 301,1 253,10 349,1 289,1
253,9 349,1 289,1 253,9 337,1 277,1 253,8 337,1 277,1 253,7 337,1 265,1 253,7 325,1 265,1 253,6
325,1 253,7 313,1 253,6 301,1 253,5 301,1 253,5 301,1 253,4 289,1 253,4 277,1 253,4 277,1 253,3
-205,1 -193,1 -217,1 -193,1 -205,1 -229,1 -193,1 -205,1 -229,1 -253,1 -205,2 -229,1 -241,1
-253,1 -205,1 -217,1 -229,1 -253,3 -217,1 -229,1 -241,1 -253,4 -217,1 -241,1 -253,6 -229,1
-241,1 -253,7 -241,1 -253,9 -241,1 -253,9 253,1 -253,10 253,2 -253,9 253,4 -253,8 253,6 -253,8
253,7 -253,8 277,1 253,7 -253,7 289,1 253,9 -253,6 301,1 253,11 -253,5 313,1 277,1 253,12 -253,4
325,1 289,1 253,14 -253,3 349,1 313,1 277,1 253,15 -253,3 325,1 289,1 253,17 -253,2 349,1 313,1
277,1 253,18 -253,1 385,1 337,1 301,1 265,1 253,19 -253,1 373,1 337,1 289,1 253,21 385,1 361,1
325,1 277,1 253,22 385,1 349,1 313,1 277,1 253,23 373,1 349,1 313,1 265,1 253,24 373,1 349,1
301,1 253,26 373,1 337,1 301,1 253,24 373,1 337,1 301,1 253,22 373,1 337,1 289,1 253,20 361,1
325,1 277,1 253,19 361,1 325,1 277,1 253,17 361,1 313,1 265,1 253,16 349,1 313,1 265,1 253,14
349,1 313,1 253,14 349,1 301,1 253,13 337,1 289,1 253,11 325,1 289,1 253,10 325,1 277,1 253,10
325,1 277,1 253,9 325,1 277,1 253,8 325,1 265,1 253,8 313,1 265,1 253,7 313,1 265,1 253,6 301,1
253,7 301,1 253,6 289,1 253,6 289,1 253,5 289,1 253,5 -193,2 -205,1 -181,1 -205,1 -229,1 -181,1
-193,1 -229,1 -253,1 -181,1 -193,1 -217,1 -241,1 -253,1 -181,1 -205,1 -229,1 -253,3 -205,1
-217,1 -241,1 -253,4 -205,1 -229,1 -253,6 -229,1 -241,1 -253,7 -229,1 -253,9 -241,1 -253,10
-241,1 -253,9 253,2 -253,9 253,4 -253,8 277,1 253,5 -265,1 -253,7 253,7 -253,8 277,1 253,7
-253,7 289,1 253,9 -253,5 349,1 289,1 253,11 -253,4 349,1 301,1 277,1 253,12 -253,3 361,1 313,1
289,1 253,14 -253,2 373,1 337,1 301,1 277,1 253,15 -253,2 349,1 325,1 289,1 253,17 -253,1 361,1
337,1 313,1 277,1 253,18 373,1 361,1 325,1 301,1 265,1 253,19 373,1 349,1 325,1 289,1 253,21
373,1 349,1 313,1 277,1 253,22 361,1 337,1 313,1 277,1 253,23 361,1 337,1 301,1 265,1 253,24
361,1 325,1 301,1 265,1 253,25 349,1 325,1 289,1 253,25 349,1 325,1 289,1 253,23 349,1 325,1
289,1 253,21 349,1 313,1 277,1 253,20 349,1 313,1 277,1 253,18 337,1 313,1 277,1 253,17 337,1
301,1 265,1 253,16 337,1 301,1 265,1 253,14 337,1 301,1 265,1 253,13 325,1 289,1 253,12 325,1
289,1 253,11 313,1 277,1 253,11 313,1 277,1 253,10 313,1 277,1 253,9 313,1 277,1 253,9 313,1
265,1 253,8 313,1 265,1 253,7 301,1 253,7 289,1 253,7 289,1 253,7 -205,1 -193,1 -217,1 -181,1
-205,1 -229,1 -181,1 -205,1 -229,1 -253,1 -181,1 -205,1 -229,1 -253,2 -193,1 -217,1 -241,1
-253,3 -217,1 -229,1 -253,5 -229,1 -241,1 -253,6 -241,1 -253,28 253,1 -253,9 265,1 253,2 -253,9
253,4 -253,8 253,6 -253,7 277,1 253,7 -253,7 301,1 265,1 253,7 -253,5 349,1 301,1 265,1 253,9
-253,4 337,1 301,1 277,1 253,11 -253,3 337,1 313,1 289,1 265,1 253,12 -253,2 349,1 325,1 301,1
277,1 253,14 373,1 361,1 337,1 313,1 289,1 265,1 253,15 361,1 349,1 325,1 301,1 277,1 253,17
349,1 337,1 313,1 289,1 265,1 253,18 349,1 337,1 313,1 289,1 253,20 349,1 325,1 301,1 277,1
253,21 337,1 325,1 301,1 265,1 253,22 337,1 313,1 289,1 265,1 253,23 337,1 313,1 289,1 265,1
253,24 337,1 313,1 289,1 253,26 325,1 313,1 277,1 253,26 325,1 313,1 277,1 253,24 325,1 301,1
277,1 253,22 325,1 301,1 265,1 253,21 325,1 301,1 265,1 253,19 325,1 289,1 265,1 253,18 313,1
289,1 253,17 313,1 289,1 253,16 313,1 289,1 253,15 301,1 277,1 253,13 301,1 277,1 253,12 301,1
265,1 253,11 301,1 265,1 253,11 301,1 265,1 253,10 301,1 265,1 253,9 289,1 265,1 253,9 289,1
253,9 289,1 253,8 -205,1 -193,1 -217,1 -181,1 -217,1 -241,1 -181,1 -205,1 -241,1 -253,1 -193,1
-217,1 -241,1 -253,2 -217,1 -229,1 -253,4 -229,1 -241,1 -253,5 -241,1 -253,36 253,1 -253,9 253,3
-253,8 265,1 253,4 -253,7 301,1 253,6 -253,7 265,1 253,7 -253,6 313,1 289,1 253,8 -253,4 337,1
313,1 289,1 265,1 253,9 -253,2 361,1 337,1 313,1 289,1 265,1 253,11 -253,1 349,1 337,1 313,1
301,1 277,1 253,13 349,1 337,1 325,1 313,1 289,1 265,1 253,14 349,1 337,1 313,1 301,1 277,1
253,16 337,1 325,1 313,1 289,1 265,1 253,17 337,1 325,1 301,1 277,1 265,1 253,18 325,1 313,1
301,1 277,1 253,20 325,1 313,1 289,1 265,1 253,21 325,1 313,1 289,1 265,1 253,22 325,1 301,1
277,1 253,24 313,1 301,1 277,1 253,25 313,1 301,1 277,1 253,26 313,1 289,1 265,1 253,27 313,1
289,1 265,1 253,25 313,1 289,1 265,1 253,23 313,1 289,1 265,1 253,22 313,1 289,1 253,21 301,1
289,1 253,20 301,1 277,1 253,18 301,1 277,1 253,17 301,1 277,1 253,16 289,1 265,1 253,14 289,1
265,1 253,13 289,1 265,1 253,12 289,1 265,1 253,11 289,1 253,12 289,1 253,11 277,1 253,10 277,1
253,10 -205,2 -229,1 -181,1 -217,1 -241,1 -193,1 -217,1 -253,2 -205,1 -229,1 -253,3 -229,1
-241,1 -253,47 289,1 253,1 -253,8 301,1 253,3 -253,8 253,5 -253,7 277,1 253,6 -253,6 301,1 253,8
-253,4 337,1 313,1 301,1 277,1 253,8 -253,2 349,1 337,1 313,1 301,1 277,1 253,10 361,1 349,1
325,1 313,1 301,1 289,1 265,1 253,11 337,2 325,1 301,1 289,1 277,1 253,13 337,1 325,1 313,1
301,1 277,1 265,1 253,14 325,2 301,1 289,1 277,1 253,16 325,1 313,1 301,1 277,1 265,1 253,17
325,1 313,1 289,1 277,1 253,19 313,1 301,1 289,1 265,1 253,20 313,1 301,1 289,1 265,1 253,21
313,1 301,1 277,1 253,23 313,1 289,1 277,1 253,24 301,1 289,1 265,1 253,25 301,1 289,1 265,1
253,26 301,1 289,1 265,1 253,27 301,1 289,1 265,1 253,26 301,1 289,1 265,1 253,24 301,1 277,1
253,23 301,1 277,1 253,22 301,1 277,1 253,21 289,1 277,1 253,19 289,1 277,1 253,18 289,1 265,1
253,17 289,1 265,1 253,15 277,1 265,1 253,14 277,1 253,14 277,1 253,13 277,1 253,12 277,1 253,12
-217,1 -205,1 -229,1 -193,1 -229,1 -253,1 -205,1 -229,1 -253,2 -229,1 -241,1 -253,3 -241,1
-253,48 265,1 253,1 -253,8 277,1 253,3 -253,7 289,1 253,5 -253,6 301,1 265,1 253,6 -253,5 313,1
277,1 253,8 -253,2 349,1 337,1 313,1 301,1 289,1 265,1 253,8 349,1 337,1 325,1 313,1 301,1 289,1
265,1 253,10 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,11 325,2 313,1 301,1 277,1 265,1
253,13 325,1 313,1 301,1 289,1 277,1 253,15 313,2 301,1 277,1 265,1 253,16 313,1 301,1 289,1
277,1 265,1 253,17 313,1 301,1 289,1 265,1 253,19 301,2 277,1 265,1 253,20 301,1 289,1 277,1
265,1 253,21 301,1 289,1 277,1 253,23 301,1 289,1 265,1 253,24 301,1 289,1 265,1 253,25 289,1
277,1 265,1 253,26 289,1 277,1 265,1 253,27 289,1 277,1 265,1 253,27 289,1 277,1 253,26 289,1
277,1 253,24 289,1 277,1 253,23 289,1 265,1 253,21 289,1 265,1 253,20 289,1 265,1 253,19 289,1
265,1 253,18 277,1 253,17 277,1 253,16 277,1 253,15 277,1 253,14 277,1 253,13 -217,1 -205,1
-241,1 -193,1 -241,1 -253,1 -217,1 -241,1 -253,2 -241,1 -253,52 301,1 265,1 253,1 -253,7 301,1
265,1 253,3 -253,6 313,1 277,1 253,5 -253,5 313,1 289,1 265,1 253,6 -253,4 325,1 301,1 277,1
253,8 349,1 337,1 325,2 313,1 301,1 277,1 265,1 253,8 337,1 325,1 313,2 301,1 289,1 265,1 253,10
325,1 313,2 301,1 289,1 277,1 253,12 313,2 301,1 289,1 277,1 265,1 253,13 313,2 301,1 289,1
265,1 253,15 313,1 301,1 289,1 277,1 265,1 253,16 301,2 289,1 277,1 253,18 301,1 289,1 277,1
265,1 253,19 301,1 289,1 277,1 265,1 253,20 301,1 289,1 277,1 253,22 301,1 289,1 265,1 253,23
289,1 277,1 265,1 253,24 289,1 277,1 265,1 253,25 289,1 277,1 265,1 253,26 289,1 277,1 253,28
289,1 277,1 253,29 289,1 277,1 253,27 289,1 265,1 253,25 289,1 265,1 253,24 277,1 265,1 253,22
277,1 265,1 253,21 277,1 265,1 253,20 277,1 265,1 253,19 277,1 253,18 277,1 253,17 277,1 253,16
-217,2 -241,1 -205,1 -253,2 -229,1 -253,47 289,1 -253,8 289,1 253,2 -253,6 325,1 289,1 265,1
253,3 -253,5 325,1 301,1 277,1 253,5 -253,4 337,1 301,1 289,1 265,1 253,6 -253,3 337,1 313,1
289,1 277,1 253,8 337,1 325,2 313,1 301,1 289,1 277,1 265,1 253,8 325,2 313,1 301,1 289,1 277,1
265,1 253,10 313,2 301,1 289,2 265,1 253,12 313,1 301,2 289,1 277,1 265,1 253,13 313,1 301,1
289,1 277,1 265,1 253,15 301,2 289,1 277,1 265,1 253,16 301,1 289,1 277,1 265,1 253,18 301,1
289,1 277,1 265,1 253,19 301,1 289,1 277,1 265,1 253,20 289,2 265,1 253,22 289,1 277,1 265,1
253,23 289,1 277,1 265,1 253,24 289,1 277,1 265,1 253,25 289,1 277,1 265,1 253,26 289,1 277,1
253,28 289,1 277,1 253,29 289,1 265,1 253,28 277,1 265,1 253,26 277,1 265,1 253,25 277,1 265,1
253,23 277,1 265,1 253,22 277,1 265,1 253,21 277,1 265,1 253,19 265,1 253,18 265,1 253,17 -217,2
-253,1 -217,1 -253,2 -241,1 -253,47 289,1 -253,7 313,1 289,1 253,2 -253,6 313,1 289,1 265,1
253,3 -253,5 313,1 289,1 277,1 253,5 -253,3 349,1 313,1 301,1 277,1 265,1 253,6 -253,2 349,1
325,1 301,1 289,1 277,1 253,8 325,2 313,2 301,1 289,1 277,1 265,1 253,8 313,3 301,1 289,1 277,1
265,1 253,10 313,2 301,1 289,1 277,1 265,1 253,12 313,1 301,2 289,1 277,1 265,1 253,13 301,2
289,1 277,1 265,1 253,15 301,2 289,1 277,1 265,1 253,16 301,1 289,1 277,1 265,1 253,18 289,2
277,1 265,1 253,19 289,2 277,1 265,1 253,20 289,1 277,1 265,1 253,22 289,1 277,1 265,1 253,23
289,1 277,1 265,1 253,24 289,1 277,1 265,1 253,25 289,1 277,1 265,1 253,26 289,1 277,1 253,28
289,1 277,1 253,29 277,1 265,1 253,29 277,1 265,1 253,28 277,1 265,1 253,26 277,1 265,1 253,24
277,1 265,1 253,23 277,1 265,1 253,22 277,1 265,1 253,20 265,1 253,20 -229,2 -253,1 -217,1
-253,49 313,1 289,1 -253,7 301,1 289,1 265,1 253,1 -253,5 337,1 301,1 289,1 265,1 253,3 -253,4
325,1 313,1 289,1 277,1 253,5 -253,3 337,1 313,1 301,1 277,1 265,1 253,6 -253,2 337,1 313,1
301,1 289,1 277,1 253,8 325,1 313,2 301,2 289,1 277,1 265,1 253,8 313,2 301,2 289,1 277,1 265,1
253,10 313,1 301,2 289,1 277,1 265,2 253,11 301,2 289,2 277,1 265,1 253,13 301,2 289,1 277,1
265,1 253,15 301,1 289,2 277,1 265,1 253,16 301,1 289,1 277,1 265,2 253,17 289,2 277,1 265,1
253,19 289,2 277,1 265,1 253,20 289,1 277,2 265,1 253,21 289,1 277,1 265,1 253,23 289,1 277,1
265,1 253,24 289,1 277,1 265,1 253,25 289,1 277,1 265,1 253,26 289,1 277,1 265,1 253,27 277,2
265,1 253,28 277,2 253,30 277,1 265,1 253,29 277,1 265,1 253,27 277,1 265,1 253,26 277,1 265,1
253,24 277,1 265,1 253,23 277,1 265,1 253,21 -229,1 -217,1 -253,1 -229,1 -253,49 313,1 289,1
-253,6 337,1 301,1 289,1 265,1 253,1 -253,5 325,1 301,1 289,1 265,1 253,3 -253,3 349,1 325,1
313,1 289,1 277,1 253,5 -253,2 349,1 325,1 313,1 301,1 277,1 265,1 253,6 373,1 349,1 325,1 313,1
301,1 289,1 277,1 253,8 325,1 313,2 301,2 289,1 277,1 265,1 253,8 313,2 301,2 289,1 277,1 265,1
253,10 313,1 301,2 289,2 277,1 265,1 253,11 301,2 289,2 277,1 265,1 253,13 301,2 289,1 277,2
265,1 253,14 301,1 289,2 277,1 265,1 253,16 301,1 289,1 277,2 265,1 253,17 289,2 277,1 265,1
253,19 289,2 277,1 265,1 253,20 289,2 277,1 265,1 253,21 289,1 277,1 265,1 253,23 289,1 277,1
265,1 253,24 289,1 277,1 265,1 253,25 289,1 277,1 265,1 253,26 289,1 277,1 265,1 253,27 289,1
277,1 265,1 253,28 289,1 277,1 265,1 253,29 277,2 253,30 277,1 265,1 253,28 277,1 265,1 253,27
277,1 265,1 253,25 277,1 265,1 253,24 277,1 265,1 253,23 -229,2 -253,1 -241,1 -253,48 337,1
313,1 289,1 -253,6 325,1 301,1 289,1 265,1 253,1 -253,4 349,1 325,1 301,1 289,1 277,1 253,3
-253,3 337,1 325,1 301,1 289,1 277,1 265,1 253,4 -253,1 361,1 337,1 325,1 313,1 301,1 289,1
265,1 253,6 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,7 313,3 301,2 289,1 277,1 265,1
253,8 313,2 301,2 289,1 277,2 265,1 253,9 313,1 301,2 289,2 277,1 265,1 253,11 301,2 289,2 277,1
265,1 253,13 301,2 289,1 277,2 265,1 253,14 301,1 289,2 277,1 265,1 253,16 301,1 289,2 277,1
265,1 253,17 289,2 277,1 265,2 253,18 289,2 277,1 265,1 253,20 289,2 277,1 265,1 253,21 289,1
277,2 265,1 253,22 289,1 277,1 265,2 253,23 289,1 277,1 265,1 253,25 289,1 277,1 265,1 253,26
289,1 277,1 265,1 253,27 289,1 277,1 265,1 253,28 289,1 277,1 265,1 253,29 289,1 277,1 265,1
253,30 277,2 265,1 253,29 277,1 265,1 253,28 277,1 265,1 253,26 277,1 265,1 253,25 277,1 265,1
253,24 -229,2 -253,50 325,1 313,1 289,1 -253,5 349,1 325,1 301,1 289,1 277,1 253,1 -253,4 337,1
325,1 301,1 289,1 277,1 265,1 253,2 -253,2 349,1 337,1 325,1 313,1 289,1 277,1 265,1 253,4 373,1
349,1 337,1 325,1 313,1 301,1 289,1 277,1 253,6 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1
253,7 313,3 301,2 289,1 277,2 265,1 253,7 313,2 301,2 289,2 277,1 265,1 253,9 313,1 301,2 289,2
277,1 265,1 253,11 301,3 289,1 277,2 265,1 253,12 301,2 289,2 277,1 265,1 253,14 301,2 289,1
277,2 265,1 253,15 301,1 289,2 277,1 265,1 253,17 301,1 289,1 277,2 265,1 253,18 289,2 277,1
265,2 253,19 289,2 277,1 265,1 253,21 289,2 277,1 265,1 253,22 289,1 277,2 265,1 253,23 289,1
277,1 265,2 253,24 289,1 277,1 265,1 253,26 289,1 277,1 265,1 253,27 289,1 277,1 265,1 253,28
289,1 277,1 265,1 253,29 289,1 277,1 265,1 253,30 289,1 277,1 265,1 253,30 277,2 265,1 253,28
277,2 265,1 253,27 277,2 253,26 277,1 265,1 253,25 -229,1 -241,1 -253,42 349,1 -253,7 325,1
313,1 289,1 -253,5 337,1 325,1 313,1 289,1 277,1 265,1 -253,3 361,1 337,1 325,1 313,1 301,1
277,1 265,1 253,2 -253,1 373,1 349,1 337,1 325,1 313,1 301,1 289,1 265,1 253,4 361,1 349,1 337,1
325,1 313,1 301,1 289,1 277,1 265,1 253,5 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,7
313,3 301,2 289,2 277,1 265,1 253,7 313,2 301,2 289,2 277,1 265,1 253,9 313,1 301,2 289,2 277,2
265,1 253,10 301,3 289,2 277,1 265,1 253,12 301,2 289,2 277,1 265,2 253,13 301,2 289,2 277,1
265,1 253,15 301,1 289,2 277,1 265,2 253,16 301,1 289,2 277,1 265,1 253,18 301,1 289,1 277,2
265,1 253,19 289,2 277,1 265,2 253,20 289,2 277,1 265,1 253,22 289,2 277,1 265,1 253,23 289,2
277,1 265,1 253,24 289,1 277,2 265,1 253,25 289,1 277,2 265,1 253,26 289,1 277,2 265,1 253,27
289,1 277,1 265,1 253,29 289,1 277,1 265,1 253,30 289,1 277,1 265,1 253,31 289,1 277,1 265,1
253,29 289,1 277,1 265,1 253,28 289,1 277,1 265,1 253,26 289,1 277,1 265,1 253,25 -241,1 -253,43
337,1 -253,6 349,1 325,1 313,1 301,1 -253,4 361,1 337,1 325,1 313,1 301,1 277,1 265,1 -253,2
373,1 349,1 337,1 325,1 313,1 301,1 289,1 265,1 253,2 373,1 361,1 349,1 337,1 325,1 313,1 301,1
289,1 277,1 265,1 253,3 349,2 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,5 337,2 325,1 313,1
301,2 289,1 277,1 265,1 253,6 313,3 301,2 289,2 277,1 265,1 253,7 313,2 301,2 289,2 277,1 265,2
253,8 313,2 301,2 289,1 277,2 265,1 253,10 313,1 301,2 289,2 277,1 265,1 253,12 301,3 289,1
277,2 265,1 253,13 301,2 289,2 277,1 265,1 253,15 301,2 289,1 277,2 265,1 253,16 301,1 289,2
277,1 265,2 253,17 301,1 289,2 277,1 265,1 253,19 301,1 289,1 277,2 265,1 253,20 289,2 277,1
265,2 253,21 289,2 277,1 265,1 253,23 289,2 277,1 265,1 253,24 289,2 277,1 265,1 253,25 289,2
277,1 265,1 253,26 289,2 277,1 265,1 253,27 289,1 277,2 265,1 253,28 289,1 277,1 265,2 253,29
289,1 277,1 265,1 253,31 289,1 277,1 265,1 253,31 289,1 277,1 265,1 253,29 289,1 277,1 265,1
253,28 -241,1 -253,43 337,1 -253,6 349,1 325,1 313,1 301,1 -253,4 361,1 337,1 325,1 313,1 301,1
289,1 277,1 -253,2 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,1 373,1 361,1 349,1
337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,3 349,2 337,1 325,1 313,1 301,1 289,2 277,1 253,5
337,2 325,1 313,2 301,1 289,1 277,1 265,1 253,6 313,4 301,2 289,1 277,2 265,1 253,6 313,3 301,2
289,1 277,2 265,1 253,8 313,2 301,2 289,2 277,1 265,1 253,10 313,1 301,2 289,2 277,2 265,1
253,11 301,3 289,2 277,1 265,1 253,13 301,2 289,2 277,2 265,1 253,14 301,2 289,2 277,1 265,1
253,16 301,2 289,1 277,2 265,1 253,17 301,1 289,2 277,1 265,2 253,18 301,1 289,2 277,1 265,1
253,20 301,1 289,1 277,2 265,1 253,21 301,1 289,1 277,2 265,1 253,22 289,2 277,1 265,2 253,23
289,2 277,1 265,1 253,25 289,2 277,1 265,1 253,26 289,2 277,1 265,1 253,27 289,2 277,1 265,1
253,28 289,2 277,1 265,1 253,29 289,1 277,2 265,1 253,30 289,1 277,2 265,1 253,30 289,1 277,1
265,2 253,29 289,1 277,1 265,1 253,29 -253,43 373,1 337,1 -253,5 373,1 349,1 325,1 313,1 301,1
-253,3 373,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 -253,1 385,1 361,1 349,1 337,1 325,1
313,1 301,1 289,1 277,1 265,1 253,1 361,2 349,1 337,1 325,1 313,1 301,1 289,2 277,1 253,3 349,1
337,2 325,1 313,1 301,2 289,1 277,1 265,1 253,4 337,2 325,1 313,2 301,1 289,1 277,1 265,1 253,6
325,1 313,3 301,2 289,2 277,1 265,1 253,6 313,3 301,2 289,2 277,1 265,2 253,7 313,2 301,2 289,2
277,2 265,1 253,9 313,2 301,2 289,2 277,1 265,1 253,11 313,1 301,2 289,2 277,1 265,2 253,12
301,3 289,1 277,2 265,1 253,14 301,2 289,2 277,2 265,1 253,15 301,2 289,2 277,1 265,2 253,16
301,2 289,1 277,2 265,1 253,18 301,1 289,2 277,2 265,1 253,19 301,1 289,2 277,1 265,2 253,20
301,1 289,2 277,1 265,1 253,22 301,1 289,1 277,2 265,1 253,23 301,1 289,1 277,2 265,1 253,24
301,1 289,1 277,1 265,2 253,25 301,1 289,1 277,2 265,1 253,26 289,2 277,1 265,2 253,27 289,2
277,1 265,1 253,29 289,2 277,1 265,1 253,30 289,2 277,1 265,1 253,30 289,2 277,1 265,1 253,29
-265,1 -253,42 361,1 337,1 -253,5 373,1 349,1 337,1 325,1 313,1 -253,3 373,1 361,1 337,1 325,1
313,2 301,1 289,1 397,1 373,1 361,1 349,1 337,1 325,1 313,2 301,1 289,1 277,1 265,1 361,2 349,1
337,1 325,1 313,2 301,1 289,1 277,1 265,1 253,2 349,2 337,1 325,1 313,2 301,1 289,1 277,1 265,1
253,4 337,2 325,2 313,1 301,2 289,1 277,1 265,1 253,5 325,2 313,3 301,2 289,1 277,2 265,1 253,5
313,4 301,2 289,1 277,2 265,1 253,7 313,3 301,2 289,2 277,1 265,1 253,9 313,2 301,2 289,2 277,2
265,1 253,10 313,2 301,2 289,2 277,1 265,1 253,12 313,1 301,2 289,2 277,2 265,1 253,13 313,1
301,2 289,2 277,1 265,1 253,15 301,3 289,1 277,2 265,1 253,16 301,2 289,2 277,1 265,2 253,17
301,2 289,2 277,1 265,1 253,19 301,2 289,1 277,2 265,1 253,20 301,2 289,1 277,2 265,1 253,21
301,1 289,2 277,1 265,2 253,22 301,1 289,2 277,1 265,1 253,24 301,1 289,2 277,1 265,1 253,25
301,1 289,2 277,1 265,1 253,26 301,1 289,1 277,2 265,1 253,27 301,1 289,1 277,2 265,1 253,28
301,1 289,1 277,1 265,2 253,29 301,1 289,1 277,1 265,2 253,29 301,1 289,1 277,1 265,1 253,29
-289,2 -253,1 -265,1 -253,2 -265,1 -253,28 337,1 -253,4 373,1 337,1 325,1 313,1 301,1 -253,2
361,1 337,1 325,1 313,1 301,2 289,1 277,1 349,2 337,1 325,1 313,1 301,2 289,1 277,1 265,1 253,1
337,1 325,2 313,1 301,1 289,2 277,1 265,1 253,3 325,1 313,2 301,1 289,2 277,2 265,1 253,4 313,2
301,2 289,1 277,2 265,1 253,6 313,1 301,2 289,2 277,1 265,2 253,7 301,2 289,3 277,2 265,1 253,8
289,4 277,2 265,2 253,9 289,3 277,2 265,2 253,11 289,2 277,2 265,2 253,13 289,1 277,3 265,1
253,15 289,1 277,2 265,2 253,16 277,3 265,2 253,17 277,2 265,2 253,19 277,2 265,2 253,20 277,2
265,2 253,21 277,2 265,1 253,23 277,1 265,2 253,24 277,1 265,2 253,25 277,1 265,2 253,26 277,1
265,2 253,27 277,1 265,2 253,28 277,1 265,1 253,30 277,1 265,1 253,31 -289,2 -253,1 -265,1
-253,2 -265,1 -253,28 337,1 -253,4 361,1 349,1 325,1 313,1 301,1 -253,1 385,1 361,1 349,1 337,1
325,1 313,1 301,1 289,1 277,1 349,2 337,1 325,1 313,2 301,1 289,1 277,2 265,1 337,1 325,2 313,1
301,2 289,1 277,2 265,1 253,2 325,2 313,1 301,2 289,2 277,1 265,1 253,4 313,2 301,2 289,2 277,1
265,2 253,5 313,2 301,2 289,1 277,2 265,1 253,7 301,3 289,3 277,2 265,1 253,7 301,1 289,3 277,2
265,2 253,9 289,3 277,3 265,1 253,11 289,3 277,2 265,2 253,12 289,2 277,2 265,2 253,14 289,2
277,2 265,2 253,15 289,1 277,2 265,2 253,17 289,1 277,2 265,2 253,18 277,3 265,1 253,20 277,2
265,2 253,21 277,2 265,2 253,22 277,2 265,2 253,23 277,2 265,1 253,25 277,2 265,1 253,26 277,2
265,1 253,27 277,2 265,1 253,28 277,1 265,2 253,29 277,1 265,2 253,30 -301,2 -253,1 -277,1
-253,2 -265,1 -253,27 385,1 349,1 -253,4 373,1 349,1 337,1 325,1 313,1 -253,1 385,1 361,1 349,1
337,1 325,1 313,1 301,2 289,1 349,2 337,1 325,2 313,1 301,2 289,1 277,1 265,1 337,2 325,1 313,2
301,2 289,1 277,1 265,2 253,1 325,2 313,2 301,2 289,1 277,2 265,1 253,3 325,1 313,2 301,2 289,2
277,1 265,1 253,5 313,2 301,2 289,2 277,1 265,2 253,6 301,4 289,2 277,2 265,2 253,6 301,2 289,3
277,2 265,2 253,8 301,1 289,3 277,2 265,2 253,10 289,3 277,3 265,1 253,12 289,3 277,2 265,2
253,13 289,2 277,2 265,2 253,15 289,2 277,2 265,2 253,16 289,2 277,2 265,1 253,18 289,1 277,2
265,2 253,19 289,1 277,2 265,2 253,20 289,1 277,2 265,2 253,21 277,3 265,1 253,23 277,2 265,2
253,24 277,2 265,2 253,25 277,2 265,2 253,26 277,2 265,2 253,27 277,2 265,2 253,28 -313,1 -301,1
-265,1 -289,1 -265,1 -253,1 -289,1 -265,1 -253,2 -277,1 -265,1 -253,3 -265,2 -253,4 -265,1
-253,21 349,1 325,1 -265,1 -253,4 349,1 325,1 313,1 301,1 289,1 -253,2 373,1 349,1 337,1 325,1
313,1 301,1 289,1 277,1 265,1 361,1 349,1 337,1 325,1 313,1 301,1 289,2 277,1 265,1 253,2 337,1
325,2 313,1 301,1 289,2 277,1 265,2 253,3 325,1 313,2 301,1 289,2 277,1 265,2 253,5 313,2 301,1
289,2 277,2 265,1 253,7 301,2 289,3 277,2 265,2 253,7 289,3 277,3 265,2 253,9 289,2 277,3 265,2
253,11 289,1 277,3 265,2 253,13 277,3 265,2 253,15 277,3 265,2 253,16 277,2 265,2 253,18 277,2
265,2 253,19 277,2 265,2 253,20 277,1 265,2 253,22 277,1 265,2 253,23 277,1 265,2 253,24 277,1
265,2 253,25 265,2 253,27 265,2 253,28 265,2 253,29 -313,1 -301,1 -265,1 -301,1 -277,1 -253,1
-301,1 -277,1 -253,2 -277,2 -253,3 -277,1 -265,1 -253,4 -265,2 -253,5 -265,1 -253,14 349,1 325,1
-265,1 -253,4 349,1 337,1 313,1 301,1 289,1 -265,1 -253,1 373,1 349,1 337,1 325,1 313,1 301,1
289,1 277,2 361,1 349,1 337,1 325,1 313,2 301,1 289,1 277,2 265,1 253,1 337,2 325,1 313,1 301,2
289,1 277,2 265,1 253,3 325,2 313,1 301,2 289,1 277,2 265,1 253,5 313,2 301,2 289,2 277,1 265,2
253,6 301,3 289,3 277,2 265,2 253,6 301,1 289,3 277,3 265,2 253,8 289,3 277,3 265,2 253,10 289,2
277,3 265,2 253,12 289,1 277,3 265,2 253,14 277,3 265,2 253,16 277,3 265,2 253,17 277,2 265,3
253,18 277,2 265,2 253,20 277,2 265,2 253,21 277,2 265,2 253,22 277,1 265,2 253,24 277,1 265,2
253,25 277,1 265,2 253,26 277,1 265,2 253,27 -325,1 -313,1 -277,1 -301,1 -277,1 -253,1 -301,1
-277,1 -265,1 -253,1 -289,1 -277,1 -265,1 -253,2 -277,1 -265,2 -253,3 -265,2 -253,5 -265,2
-253,6 -265,1 -253,6 361,1 337,1 -265,1 -253,4 361,1 337,1 325,1 313,1 301,1 -265,1 -253,1 373,1
349,1 337,1 325,1 313,1 301,2 289,1 277,1 361,1 349,1 337,2 325,1 313,1 301,2 289,1 277,1 265,1
253,1 337,2 325,1 313,2 301,1 289,2 277,1 265,2 253,2 325,2 313,2 301,1 289,2 277,2 265,1 253,4
325,1 313,2 301,2 289,1 277,2 265,1 253,6 313,1 301,3 289,3 277,2 265,2 253,5 301,2 289,3 277,3
265,1 253,8 301,1 289,3 277,2 265,2 253,10 289,3 277,2 265,3 253,11 289,2 277,3 265,2 253,13
289,1 277,3 265,2 253,15 289,1 277,3 265,2 253,16 277,3 265,2 253,18 277,3 265,2 253,19 277,3
265,2 253,20 277,2 265,2 253,22 277,2 265,2 253,23 277,2 265,2 253,24 277,2 265,2 253,25 277,2
265,2 253,26 -337,1 -313,1 -289,1 -301,1 -289,1 -265,1 -301,1 -289,1 -265,1 -253,1 -289,2 -265,1
-253,2 -277,2 -265,1 -253,3 -277,1 -265,2 -253,4 -265,2 -253,6 -265,2 -253,5 361,1 337,1 -277,1
-253,3 385,1 361,1 349,1 325,1 313,1 301,1 -265,2 373,1 361,1 349,1 337,1 325,1 313,1 301,1
289,2 361,2 349,1 337,1 325,1 313,2 301,1 289,2 277,1 265,1 349,1 337,1 325,2 313,1 301,2 289,2
277,1 265,1 253,2 337,1 325,2 313,1 301,2 289,2 277,1 265,2 253,3 325,2 313,1 301,2 289,2 277,2
265,1 253,5 313,2 301,3 289,3 277,2 265,1 253,5 301,3 289,3 277,2 265,2 253,7 301,2 289,3 277,2
265,2 253,9 289,4 277,2 265,2 253,11 289,3 277,3 265,2 253,12 289,2 277,3 265,2 253,14 289,2
277,2 265,2 253,16 289,1 277,3 265,2 253,17 289,1 277,3 265,2 253,18 289,1 277,2 265,2 253,20
289,1 277,2 265,2 253,21 277,3 265,2 253,22 277,3 265,1 253,24 277,2 265,2 253,25 277,2 265,2
253,26 -337,1 -325,1 -289,1 -313,1 -289,1 -265,1 -313,1 -289,1 -265,1 -253,1 -301,1 -289,1
-277,1 -265,1 -253,1 -289,1 -277,2 -265,1 -253,2 -277,2 -265,2 -253,3 -277,1 -265,2 -253,5
-265,2 -253,5 361,1 349,1 -277,1 -265,1 -253,2 385,1 361,1 349,1 337,1 325,1 313,1 -277,1 397,1
373,1 361,1 349,1 337,1 325,1 313,2 301,1 289,1 361,2 349,1 337,1 325,2 313,1 301,2 289,1 277,2
349,1 337,2 325,2 313,1 301,2 289,1 277,2 265,1 253,1 337,2 325,1 313,2 301,2 289,1 277,2 265,1
253,3 325,2 313,2 301,2 289,2 277,1 265,2 253,4 313,3 301,3 289,2 277,2 265,2 253,4 313,1 301,3
289,3 277,2 265,2 253,6 301,3 289,3 277,2 265,2 253,8 301,2 289,3 277,2 265,2 253,10 301,1 289,3
277,2 265,2 253,12 289,3 277,3 265,2 253,13 289,3 277,2 265,2 253,15 289,2 277,3 265,2 253,16
289,2 277,2 265,2 253,18 289,2 277,2 265,2 253,19 289,2 277,2 265,2 253,20 289,1 277,3 265,1
253,22 289,1 277,2 265,2 253,23 289,1 277,2 265,2 253,24 289,1 277,2 265,2 253,25 -349,1 -325,1
-301,1 -313,1 -301,1 -277,1 -313,1 -301,1 -277,1 -265,1 -301,1 -289,1 -277,1 -265,1 -253,1
-289,2 -277,1 -265,1 -253,2 -289,1 -277,1 -265,2 -253,3 -277,2 -265,2 -253,4 -277,1 -265,2
-253,4 373,1 349,1 -277,1 -265,1 -253,2 397,1 373,1 349,1 337,1 325,1 313,1 -277,1 397,1 385,1
361,1 349,1 337,2 325,1 313,1 301,2 373,1 361,1 349,2 337,1 325,2 313,1 301,1 289,2 277,1 349,2
337,2 325,1 313,2 301,1 289,2 277,1 265,2 337,2 325,2 313,2 301,1 289,2 277,2 265,1 253,2 337,1
325,2 313,2 301,2 289,1 277,2 265,1 253,4 325,1 313,3 301,3 289,2 277,2 265,2 253,3 313,2 301,4
289,2 277,2 265,2 253,5 313,1 301,3 289,3 277,2 265,2 253,7 301,3 289,3 277,2 265,2 253,9 301,2
289,3 277,2 265,2 253,11 301,1 289,3 277,3 265,1 253,13 289,4 277,2 265,2 253,14 289,3 277,2
265,2 253,16 289,3 277,2 265,2 253,17 289,3 277,2 265,2 253,18 289,2 277,3 265,1 253,20 289,2
277,2 265,2 253,21 289,2 277,2 265,2 253,22 289,2 277,2 265,2 253,23 289,2 277,2 265,1 253,25
-325,1 -361,1 -301,1 -349,1 -313,1 -277,1 -337,1 -313,1 -289,1 -277,1 -325,1 -313,1 -301,1
-289,1 -265,1 -313,1 -301,1 -289,2 -277,1 -253,1 -301,2 -289,2 -277,1 -253,2 -289,2 -277,2
-265,1 -253,3 -289,1 -277,3 -265,1 -253,4 -325,1 -277,2 -265,2 -253,2 349,1 325,1 313,1 -325,1
-301,1 -265,2 373,1 349,1 325,1 313,1 301,1 289,1 277,1 -325,1 -301,1 361,1 349,1 325,2 313,1
301,1 289,1 277,1 265,2 349,1 337,2 325,1 313,1 301,2 289,1 277,1 265,2 253,2 337,1 325,1 313,2
301,1 289,2 277,1 265,2 253,4 313,2 301,2 289,2 277,1 265,2 253,6 301,3 289,3 277,2 265,2 253,6
301,1 289,3 277,3 265,2 253,8 289,2 277,3 265,3 253,10 277,4 265,3 253,12 277,3 265,3 253,14
277,2 265,3 253,16 277,1 265,3 253,18 265,4 253,19 265,3 253,21 265,3 253,22 265,3 253,23 265,2
253,25 -337,1 -373,1 -313,1 -349,1 -325,1 -289,1 -349,1 -325,1 -301,1 -277,1 -325,1 -313,1
-301,1 -289,1 -265,1 -313,2 -301,1 -289,1 -277,1 -253,1 -301,2 -289,2 -277,1 -265,1 -253,1
-301,1 -289,3 -277,1 -265,1 -253,2 -289,2 -277,2 -265,2 -253,3 -325,1 -289,1 -277,2 -265,1
-253,2 349,1 325,1 313,1 -325,1 -313,1 -277,1 -265,1 373,1 349,1 337,1 325,1 313,1 301,1 289,1
-325,1 385,1 361,1 349,1 337,1 325,1 313,1 301,1 289,2 277,1 265,1 349,2 337,1 325,1 313,2 301,1
289,2 277,1 265,1 253,2 337,1 325,2 313,1 301,2 289,1 277,2 265,2 253,3 325,1 313,2 301,2 289,1
277,2 265,2 253,5 313,1 301,3 289,3 277,2 265,2 253,5 301,2 289,3 277,3 265,2 253,7 289,3 277,3
265,3 253,9 289,2 277,3 265,2 253,12 277,4 265,2 253,14 277,3 265,3 253,15 277,2 265,3 253,17
277,2 265,2 253,19 277,1 265,3 253,20 277,1 265,3 253,21 277,1 265,2 253,23 265,3 253,24 -337,1
-373,1 -313,1 -361,1 -325,1 -301,1 -349,1 -325,1 -301,1 -289,1 -337,1 -325,1 -313,1 -301,1
-277,1 -325,1 -313,1 -301,2 -277,1 -253,1 -313,1 -301,3 -277,1 -265,1 -253,1 -301,2 -289,2
-277,1 -265,1 -253,2 -301,1 -289,3 -277,1 -265,1 -253,3 -337,1 -289,1 -277,3 -265,1 -253,1 349,1
337,1 325,1 -337,1 -313,1 -277,2 373,1 349,1 337,1 325,1 313,1 301,1 289,1 -337,1 385,1 361,1
349,1 337,1 325,1 313,2 301,1 289,1 277,2 349,2 337,1 325,2 313,1 301,2 289,1 277,2 265,1 253,1
337,2 325,1 313,2 301,2 289,1 277,2 265,1 253,3 325,2 313,2 301,1 289,2 277,2 265,1 253,5 313,2
301,3 289,3 277,2 265,2 253,4 301,3 289,3 277,2 265,3 253,6 301,1 289,3 277,3 265,2 253,9 289,3
277,3 265,2 253,11 289,2 277,3 265,2 253,13 277,4 265,2 253,15 277,3 265,3 253,16 277,2 265,3
253,18 277,2 265,3 253,19 277,2 265,2 253,21 277,1 265,3 253,22 277,1 265,3 253,23 -349,1 -385,1
-325,1 -361,1 -337,1 -301,1 -361,1 -337,1 -313,1 -289,1 -337,2 -313,1 -301,1 -277,1 -325,2
-313,1 -301,1 -289,1 -265,1 -313,2 -301,2 -289,1 -277,1 -253,1 -313,1 -301,3 -289,1 -277,1
-265,1 -253,1 -301,2 -289,2 -277,2 -265,1 -253,2 -349,1 -289,3 -277,1 -265,2 361,1 337,1 325,1
-337,1 -325,1 -289,1 -277,1 373,1 361,1 349,1 337,1 325,1 313,1 301,1 -337,1 385,1 361,1 349,2
337,1 325,1 313,1 301,2 289,1 277,1 361,1 349,2 337,1 325,1 313,2 301,1 289,2 277,1 265,2 337,2
325,2 313,2 301,1 289,2 277,1 265,2 253,2 325,2 313,2 301,2 289,2 277,2 265,1 253,4 313,3 301,3
289,3 277,2 265,2 253,3 313,1 301,3 289,3 277,2 265,3 253,5 301,2 289,3 277,3 265,2 253,8 289,4
277,3 265,2 253,10 289,3 277,3 265,2 253,12 289,2 277,3 265,2 253,14 289,1 277,3 265,3 253,15
277,3 265,3 253,17 277,3 265,3 253,18 277,3 265,2 253,20 277,2 265,3 253,21 277,2 265,2 253,23
-361,1 -385,1 -325,1 -373,1 -337,1 -313,1 -361,1 -337,1 -313,1 -301,1 -349,1 -337,1 -325,1
-313,1 -289,1 -337,1 -325,1 -313,2 -289,1 -277,1 -325,1 -313,2 -301,1 -289,1 -277,1 -265,1
-313,2 -301,2 -289,1 -277,1 -265,1 -253,1 -313,1 -301,3 -289,1 -277,1 -265,1 -253,2 -349,1
-301,1 -289,2 -277,2 -265,1 361,1 349,1 337,1 -349,1 -325,1 -289,2 373,1 361,1 349,1 337,1 325,1
313,1 301,1 397,1 385,1 373,1 361,1 349,1 337,1 325,2 313,1 301,1 289,2 361,2 349,1 337,1 325,2
313,2 301,1 289,2 277,1 265,1 349,1 337,2 325,1 313,2 301,2 289,1 277,2 265,2 253,1 337,1 325,2
313,2 301,2 289,1 277,2 265,2 253,3 325,1 313,3 301,3 289,3 277,2 265,2 253,2 313,2 301,3 289,3
277,2 265,2 253,5 301,3 289,3 277,3 265,2 253,7 301,2 289,3 277,3 265,2 253,9 289,4 277,3 265,2
253,11 289,3 277,3 265,2 253,13 289,2 277,3 265,2 253,15 289,1 277,3 265,3 253,16 289,1 277,3
265,2 253,18 277,3 265,3 253,19 277,3 265,2 253,21 -361,1 -397,1 -337,1 -373,1 -349,1 -313,1
-373,1 -349,1 -325,1 -301,1 -349,1 -337,1 -325,1 -313,1 -289,1 -337,2 -325,1 -313,1 -301,1
-277,1 -325,2 -313,2 -301,1 -289,1 -265,1 -325,1 -313,2 -301,2 -289,1 -277,1 -253,1 -313,2
-301,2 -289,2 -277,1 -265,1 -253,1 -349,1 -301,2 -289,2 -277,1 397,1 373,1 349,1 337,1 -349,1
-337,1 -289,2 385,1 361,1 349,1 337,1 325,2 313,1 397,1 385,1 373,1 361,1 349,1 337,2 325,1
313,1 301,2 289,1 361,2 349,1 337,2 325,2 313,1 301,2 289,1 277,2 349,2 337,1 325,2 313,2 301,1
289,2 277,2 265,1 253,1 337,2 325,2 313,2 301,1 289,2 277,2 265,1 253,3 325,2 313,3 301,3 289,2
277,3 265,2 253,1 313,3 301,3 289,3 277,2 265,3 253,3 313,1 301,3 289,3 277,3 265,2 253,6 301,3
289,3 277,3 265,2 253,8 301,2 289,3 277,3 265,2 253,10 289,4 277,3 265,2 253,12 289,3 277,3
265,2 253,14 289,2 277,3 265,3 253,15 289,2 277,3 265,2 253,17 289,1 277,3 265,3 253,18 289,1
277,3 265,2 253,20 -373,1 -397,1 -349,1 -385,1 -349,1 -325,1 -373,1 -349,1 -325,1 -313,1 -361,1
-349,1 -325,2 -301,1 -349,1 -337,1 -325,2 -301,1 -277,1 -337,1 -325,2 -313,1 -301,1 -289,1
-277,1 -325,2 -313,2 -301,1 -289,1 -277,1 -265,1 -313,3 -301,2 -289,1 -277,1 -265,1 -253,1
-361,1 -313,1 -301,2 -289,2 397,1 373,1 361,1 349,1 -361,1 -337,1 -301,2 385,1 373,1 361,1 349,1
337,1 325,1 313,1 397,1 385,1 373,1 361,2 349,1 337,1 325,2 313,1 301,1 289,1 373,1 361,1 349,2
337,2 325,1 313,2 301,1 289,2 277,1 349,2 337,2 325,2 313,1 301,2 289,2 277,1 265,2 337,2 325,2
313,2 301,2 289,2 277,2 265,1 253,2 325,4 313,2 301,3 289,2 277,2 265,2 253,1 325,1 313,3 301,3
289,3 277,2 265,2 253,3 313,2 301,3 289,3 277,3 265,2 253,5 301,4 289,3 277,2 265,3 253,7 301,3
289,3 277,2 265,3 253,9 301,2 289,3 277,3 265,2 253,11 289,4 277,3 265,2 253,13 289,3 277,3
265,2 253,15 289,3 277,3 265,2 253,16 289,2 277,3 265,2 253,18 289,2 277,3 265,2 253,19 -385,1
-409,1 -349,1 -397,1 -361,1 -325,1 -385,1 -361,1 -337,1 -313,1 -361,1 -349,1 -337,1 -325,1
-301,1 -349,1 -337,2 -325,1 -313,1 -289,1 -337,2 -325,2 -313,1 -301,1 -277,1 -325,3 -313,2
-301,1 -289,1 -265,1 -325,2 -313,2 -301,1 -289,2 -277,1 -253,1 -361,1 -313,2 -301,2 -289,1 409,1
373,1 361,1 349,1 -361,1 -337,1 -301,1 409,1 385,1 373,1 361,1 349,1 337,1 325,2 397,2 385,1
373,1 361,1 349,1 337,2 325,1 313,2 301,1 373,1 361,2 349,2 337,1 325,2 313,1 301,2 289,1 277,1
361,1 349,2 337,2 325,1 313,2 301,2 289,2 277,1 265,1 349,1 337,2 325,2 313,2 301,2 289,2 277,1
265,2 253,1 337,1 325,4 313,3 301,2 289,2 277,3 265,1 325,2 313,3 301,3 289,3 277,2 265,2 253,2
313,4 301,3 289,2 277,3 265,2 253,4 313,2 301,3 289,3 277,2 265,2 253,7 301,4 289,3 277,2 265,2
253,9 301,3 289,3 277,2 265,3 253,10 301,2 289,3 277,3 265,2 253,12 301,1 289,3 277,3 265,2
253,14 289,4 277,2 265,3 253,15 289,3 277,3 265,2 253,17 289,3 277,2 265,3 253,18 -397,1 -421,1
-361,1 -397,1 -361,1 -337,1 -385,1 -361,1 -337,1 -325,1 -373,1 -361,1 -337,2 -313,1 -361,1
-349,1 -337,1 -325,1 -313,1 -289,1 -349,1 -337,2 -325,1 -313,1 -301,1 -277,1 -337,2 -325,2
-313,1 -301,1 -289,1 -277,1 -325,2 -313,3 -301,1 -289,1 -277,1 -265,1 -373,1 -325,1 -313,2
-301,2 409,1 385,1 373,1 349,1 -373,1 -349,1 -313,1 421,1 397,1 373,2 361,1 349,1 337,1 325,1
409,1 397,1 385,1 373,1 361,2 349,1 337,1 325,2 313,1 301,1 373,2 361,2 349,1 337,2 325,2 313,1
301,2 289,1 361,2 349,1 337,2 325,2 313,2 301,2 289,1 277,2 349,2 337,2 325,2 313,2 301,2 289,1
277,2 265,2 337,3 325,3 313,3 301,2 289,2 277,2 265,1 325,4 313,3 301,2 289,3 277,2 265,2 253,1
325,1 313,4 301,3 289,2 277,3 265,2 253,3 313,3 301,3 289,3 277,2 265,3 253,5 313,2 301,3 289,3
277,2 265,2 253,8 301,4 289,3 277,2 265,2 253,10 301,3 289,3 277,3 265,2 253,11 301,2 289,3
277,3 265,2 253,13 301,1 289,4 277,2 265,2 253,15 301,1 289,3 277,3 265,2 253,16 289,4 277,2
265,2 253,18 -409,1 -421,1 -361,1 -409,1 -373,1 -337,1 -397,1 -373,1 -349,1 -325,1 -373,1 -361,1
-349,1 -337,1 -313,1 -361,1 -349,2 -337,1 -325,1 -301,1 -349,2 -337,2 -325,1 -313,1 -289,1
-337,2 -325,2 -313,1 -301,2 -277,1 -337,1 -325,3 -313,1 -301,1 -289,2 -265,1 -373,1 -325,2
-313,2 -301,1 409,1 385,1 373,1 361,1 -373,1 -349,1 -313,1 421,1 397,1 385,1 373,1 361,1 349,1
337,2 409,1 397,1 385,1 373,2 361,1 349,2 337,1 325,1 313,2 385,1 373,2 361,1 349,2 337,2 325,1
313,2 301,1 289,1 361,2 349,2 337,2 325,2 313,2 301,1 289,2 277,1 349,3 337,2 325,2 313,1 301,2
289,2 277,2 265,1 337,4 325,3 313,3 301,2 289,2 277,2 337,1 325,4 313,3 301,2 289,3 277,2 265,2
325,3 313,3 301,3 289,2 277,3 265,1 253,3 313,4 301,3 289,3 277,2 265,2 253,5 313,3 301,3 289,3
277,2 265,2 253,7 313,2 301,3 289,3 277,2 265,3 253,8 301,4 289,3 277,2 265,2 253,11 301,3 289,3
277,3 265,2 253,12 301,3 289,3 277,2 265,2 253,14 301,2 289,3 277,3 265,2 253,15 301,2 289,3
277,2 265,2 253,17 -421,1 -433,1 -373,1 -409,1 -373,1 -349,1 -409,1 -373,1 -349,1 -337,1 -385,1
-373,1 -349,2 -325,1 -373,1 -361,1 -349,1 -337,1 -325,1 -301,1 -361,1 -349,2 -337,1 -325,1
-313,1 -289,1 -349,1 -337,3 -325,1 -313,1 -301,1 -289,1 -337,2 -325,2 -313,2 -301,1 -289,1
-277,1 -385,1 -325,3 -313,1 -301,1 421,1 397,1 385,1 361,1 -385,1 -361,1 -325,1 421,1 409,1
385,1 373,1 361,2 349,1 337,1 409,2 397,1 385,1 373,1 361,2 349,1 337,2 325,1 313,1 385,2 373,1
361,2 349,2 337,1 325,2 313,2 301,1 373,1 361,2 349,2 337,2 325,2 313,1 301,2 289,2 361,1 349,2
337,2 325,2 313,2 301,2 289,2 277,2 349,2 337,3 325,3 313,3 301,2 289,2 277,1 337,3 325,3 313,3
301,2 289,3 277,2 265,1 325,4 313,3 301,3 289,2 277,3 265,1 253,2 325,2 313,3 301,3 289,3 277,2
265,2 253,4 313,4 301,3 289,3 277,2 265,2 253,6 313,3 301,3 289,3 277,2 265,2 253,8 313,2 301,3
289,3 277,2 265,3 253,9 313,1 301,3 289,3 277,3 265,2 253,11 301,4 289,3 277,2 265,2 253,13
301,3 289,3 277,2 265,2 253,15 301,3 289,3 277,2 265,2 253,16 -433,1 -445,1 -373,1 -421,1 -385,1
-349,1 -409,1 -385,1 -361,1 -349,1 -385,1 -373,1 -361,1 -349,1 -325,1 -373,1 -361,2 -349,1
-337,1 -313,1 -361,2 -349,2 -337,1 -313,1 -301,1 -349,2 -337,2 -325,1 -313,1 -301,1 -289,1
-349,1 -337,3 -325,1 -313,1 -301,2 -277,1 -385,1 -337,1 -325,3 -313,1 421,1 397,1 385,1 373,1
-385,1 -361,1 -325,1 433,1 409,1 397,1 385,1 373,1 361,1 349,2 421,1 409,1 397,1 385,2 373,1
361,2 349,1 337,1 325,2 385,2 373,2 361,2 349,1 337,2 325,2 313,1 301,1 373,2 361,2 349,2 337,2
325,1 313,2 301,2 289,1 361,2 349,2 337,2 325,2 313,2 301,2 289,2 277,1 349,3 337,3 325,3 313,3
301,2 289,2 337,4 325,3 313,3 301,2 289,3 277,2 337,2 325,3 313,3 301,3 289,3 277,1 265,2 253,1
325,3 313,4 301,2 289,3 277,2 265,2 253,3 325,2 313,3 301,3 289,3 277,2 265,2 253,5 313,4 301,3
289,3 277,2 265,2 253,7 313,3 301,3 289,3 277,2 265,2 253,9 313,2 301,3 289,3 277,2 265,3 253,10
313,1 301,4 289,2 277,3 265,2 253,12 313,1 301,3 289,3 277,2 265,2 253,14 301,4 289,2 277,3
265,2 253,15 -445,2 -385,1 -433,1 -385,1 -361,1 -421,1 -385,1 -361,1 -349,1 -397,1 -385,1 -361,2
-337,1 -385,1 -373,1 -361,1 -349,1 -337,1 -313,1 -373,1 -361,1 -349,2 -337,1 -325,1 -301,1
-361,1 -349,3 -337,1 -325,1 -313,1 -301,1 -349,2 -337,2 -325,2 -313,1 -301,1 -289,1 -397,1
-337,3 -325,1 -313,1 433,1 409,1 397,1 373,1 -397,1 -373,1 -337,1 433,1 409,1 397,1 385,1 373,2
361,1 349,1 421,1 409,2 397,1 385,1 373,2 361,1 349,2 337,1 325,1 397,1 385,2 373,2 361,1 349,2
337,2 325,1 313,2 373,3 361,2 349,2 337,1 325,2 313,2 301,2 361,3 349,2 337,2 325,2 313,2 301,2
289,2 361,1 349,4 337,3 325,2 313,3 301,2 289,1 349,2 337,3 325,3 313,3 301,3 289,2 277,1 337,3
325,3 313,3 301,3 289,2 277,2 265,2 337,1 325,4 313,3 301,2 289,3 277,2 265,2 253,2 325,3 313,3
301,3 289,3 277,2 265,2 253,4 325,2 313,3 301,3 289,3 277,2 265,2 253,6 313,4 301,3 289,3 277,2
265,2 253,8 313,3 301,3 289,3 277,2 265,2 253,10 313,3 301,3 289,2 277,3 265,2 253,11 313,2
301,3 289,3 277,2 265,2 253,13 313,1 301,4 289,2 277,3 265,2 253,14 -445,1 -457,1 -397,1 -433,1
-397,1 -373,1 -421,1 -397,1 -373,1 -349,1 -397,1 -385,1 -373,1 -361,1 -337,1 -385,1 -373,2
-361,1 -349,1 -325,1 -373,2 -361,2 -337,1 -325,1 -313,1 -361,2 -349,2 -337,1 -325,1 -313,1
-301,1 -361,1 -349,2 -337,2 -325,1 -313,1 -301,1 -289,1 -397,1 -349,1 -337,2 -325,2 433,1 409,1
397,1 385,1 -397,1 -373,1 -337,1 433,1 421,1 409,1 397,1 385,1 373,1 361,1 349,1 421,2 409,1
397,1 385,2 373,1 361,2 349,1 337,2 397,2 385,2 373,1 361,2 349,2 337,1 325,2 313,1 385,1 373,2
361,2 349,2 337,2 325,2 313,2 301,1 373,2 361,2 349,2 337,2 325,2 313,2 301,1 289,2 361,3 349,3
337,3 325,2 313,3 301,2 349,3 337,3 325,3 313,3 301,3 289,1 277,1 337,4 325,3 313,3 301,3 289,2
277,2 265,1 337,2 325,4 313,3 301,2 289,3 277,2 265,2 253,1 325,4 313,4 301,2 289,3 277,2 265,2
253,3 325,3 313,3 301,3 289,3 277,2 265,2 253,5 325,2 313,3 301,3 289,3 277,2 265,2 253,7 325,1
313,3 301,3 289,3 277,2 265,2 253,9 313,4 301,3 289,2 277,2 265,3 253,10 313,3 301,3 289,3 277,2
265,2 253,12 313,2 301,4 289,2 277,2 265,2 253,14 -457,2 -397,1 -445,1 -397,1 -373,1 -433,1
-397,1 -373,1 -361,1 -409,1 -397,1 -373,1 -361,1 -349,1 -385,2 -373,1 -361,1 -349,1 -325,1
-373,2 -361,2 -349,1 -337,1 -313,1 -373,1 -361,2 -349,2 -337,1 -325,1 -301,1 -361,2 -349,2
-337,2 -325,1 -313,1 -301,1 -409,1 -349,2 -337,2 -325,1 445,1 421,1 397,1 385,1 -409,1 -385,1
-337,1 445,1 421,1 409,1 397,1 385,1 373,2 361,1 433,1 421,1 409,2 397,1 385,1 373,2 361,1 349,2
337,1 409,1 397,2 385,1 373,2 361,2 349,2 337,1 325,2 385,2 373,2 361,2 349,2 337,2 325,2 313,1
301,1 373,2 361,3 349,2 337,2 325,2 313,1 301,3 361,4 349,3 337,3 325,2 313,3 301,1 349,5 337,3
325,2 313,3 301,2 289,2 349,2 337,4 325,3 313,2 301,3 289,2 277,2 337,4 325,3 313,3 301,3 289,2
277,2 265,1 253,1 337,2 325,4 313,3 301,2 289,3 277,2 265,2 253,2 325,4 313,3 301,3 289,3 277,2
265,2 253,4 325,3 313,3 301,3 289,3 277,2 265,2 253,6 325,2 313,4 301,2 289,3 277,2 265,2 253,8
325,1 313,4 301,3 289,2 277,3 265,1 253,10 313,4 301,3 289,3 277,2 265,2 253,11 313,4 301,3
289,2 277,2 265,2 253,13 313,3 301,3 289,3 277,2 265,2 253,14 -469,1 -457,1 -409,1 -445,1 -409,1
-385,1 -433,1 -409,1 -385,1 -361,1 -409,1 -397,1 -385,1 -373,1 -349,1 -397,1 -385,2 -373,1
-349,1 -337,1 -385,2 -373,1 -361,1 -349,1 -337,1 -325,1 -373,2 -361,2 -349,1 -337,1 -325,1
-313,1 -373,1 -361,2 -349,2 -337,1 -325,1 -313,1 -301,1 -409,1 -361,1 -349,2 -337,2 445,1 421,1
409,1 397,1 -409,1 -385,1 -349,1 445,1 433,1 421,1 409,1 397,1 385,1 373,1 361,1 433,2 421,1
409,1 397,2 385,1 373,2 361,1 349,2 409,2 397,1 385,2 373,2 361,2 349,1 337,2 325,1 397,1 385,2
373,2 361,2 349,2 337,2 325,1 313,2 385,1 373,2 361,2 349,2 337,2 325,2 313,2 301,2 373,2 361,3
349,3 337,3 325,2 313,3 361,2 349,4 337,3 325,2 313,3 301,2 289,1 349,4 337,3 325,3 313,2 301,3
289,2 277,1 349,1 337,4 325,3 313,3 301,3 289,2 277,2 265,1 337,4 325,3 313,3 301,2 289,3 277,2
265,1 253,2 337,2 325,4 313,3 301,2 289,3 277,2 265,1 253,4 337,1 325,3 313,4 301,2 289,3 277,2
265,2 253,5 325,3 313,4 301,2 289,3 277,2 265,2 253,7 325,3 313,3 301,3 289,2 277,2 265,2 253,9
325,2 313,3 301,3 289,2 277,3 265,2 253,10 325,1 313,4 301,2 289,3 277,2 265,2 253,12 325,1
313,3 301,3 289,2 277,3 265,2 253,13 -469,2 -409,1 -457,1 -421,1 -385,1 -445,1 -409,1 -385,1
-373,1 -421,1 -409,1 -385,1 -373,1 -361,1 -409,1 -397,1 -385,1 -373,1 -361,1 -337,1 -385,2
-373,2 -361,1 -349,1 -325,1 -385,1 -373,2 -361,2 -349,1 -337,1 -313,1 -373,2 -361,2 -349,1
-337,2 -325,1 -301,1 -421,1 -361,2 -349,2 -337,1 457,1 433,1 409,1 397,1 -421,1 -397,1 481,1
445,1 433,1 421,1 409,1 397,1 385,2 373,1 445,1 433,1 421,1 409,2 397,1 385,2 373,1 361,2 349,1
409,2 397,2 385,2 373,2 361,1 349,2 337,2 397,2 385,2 373,2 361,2 349,2 337,1 325,2 313,1 385,2
373,2 361,2 349,2 337,2 325,2 313,2 301,1 373,3 361,4 349,2 337,3 325,3 313,1 361,4 349,3 337,3
325,3 313,2 301,2 361,1 349,4 337,3 325,3 313,3 301,2 289,2 349,3 337,3 325,3 313,3 301,3 289,2
277,1 265,1 349,1 337,4 325,3 313,3 301,3 289,2 277,1 265,2 253,1 337,3 325,4 313,3 301,3 289,2
277,2 265,1 253,3 337,2 325,4 313,3 301,2 289,3 277,2 265,1 253,5 337,1 325,4 313,3 301,2 289,3
277,2 265,2 253,6 325,4 313,3 301,3 289,2 277,2 265,2 253,8 325,3 313,3 301,3 289,3 277,2 265,1
253,10 325,2 313,4 301,2 289,3 277,2 265,2 253,11 325,2 313,3 301,3 289,2 277,2 265,2 253,13
-481,1 -469,1 -421,1 -457,1 -421,1 -397,1 -445,1 -421,1 -397,1 -373,1 -421,1 -409,1 -397,1
-385,1 -361,1 -409,1 -397,2 -385,1 -361,1 -349,1 -397,1 -385,2 -373,1 -361,1 -349,1 -337,1
-385,2 -373,2 -361,1 -349,1 -337,1 -325,1 -385,1 -373,2 -361,2 -349,1 -337,1 -325,1 -313,1
-421,1 -373,1 -361,2 -349,2 457,1 433,1 421,1 409,1 -421,1 -397,1 481,1 457,1 445,1 433,1 421,1
409,1 397,1 385,1 373,1 445,2 433,1 421,1 409,2 397,1 385,2 373,1 361,2 421,1 409,2 397,2 385,2
373,1 361,2 349,2 337,1 397,3 385,2 373,2 361,2 349,2 337,1 325,2 385,3 373,2 361,2 349,2 337,2
325,2 313,2 385,1 373,4 361,3 349,2 337,3 325,3 373,2 361,3 349,3 337,3 325,3 313,2 301,1 361,3
349,3 337,3 325,3 313,3 301,2 289,1 349,4 337,4 325,2 313,4 301,2 289,2 277,1 349,3 337,3 325,3
313,3 301,3 289,2 277,1 265,2 349,1 337,4 325,3 313,3 301,3 289,2 277,1 265,2 253,2 337,3 325,4
313,3 301,3 289,2 277,2 265,1 253,4 337,2 325,4 313,3 301,2 289,3 277,2 265,2 253,5 337,1 325,4
313,3 301,3 289,2 277,2 265,2 253,7 325,4 313,3 301,3 289,2 277,2 265,2 253,9 325,4 313,3 301,2
289,3 277,2 265,2 253,10 325,3 313,3 301,3 289,2 277,2 265,2 253,12 -481,2 -421,1 -469,1 -433,1
-397,1 -457,1 -421,1 -397,1 -385,1 -433,1 -421,1 -397,1 -385,1 -361,1 -421,1 -409,1 -397,1
-385,1 -373,1 -349,1 -397,2 -385,2 -373,1 -361,1 -337,1 -397,1 -385,2 -373,1 -361,2 -349,1
-325,1 -385,2 -373,2 -361,1 -349,1 -337,2 -313,1 -433,1 -373,2 -361,2 -349,1 469,1 445,1 433,1
409,1 -433,1 -409,1 481,1 457,1 445,1 433,1 421,1 409,1 397,2 385,1 445,2 433,1 421,2 409,1
397,2 385,1 373,2 361,1 421,2 409,2 397,2 385,1 373,2 361,2 349,2 409,2 397,2 385,2 373,2 361,1
349,2 337,2 325,1 397,1 385,3 373,2 361,2 349,2 337,2 325,2 313,1 385,3 373,3 361,3 349,3 337,2
325,2 373,3 361,4 349,3 337,2 325,3 313,2 361,4 349,4 337,2 325,3 313,3 301,2 361,2 349,4 337,3
325,3 313,3 301,2 289,1 277,1 349,4 337,3 325,3 313,3 301,2 289,2 277,2 265,1 349,2 337,4 325,3
313,3 301,2 289,2 277,2 265,2 253,1 349,1 337,4 325,3 313,3 301,2 289,3 277,1 265,2 253,3 337,4
325,3 313,3 301,3 289,2 277,2 265,1 253,5 337,3 325,3 313,3 301,3 289,2 277,2 265,2 253,6 337,2
325,3 313,3 301,3 289,2 277,2 265,2 253,8 337,1 325,4 313,3 301,2 289,3 277,2 265,1 253,10 325,4
313,3 301,3 289,2 277,2 265,2 253,11 -481,2 -433,1 -469,1 -433,1 -409,1 -457,1 -433,1 -409,1
-385,1 -433,1 -421,1 -409,1 -397,1 -373,1 -421,1 -409,1 -397,1 -385,1 -373,1 -361,1 -409,1
-397,2 -385,1 -373,1 -361,1 -349,1 -397,2 -385,2 -373,1 -361,1 -349,1 -337,1 -385,2 -373,2
-361,2 -349,1 -337,1 -325,1 -433,1 -373,3 -361,1 -349,1 469,1 445,1 433,1 421,1 -433,1 -409,1
481,1 469,1 445,1 433,2 421,1 409,1 397,1 385,1 457,1 445,2 433,1 421,1 409,2 397,1 385,2 373,1
361,1 433,1 421,2 409,2 397,1 385,2 373,2 361,2 349,1 409,2 397,2 385,2 373,2 361,2 349,2 337,2
397,2 385,3 373,2 361,2 349,2 337,2 325,2 385,4 373,3 361,3 349,3 337,2 325,1 373,5 361,3 349,3
337,3 325,2 313,1 373,2 361,4 349,3 337,2 325,3 313,3 301,1 361,3 349,4 337,3 325,3 313,2 301,2
289,2 361,2 349,3 337,3 325,3 313,3 301,2 289,2 277,2 349,4 337,3 325,3 313,3 301,2 289,2 277,2
265,2 349,2 337,4 325,3 313,3 301,2 289,2 277,2 265,2 253,2 349,1 337,4 325,3 313,3 301,2 289,3
277,1 265,2 253,4 337,4 325,3 313,3 301,3 289,2 277,2 265,1 253,6 337,3 325,3 313,3 301,3 289,2
277,2 265,2 253,7 337,2 325,4 313,3 301,2 289,2 277,2 265,2 253,9 337,2 325,3 313,3 301,3 289,2
277,2 265,2 253,10 337,1 325,4 313,3 301,2 289,2 277,2 265,2 253,12 -481,2 -433,1 -469,1 -433,1
-409,1 -457,1 -433,1 -409,1 -397,1 -445,1 -433,1 -409,1 -397,1 -373,1 -421,2 -409,1 -397,1
-385,1 -361,1 -409,2 -397,2 -373,1 -361,1 -349,1 -397,2 -385,2 -373,1 -361,1 -349,1 -337,1
-397,1 -385,2 -373,2 -361,1 -349,1 -337,1 -325,1 -445,1 -385,1 -373,2 -361,2 469,1 457,1 433,1
421,1 -445,1 -421,1 481,1 469,1 457,1 445,1 433,1 421,1 409,1 397,2 457,2 445,1 433,1 421,2
409,1 397,2 385,1 373,2 433,2 421,1 409,2 397,2 385,2 373,2 361,1 349,1 421,1 409,2 397,2 385,2
373,2 361,2 349,2 337,1 409,1 397,2 385,2 373,3 361,2 349,2 337,1 325,2 397,2 385,3 373,3 361,3
349,2 337,3 385,2 373,4 361,3 349,3 337,2 325,3 373,3 361,4 349,3 337,3 325,2 313,2 301,1 361,5
349,3 337,3 325,3 313,2 301,2 289,1 361,3 349,3 337,3 325,3 313,3 301,2 289,2 277,1 361,1 349,4
337,3 325,3 313,3 301,2 289,2 277,2 265,1 349,4 337,3 325,3 313,3 301,2 289,2 277,2 265,2 253,1
349,2 337,4 325,3 313,3 301,2 289,2 277,2 265,2 253,3 349,1 337,4 325,3 313,3 301,3 289,2 277,1
265,2 253,5 337,4 325,3 313,3 301,3 289,2 277,2 265,1 253,7 337,3 325,4 313,3 301,2 289,2 277,2
265,2 253,8 337,3 325,3 313,3 301,3 289,2 277,2 265,1 253,10 337,2 325,4 313,2 301,3 289,2 277,2
265,2 253,11 -481,2 -445,1 -469,1 -445,1 -421,1 -469,1 -433,1 -421,1 -397,1 -445,1 -433,1 -421,1
-397,1 -385,1 -433,1 -421,1 -409,1 -397,1 -385,1 -373,1 -421,1 -409,1 -397,2 -385,1 -373,1
-349,1 -409,1 -397,2 -385,2 -373,1 -361,1 -349,1 -397,2 -385,2 -373,2 -361,1 -349,1 -337,1
-445,1 -385,2 -373,2 -361,1 469,1 457,1 445,1 433,1 -445,1 -421,1 481,1 469,1 457,1 445,1 433,1
421,2 409,1 397,1 457,2 445,1 433,2 421,1 409,2 397,2 385,1 373,1 433,2 421,2 409,2 397,2 385,1
373,2 361,2 421,2 409,2 397,2 385,2 373,2 361,2 349,1 337,1 409,2 397,2 385,2 373,2 361,2 349,2
337,3 397,3 385,3 373,3 361,3 349,3 337,1 385,4 373,3 361,3 349,3 337,2 325,2 373,5 361,3 349,3
337,3 325,2 313,2 373,2 361,4 349,3 337,3 325,3 313,2 301,2 361,4 349,3 337,3 325,4 313,2 301,2
289,2 361,2 349,4 337,3 325,3 313,3 301,2 289,2 277,1 265,1 361,1 349,4 337,3 325,3 313,3 301,2
289,2 277,2 265,1 253,1 349,4 337,3 325,3 313,3 301,2 289,2 277,2 265,2 253,2 349,3 337,3 325,3
313,3 301,2 289,2 277,2 265,2 253,4 349,2 337,3 325,3 313,3 301,3 289,2 277,1 265,2 253,6 349,1
337,3 325,4 313,2 301,3 289,2 277,2 265,2 253,7 337,4 325,3 313,3 301,2 289,2 277,2 265,2 253,9
337,3 325,4 313,2 301,3 289,2 277,2 265,1 253,11 -481,2 -445,1 -481,1 -445,1 -421,1 -469,1
-445,1 -421,1 -397,1 -445,1 -433,1 -421,1 -409,1 -385,1 -433,1 -421,2 -397,1 -385,1 -373,1
-421,1 -409,2 -397,1 -385,1 -373,1 -361,1 -409,2 -397,2 -385,1 -373,1 -361,1 -349,1 -409,1
-397,2 -385,1 -373,2 -361,1 -349,1 -337,1 -445,1 -397,1 -385,2 -373,1 -361,1 469,1 457,1 445,1
433,1 -445,1 -421,1 481,1 469,1 457,1 445,2 433,1 421,1 409,1 397,1 469,1 457,1 445,2 433,1
421,2 409,2 397,1 385,2 445,1 433,2 421,2 409,2 397,1 385,2 373,2 361,1 421,2 409,2 397,2 385,3
373,1 361,2 349,2 409,2 397,3 385,2 373,2 361,2 349,2 337,2 397,4 385,4 373,2 361,3 349,2 337,1
385,5 373,3 361,3 349,3 337,2 325,1 385,2 373,4 361,3 349,3 337,3 325,2 313,1 373,3 361,4 349,3
337,3 325,3 313,2 301,1 373,1 361,4 349,4 337,2 325,3 313,3 301,2 289,1 361,4 349,3 337,3 325,3
313,3 301,2 289,2 277,1 361,2 349,4 337,3 325,3 313,3 301,2 289,2 277,1 265,2 361,1 349,4 337,3
325,3 313,3 301,2 289,2 277,2 265,1 253,2 349,4 337,3 325,3 313,3 301,2 289,2 277,2 265,2 253,3
349,3 337,3 325,3 313,3 301,2 289,2 277,2 265,2 253,5 349,2 337,3 325,4 313,2 301,3 289,2 277,2
265,1 253,7 349,1 337,4 325,3 313,3 301,2 289,2 277,2 265,2 253,8 349,1 337,3 325,3 313,3 301,3
289,2 277,1 265,2 253,10 -481,2 -445,1 -481,1 -445,1 -421,1 -469,1 -445,1 -421,1 -409,1 -445,2
-421,1 -409,1 -385,1 -433,2 -421,1 -409,1 -397,1 -373,1 -421,2 -409,2 -385,2 -361,1 -409,2
-397,2 -385,1 -373,1 -361,1 -349,1 -409,1 -397,2 -385,2 -373,1 -361,2 -337,1 -457,1 -397,1
-385,2 -373,2 481,1 457,1 445,1 433,1 -445,1 -433,1 481,1 469,1 457,2 445,1 433,1 421,2 409,1
469,1 457,2 445,1 433,2 421,2 409,1 397,2 385,1 445,1 433,2 421,2 409,2 397,2 385,2 373,1 361,1
421,3 409,2 397,2 385,2 373,2 361,2 349,1 409,3 397,2 385,3 373,2 361,2 349,2 337,1 409,2 397,4
385,2 373,3 361,3 349,2 397,2 385,4 373,3 361,3 349,3 337,2 385,3 373,4 361,3 349,3 337,3 325,2
373,5 361,3 349,3 337,3 325,3 313,2 373,3 361,3 349,4 337,2 325,3 313,3 301,1 289,1 373,1 361,4
349,3 337,3 325,3 313,2 301,2 289,2 277,1 361,3 349,4 337,3 325,3 313,2 301,3 289,1 277,2 265,1
361,2 349,4 337,3 325,3 313,3 301,2 289,2 277,1 265,2 253,1 361,1 349,4 337,3 325,3 313,3 301,2
289,2 277,2 265,1 253,3 349,4 337,3 325,3 313,3 301,2 289,2 277,2 265,2 253,4 349,3 337,3 325,3
313,3 301,2 289,2 277,2 265,2 253,6 349,2 337,4 325,3 313,3 301,2 289,2 277,2 265,1 253,8 349,2
337,3 325,3 313,3 301,2 289,2 277,2 265,2 253,9 -481,2 -457,1 -481,1 -457,1 -433,1 -469,1 -445,1
-433,1 -409,1 -457,1 -445,1 -421,1 -409,1 -397,1 -445,1 -433,1 -421,1 -409,1 -397,1 -385,1
-433,1 -421,1 -409,2 -397,1 -385,1 -373,1 -421,1 -409,2 -397,2 -385,1 -373,1 -361,1 -409,2
-397,2 -385,2 -373,1 -361,1 -349,1 -457,1 -397,2 -385,2 -373,1 481,1 469,1 457,1 445,1 -457,1
-433,1 481,1 469,2 457,1 445,1 433,2 421,1 409,1 469,1 457,2 445,2 433,1 421,2 409,2 397,1 385,1
445,2 433,2 421,2 409,2 397,2 385,1 373,2 433,1 421,3 409,2 397,2 385,2 373,2 361,2 421,1 409,3
397,2 385,2 373,2 361,2 349,3 409,3 397,3 385,3 373,3 361,3 349,1 397,3 385,4 373,3 361,3 349,2
337,2 385,4 373,4 361,3 349,3 337,2 325,2 385,2 373,4 361,3 349,3 337,3 325,2 313,2 373,4 361,3
349,3 337,4 325,2 313,2 301,2 373,2 361,4 349,3 337,3 325,3 313,2 301,2 289,2 361,4 349,4 337,3
325,3 313,2 301,2 289,2 277,2 361,3 349,4 337,3 325,3 313,2 301,2 289,2 277,2 265,2 361,2 349,4
337,3 325,3 313,2 301,3 289,2 277,1 265,2 253,2 361,1 349,4 337,3 325,3 313,3 301,2 289,2 277,2
265,1 253,4 349,4 337,3 325,3 313,3 301,2 289,2 277,2 265,2 253,5 349,3 337,4 325,3 313,2 301,3
289,1 277,2 265,2 253,7 -481,2 -457,1 -481,1 -457,1 -433,1 -469,1 -445,1 -433,1 -409,1 -457,1
-445,1 -433,1 -421,1 -397,1 -445,1 -433,2 -409,1 -397,1 -385,1 -433,1 -421,2 -409,1 -397,1
-385,1 -373,1 -421,2 -409,2 -397,1 -385,1 -373,1 -361,1 -409,2 -397,2 -385,2 -373,1 -361,1
-349,1 -457,1 -397,2 -385,2 -373,1 481,1 469,1 457,1 445,1 -457,1 -433,1 481,2 469,1 457,1 445,2
433,1 421,1 409,1 469,2 457,1 445,2 433,2 421,1 409,2 397,2 445,2 433,2 421,2 409,2 397,2 385,2
373,1 433,2 421,2 409,2 397,2 385,2 373,2 361,2 421,2 409,2 397,3 385,2 373,2 361,2 349,2 409,4
397,3 385,3 373,3 361,2 349,1 397,4 385,4 373,3 361,3 349,2 337,1 397,1 385,4 373,4 361,3 349,3
337,2 325,1 385,3 373,4 361,3 349,3 337,3 325,2 313,1 373,5 361,3 349,3 337,3 325,3 313,2 301,1
373,3 361,4 349,3 337,3 325,3 313,2 301,2 289,1 373,2 361,3 349,4 337,3 325,3 313,2 301,2 289,2
277,1 361,4 349,4 337,3 325,3 313,2 301,2 289,2 277,2 265,1 361,3 349,4 337,3 325,3 313,2 301,2
289,2 277,2 265,2 253,1 361,2 349,4 337,3 325,3 313,2 301,3 289,1 277,2 265,2 253,3 361,1 349,4
337,3 325,3 313,3 301,2 289,2 277,2 265,1 253,5 -481,2 -457,1 -481,1 -457,1 -433,1 -469,1 -457,1
-433,1 -421,1 -457,1 -445,1 -433,1 -421,1 -397,1 -445,1 -433,2 -421,1 -409,1 -385,1 -433,2
-421,1 -409,1 -397,1 -385,1 -373,1 -421,2 -409,2 -397,1 -385,1 -373,1 -361,1 -421,1 -409,2
-397,2 -385,1 -373,1 -361,1 -349,1 -457,1 -409,1 -397,2 -385,2 481,1 469,1 457,1 445,1 -457,1
-433,1 481,2 469,1 457,2 445,1 433,1 421,2 469,2 457,2 445,1 433,2 421,2 409,2 397,1 445,3 433,2
421,2 409,2 397,2 385,1 373,1 433,2 421,3 409,2 397,2 385,2 373,2 361,1 421,3 409,2 397,2 385,3
373,2 361,2 349,1 421,1 409,4 397,3 385,3 373,3 361,2 409,2 397,3 385,4 373,3 361,3 349,2 397,3
385,3 373,4 361,3 349,2 337,3 385,4 373,4 361,3 349,3 337,3 325,2 385,2 373,4 361,3 349,3 337,3
325,3 313,2 373,4 361,4 349,3 337,3 325,3 313,2 301,2 373,3 361,3 349,4 337,3 325,2 313,3 301,2
289,1 277,1 373,1 361,4 349,4 337,3 325,3 313,2 301,2 289,2 277,1 265,1 361,4 349,3 337,4 325,3
313,2 301,2 289,2 277,2 265,1 253,1 361,3 349,4 337,3 325,3 313,2 301,2 289,2 277,2 265,2 253,2
361,2 349,4 337,3 325,3 313,2 301,3 289,1 277,2 265,2 253,4 -481,2 -457,1 -481,1 -457,1 -433,1
-481,1 -457,1 -433,1 -421,1 -457,2 -433,1 -421,1 -409,1 -445,2 -433,1 -421,1 -409,1 -385,1
-433,2 -421,2 -409,1 -397,1 -373,1 -433,1 -421,2 -409,1 -397,2 -385,1 -373,1 -421,1 -409,3
-397,1 -385,2 -373,1 -361,1 -457,1 -409,1 -397,3 -385,1 481,1 469,1 457,1 445,1 -457,1 -445,1
481,2 469,1 457,2 445,1 433,2 421,1 469,2 457,2 445,2 433,2 421,1 409,2 397,1 457,1 445,2 433,2
421,2 409,2 397,2 385,2 433,3 421,2 409,2 397,3 385,2 373,2 421,3 409,3 397,2 385,2 373,2 361,3
421,2 409,4 397,3 385,3 373,3 361,1 409,3 397,3 385,4 373,2 361,3 349,2 397,4 385,3 373,3 361,4
349,2 337,2 397,1 385,4 373,4 361,3 349,3 337,2 325,2 385,3 373,4 361,3 349,3 337,3 325,2 313,2
385,1 373,4 361,4 349,3 337,3 325,2 313,2 301,2 373,4 361,3 349,3 337,4 325,2 313,2 301,2 289,2
373,2 361,4 349,3 337,4 325,2 313,2 301,2 289,2 277,2 373,1 361,4 349,3 337,3 325,3 313,3 301,2
289,2 277,1 265,2 361,4 349,3 337,4 325,3 313,2 301,2 289,2 277,2 265,1 253,2 -481,2 -457,1
-481,1 -457,1 -445,1 -481,1 -457,1 -445,1 -421,1 -457,2 -433,1 -421,1 -409,1 -445,2 -433,1
-421,1 -409,1 -397,1 -445,1 -433,1 -421,2 -409,1 -397,1 -385,1 -433,1 -421,2 -409,2 -397,1
-385,1 -373,1 -421,2 -409,2 -397,2 -385,1 -373,1 -361,1 -457,1 -409,2 -397,2 -385,1 481,1 469,1
457,1 445,1 -457,1 -445,1 481,2 469,1 457,2 445,2 433,1 421,1 469,2 457,2 445,2 433,2 421,2
409,2 457,1 445,3 433,2 421,2 409,2 397,2 385,1 445,1 433,2 421,3 409,2 397,2 385,2 373,2 433,1
421,3 409,2 397,2 385,3 373,2 361,2 421,3 409,4 397,3 385,2 373,3 361,1 409,4 397,3 385,3 373,3
361,3 349,1 397,5 385,3 373,3 361,3 349,3 337,1 397,2 385,4 373,3 361,3 349,4 337,2 325,1 385,4
373,4 361,3 349,3 337,3 325,2 313,1 385,2 373,4 361,3 349,4 337,3 325,2 313,2 301,1 373,5 361,3
349,3 337,3 325,3 313,2 301,2 289,1 373,3 361,4 349,3 337,3 325,3 313,2 301,2 289,2 277,1 373,2
361,4 349,3 337,4 325,2 313,2 301,2 289,2 277,2 265,1 -481,2 -457,1 -481,1 -457,1 -445,1 -481,1
-457,1 -445,1 -421,1 -457,2 -445,1 -421,1 -409,1 -457,1 -445,1 -433,1 -421,1 -409,1 -397,1
-445,1 -433,2 -421,1 -409,1 -397,1 -385,1 -433,2 -421,2 -409,1 -397,1 -385,1 -373,1 -421,2
-409,2 -397,2 -385,1 -373,1 -361,1 -469,1 -409,2 -397,2 -385,1 481,1 469,1 457,2 -457,1 -445,1
481,2 469,2 457,1 445,2 433,1 421,1 469,3 457,2 445,2 433,1 421,2 409,2 457,2 445,2 433,2 421,2
409,2 397,2 385,1 445,1 433,3 421,2 409,3 397,2 385,2 373,1 433,2 421,2 409,3 397,2 385,2 373,2
361,2 421,4 409,4 397,2 385,3 373,3 409,5 397,3 385,3 373,3 361,3 409,1 397,5 385,3 373,3 361,3
349,3 397,3 385,4 373,3 361,4 349,2 337,3 385,5 373,4 361,3 349,3 337,2 325,3 385,3 373,4 361,3
349,4 337,2 325,3 313,2 385,1 373,5 361,3 349,3 337,3 325,3 313,2 301,2 373,4 361,4 349,3 337,3
325,3 313,2 301,2 289,2 373,3 361,4 349,3 337,3 325,3 313,2 301,2 289,2 277,1 265,1 -481,2
-469,1 -481,1 -457,1 -445,1 -481,1 -457,1 -445,1 -433,1 -469,1 -457,1 -445,1 -433,1 -409,1
-457,1 -445,2 -433,1 -409,1 -397,1 -445,1 -433,2 -421,1 -409,1 -397,1 -385,1 -433,2 -421,2
-409,1 -397,1 -385,1 -373,1 -433,1 -421,2 -409,2 -397,1 -385,2 -373,1 -469,1 -421,1 -409,2
-397,2 481,1 469,1 457,2 -469,1 -445,1 481,2 469,2 457,2 445,1 433,2 469,3 457,2 445,2 433,2
421,2 409,1 457,2 445,2 433,3 421,2 409,2 397,2 445,2 433,2 421,3 409,2 397,2 385,2 373,1 433,2
421,3 409,2 397,3 385,2 373,2 361,1 421,5 409,3 397,3 385,3 373,2 421,1 409,4 397,4 385,3 373,3
361,2 409,2 397,4 385,4 373,3 361,3 349,2 397,4 385,4 373,3 361,3 349,3 337,2 397,2 385,4 373,3
361,3 349,4 337,2 325,2 385,4 373,4 361,3 349,3 337,3 325,2 313,2 385,2 373,4 361,4 349,3 337,3
325,2 313,2 301,2 385,1 373,4 361,4 349,3 337,3 325,2 313,2 301,2 289,2 -481,2 -469,1 -481,1
-469,1 -445,1 -481,1 -457,1 -445,1 -433,1 -469,1 -457,1 -445,1 -433,1 -421,1 -457,1 -445,2
-433,1 -421,1 -397,1 -445,2 -433,1 -421,2 -409,1 -397,1 -433,2 -421,2 -409,1 -397,2 -385,1
-433,1 -421,2 -409,2 -397,2 -385,1 -373,1 -469,1 -421,1 -409,2 -397,2 481,1 469,2 457,1 -469,1
-445,1 481,2 469,2 457,2 445,1 433,2 469,3 457,2 445,2 433,2 421,2 409,1 457,2 445,3 433,2 421,2
409,2 397,2 445,2 433,3 421,2 409,3 397,2 385,2 433,3 421,2 409,3 397,2 385,2 373,3 433,2 421,4
409,3 397,3 385,3 373,1 421,2 409,4 397,4 385,3 373,2 361,2 409,3 397,4 385,4 373,3 361,2 349,2
397,5 385,4 373,3 361,3 349,3 337,1 397,3 385,4 373,3 361,3 349,3 337,3 325,1 385,5 373,4 361,3
349,3 337,3 325,2 313,1 385,3 373,4 361,4 349,3 337,3 325,2 313,2 301,1 385,2 373,4 361,3 349,4
337,3 325,2 313,2 301,2 289,1 -481,2 -469,1 -481,1 -469,1 -445,1 -481,1 -457,1 -445,1 -433,1
-469,1 -457,1 -445,1 -433,1 -421,1 -457,1 -445,2 -433,1 -421,1 -409,1 -445,2 -433,2 -421,1
-409,1 -397,1 -445,1 -433,2 -421,2 -409,1 -397,1 -385,1 -433,2 -421,2 -409,2 -397,1 -385,1
-373,1 -469,1 -421,2 -409,2 -397,1 481,1 469,2 457,1 -469,1 -445,1 481,2 469,2 457,2 445,2 433,1
481,1 469,2 457,2 445,3 433,2 421,1 409,1 457,3 445,2 433,2 421,3 409,2 397,1 445,3 433,2 421,3
409,2 397,2 385,2 433,3 421,3 409,2 397,3 385,2 373,2 433,3 421,3 409,4 397,2 385,3 373,1 421,3
409,4 397,3 385,3 373,3 361,1 409,4 397,4 385,3 373,3 361,3 349,1 409,2 397,4 385,3 373,3 361,4
349,2 337,1 397,4 385,4 373,3 361,3 349,3 337,2 325,1 397,2 385,4 373,3 361,4 349,3 337,2 325,3
385,4 373,4 361,3 349,4 337,2 325,3 313,2 -481,2 -469,1 -481,1 -469,1 -445,1 -481,1 -469,1
-445,1 -433,1 -469,1 -457,1 -445,1 -433,1 -421,1 -457,2 -445,1 -433,1 -421,1 -409,1 -445,2
-433,2 -421,1 -409,1 -397,1 -445,1 -433,2 -421,2 -409,1 -397,1 -385,1 -433,2 -421,2 -409,2
-397,1 -385,1 -373,1 -469,1 -421,2 -409,2 -397,1 481,1 469,2 457,1 -469,1 -457,1 481,2 469,2
457,2 445,2 433,1 481,1 469,2 457,3 445,2 433,2 421,2 457,3 445,3 433,2 421,2 409,2 397,1 445,3
433,3 421,2 409,2 397,3 385,1 433,4 421,2 409,3 397,2 385,2 373,2 433,3 421,4 409,3 397,3 385,3
421,4 409,4 397,3 385,3 373,3 409,5 397,4 385,3 373,3 361,3 409,2 397,5 385,3 373,3 361,3 349,3
397,4 385,4 373,4 361,3 349,3 337,2 397,3 385,4 373,3 361,4 349,2 337,3 325,2 385,5 373,4 361,3
349,3 337,3 325,2 313,2 -481,2 -469,1 -481,1 -469,1 -457,1 -481,1 -469,1 -457,1 -433,1 -469,1
-457,1 -445,1 -433,1 -421,1 -457,2 -445,1 -433,1 -421,1 -409,1 -445,3 -433,1 -421,1 -409,1
-397,1 -445,1 -433,2 -421,2 -409,1 -397,1 -385,1 -433,2 -421,2 -409,2 -397,1 -385,1 -373,1
-469,1 -421,3 -409,2 481,1 469,2 457,1 -469,1 -457,1 481,3 469,2 457,1 445,2 433,1 481,1 469,3
457,2 445,2 433,2 421,2 457,3 445,3 433,2 421,2 409,2 397,1 445,4 433,2 421,3 409,2 397,2 385,1
445,1 433,3 421,3 409,2 397,3 385,2 373,1 433,4 421,4 409,3 397,3 385,2 421,5 409,3 397,4 385,3
373,2 421,1 409,5 397,3 385,4 373,3 361,2 409,3 397,4 385,4 373,3 361,3 349,2 409,1 397,4 385,4
373,3 361,4 349,2 337,2 397,3 385,4 373,4 361,3 349,3 337,3 325,1 -481,2 -469,1 -481,1 -469,1
-457,1 -481,1 -469,1 -457,1 -433,1 -469,2 -445,1 -433,1 -421,1 -457,2 -445,1 -433,1 -421,1
-409,1 -457,1 -445,2 -433,1 -421,1 -409,1 -397,1 -445,2 -433,2 -421,1 -409,1 -397,2 -433,3
-421,2 -409,1 -397,2 -385,1 -469,1 -433,1 -421,2 -409,2 481,2 469,1 457,1 -469,1 -457,1 481,3
469,2 457,2 445,2 481,1 469,3 457,2 445,2 433,3 421,1 457,4 445,2 433,3 421,2 409,2 457,1 445,3
433,3 421,2 409,2 397,3 445,1 433,4 421,2 409,3 397,2 385,3 433,5 421,3 409,3 397,3 385,2 421,5
409,4 397,3 385,3 373,2 421,2 409,5 397,3 385,3 373,3 361,2 409,4 397,4 385,3 373,4 361,3 349,1
409,2 397,4 385,4 373,3 361,3 349,3 337,1 397,4 385,4 373,4 361,3 349,3 337,2 325,1 -481,2
-469,1 -481,1 -469,1 -457,1 -481,1 -469,1 -457,1 -445,1 -469,2 -457,1 -445,1 -421,1 -457,2
-445,1 -433,2 -409,1 -457,1 -445,2 -433,1 -421,2 -409,1 -445,2 -433,2 -421,1 -409,2 -397,1
-445,1 -433,2 -421,2 -409,2 -397,1 -385,1 -469,1 -433,1 -421,2 -409,2 481,2 469,1 457,1 -469,1
-457,1 481,3 469,2 457,2 445,2 481,1 469,3 457,3 445,2 433,2 421,1 469,1 457,3 445,3 433,2 421,2
409,2 457,1 445,3 433,3 421,2 409,3 397,2 445,2 433,3 421,3 409,2 397,3 385,2 433,5 421,4 409,3
397,3 385,1 433,2 421,4 409,4 397,3 385,3 373,1 421,3 409,4 397,4 385,3 373,3 361,1 409,5 397,4
385,3 373,3 361,3 349,1 409,3 397,4 385,3 373,4 361,3 349,3 -481,2 -469,1 -481,1 -469,1 -457,1
-481,1 -469,1 -457,1 -445,1 -469,2 -457,1 -445,1 -433,1 -457,3 -445,1 -433,1 -421,1 -457,1
-445,2 -433,2 -421,1 -409,1 -445,2 -433,2 -421,2 -409,1 -397,1 -445,1 -433,2 -421,2 -409,2
-397,1 -385,1 -469,1 -433,1 -421,3 -409,1 481,2 469,2 -469,1 -457,1 481,3 469,2 457,2 445,2
481,2 469,2 457,3 445,2 433,2 421,1 469,1 457,3 445,3 433,2 421,3 409,1 457,2 445,3 433,2 421,3
409,2 397,2 445,2 433,3 421,3 409,3 397,2 385,2 445,1 433,5 421,3 409,4 397,3 433,2 421,5 409,3
397,4 385,2 373,1 421,4 409,4 397,3 385,4 373,3 421,1 409,5 397,3 385,4 373,3 361,3 409,3 397,5
385,3 373,4 361,2 349,3 -1,53 1,2 -1,7 1,4 -1,6 1,6 -1,5 1,8 -1,4 1,10 -1,3 1,12 -1,2 1,14 -1,2
1,15 -1,1 1,337 -1,1 1,14 -1,1 1,13 -1,1 1,12 -1,1 1,11 -1,1 1,10 -1,1 1,8 -1,1 1,8 -1,1 1,7
-1,1 1,6 -1,1 1,6 -1,1 1,5 -1,1 1,4 -1,1 1,4 -1,1 1,29 -209,64 145,1 161,1 -209,8 161,1 177,1
193,1 209,1 -209,7 161,1 193,1 209,4 -209,6 177,1 193,1 209,6 -209,5 193,1 209,9 -209,4 193,1
209,11 -209,3 209,14 -209,2 193,1 209,15 -209,2 209,17 -209,1 209,19 -209,1 209,20 225,1 209,21
225,1 209,97 225,1 209,49 241,1 209,22 257,1 209,20 273,1 209,19 289,1 209,17 -209,1 209,16
-209,1 209,15 -209,1 209,14 -209,1 225,1 209,12 -209,1 241,1 209,11 -273,1 273,1 209,10 -209,1
209,9 -209,1 209,9 -209,1 241,1 209,7 -209,1 257,1 209,7 -273,1 273,1 209,6 -305,1 289,1 209,6
-241,1 273,1 209,4 -289,1 289,1 209,4 -321,1 289,1 209,4 305,1 209,3 321,1 209,3 321,1 209,3
321,1 209,2 305,1 209,2 321,1 209,2 321,1 209,2 305,1 209,2 305,1 209,1 305,1 209,1 289,1 209,1
273,1 209,1 241,1 209,1 -209,65 129,1 -209,9 145,1 177,1 193,1 -209,8 161,1 193,1 209,3 -209,7
161,1 193,1 209,5 -209,6 177,1 209,8 -209,5 177,1 209,10 -209,4 177,1 209,12 -209,4 209,14
-209,3 209,16 -209,3 209,17 -209,2 209,19 -209,2 209,20 -209,1 225,1 209,21 -209,1 225,1 209,22
-209,1 225,1 209,23 -209,1 225,1 209,24 -209,1 209,26 -209,1 209,25 -209,1 225,1 209,22 -209,1
225,1 209,20 -209,1 225,1 209,19 -209,1 241,1 209,18 -209,1 257,1 209,16 -209,1 257,1 209,15
-225,1 273,1 209,14 -241,1 273,1 209,13 -273,1 289,1 209,12 -305,1 305,1 209,12 -209,1 273,1
209,10 -225,1 273,1 209,9 -257,1 289,1 209,8 -273,1 305,1 209,8 -305,1 305,1 209,7 -321,1 321,1
209,7 -289,1 305,1 209,6 -321,1 321,1 209,5 -337,1 321,1 209,5 321,1 209,4 337,1 209,4 337,1
209,4 337,1 209,3 321,1 209,3 337,1 209,3 321,1 209,3 321,1 209,3 321,1 209,2 321,1 209,2 321,1
209,2 305,1 209,2 -209,3 -193,1 -209,2 -193,1 -209,38 -193,1 -209,9 -193,1 -209,10 -193,1
-209,10 177,1 -209,10 193,1 209,2 -209,9 193,1 209,4 -209,8 209,7 -209,7 209,9 -209,6 209,11
-209,5 209,13 -209,4 209,15 -209,4 209,16 -209,3 209,18 -209,3 209,19 -209,2 225,1 209,20 -209,2
225,1 209,21 -209,2 209,23 -209,1 257,1 209,24 -209,1 257,1 209,25 -209,1 257,1 209,25 -209,1
257,1 209,23 -209,1 273,1 209,22 -209,1 273,1 209,20 -209,1 273,1 209,19 -225,1 289,1 209,18
-241,1 289,1 225,1 209,16 -257,1 289,1 225,1 209,14 -273,1 305,1 225,1 209,13 -305,1 305,1 241,1
209,13 -321,1 321,1 241,1 209,12 -241,1 289,1 225,1 209,10 -273,1 305,1 225,1 209,9 -289,1 305,1
225,1 209,8 -305,1 321,1 241,1 209,8 -321,1 321,1 241,1 209,7 -337,1 321,1 241,1 209,7 -305,1
321,1 241,1 209,6 -321,1 321,1 241,1 209,5 -337,1 321,1 241,1 209,5 337,1 257,1 209,4 337,1
257,1 209,4 337,1 257,1 209,4 337,1 257,1 209,3 337,1 241,1 209,3 337,1 257,1 209,3 337,1 241,1
209,3 337,1 241,1 209,3 337,1 241,1 209,2 337,1 241,1 209,2 321,1 241,1 209,2 -209,1 -193,1
-209,1 -193,1 -209,2 -193,2 -209,2 -193,2 -209,33 -193,1 -209,9 -177,1 -193,1 -209,9 -177,1
-193,1 -209,10 -193,2 -209,9 193,1 209,1 -209,10 193,1 209,3 -209,9 209,6 -209,8 209,8 -209,7
209,10 -209,6 209,12 -209,5 209,14 -209,5 209,15 -209,4 209,17 -209,3 241,1 209,18 -209,3 209,20
-209,3 209,21 -209,2 241,1 209,22 -209,2 241,1 209,23 -209,2 241,1 209,24 -209,2 241,1 209,25
-209,1 289,1 241,1 209,24 -209,1 289,1 241,1 209,22 -225,1 289,1 241,1 209,21 -241,1 289,1 241,1
209,19 -257,1 305,1 241,1 209,18 -273,1 305,1 257,1 209,17 -289,1 305,1 257,1 209,16 -289,1
305,1 257,1 209,15 -305,1 321,1 257,1 209,14 -337,1 321,1 273,1 209,13 -273,1 305,1 257,1 209,11
-289,1 305,1 257,1 209,10 -305,1 321,1 257,1 209,10 -305,1 321,1 257,1 209,9 -321,1 321,1 273,1
209,8 -337,1 337,1 273,1 209,8 -321,1 321,1 257,1 209,7 -337,1 337,1 273,1 209,6 -337,1 337,1
273,1 209,6 337,1 273,1 209,5 337,1 273,1 209,5 337,1 273,1 209,5 337,1 273,1 209,4 337,1 273,1
209,4 337,1 273,1 209,4 337,1 273,1 209,4 337,1 273,1 209,3 337,1 273,1 209,3 337,1 273,1 209,3
-209,1 -193,2 -161,1 -193,1 -209,1 -161,1 -177,1 -209,2 -177,2 -193,1 -209,2 -193,2 -209,28
-177,1 -209,9 -161,1 -177,1 -209,9 -145,1 -177,1 -193,1 -209,9 -161,1 -177,1 -193,1 -209,9 193,1
-193,3 -209,8 209,3 -209,10 209,5 -209,9 209,7 -209,8 209,9 -209,7 209,11 -209,6 209,13 -209,5
209,15 -209,5 209,16 -209,4 225,1 209,17 -209,3 257,1 209,19 -209,3 241,1 209,20 -209,3 225,1
209,21 -209,2 273,1 225,1 209,22 -209,2 257,1 225,1 209,23 -209,2 257,1 225,1 209,24 -225,1
-209,1 257,1 225,1 209,24 -241,1 -209,1 257,1 225,1 209,23 -241,1 305,1 257,1 225,1 209,21
-257,1 305,1 257,1 225,1 209,20 -273,1 305,1 257,1 225,1 209,18 -289,1 305,1 273,1 225,1 209,17
-289,1 305,1 273,1 225,1 209,16 -305,1 321,1 273,1 225,1 209,15 -321,1 321,1 273,1 225,1 209,14
-337,1 321,1 289,1 241,1 209,13 -289,1 321,1 273,1 225,1 209,11 -289,1 321,1 273,1 225,1 209,11
-305,1 321,1 273,1 225,1 209,10 -321,1 321,1 273,1 225,1 209,9 -321,1 321,1 273,1 225,1 209,9
-337,1 337,1 289,1 225,1 209,8 -321,1 321,1 273,1 225,1 209,7 -337,1 337,1 273,1 225,1 209,6
-337,1 337,1 289,1 225,1 209,6 337,1 289,1 241,1 209,5 337,1 289,1 241,1 209,5 337,1 289,1 241,1
209,5 337,1 289,1 241,1 209,5 337,1 289,1 225,1 209,4 337,1 289,1 225,1 209,4 337,1 289,1 225,1
209,4 337,1 289,1 225,1 209,3 -209,1 -193,1 -209,1 -177,1 -193,1 -209,1 -177,1 -193,1 -209,2
-193,2 -209,33 -177,1 -209,9 -161,1 -193,1 -209,9 -145,1 -177,1 -209,10 -177,2 -193,1 -209,9
209,1 -193,2 -209,9 209,3 -209,10 209,5 -209,8 209,8 -209,7 209,10 -209,6 209,12 -209,5 225,1
209,13 -209,4 241,1 209,15 -209,4 225,1 209,16 -209,3 241,1 209,18 -209,3 225,1 209,19 -209,2
257,1 225,1 209,20 -209,2 241,1 225,1 209,21 -209,1 273,1 241,1 209,23 -209,1 273,1 241,1 209,24
-209,1 273,1 241,1 209,25 -209,1 273,1 241,1 209,26 305,1 273,1 241,1 209,24 305,1 273,1 241,1
209,23 305,1 273,1 241,1 209,21 305,1 273,1 241,1 209,20 305,1 289,1 241,1 209,19 321,1 289,1
257,1 209,18 321,1 289,1 257,1 209,16 321,1 289,1 257,1 225,1 209,15 337,1 305,1 257,1 225,1
209,14 321,1 289,1 257,1 209,13 321,1 289,1 257,1 209,12 321,1 289,1 257,1 209,11 337,1 289,1
257,1 209,11 337,1 305,1 257,1 209,10 337,1 305,1 257,1 225,1 209,8 337,1 305,1 257,1 209,8
337,1 305,1 257,1 209,8 337,1 305,1 257,1 209,7 305,1 273,1 225,1 209,6 305,1 273,1 225,1 209,6
305,1 273,1 225,1 209,5 305,1 273,1 225,1 209,5 -209,1 -193,1 -209,1 -177,1 -209,2 -177,1 -193,1
-209,2 -193,2 -209,33 -177,1 -209,9 -161,1 -193,1 -209,9 -161,1 -193,1 -209,10 -193,2 -209,10
209,1 -209,11 209,3 -209,9 209,6 -209,8 209,8 -209,7 209,10 -209,6 209,12 -209,5 209,14 -209,4
225,1 209,15 -209,3 241,1 209,17 -209,2 257,1 225,1 209,18 -209,2 241,1 225,1 209,19 -209,1
257,1 241,1 209,21 -209,1 257,1 241,1 209,22 273,1 257,1 225,1 209,23 273,1 257,1 225,1 209,24
273,1 257,1 225,1 209,25 273,1 257,1 225,1 209,26 273,1 257,1 225,1 209,25 273,1 257,1 225,1
209,23 289,1 257,1 241,1 209,22 289,1 257,1 241,1 209,21 289,1 273,1 241,1 209,19 289,1 273,1
241,1 209,18 305,1 273,1 241,1 209,17 305,1 273,1 241,1 209,16 305,1 273,1 241,1 209,15 305,1
273,1 241,1 209,13 305,1 273,1 241,1 209,13 305,1 273,1 241,1 209,12 305,1 273,1 241,1 209,11
305,1 273,1 241,1 209,11 305,1 289,1 241,1 209,10 305,1 273,1 241,1 209,9 321,1 289,1 241,1
209,8 321,1 289,1 241,1 209,8 -209,3 -177,1 -209,2 -193,2 -209,37 -193,1 -209,9 -161,1 -193,1
-209,9 -161,1 -193,1 -209,10 -193,2 -209,10 209,1 -209,10 209,4 -209,9 209,6 -209,7 225,1 209,8
-209,6 225,1 209,10 -209,5 225,1 209,12 -209,4 225,1 209,14 -209,3 241,1 209,16 -209,2 241,1
225,1 209,17 -209,1 257,1 241,1 209,19 -209,1 257,1 225,1 209,20 257,1 241,1 225,1 209,21 257,1
241,1 225,1 209,22 257,1 241,1 225,1 209,23 257,1 241,1 225,1 209,24 257,1 241,1 225,1 209,25
257,1 241,1 225,1 209,26 257,1 241,1 225,1 209,26 273,1 241,1 225,1 209,24 273,1 257,1 225,1
209,23 273,1 257,1 225,1 209,21 273,1 257,1 225,1 209,20 273,1 257,1 225,1 209,19 289,1 257,1
225,1 209,18 289,1 257,1 241,1 209,17 289,1 273,1 241,1 209,16 289,1 257,1 225,1 209,14 289,1
257,1 225,1 209,13 289,1 257,1 225,1 209,12 289,1 257,1 241,1 209,12 289,1 273,1 241,1 209,11
289,1 273,1 241,1 209,11 289,1 273,1 241,1 209,9 289,1 273,1 241,1 209,9 305,1 273,1 241,1 209,8
-209,3 -193,1 -209,2 -193,1 -209,38 -193,1 -209,9 -177,1 -209,10 -177,1 -193,1 -209,21 209,2
-209,10 209,4 -209,8 225,1 209,6 -209,7 209,9 -209,6 209,11 -209,4 241,1 209,13 -209,3 241,1
225,1 209,14 -209,2 241,1 225,1 209,16 -209,1 257,1 241,1 225,1 209,17 257,1 241,1 225,1 209,19
257,1 241,1 225,1 209,20 257,1 241,1 225,1 209,21 257,1 241,1 225,1 209,22 257,1 241,1 225,1
209,23 257,1 241,1 225,1 209,24 257,1 241,1 225,1 209,25 257,1 241,1 225,1 209,26 257,1 241,1
225,1 209,26 257,1 241,1 225,1 209,25 257,1 241,1 225,1 209,23 257,1 241,1 225,1 209,22 257,1
241,1 225,1 209,21 273,1 241,1 225,1 209,19 273,1 257,1 225,1 209,18 273,1 257,1 225,1 209,17
273,1 257,1 225,1 209,16 273,1 241,1 225,1 209,15 273,1 257,1 225,1 209,14 273,1 257,1 225,1
209,13 273,1 257,1 225,1 209,12 273,1 257,1 225,1 209,12 289,1 257,1 225,1 209,11 273,1 257,1
225,1 209,10 289,1 257,1 225,1 209,9 289,1 257,1 225,1 209,9 -209,3 -193,1 -209,2 -193,1 -209,38
-193,1 -209,9 -177,1 -209,10 -177,1 -209,22 209,2 -209,10 209,4 -209,8 209,7 -209,6 241,1 209,9
-209,5 225,1 209,11 -209,3 257,1 225,1 209,13 -209,2 257,1 225,1 209,15 -209,1 257,1 241,1 225,1
209,16 257,1 241,1 225,1 209,18 257,1 241,1 225,1 209,19 241,2 225,1 209,20 241,1 225,2 209,21
241,1 225,1 209,23 241,1 225,1 209,24 241,1 225,1 209,25 241,1 225,1 209,26 241,1 225,1 209,27
241,2 209,28 257,1 241,1 209,27 257,1 241,1 209,25 257,1 241,1 225,1 209,23 257,1 241,1 225,1
209,21 257,1 241,1 225,1 209,20 257,1 241,1 225,1 209,19 273,1 241,1 225,1 209,18 273,1 257,1
225,1 209,17 257,1 241,1 225,1 209,15 257,1 241,1 225,1 209,14 273,1 241,1 225,1 209,14 273,1
241,1 225,1 209,13 273,1 257,1 225,1 209,12 273,1 257,1 225,1 209,12 -209,3 -193,1 -209,41
-193,1 -209,9 -177,1 -209,10 -193,1 -209,22 209,2 -209,9 225,1 209,4 -209,7 241,1 209,7 -209,6
225,1 209,9 -209,4 241,1 225,1 209,11 -209,3 241,1 225,1 209,13 -209,1 257,1 241,1 225,1 209,15
257,1 241,1 225,1 209,17 241,2 225,1 209,18 241,1 225,2 209,19 241,1 225,2 209,20 241,1 225,1
209,22 241,1 225,1 209,23 241,1 225,1 209,24 241,1 225,1 209,25 241,1 225,1 209,26 241,1 225,1
209,27 241,1 225,1 209,28 241,1 225,1 209,27 241,1 225,1 209,26 241,2 209,24 257,1 241,1 209,23
257,1 241,1 225,1 209,21 257,1 241,1 225,1 209,20 257,1 241,1 225,1 209,19 257,1 241,1 225,1
209,18 257,1 241,1 225,1 209,16 257,1 241,1 225,1 209,15 257,1 241,1 225,1 209,14 257,1 241,1
225,1 209,14 257,1 241,1 225,1 209,13 257,1 241,1 225,1 209,12 -209,3 -193,1 -209,51 -193,1
-209,32 241,1 209,2 -209,9 209,5 -209,7 225,1 209,7 -209,5 241,1 225,1 209,9 -209,3 257,1 225,2
209,11 -209,2 241,1 225,2 209,13 257,1 241,2 225,1 209,15 241,2 225,1 209,17 241,1 225,2 209,18
241,1 225,2 209,19 241,1 225,1 209,21 241,1 225,1 209,22 241,1 225,1 209,23 241,1 225,1 209,24
241,1 225,1 209,25 241,1 225,1 209,26 241,1 225,1 209,27 241,1 225,1 209,28 241,1 225,1 209,28
241,1 225,1 209,26 241,1 225,1 209,25 241,1 225,1 209,24 241,1 225,1 209,22 257,1 241,1 209,21
257,1 241,1 225,1 209,19 257,1 241,1 225,1 209,18 257,1 241,1 209,18 257,1 241,1 209,17 257,1
241,1 209,16 257,1 241,1 225,1 209,14 -209,55 -193,1 -209,32 225,1 209,2 -209,8 241,1 209,5
-209,6 241,1 225,1 209,7 -209,4 257,1 225,2 209,9 -209,2 273,1 241,1 225,1 209,12 273,1 257,1
241,1 225,1 209,14 257,1 241,1 225,2 209,15 241,2 225,1 209,17 241,1 225,2 209,18 241,1 225,1
209,20 225,2 209,21 225,2 209,22 225,2 209,23 225,2 209,24 225,2 209,25 225,2 209,26 241,1 225,1
209,27 241,1 225,1 209,28 241,1 225,1 209,29 241,1 225,1 209,27 241,1 225,1 209,26 241,1 225,1
209,24 241,1 225,1 209,23 241,1 225,1 209,22 241,2 209,21 257,1 241,1 225,1 209,19 241,1 225,1
209,18 241,1 225,1 209,17 -209,55 -193,1 -209,32 225,1 209,2 -209,8 225,1 209,5 -209,5 257,1
241,1 225,1 209,7 -209,3 273,1 241,1 225,1 209,10 -209,1 273,1 257,1 241,1 225,1 209,12 257,1
241,2 225,1 209,14 241,2 225,2 209,15 241,1 225,2 209,17 241,1 225,2 209,18 225,2 209,20 225,2
209,21 225,2 209,22 225,2 209,23 225,2 209,24 225,2 209,25 225,2 209,26 225,2 209,27 225,2
209,28 241,1 225,1 209,29 241,1 225,1 209,28 241,1 225,1 209,27 241,1 225,1 209,25 241,1 225,1
209,24 241,1 225,1 209,23 241,1 225,1 209,22 241,2 225,1 209,20 241,1 225,1 209,19 -209,77 241,1
-209,9 241,1 225,1 209,2 -209,7 241,1 225,1 209,5 -209,5 257,1 241,1 225,1 209,7 -209,3 257,1
241,1 225,1 209,10 273,1 257,1 241,2 225,1 209,12 257,1 241,2 225,1 209,14 241,2 225,2 209,15
241,1 225,2 209,17 225,3 209,18 225,2 209,20 225,2 209,21 225,2 209,22 225,2 209,23 225,2 209,24
225,2 209,25 225,2 209,26 225,2 209,27 225,2 209,28 225,2 209,29 241,1 225,1 209,29 241,1 225,1
209,27 241,1 225,1 209,26 241,1 225,1 209,25 241,1 225,1 209,24 241,1 225,1 209,22 241,1 225,2
209,20 -209,77 225,1 -209,9 241,1 225,1 209,2 -209,6 273,1 241,1 225,1 209,5 -209,4 257,1 241,1
225,2 209,7 -209,2 257,1 241,2 225,1 209,10 257,2 241,1 225,2 209,12 241,2 225,2 209,14 241,2
225,2 209,15 241,1 225,2 209,17 225,3 209,18 225,2 209,20 225,2 209,21 225,2 209,22 225,2 209,23
225,2 209,24 225,2 209,25 225,2 209,26 225,2 209,27 225,2 209,28 225,2 209,29 225,2 209,30 241,1
225,1 209,28 241,1 225,1 209,27 241,1 225,1 209,26 241,1 225,1 209,24 241,1 225,1 209,23 241,1
225,2 209,21 -209,55 -225,1 -209,21 225,1 -209,8 257,1 241,1 225,1 209,2 -209,6 257,1 241,1
225,1 209,5 -209,3 273,1 257,1 241,1 225,2 209,7 289,1 273,1 257,1 241,2 225,2 209,9 257,2 241,1
225,2 209,12 241,2 225,2 209,14 241,1 225,3 209,15 241,1 225,2 209,17 225,3 209,18 225,2 209,20
225,2 209,21 225,2 209,22 225,2 209,23 225,2 209,24 225,2 209,25 225,2 209,26 225,2 209,27 225,2
209,28 225,2 209,29 225,2 209,30 241,1 225,1 209,29 241,1 225,1 209,28 241,1 225,1 209,26 241,1
225,1 209,25 241,1 225,1 209,24 241,1 225,2 209,22 -209,3 -225,1 -209,51 -225,1 -209,20 257,1
225,1 -209,8 257,1 241,1 225,1 209,2 -209,5 273,1 257,1 241,1 225,1 209,5 -209,2 289,1 273,1
257,1 241,1 225,2 209,7 273,2 257,1 241,2 225,2 209,9 257,1 241,2 225,3 209,11 241,2 225,3
209,13 241,1 225,3 209,15 241,1 225,2 209,17 225,3 209,18 225,3 209,19 225,2 209,21 225,2 209,22
225,2 209,23 225,2 209,24 225,2 209,25 225,2 209,26 225,2 209,27 225,2 209,28 225,2 209,29 225,2
209,30 241,1 225,1 209,30 241,1 225,1 209,29 241,1 225,1 209,27 241,1 225,1 209,26 241,1 225,2
209,24 -209,3 -225,1 -209,51 -241,1 -209,10 -225,1 -209,9 257,1 241,1 -209,7 273,1 257,1 241,1
225,1 209,2 -209,5 273,1 257,1 241,1 225,2 209,4 -209,2 273,1 257,2 241,1 225,2 209,7 273,1
257,2 241,2 225,2 209,9 257,1 241,3 225,2 209,11 241,2 225,3 209,13 241,2 225,2 209,15 241,1
225,2 209,17 225,3 209,18 225,3 209,19 225,3 209,20 225,2 209,22 225,2 209,23 225,2 209,24 225,2
209,25 225,2 209,26 225,2 209,27 225,2 209,28 225,2 209,29 241,1 225,1 209,30 241,1 225,1 209,31
241,1 225,1 209,29 241,1 225,1 209,28 241,1 225,2 209,26 -209,3 -241,1 -209,2 -225,1 -209,38
-225,1 -209,9 -241,1 -209,10 -225,1 -209,8 273,1 257,1 241,1 -209,7 273,1 257,1 241,1 225,1
209,2 -209,4 273,1 257,2 241,1 225,2 209,4 289,2 273,1 257,2 241,2 225,1 209,7 257,3 241,2 225,2
209,9 257,1 241,3 225,2 209,11 241,3 225,2 209,13 241,2 225,2 209,15 241,1 225,3 209,16 225,3
209,18 225,3 209,19 225,3 209,20 225,3 209,21 225,2 209,23 225,2 209,24 225,2 209,25 225,2
209,26 225,2 209,27 225,2 209,28 225,2 209,29 241,1 225,1 209,30 241,1 225,1 209,31 241,1 225,2
209,29 241,1 225,2 209,28 -209,3 -241,1 -209,2 -225,1 -209,38 -225,1 -209,9 -241,1 -209,10
-225,1 -209,8 273,1 257,1 241,1 -209,6 289,1 273,1 257,1 241,1 225,1 209,2 -209,3 289,1 273,1
257,2 241,1 225,2 209,4 289,1 273,2 257,2 241,2 225,2 209,6 257,3 241,2 225,2 209,9 257,1 241,3
225,2 209,11 241,3 225,2 209,13 241,2 225,3 209,14 241,1 225,3 209,16 225,3 209,18 225,3 209,19
225,3 209,20 225,3 209,21 225,3 209,22 225,3 209,23 225,2 209,25 225,2 209,26 225,2 209,27 225,2
209,28 241,1 225,2 209,28 241,1 225,2 209,29 241,1 225,2 209,30 241,1 225,2 209,30 -209,3 -241,1
-209,2 -225,1 -209,38 -241,1 -209,9 -241,1 -209,10 -225,2 -209,6 289,1 273,1 257,1 241,1 -225,1
-209,4 305,1 273,1 257,2 241,1 225,2 209,1 -209,2 289,1 273,2 257,2 241,1 225,2 209,4 273,3
257,2 241,2 225,2 209,6 257,3 241,2 225,3 209,8 257,1 241,3 225,2 209,11 241,3 225,3 209,12
241,2 225,3 209,14 241,1 225,3 209,16 241,1 225,3 209,17 225,3 209,19 225,3 209,20 225,3 209,21
225,3 209,22 225,3 209,23 225,3 209,24 225,3 209,25 225,3 209,26 241,1 225,2 209,27 241,1 225,2
209,28 241,1 225,2 209,29 241,1 225,2 209,30 -209,3 -257,1 -209,2 -241,1 -225,1 -209,2 -225,1
-209,34 -241,1 -209,9 -257,1 -225,1 -209,9 -241,1 -225,1 -209,6 289,1 273,1 257,1 241,1 -225,2
-209,3 289,1 273,1 257,2 241,1 225,2 209,1 305,2 289,1 273,2 257,2 241,2 225,1 209,4 273,3 257,2
241,2 225,2 209,6 257,3 241,3 225,2 209,8 257,1 241,3 225,3 209,10 241,3 225,3 209,12 241,2
225,3 209,14 241,2 225,3 209,15 241,1 225,3 209,17 241,1 225,3 209,18 241,1 225,2 209,20 225,3
209,21 225,3 209,22 225,3 209,23 241,1 225,2 209,24 225,3 209,25 241,1 225,2 209,26 241,1 225,2
209,27 241,1 225,2 209,28 241,1 225,2 209,29 -209,1 -225,1 -209,1 -257,1 -209,2 -241,1 -225,1
-209,2 -225,2 -209,33 -257,1 -209,9 -257,1 -225,1 -209,8 305,1 -241,1 -225,1 -209,5 305,1 289,1
273,1 257,1 241,1 -225,2 -209,2 305,1 289,1 273,1 257,2 241,2 225,1 209,1 305,1 289,2 273,2
257,2 241,2 225,2 209,3 273,3 257,2 241,2 225,3 209,5 257,3 241,3 225,2 209,8 257,2 241,3 225,2
209,10 241,4 225,2 209,12 241,3 225,2 209,14 241,2 225,3 209,15 241,1 225,3 209,17 241,1 225,3
209,18 241,1 225,3 209,19 241,1 225,3 209,20 241,1 225,2 209,22 241,1 225,2 209,23 241,1 225,2
209,24 241,1 225,2 209,25 241,1 225,2 209,26 241,1 225,2 209,27 241,1 225,2 209,28 -209,1 -225,2
-273,1 -225,1 -209,1 -241,1 -225,1 -209,2 -225,3 -209,2 -225,1 -209,29 -257,1 -209,9 -257,1
-225,1 -209,8 289,1 -241,2 -209,5 305,1 273,2 257,1 241,1 -225,3 305,1 289,2 273,1 257,2 241,2
225,2 289,3 273,2 257,2 241,2 225,2 209,3 273,3 257,2 241,3 225,2 209,5 257,3 241,3 225,3 209,7
257,2 241,3 225,3 209,9 241,4 225,3 209,11 241,3 225,3 209,13 241,2 225,3 209,15 241,2 225,3
209,16 241,2 225,2 209,18 241,1 225,3 209,19 241,1 225,3 209,20 241,1 225,3 209,21 241,1 225,3
209,22 241,1 225,3 209,23 241,1 225,2 209,25 241,1 225,2 209,26 241,1 225,2 209,27 241,1 225,2
209,28 -209,1 -241,1 -225,1 -273,1 -225,1 -209,1 -257,1 -241,1 -209,2 -241,1 -225,3 -209,1
-225,4 -209,26 -257,1 -209,9 -257,1 -241,1 -209,8 289,1 -257,1 -241,1 -225,1 -209,3 321,1 289,1
273,2 257,1 241,1 -241,2 321,1 305,1 289,2 273,2 257,1 241,2 225,2 289,3 273,2 257,2 241,3 225,2
209,2 273,3 257,3 241,2 225,2 209,5 257,4 241,3 225,2 209,7 257,2 241,3 225,3 209,9 257,1 241,3
225,3 209,11 241,3 225,3 209,13 241,3 225,3 209,14 241,2 225,3 209,16 241,2 225,3 209,17 241,2
225,2 209,19 241,2 225,2 209,20 241,2 225,2 209,21 241,1 225,3 209,22 241,1 225,3 209,23 241,1
225,3 209,24 241,2 225,2 209,25 241,2 225,2 209,26 -209,1 -241,1 -225,1 -273,1 -241,1 -209,1
-257,1 -241,1 -225,1 -209,1 -241,2 -225,2 -209,1 -225,4 -209,2 -225,2 -209,22 -273,1 -209,9
-273,1 -241,1 -209,7 305,1 289,1 -257,1 -241,1 -225,1 -209,3 305,1 289,1 273,2 257,2 337,1 321,1
305,2 289,2 273,2 257,2 241,2 225,1 289,3 273,2 257,3 241,2 225,2 209,2 273,3 257,3 241,3 225,2
209,4 257,4 241,3 225,3 209,6 257,3 241,3 225,3 209,8 257,1 241,4 225,3 209,10 241,4 225,3
209,12 241,3 225,3 209,14 241,3 225,3 209,15 241,2 225,3 209,17 241,2 225,3 209,18 241,2 225,3
209,19 241,2 225,2 209,21 241,2 225,2 209,22 241,2 225,2 209,23 241,2 225,2 209,24 241,2 225,2
209,25 241,2 225,2 209,26 -225,1 -257,1 -241,1 -289,1 -241,1 -225,1 -257,1 -241,1 -225,1 -209,1
-241,2 -225,2 -209,1 -241,1 -225,3 -209,2 -225,4 -209,4 -225,1 -209,15 -273,1 -209,9 -273,1
-241,1 -209,7 305,1 289,1 -257,2 -225,1 -209,2 321,1 305,1 289,2 273,1 257,2 321,2 305,2 289,2
273,2 257,2 241,2 225,1 289,3 273,3 257,2 241,3 225,1 209,2 273,3 257,3 241,3 225,2 209,4 273,1
257,4 241,3 225,2 209,6 257,3 241,3 225,3 209,8 257,2 241,3 225,3 209,10 257,1 241,3 225,3
209,12 241,4 225,3 209,13 241,3 225,3 209,15 241,3 225,3 209,16 241,3 225,2 209,18 241,2 225,3
209,19 241,2 225,3 209,20 241,2 225,3 209,21 241,2 225,3 209,22 241,2 225,3 209,23 241,2 225,2
209,25 -225,1 -257,1 -241,1 -289,1 -241,1 -225,1 -273,1 -257,1 -225,1 -209,1 -257,1 -241,2
-225,1 -209,1 -241,3 -225,2 -209,1 -225,5 -209,2 -225,4 -209,4 -225,2 -209,7 -273,1 -209,9
-273,1 -257,1 -209,6 337,1 305,1 289,1 -257,2 -241,1 -209,1 337,1 321,1 305,1 289,2 273,1 257,2
321,2 305,2 289,2 273,2 257,2 241,2 225,1 289,3 273,3 257,3 241,2 225,2 209,1 273,4 257,3 241,3
225,2 209,3 273,2 257,3 241,3 225,3 209,5 257,4 241,3 225,3 209,7 257,2 241,4 225,3 209,9 257,1
241,4 225,3 209,11 241,4 225,3 209,13 241,4 225,3 209,14 241,3 225,3 209,16 241,3 225,3 209,17
241,3 225,2 209,19 241,3 225,2 209,20 241,3 225,2 209,21 241,3 225,2 209,22 241,2 225,3 209,23
241,2 225,3 209,24 -225,1 -273,1 -241,1 -305,1 -257,1 -241,1 -273,1 -257,1 -241,1 -225,1 -257,2
-241,2 -209,1 -241,4 -225,1 -209,1 -241,2 -225,3 -209,2 -225,5 -209,3 -225,4 -209,5 -289,1
-225,1 -209,8 -273,1 -257,1 -209,6 321,1 305,1 289,1 -273,1 -257,1 -241,1 -209,1 321,2 305,1
289,2 273,2 257,1 321,2 305,2 289,2 273,3 257,2 241,2 289,4 273,2 257,3 241,3 225,2 273,4 257,3
241,3 225,2 209,3 273,2 257,4 241,3 225,2 209,5 257,4 241,4 225,2 209,7 257,3 241,3 225,3 209,9
257,2 241,4 225,2 209,11 257,1 241,4 225,3 209,12 241,4 225,3 209,14 241,4 225,3 209,15 241,3
225,3 209,17 241,3 225,3 209,18 241,3 225,3 209,19 241,3 225,3 209,20 241,3 225,2 209,22 241,3
225,2 209,23 -241,1 -273,1 -257,1 -305,1 -257,1 -241,1 -273,2 -241,1 -225,1 -257,2 -241,2 -209,1
-257,1 -241,3 -225,1 -209,1 -241,4 -225,2 -209,1 -225,6 -209,2 -225,5 -209,4 -289,1 -225,3
-209,6 -289,1 -273,1 -225,1 -209,5 321,1 305,1 289,1 -273,1 -257,1 -241,1 337,1 321,2 305,1
289,2 273,2 257,1 321,2 305,2 289,3 273,2 257,2 241,2 289,4 273,3 257,3 241,2 225,2 289,1 273,4
257,3 241,3 225,2 209,2 273,3 257,3 241,3 225,3 209,4 273,1 257,4 241,3 225,3 209,6 257,4 241,3
225,3 209,8 257,3 241,3 225,3 209,10 257,2 241,3 225,3 209,12 257,1 241,4 225,3 209,13 257,1
241,3 225,3 209,15 241,4 225,3 209,16 241,4 225,2 209,18 241,4 225,2 209,19 241,3 225,3 209,20
241,3 225,3 209,21 241,3 225,3 209,22 -241,1 -273,1 -257,1 -305,1 -257,1 -241,1 -289,1 -273,1
-241,1 -225,1 -273,1 -257,2 -241,1 -225,1 -257,2 -241,3 -209,1 -241,4 -225,2 -209,1 -241,3
-225,3 -209,2 -225,6 -209,3 -289,1 -225,4 -209,5 -289,1 -273,1 -225,2 -209,3 337,1 321,1 305,1
289,1 -273,2 337,2 321,2 305,2 289,2 273,2 321,2 305,2 289,3 273,3 257,2 241,1 289,4 273,3 257,3
241,2 225,2 289,2 273,3 257,4 241,2 225,2 209,2 273,3 257,4 241,3 225,2 209,4 273,2 257,4 241,3
225,2 209,6 257,4 241,4 225,2 209,8 257,3 241,4 225,2 209,10 257,2 241,4 225,3 209,11 257,2
241,3 225,3 209,13 257,1 241,4 225,3 209,14 257,1 241,4 225,2 209,16 257,1 241,3 225,3 209,17
257,1 241,3 225,3 209,18 257,1 241,3 225,2 209,20 257,1 241,3 225,2 209,21 -257,1 -289,1 -273,1
-321,1 -273,1 -257,1 -289,1 -273,1 -257,1 -241,1 -273,2 -257,2 -225,1 -257,4 -241,1 -209,1
-257,1 -241,4 -225,1 -209,1 -241,4 -225,3 -209,1 -241,3 -225,3 -209,3 -305,1 -225,5 -209,4
-289,1 -273,1 -225,3 -209,2 337,1 321,1 305,2 -289,1 353,1 337,2 321,2 305,2 289,2 273,2 321,2
305,3 289,3 273,2 257,2 241,1 305,2 289,3 273,3 257,3 241,2 225,1 289,2 273,4 257,3 241,3 225,2
209,1 273,4 257,4 241,3 225,2 209,3 273,2 257,4 241,3 225,3 209,5 273,1 257,4 241,3 225,3 209,7
257,4 241,3 225,3 209,9 257,3 241,4 225,2 209,11 257,2 241,4 225,3 209,12 257,2 241,4 225,2
209,14 257,2 241,3 225,3 209,15 257,1 241,4 225,2 209,17 257,1 241,4 225,2 209,18 257,1 241,3
225,3 209,19 257,1 241,3 225,3 209,20 -257,1 -289,1 -273,1 -321,1 -273,1 -257,1 -289,2 -257,1
-241,1 -273,2 -257,2 -225,1 -257,4 -241,1 -225,1 -257,4 -241,1 -225,1 -209,1 -241,5 -225,2
-209,1 -241,4 -225,3 -209,2 -305,1 -241,2 -225,4 -209,3 -305,1 -289,1 -225,4 353,1 337,1 321,1
305,2 353,2 337,2 321,2 305,2 289,2 273,2 321,2 305,3 289,3 273,3 257,2 305,2 289,4 273,3 257,2
241,3 289,3 273,4 257,3 241,2 225,3 273,5 257,3 241,3 225,2 209,3 273,3 257,4 241,3 225,2 209,5
273,2 257,4 241,3 225,3 209,6 257,5 241,3 225,3 209,8 257,4 241,3 225,3 209,10 257,3 241,4 225,2
209,12 257,3 241,3 225,3 209,13 257,2 241,4 225,2 209,15 257,2 241,3 225,3 209,16 257,2 241,3
225,3 209,17 257,2 241,3 225,2 209,19 257,2 241,3 225,2 209,20 -273,1 -305,1 -273,1 -321,1
-289,1 -257,1 -305,1 -289,1 -257,1 -241,1 -289,1 -273,2 -257,1 -241,1 -273,2 -257,2 -241,1
-225,1 -257,4 -241,2 -209,1 -257,2 -241,4 -225,1 -209,1 -241,5 -225,2 -209,2 -305,1 -241,3
-225,3 -209,3 -305,1 -289,1 -241,1 -225,3 353,1 337,1 321,1 305,2 353,1 337,3 321,2 305,3 289,2
273,1 321,2 305,4 289,3 273,2 257,2 305,3 289,3 273,3 257,3 241,2 289,4 273,3 257,3 241,3 225,2
289,1 273,5 257,3 241,3 225,2 209,2 273,4 257,4 241,3 225,2 209,4 273,2 257,4 241,4 225,2 209,6
273,1 257,4 241,4 225,2 209,8 257,5 241,3 225,3 209,9 257,4 241,3 225,3 209,11 257,3 241,4 225,2
209,13 257,3 241,3 225,3 209,14 257,3 241,3 225,3 209,15 257,2 241,4 225,2 209,17 257,2 241,3
225,3 209,18 -273,1 -305,1 -289,1 -337,1 -289,1 -273,1 -305,1 -289,1 -273,1 -257,1 -289,2 -273,2
-241,1 -273,4 -257,1 -225,1 -257,5 -241,1 -225,1 -257,4 -241,2 -225,1 -209,1 -257,2 -241,4
-225,2 -209,1 -321,1 -241,4 -225,3 -209,1 369,1 -305,1 -289,1 -241,2 -225,1 369,1 353,1 337,1
321,2 305,1 353,1 337,3 321,3 305,2 289,2 273,1 321,3 305,3 289,3 273,3 257,1 305,3 289,4 273,3
257,2 241,2 289,4 273,4 257,3 241,3 225,1 289,2 273,4 257,4 241,2 225,3 209,1 273,5 257,3 241,3
225,3 209,3 273,3 257,4 241,3 225,3 209,5 273,2 257,4 241,3 225,3 209,7 273,1 257,4 241,4 225,2
209,9 257,5 241,3 225,2 209,11 257,4 241,3 225,3 209,12 257,4 241,3 225,2 209,14 257,3 241,4
225,2 209,15 257,3 241,3 225,3 209,16 257,3 241,3 225,2 209,18 -289,1 -321,1 -289,1 -337,1
-289,1 -273,1 -305,2 -273,1 -257,1 -289,2 -273,2 -241,1 -273,4 -257,1 -241,1 -273,2 -257,3
-241,1 -225,1 -257,5 -241,2 -209,1 -257,4 -241,3 -225,1 -209,1 -321,1 -257,1 -241,4 -225,2
-209,1 369,1 -305,1 -289,1 -241,3 353,2 337,1 321,2 305,1 353,1 337,3 321,3 305,2 289,3 321,3
305,4 289,3 273,2 257,1 305,4 289,3 273,3 257,3 241,1 289,5 273,4 257,3 241,3 289,3 273,4 257,3
241,3 225,3 289,1 273,4 257,4 241,3 225,3 209,2 273,4 257,4 241,3 225,3 209,4 273,3 257,4 241,3
225,3 209,6 273,2 257,4 241,3 225,3 209,8 273,1 257,4 241,4 225,2 209,10 257,5 241,3 225,3
209,11 257,4 241,3 225,3 209,13 257,4 241,3 225,3 209,14 257,4 241,3 225,2 209,16 257,3 241,3
225,3 209,17 -289,1 -321,1 -289,1 -353,1 -305,1 -273,1 -321,1 -305,1 -273,1 -257,1 -305,1 -289,2
-273,1 -257,1 -289,1 -273,3 -257,1 -241,1 -273,4 -257,2 -225,1 -273,1 -257,5 -241,1 -225,1
-257,5 -241,2 -225,1 -209,1 -321,1 -257,3 -241,3 -225,2 353,1 -321,1 -305,1 -241,2 369,1 353,2
337,1 321,2 305,1 353,1 337,4 321,2 305,3 289,2 321,4 305,3 289,3 273,3 305,5 289,3 273,3 257,3
305,2 289,4 273,3 257,3 241,3 289,4 273,4 257,3 241,3 225,2 289,2 273,4 257,4 241,3 225,2 209,2
273,5 257,4 241,3 225,2 209,4 273,4 257,4 241,3 225,2 209,6 273,3 257,4 241,3 225,2 209,8 273,2
257,4 241,3 225,3 209,9 273,1 257,4 241,4 225,2 209,11 273,1 257,4 241,3 225,3 209,12 257,5
241,3 225,2 209,14 257,4 241,3 225,3 209,15 257,4 241,3 225,3 209,16 -289,1 -337,1 -305,1 -353,1
-305,1 -289,1 -321,1 -305,1 -289,1 -273,1 -305,1 -289,2 -273,1 -257,1 -289,3 -273,2 -241,1
-273,5 -257,1 -241,1 -273,4 -257,2 -241,1 -225,1 -273,1 -257,5 -241,2 -209,1 -337,1 -257,4
-241,3 385,1 353,1 -321,1 -305,1 -257,1 385,1 369,1 353,2 337,2 321,2 353,2 337,3 321,3 305,2
289,2 321,5 305,3 289,3 273,2 305,5 289,4 273,3 257,2 305,3 289,4 273,3 257,3 241,2 289,5 273,3
257,4 241,3 225,1 289,3 273,4 257,3 241,3 225,3 209,1 289,1 273,5 257,3 241,3 225,3 209,3 273,4
257,4 241,3 225,3 209,5 273,3 257,4 241,4 225,2 209,7 273,3 257,4 241,3 225,2 209,9 273,2 257,4
241,3 225,3 209,10 273,2 257,4 241,3 225,2 209,12 273,1 257,4 241,3 225,3 209,13 273,1 257,4
241,3 225,2 209,15 -305,1 -337,1 -305,1 -353,1 -305,1 -289,1 -321,2 -289,1 -273,1 -305,2 -289,2
-257,1 -289,4 -273,1 -241,1 -289,2 -273,3 -257,1 -241,1 -273,4 -257,2 -241,1 -225,1 -273,3
-257,3 -241,2 -225,1 -337,1 -257,5 -241,2 385,1 353,1 -321,1 -305,1 -257,1 385,1 369,1 353,2
337,2 321,2 353,2 337,4 321,2 305,3 289,1 321,5 305,4 289,2 273,2 321,2 305,4 289,3 273,3 257,2
305,3 289,4 273,4 257,3 241,1 289,5 273,4 257,3 241,3 225,1 289,4 273,4 257,3 241,3 225,2 209,1
289,2 273,4 257,4 241,3 225,3 209,2 273,5 257,4 241,3 225,3 209,4 273,4 257,4 241,3 225,3 209,6
273,4 257,3 241,3 225,3 209,8 273,3 257,4 241,3 225,3 209,9 273,2 257,4 241,3 225,3 209,11 273,2
257,4 241,3 225,2 209,13 273,2 257,4 241,3 225,2 209,14 -305,1 -353,1 -305,1 -369,1 -321,1
-289,1 -337,1 -321,1 -289,1 -273,1 -305,3 -289,1 -257,1 -305,1 -289,3 -273,1 -257,1 -289,4
-273,1 -257,1 -241,1 -273,5 -257,2 -241,1 -273,4 -257,3 -241,1 -225,1 -353,1 -273,2 -257,3
-241,2 369,1 353,1 -337,1 -321,1 385,1 369,2 353,2 337,2 321,2 353,3 337,3 321,3 305,2 289,1
337,2 321,4 305,3 289,3 273,1 321,3 305,4 289,3 273,3 257,1 305,4 289,4 273,4 257,3 305,2 289,4
273,4 257,3 241,3 289,5 273,4 257,3 241,3 225,2 289,3 273,4 257,4 241,3 225,2 209,2 289,2 273,4
257,4 241,3 225,2 209,4 273,5 257,4 241,3 225,3 209,5 273,4 257,4 241,3 225,3 209,7 273,4 257,4
241,3 225,2 209,9 273,3 257,4 241,3 225,3 209,10 273,3 257,4 241,3 225,2 209,12 273,2 257,4
241,3 225,3 209,13 -321,1 -353,1 -321,1 -369,1 -321,1 -305,1 -337,1 -321,1 -305,1 -289,1 -321,1
-305,2 -289,1 -273,1 -305,2 -289,2 -273,1 -257,1 -289,4 -273,2 -241,1 -289,3 -273,3 -257,1
-241,1 -273,5 -257,2 -241,1 -225,1 -353,1 -273,3 -257,3 401,1 369,2 401,2 385,1 369,3 353,2
337,2 321,1 353,3 337,4 321,2 305,3 337,3 321,4 305,3 289,3 321,4 305,4 289,3 273,3 305,5 289,4
273,3 257,3 305,3 289,4 273,4 257,3 241,2 289,6 273,3 257,4 241,3 225,1 289,4 273,4 257,4 241,3
225,2 209,1 289,3 273,4 257,4 241,3 225,2 209,3 289,1 273,5 257,4 241,3 225,2 209,5 273,5 257,4
241,3 225,3 209,6 273,4 257,4 241,3 225,3 209,8 273,4 257,4 241,3 225,2 209,10 273,4 257,3 241,3
225,3 209,11 273,3 257,4 241,3 225,2 209,13 -321,1 -369,1 -321,1 -385,1 -321,1 -305,1 -337,1
-321,1 -305,1 -289,1 -321,2 -305,2 -273,1 -305,4 -289,1 -257,1 -305,1 -289,4 -273,1 -257,1
-289,4 -273,2 -257,1 -241,1 -289,2 -273,4 -257,2 -241,1 -353,1 -273,4 -257,2 401,1 369,2 401,1
385,3 369,2 353,2 337,2 321,1 353,4 337,3 321,3 305,2 337,3 321,4 305,4 289,2 321,4 305,4 289,4
273,2 321,1 305,5 289,4 273,3 257,2 305,4 289,4 273,4 257,3 241,1 305,2 289,4 273,4 257,3 241,3
225,1 289,5 273,4 257,3 241,3 225,2 209,1 289,4 273,4 257,3 241,3 225,3 209,2 289,2 273,5 257,3
241,4 225,2 209,4 289,2 273,4 257,4 241,2 225,3 209,6 289,1 273,4 257,4 241,3 225,3 209,7 273,5
257,3 241,3 225,3 209,9 273,4 257,4 241,3 225,2 209,11 273,4 257,4 241,2 225,3 209,12 -337,1
-385,1 -337,1 -385,1 -337,1 -305,1 -353,1 -337,1 -321,1 -289,1 -321,3 -305,1 -273,1 -321,1
-305,3 -289,1 -273,1 -305,3 -289,2 -273,1 -257,1 -289,5 -273,2 -241,1 -289,4 -273,3 -257,1
-241,1 -353,1 -289,1 -273,4 -257,1 401,1 385,1 369,1 385,4 369,2 353,2 337,3 353,4 337,4 321,3
305,1 337,4 321,4 305,3 289,2 321,5 305,4 289,3 273,2 321,2 305,5 289,4 273,3 257,1 305,5 289,4
273,3 257,4 305,3 289,4 273,4 257,3 241,3 305,1 289,5 273,4 257,3 241,3 225,2 289,5 273,4 257,3
241,3 225,2 209,2 289,3 273,5 257,3 241,3 225,3 209,3 289,2 273,5 257,3 241,3 225,3 209,5 289,2
273,4 257,4 241,3 225,2 209,7 289,1 273,5 257,3 241,3 225,3 209,8 273,5 257,4 241,2 225,3 209,10
273,5 257,3 241,3 225,3 209,11 -337,1 -385,1 -337,1 -385,1 -337,1 -321,1 -353,1 -337,1 -321,1
-305,1 -337,1 -321,2 -305,1 -289,1 -321,2 -305,2 -289,1 -273,1 -305,4 -289,2 -257,1 -305,2
-289,4 -273,1 -257,1 -289,5 -273,2 -257,1 -241,1 -369,1 -289,3 -273,2 417,1 401,1 385,1 369,1
385,4 369,3 353,2 337,2 353,5 337,4 321,2 305,1 337,5 321,4 305,3 289,1 337,1 321,5 305,4 289,3
273,1 321,3 305,5 289,3 273,4 305,6 289,4 273,3 257,3 305,4 289,4 273,4 257,3 241,2 305,2 289,5
273,4 257,3 241,3 225,1 289,5 273,4 257,4 241,3 225,2 209,1 289,4 273,5 257,3 241,3 225,2 209,3
289,3 273,5 257,3 241,3 225,2 209,5 289,3 273,4 257,3 241,3 225,3 209,6 289,2 273,4 257,4 241,3
225,2 209,8 289,2 273,4 257,3 241,3 225,3 209,9 289,1 273,5 257,3 241,3 225,2 209,11 -353,1
-385,1 -337,1 -385,1 -337,1 -321,1 -353,1 -337,1 -321,1 -305,1 -337,2 -321,2 -289,1 -321,3
-305,2 -273,1 -305,5 -289,1 -273,1 -305,3 -289,3 -273,1 -257,1 -305,1 -289,5 -273,2 -241,1
-369,1 -289,3 -273,2 417,1 401,1 385,1 369,1 385,4 369,3 353,2 337,2 369,2 353,4 337,3 321,3
353,1 337,5 321,4 305,3 337,2 321,5 305,4 289,3 321,4 305,5 289,3 273,3 321,2 305,5 289,4 273,3
257,2 305,5 289,4 273,4 257,3 241,1 305,3 289,5 273,3 257,4 241,2 225,1 305,1 289,5 273,4 257,4
241,2 225,3 289,5 273,4 257,4 241,3 225,2 209,2 289,4 273,4 257,4 241,3 225,2 209,4 289,4 273,4
257,3 241,3 225,2 209,6 289,3 273,4 257,4 241,2 225,3 209,7 289,2 273,5 257,3 241,3 225,2 209,9
289,2 273,4 257,4 241,2 225,3 209,10 -353,1 -401,1 -353,1 -401,1 -353,1 -321,1 -369,1 -353,1
-321,1 -305,1 -337,3 -321,1 -289,1 -321,4 -305,1 -289,1 -321,2 -305,3 -289,1 -273,1 -305,4
-289,2 -273,1 -257,1 -305,3 -289,3 -273,2 -257,1 -369,1 -289,4 433,1 401,2 385,1 369,1 401,2
385,3 369,2 353,3 337,1 369,3 353,4 337,3 321,2 353,2 337,5 321,3 305,3 337,3 321,5 305,3 289,3
321,5 305,4 289,4 273,2 321,3 305,5 289,3 273,4 257,1 305,6 289,4 273,3 257,4 305,4 289,4 273,4
257,4 241,2 305,3 289,4 273,4 257,4 241,2 225,2 305,1 289,5 273,4 257,4 241,2 225,2 209,2 289,5
273,4 257,4 241,2 225,3 209,3 289,4 273,5 257,3 241,3 225,2 209,5 289,4 273,4 257,3 241,3 225,3
209,6 289,3 273,4 257,4 241,3 225,2 209,8 289,3 273,4 257,3 241,3 225,2 209,10 -369,1 -401,1
-353,1 -401,1 -353,1 -337,1 -369,1 -353,1 -337,1 -305,1 -353,1 -337,2 -321,1 -305,1 -337,2
-321,2 -305,1 -289,1 -321,4 -305,1 -289,1 -273,1 -305,5 -289,2 -273,1 -305,4 -289,3 -273,1
-257,1 -385,1 -305,1 -289,3 417,1 401,2 385,1 369,1 401,2 385,3 369,3 353,2 337,1 369,3 353,4
337,3 321,2 353,3 337,5 321,3 305,2 337,5 321,4 305,3 289,2 337,1 321,5 305,4 289,4 273,1 321,4
305,5 289,3 273,4 321,2 305,5 289,4 273,4 257,2 305,5 289,4 273,4 257,3 241,2 305,4 289,4 273,4
257,3 241,3 225,1 305,2 289,5 273,4 257,3 241,3 225,2 209,1 305,1 289,5 273,4 257,4 241,2 225,2
209,3 289,5 273,4 257,4 241,2 225,3 209,4 289,5 273,4 257,3 241,3 225,2 209,6 289,4 273,4 257,3
241,3 225,3 209,7 289,4 273,4 257,3 241,3 225,2 209,9 -369,1 -417,1 -353,1 -401,1 -353,1 -337,1
-369,1 -353,1 -337,1 -321,1 -353,2 -337,1 -321,1 -305,1 -337,3 -321,2 -289,1 -321,4 -305,2
-289,1 -321,3 -305,3 -289,1 -273,1 -305,5 -289,2 -273,1 -257,1 -385,1 -305,3 449,1 417,1 401,2
385,2 401,2 385,4 369,3 353,2 369,4 353,4 337,3 321,1 353,4 337,4 321,4 305,1 337,6 321,4 305,3
289,1 337,2 321,5 305,4 289,4 321,5 305,4 289,4 273,3 321,3 305,5 289,4 273,3 257,2 305,6 289,4
273,4 257,3 241,1 305,5 289,4 273,4 257,3 241,2 225,1 305,3 289,5 273,4 257,3 241,3 225,2 305,2
289,5 273,4 257,3 241,3 225,2 209,2 305,1 289,5 273,4 257,4 241,2 225,2 209,4 305,1 289,5 273,4
257,3 241,2 225,3 209,5 289,5 273,4 257,3 241,3 225,2 209,7 289,5 273,3 257,4 241,2 225,3 209,8
-385,1 -417,1 -369,1 -401,1 -369,1 -337,1 -385,1 -369,1 -337,1 -321,1 -353,2 -337,2 -305,1
-337,4 -321,1 -305,1 -337,2 -321,3 -305,1 -289,1 -321,4 -305,2 -289,1 -273,1 -321,2 -305,4
-289,2 -273,1 -385,1 -305,3 433,1 417,2 401,1 385,2 401,3 385,3 369,3 353,2 369,5 353,4 337,3
353,5 337,4 321,4 353,1 337,6 321,3 305,4 337,4 321,4 305,4 289,3 321,6 305,4 289,4 273,2 321,4
305,5 289,4 273,3 257,1 321,2 305,5 289,4 273,4 257,3 305,6 289,4 273,4 257,3 241,2 305,5 289,4
273,4 257,3 241,2 225,2 305,3 289,5 273,4 257,3 241,3 225,2 209,1 305,3 289,4 273,4 257,3 241,3
225,2 209,3 305,2 289,5 273,3 257,4 241,2 225,2 209,5 305,1 289,5 273,4 257,3 241,3 225,2 209,6
305,1 289,4 273,4 257,4 241,2 225,2 209,8 -385,1 -417,1 -369,1 -417,1 -369,1 -353,1 -385,1
-369,1 -353,1 -321,1 -369,1 -353,2 -337,1 -321,1 -353,1 -337,3 -321,1 -305,1 -337,3 -321,2
-305,1 -289,1 -321,5 -305,2 -289,1 -321,4 -305,3 -289,1 -273,1 -385,1 -321,1 -305,1 449,1 433,1
417,2 401,2 385,1 401,4 385,3 369,3 353,1 385,1 369,5 353,3 337,3 369,1 353,5 337,4 321,3 353,3
337,5 321,3 305,3 337,5 321,4 305,4 289,2 337,2 321,5 305,4 289,4 273,1 321,5 305,5 289,3 273,4
321,3 305,5 289,4 273,4 257,2 321,2 305,5 289,4 273,4 257,2 241,2 305,6 289,4 273,4 257,3 241,2
225,1 305,4 289,5 273,4 257,3 241,2 225,2 209,1 305,4 289,4 273,4 257,3 241,3 225,2 209,2 305,3
289,4 273,4 257,3 241,3 225,2 209,4 305,2 289,5 273,4 257,3 241,2 225,3 209,5 305,2 289,4 273,4
257,3 241,3 225,2 209,7 -401,1 -433,1 -369,1 -417,1 -385,1 -353,1 -385,1 -369,1 -353,1 -337,1
-369,2 -353,1 -337,1 -321,1 -353,2 -337,2 -321,1 -305,1 -337,4 -321,2 -289,1 -337,2 -321,3
-305,2 -289,1 -321,4 -305,3 -289,1 -273,1 -401,1 -321,2 449,1 433,1 417,2 401,2 385,1 401,4
385,4 369,2 353,1 385,3 369,4 353,3 337,2 369,2 353,5 337,4 321,2 353,4 337,4 321,4 305,2 337,6
321,4 305,4 289,1 337,3 321,5 305,4 289,4 321,6 305,5 289,4 273,2 321,4 305,5 289,4 273,3 257,2
321,3 305,5 289,4 273,3 257,3 241,1 321,1 305,6 289,4 273,4 257,2 241,3 305,5 289,5 273,4 257,2
241,3 225,2 305,5 289,4 273,4 257,3 241,2 225,2 209,2 305,4 289,4 273,4 257,3 241,3 225,2 209,3
305,3 289,5 273,3 257,3 241,3 225,2 209,5 305,3 289,4 273,4 257,3 241,2 225,3 209,6 -401,1
-433,1 -385,1 -417,1 -385,1 -353,1 -385,2 -353,1 -337,1 -369,2 -353,2 -321,1 -353,3 -337,2
-305,1 -353,1 -337,4 -321,1 -305,1 -337,3 -321,3 -305,1 -289,1 -337,1 -321,4 -305,3 465,1 -401,1
-321,1 465,1 449,1 433,2 417,1 401,2 385,1 401,5 385,3 369,3 385,4 369,4 353,3 337,1 369,4 353,4
337,4 321,1 353,5 337,4 321,4 305,1 353,2 337,5 321,4 305,4 337,5 321,4 305,4 289,3 337,2 321,5
305,5 289,3 273,2 321,6 305,4 289,4 273,3 257,1 321,4 305,5 289,4 273,3 257,3 321,3 305,5 289,4
273,3 257,3 241,2 321,1 305,5 289,5 273,3 257,3 241,3 225,1 305,6 289,4 273,4 257,2 241,3 225,2
209,1 305,5 289,4 273,4 257,3 241,2 225,2 209,3 305,4 289,5 273,3 257,3 241,3 225,2 209,4 305,4
289,4 273,4 257,3 241,2 225,2 209,6 -417,1 -433,1 -385,1 -417,1 -385,1 -369,1 -401,1 -385,1
-369,1 -337,1 -385,1 -369,2 -353,1 -321,1 -369,1 -353,3 -337,1 -321,1 -353,2 -337,3 -321,1
-305,1 -337,4 -321,2 -305,1 -289,1 -337,3 -321,3 -305,2 449,1 -401,1 465,1 449,2 433,2 417,2
401,2 417,2 401,4 385,3 369,2 385,5 369,4 353,3 369,5 353,4 337,4 353,6 337,4 321,4 353,3 337,5
321,4 305,3 337,6 321,4 305,4 289,2 337,3 321,5 305,4 289,4 273,1 337,1 321,6 305,4 289,4 273,3
321,5 305,5 289,4 273,3 257,2 321,4 305,5 289,4 273,3 257,3 241,1 321,3 305,4 289,5 273,3 257,3
241,2 225,1 321,2 305,5 289,4 273,3 257,3 241,3 225,2 305,6 289,4 273,4 257,2 241,3 225,2 209,2
305,5 289,4 273,4 257,3 241,2 225,3 209,3 305,5 289,4 273,3 257,3 241,3 225,2 209,5 -417,1
-449,1 -385,1 -433,1 -401,1 -369,1 -401,1 -385,1 -369,1 -353,1 -385,1 -369,2 -353,1 -337,1
-369,2 -353,2 -337,1 -321,1 -353,3 -337,2 -321,1 -305,1 -353,1 -337,4 -321,2 -305,1 -337,4
-321,3 -305,1 449,1 481,1 465,1 449,2 433,2 417,2 401,2 417,3 401,4 385,3 369,1 385,6 369,3
353,3 369,6 353,4 337,3 369,2 353,5 337,4 321,3 353,4 337,5 321,4 305,2 353,1 337,6 321,4 305,4
289,1 337,5 321,4 305,4 289,4 337,3 321,5 305,4 289,4 273,2 321,6 305,5 289,4 273,3 257,1 321,5
305,5 289,4 273,3 257,2 241,1 321,4 305,4 289,4 273,4 257,3 241,2 321,3 305,5 289,4 273,3 257,3
241,2 225,2 321,2 305,5 289,4 273,3 257,3 241,3 225,2 209,1 321,1 305,5 289,4 273,4 257,3 241,2
225,2 209,3 -433,1 -449,1 -401,1 -433,1 -401,1 -369,1 -401,2 -385,1 -353,1 -385,2 -369,2 -337,1
-369,3 -353,2 -321,1 -353,4 -337,2 -321,1 -353,3 -337,3 -321,1 -305,1 -337,5 -321,2 -305,1 449,1
465,2 449,2 433,3 417,2 401,1 417,4 401,3 385,3 369,1 401,2 385,5 369,3 353,2 385,2 369,5 353,4
337,2 369,3 353,5 337,4 321,2 353,6 337,4 321,4 305,1 353,3 337,5 321,4 305,4 337,6 321,4 305,5
289,2 337,4 321,5 305,4 289,4 273,1 337,2 321,5 305,5 289,4 273,3 321,6 305,5 289,4 273,3 257,2
321,5 305,4 289,5 273,3 257,2 241,2 321,4 305,5 289,4 273,3 257,3 241,2 225,1 321,3 305,5 289,4
273,3 257,3 241,2 225,2 209,1 321,2 305,5 289,4 273,4 257,2 241,3 225,2 209,2 -433,1 -465,1
-401,1 -433,1 -401,1 -385,1 -417,1 -401,1 -385,1 -353,1 -385,3 -369,1 -337,1 -385,1 -369,3
-353,1 -337,1 -369,2 -353,3 -337,1 -321,1 -353,4 -337,2 -321,1 -305,1 -353,2 -337,4 -321,1 481,1
465,3 449,3 433,2 417,2 401,1 417,5 401,3 385,3 401,3 385,5 369,3 353,1 385,3 369,5 353,4 337,1
369,5 353,4 337,4 321,1 369,1 353,6 337,4 321,4 353,4 337,5 321,4 305,3 353,1 337,6 321,4 305,5
289,1 337,5 321,5 305,4 289,4 337,3 321,5 305,5 289,3 273,3 337,2 321,5 305,4 289,4 273,3 257,2
321,6 305,4 289,5 273,3 257,2 241,1 321,5 305,5 289,4 273,3 257,2 241,3 321,4 305,5 289,4 273,3
257,3 241,2 225,2 -449,1 -465,1 -417,1 -449,1 -417,1 -385,1 -417,1 -401,1 -385,1 -369,1 -401,1
-385,2 -369,1 -353,1 -385,2 -369,2 -353,1 -337,1 -369,3 -353,2 -337,1 -321,1 -353,5 -337,2
-321,1 -353,3 -337,4 481,1 465,4 449,2 433,2 417,9 401,3 385,2 401,5 385,4 369,3 385,5 369,4
353,4 369,6 353,4 337,4 369,3 353,5 337,4 321,3 353,5 337,5 321,4 305,2 353,3 337,5 321,4 305,4
289,1 337,6 321,5 305,4 289,3 337,5 321,4 305,5 289,3 273,2 337,3 321,5 305,4 289,4 273,3 257,1
337,2 321,5 305,4 289,4 273,3 257,3 321,6 305,5 289,4 273,3 257,2 241,2 321,5 305,5 289,4 273,3
257,2 241,3 225,1 -449,1 -465,1 -417,1 -449,1 -417,1 -385,1 -417,2 -401,1 -369,1 -401,2 -385,1
-369,1 -353,1 -385,3 -369,1 -353,1 -337,1 -369,4 -353,2 -337,1 -369,3 -353,2 -337,2 -321,1
-353,4 -337,3 481,1 465,4 449,3 433,2 417,2 433,2 417,4 401,4 385,1 401,6 385,3 369,3 385,6
369,4 353,3 385,2 369,5 353,4 337,3 369,4 353,5 337,4 321,2 353,7 337,4 321,4 305,1 353,4 337,5
321,4 305,4 353,2 337,6 321,4 305,4 289,2 337,6 321,5 305,4 289,3 273,1 337,4 321,5 305,5 289,3
273,3 337,3 321,5 305,4 289,4 273,3 257,2 337,2 321,5 305,4 289,4 273,3 257,3 241,1 -465,1
-481,1 -417,1 -449,1 -417,1 -401,1 -433,1 -417,1 -401,1 -369,1 -401,3 -385,1 -353,1 -401,1
-385,3 -369,1 -353,1 -385,2 -369,3 -353,1 -337,1 -369,3 -353,3 -337,1 -321,1 -369,1 -353,4
-337,2 481,1 465,4 449,3 433,3 417,1 433,3 417,4 401,3 385,1 417,2 401,5 385,3 369,2 401,2 385,5
369,4 353,2 385,3 369,5 353,4 337,2 369,5 353,5 337,4 321,1 369,2 353,6 337,4 321,4 353,6 337,4
321,5 305,2 353,3 337,6 321,4 305,4 289,1 353,1 337,6 321,5 305,4 289,3 337,6 321,4 305,5 289,3
273,2 337,4 321,5 305,5 289,3 273,3 257,1 337,3 321,5 305,5 289,3 273,3 257,3 -465,1 -481,1
-433,1 -465,1 -433,1 -401,1 -433,1 -417,1 -401,1 -385,1 -417,1 -401,2 -385,1 -369,1 -401,2
-385,2 -369,1 -353,1 -385,3 -369,2 -353,1 -337,1 -369,4 -353,2 -337,1 -321,1 -369,3 -353,3
-337,1 481,1 465,1 481,1 465,3 449,3 433,2 417,1 433,5 417,3 401,3 417,3 401,5 385,3 369,1 401,3
385,5 369,4 353,1 385,5 369,4 353,4 337,1 369,7 353,4 337,4 369,4 353,5 337,4 321,3 369,1 353,6
337,4 321,5 305,1 353,5 337,5 321,4 305,4 353,3 337,5 321,5 305,4 289,2 353,1 337,6 321,4 305,5
289,3 273,1 337,6 321,4 305,5 289,3 273,3 -465,1 -481,1 -433,1 -465,1 -433,1 -401,1 -433,2
-417,1 -385,1 -417,2 -401,1 -385,1 -369,1 -401,3 -385,1 -369,1 -353,1 -385,4 -369,2 -337,1
-385,2 -369,3 -353,2 -337,1 -369,4 -353,3 481,1 465,1 481,1 465,3 449,3 433,8 417,4 401,2 417,5
401,4 385,3 401,5 385,4 369,4 385,6 369,4 353,4 385,2 369,6 353,4 337,3 369,5 353,5 337,4 321,2
369,2 353,6 337,4 321,5 353,6 337,5 321,4 305,3 353,4 337,5 321,5 305,4 289,1 353,3 337,5 321,4
305,4 289,4 353,1 337,6 321,4 305,4 289,4 273,2 -481,2 -433,1 -465,1 -433,1 -417,1 -449,1 -433,1
-417,1 -385,1 -417,3 -401,1 -369,1 -401,3 -385,2 -353,1 -401,1 -385,3 -369,2 -353,1 -385,3
-369,3 -353,1 -337,1 -385,1 -369,4 -353,2 481,1 465,1 481,2 465,3 449,3 433,2 449,2 433,4 417,3
401,2 417,6 401,3 385,3 401,6 385,4 369,3 401,1 385,6 369,4 353,3 385,4 369,5 353,4 337,2 369,6
353,5 337,4 321,1 369,4 353,5 337,4 321,4 369,1 353,6 337,5 321,4 305,2 353,5 337,5 321,5 305,3
289,1 353,4 337,5 321,5 305,3 289,3 353,2 337,6 321,4 305,4 289,3 273,2 -481,2 -433,1 -465,1
-449,1 -417,1 -449,1 -433,1 -417,1 -401,1 -433,1 -417,2 -401,1 -385,1 -417,1 -401,3 -385,1
-369,1 -401,2 -385,3 -369,1 -353,1 -385,4 -369,2 -353,1 -337,1 -385,2 -369,4 -353,1 481,1 465,1
481,2 465,3 449,3 433,2 449,3 433,4 417,3 401,1 417,7 401,3 385,2 417,1 401,6 385,4 369,2 401,3
385,5 369,4 353,2 385,5 369,5 353,4 337,1 385,2 369,6 353,4 337,4 369,5 353,5 337,5 321,2 369,3
353,5 337,5 321,4 305,1 353,7 337,4 321,5 305,3 353,5 337,5 321,5 305,3 289,2 -481,2 -449,1
-481,1 -449,1 -417,1 -449,1 -433,1 -417,1 -401,1 -433,1 -417,2 -401,1 -385,1 -417,2 -401,2
-385,1 -369,1 -401,3 -385,2 -369,1 -353,1 -385,4 -369,3 -353,1 -385,3 -369,3 -353,1 481,4 465,4
449,3 433,1 449,4 433,4 417,3 433,2 417,5 401,4 385,1 417,3 401,5 385,4 369,1 401,4 385,5 369,4
353,1 385,6 369,5 353,4 385,3 369,6 353,4 337,3 369,6 353,5 337,4 321,2 369,4 353,5 337,5 321,4
369,2 353,6 337,4 321,5 305,2 353,6 337,5 321,4 305,4 289,1 -481,2 -449,1 -481,1 -449,1 -417,1
-449,2 -433,1 -401,1 -433,2 -417,1 -401,1 -385,1 -417,3 -401,1 -385,1 -369,1 -401,4 -385,2
-369,1 -401,2 -385,3 -369,2 -353,1 -385,4 -369,3 481,5 465,3 449,3 433,1 449,4 433,4 417,3 433,3
417,5 401,4 417,4 401,5 385,4 401,5 385,5 369,4 401,1 385,6 369,5 353,3 385,4 369,6 353,4 337,2
385,1 369,6 353,5 337,4 321,1 369,5 353,5 337,5 321,3 369,3 353,6 337,4 321,4 305,2 -481,2
-449,1 -481,1 -449,1 -433,1 -449,2 -433,1 -401,1 -433,2 -417,2 -385,1 -417,3 -401,2 -385,1
-417,1 -401,3 -385,2 -369,1 -401,3 -385,3 -369,1 -353,1 -385,5 -369,2 481,5 465,4 449,8 433,4
417,2 433,4 417,5 401,3 417,5 401,5 385,3 401,6 385,5 369,3 401,3 385,5 369,5 353,2 385,6 369,4
353,5 337,1 385,3 369,5 353,5 337,4 369,6 353,5 337,5 321,2 369,4 353,6 337,4 321,4 305,1 -481,2
-449,1 -481,1 -449,1 -433,1 -449,2 -433,1 -417,1 -433,3 -417,1 -401,1 -433,1 -417,3 -401,1
-385,1 -417,2 -401,3 -385,1 -369,1 -401,3 -385,3 -369,1 -353,1 -401,2 -385,3 -369,2 481,5 465,4
449,9 433,3 417,2 433,5 417,4 401,3 417,6 401,4 385,3 417,1 401,6 385,5 369,2 401,4 385,5 369,4
353,2 385,7 369,4 353,5 385,4 369,5 353,5 337,3 385,1 369,6 353,5 337,4 321,2 369,5 353,6 337,4
321,4 -481,2 -449,1 -481,1 -449,1 -433,1 -465,1 -449,1 -433,1 -417,1 -449,1 -433,2 -417,1 -401,1
-433,1 -417,3 -401,1 -385,1 -417,3 -401,2 -385,1 -369,1 -401,4 -385,2 -369,2 -401,3 -385,3
-369,1 481,6 465,3 449,9 433,4 417,1 433,6 417,4 401,2 417,7 401,4 385,2 417,2 401,6 385,4 369,2
401,5 385,5 369,4 353,1 401,1 385,7 369,4 353,4 385,5 369,5 353,5 337,2 385,2 369,6 353,5 337,4
321,1 1,468 65,1095 81,1 65,1 81,1 65,1 81,1 65,1 97,1 65,1 81,1 65,562 81,1 65,2 97,1 65,2 97,1
65,2 113,1 65,2 113,1 65,2 113,1 65,1 113,1 65,1 129,1 65,1 113,1 65,564 81,1 65,4 81,1 65,4
97,1 65,4 113,1 65,4 113,1 65,3 129,1 65,3 145,1 65,3 145,1 65,3 145,1 65,2 161,1 81,1 65,1
161,1 81,1 65,1 161,1 81,1 65,1 161,1 81,1 65,1 161,1 81,1 65,1 161,1 81,1 65,570 81,1 65,5 97,1
65,5 97,1 65,4 113,1 65,4 113,1 65,4 129,1 65,4 129,1 81,1 65,2 145,1 81,1 65,2 145,1 81,1 65,2
161,1 97,1 65,2 161,1 97,1 65,2 161,1 97,1 65,1 161,1 97,1 65,1 161,1 97,1 65,1 161,1 97,1 65,1
161,1 97,1 65,571 81,1 65,6 81,1 65,6 97,1 65,6 97,1 65,5 113,1 65,5 113,1 65,5 129,1 81,1 65,3
129,1 81,1 65,3 145,1 97,1 65,3 145,1 97,1 65,3 145,1 97,1 65,2 161,1 97,1 65,2 161,1 113,1 65,2
161,1 113,1 65,2 161,1 113,1 65,2 161,1 113,1 65,2 161,1 113,1 65,1 161,1 97,1 65,571 81,1 65,7
81,1 65,7 97,1 65,6 97,1 65,6 113,1 65,6 113,1 81,1 65,4 129,1 81,1 65,4 129,1 97,1 65,4 145,1
97,1 65,4 145,1 97,1 65,3 145,1 113,1 65,3 161,1 113,1 65,3 161,1 113,1 65,3 161,1 113,1 65,3
161,1 113,1 65,2 161,1 113,1 65,2 161,1 113,1 65,2 161,1 113,1 65,568 81,1 65,8 81,1 65,8 97,1
65,7 97,1 65,7 113,1 65,7 113,1 81,1 65,5 113,1 81,1 65,5 129,1 97,1 65,5 129,1 97,1 65,5 129,1
97,1 65,4 145,1 97,1 65,4 145,1 113,1 81,1 65,3 161,1 113,1 81,1 65,3 161,1 113,1 81,1 65,2
161,1 113,1 81,1 65,2 161,1 129,1 81,1 65,2 161,1 129,1 81,1 65,2 161,1 129,1 81,1 65,2 161,1
129,1 81,1 65,1 161,1 129,1 81,1 65,564 81,1 65,9 81,1 65,9 97,1 65,8 97,1 65,8 113,1 81,1 65,7
113,1 81,1 65,6 113,1 81,1 65,6 129,1 97,1 65,6 129,1 97,1 65,5 129,1 97,1 81,1 65,4 145,1 113,1
81,1 65,4 145,1 113,1 81,1 65,3 145,1 113,1 81,1 65,3 161,1 113,1 81,1 65,3 161,1 129,1 97,1
65,3 161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,2 161,1 129,1 97,1 65,2 161,1 129,1 97,1 65,2
161,1 129,1 97,1 65,2 161,1 129,1 81,1 65,552 81,1 65,11 81,1 65,10 81,1 65,10 97,1 65,9 97,1
81,1 65,8 113,1 81,1 65,7 113,1 81,1 65,7 113,1 97,1 65,7 129,1 97,1 65,6 129,1 97,1 81,1 65,5
129,1 113,1 81,1 65,5 145,1 113,1 81,1 65,4 145,1 113,1 81,1 65,4 145,1 113,1 97,1 65,4 145,1
129,1 97,1 65,4 161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,3 161,1 129,1
97,1 65,3 161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,2 161,1 129,1 97,1 65,544 81,1 65,12 81,1
65,11 97,1 65,11 97,1 65,10 97,1 81,1 65,9 113,1 81,1 65,8 113,1 81,1 65,8 113,1 97,1 65,8 129,1
97,1 81,1 65,6 129,1 97,1 81,1 65,6 129,1 113,1 81,1 65,5 145,1 113,1 81,1 65,5 145,1 113,1 97,1
65,5 145,1 113,1 97,1 65,5 145,1 129,1 97,1 65,4 161,1 129,1 97,1 65,4 161,1 129,1 97,1 65,4
161,1 129,1 97,1 65,4 161,1 129,1 97,1 65,3 161,1 129,1 113,1 65,3 161,1 129,1 113,1 65,3 161,1
129,1 113,1 65,525 81,1 65,14 81,1 65,13 81,1 65,12 97,1 65,12 97,1 81,1 65,10 97,1 81,1 65,10
113,1 81,1 65,9 113,1 97,1 65,9 113,1 97,1 81,1 65,7 129,1 97,1 81,1 65,7 129,1 97,1 81,1 65,7
129,1 113,1 81,1 65,6 129,1 113,1 97,1 65,6 145,1 113,1 97,1 65,6 145,1 113,1 97,1 65,5 145,1
129,1 97,1 65,5 161,1 129,1 97,1 81,1 65,4 161,1 129,1 113,1 81,1 65,3 161,1 129,1 113,1 81,1
65,3 161,1 129,1 113,1 81,1 65,3 161,1 129,1 113,1 81,1 65,3 161,1 145,1 113,1 81,1 65,3 161,1
145,1 113,1 81,1 65,517 81,1 65,15 81,1 65,14 81,1 65,14 97,1 81,1 65,12 97,1 81,1 65,11 97,1
81,1 65,11 113,1 81,1 65,10 113,1 97,1 81,1 65,9 113,1 97,1 81,1 65,8 129,1 97,1 81,1 65,8 129,1
113,1 81,1 65,7 129,1 113,1 97,1 65,7 129,1 113,1 97,1 65,7 145,1 113,1 97,1 81,1 65,5 145,1
129,1 97,1 81,1 65,5 145,1 129,1 97,1 81,1 65,5 145,1 129,1 113,1 81,1 65,4 161,1 129,1 113,1
81,1 65,4 161,1 129,1 113,1 81,1 65,4 161,1 129,1 113,1 81,1 65,4 161,1 145,1 113,1 81,1 65,3
177,1 145,1 113,1 81,1 65,3 177,1 145,1 113,1 81,1 65,485 81,1 65,17 81,1 65,16 81,1 65,16 97,1
65,15 97,1 81,1 65,13 97,1 81,1 65,12 97,1 81,1 65,12 113,1 97,1 81,1 65,10 113,1 97,1 81,1
65,10 113,1 97,1 81,1 65,9 129,1 97,1 81,1 65,9 129,1 113,1 97,1 65,8 129,1 113,1 97,1 65,8
129,1 113,1 97,1 81,1 65,7 145,1 113,1 97,1 81,1 65,6 145,1 129,1 97,1 81,1 65,6 145,1 129,1
113,1 81,1 65,6 145,1 129,1 113,1 81,1 65,5 161,1 129,1 113,1 81,1 65,5 161,1 129,1 113,1 97,1
65,5 161,1 129,1 113,1 97,1 65,4 177,1 145,1 113,1 97,1 65,4 177,1 145,1 113,1 97,1 65,4 177,1
145,1 113,1 97,1 65,450 81,1 65,20 81,1 65,19 81,1 65,18 81,1 65,17 97,1 81,1 65,15 97,1 81,1
65,14 97,1 81,1 65,14 97,1 81,2 65,12 113,1 97,1 81,1 65,11 113,1 97,1 81,1 65,11 113,1 97,1
81,1 65,10 129,1 97,2 65,10 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 129,1 113,1
97,1 81,1 65,7 145,1 113,1 97,1 81,1 65,7 145,1 129,1 113,1 81,1 65,7 145,1 129,1 113,1 81,1
65,6 145,1 129,1 113,1 97,1 65,6 161,1 129,1 113,1 97,1 65,6 161,1 129,1 113,1 97,1 65,5 161,1
145,1 113,1 97,1 65,5 177,1 145,1 113,1 97,1 81,1 65,4 177,1 145,1 129,1 97,1 81,1 65,4 177,1
145,1 129,1 97,1 81,1 65,429 81,1 65,21 81,1 65,20 81,1 65,19 81,1 65,18 97,1 81,1 65,16 97,1
81,1 65,16 97,1 81,2 65,14 97,1 81,2 65,13 113,1 97,1 81,1 65,12 113,1 97,1 81,1 65,12 113,1
97,1 81,1 65,11 113,1 97,2 65,11 129,1 113,1 97,1 81,1 65,9 129,1 113,1 97,1 81,1 65,9 129,1
113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 145,1 129,1 113,1 81,1 65,7 145,1 129,1 113,1
97,1 65,7 145,1 129,1 113,1 97,1 65,7 145,1 129,1 113,1 97,1 65,6 161,1 129,1 113,1 97,1 81,1
65,5 161,1 129,1 113,1 97,1 81,1 65,5 161,1 145,1 113,1 97,1 81,1 65,5 161,1 145,1 129,1 97,1
81,1 65,4 177,1 145,1 129,1 97,1 81,1 65,430 81,1 65,22 81,1 65,20 81,1 65,19 81,1 65,19 97,1
81,1 65,17 97,1 81,1 65,16 97,1 81,2 65,14 97,1 81,2 65,13 113,1 97,1 81,1 65,13 113,1 97,1 81,1
65,12 113,1 97,1 81,1 65,11 113,1 97,2 65,11 113,2 97,1 81,1 65,9 129,1 113,1 97,1 81,1 65,9
129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 145,1 129,1
113,1 81,1 65,7 145,1 129,1 113,1 97,1 65,7 145,1 129,1 113,1 97,1 65,7 145,1 129,1 113,1 97,1
81,1 65,5 145,1 129,1 113,1 97,1 81,1 65,5 161,1 129,1 113,1 97,1 81,1 65,5 161,1 129,1 113,1
97,1 81,1 65,431 81,1 65,22 81,1 65,21 81,1 65,20 81,1 65,19 81,2 65,17 97,1 81,1 65,16 97,1
81,2 65,14 97,1 81,2 65,14 97,2 81,1 65,13 113,1 97,1 81,1 65,12 113,1 97,1 81,1 65,12 113,1
97,2 65,11 113,1 97,2 81,1 65,10 129,1 113,1 97,1 81,1 65,9 129,1 113,1 97,1 81,1 65,9 129,1
113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 129,1 113,2 81,1 65,7 145,1 129,1 113,1 97,1
65,7 145,1 129,1 113,1 97,1 65,7 145,1 129,1 113,1 97,1 81,1 65,5 145,1 129,1 113,1 97,1 81,1
65,5 145,1 129,1 113,1 97,1 81,1 65,433 81,1 65,22 81,1 65,21 81,1 65,20 81,1 65,19 81,2 65,17
97,1 81,1 65,16 97,1 81,2 65,14 97,1 81,2 65,14 97,1 81,2 65,13 113,1 97,1 81,1 65,12 113,1 97,1
81,1 65,12 113,1 97,1 81,1 65,11 113,1 97,2 81,1 65,10 113,1 97,2 81,1 65,9 129,1 113,1 97,1
81,1 65,9 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 129,1
113,2 81,1 65,7 129,2 113,1 97,1 65,7 145,1 129,1 113,1 97,1 81,1 65,6 145,1 129,1 113,1 97,1
81,1 65,5 81,1 65,428 81,1 65,22 81,1 65,21 81,1 65,20 81,2 65,18 81,2 65,17 97,1 81,1 65,17
97,1 81,2 65,15 97,1 81,2 65,14 97,1 81,2 65,13 97,2 81,1 65,13 113,1 97,1 81,1 65,12 113,1 97,1
81,2 65,11 113,1 97,2 81,1 65,10 113,1 97,2 81,1 65,10 113,2 97,1 81,1 65,9 129,1 113,1 97,1
81,1 65,9 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 129,1
113,2 97,1 65,7 129,2 113,1 97,1 81,1 65,6 81,1 65,428 81,1 65,23 81,1 65,22 81,1 65,20 81,2
65,19 81,2 65,18 97,1 81,1 65,17 97,1 81,2 65,15 97,1 81,2 65,14 97,1 81,2 65,14 97,2 81,1 65,13
113,1 97,1 81,1 65,12 113,1 97,1 81,2 65,11 113,1 97,2 81,1 65,10 113,1 97,2 81,1 65,10 113,2
97,1 81,1 65,9 129,1 113,1 97,1 81,1 65,9 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8
129,1 113,1 97,1 81,1 65,8 129,1 113,2 97,1 81,1 65,6 81,1 65,4 81,1 65,398 81,1 65,24 81,1
65,23 81,1 65,22 81,1 65,21 81,2 65,19 81,2 65,18 97,1 81,2 65,16 97,1 81,2 65,15 97,1 81,2
65,15 97,1 81,2 65,14 97,2 81,1 65,13 113,1 97,1 81,1 65,13 113,1 97,1 81,2 65,11 113,1 97,2
81,1 65,11 113,1 97,2 81,1 65,10 113,1 97,2 81,1 65,10 113,2 97,1 81,1 65,9 129,1 113,1 97,1
81,1 65,9 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 81,1 65,4 81,1 65,399 81,1 65,24
81,1 65,23 81,1 65,22 81,1 65,21 81,2 65,19 81,2 65,18 97,1 81,2 65,16 97,1 81,2 65,16 97,1 81,2
65,15 97,1 81,2 65,14 97,2 81,1 65,13 113,1 97,1 81,1 65,13 113,1 97,1 81,2 65,11 113,1 97,2
81,1 65,11 113,1 97,2 81,1 65,10 113,1 97,2 81,1 65,10 113,2 97,1 81,1 65,9 129,1 113,1 97,1
81,1 65,9 129,1 113,1 97,1 81,1 65,9 81,1 65,4 81,1 65,399 81,1 65,25 81,1 65,24 81,1 65,22 81,2
65,20 81,2 65,19 81,2 65,18 97,1 81,2 65,17 97,1 81,2 65,16 97,1 81,2 65,15 97,1 81,2 65,14 97,2
81,1 65,14 97,2 81,2 65,12 113,1 97,1 81,2 65,12 113,1 97,2 81,1 65,11 113,1 97,2 81,1 65,10
113,1 97,2 81,1 65,10 113,2 97,1 81,1 65,10 113,2 97,1 81,1 65,9 81,1 65,4 81,1 65,372 81,1
65,26 81,1 65,25 81,1 65,24 81,1 65,23 81,2 65,21 81,2 65,20 81,2 65,19 97,1 81,2 65,17 97,1
81,2 65,16 97,1 81,2 65,15 97,1 81,2 65,15 97,2 81,1 65,14 97,2 81,2 65,12 113,1 97,1 81,2 65,12
113,1 97,2 81,1 65,11 113,1 97,2 81,1 65,11 113,1 97,2 81,1 65,10 113,2 97,1 81,1 65,10 81,3
65,2 81,1 65,372 81,1 65,27 81,1 65,25 81,1 65,24 81,1 65,23 81,2 65,21 81,2 65,20 81,3 65,18
97,1 81,2 65,17 97,1 81,2 65,16 97,1 81,2 65,16 97,1 81,2 65,15 97,2 81,1 65,14 97,2 81,2 65,13
113,1 97,1 81,2 65,12 113,1 97,2 81,1 65,11 113,1 97,2 81,1 65,11 113,1 97,2 81,1 65,10 81,3
65,2 81,1 65,372 81,1 65,27 81,1 65,26 81,1 65,24 81,1 65,23 81,2 65,21 81,2 65,20 81,3 65,18
97,1 81,2 65,17 97,1 81,2 65,17 97,1 81,2 65,16 97,1 81,2 65,15 97,2 81,2 65,13 97,2 81,2 65,13
113,1 97,1 81,2 65,12 113,1 97,2 81,1 65,12 113,1 97,2 81,1 65,11 97,1 81,2 65,2 81,1 65,2 81,1
65,342 81,1 65,26 81,1 65,27 81,1 65,26 81,1 65,25 81,2 65,23 81,2 65,21 81,3 65,19 81,3 65,19
97,1 81,2 65,18 97,1 81,2 65,17 97,1 81,2 65,16 97,2 81,1 65,15 97,2 81,2 65,14 97,2 81,2 65,13
113,1 97,1 81,2 65,13 113,1 97,2 81,1 65,12 97,1 81,3 65,1 81,1 65,2 81,1 65,342 81,1 65,26 81,1
65,27 81,1 65,26 81,2 65,24 81,2 65,23 81,2 65,22 81,3 65,20 97,1 81,2 65,19 97,1 81,2 65,18
97,1 81,2 65,17 97,1 81,2 65,16 97,2 81,2 65,15 97,2 81,2 65,14 97,2 81,2 65,13 113,1 97,2 81,1
65,13 97,1 81,5 65,2 81,2 65,315 81,1 65,25 81,1 65,26 81,1 65,27 81,1 65,27 81,2 65,24 81,2
65,23 81,3 65,21 81,3 65,20 97,1 81,2 65,19 97,1 81,2 65,18 97,1 81,2 65,18 97,1 81,3 65,16 97,2
81,2 65,15 97,2 81,2 65,14 97,2 81,2 65,14 97,1 81,6 65,1 81,2 65,2 81,1 65,312 81,1 65,25 81,1
65,26 81,1 65,27 81,2 65,26 81,2 65,25 81,3 65,23 81,3 65,22 81,3 65,20 97,1 81,2 65,20 97,1
81,2 65,19 97,1 81,2 65,18 97,1 81,3 65,16 97,2 81,2 65,15 97,2 81,2 65,15 97,1 81,4 97,1 81,4
65,2 81,1 65,287 81,1 65,24 81,1 65,25 81,1 65,26 81,1 65,27 81,2 65,26 81,2 65,25 81,3 65,23
81,3 65,22 81,3 65,21 97,1 81,2 65,20 97,1 81,2 65,19 97,1 81,3 65,17 97,2 81,2 65,16 97,2 81,2
65,16 97,1 81,4 97,1 81,4 65,2 81,2 65,3 81,1 65,258 81,1 65,23 81,1 65,24 81,1 65,25 81,1 65,26
81,2 65,26 81,2 65,27 81,3 65,24 81,3 65,23 81,3 65,22 81,3 65,21 97,1 81,2 65,20 97,1 81,3
65,18 97,1 81,3 65,17 97,2 81,2 65,17 97,3 81,2 97,1 81,5 65,1 81,2 65,3 81,1 65,258 81,1 65,23
81,1 65,24 81,1 65,25 81,2 65,25 81,2 65,26 81,3 65,26 81,3 65,25 81,3 65,24 81,3 65,23 97,1
81,2 65,21 97,1 81,2 65,21 97,1 81,3 65,19 97,1 81,3 65,18 97,3 81,2 97,1 81,8 65,1 81,1 65,1
81,1 65,5 81,1 65,229 81,1 65,22 81,1 65,23 81,1 65,24 81,1 65,25 81,2 65,25 81,2 65,26 81,3
65,26 81,3 65,25 81,3 65,24 81,3 65,23 97,1 81,2 65,22 97,1 81,3 65,20 97,1 81,3 65,19 97,1 81,3
65,18 113,1 97,2 81,2 97,1 81,10 65,1 81,2 65,4 81,1 65,207 81,1 65,21 81,1 65,22 81,1 65,23
81,1 65,24 81,2 65,24 81,2 65,25 81,3 65,25 81,3 65,26 81,3 65,26 81,3 65,24 81,3 65,23 97,1
81,3 65,21 97,1 81,3 65,20 97,1 81,3 65,19 113,1 97,2 81,2 97,1 81,13 65,2 81,1 65,1 81,1 65,6
81,1 65,179 81,1 65,20 81,1 65,21 81,1 65,22 81,1 65,23 81,2 65,23 81,2 65,24 81,3 65,24 81,3
65,25 81,3 65,26 81,3 65,26 81,3 65,25 97,1 81,3 65,23 97,1 81,3 65,22 97,1 81,3 65,21 113,1
97,3 81,1 97,1 81,2 97,1 81,11 65,1 81,4 65,3 81,1 65,1 81,1 65,7 81,1 65,132 81,1 65,18 81,1
65,19 81,1 65,20 81,1 65,21 81,1 65,22 81,2 65,22 81,3 65,22 81,3 65,23 81,3 65,24 81,3 65,25
81,3 65,26 81,3 65,26 81,4 65,24 97,1 81,3 65,23 97,1 81,3 65,22 113,1 97,5 81,2 97,1 81,11 65,1
81,4 65,3 81,4 65,4 81,1 65,1 81,1 65,6 81,1 65,1 81,1 65,105 81,1 65,17 81,1 65,18 81,1 65,19
81,1 65,20 81,2 65,20 81,2 65,21 81,3 65,21 81,3 65,22 81,3 65,23 81,3 65,24 81,3 65,25 81,3
65,26 81,4 65,26 97,1 81,3 65,25 97,1 81,3 65,23 113,1 97,5 81,2 97,2 81,16 65,2 81,4 65,4 81,4
65,5 81,1 65,1 81,1 65,7 81,1 65,1 81,1 65,8 81,1 65,11 81,1 65,12 81,1 65,13 81,1 65,14 81,1
65,15 81,1 65,16 81,1 65,17 81,1 65,18 81,1 65,19 81,2 65,19 81,3 65,19 81,3 65,20 81,3 65,21
81,3 65,22 81,3 65,23 81,3 65,24 81,3 65,25 81,4 65,25 81,4 65,26 97,1 81,3 65,25 97,1 81,3
65,24 113,1 97,6 81,1 97,2 81,2 97,1 81,13 65,2 81,5 65,3 81,4 65,5 81,3 65,7 81,1 65,1 81,1
65,8 81,1 65,1 81,1 65,9 81,1 65,1 81,1 65,10 81,1 65,13 81,1 65,14 81,1 65,15 81,1 65,16 81,1
65,17 81,3 65,16 81,3 65,17 81,3 65,18 81,3 65,19 81,3 65,20 81,3 65,21 81,3 65,22 81,3 65,23
81,4 65,23 81,4 65,24 81,4 65,25 97,1 81,3 65,26 97,1 81,3 65,25 113,1 97,9 81,2 97,1 81,14 65,1
81,5 65,3 81,4 65,5 81,4 65,6 81,4 65,7 81,3 65,9 81,3 65,10 81,1 65,1 81,1 65,11 81,1 65,1 81,1
65,12 81,3 65,13 81,3 65,14 81,3 65,15 81,3 65,16 81,3 65,17 81,3 65,18 81,3 65,19 81,3 65,20
81,3 65,21 81,3 65,22 81,4 65,22 81,4 65,23 81,4 65,24 81,4 65,25 97,1 81,3 65,26 113,1 97,4
113,1 97,4 81,2 97,2 81,13 65,1 81,5 65,3 81,5 65,4 81,4 65,6 81,4 65,7 81,4 65,8 81,3 65,10
81,3 65,11 81,3 65,12 81,3 65,13 81,3 65,14 81,3 65,15 81,3 65,16 81,3 65,17 81,3 65,18 81,3
65,19 81,3 65,20 81,4 65,20 81,4 65,21 81,4 65,22 81,4 65,23 81,4 65,24 97,1 81,3 65,25 113,3
97,2 113,1 97,5 81,1 97,2 81,3 97,1 81,9 65,1 81,6 65,2 81,5 65,4 81,5 65,5 81,4 65,7 81,4 65,8
81,4 65,9 81,3 65,11 81,3 65,12 81,3 65,13 81,3 65,14 81,3 65,15 81,3 65,16 81,3 65,17 81,3
65,18 81,4 65,18 81,4 65,19 81,4 65,20 81,4 65,21 81,4 65,22 81,4 65,23 97,1 81,3 65,24 97,1
81,3 65,25 129,1 113,2 97,2 113,1 97,8 81,3 97,1 81,16 65,2 81,6 65,3 81,5 65,5 81,5 65,6 81,4
65,8 81,4 65,9 81,4 65,10 81,4 65,11 81,4 65,12 81,4 65,13 81,4 65,14 81,4 65,15 81,4 65,16 81,4
65,17 81,4 65,18 81,4 65,19 81,4 65,20 81,4 65,21 81,4 65,22 81,4 65,23 97,1 81,3 65,24 129,1
113,2 97,2 113,1 97,10 81,1 97,2 81,4 97,1 81,11 65,1 81,6 65,3 81,6 65,4 81,5 65,6 81,5 65,7
81,5 65,8 81,4 65,10 81,4 65,11 81,4 65,12 81,4 65,13 81,4 65,14 81,4 65,15 81,4 65,16 81,4
65,17 81,4 65,18 81,4 65,19 81,4 65,20 81,4 65,21 81,5 65,21 97,1 81,4 65,22 129,1 113,2 97,2
113,1 97,13 81,2 97,1 81,1 97,1 81,11 65,1 81,6 65,3 81,6 65,4 81,6 65,5 81,5 65,7 81,5 65,8
81,5 65,9 81,5 65,10 81,4 65,12 81,4 65,13 81,4 65,14 81,4 65,15 81,4 65,16 81,4 65,17 81,4
65,18 81,5 65,18 81,5 65,19 81,5 65,20 97,1 81,4 65,21 97,1 81,4 65,22 129,1 113,5 97,2 113,1
97,11 81,1 97,4 81,3 97,1 81,1 97,1 81,4 65,1 81,7 65,2 81,6 65,4 81,6 65,5 81,6 65,6 81,5 65,8
81,5 65,9 81,5 65,10 81,5 65,11 81,5 65,12 81,5 65,13 81,5 65,14 81,5 65,15 81,5 65,16 81,5
65,17 81,5 65,18 81,5 65,19 97,1 81,4 65,20 97,1 81,4 65,21 129,1 113,5 97,2 113,1 97,11 81,1
97,4 81,3 97,1 81,1 97,1 81,7 97,1 81,4 65,2 81,7 65,3 81,6 65,5 81,6 65,6 81,6 65,7 81,5 65,9
81,5 65,10 81,5 65,11 81,5 65,12 81,5 65,13 81,5 65,14 81,5 65,15 81,5 65,16 81,5 65,17 81,5
65,18 97,1 81,4 65,19 97,1 81,4 65,20 97,1 81,4 65,21 129,1 113,5 97,2 113,2 97,16 81,2 97,4
81,4 97,1 81,1 97,1 81,5 65,1 81,7 65,3 81,7 65,4 81,6 65,6 81,6 65,7 81,6 65,8 81,6 65,9 81,5
65,11 81,5 65,12 81,5 65,13 81,5 65,14 81,5 65,15 81,5 65,16 81,5 65,17 97,1 81,4 65,18 97,1
81,4 65,19 97,1 81,4 65,20 129,1 113,6 97,1 113,2 97,16 81,2 97,4 81,4 97,4 81,4 65,1 97,1 81,1
97,1 81,4 65,3 97,1 81,6 65,4 81,7 65,5 81,6 65,7 81,6 65,8 81,6 65,9 81,6 65,10 81,6 65,11 81,6
65,12 81,6 65,13 81,6 65,14 97,1 81,5 65,15 97,1 81,5 65,16 97,1 81,5 65,17 97,1 81,5 65,18
129,1 113,9 97,2 113,1 97,13 81,2 97,5 81,3 97,4 81,4 65,1 97,3 81,5 65,2 97,1 81,1 97,1 81,4
65,4 97,1 81,6 65,5 81,7 65,6 81,7 65,7 81,6 65,9 81,6 65,10 81,6 65,11 81,6 65,12 97,1 81,5
65,13 97,1 81,5 65,14 97,1 81,5 65,15 97,1 81,5 65,16 97,1 81,5 65,17 97,2 81,4 65,18 145,1
129,2 113,2 129,1 113,4 97,2 113,1 97,14 81,1 97,5 81,3 97,4 81,5 97,4 81,4 65,2 97,3 81,5 65,3
97,1 81,1 97,1 81,4 65,5 97,1 81,1 97,1 81,4 65,6 97,1 81,6 65,7 97,1 81,6 65,8 97,1 81,6 65,9
97,1 81,5 65,11 97,1 81,5 65,12 97,1 81,5 65,13 97,1 81,5 65,14 97,1 81,5 65,15 97,1 81,5 65,16
97,2 81,4 65,17 145,1 129,2 113,2 129,1 113,5 97,1 113,2 97,13 81,1 97,6 81,2 97,5 81,4 97,4
81,5 65,1 97,4 81,4 65,3 97,3 81,5 65,4 97,3 81,5 65,5 97,1 81,1 97,1 81,4 65,7 97,1 81,1 97,1
81,4 65,8 97,1 81,6 65,9 97,1 81,6 65,10 97,1 81,6 65,11 97,1 81,6 65,12 97,2 81,5 65,13 97,3
81,3 65,15 97,3 81,3 65,16 97,3 81,4 65,16 145,1 129,2 113,2 129,1 113,8 97,3 113,1 97,16 81,2
97,5 81,4 97,5 81,4 65,1 97,4 81,5 65,2 97,4 81,4 65,4 97,4 81,4 65,5 97,3 81,5 65,6 97,3 81,4
65,8 97,3 81,4 65,9 97,3 81,4 65,10 97,3 81,4 65,11 97,3 81,4 65,12 97,3 81,4 65,13 97,3 81,4
65,14 97,3 81,4 65,15 145,1 129,2 113,2 129,1 113,10 97,1 113,2 97,15 81,2 97,6 81,3 97,5 81,5
97,5 81,4 65,2 97,4 81,5 65,3 97,4 81,4 65,5 97,4 81,4 65,6 97,3 81,5 65,7 97,3 81,5 65,8 97,3
81,4 65,10 97,3 81,4 65,11 97,3 81,4 65,12 97,3 81,4 65,13 97,3 81,4 65,14 97,3 81,4 65,15 145,1
129,3 113,1 129,1 113,13 97,4 113,1 97,11 81,1 97,6 81,3 97,6 81,4 97,5 81,4 65,2 97,5 81,4 65,3
97,4 81,5 65,4 97,4 81,4 65,6 97,4 81,4 65,7 97,4 81,4 65,8 97,4 81,4 65,9 97,4 81,4 65,10 97,3
81,5 65,11 97,3 81,5 65,12 97,4 81,3 65,14 145,1 129,5 113,2 129,1 113,11 97,1 113,1 97,1 113,1
97,11 81,1 97,7 81,2 97,6 81,4 97,6 81,4 65,1 97,5 81,4 65,3 97,5 81,4 65,4 97,4 81,5 65,5 97,4
81,5 65,6 97,4 81,4 65,8 97,4 81,4 65,9 97,4 81,4 65,10 97,4 81,4 65,11 97,4 81,4 65,12 97,4
81,4 65,13 145,1 129,5 113,2 129,1 113,11 97,1 113,4 97,3 113,1 97,1 113,1 97,12 81,2 97,7 81,3
97,6 81,4 65,1 97,6 81,4 65,2 97,5 81,4 65,4 97,5 81,4 65,5 97,5 81,4 65,6 97,4 81,5 65,7 97,4
81,5 65,8 97,4 81,4 65,10 97,4 81,4 65,11 97,4 81,4 65,12 145,1 129,5 113,2 129,2 113,10 97,1
113,4 97,3 113,1 97,1 113,1 97,12 81,2 97,7 81,3 97,6 81,5 97,6 81,4 65,2 97,6 81,4 65,3 97,5
81,5 65,4 97,5 81,4 65,6 97,5 81,4 65,7 97,5 81,4 65,8 97,5 81,4 65,9 97,5 81,4 65,10 97,4 81,4
65,12 161,1 129,6 113,1 129,2 113,16 97,2 113,4 97,4 113,1 97,1 113,1 97,5 81,1 97,7 81,3 97,7
81,4 97,6 81,5 65,1 97,6 81,4 65,3 97,6 81,4 65,4 97,5 81,5 65,5 97,5 81,4 65,7 97,5 81,4 65,8
97,5 81,4 65,9 97,5 81,4 65,10 97,5 81,4 65,11 161,1 145,2 129,7 113,2 129,1 113,13 97,2 113,4
97,4 113,4 97,4 81,1 113,1 97,1 113,1 97,5 81,2 97,7 81,4 97,7 81,4 65,1 97,6 81,5 65,2 97,6
81,4 65,4 97,6 81,4 65,5 97,6 81,4 65,6 97,6 81,4 65,7 97,5 81,4 65,9 97,5 81,4 65,10 161,1
145,2 129,2 145,1 129,5 113,1 129,1 113,14 97,1 113,5 97,3 113,4 97,5 113,3 97,5 81,2 113,1 97,1
113,1 97,5 81,3 113,1 97,6 81,4 65,1 97,7 81,4 65,2 97,7 81,4 65,3 97,6 81,4 65,5 97,6 81,4 65,6
97,6 81,4 65,7 97,6 81,4 65,8 97,6 81,4 65,9 161,1 145,2 129,2 145,1 129,8 113,13 97,1 113,5
97,3 113,5 97,4 113,4 97,5 81,1 113,3 97,5 81,3 113,1 97,1 113,1 97,5 81,4 113,1 97,6 81,4 65,2
113,1 97,6 81,4 65,3 97,7 81,4 65,4 97,6 81,5 65,5 97,6 81,4 65,7 97,6 81,4 65,8 161,1 145,2
129,2 145,1 129,9 113,2 129,1 113,16 97,2 113,5 97,4 113,4 97,5 81,1 113,4 97,5 81,2 113,3 97,5
81,4 113,1 97,1 113,1 97,5 81,4 65,1 113,1 97,6 81,4 65,3 113,1 97,6 81,4 65,4 113,1 97,6 81,4
65,5 113,1 97,6 81,4 65,6 113,1 97,6 81,3 65,8 161,1 145,3 129,1 145,1 129,10 113,1 129,1 113,16
97,2 113,6 97,3 113,5 97,5 113,4 97,5 81,2 113,4 97,5 81,3 113,3 97,5 81,4 65,1 113,3 97,5 81,4
65,2 113,1 97,1 113,1 97,5 81,4 65,3 113,1 97,6 81,4 65,5 113,1 97,6 81,4 65,6 113,1 97,6 81,4
65,7 177,1 145,5 129,13 113,4 129,1 113,11 97,1 113,6 97,3 113,5 97,5 113,5 97,4 81,2 113,4 97,5
81,3 113,4 97,5 81,4 113,3 97,5 81,4 65,2 113,3 97,5 81,4 65,3 113,3 97,5 81,4 65,4 113,3 97,4
81,4 65,6 177,1 145,5 129,2 145,1 129,11 113,1 129,1 113,1 129,1 113,11 97,1 113,7 97,2 113,6
97,4 113,5 97,5 81,1 113,5 97,4 81,3 113,4 97,5 81,4 113,4 97,5 81,4 65,1 113,4 97,4 81,4 65,3
113,3 97,5 81,4 65,4 113,3 97,5 81,4 65,5 193,1 145,5 129,2 145,2 129,10 113,1 129,4 113,3 129,1
113,1 129,1 113,12 97,2 113,6 97,4 113,6 97,4 81,1 113,5 97,5 81,2 113,5 97,4 81,4 113,4 97,5
81,4 65,1 113,4 97,5 81,4 65,2 113,4 97,5 81,3 65,4 113,4 97,4 81,4 65,5 481,1 225,1 273,1 161,2
177,1 161,1 145,1 161,2 145,9 129,15 113,2 129,5 113,4 129,4 113,5 97,1 129,3 113,5 97,3 129,1
113,1 129,1 113,5 97,4 129,1 113,6 97,4 81,2 113,7 97,4 81,3 113,6 97,5 81,3 65,1 113,6 97,4
81,4 65,2 113,6 97,4 81,4 65,3 1,496
"""

FLOORS = {
    67: (
        4173921758, 4173921758, 4173921758, 4173921758, 4173921758, 4173921758, 4173921758,
        4173921758, 4173921758, 4173921758, 4173921758, 4173921758, 4173921758, 4173921758,
        4173921758, 4173921758, 4173921758, 4173921758, 4173921758, 4173921758, 4173921758,
        4173921758, 4173921758, 4173921758, 4173921758, 4173921758, 4173921758, 4173921758,
        4173921758, 4173267868, 4172844356, 4172469399, 4171691629, 4170775053, 4169858477,
        4168941901, 4168025324, 4167108748, 4166192172, 4165275596, 4164359020, 4163442444,
        4162525868, 4161609292, 4160692716, 4159776140, 4158859563, 4157729646, 4156813070,
        4155896494, 4154979917, 4153605053, 4151771901, 4150371330, 4148697055, 4147322190,
        4145489038, 4143134050, 4141300897, 4139638006, 4137804854, 4134491683, 4132658531,
        4129522938, 4127689785, 4123414987, 4121581835, 4117999245, 4116166093, 4110920393,
        4109087240, 4104015840, 4102182688, 4095964989, 4094131837, 4088607744, 4086774592,
        4079575416, 4077742263, 4070713828, 4068880676, 4060698595, 4058865443, 4051378316,
        4049545163, 4040366489, 4038533337, 4029606433, 4027773281, 4019702893, 4017869741,
        4009352522, 4007519370, 3998555320, 3996722168, 3987311288, 3985478135, 3975620424,
        3973787272, 3963482730, 3961649577, 3950898204, 3949065052, 3937866848, 3936033696,
        3924388661, 3922555509, 3910463643, 3908630491, 3896091795, 3894258643, 3881273115,
        3879439963, 3866007605, 3864174453, 3850295264, 3848462112, 3834136092, 3832302940,
        3817637722, 3815696937, 3801031719, 3798644103, 3783978885, 3781144438, 3766479221,
        3763644774
    ),
    66: (
        4437337119, 4428349269, 4418914753, 4409462562, 4400010371, 4390558180, 4381105989,
        4371499910, 4361091010, 4351244034, 4340817980, 4330298590, 4319872537, 4309446484,
        4299020431, 4287764199, 4277058973, 4265554139, 4253781865, 4241909664, 4230194675,
        4218322214, 4206549940, 4194212818, 4182291300, 4169352156, 4157345767, 4143865009,
        4131204802, 4117814437, 4104771239, 4091112629, 4078129357, 4064536038, 4051095157,
        4037152889, 4023602412, 4009430519, 3995281789, 3980696387, 3967074858, 3952543383,
        3938745582, 3924285069, 3910318561, 3895935992, 3881972430, 3867451932, 3853682057,
        3839103812, 3825278804, 3810841339, 3796888536, 3782499065, 3768987162, 3754725623,
        3741028593, 3727273554, 3714095548, 3701062981, 3687700172, 3673665101, 3659630029,
        3644905736, 3629868159
    ),
    65: (
        4567580880, 4555874705, 4544168530, 4531679031, 4519972856, 4508266681, 4497960096,
        4488598797, 4479665271, 4471174988, 4462962910, 4454676823, 4446163241, 4437649659,
        4429136078, 4420622496, 4411453457, 4401875677, 4392297898, 4382720118, 4372876250,
        4362234272, 4351592295, 4340950318, 4330308341, 4318667506, 4306961331, 4295255156,
        4283548981, 4271568465, 4258985052, 4246214680, 4233444307, 4220673934, 4207903561,
        4194441025, 4180606455, 4166771884, 4152937314, 4138757174, 4124254671, 4110214275,
        4095388593, 4080489825, 4065591056, 4050692288, 4034769189, 4018806223, 4002843257,
        3986880291, 3970402538, 3953586601, 3936559437, 3919532273, 3902505110, 3884742973,
        3866651612, 3848560250, 3830468889, 3811378913, 3792223354, 3773067795, 3753894617,
        3733674860, 3713056029, 3691772075
    ),
    64: (
        4764754477, 4744463056, 4725160032, 4695993924, 4674689244, 4654481122, 4635496204,
        4618950749, 4603568576, 4587810733, 4571703034, 4554832326, 4537139283, 4518403140,
        4498960913, 4478338303, 4457214348, 4435791870, 4413668331, 4390116154, 4366320869,
        4342159765, 4332261768, 4307600296, 4282291551, 4256308680, 4229017450, 4201295673,
        4172689564, 4143298403, 4173381123, 4146835134, 4119757266, 4113155140, 4086054148,
        4058946925, 4031848430, 4003927600, 4009590967, 3981984982, 3954025605, 3925243894,
        3896236670, 3866632625, 3836236306, 3805285043, 3774036327, 3741965278, 3709648234,
        3676754849, 3643861465, 3610968081, 3578074696, 3780949881, 3752990505, 3724672314,
        3695890603, 3666585410, 3636981364, 3606666651, 3576240270, 3544991555, 3513643299,
        3481572249, 3449277476, 3416384091, 3383490707
    ),
    63: (
        4769463970, 4746486416, 4730039724, 4712865467, 4694568522, 4675867453, 4661669099,
        4647236712, 4632435818, 4617702323, 4601461215, 4585002632, 4567143971, 4548572914,
        4528504030, 4508425360, 4487771353, 4465962340, 4444644212, 4422030010, 4399160825,
        4374861614, 4392525455, 4368506432, 4343253874, 4343551250, 4319343775, 4294313966,
        4268766707, 4242678998, 4215752946, 4245048023, 4220268862, 4194776489, 4168582853,
        4142268146, 4115801969, 4088664927, 4060841355, 4032495759, 4003714047, 3974110002,
        3944432718, 3914006338, 3883556324, 3852364734, 3820640131, 3788569081, 3755675697,
        3722782313, 3689888928, 3656995544, 3624102160, 3591208775, 3558315391, 3525422007,
        3492528623, 3459635238, 3426741854, 3393848470, 3360955085, 3328061701, 3295168317,
        3262274932, 3229381548, 3196488164, 3163594779, 3130701395
    ),
    62: (
        4772250216, 4750966262, 4728737912, 4706389760, 4684041607, 4662280865, 4652703085,
        4642319353, 4631677376, 4620270029, 4608563854, 4596601098, 4584641498, 4571871126,
        4559100753, 4545368104, 4531533533, 4516802324, 4501903556, 4486398978, 4470995241,
        4455032275, 4439069309, 4422145706, 4405118542, 4387674145, 4369582783, 4351491422,
        4332497402, 4313341842, 4293635795, 4273416039, 4253196282, 4231914294, 4210630339,
        4189346385, 4167378569, 4145030416, 4122499795, 4099087445, 4075675095, 4051720650,
        4027244102, 4002647651, 3977569171, 3952028425, 3926487680, 3900219633, 3873614690,
        3846886964, 3819217823, 3791548682, 3763460881, 3734727543, 3705994204, 3676267903,
        3646470367, 3616189591, 3585327856, 3554466122, 3522921743, 3490995811, 3459069879,
        3427143947, 3395218016, 3363292084, 3331366152, 3299440220, 3267514288
    ),
    61: (
        4772250216, 4734102171, 4722001959, 4710880418, 4693888574, 4684140659, 4674115608,
        4664090557, 4654065506, 4644040455, 4634015404, 4623990353, 4613965301, 4602937745,
        4592539079, 4581511523, 4572593851, 4568583831, 4564573810, 4560563790, 4555973539,
        4550961013, 4545948488, 4540935962, 4535923437, 4530910911, 4525898386, 4520885860,
        4514945796, 4508930765, 4502915735, 4496900704, 4490885673, 4484870643, 4478855612,
        4472840581, 4466441824, 4459424288, 4452406752, 4445389217, 4438371681, 4431354145,
        4424336609, 4417319074, 4410301538, 4402427606, 4394407565, 4386387524, 4378367484,
        4370347443, 4362327402, 4354307361, 4346287320, 4337533591, 4328511045, 4319488499,
        4310465953, 4301443407, 4292420861, 4283398315, 4274375769, 4264770966, 4254745915,
        4244720864, 4234695813, 4224670762, 4214645711, 4204604499, 4193576943, 4182361417
    ),
}


def prices_to_try():
    for item in PLAN.split():
        code, count = map(int, item.split(","))
        assert code and count > 0
        for _ in range(count):
            yield code


schedule = prices_to_try()


def sharp(p, m, e, f, free, width, scores, floor):
    # Include the case of at most one positive direction.
    best = max(ordered(p, m, 0)[e], floor)
    s0, s1, s2 = map(max, scores)
    pair = e * weight(p, 2)
    # Base 100 digits from low to high: outgoing numerator,
    # incoming numerator, lower bound on forbidden endpoints.
    rate = 0
    if p == 62:
        rate = boost(e)
    if p == 63:
        rate = boost(f) * 100 + up(e) + 10000 * (f if boost(f) > 32 else 0)
    if p == 64:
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
            p, m, e, width + 10 * (p == 63 and not rough and not (f <= 21 and e > 37)),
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
    if f and not 61 <= p <= 67:
        return general(p)
    width = (5 if p == 67 else 3) if f else 1
    best = 0
    if p in FLOORS and f < len(FLOORS[p]):
        best = FLOORS[p][f] * comb(N, 65) * factorial(m) // 10**11
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e if p <= 65 else e + f)
        scores = [[adjmax(p, m, g, j) if g or j else free for j in range(width)] for g in range(3)]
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


def upper():
    assert tuple(TRANSFER) == tuple(range(60, 66))
    assert all(0 < x <= 32 for x in TRANSFER.values())
    assert all(32 <= boost(e) <= 64 and 25 <= up(e) <= 64 for e in range(N + 1))
    for p in TRANSFER:
        assert all(weight(p + 2, s) % 32 == 0 for s in range(2, N - p - 2))
    endpoints()
    # Compute each retained layer once. Release its auxiliary tables before
    # entering the next layer. No general child returns to a smaller depth.
    for p in reversed(range(61, 68)):
        top = N - p if p < 67 else 2 * (N - p)
        for f in range(top + 1):
            general(p, f)
            if p in (63, 64) and f in (8, 16, 24, 32, 40, 48, 56):
                ranked.cache_clear()
                charge_at.cache_clear()
        for fn in (by_degree, ranked, charge_at, limited, score_grid):
            fn.cache_clear()
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )


    assert next(schedule, None) is None
    assert total * 125000000 == 567108122365115775705969540876706044790024287 * factorial(N)
    assert cases == (
        4536864978920926205647756327013648358,
        1890016908457089532576225485449259681,
        1076309185972395033938230000602870183,
    )
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 62 * 10**21 <= lo == 62432670497254934446080 <= hi
    assert lo**24 > 15120**N
    sperner = comb(N, N // 2)
    assert sperner == 95067625827960698145584333020095113100
    assert 47722502159 * sperner < 10**12 * hi < 47722502160 * sperner
    assert 125 * hi < 6 * sperner
    print(json.dumps({"interval": [str(lo), str(hi)]}))
