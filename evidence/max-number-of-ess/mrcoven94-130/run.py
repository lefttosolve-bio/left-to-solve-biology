"""Exact finite ESS bounds for 127 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd

comb = cache(comb)

N = 127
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


def four(allowed, quotas):
    w = len(allowed)
    M4 = 14000000
    assert w in (7, 14) and M4 % w == 0
    assert M4 >= 2000**2 and (w + 4) * (4 * w) < 2000
    assert sum(quotas) == w - 3
    assert all((q + 1) * (2000 - w) * 4 > 2000 * (4 * q + 3) + 4 * w for q in quotas)
    grid = range(4 * w)
    bits = BITS[:4]

    def reward(i):
        return (quotas[i % 4] - min(quotas)) * (M4 // w)

    full = tuple(
        tuple(int(i == j) - M4 * ((i % 4 == j % 4) + (i // 4 == j // 4))
              + reward(i) + reward(j) for j in grid)
        for i in grid
    )
    keep = [i for i in grid if allowed[i // 4] & bits[i % 4]]
    A = tuple(tuple(full[i][j] for j in keep) for i in keep)
    for c in range(w - 1):
        perm = [i + 4 * ((i // 4 == c) - (i // 4 == c + 1)) for i in grid]
        assert sorted(perm) == list(grid)
        assert all(full[i][j] == full[perm[i]][perm[j]] for i in grid for j in grid)
    reps, counts = [], []
    for tree in combinations([u | v for u, v in combinations(bits, 2)], 3):
        reached = 1
        for _ in tree:
            for edge in tree:
                if reached & edge:
                    reached |= edge
        if reached != 15:
            continue
        labels = tuple(b for b, q in zip(bits, quotas) for _ in range(q)) + tree

        @cache
        def place(used):
            i = used.bit_count()
            if i == w:
                return 1, ()
            total = 0
            witness = ()
            for c, m in enumerate(allowed):
                if not (used >> c & 1) and labels[i] & m == labels[i]:
                    count, rest = place(used | (1 << c))
                    if count:
                        total += count
                        witness = (c,) + rest
            return total, witness

        ways, perm = place(0)
        place.cache_clear()
        assert sorted(perm) == list(range(w))
        for q in quotas:
            ways, rem = divmod(ways, factorial(q))
            assert rem == 0
        counts.append(ways)
        s = [i for i in grid if labels[i // 4] & bits[i % 4]]
        assert len(s) == w + 3
        z, det = stationary(full, s)
        assert sum(z) == det and all((x > 0) == (i in s) for i, x in enumerate(z))
        pay = [sum(row[j] * z[j] for j in s) for row in full]
        level = pay[s[0]]
        assert level < 0 and all(v == level if z[i] else v < level for i, v in enumerate(pay))
        moved = [z[4 * perm.index(i // 4) + i % 4] for i in keep]
        assert sum(moved) == det
        reps.append(primitive(moved, -level))
    assert len(reps) == 16
    if w == 14:
        assert len(A) == 42
        assert sorted(counts) == [845640] + [1250460] * 6 + [1485720] * 3 + [1618020] * 6
    else:
        assert len(A) == 28 and counts == [factorial(7)] * 16
    return A, reps, sum(counts)


def lower():
    x, xs, a = four((14,) * 5 + (13,) * 3 + (11,) * 3 + (7,) * 3, (2, 3, 3, 3))
    y, ys, b = block(57, *GAME57)
    z, zs, c = four((15,) * 7, (1,) * 4)
    A = (tuple(row + (0,) * 85 for row in x)
         + tuple((0,) * 42 + row + (0,) * 28 for row in y)
         + tuple((0,) * 99 + row for row in z))
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(v) is int for row in A for v in row)
    assert max(map(max, y)) < 0
    assert (len(xs), len(ys), len(zs)) == (16, 125, 16)
    assert a == 22513680 and c == 80640

    # Precompute the three contributions to each of the 127 payoffs.
    def products(reps, offset):
        for vec, cost in reps:
            entries = [(i + offset, v) for i, v in enumerate(vec) if v]
            yield vec, cost, [sum(row[i] * v for i, v in entries) for row in A]

    mid = list(products(ys, 42))
    last = list(products(zs, 99))
    for i, (x, u, px) in enumerate(products(xs, 0)):
        for j, (y, v, py) in enumerate(mid):
            z, w, pz = last[(i + j) % 16]
            l, m, r = v * w, u * w, u * v
            vec = [l * t for t in x] + [m * t for t in y] + [r * t for t in z]
            assert min(vec) == 0 and sum(t > 0 for t in vec) == 50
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
    if 55 <= p <= 70:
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
TRANSFER = {59: 18, 60: 32, 61: 32, 62: 32, 63: 24}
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
    if p == 60:
        a = 44
    if p == 62 and a and mode % 10 == 1:
        a = LOW
    if p == 63 and j:
        b = LOW if mode else TRANSFER[62]
    y = x - k * weight(p + 1, 2)
    bonus = 2 * min(3, units) * y
    if p >= 60 and a and 1 <= c <= 54 and (units < 6 or c <= 26):
        for d, v in limited(p, c, c if units == 6 else units):
            bonus = min(bonus, d * y + v)
    if a and 1 <= c <= 16:
        bonus = min(bonus, c * isolate_cap(p, g, j))
    if 61 <= p <= 63 and a and 1 <= c <= 16 and y:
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
    if p == 61 and j:
        u = min(units, 3)
        rate = 58 if mode == 2 else 56 if mode else 32
        bonus = 0 if not u else max(0, ((rate * u - 3 * 12) * bonus + rate * u - 1) // (rate * u))
    if p == 62 and j and mode >= 10 and a:
        if joint and mode == 11:
            return 4 * c * weight(p + 1, 4)
        u = min(units, 3)
        bonus = 0 if not u else max(0, ((a * u - 3 * 24) * bonus + a * u - 1) // (a * u))
    # Special joint calculation. Include outgoing compensation
    # in the occurrence prices for the links with j=0.
    if p == 62 and mode == 11 and joint and not j:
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
    if p == 61 and a and mode:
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
    a = (59 if p == 61 else 44 if p == 60 else TRANSFER.get(p, 0)) if g else 0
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
    score = cached_adjusted if p == 62 else adjusted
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
    t = 9 * z // 10 if a else z
    one, two = ranked(p, m, width, i, t, params, cut)
    c = m - e - a // 2
    if 1 <= c <= 12 and p in TRANSFER:
        t += (2 if p in (60, 61) else 1) * c * weight(p + 2, 2)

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
    iso = max(adjmax(p, m, 0, j, p == 63 and params[2] == 1) + 4 * t + w * j for j in range(width))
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
        v = LOW if p == 63 and f >= 59 else TRANSFER.get(p - 1, 0)
        indices = (
            (5 * v, 7 * v, 17 * v // 2, 10 * v, 13 * v, 6 * v, 4 * v, 11 * v // 2, 9 * v // 2)
            if v
            else (11,)
        )
        if p == 62 and 3 <= f <= 25:
            indices = tuple(range(120, 361, 16))
        mode = 0
        u = 0
        if p == 61:
            mode = 2 if e <= 25 else 1 if e <= 42 else 0
        if p == 62:
            mode = (10 if 3 <= f <= 25 else 0) + int(e >= 59)
            if 3 <= f <= 42:
                u = f
        if p == 63:
            mode = int(f >= 59)
        joint = 60 <= p <= 62 and c <= (14 if p == 62 else 17) and f <= 25 and not (p == 61 and mode)
        limit = c
        if (
            p == 59
            or p == 60
            and c > 54
            or p == 61
            and c >= 54
            or p == 62
            and c >= 35
            or p == 63
            and c >= 24
            or p not in TRANSFER
        ):
            limit = m - 2
        if p == 62 and u and c >= 14:
            u = 0
        params = (limit, joint, mode, u)
        cut = m + 2 * c - e // 2 if not a and p == 62 and mode == 11 else m + 2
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
    if f and not 59 <= p <= 65:
        return general(p)
    width = 1 + min(f, {59: 2, 60: 2, 61: 2, 62: 2, 63: 2, 64: 2, 65: 4}.get(p, 0))
    best = 0
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, (e if p <= 63 else e + f) if 58 <= p <= 64 else 0)
        scores = tuple(
            tuple(adjmax(p, m, g, j, p == 63 and f >= 59) if g or j else free for j in range(width))
            for g in range(3)
        )
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 58 <= p <= 65 and e >= 3:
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
    for p in range(61, 64):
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
    assert tuple(TRANSFER) == tuple(range(59, 64))
    assert all(0 < x <= 32 for x in TRANSFER.values())
    for p in TRANSFER:
        assert all(weight(p + 2, s) % 32 == 0 for s in range(2, N - p - 2))
    for p in (60, 61, 62, 63):
        for n in range(N - p - 2):
            assert max(ordered(p + 2, n, 0)) <= n * weight(p + 2, 2)
    # Discard the auxiliary tables when each retained layer is complete.
    for p in reversed(range(59, 66)):
        last = N - p + 1
        if p == 65:
            last += N - p + 2
        for f in range(last + 1):
            general(p, f)
            if p == 62 and f in (12, 25, 34):
                for fn in (by_degree, ranked, prefixes, charge_at):
                    fn.cache_clear()
        for fn in (by_degree, ranked, charge_at, prefixes, limited, allocation, cached_adjusted):
            fn.cache_clear()
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert total * 438332622 == factorial(N) * 257102577354240059169274239382187980973686723
    assert cases == (
        586546755706081258011579707116090440,
        270356919847206882086462360569551957,
        153374676344796789290468508129476338,
    )
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 17 * 10**21 <= lo == 18459680221669142937600 <= hi
    assert lo**24 > 15120**N
    sperner = comb(N, N // 2)
    assert sperner == 11975573020964041433067793888190275875
    assert 48978596237 * sperner < 10**12 * hi < 48978596238 * sperner
    assert 10000 * hi <= 495 * sperner
    print(json.dumps({"interval": [str(lo), str(hi)]}))
