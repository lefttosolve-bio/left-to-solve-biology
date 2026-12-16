"""Exact finite ESS bounds for 72 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial

comb = cache(comb)

N = 72
BITS = (1, 2, 4, 8, 16)
Q = (4, 4, 4, 4, 4)
COLUMNS = (7, 7, 11, 11, 13, 13, 14, 14, 14, 14, 19, 19, 19, 21, 21, 21, 22, 22, 25, 25, 26, 26, 28, 28)
D = (-1650, 2059, 1593, -474, -1528)
DATA = {
    7: ((3405, 142, 0, 0, 1682, 0, 0, 0, 0, 0), (60000, 44919, 40135, 0, 0)),
    11: ((19470, 0, 12071, 0, 0, 20291, 0, 0, 0, 0), (60000, 56949, 0, 55490, 0)),
    13: ((0, 18628, 11230, 0, 0, 0, 0, 20959, 0, 0), (60000, 0, 60000, 60000, 0)),
    14: ((0, 0, 0, 0, -1236, 831, 0, 1095, 0, 0), (0, 42000, 40135, 60000, 0)),
    19: ((42345, 0, 0, 32838, 0, 0, 42223, 0, 0, 0), (40520, 60000, 0, 0, 36324)),
    21: ((0, 44696, 0, 35189, 0, 0, 0, 0, 44919, 0), (33932, 0, 60000, 0, 29514)),
    22: ((0, 0, 0, 0, 1682, 0, 3304, 0, 405, 0), (0, 50757, 45973, 0, 60000)),
    25: ((0, 0, 46743, 60000, 0, 0, 0, 0, 0, 52966), (40419, 0, 0, 4905, 60000)),
    26: ((0, 0, 0, 0, 0, 18831, 18547, 0, 0, 11514), (0, 60000, 0, 60000, 60000)),
    28: ((0, 0, 0, 0, 0, 0, 0, 20959, 19378, 12345), (0, 0, 60000, 60000, 55054)),
}
L = 10**10
R = 10**15
M = 24 * L * 10 * R**2
TARGET = tuple(q * L + 4 * (L // 5 - d) for q, d in zip(Q, D))
ROWS = range(5)
COLS = range(24)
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
        return M // (24 * L) * TARGET[i % 5] + DATA[COLUMNS[i // 5]][1][i % 5]

    def entry(i, j):
        v = reward(i) + reward(j) - M * (i % 5 == j % 5)
        if i // 5 == j // 5:
            v -= M + 24 * penalty(COLUMNS[i // 5])[i % 5][j % 5]
        return v
    return tuple(tuple(entry(i, j) for j in cells) for i in cells)


def layout(tree):
    # Orient the row tree away from zero. Work in units of 1/(24 L).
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
            assert abs(gap) > 400 * L
            if gap > 0:
                bad |= 1 << (5 * t + k)
    return bad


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
    assert len(set(s)) == len(s) == 28
    verify(A, s, keep)


def lower():
    assert len(COLUMNS) == 24 and all(0 < c < 32 and c.bit_count() == 3 for c in COLUMNS)
    assert Q == (4, 4, 4, 4, 4) and L % 5 == 0
    assert len(D) == 5 and sum(D) == 0 and sum(TARGET) == 24 * L
    for q, t in zip(Q, TARGET):
        assert abs(5 * t - (5 * q + 4) * L) * 20000 <= 120 * L
        assert (q + 1) * 5 * (20000 - 24) > (5 * q + 4) * 20000 + 240
    assert 2 * 29 * 120 < 20000 <= R
    assert M % (24 * L) == 0 and M >= 50 * L * R**2
    assert M > 48 * L * 28 * 29 and 20 * 29 * 24 * L < R
    keep = [i for i in range(120) if COLUMNS[i // 5] & BITS[i % 5]]
    A = matrix(keep)
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert set(COLUMNS) == set(DATA)
    table = singleton_table()
    assert len(table) == comb(24, 4)
    pairs = [u | v for u, v in combinations(BITS, 2)]
    labels = {m: tuple(i for i in COLS if COLUMNS[i] == m) for m in DATA}
    eligible = {e: [m for m in DATA if e & m == e] for e in pairs}
    counts = [0] * 5
    totals = [0] * 5
    classes = trees = 0
    for tree in combinations(pairs, 4):
        steps = layout(tree)
        if steps is None:
            continue
        trees += 1
        checked = False
        for types in product(*(eligible[e] for e in tree)):
            # Take one representative and count ordered label choices.
            cols = []
            copies = 1
            for i, mask in enumerate(types):
                used = types[:i].count(mask)
                copies *= len(labels[mask]) - used
                if not copies:
                    break
                cols.append(labels[mask][used])
            if not copies:
                continue
            classes += 1
            bad = gaps(steps, types).bit_count()
            ways = table[sum(1 << j for j in cols)]
            counts[bad] += copies
            totals[bad] += copies * ways
            if not checked and bad == 0:
                witness(A, keep, tree, tuple(cols))
                checked = True
        assert checked
    assert (trees, classes) == (125, 10125)
    assert counts == [257622, 20882, 496, 0, 0]
    assert totals == [3836641767532, 302941617988, 6879176272, 0, 0]
    return totals[0]


def verify(A, s, keep):
    n = len(A)
    support = s
    full = A
    groups = [s[i:i + 4] for i in range(0, 20, 4)] + [[i] for i in s[20:]]
    # Solve for group totals. The shift within each group is recovered below.
    A = [[sum(full[i][j] for i in g for j in h) * (16 // (len(g) * len(h)))
          for h in groups] for g in groups]
    s = list(range(len(groups)))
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

    # Recover det times the vector of group totals.
    z = [0] * len(groups)
    for k in reversed(range(size)):
        row = rows[k]
        rhs = det * row[-1] - sum(row[j] * z[s[j]] for j in range(k + 1, size))
        z[s[k]], rem = divmod(rhs, row[k])
        assert rem == 0
    z[b] = det - sum(z)
    assert sum(z) == det and min(z) >= 0
    active = [0] * n
    for val, group in zip(z, groups):
        u = [DATA[COLUMNS[keep[i] // 5]][1][keep[i] % 5] for i in group]
        for i, shift in zip(group, u):
            active[i] = (4 // len(group)) * (
                M * val + det * (len(group) * shift - sum(u))
            )
    z = active
    assert sum(z) == 4 * M * det
    assert all(z[i] > 0 if i in support else z[i] == 0 for i in range(n))
    b = support[-1]
    pay = [sum(row[j] * z[j] for j in support) for row in full]
    assert all(v == pay[b] if z[i] else v < pay[b] for i, v in enumerate(pay))


def singleton_table():
    # Form a product of two degree-ten polynomials. Coefficients
    # count choices for labeled singleton columns, even for equal masks.
    @cache
    def half(masks):
        dp = {(0, 0, 0, 0, 0): 1}
        for mask in masks:
            nxt = {}
            for v, ways in dp.items():
                for i in ROWS:
                    if mask & BITS[i] and v[i] < Q[i]:
                        key = v[:i] + (v[i] + 1,) + v[i+1:]
                        nxt[key] = nxt.get(key, 0) + ways
            dp = nxt
        return dp

    @cache
    def coefficient(masks):
        left, right = half(masks[:10]), half(masks[10:])
        return sum(w * right.get(tuple(q - i for q, i in zip(Q, v)), 0)
                   for v, w in left.items())

    table = {}
    for free in combinations(COLS, 4):
        masks = tuple(COLUMNS[i] for i in COLS if i not in free)
        ways = coefficient(masks)
        assert ways > 0
        table[sum(1 << i for i in free)] = ways
    return table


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
        if p >= 29:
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
    cases = []
    b = e - a // 2
    c = m - a - b
    for h in range(a + b + 1):
        pos = a + b - h
        if min(2 * pos, pos + b) < e:
            continue
        # An upper bound on negative leaves relaxes both rank lists.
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
RATES = {32: (12, 0), 33: (23, 0), 34: (6, 24)}


@cache
def adjusted(p, g, j, k, x, slots=4):
    a, b = RATES.get(p, (0, 0)) if g else (0, 0)
    d, h = RATES.get(p - 1, (0, 0)) if j else (0, 0)
    pairs = k * weight(p + 1, 2)
    discount = (x * d + pairs * h) // 60
    if not (a + b):
        return x - discount
    # Each interior triple needs a first or last singleton occurrence.
    cap = N - p - 1 - g - j - max(0, k + g - 2)
    triples = min(x - pairs, max(0, 2 * cap - 4) * weight(p + 1, 3))
    other = x - pairs - triples
    if slots < 3:
        bonus = slots * (4 * (a + b) * triples + 3 * a * other)
    elif slots == 3:
        # At most two triples can consist entirely of eligible partners.
        pure = min(triples, 2 * weight(p + 1, 3))
        bonus = a * (9 * (x - pairs) + 3 * pure) + b * (8 * triples + 4 * pure)
    else:
        bonus = 12 * (a * (x - pairs) + b * triples)
    return x + (bonus + 719) // 720 - discount


@cache
def adjmax(p, m, g, j):
    row = ordered(p + 1, m - 1 - g - j, g)
    return max(adjusted(p, g, j, k, x) for k, x in enumerate(row))


@cache
def ranked(p, m, width, i, t, c):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        rows = [ordered(p + 1, m - 1 - g - j, g) for j in range(width)]
        # For each slot limit, optimize forbidden degree j, then
        # total triples k >= u with a penalty for k-u exceptions.
        peaks = []
        for slots in (range(1, 5) if p in RATES else (4,)):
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
        charge = max(part(n, a) for n in cases)
    else:
        charge = cycle_charge(m, e, two)
    iso = max(adjmax(p, m, 0, j) + 4 * t + w * j for j in range(width))
    return charge + 3 * a * t, iso, w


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
        if p - 1 in RATES:
            indices = [4 * sum(RATES[p - 1]) + off for off in (10, 6, 14, 2, -2, -6, -10, -14, 18, 22)]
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
    if f and not 33 <= p <= 37:
        return general(p)
    width = 1 + min(f, max(0, 2 * (p - max([32] + [v for v in RATES if v < p]))))
    best = 0
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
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
        if value > best and 32 <= p <= 36 and e >= 3:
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

    assert 2503247496750 * total == 98109961204882639913413715141441 * factorial(N)
    assert cases == (39193072731425928235, 13400174538367772242, 7930932194914776639)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 3800000000000 <= lo <= hi and lo**24 > 15120**N
    assert comb(N, 36) == 442512540276836779204
    assert 1000 * hi <= 89 * comb(N, 36)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
