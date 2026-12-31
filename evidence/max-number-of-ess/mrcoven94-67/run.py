"""Exact finite ESS bounds for 65 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial

comb = cache(comb)

N = 65
BITS = (1, 2, 4, 8, 16)
Q = (4, 4, 3, 3, 3)
COLUMNS = (7, 7, 7, 7, 13, 13, 13, 14, 14, 19, 19, 19, 19, 19, 25, 25, 26, 26, 28, 30, 30)
D = (2850, 2850, -1650, -2400, -1650)
DATA = {
    7: ((-44813, -40313, 0, 0, -40313, 0, 0, 0, 0, 0), (114000, 92687, 150000, 0, 0)),
    13: ((0, -4313, -1313, 0, 0, 0, 0, -17063, 0, 0), (150000, 0, 150000, 120000, 0)),
    14: ((0, 0, 0, 0, -4313, -1313, 0, -17063, 0, 0), (0, 128687, 150000, 120000, 0)),
    19: ((-44812, 0, 0, -44813, 0, 0, -44813, 0, 0, 0), (-128688, -150000, 0, 0, -101688)),
    25: ((0, 0, -22313, -17813, 0, 0, 0, 0, 0, -33563), (150000, 0, 0, 150000, 150000)),
    26: ((0, 0, 0, 0, 0, -22313, -17813, 0, 0, -33563), (0, 128688, 0, 150000, 150000)),
    28: ((0, 0, 0, 0, 0, 0, 0, 21937, 12437, 21437), (0, 0, -104000, -95000, -150000)),
    30: ((0, 0, 0, 0, 124750, 120250, 150000, 60937, 92937, 101937), (0, 150000, -150000, -102000, 3500)),
}
L = 10**10
R = 10**15
M = 21 * L * 10 * R**2
TARGET = tuple(q * L + 4 * (L // 5 - d) for q, d in zip(Q, D))
ROWS = range(5)
COLS = range(21)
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
        return M // (21 * L) * TARGET[i % 5] + DATA[COLUMNS[i // 5]][1][i % 5]

    def entry(i, j):
        v = reward(i) + reward(j) - M * (i % 5 == j % 5)
        if i // 5 == j // 5:
            v -= M + 21 * penalty(COLUMNS[i // 5])[i % 5][j % 5]
        return v
    return tuple(tuple(entry(i, j) for j in cells) for i in cells)


def layout(tree):
    # Orient the row tree away from zero. Work in units of 1/(21 L).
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
    assert len(set(s)) == len(s) == 25
    verify(A, s, keep)


def lower():
    assert len(COLUMNS) == 21 and all(0 < c < 32 and 3 <= c.bit_count() <= 4 for c in COLUMNS)
    assert Q == (4, 4, 3, 3, 3) and L % 5 == 0
    assert len(D) == 5 and sum(D) == 0 and sum(TARGET) == 21 * L
    for q, t in zip(Q, TARGET):
        assert abs(5 * t - (5 * q + 4) * L) * 20000 <= 105 * L
        assert (q + 1) * 5 * (20000 - 21) > (5 * q + 4) * 20000 + 210
    assert 2 * 26 * 105 < 20000 <= R
    assert M % (21 * L) == 0 and M >= 50 * L * R**2
    assert M > 42 * L * 25 * 26 and 20 * 26 * 21 * L < R
    keep = [i for i in range(105) if COLUMNS[i // 5] & BITS[i % 5]]
    A = matrix(keep)
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    table = singleton_table()
    assert len(table) == comb(21, 4)
    pairs = [u | v for u, v in combinations(BITS, 2)]
    eligible = {e: [j for j in COLS if e & COLUMNS[j] == e] for e in pairs}
    counts = [0] * 6
    totals = [0] * 6
    classes = trees = 0
    for tree in combinations(pairs, 4):
        steps = layout(tree)
        if steps is None:
            continue
        trees += 1
        seen = {}
        checked = False
        for cols in product(*(eligible[e] for e in tree)):
            free = (1 << cols[0]) | (1 << cols[1]) | (1 << cols[2]) | (1 << cols[3])
            if free not in table:
                continue
            types = tuple(COLUMNS[j] for j in cols)
            if types not in seen:
                seen[types] = gaps(steps, types).bit_count()
            bad = seen[types]
            counts[bad] += 1
            totals[bad] += table[free]
            if not checked and bad == 0:
                witness(A, keep, tree, cols)
                checked = True
        classes += len(seen)
        assert checked
    assert (trees, classes) == (125, 5808)
    assert counts == [202190, 11830, 248, 0, 0, 0]
    assert totals == [231070141600, 12257810600, 243088920, 0, 0, 0]
    return totals[0]


def verify(A, s, keep):
    n = len(A)
    support = s
    full = A
    groups = [s[:4], s[4:8]] + [s[i:i + 3] for i in range(8, 17, 3)] + [[i] for i in s[17:]]
    # Solve for group totals. The shift within each group is recovered below.
    A = [[sum(full[i][j] for i in g for j in h) * (144 // (len(g) * len(h)))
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
            active[i] = (12 // len(group)) * (
                M * val + det * (len(group) * shift - sum(u))
            )
    z = active
    assert sum(z) == 12 * M * det
    assert all(z[i] > 0 if i in support else z[i] == 0 for i in range(n))
    b = support[-1]
    pay = [sum(row[j] * z[j] for j in support) for row in full]
    assert all(v == pay[b] if z[i] else v < pay[b] for i, v in enumerate(pay))


def singleton_table():
    # Group columns of the same mask, retaining their labeling factors.
    types = sorted(set(COLUMNS))
    start = tuple(COLUMNS.count(t) for t in types)
    dp = {start: 1}
    for b, q in zip(BITS, Q):
        eligible = [i for i, t in enumerate(types) if t & b]
        nxt = {}
        for state, ways in dp.items():
            pool = [i for i in eligible for _ in range(state[i])]
            for choice in combinations(pool, q):
                left = list(state)
                for i in choice:
                    left[i] -= 1
                key = tuple(left)
                nxt[key] = nxt.get(key, 0) + ways
        dp = nxt
    table = {}
    for free in combinations(range(21), 4):
        masks = [COLUMNS[i] for i in free]
        key = tuple(masks.count(t) for t in types)
        copies = 1
        for n, k in zip(start, key):
            copies *= comb(n, k)
        ways, rem = divmod(dp.get(key, 0), copies)
        assert ways > 0 and rem == 0
        table[sum(1 << i for i in free)] = ways
    return table

RATES = {29: 11, 30: 21}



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
        cost, excess = prices(p, N - p - 1)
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
        extra = occurrences(p, m, h)
        out.append(e * weight(p, 2) + min(extra, best))
    return tuple(out)


def cycle_score(m, e, two):
    best = 0
    c = m - e
    for h in range(e // 2 + 1):
        pos = e - h
        # Start with n_l = l + 1. Saturating at l adds one to the
        # negative cap and changes only nonnegative rank l + 1.
        value = sum(two[m - 3 - l] for l in range(1, h + 1))
        value += sum(two[max(0, c - 1 + min(h, max(0, r - 2)))]
                     for r in range(1, pos + 1))
        skip, take = 0, 0
        for l in range(2, h + 1):
            gain = two[m - 2 - l] - two[m - 3 - l]
            if l < pos:
                gain += two[c + l - 1] - two[c + l - 2]
            if l == pos - 1:
                skip, take = max(skip, take), 0
            else:
                skip, take = max(skip, take), skip + gain
        best = max(best, value + (take if h == pos else max(skip, take)))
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
        # Split the h negative coordinates by their pair degrees.
        for d in range(max(0, h - b), min(a, h) + 1):
            high = b - (h - d)
            needs = []
            for k in range(1, h + 1):
                edges = k + max(0, k - d)
                needs.append(max(1 + int(k > d), (edges + 1) // 2, edges - high))
            if needs and needs[-1] > pos:
                continue
            neg = [max(0, m - 2 - n) for n in needs]
            nonneg = [max(0, bisect_left(needs, r) + c - 1) for r in range(1, pos + 1)]
            cases.append((neg, d, nonneg))
    return cases


@cache
def adjust(p, j, k, x, g, rebate=0):
    z = weight(p + 1, 2)
    # Charge larger child members extra at endpoints of current pairs.
    # Discount the return visits to endpoints of preceding pairs.
    extra = (RATES.get(p, 0) - rebate) * (x - k * z) if g else 0
    saving = RATES.get(p - 1, 0) * x if j else 0
    return x + (extra - saving + 59) // 60


@cache
def bound(p, m, g, j):
    return max(adjust(p, j, k, x, g) for k, x in enumerate(ordered(p + 1, m - 1 - g - j, g)))


@cache
def ranked(p, m, width, i, t, rebate):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        rows = [ordered(p + 1, m - 1 - g - j, g) for j in range(width)]
        # Maximize over j first, then sweep the prefix and suffix of k.
        peak = [max(adjust(p, j, k, row[k], g, rebate) + w * j for j, row in enumerate(rows) if k < len(row))
                for k in range(len(rows[0]))]
        prefix = [max(peak[:r + 1]) for r in range(m)]
        for r in reversed(range(len(peak) - 1)):
            prefix[r] = max(prefix[r], prefix[r + 1] - t)
        scores.append(prefix)
    return scores


@cache
def charge_at(p, m, e, width, a, i):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = z if not a else 3 * z // 4
    isolates = m - e - a // 2
    rebate = 2 if p == 30 and isolates <= 9 else 0
    one, two = ranked(p, m, width, i, t, rebate)

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted((one[r] - two[r] for r in caps), reverse=True)
        return sum(two[r] for r in caps) + sum(gains[:leaves])

    if a:
        cases = leaf_caps(m, e, a)
        charge = max(part(n, d) + part(u, a - d) for n, d, u in cases)
    else:
        charge = cycle_score(m, e, two)
    iso = max(bound(p, m, 0, j) + 4 * t + w * j for j in range(width))
    if rebate:
        # Pay the remainder on child members using only isolates.
        charge += (rebate * (m - isolates) * ordered(p + 1, isolates, 0)[0] + 59) // 60
    return charge + 3 * a * t, iso, w


def sharp(p, m, e, f, free, width, scores, floor):
    # Include the case of at most one positive direction.
    best = max(ordered(p, m, 0)[e], floor)
    base = 10 + 4 * RATES.get(p - 1, 0)
    prices = (0,) if width == 1 else tuple(
        base + d for d in (0, -10, -20, -30, -40, 10, 20, 30)
    )
    for b in reversed(range(max(0, 2 * e - m), e + 1)):
        a = 2 * (e - b)
        c = m - a - b
        # Ignore forbidden degrees to skip cases already covered.
        coarse = a * max(scores[1]) + b * max(scores[2]) + c * max(scores[0])
        if e * weight(p, 2) + coarse <= best:
            continue
        val = coarse
        for i in prices:
            charge, iso, w = charge_at(p, m, e, width, a, i)
            val = min(val, charge + c * max(iso, free) - 2 * f * w)
            if e * weight(p, 2) + val <= best:
                break
        best = max(best, e * weight(p, 2) + val)
    return best


@cache
def general(p, f=0):
    # Only a vertex incident to neither graph needs general recursion.
    # Retain just the preceding pair graph at depths 30 through 34.
    m = N - p
    if m <= 2:
        return 0
    if f and not 30 <= p <= 34:
        return general(p)
    width = 1 + min(f, 2)
    best = 0
    for e in reversed(range(min(m, comb(m, 2) - f) + 1)):
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e)
        scores = [
            [bound(p, m, g, j) if g or j else free
             for j in range(width)]
            for g in range(3)
        ]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 29 <= p <= 33 and e >= 3:
            value = min(value, sharp(p, m, e, f, free, width, scores, best))
        best = max(best, value)
    return best


def upper():
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert 9163476000 * total == 3306508258755773100374139997 * factorial(N)
    assert cases == (360835588891788781, 882376020336780, 504013379305805)
    return max(1, *cases)

if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 230000000000 <= lo <= hi and lo**24 > 15120**N
    assert comb(N, 32) == 3609714217008132870
    assert 10 * hi < comb(N, 32)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
