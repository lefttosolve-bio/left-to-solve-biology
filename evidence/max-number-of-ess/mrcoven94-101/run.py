"""Exact finite ESS bounds for 100 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd

comb = cache(comb)

N = 100
T = 10**9
M = 10**42

Q49 = (3, 3, 2, 2, 2)
C49 = (7, 7, 11, 11, 19, 19, 13, 13, 21, 21, 25, 14, 22, 26, 26, 30)
DELTA49 = (796, 324, -248, -921, 49)
# For each mask, linear offsets in row order, then pair offsets
# in lexicographic order on the retained rows.
DATA49 = {
    7: ((0, -2802, 0), (207860, 209255, 208325)),
    11: ((0, -4563, 0), (216585, 217140, 214345)),
    19: ((0, -3105, 469), (204305, 206860, 205520)),
    13: ((0, -6007, -3635), (234760, 235315, 229980)),
    21: ((0, 469, 469), (206910, 206860, 205980)),
    25: ((0, -600, -1547), (217500, 216945, 214050)),
    14: ((0, -2072, 0), (236055, 234840, 231480)),
    22: ((0, 502, 785), (217075, 221185, 216145)),
    26: ((0, 2182, 1257), (217610, 218825, 214160)),
    30: ((0, -11691, -10436, -16785), (250000, 248300, 246500, 235560, 231450, 229215)),
}

Q51 = (3, 3, 3, 2, 2)
C51 = (7, 7, 11, 11, 19, 19, 13, 13, 21, 21, 25, 14, 14, 22, 22, 26, 28)
DELTA51 = (540, 620, -162, -1037, 39)
# For each mask, linear offsets in row order, then pair offsets
# in lexicographic order on the retained rows.
DATA51 = {
    7: ((0, -2717, -147), (206397, 207370, 207515)),
    11: ((0, -5219, -790), (219115, 218494, 216075)),
    19: ((0, -3010, -46), (205113, 206730, 205951)),
    13: ((0, -5986, -4811), (232711, 231708, 225621)),
    21: ((0, -186, 505), (209146, 209524, 208528)),
    25: ((0, -882, -2478), (225866, 224558, 222095)),
    14: ((0, -2868, -1545), (233594, 231978, 226037)),
    22: ((0, 581, 1248), (214580, 214645, 213656)),
    26: ((0, 2943, 1829), (217941, 213032, 209170)),
    28: ((0, 2469, 6694), (193501, 235120, 202033)),
}


def trees():
    # Orient away from row zero. Reverse order accumulates subtree totals.
    for edges in combinations(combinations(range(5), 2), 4):
        seen = {0}
        order = []
        for _ in range(4):
            for a, b in edges:
                if (a in seen) != (b in seen):
                    if b in seen:
                        a, b = b, a
                    order.append((a, b))
                    seen.add(b)
        if len(seen) == 5:
            yield order


def verify(A, s, size):
    n = len(A)
    assert len(set(s)) == len(s) == size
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

    # Recover det times the stationary distribution.
    z = [0] * n
    for k in reversed(range(size)):
        row = rows[k]
        rhs = det * row[-1] - sum(row[j] * z[s[j]] for j in range(k + 1, size))
        z[s[k]], rem = divmod(rhs, row[k])
        assert rem == 0
    z[b] = det - sum(z)
    assert sum(z) == det and min(z) >= 0
    assert all((z[i] > 0) == (i in s or i == b) for i in range(n))
    s.append(b)
    pay = [sum(row[j] * z[j] for j in s) for row in A]
    for i, value in enumerate(pay):
        if z[i]:
            assert value == pay[b]
        else:
            assert value < pay[b]
    assert pay[b] < 0
    d = gcd(*z, pay[b])
    return [v // d for v in z], -pay[b] // d


def block(n, QUOTA, COLUMNS, DELTA, DATA, expected):
    width = len(COLUMNS)
    Q = width * T
    assert width in (16, 17) and len(QUOTA) == len(DELTA) == 5
    assert sum(QUOTA) == width - 4 and set(DATA) == set(COLUMNS)
    assert all(0 < c < 32 for c in COLUMNS)
    for mask in DATA:
        copies = [i for i, x in enumerate(COLUMNS) if x == mask]
        assert max(copies) - min(copies) + 1 == len(copies)
    ROWS = tuple(tuple(i for i in range(5) if c >> i & 1) for c in COLUMNS)
    CELLS = tuple((c, i) for c, rows in enumerate(ROWS) for i in rows)
    X = tuple((q + 1) * T - T // 5 - d for q, d in zip(QUOTA, DELTA))
    L = {}
    D = {}
    for col, allowed in enumerate(ROWS):
        linear, pairs = DATA[COLUMNS[col]]
        assert len(linear) == len(allowed) and len(pairs) == comb(len(allowed), 2)
        for i, y in zip(allowed, linear):
            L[col, i] = y
            D[col, i, i] = 0
        for (i, j), y in zip(combinations(allowed, 2), pairs):
            D[col, i, j] = D[col, j, i] = T + y

    def entry(c, i, b, j):
        penalty = M * ((c == b) + (i == j))
        cost = D[c, i, j] if c == b else 0
        return (M // T) * (X[i] + X[j]) + L[c, i] + L[b, j] - width * (penalty + cost) - 10 * M

    @cache
    def leaves(mask, q):
        if not mask:
            return int(not any(q))
        c = mask.bit_length() - 1
        return sum(
            leaves(mask ^ (1 << c), q[:i] + (q[i] - 1,) + q[i + 1:])
            for i in ROWS[c] if q[i]
        )

    def representative(A, placement, mask):
        support = [(c, i) for c, a, b, _, _ in placement for i in (a, b)]
        q = QUOTA
        while mask:
            c = mask.bit_length() - 1
            mask ^= 1 << c
            for i in ROWS[c]:
                if q[i]:
                    left = q[:i] + (q[i] - 1,) + q[i + 1:]
                    if leaves(mask, left):
                        support.append((c, i))
                        q = left
                        break
        assert not any(q)
        return verify(A, sorted(CELLS.index(x) for x in support), width + 4)

    def options(tree):
        need = [x - T * q for x, q in zip(X, QUOTA)]
        choices = []
        for a, b in reversed(tree):
            y = need[b]
            assert T // 10 < y < T - T // 10
            need[a] -= T - y
            row = []
            for c, allowed in enumerate(ROWS):
                if c and COLUMNS[c] == COLUMNS[c - 1]:
                    continue
                if a in allowed and b in allowed:
                    # Scaled residual payoffs at the exact target margins.
                    g = {i: T * L[c, i] - (T - y) * D[c, i, a] - y * D[c, i, b]
                         for i in allowed}
                    gaps = tuple((i, g[a] - g[i]) for i in allowed if i != a and i != b)
                    row.append((c, a, b, g[b] - g[a], gaps))
            choices.append(row)
        assert need[0] == 0
        return reversed(choices)

    A = tuple(tuple(entry(c, i, b, j) for b, j in CELLS) for c, i in CELLS)
    assert len(A) == n and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert sum(X) == Q and all(T // 10 < (q + 1) * T - x < T // 3
                               for q, x in zip(QUOTA, X))
    assert max(map(abs, L.values())) < T and max(map(abs, D.values())) < 2 * T
    assert all(d > 0 for (c, i, j), d in D.items() if i != j)
    assert 50 * max(map(abs, DELTA)) < T
    assert M % T == 0 and T % 5 == 0 and 6 * T * 10**30 < M
    assert 22 * 10 * Q < T * 10**15
    assert M > 2 * T * (21 * 22)**2
    assert 10 * 22 * 4 * T * Q < T * 10**15
    # Minimum within-column gap for any singleton choice.
    single = min(T * (L[c, i] - L[c, j] + D[c, i, j])
                 for c, i in CELLS for j in ROWS[c] if j != i)
    total = candidates = checked = 0
    groups = [sum(1 << i for i, x in enumerate(COLUMNS) if x == mask)
              for mask in COLUMNS]
    samples = {}
    patterns = accepted = 0
    for tree in trees():
        witnessed = False
        for pattern in product(*options(tree)):
            # Assign repeated masks in column order. Each edge can
            # choose any unused copy, with identical target gaps.
            placement = []
            mask = (1 << len(COLUMNS)) - 1
            mult = 1
            for c, a, b, diff, gaps in pattern:
                copies = groups[c] & mask
                if not copies:
                    break
                mult *= copies.bit_count()
                bit = copies & -copies
                mask -= bit
                placement.append((bit.bit_length() - 1, a, b, diff, gaps))
            if len(placement) < 4:
                continue
            ways = mult * leaves(mask, QUOTA)
            if not ways:
                continue
            candidates += ways
            patterns += 1
            u = [0] * 5
            for c, a, b, diff, gaps in placement:
                u[b] = u[a] + diff
            assert single - max(u) + min(u) > T
            worst = min(gap + u[i] - u[a]
                        for c, a, b, diff, gaps in placement for i, gap in gaps)
            assert abs(worst) > T
            if worst > 0:
                total += ways
                accepted += 1
                if not witnessed:
                    # Supplement the uniform gap checks with independent
                    # face solves stratified by degrees on the two quotas.
                    deg = [sum(i in e for e in tree) for i in range(5)]
                    key = (tuple(sorted(deg[:QUOTA.count(3)])), tuple(sorted(deg[QUOTA.count(3):])))
                    if key not in samples:
                        samples[key] = representative(A, placement, mask)
                    witnessed = True
        assert witnessed
        checked += 1
    assert len(samples) == 9
    assert max(map(max, A)) < 0
    assert checked == 125 and (patterns, accepted, candidates, total) == expected
    leaves.cache_clear()
    return A, tuple(samples.values()), total


def lower():
    left, xs, a = block(49, Q49, C49, DELTA49, DATA49, (11151, 10383, 408653704, 385472392))
    right, ys, b = block(51, Q51, C51, DELTA51, DATA51, (8910, 8278, 927645576, 871548440))
    A = (tuple(row + (0,) * 51 for row in left)
         + tuple((0,) * 49 + row for row in right))
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert len(xs) == len(ys) == 9
    for (x, u), (y, v) in product(xs, ys):
        z = [v * w for w in x] + [u * w for w in y]
        support = [i for i, w in enumerate(z) if w]
        assert min(z) == 0 and len(support) == 41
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
        # Use both estimates near the center. The vertex estimate alone is valid elsewhere.
        if 40 <= p <= 55:
            best = min(best, occurrences(p, m, h))
        out.append(e * weight(p, 2) + best)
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
TRANSFER = {45: 8, 46: 26, 47: 32, 48: 26, 49: 16}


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

    for d in ((4,) if slots >= 6 else (2, 3, 4)):
        cap = min(m - c, (6 - d) * slots // d)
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


def adjusted(p, g, j, k, x, units=6, c=51):
    a = TRANSFER.get(p, 0) if g else 0
    b = TRANSFER.get(p - 1, 0) if j else 0
    y = x - k * weight(p + 1, 2)
    bonus = 2 * min(3, units) * y
    if a and c and (units < 6 or c <= 15):
        for d, v in limited(p, c, c if units == 6 else units):
            bonus = min(bonus, d * y + v)
    if a and 1 <= c <= 12:
        bonus = min(bonus, 6 * c * max(ordered(p + 2, N - p - 2 - g - j, 0)))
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
    return x + (a * bonus - 6 * b * x + 191) // 192


@cache
def adjmax(p, m, g, j):
    row = ordered(p + 1, m - 1 - g - j, g)
    return max(adjusted(p, g, j, k, x) for k, x in enumerate(row))


@cache
def reduced(p, g, j, k, x, loss):
    # Replace the pair loss from exchanges by the larger of that
    # loss and the number of unavailable parent edges in the pair list.
    m = N - p - 1 - g - j
    h = max(0, k + g - 2)
    n = m - h
    old = (h + 1) // 2
    if n < 4 or loss <= old:
        return x
    cost = prices(p + 1, n)[0].get(2, 0)
    assert cost <= weight(p + 1, 4)
    available = occurrences(p + 1, m, h) - (loss - old) * cost
    return min(x, k * weight(p + 1, 2) + max(weight(p + 1, 3), available))


local_score = cache(adjusted)


@cache
def stronger(p, m, g, j, c):
    row = ordered(p + 1, m - 1 - g - j, g)
    best = []
    a = TRANSFER[p]
    b = TRANSFER.get(p - 1, 0) if j else 0
    for r in range(m + 3):
        # r is the enlarged rank cap R. The error for exceptional
        # triples is added to the incidence price in charge_at.
        loss = m - 3 - 2 * (g + j) - r
        value = 0
        for k in range(min(r + 1, len(row))):
            units = min(c, r + 3 - g - k)
            y = reduced(p, g, j, k, row[k], loss)
            val = local_score(p, g, j, k, y, units, c)
            if g == 2 and r == k:
                # One slot in the partner set. Linking at an isolate
                # rules out every other nonexceptional partner.
                size = m - 2 - g - k
                assert size >= 0
                bonus = a * c * size * weight(p + 2, 2)
                val = min(val, ((32 - b) * y + bonus + 31) // 32)
            value = max(value, val)
        best.append(value)
    return best


@cache
def by_degree(p, m, g, j, limit):
    if limit < 0:
        return stronger(p, m, g, j, -limit - 1)
    # Form maxima for a fixed forbidden degree before adding its price.
    row = ordered(p + 1, m - 1 - g - j, g)
    prefix = []
    value = 0
    ceiling = min(limit, 6)
    for k, x in enumerate(row):
        value = max(value, adjusted(p, g, j, k, x, ceiling, limit))
        prefix.append(value)
    prefix.extend([value] * (m + 3 - len(prefix)))
    if p in TRANSFER and ceiling > 1:
        for r in reversed(range(m + 3)):
            end = max(0, r + 4 - g - ceiling)
            value = prefix[end - 1] if end else 0
            for k in range(end, min(r + 1, len(row))):
                value = max(value, adjusted(p, g, j, k, row[k], r + 3 - g - k, limit))
            prefix[r] = value
    return prefix


@cache
def prefixes(p, m, width, i, limit):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        best = by_degree(p, m, g, 0, limit).copy()
        for j in range(1, width):
            price = j * w
            for r, x in enumerate(by_degree(p, m, g, j, limit)):
                best[r] = max(best[r], x + price)
        scores.append(best)
    return scores


@cache
def ranked(p, m, width, i, t, limit):
    scores = []
    for base in prefixes(p, m, width, i, limit):
        prefix = base.copy()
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
    limit = m - e - a // 2 if p in TRANSFER else 51
    pen = 0
    if 47 <= p <= 48 and limit <= 5 and a <= 4:
        pen = 8 * weight(p + 1, 4) + limit * weight(p + 2, 2)
        # Negative cache keys encode the refined calculation for c isolates.
        limit = -limit - 1
    one, two = ranked(p, m, width, i, t, limit)
    t += pen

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
        v = TRANSFER.get(p - 1, 0)
        indices = (5 * v, 7 * v, 10 * v, 13 * v, 6 * v, 4 * v, 11 * v // 2, 9 * v // 2) if v else (11,)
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
    if f and not 46 <= p <= 51:
        return general(p)
    width = 1 + min(f, {46: 2, 47: 2, 48: 2, 49: 2, 50: 2, 51: 4}.get(p, 0))
    best = 0
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e if p <= 49 else e + f)
        scores = [
            [adjmax(p, m, g, j) if g or j else free
             for j in range(width)]
            for g in range(3)
        ]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 45 <= p <= 51 and e >= 3:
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
    assert tuple(TRANSFER) == tuple(range(45, 50))
    assert all(0 < x <= 32 for x in TRANSFER.values())
    for p in TRANSFER:
        assert all(weight(p + 2, s) % 32 == 0 for s in range(2, N - p - 2))
    for p in (47, 48):
        for n in range(N - p - 2):
            assert max(ordered(p + 2, n, 0)) <= n * weight(p + 2, 2)
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )

    assert 177137514983520 * total == 1123198535653690724209771550740113391862909 * factorial(N)
    assert cases == (6340828117399002529670279683, 1249161317511831659042265497,
                     744540512312736378832238975)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 330000000000000000 <= lo == 335957861910668480 <= hi
    assert lo**24 > 15120**N
    sperner = comb(N, 50)
    assert sperner == 100891344545564193334812497256
    assert 628480881 * sperner < 10**10 * hi < 628480882 * sperner
    assert 1000 * hi < 63 * sperner
    print(json.dumps({"interval": [str(lo), str(hi)]}))
