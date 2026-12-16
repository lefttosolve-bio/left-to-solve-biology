"""Exact finite ESS bounds for 98 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd

comb = cache(comb)
N = 98
T = 10**9
Q = 16 * T
M = 10**42
BITS = (1, 2, 4, 8, 16)
QUOTA = (3, 3, 2, 2, 2)
COLUMNS = (7, 7, 11, 11, 19, 19, 13, 13, 21, 21, 25, 14, 22, 26, 26, 30)
DELTA = (796, 324, -248, -921, 49)
# For each mask, linear offsets in row order, then pair offsets
# in lexicographic order on the retained rows.
DATA = {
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
    return -16 * M + (M // T) * (X[i] + X[j]) + L[c, i] + L[b, j] - 16 * (penalty + cost)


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


@cache
def leaves(mask, q):
    if not mask:
        return int(not any(q))
    c = mask.bit_length() - 1
    return sum(leaves(mask ^ (1 << c), q[:i] + (q[i] - 1,) + q[i + 1 :]) for i in ROWS[c] if q[i])


def representative(A, placement, mask):
    support = [(c, i) for c, a, b, _, _ in placement for i in (a, b)]
    q = QUOTA
    while mask:
        c = mask.bit_length() - 1
        mask ^= 1 << c
        for i in ROWS[c]:
            if q[i]:
                left = q[:i] + (q[i] - 1,) + q[i + 1 :]
                if leaves(mask, left):
                    support.append((c, i))
                    q = left
                    break
    assert not any(q)
    return verify(A, sorted(CELLS.index(x) for x in support))


def options(tree):
    need = [x - T * q for x, q in zip(X, QUOTA)]
    choices = []
    for a, b in reversed(tree):
        y = need[b]
        assert T // 10 < y < T - T // 10
        need[a] -= T - y
        row = []
        for c, allowed in enumerate(ROWS):
            if a in allowed and b in allowed:
                # Scaled residual payoffs at the exact target margins.
                g = {i: T * L[c, i] - (T - y) * D[c, i, a] - y * D[c, i, b] for i in allowed}
                gaps = tuple((i, g[a] - g[i]) for i in allowed if i != a and i != b)
                row.append((c, a, b, g[b] - g[a], gaps))
        choices.append(row)
    assert need[0] == 0
    return reversed(choices)


def block():
    A = tuple(tuple(entry(c, i, b, j) for b, j in CELLS) for c, i in CELLS)
    assert len(COLUMNS) == 16 and len(QUOTA) == 5 and sum(QUOTA) == 12
    assert len(A) == 49 and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert sum(X) == Q and all(T // 10 < (q + 1) * T - x < T // 3 for q, x in zip(QUOTA, X))
    assert max(map(abs, L.values())) < T and max(map(abs, D.values())) < 2 * T
    assert all(d > 0 for (c, i, j), d in D.items() if i != j)
    assert 50 * max(map(abs, DELTA)) < T
    assert M % T == 0 and T % 5 == 0 and 6 * T * 10**30 < M
    assert 21 * 10 * Q < T * 10**15
    assert M > 2 * T * (20 * 21) ** 2
    assert 10 * 21 * 4 * T * Q < T * 10**15
    # Minimum within-column gap for any singleton choice.
    single = min(T * (L[c, i] - L[c, j] + D[c, i, j]) for c, i in CELLS for j in ROWS[c] if j != i)
    total = candidates = checked = 0
    samples = {}
    by_shape = {}
    for tree in trees():
        degree = tuple(sum(i in e for e in tree) for i in range(5))
        counts = by_shape.setdefault(tuple(sorted(degree)), [0, 0])
        witnessed = False
        for placement in product(*options(tree)):
            bits = {1 << e[0] for e in placement}
            if len(bits) < 4:
                continue
            mask = 65535 - sum(bits)
            ways = leaves(mask, QUOTA)
            if not ways:
                continue
            counts[0] += ways
            candidates += ways
            u = [0] * 5
            for c, a, b, diff, gaps in placement:
                u[b] = u[a] + diff
            assert single - max(u) + min(u) > T
            worst = min(gap + u[i] - u[a] for c, a, b, diff, gaps in placement for i, gap in gaps)
            assert abs(worst) > T
            if worst > 0:
                counts[1] += ways
                total += ways
                if not witnessed:
                    # Supplement the uniform gap checks with independent
                    # face solves stratified by degrees on the two quotas.
                    deg = degree
                    key = (tuple(sorted(deg[:2])), tuple(sorted(deg[2:])))
                    if key not in samples:
                        samples[key] = representative(A, placement, mask)
                    witnessed = True
        assert witnessed
        checked += 1
    assert len(samples) == 9
    assert checked == 125 and candidates == 408653704
    assert total == 385472392
    assert sorted(by_shape.values()) == [
        [13277300, 13277300],
        [190148436, 183587038],
        [205227968, 188608054],
    ]
    leaves.cache_clear()
    return A, samples.values(), total


def verify(A, s):
    n = len(A)
    assert len(set(s)) == len(s) == 20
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
    d = gcd(*z, -pay[b])
    return [v // d for v in z], -pay[b] // d


def lower():
    block_matrix, samples, count = block()
    zero = (0,) * 49
    A = tuple(row + zero for row in block_matrix) + tuple(zero + row for row in block_matrix)
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(v) is int for row in A for v in row)
    assert max(map(max, block_matrix)) < 0
    for (x, a), (y, b) in product(samples, repeat=2):
        z = [b * v for v in x] + [a * v for v in y]
        active = [i for i, v in enumerate(z) if v]
        assert min(z) == 0 and len(active) == 40
        for i, row in enumerate(A):
            pay = sum(row[j] * z[j] for j in active)
            assert pay == -a * b if z[i] else pay < -a * b
    return count**2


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
    rows = [ordered(p + 1, m - 1 - j, j) for j in range(3)]
    scores = tuple([max(row)] for row in rows)
    out = []
    for e in range(min(m - int(b > 0), comb(m, 2)) + 1):
        h = max(0, e + b - 2)
        best = allocation(m, e, 0, b > 0, scores)
        # Use both estimates near the center. The vertex estimate alone is valid elsewhere.
        if 39 <= p <= 54:
            best = min(best, occurrences(p, m, h))
        out.append(e * weight(p, 2) + best)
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
TRANSFER = {44: 8, 45: 26, 46: 32, 47: 27, 48: 21, 49: 14}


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

    for d in (2, 3, 4) if slots < 6 else (3, 4):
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


def adjusted(p, g, j, k, x, units=6, c=60, rate=0, leaves=False):
    a = TRANSFER.get(p, 0) if g else 0
    # Unranked estimates may use the largest outgoing and smallest
    # incoming transfer. Ranked estimates use the actual edge count.
    if a and p == 46:
        a = rate or 60
    b = TRANSFER.get(p - 1, 0) if j else 0
    if p == 47 and c < 20 and g and leaves <= 2:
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
    if p in (46, 47) and g == 2 and units == 1 and c >= 2 and not leaves:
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
    units = min(c, units)
    bonus = 2 * min(3, units) * y
    if a and c and units < 6 and y:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if p == 47 and a and c <= 16 and c >= 6 and units == 6 and y:
        for d, v in limited(p, c, c):
            bonus = min(bonus, d * y + v)
    if a and 1 <= c <= 12 and y:
        bonus = min(bonus, 6 * c * max(ordered(p + 2, N - p - 2 - g - j, 0)))
    if a and units == 1 and c and y:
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
    if p == 47 and j and rate > 32:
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

    def entry(k, units):
        return adjusted(p, g, j, k, row[k], units, limit, rate, leaves)

    prefix = []
    value = 0
    for k in range(len(row)):
        value = max(value, entry(k, 6))
        prefix.append(value)
    prefix.extend([value] * (N - p + 3 - len(prefix)))
    if p in TRANSFER:
        for r in reversed(range(len(prefix))):
            end = max(0, r - g - 2)
            value = prefix[end - 1] if end else 0
            for k in range(end, min(r + 1, len(row))):
                value = max(value, entry(k, r + 3 - g - k))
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
    t = 3 * z // 2 if a == 0 and p == 46 else z if a == 0 else 4 * z // 5
    limit = m - e - a // 2 if p in TRANSFER else 60
    flag = min(4, a) if p in (46, 47) else 0
    if p == 46 and a:
        flag = 2
    one, two = ranked(p, m, width, i, t, limit, rate, flag)

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted((one[r] - two[r] for r in caps), reverse=True)
        return sum(two[r] for r in caps) + sum(gains[:leaves])

    # Saturations in the negative prefixes cannot be consecutive.
    if p == 47 and 2 <= a <= e // 2:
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


def boost(e):
    return 60 if 3 <= e <= 7 else 48 if 8 <= e <= 14 else 32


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
        if p == 47 and 3 <= f <= 14:
            indices = (160, 176, 192, 208, 224, 240, 256, 288)
        if p == 48:
            indices += (15 * v,)
        for i in indices if width > 1 else (0,):
            charge, iso, w = charge_at(
                p, m, e, width, a, i, boost(e) if p == 46 else boost(f) if p == 47 else 0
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
    if f and not 45 <= p <= 51:
        return general(p)
    width = (5 if p == 51 else 3) if f else 1
    best = 0
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e if p <= 49 else e + f)
        scores = [[adjmax(p, m, g, j) if g or j else free for j in range(width)] for g in range(3)]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 44 <= p <= 51 and e >= 3:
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
    assert tuple(TRANSFER) == tuple(range(44, 50))
    assert all(0 < x <= 32 for x in TRANSFER.values())
    assert all(32 <= boost(e) <= 60 for e in range(N + 1))
    for p in TRANSFER:
        assert all(weight(p + 2, s) % 32 == 0 for s in range(2, N - p - 2))
    # Compute each retained layer once. Release its auxiliary tables before
    # entering the next layer. No general child returns to a smaller depth.
    for p in reversed(range(45, 52)):
        top = N - p if p < 51 else 2 * (N - p)
        for f in range(top + 1):
            general(p, f)
        for fn in (by_degree, ranked, charge_at, limited):
            fn.cache_clear()
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )

    d = gcd(total, factorial(N))
    assert total // d == 2569110717677773236314604319070584710230989
    assert factorial(N) // d == 1575616710096000
    assert cases == (
        1630542949446912830194407298,
        310291908869418698419736977,
        185526019931601411230546474,
    )
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 130000000000000000 <= lo == 148588964994201664 <= hi
    assert lo**24 > 15120**N
    assert comb(N, 49) == 25477612258980856902730428600
    assert 1000 * hi < 64 * comb(N, 49)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
