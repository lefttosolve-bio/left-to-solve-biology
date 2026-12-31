"""Exact finite ESS bounds for 88 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial

comb = cache(comb)
N = 88
BITS = (1, 2, 4, 8, 16)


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


def verify(A, s):
    n = len(A)
    s = list(s)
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

    assert all(pay[i] == pay[b] if z[i] else pay[i] != pay[b] for i in range(n))
    assert pay[b] < 0
    return z, -pay[b], pay


def swaps(A, rows):
    cells = range(len(A))
    for c in range(len(A) // rows - 1):
        perm = [i + rows * ((i // rows == c) - (i // rows == c + 1)) for i in cells]
        assert sorted(perm) == list(cells)
        assert all(A[i][j] == A[perm[i]][perm[j]] for i in cells for j in cells)


def grid():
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
        z, cost, pay = verify(A, s)
        assert max(pay) == -cost and sum(p == -cost for p in pay) == 10
        reps.append((z, cost, pay))
    assert len(reps) == 16
    return A, reps, len(reps) * factorial(7)


Q = (3, 3, 3, 3, 4)
COLUMNS = (7, 11, 11, 13, 13, 19, 19, 21, 21, 22, 22, 22, 25, 25, 26, 26, 26, 28, 28, 28)
D = (-94, 54, 47, 0, -7)
H = (-4, -54, -357, 275, 120, 60, 66, 34, 57, 8)
L = 10000000
M = 20 * L * 100000000


def matrix(cells):
    dist = [[0] * 5 for _ in BITS]
    for (i, j), h in zip(combinations(range(5), 2), H):
        dist[i][j] = dist[j][i] = L + 5 * h
    reward = [M // (20 * L) * (L * q - 4 * d) for q, d in zip(Q, D)]
    return tuple(
        tuple(reward[i % 5] + reward[j % 5] - M - M * (i % 5 == j % 5)
              - (M + dist[i % 5][j % 5]) * (i // 5 == j // 5)
              for j in cells)
        for i in cells
    )


def restricted_grid():
    assert tuple(sorted(COLUMNS)) == COLUMNS
    assert len(COLUMNS) == 20 and len(Q) == len(D) == 5 and sum(Q) == 16
    keep = [i for i in range(100) if COLUMNS[i // 5] & BITS[i % 5]]
    A = matrix(keep)
    full = matrix(range(100))
    assert len(A) == 60 and A == tuple(zip(*A))
    assert full == tuple(zip(*full))
    assert all(type(x) is int for row in A for x in row)
    assert all(
        A[i][j] == full[u][v] for i, u in enumerate(keep) for j, v in enumerate(keep)
    )
    # Strict curvature on cycles and quantitative margin bounds.
    assert len(H) == 10 and sum(D) == 0 and max(map(abs, D)) <= 100
    assert all(abs(5 * h) < L for h in H)
    assert M % (20 * L) == 0 and 2 * L * 20000**2 <= M
    # Target row masses in units of 1/(20 L), with nominal values in 1/100.
    target = tuple(L * q + 4 * (L // 5 - d) for q, d in zip(Q, D))
    assert L % 5 == 0 and sum(target) == 20 * L
    for q, t in zip(Q, target):
        assert abs(5 * t - (5 * q + 4) * L) * 20000 <= 100 * L
        assert (q + 1) * 5 * (20000 - 20) > (5 * q + 4) * 20000 + 200
    assert 2 * 25 * 100 < 20000
    # Feasible comparison point. Four split columns form a star about row 0.
    leaves = (0, 0, 0, 2, 2, 1, 1, 2, 2, 1, 1, 4, 3, 4, 3, 3, 3, 4, 4, 4)
    y = [[0] * 5 for _ in COLUMNS]
    for j, r in enumerate(leaves):
        y[j][r] = L
    for j in (3, 5, 12, 13):
        r = leaves[j]
        y[j][r] = target[r] - Q[r] * L
        y[j][0] = L - y[j][r]
    assert tuple(map(sum, zip(*y))) == target
    for col, mask in zip(y, COLUMNS):
        assert min(col) >= 0 and sum(col) == L
        assert all(not x or b & mask for b, x in zip(BITS, col))
    swaps(full, 5)
    reps = []
    singles = tuple(b for b, q in zip(BITS, Q) for _ in range(q))
    table = singleton_table()
    assert set(table) == set(combinations(COLUMNS, 4))
    counts = [0, 0]
    totals = [0, 0]
    raw = [0, 0]
    for tree in trees(5):
        masks = singles + tree
        support = [i for i in range(100) if masks[i // 5] & BITS[i % 5]]
        assert len(support) == 24
        z, cost, pay = verify(full, support)
        forbidden = [0] * 20
        for i, value in enumerate(pay):
            if value > -cost:
                forbidden[i // 5] |= BITS[i % 5]
        assert not any(forbidden[:16])
        bad = sum(f.bit_count() for f in forbidden)
        assert bad <= 1
        counts[bad] += 1
        accepted, free = count(tree, forbidden[16:], table)
        totals[bad] += accepted
        raw[bad] += count(tree, (0,) * 4, table)[0] if bad else accepted
        # Realize one accepted placement in the actual 60-cell block.
        assert accepted > 0
        perm = place(free)
        index = [5 * perm[i // 5] + i % 5 for i in keep]
        assert len(set(index)) == 60
        u = [z[i] for i in index]
        assert sum(u) == sum(z)
        reps.append((u, cost, [pay[i] for i in index]))
    assert counts == [86, 39] and raw == [26359867584, 8778178736]
    assert totals == [26359867584, 6328455680]
    return A, reps, sum(totals)


def singleton_table():
    # Identical remaining masks share the computation. Columns stay labeled.
    @cache
    def fill(cols, q):
        if not cols:
            return int(not any(q))
        last = cols[-1]
        rest = cols[:-1]
        total = 0
        for r, b in enumerate(BITS):
            if q[r] and last & b:
                total += fill(rest, q[:r] + (q[r] - 1,) + q[r + 1:])
        return total

    table = {}
    for free in combinations_with_replacement(sorted(set(COLUMNS)), 4):
        cols = list(COLUMNS)
        if any(free.count(mask) > cols.count(mask) for mask in free):
            continue
        for mask in free:
            cols.remove(mask)
        table[free] = fill(tuple(cols), Q)
    assert min(table.values()) > 0
    fill.cache_clear()
    return table


def count(tree, forbidden, table):
    types = sorted(set(COLUMNS))
    choices = [[col for col in types if t & col == t and not f & col]
               for t, f in zip(tree, forbidden)]
    total = 0
    free = None
    # Assign distinct labeled columns to the four distinct edges.
    for masks in product(*choices):
        key = tuple(sorted(masks))
        if key not in table:
            continue
        mult = 1
        for j, mask in enumerate(masks):
            mult *= COLUMNS.count(mask) - masks[:j].count(mask)
        total += mult * table[key]
        if free is None:
            free = []
            for mask in masks:
                free.append(next(i for i, col in enumerate(COLUMNS)
                                 if mask == col and i not in free))
    return total, free


def place(free):
    # Map actual column numbers to representative column numbers.
    perm = [-1] * 20
    for t, j in enumerate(free, 16):
        perm[j] = t

    def fill(j, q):
        if j == 20:
            return not any(q)
        if perm[j] >= 16:
            return fill(j + 1, q)
        for r, b in enumerate(BITS):
            if q[r] and b & COLUMNS[j]:
                perm[j] = sum(Q[:r + 1]) - q[r]
                if fill(j + 1, q[:r] + (q[r] - 1,) + q[r + 1:]):
                    return True
        return False

    assert fill(0, Q) and sorted(perm) == list(range(20))
    return perm


def lower():
    small, left, nleft = grid()
    large, right, nright = restricted_grid()
    assert nleft == 80640 and nright == 32688323264
    A = tuple(row + (0,) * 60 for row in small) + tuple((0,) * 28 + row for row in large)
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int and x <= 0 for row in A for x in row)
    assert all(A[i][i] < 0 for i in range(N))
    # Multiply each representative in its actual position in the full matrix.
    for offset, reps in ((0, left), (28, right)):
        for z, cost, pay in reps:
            support = [i for i, x in enumerate(z) if x]
            assert len(support) == (10 if offset == 0 else 24)
            values = [sum(row[offset + j] * z[j] for j in support) for row in A]
            assert values == [0] * offset + pay + [0] * (N - offset - len(z))

    checked = 0
    for u, a, p in left:
        for v, b, q in right:
            level = -a * b
            assert a > 0 and b > 0
            for z, pay, scale in ((u, p, b), (v, q, a)):
                for x, y in zip(z, pay):
                    assert (x > 0 and scale * y == level) or (x == 0 and scale * y < level)
            checked += 1
    assert checked == 2000
    return nleft * nright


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
        # Use the occurrence bound only around the central depths.
        if 37 <= p <= 52:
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
TRANSFER = {40: 10, 41: 28, 42: 24, 43: 20, 44: 12}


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

    for d in (2, 3, 4):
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


@cache
def adjusted(p, g, j, k, x, units=6, c=48):
    a = TRANSFER.get(p, 0) if g else 0
    b = TRANSFER.get(p - 1, 0) if j else 0
    y = x - k * weight(p + 1, 2)
    bonus = 2 * min(3, units) * y
    if a and c and units < 6:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if a and 1 <= c <= 12:
        bonus = min(bonus, 6 * c * max(ordered(p + 2, N - p - 2 - g - j, 0)))
    return x + (a * bonus - 6 * b * x + 191) // 192


@cache
def adjmax(p, m, g, j):
    row = ordered(p + 1, m - 1 - g - j, g)
    return max(adjusted(p, g, j, k, x) for k, x in enumerate(row))


@cache
def prefixes(p, m, width, i, limit):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        rows = [ordered(p + 1, m - 1 - g - j, g) for j in range(width)]

        # Six means that only the global isolate count limits the slots.
        def entry(k, units):
            return max(adjusted(p, g, j, k, row[k], min(limit, units), limit) + w * j
                       for j, row in enumerate(rows) if k < len(row))

        peak = [entry(k, 6) for k in range(len(rows[0]))]
        prefix = []
        value = 0
        for x in peak:
            value = max(value, x)
            prefix.append(value)
        prefix.extend([value] * (m + 3 - len(prefix)))
        if p in TRANSFER:
            for r in reversed(range(m + 3)):
                end = max(0, r - g - 2)
                prefix[r] = max([prefix[end - 1] if end else 0] +
                    [entry(k, r + 3 - g - k) for k in range(end, min(r + 1, len(peak)))])
        scores.append(prefix)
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
    one, two = ranked(p, m, width, i, t, m - e - a // 2 if p in TRANSFER else 48)

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted((one[r] - two[r] for r in caps), reverse=True)
        return sum(two[r] for r in caps) + sum(gains[:leaves])

    if a:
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
        indices = (5 * v, 7 * v, 10 * v) if v else (11,)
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
    if f and not 41 <= p <= 46:
        return general(p)
    width = 1 + min(f, {41: 2, 42: 2, 43: 2, 44: 2, 45: 2, 46: 4}.get(p, 0))
    best = 0
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e if p <= 44 else e + f)
        scores = [
            [adjmax(p, m, g, j) if g or j else free
             for j in range(width)]
            for g in range(3)
        ]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 40 <= p <= 46 and e >= 3:
            value = min(value, sharp(p, m, e, f, free, width, scores, best))
        best = max(best, value)
    return best


def upper():
    assert all(0 < x <= 32 for x in TRANSFER.values())
    for p in TRANSFER:
        assert all(weight(p + 2, s) % 32 == 0 for s in range(2, N - p - 2))
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert 31642476236280 * total == 59745976882804916690897951845327114829 * factorial(N)
    assert cases == (1888157438648956456091568, 823083100095264713162031, 476670711932702985530321)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo == 2635986388008960 and lo <= hi and lo**24 > 15120**N
    assert lo > 2500000000000000
    assert comb(N, 44) == 26248505381684851188961800
    assert 1000000 * hi < 71934 * comb(N, 44)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
