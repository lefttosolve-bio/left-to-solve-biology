"""Exact finite ESS bounds for 79 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations
from math import comb, factorial

comb = cache(comb)

N = 79
BITS = (1, 2, 4, 8, 16)
Q = (4, 4, 4, 5, 5)
COLUMNS = (13, 13, 13, 13, 14, 14, 14, 15, 19, 19, 19, 21, 21, 22, 22, 22, 25, 25, 25, 25, 26, 26, 26, 26, 28, 28)
D = (32, 31, 20, -13, -70)
H = (25, 45, -29, -76, 31, -37, -97, -41, -57, 253)
L = 10000000
M = 26 * L * 100000000


def matrix(cells):
    dist = [[0] * 5 for _ in BITS]
    for (i, j), h in zip(combinations(range(5), 2), H):
        dist[i][j] = dist[j][i] = L + 5 * h
    reward = [M // (26 * L) * (L * q - 4 * d) for q, d in zip(Q, D)]
    return tuple(
        tuple(reward[i % 5] + reward[j % 5] - M * (i % 5 == j % 5)
              - (M + dist[i % 5][j % 5]) * (i // 5 == j // 5)
              for j in cells)
        for i in cells
    )


def trees():
    edges = [u | v for u, v in combinations(BITS, 2)]
    for tree in combinations(edges, 4):
        reached = 1
        for _ in range(4):
            for edge in tree:
                if reached & edge:
                    reached |= edge
        if reached == 31:
            yield tree


def lower():
    assert all(0 < mask < 32 and mask.bit_count() in (3, 4) for mask in COLUMNS)
    assert len(COLUMNS) == 26 and len(Q) == len(D) == 5 and sum(Q) == 22
    keep = [i for i in range(130) if COLUMNS[i // 5] & BITS[i % 5]]
    A = matrix(keep)
    full = matrix(range(130))
    assert len(A) == N and A == tuple(zip(*A))
    assert full == tuple(zip(*full))
    assert all(type(x) is int for row in A for x in row)
    assert all(
        A[i][j] == full[u][v] for i, u in enumerate(keep) for j, v in enumerate(keep)
    )
    # Strict curvature on cycles and quantitative margin bounds.
    assert len(H) == 10 and sum(D) == 0 and max(map(abs, D)) <= 105
    assert all(abs(5 * h) < L for h in H)
    assert M % (26 * L) == 0 and 2 * L * 20000**2 <= M
    # Target row masses in units of 1/(26 L), with nominal values in 1/130.
    target = tuple(L * q + 4 * (L // 5 - d) for q, d in zip(Q, D))
    assert L % 5 == 0 and sum(target) == 26 * L
    for q, t in zip(Q, target):
        assert abs(5 * t - (5 * q + 4) * L) * 20000 <= 130 * L
        assert (q + 1) * 5 * (20000 - 26) > (5 * q + 4) * 20000 + 260
    assert 2 * 31 * 130 < 20000
    # Feasible comparison point. Four split columns form a star about row 0.
    leaves = (0, 0, 0, 0, 1, 1, 1, 1, 1, 4, 4, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4)
    y = [[0] * 5 for _ in COLUMNS]
    for j, r in enumerate(leaves):
        y[j][r] = L
    for j in (7, 9, 11, 16):
        r = leaves[j]
        y[j][r] = target[r] - Q[r] * L
        y[j][0] = L - y[j][r]
    assert tuple(map(sum, zip(*y))) == target
    for col, mask in zip(y, COLUMNS):
        assert min(col) >= 0 and sum(col) == L
        assert all(not x or b & mask for b, x in zip(BITS, col))
    for c in range(25):
        perm = [i + 5 * ((i // 5 == c) - (i // 5 == c + 1)) for i in range(130)]
        assert sorted(perm) == list(range(130))
        assert all(
            full[i][j] == full[perm[i]][perm[j]] for i in range(130) for j in range(130)
        )
    singles = tuple(b for b, q in zip(BITS, Q) for _ in range(q))
    table = singleton_table()
    assert len(table) == comb(26, 4)
    counts = [0, 0]
    totals = [0, 0]
    raw = [0, 0]
    for tree in trees():
        masks = singles + tree
        forbidden = verify(full, masks)
        assert not any(forbidden[:22])
        bad = sum(f.bit_count() for f in forbidden)
        assert bad <= 1
        counts[bad] += 1
        accepted = count(masks, forbidden, table)
        totals[bad] += accepted
        raw[bad] += count(masks, [0] * 26, table) if bad else accepted
    assert counts == [86, 39]
    assert raw == [46710197611212, 14671359844344]
    assert totals == [46710197611212, 10609427499060]
    return sum(totals)


def verify(A, masks):
    n = len(A)
    s = [i for i in range(n) if masks[i // 5] & BITS[i % 5]]
    assert len(s) == 30
    b = s.pop()
    # Compress the equal singleton columns of each row. Within-group
    # contrasts have eigenvalue -M on the active submatrix.
    groups = [tuple(i for i in s if i // 5 < 22 and i % 5 == r) for r in range(5)]
    assert tuple(map(len, groups)) == Q
    groups.extend((i,) for i in s if i // 5 >= 22)
    for group in groups[:5]:
        a = group[0]
        for i in group[1:]:
            assert all(A[j][i] - A[j][a] == M * ((j == a) - (j == i)) for j in s + [b])
    # Each tangent column is the sum of e_i - e_b over one group.
    rows = []
    for group in groups:
        rhs = sum(A[i][b] - A[b][b] for i in group)
        rows.append([
            sum(A[b][j] - A[i][j] for i in group for j in other) + len(other) * rhs
            for other in groups
        ] + [rhs])
    size = len(groups)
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
        rhs = det * row[-1] - sum(row[j] * z[groups[j][0]] for j in range(k + 1, size))
        mass, rem = divmod(rhs, row[k])
        for i in groups[k]:
            z[i] = mass
        assert rem == 0
    z[b] = det - sum(z)
    assert sum(z) == det and min(z) >= 0
    assert all((z[i] > 0) == (i in s or i == b) for i in range(n))
    s.append(b)
    pay = [sum(row[j] * z[j] for j in s) for row in A]
    forbidden = [0] * 26
    for i, value in enumerate(pay):
        if z[i]:
            assert value == pay[b]
        else:
            assert value != pay[b]
        if value > pay[b]:
            forbidden[i // 5] |= BITS[i % 5]
    return forbidden


def singleton_table():
    # Identical remaining masks share the computation. Columns stay labeled.
    # Each base-eight digit is a remaining row quota, at most five.
    units = tuple(1 << (3 * r) for r in range(5))
    initial = sum(q * u for q, u in zip(Q, units))
    assert all(0 < q < 8 for q in Q)

    @cache
    def solver(cols):
        if not cols:
            return lambda q: int(q == 0)
        previous = solver(cols[:-1])
        moves = [u for b, u in zip(BITS, units) if cols[-1] & b]

        @cache
        def fill(q):
            total = 0
            for u in moves:
                if q & (7 * u):
                    total += previous(q - u)
            return total

        return fill

    table = {}
    for free in combinations(range(26), 4):
        cols = tuple(mask for j, mask in enumerate(COLUMNS) if j not in free)
        table[sum(1 << j for j in free)] = solver(cols)(initial)
    assert min(table.values()) > 0
    solver.cache_clear()
    return table


def count(masks, forbidden, table):
    choices = [[1 << j for j, col in enumerate(COLUMNS)
                if t & col == t and not f & col]
               for t, f in zip(masks[22:], forbidden[22:])]
    # Every table key has four bits, so collisions contribute zero.
    a, b, c, d = choices
    return sum(table.get(i | j | k | l, 0)
               for i in a for j in b for k in c for l in d)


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
        if p >= 18:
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
TRANSFER = {35: 9, 36: 22, 37: 30, 38: 18, 39: 10}


@cache
def excess(p, c, d):
    # Types record isolates and nonisolates on a separating side.
    # Process the most numerous types first, paying all remaining
    # deficits when the second of the two prices becomes available.
    m = N - p - 2
    cap = min(m - c, (6 - d) * c // d) if d else m - c
    types = sorted((comb(c, a) * comb(m - c, b), a, b)
                   for a in range(c + 1) for b in range(cap + 1))
    total = 0
    costs = {}
    for i in reversed(range(len(types))):
        n, a, b = types[i]
        y = 0
        for _, u, v in types[i:]:
            r = a + u
            s = r + b + v
            if s < 3 or 6 * r <= d * s or r > c or b + v > m - c:
                continue
            need = ((6 * r - d * s) * weight(p + 1, s) + s - 1) // s
            if (a, b) == (u, v):
                y = max(y, (need + 1) // 2)
                assert 2 * y >= need
            else:
                y = max(y, need - costs[u, v])
                assert y + costs[u, v] >= need
        costs[a, b] = y
        total += 2 * y * n
    return total


@cache
def adjusted(p, g, j, k, x, units=3, c=19):
    a = TRANSFER.get(p, 0) if g else 0
    b = TRANSFER.get(p - 1, 0) if j else 0
    y = x - k * weight(p + 1, 2)
    # Six times the weight to compensate. The sentinel c=19 skips
    # the two-type bound, including for unranked scores.
    bonus = 2 * units * y
    if a and 1 <= c <= 18:
        # For each isolate, link once more. The order is inherited.
        bonus = min(bonus, 6 * c * max(ordered(p + 2, N - p - 2 - g - j, 0)))
        bonus = min(bonus, 3 * y + excess(p, c, 3), 4 * y + excess(p, c, 4))
        if c <= 10:
            bonus = min(bonus, y + excess(p, c, 1), 2 * y + excess(p, c, 2),
                        excess(p, c, 0))
    return x + (a * bonus - 6 * b * x + 191) // 192


@cache
def adjmax(p, m, g, j):
    row = ordered(p + 1, m - 1 - g - j, g)
    return max(adjusted(p, g, j, k, x) for k, x in enumerate(row))


@cache
def ranked(p, m, width, i, t, limit):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        rows = [ordered(p + 1, m - 1 - g - j, g) for j in range(width)]

        def entry(k, units):
            return max(adjusted(p, g, j, k, row[k], min(limit, units), limit) + w * j
                       for j, row in enumerate(rows) if k < len(row))

        peak = [entry(k, 3) for k in range(len(rows[0]))]
        prefix = []
        value = 0
        for x in peak:
            value = max(value, x)
            prefix.append(value)
        prefix.extend([value] * (m - len(prefix)))
        if p in TRANSFER:
            # r bounds nonexceptional triples. After paying for exceptions
            # by enlarging r, at most r+3-g-k slots can hold free vertices.
            # Only the last g indices can need a further slot reduction.
            for r in reversed(range(len(peak))):
                prefix[r] = max(
                    prefix[r - g] if r >= g else 0,
                    entry(r, 3 - g),
                    entry(r - 1, 2) if r and g == 2 else 0,
                )
        for r in reversed(range(m - 1)):
            prefix[r] = max(prefix[r], prefix[r + 1] - t)
        assert all(x <= y for x, y in zip(prefix, prefix[1:]))
        scores.append(prefix)
    return scores


@cache
def charge_at(p, m, e, width, a, i):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = 6 * z // 5 if a == 0 else 4 * z // 5
    one, two = ranked(p, m, width, i, t, min(19, m - e - a // 2))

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
        indices = (5 * v, 10 * v) if v else (11,)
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
    if f and not 36 <= p <= 41:
        return general(p)
    width = 1 + min(f, {36: 2, 37: 2, 38: 2, 39: 2, 40: 2, 41: 4}.get(p, 0))
    best = 0
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e if p <= 39 else e + f)
        scores = [
            [adjmax(p, m, g, j) if g or j else free
             for j in range(width)]
            for g in range(3)
        ]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 35 <= p <= 41 and e >= 3:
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
    assert 23681382627840 * total == 102410626602791610057345837597622699 * factorial(N)
    assert cases == (4324520582780371828152, 2325870645711913134, 1440103564881593425)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo**24 > 15120**N and 57319625110272 == lo <= hi
    assert comb(N, 39) == 53753604366668088230810
    assert 1000000 * hi <= 80451 * comb(N, 39)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
