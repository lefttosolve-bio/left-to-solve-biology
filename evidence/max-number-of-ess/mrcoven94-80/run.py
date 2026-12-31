"""Exact finite ESS bounds for 78 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations
from math import comb, factorial

comb = cache(comb)

N = 78
BITS = (1, 2, 4, 8, 16)
Q = (4, 4, 4, 5, 5)
COLUMNS = (13, 13, 13, 13, 14, 14, 14, 14, 19, 19, 19, 21, 21, 21, 22, 22, 22, 25, 25, 25, 25, 26, 26, 26, 26, 28)
D = (22, 30, 2, 1, -55)
H = (4, 6, 9, -55, -12, -33, -70, -29, 68, 230)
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
    assert len(H) == 10 and sum(D) == 0 and max(map(abs, D)) <= 100
    assert all(abs(5 * h) < L for h in H)
    assert M % (26 * L) == 0 and 2 * L * 20000**2 <= M
    # Target row masses in units of 1/(26 L), with nominal values in 1/130.
    target = tuple(L * q + 4 * (L // 5 - d) for q, d in zip(Q, D))
    assert L % 5 == 0 and sum(target) == 26 * L
    for q, t in zip(Q, target):
        assert abs(5 * t - (5 * q + 4) * L) * 20000 <= 130 * L
        assert (q + 1) * 5 * (20000 - 26) > (5 * q + 4) * 20000 + 260
    assert 2 * 31 * 130 < 20000
    # A feasible comparison distribution, with a star of split columns.
    leaves = (0, 0, 0, 0, 1, 1, 1, 1, 1, 4, 4, 2, 2, 2, 2, 2, 4, 3, 3, 3, 4, 3, 3, 3, 4, 4)
    y = [[0] * 5 for _ in COLUMNS]
    for j, r in enumerate(leaves):
        y[j][r] = L
    for j in (8, 13, 19, 20):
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
    assert counts == [86, 39] and raw == [34257517645824, 8855990870400]
    assert totals == [34257517645824, 6132169382688]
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
    for free in combinations(range(26), 4):
        cols = tuple(mask for j, mask in enumerate(COLUMNS) if j not in free)
        table[sum(1 << j for j in free)] = fill(cols, Q)
    assert min(table.values()) > 0
    fill.cache_clear()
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
        # Putting as many leaves as possible among the negatives
        # minimizes the required prefix neighbor counts.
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
RATES = {35: (10, 0), 36: (27, 0), 37: (20, 0), 38: (0, 15)}


@cache
def one_slot(p, n, k):
    # All pairs are exchanges in Y. With exactly one Y slot,
    # there are n-k-1 fixed vertices and k+1 possible occupants.
    assert 0 < k < n
    fixed = n - k - 1
    if fixed < 2:
        return 0
    # An equal split can charge a side on fixed vertices.
    # A smaller side of size r covers only sizes at least 2r+1.
    value = (fixed + 1) * weight(p, 3)
    for r in range(2, (fixed + 1) // 2 + 1):
        value += comb(fixed, r) * weight(p, 2 * r)
        if 2 * r + 1 <= fixed + 1:
            value += (k + 1) * comb(fixed, r - 1) * weight(p, 2 * r + 1)
    return 2 * value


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
        # At most two triples can consist entirely of free vertices.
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
def ranked(p, m, width, i, t, limit):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        rows = [ordered(p + 1, m - 1 - g - j, g) for j in range(width)]
        # For each slot limit, optimize forbidden degree j, then
        # total triples k >= u with a penalty for k-u exceptions.
        peaks = []
        if g == 2:
            # If k = u = r > 0, the k pair edges span a path.
            # Bound the large members before applying the transfer.
            z = weight(p + 1, 2)
            tight = [0]
            for k in range(1, len(rows[0])):
                best = 0
                for j, row in enumerate(rows):
                    if k < len(row):
                        cap = k * z + one_slot(p + 1, m - 1 - g - j, k)
                        x = min(row[k], cap)
                        score = adjusted(p, g, j, k, x, min(1, limit))
                        best = max(best, score + w * j)
                tight.append(best)
        for slots in (range(1, limit + 1) if limit and p in RATES else (limit,)):
            peak = [max(adjusted(p, g, j, k, row[k], slots) + w * j
                        for j, row in enumerate(rows) if k < len(row))
                    for k in range(len(rows[0]))]
            for u in reversed(range(len(peak) - 1)):
                peak[u] = max(peak[u], peak[u + 1] - t)
            if g == 2 and not peaks:
                # For k > u retain the ordinary suffix bound.
                for u in range(1, len(peak) - 1):
                    tight[u] = max(tight[u], peak[u + 1] - t)
            peaks.append(peak)
        scores.append([
            max(tight[u] if g == 2 and u == r and u > 0
                else peaks[min(len(peaks) - 1, r - u + 2 - g)][u]
                for u in range(min(r + 1, len(peaks[0]))))
            for r in range(m)
        ])
    return scores


@cache
def charge_at(p, m, e, width, a, i):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = z if not a else 3 * z // 4
    # Free vertices must be isolates.
    limit = min(4, m - e - a // 2) if p in RATES else 4
    one, two = ranked(p, m, width, i, t, limit)

    delta = [x - y for x, y in zip(one, two)]

    def part(caps):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted(map(delta.__getitem__, caps), reverse=True)
        return sum(map(two.__getitem__, caps)) + sum(gains[:a])

    if a:
        cases = leaf_caps(m, e, a)
        charge = max(part(n) for n in cases)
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
    if f and not 36 <= p <= 41:
        return general(p)
    width = 1 + min(f, max(0, 2 * (p - max([35] + [v for v in RATES if v < p]))))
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
        if value > best and 35 <= p <= 40 and e >= 3:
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

    assert 7595180283600 * total == 16907692651766349192279599256080783 * factorial(N)
    assert cases == (2226108139694132433335, 261286417597270865284, 162431077870830270286)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo**24 > 15120**N and 40000000000000 <= lo <= hi
    assert comb(N, 39) == 27217014869199032015600
    assert 10000 * hi <= 818 * comb(N, 39)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
