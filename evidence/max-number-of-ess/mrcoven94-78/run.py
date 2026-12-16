"""Exact finite ESS bounds for 76 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations
from math import comb, factorial

comb = cache(comb)
N = 76
BITS = (1, 2, 4, 8)


def trees():
    edges = [u | v for u, v in combinations(BITS, 2)]
    for tree in combinations(edges, 3):
        reached = 1
        for _ in range(3):
            for edge in tree:
                if reached & edge:
                    reached |= edge
        if reached == 15:
            yield tree


def placements(columns, quota, tree):
    # Count distinct column sequences and recover a feasible one.
    masks = BITS + tree
    start = quota + (1, 1, 1)

    def choices(c, left):
        for i, mask in enumerate(masks):
            if left[i] and mask & columns[c] == mask:
                yield mask, left[:i] + (left[i] - 1,) + left[i + 1:]

    @cache
    def ways(c, left):
        if c == len(columns):
            assert not any(left)
            return 1
        return sum(ways(c + 1, rest) for _, rest in choices(c, left))

    count = ways(0, start)
    assert count > 0
    left = start
    example = []
    for c in range(len(columns)):
        mask, left = next((m, r) for m, r in choices(c, left) if ways(c + 1, r))
        example.append(mask)
    ways.cache_clear()
    return count, example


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
    for i, value in enumerate(pay):
        if z[i]:
            assert value == pay[b]
        else:
            assert value < pay[b]
    assert pay[b] < 0
    return z, -pay[b]


def grid(columns, quota, M, reward, y, size):
    C = len(columns)
    assert len(quota) == 4 and sum(quota) == C - 3
    target = tuple(4 * q + 3 for q in quota)
    # The reward represents the nonconstant part of M times the row target.
    assert M >= 2000**2 and (C + 4) * 4 * C < 2000
    assert 8 * reward <= M and M > 8
    assert len({M * t - 4 * C * reward * (i == 0)
                for i, t in enumerate(target)}) == 1
    for q, t in zip(quota, target):
        assert 4 * (q + 1) * (2000 - C) > 2000 * t + 4 * C
    assert len(y) == C and all(len(col) == 4 and min(col) >= 0 for col in y)
    assert tuple(sum(b for b, x in zip(BITS, col) if x) for col in y) == columns
    scale = sum(map(sum, y))
    assert all(C * sum(col) == scale for col in y)
    assert all(4 * C * sum(row) == scale * t for row, t in zip(zip(*y), target))

    cells = range(4 * C)
    full = tuple(tuple(
        int(i == j) - M * ((i % 4 == j % 4) + (i // 4 == j // 4))
        + reward * ((i % 4 == 0) + (j % 4 == 0))
        for j in cells) for i in cells)
    keep = [i for i in cells if columns[i // 4] & BITS[i % 4]]
    assert len(keep) == size and full == tuple(zip(*full))
    A = tuple(tuple(full[i][j] for j in keep) for i in keep)
    for c in range(C - 1):
        perm = [i + 4 * ((i // 4 == c) - (i // 4 == c + 1)) for i in cells]
        assert sorted(perm) == list(cells)
        assert all(full[i][j] == full[perm[i]][perm[j]] for i in cells for j in cells)

    reps = []
    total = 0
    per_tree = []
    for tree in trees():
        n, masks = placements(columns, quota, tree)
        s = [i for i in cells if masks[i // 4] & BITS[i % 4]]
        assert len(s) == C + 3 and set(s) <= set(keep)
        z, cost = verify(full, s)
        reps.append(([z[i] for i in keep], cost))
        total += n
        per_tree.append(n)
    assert len(reps) == 16
    expected = ([factorial(7)] * 16 if C == 7 else
                [10536000] * 3 + [11824000] * 6 + [19096000] * 6 + [31248000])
    assert sorted(per_tree) == expected
    return A, reps, total


def lower():
    left, xs, a = grid((15,) * 7, (1, 1, 1, 1), 14000000, 0,
                       ((1, 1, 1, 1),) * 7, 28)
    right, ys, b = grid(
        (14,) + (13,) * 5 + (11,) * 5 + (7,) * 5,
        (4, 3, 3, 3), 14000000, 875000,
        ((0, 40, 40, 40),) + ((38, 0, 41, 41),) * 5
        + ((38, 41, 0, 41),) * 5 + ((38, 41, 41, 0),) * 5, 48)
    A = (tuple(row + (0,) * 48 for row in left)
         + tuple((0,) * 28 + row for row in right))
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert a == 16 * factorial(7) == 80640 and b == 248376000
    # Scale both vectors so that all active payoffs equal -u*v.
    for x, u in xs:
        for y, v in ys:
            z = [v * w for w in x] + [u * w for w in y]
            s = [i for i, w in enumerate(z) if w]
            assert len(s) == 29 and min(z) == 0
            pay = [sum(row[j] * z[j] for j in s) for row in A]
            assert all(p == -u * v if w else p < -u * v for p, w in zip(pay, z))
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
        # At shallow depths the vertex bound alone suffices.
        if p >= 31:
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
RATES = {34: (12, 0), 35: (25, 0), 36: (6, 25)}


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
    if f and not 35 <= p <= 39:
        return general(p)
    width = 1 + min(f, max(0, 2 * (p - max([34] + [v for v in RATES if v < p]))))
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
        if value > best and 34 <= p <= 39 and e >= 3:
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

    assert 81944512650 * total == 47392890180255263924205450504169 * factorial(N)
    assert cases == (578353432678024035135, 211100634025251009542, 123979097888964589578)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo == 20029040640000 and lo <= hi and lo**24 > 15120**N
    assert comb(N, 38) == 6892620648693261354600
    assert 1000 * hi <= 84 * comb(N, 38)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
