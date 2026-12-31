"""Exact finite ESS bounds for 44 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from itertools import combinations
from math import comb, factorial

N = 44
M = 14000000
COLUMNS = (14,) * 5 + (13,) * 3 + (11,) * 2 + (7,) * 2 + (15,) * 2
BITS = (1, 2, 4, 8)


def matrix(cells):
    return tuple(
        tuple(
            int(i == j)
            - M * ((i % 4 == j % 4) + (i // 4 == j // 4))
            + (M // 14) * ((i % 4 >= 1) + (j % 4 >= 1))
            for j in cells
        )
        for i in cells
    )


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


def count(columns):
    # Coefficients after multiplying one factor per labelled column.
    masks = tuple(sorted(set(columns)))
    target = tuple(columns.count(mask) for mask in masks)
    dp = {(0,) * len(masks): 1}
    for allowed in COLUMNS:
        nxt = {}
        for counts, ways in dp.items():
            for j, mask in enumerate(masks):
                if allowed & mask == mask and counts[j] < target[j]:
                    key = counts[:j] + (counts[j] + 1,) + counts[j + 1:]
                    nxt[key] = nxt.get(key, 0) + ways
        dp = nxt
    return dp.get(target, 0)


def lower():
    keep = [i for i in range(56) if COLUMNS[i // 4] & BITS[i % 4]]
    A = matrix(keep)
    full = matrix(range(56))
    assert len(A) == N and A == tuple(zip(*A))
    assert full == tuple(zip(*full))
    assert all(type(x) is int for row in A for x in row)
    assert all(
        A[i][j] == full[u][v] for i, u in enumerate(keep) for j, v in enumerate(keep)
    )
    assert M % 14 == 0 and M >= 2000**2 and 18 * 56 < 2000
    assert all((d + 1) * (8000 - 56) > 2000 * (4 * d + 3) + 56 for d in (2, 3))
    # Target margins in units of 1/1008.
    y = ((0, 24, 24, 24),) * 5 + tuple(
        tuple((22 if b == 1 else 25) if b & mask else 0 for b in BITS)
        for mask in COLUMNS[5:12]
    ) + ((22, 25, 12, 13), (22, 25, 13, 12))
    assert tuple(sum(b for b, x in zip(BITS, col) if x) for col in y) == COLUMNS
    assert all(sum(col) == 72 and min(col) >= 0 for col in y)
    assert tuple(map(sum, zip(*y))) == (198, 270, 270, 270)
    for c in range(13):
        perm = [i + 4 * ((i // 4 == c) - (i // 4 == c + 1)) for i in range(56)]
        assert sorted(perm) == list(range(56))
        assert all(
            full[i][j] == full[perm[i]][perm[j]] for i in range(56) for j in range(56)
        )
    counts = {}
    for tree in trees():
        masks = BITS + BITS + (2, 4, 8) + tree
        verify(full, masks)
        assert tree not in counts
        counts[tree] = count(masks)
    assert sorted(counts.values()) == (
        [1551840] + [2250360] * 2 + [2527920] * 2 + [2663520]
        + [2682400] * 2 + [3241080] * 2 + [3449920] * 2
        + [3710000] * 2 + [3881960] * 2
    )
    assert len(counts) == 16 and sum(counts.values()) == 47702640
    return sum(counts.values())


def verify(A, masks):
    n = len(A)
    s = [i for i in range(n) if masks[i // 4] & BITS[i % 4]]
    assert len(s) == 17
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
    prices = {(0, 1)}
    for row in scores:
        for i, j in combinations(range(len(row)), 2):
            prices.add((row[j] - row[i], j - i))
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
        assert t >= 0
        cost[r] = t
    for s in range(3, cap + 1):
        for a in range(s // 2 + 1):
            assert sum(t * units(s, a, i) for i, t in cost.items()) >= 2 * weight(p, s)
    excess = min(
        sum(t * units(s, 0, r) for r, t in cost.items()) - 2 * weight(p, s)
        for s in range(3, cap + 1)
    )
    assert excess >= 0
    return cost, excess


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
        out.append(e * weight(p, 2) + min(extra, best))
    return tuple(out)


@cache
def profiles(m, e):
    # With no leaves two consecutive negative prefixes cannot both
    # have exactly as many neighbors as vertices.
    c = m - e
    out = set()
    for h in range(e // 2 + 1):
        pos = e - h
        # Bit k permits exactly k neighbors for prefix k.
        for mask in range(0, 1 << (h + 1), 4):
            if mask & (mask >> 1) or mask & (1 << (pos - 1)):
                continue
            needs = [k + 1 - ((mask >> k) & 1) for k in range(1, h + 1)]
            if needs and needs[-1] > pos:
                continue
            caps = [m - n - 2 for n in needs]
            caps += [
                max(0, c - 1 + sum(n < r for n in needs))
                for r in range(1, pos + 1)
            ]
            assert len(caps) == e and 0 <= min(caps) <= max(caps) < m
            out.add(tuple(sorted(caps)))
    assert out
    return tuple(out)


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
            nonneg = [max(0, sum(n < r for n in needs) + c - 1) for r in range(1, pos + 1)]
            cases.append((neg, d, nonneg))
    return cases


@cache
def ranked(p, m, width, i, t):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        rows = [ordered(p + 1, m - 1 - g - j, g) for j in range(width)]
        scores.append([
            max(val + w * j - t * max(0, k - r)
                for j, row in enumerate(rows) for k, val in enumerate(row))
            for r in range(m)
        ])
    return scores


@cache
def charge_at(p, m, e, width, a, i):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = z if not a else 3 * z // 4
    one, two = ranked(p, m, width, i, t)

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted((one[r] - two[r] for r in caps), reverse=True)
        return sum(two[r] for r in caps) + sum(gains[:leaves])

    if a:
        cases = leaf_caps(m, e, a)
        charge = max(part(n, d) + part(u, a - d) for n, d, u in cases)
    else:
        charge = max(sum(two[r] for r in cap) for cap in profiles(m, e))
    iso = max(max(ordered(p + 1, m - 1 - j, 0)) + 4 * t + w * j for j in range(width))
    return charge + 3 * a * t, iso, w


def sharp(p, m, e, f, free, width, scores):
    # Include the case of at most one positive direction.
    best = ordered(p, m, 0)[e]
    for b in reversed(range(max(0, 2 * e - m), e + 1)):
        a = 2 * (e - b)
        c = m - a - b
        # Ignore forbidden degrees to skip cases already covered.
        coarse = a * max(scores[1]) + b * max(scores[2]) + c * max(scores[0])
        if e * weight(p, 2) + coarse <= best:
            continue
        val = coarse
        for i in ((12, 15, 10, 13, 11, 14) if width > 1 else (0,)):
            charge, iso, w = charge_at(p, m, e, width, a, i)
            val = min(val, charge + c * max(iso, free) - 2 * f * w)
            if e * weight(p, 2) + val <= best:
                break
        best = max(best, e * weight(p, 2) + val)
    return best


@cache
def general(p, f=0):
    # Only a vertex incident to neither graph needs general recursion.
    # Keep the union of all forbidden layers since depth 19.
    m = N - p
    if m <= 2:
        return 0
    if f and not 20 <= p <= 22:
        return general(p)
    width = 1 + min(f, max(0, 2 * (p - 19)))
    best = 0
    for e in reversed(range(min(m, comb(m, 2) - f) + 1)):
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e + f)
        scores = [
            [max(ordered(p + 1, m - 1 - g - j, g)) if g or j else free
             for j in range(width)]
            for g in range(3)
        ]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 19 <= p <= 22 and e >= 3:
            value = min(value, sharp(p, m, e, f, free, width, scores))
        best = max(best, value)
    return best


def upper():
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert 33870375 * total == 10358664018872160676 * factorial(N)
    assert cases == (305832575484, 10458246599, 5827506581)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo**24 > 15120**N and 47000000 <= lo <= hi
    assert comb(N, 22) == 2104098963720 and 10000 * hi <= 1454 * comb(N, 22)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
