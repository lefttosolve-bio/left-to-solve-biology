"""Exact finite ESS bounds for 47 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from collections import defaultdict
from functools import cache
from itertools import combinations
from math import comb, factorial

N = 47
M = 16000000
COLUMNS = (14,) * 4 + (13,) * 3 + (11,) * 3 + (7,) * 3 + (15,) * 2
BITS = (1, 2, 4, 8)


def matrix(cells):
    return tuple(
        tuple(
            int(i == j)
            - M * ((i % 4 == j % 4) + (i // 4 == j // 4))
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


def count():
    # A state holds the component mask of each row and four leaf counts.
    dp = {(BITS, (0,) * 4): 1}
    for mask in COLUMNS:
        allowed = [i for i, bit in enumerate(BITS) if bit & mask]
        pairs = list(combinations(allowed, 2))
        nxt = defaultdict(int)
        for (part, leaves), ways in dp.items():
            for i in allowed:
                if leaves[i] < 3:
                    more = leaves[:i] + (leaves[i] + 1,) + leaves[i + 1:]
                    nxt[part, more] += ways
            for i, j in pairs:
                if part[i] != part[j]:
                    union = part[i] | part[j]
                    merged = tuple(union if x & union else x for x in part)
                    nxt[merged, leaves] += ways
        dp = nxt
    assert len(dp) == 1
    return dp[(15,) * 4, (3,) * 4]


def lower():
    keep = [i for i in range(60) if COLUMNS[i // 4] & BITS[i % 4]]
    A = matrix(keep)
    full = matrix(range(60))
    assert len(A) == N and A == tuple(zip(*A))
    assert full == tuple(zip(*full))
    assert all(type(x) is int for row in A for x in row)
    assert all(
        A[i][j] == full[u][v] for i, u in enumerate(keep) for j, v in enumerate(keep)
    )
    # Comparison distribution in units of 1/720.
    y = tuple(tuple(16 if mask & b else 0 for b in BITS) for mask in COLUMNS[:13])
    y += ((18, 10, 10, 10),) * 2
    assert tuple(sum(b for b, x in zip(BITS, col) if x) for col in y) == COLUMNS
    assert len(y) == 15 and all(sum(col) == 48 and min(col) >= 0 for col in y)
    assert tuple(map(sum, zip(*y))) == (180,) * 4
    assert M == 4000**2 and 19 * 60 < 4000
    assert 4 * (4000 - 15) > 15 * (1000 + 1)
    for c in range(14):
        perm = [i + 4 * ((i // 4 == c) - (i // 4 == c + 1)) for i in range(60)]
        assert sorted(perm) == list(range(60))
        assert all(
            full[i][j] == full[perm[i]][perm[j]] for i in range(60) for j in range(60)
        )
    shapes = tuple(trees())
    assert len(set(shapes)) == len(shapes) == 16
    for tree in shapes:
        verify(full, BITS * 3 + tree)
    total = count()
    assert total == 158842296
    return total


def verify(A, masks):
    n = len(A)
    s = [i for i in range(n) if masks[i // 4] & BITS[i % 4]]
    assert len(s) == 18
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
        assert len(row) > 1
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
        if p < 18:
            extra = best
        elif cap >= 3:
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


def cycle_charge(m, e, two):
    # Baseline n_l = l+1. Saturation at l raises two caps by one
    # (unless the nonnegative cap was clipped). Optimize independent
    # gains subject to no consecutive saturations.
    best = 0
    c = m - e
    for h in range(e // 2 + 1):
        pos = e - h
        base = sum(two[max(0, c - 1 + min(h, max(0, r - 2)))]
                   for r in range(1, pos + 1))
        prev = curr = 0
        for l in range(1, h + 1):
            neg = m - 3 - l
            assert neg >= 0
            base += two[neg]
            skip = curr
            if l != 1 and l != pos - 1:
                gain = two[neg + 1] - two[neg]
                if l < pos:
                    r = c + l - 2
                    gain += two[r + 1] - two[r]
                take = prev + gain
                curr = take if l == pos else max(skip, take)
            else:
                assert l < pos
            prev = skip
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

    diff = [x - y for x, y in zip(one, two)]

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        value = sum(map(two.__getitem__, caps))
        if not leaves:
            return value
        gains = sorted(map(diff.__getitem__, caps), reverse=True)
        return value + sum(gains[:leaves])

    if a:
        cases = leaf_caps(m, e, a)
        charge = max(part(n, d) + part(u, a - d) for n, d, u in cases)
    else:
        charge = cycle_charge(m, e, two)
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
    # Keep the union of all forbidden layers since depth 20.
    m = N - p
    if m <= 2:
        return 0
    if f and not 21 <= p <= 24:
        return general(p)
    width = 1 + min(f, max(0, 2 * (p - 20)))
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
        if value > best and 20 <= p <= 24 and e >= 3:
            value = min(value, sharp(p, m, e, f, free, width, scores))
        best = max(best, value)
    return best


def upper():
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert 37306500 * total == 83262736548896846693 * factorial(N)
    assert cases == (2231856018358, 779177054360, 470277806484)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo**24 > 15120**N and 150000000 <= lo <= hi
    assert comb(N, 23) == 16123801841550
    assert 1000000 * hi <= 138420 * comb(N, 23)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
