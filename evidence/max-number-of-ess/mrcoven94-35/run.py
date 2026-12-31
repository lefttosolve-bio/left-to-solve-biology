"""Finite certificate for the maximum ESS count at order 34."""

if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from itertools import combinations
from math import comb, factorial

N = 34
M = 1000000


COLUMNS = (7, 7, 7, 11, 11, 11, 13, 13, 14, 14, 15)


def matrix(indices):
    return tuple(
        tuple(int(i == j) - M * ((i % 4 == j % 4) + (i // 4 == j // 4))
              for j in indices)
        for i in indices
    )


A = matrix([i for i in range(44) if COLUMNS[i // 4] & (1 << (i % 4))])


def check_grid():
    n = 44
    full = matrix(range(n))
    for c in range(10):
        perm = [i + 4 * ((i // 4 == c) - (i // 4 == c + 1)) for i in range(n)]
        assert sorted(perm) == list(range(n))
        assert all(full[i][j] == full[perm[i]][perm[j]] for i in range(n) for j in range(n))
    return full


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


def expand(columns, seen):
    # List actual 34-bit supports by assigning one allowed mask per column.
    choices = []
    shift = 0
    masks = tuple(sorted(set(columns)))
    left = [columns.count(mask) for mask in masks]
    for allowed in COLUMNS:
        options = []
        for j, mask in enumerate(masks):
            if allowed & mask == mask:
                bits = sum(1 << (shift + (allowed & ((1 << r) - 1)).bit_count())
                           for r in range(4) if mask & (1 << r))
                options.append((j, bits))
        choices.append(options)
        shift += allowed.bit_count()
    assert shift == N

    def visit(c, support):
        if c == len(choices):
            assert support.bit_count() == 14 and support < (1 << N)
            assert support not in seen
            seen.add(support)
            return
        for j, bits in choices[c]:
            if left[j]:
                left[j] -= 1
                visit(c + 1, support | bits)
                left[j] += 1

    start = len(seen)
    visit(0, 0)
    return len(seen) - start


def lower():
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert M == 1000**2 and 15 * 44 < 1000
    assert 3 * (1000 - 11) * 4 > (1000 + 4) * 11
    # Integer masses with denominator 528.
    y = (
        *((14, 14, 20, 0),) * 3,
        *((14, 14, 0, 20),) * 3,
        *((18, 0, 15, 15),) * 2,
        *((0, 18, 15, 15),) * 2,
        (12, 12, 12, 12),
    )
    assert tuple(sum(1 << r for r, z in enumerate(col) if z) for col in y) == COLUMNS
    assert all(sum(col) == 48 and min(col) >= 0 for col in y)
    assert all(sum(row) == 132 for row in zip(*y))
    singles = (1, 1, 2, 2, 4, 4, 8, 8)
    full = check_grid()
    pairs = [a + b for a, b in combinations((1, 2, 4, 8), 2)]
    keep = [i for i in range(44) if COLUMNS[i // 4] & (1 << (i % 4))]
    assert all(A[i][j] == full[u][v] for i, u in enumerate(keep)
               for j, v in enumerate(keep))
    seen = set()
    counts = []
    for a, b, c in combinations(pairs, 3):
        if a | b | c == 15:
            cols = singles + (a, b, c)
            verify(full, cols)
            counts.append(count(cols))
            assert expand(cols, seen) == counts[-1]
    assert sorted(counts) == ([40248] * 2 + [46305] * 2 + [54675] * 4
                              + [56826] * 4 + [62325] * 2 + [67347] * 2)
    assert sum(counts) == len(seen) == 878454
    return sum(counts)


def verify(A, columns):
    n = len(A)
    s = [i for i in range(n) if columns[i // 4] & (1 << (i % 4))]
    assert len(s) == 14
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
    assert sum(z) == det
    assert min(z) >= 0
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
    prices = {(0, 1)}
    for row in scores:
        for i, j in combinations(range(len(row)), 2):
            prices.add((row[j] - row[i], j - i))
    low = max(0, 2 * e - m)
    high = e - int(forest and e > 0)
    if e == 1:
        high = 0
    elif e == 2:
        high = 1
    best = None
    for num, den in prices:
        a, b, c = [max(den * y - num * j for j, y in enumerate(row)) for row in scores]
        slope = a - 2 * b + c
        val = (
            (m - 2 * e) * a + 2 * e * b + max(low * slope, high * slope) + 2 * f * num
        ) // den
        if best is None or val < best:
            best = val
    return best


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
    return cost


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
            cost = prices(p, cap)
            # First and last each have this capacity. The two cancels
            # the factor of two used in prices.
            k = m - h
            extra = sum(
                t * (comb(k, r) + h * comb(k - 1, r - 1) if r > 1 else k)
                for r, t in cost.items()
            )
        out.append(e * weight(p, 2) + min(extra, best))
    return tuple(out)


def twenty():
    # No pairs at depth 14. Index by the deficit in triple incidences.
    w3, w4 = weight(14, 3), weight(14, 4)
    z = weight(16, 2)
    assert w4 == 12 * z
    x = general(15, 19)
    one, two = ordered(16, 17, 1), ordered(16, 16, 2)
    zero = general(16, 18)

    def scaled(row, num, den):
        return max(i * z + (num * (y - i * z) + den - 1) // den
                   for i, y in enumerate(row))

    # D=2: one uncovered pair. If a larger member occurs, at least
    # nine doubly covered pairs have a residual member of size >=3.
    plain = (189 * 15 + 18) // 6 * w4
    larger = 2 * (18 * z + 180 * scaled(two, 10, 9)
                  + 9 * scaled(two[:14], 10, 9))
    assert larger <= plain == 475 * w4
    bounds = {2: 126 * w3 + plain}

    for d in (5, 8, 11):
        vals = []
        for v in range(d // 2 + 1):
            single = d - 2 * v
            if single == 1:
                continue  # The edges of multiplicity one have even degrees.
            double = 190 - v - single
            num, den = 20 - v, 20 - 2 * v
            vals.append(v * scaled(zero, 1, 2) + single * scaled(one, num, den)
                        + double * scaled(two, num, den))
        bounds[d] = (380 - d) // 3 * w3 + 2 * max(vals)

    for d in range(14, 381, 3):
        loss = min((x[19] - x[19 - i]) // i for i in range(1, min(19, d // 2) + 1))
        assert loss > 0
        bounds[d] = 20 * x[19] - d * loss
    assert max(bounds.values()) == bounds[2]
    return bounds


def twenty_one():
    # No pairs at depth 13. A triple gives at least three nonzero child
    # pair counts. Otherwise total child deficit is divisible by twelve.
    row = general(14, 20)
    other = max(row[1:])
    assert other < row[0]
    bounds = twenty()
    assert bounds[2] == row[0]
    # Total deficit above 21*2 is at least six. Either one child loses
    # at least six incidences, or at least two lose three each.
    return max(18 * row[0] + 3 * other,
               20 * row[0] + max(y for d, y in bounds.items() if d >= 8),
               19 * row[0] + 2 * bounds[5])


@cache
def general(p, m, f=0):
    if m < 2 or p >= N - 2:
        return (0,)
    if f and p not in (15, 16):
        return general(p, m)
    out = []
    for e in range(min(m, comb(m, 2) - f) + 1):
        pairs = e * weight(p, 2)
        if m < 3 or (m == 3 and e + f) or p == N - 3:
            out.append(pairs)
            continue
        scores = []
        for g in range(3):
            row = []
            for j in range(min(f, 2, m - 1 - g) + 1):
                a = m - 1 - g - j
                if g:
                    child = ordered(p + 1, a, g)
                else:
                    keep = max(0, max(e, f) - 2 * j)
                    child = general(p + 1, a, keep)
                row.append(max(child))
            scores.append(row)
        best = allocation(m, e, f, False, scores)
        if not e and (p, m) == (14, 20):
            best = min(best, max(twenty().values()))
        if not e and (p, m) == (13, 21):
            best = min(best, twenty_one())
        out.append(pairs + best)
    return tuple(out) or (0,)


def upper():
    cases = (max(general(0, N)) // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert cases == (473988717, 49261222, 28073183)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 2 * 358326 < lo <= hi and 10000 * hi < 2032 * comb(N, 17)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
