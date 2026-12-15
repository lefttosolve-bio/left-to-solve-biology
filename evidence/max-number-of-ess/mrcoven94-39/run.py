"""Exact finite ESS bounds for 38 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from itertools import combinations
from math import comb, factorial

N = 38
M = 1000000
COLUMNS = (7, 7, 11, 11, 13, 14, 15, 15, 15, 15, 15)
BITS = (1, 2, 4, 8)


def matrix(cells):
    return tuple(
        tuple(int(i == j) - M * ((i % 4 == j % 4) + (i // 4 == j // 4)) for j in cells)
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
    keep = [i for i in range(44) if COLUMNS[i // 4] & BITS[i % 4]]
    A = matrix(keep)
    full = matrix(range(44))
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert all(
        A[i][j] == full[u][v] for i, u in enumerate(keep) for j, v in enumerate(keep)
    )
    assert M == 1000**2 and 15 * 44 < 1000
    assert 3 * (1000 - 11) * 4 > (1000 + 4) * 11
    # Uniform margins in units of 1/132.
    y = tuple(tuple(12 // mask.bit_count() if b & mask else 0 for b in BITS)
              for mask in COLUMNS[:-1]) + ((1, 1, 5, 5),)
    assert tuple(sum(b for b, x in zip(BITS, col) if x) for col in y) == COLUMNS
    assert all(sum(col) == 12 and min(col) >= 0 for col in y)
    assert all(sum(row) == 33 for row in zip(*y))
    for c in range(10):
        perm = [i + 4 * ((i // 4 == c) - (i // 4 == c + 1)) for i in range(44)]
        assert sorted(perm) == list(range(44))
        assert all(
            full[i][j] == full[perm[i]][perm[j]] for i in range(44) for j in range(44)
        )
    counts = []
    for tree in trees():
        masks = BITS + BITS + tree
        verify(full, masks)
        counts.append(count(masks))
    assert sorted(counts) == (
        [208890] * 2 + [222630] * 2 + [257130] * 4
        + [264240] * 4 + [297720] * 2 + [305850] * 2
    )
    assert sum(counts) == 4155660
    return sum(counts)


def verify(A, masks):
    n = len(A)
    s = [i for i in range(n) if masks[i // 4] & BITS[i % 4]]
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
            # First and last have equal capacities, cancelling the
            # factor of two in the price constraints.
            k = m - h
            extra = sum(
                t * (comb(k, r) + h * comb(k - 1, r - 1) if r > 1 else k)
                for r, t in cost.items()
            )
            # Count singletons by exchange slot. First and last larger
            # members each use a complete layer of occurrences.
            excess = min(
                cost.get(s, 0) + sum(t * comb(s, r) for r, t in cost.items())
                - 2 * weight(p, s)
                for s in range(3, cap + 1)
            )
            assert excess >= 0
            extra = max(weight(p, 3), extra - excess)
        out.append(e * weight(p, 2) + min(extra, best))
    return tuple(out)


@cache
def limits(m, e):
    # a leaves, b degree-two vertices and c isolated vertices.
    out = []
    for b in range(max(0, 2 * e - m), e + 1):
        a = 2 * (e - b)
        c = m - a - b
        limit = 0
        for h in range(a + b + 1):
            pos = a + b - h
            if min(2 * pos, pos + b) < e:
                continue
            # d of the h negatives are leaves. The other negatives
            # need two neighbours apiece, all among the nonnegatives.
            for d in range(max(0, h - b), min(a, h) + 1):
                high = b - (h - d)  # degree-two nonnegatives
                needs = []
                for k in range(1, h + 1):
                    edges = k + max(0, k - d)
                    needs.append(max(1 + int(k > d), (edges + 1) // 2, edges - high))
                if needs and needs[-1] > pos:
                    continue
                deg = [h - 1 + pos - n + c for n in needs]
                deg += [sum(n < r for n in needs) + c for r in range(1, pos + 1)]
                limit = max(limit, sum(max(0, z - 1) for z in deg))
        out.append((a, b, c, limit + 3 * a))
    return out


@cache
def sharp(p, m, e, f):
    # At most one positive direction gives an order immediately.
    best = ordered(p, m, 0)[e]
    z = weight(p + 1, 2)
    J = range(min(f, 2) + 1)
    rows = [[ordered(p + 1, m - 1 - g - j, g) for j in J] for g in range(3)]
    X = [max(general(p + 1, m - 1 - j, max(0, max(e, f) - 2 * j))) for j in J]
    bids = []
    # t prices triple incidences at nonisolates. w prices forbidden degrees.
    for i in (0, 8, 9, 10, 11, 12, 13, 14, 15, 16):
        t = i * z // 25
        scores = [
            [max(x - t * k for k, x in enumerate(row)) for row in group]
            for group in rows[1:]
        ]
        # An ordered isolate may account for two exceptional triples.
        scores.append([max(X[j], max(rows[0][j]) + 4 * t) for j in J])
        prices = {0}
        for row in scores:
            for u, v in combinations(J, 2):
                prices.add((row[u] - row[v]) // (v - u))
        for w in prices:
            u, v, x = [max(row[j] + w * j for j in J) for row in scores]
            bids.append((t, u, v, x, 2 * f * w))
    for a, b, c, limit in limits(m, e):
        val = min(t * limit + a * u + b * v + c * x - cost for t, u, v, x, cost in bids)
        best = max(best, e * weight(p, 2) + val)
    return best


@cache
def general(p, m, f=0):
    if m < 2 or p >= N - 2:
        return (0,)
    if f and p not in (17, 18, 19):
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
        if 16 <= p <= 19 and m == N - p and e >= 3:
            best = min(best, sharp(p, m, e, f) - pairs)
        out.append(pairs + best)
    return tuple(out) or (0,)


def upper():
    cases = (max(general(0, N)) // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert cases == (5999768314, 428633859, 242573880)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo**24 > 15120**N and 4000000 < lo <= hi
    assert comb(N, 19) == 35345263800 and 100 * hi <= 17 * comb(N, 19)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
