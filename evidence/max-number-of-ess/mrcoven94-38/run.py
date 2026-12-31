"""Exact finite ESS bounds for 37 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from itertools import combinations
from math import comb, factorial

N = 37
M = 1200000
COLUMNS = (7, 11, 11, 11, 13, 13, 13, 14, 14, 14, 14, 15)
BITS = (1, 2, 4, 8)


def matrix(cells):
    return tuple(
        tuple(
            int(i == j)
            - M * ((i % 4 == j % 4) + (i // 4 == j // 4))
            + (M // 12) * ((i % 4 == 3) + (j % 4 == 3))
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


def assignments(masks):
    # Bits mark the masks already used in earlier labelled columns.
    assert len(set(masks)) == 7 and len(masks) == 12
    dp = {0: 1}
    for col in COLUMNS:
        nxt = {}
        for i, mask in enumerate(masks):
            if col & mask != mask:
                continue
            bit = 1 << i
            for used, count in dp.items():
                if not used & bit:
                    key = used | bit
                    nxt[key] = nxt.get(key, 0) + count
        dp = nxt
    # Erase the labels on the two, two, two and three singleton copies.
    result, rem = divmod(dp.get(4095, 0), factorial(2) ** 3 * factorial(3))
    assert rem == 0
    return result


def lower():
    keep = [i for i in range(48) if COLUMNS[i // 4] & BITS[i % 4]]
    A = matrix(keep)
    full = matrix(range(48))
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert all(
        A[i][j] == full[u][v] for i, u in enumerate(keep) for j, v in enumerate(keep)
    )
    assert M % 12 == 0 and M >= 1000**2 and 16 * 48 < 1000
    assert all((d + 1) * (4000 - 48) > 1000 * (4 * d + 3) + 48 for d in (2, 3))
    # Target row totals and equal column totals, in units of 1/144.
    y = (
        ((4, 4, 4, 0),)
        + ((4, 4, 0, 4),) * 3
        + ((4, 0, 4, 4),) * 3
        + ((0, 4, 4, 4),) * 4
        + ((5, 1, 1, 5),)
    )
    assert tuple(sum(b for b, x in zip(BITS, col) if x) for col in y) == COLUMNS
    assert all(sum(col) == 12 and min(col) >= 0 for col in y)
    assert tuple(map(sum, zip(*y))) == (33, 33, 33, 45)
    for c in range(11):
        perm = [i + 4 * ((i // 4 == c) - (i // 4 == c + 1)) for i in range(48)]
        assert sorted(perm) == list(range(48))
        assert all(
            full[i][j] == full[perm[i]][perm[j]] for i in range(48) for j in range(48)
        )
    counts = {}
    for tree in trees():
        masks = BITS + BITS + (8,) + tree
        verify(full, masks)
        assert tree not in counts
        counts[tree] = assignments(masks)
    assert len(counts) == 16
    assert sum(counts.values()) == 2921976
    return sum(counts.values())


def verify(A, masks):
    n = len(A)
    s = [i for i in range(n) if masks[i // 4] & BITS[i % 4]]
    assert len(s) == 15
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
            # The first large member can charge all its subsets to first
            # occurrences or unused slots. Reverse for the last member.
            # Each two exchanges force one extra pair slot in each direction.
            loss = ((h + 1) // 2) * cost.get(2, 0)
            extra = max(weight(p, 3), extra - excess - loss)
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
            # The first k negatives require at least this many larger positives.
            needs = [
                max(1 + int(k > a), (k + max(0, k - a) + 1) // 2)
                for k in range(1, h + 1)
            ]
            if any(n > pos for n in needs):
                continue
            deg = [h - 1 + pos - n + c for n in needs]
            deg += [sum(n < r for n in needs) + c for r in range(1, pos + 1)]
            limit = max(limit, sum(max(0, z - 1) for z in deg))
        out.append((a, b, c, limit + 3 * a))
    return out


@cache
def offers(p, m, X):
    z = weight(p + 1, 2)
    J = range(len(X))
    rows = [[ordered(p + 1, m - 1 - g - j, g) for j in J] for g in range(3)]
    bids = []
    # t prices triple incidences at nonisolates. w prices forbidden degrees.
    for i in range(13):
        t = i * z // 20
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
            bids.append((t, u, v, x, w))
    return bids


@cache
def sharp(p, m, e, f):
    # At most one positive direction gives an order immediately.
    best = ordered(p, m, 0)[e]
    J = range(min(f, 2) + 1)
    X = [max(general(p + 1, m - 1 - j, max(0, max(e, f) - 2 * j))) for j in J]
    bids = offers(p, m, tuple(X))
    for a, b, c, limit in limits(m, e):
        val = min(t * limit + a * u + b * v + c * x - 2 * f * w for t, u, v, x, w in bids)
        best = max(best, e * weight(p, 2) + val)
    return best


@cache
def general(p, m, f=0):
    if m < 2 or p >= N - 2:
        return (0,)
    if f and p not in (16, 17, 18):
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
        if 15 <= p <= 19 and m >= N - p - 2 and e >= 3:
            best = min(best, sharp(p, m, e, f) - pairs)
        out.append(pairs + best)
    return tuple(out) or (0,)


def upper():
    total = max(general(0, N))
    assert 5187 * total == 15965443552652 * factorial(N)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert cases == (3077972537, 242522677, 144939516)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 2900000 < lo <= hi and lo**24 > 15120**37
    assert comb(N, 18) == 17672631900
    assert 10000 * hi <= 1742 * comb(N, 18)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
