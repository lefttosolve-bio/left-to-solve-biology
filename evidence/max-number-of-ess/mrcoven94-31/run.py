"""Finite certificate for the maximum ESS count at order 29."""

if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from itertools import combinations, permutations
from math import comb, factorial

N = 29
M = 1000000
CELLS = tuple((i % 4, i // 4) for i in range(28)) + ((3, 6),)


def entry(i, j):
    r, c = CELLS[i]
    u, v = CELLS[j]
    return int(i == j) - M * ((r == u) + (c == v))


A = tuple(tuple(entry(i, j) for j in range(N)) for i in range(N))


def representatives():
    # A tree on four rows, with one extra leaf column per row.
    singles = (1, 2, 4, 8)
    edges = [a + b for a, b in combinations(singles, 2)]
    for a, b, c in combinations(edges, 3):
        if a | b | c != 15:
            continue
        columns = singles + (a, b, c)
        for last in columns:
            ordinary = tuple(t for t in columns if t != last)
            yield ordinary, last
            if last & 8:
                yield ordinary, last + 8  # replace bit 3 by bit 4


def mask_of(cols, last):
    return (last << 24) + sum(v << (4 * i) for i, v in enumerate(cols))


def lower():
    assert len(CELLS) == len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert M == 1000**2 and 11 * 28 < 1000
    assert 2 * (1000 - 7) * 4 > (1000 + 4) * 7
    # Adjacent exchanges of the first six columns preserve A.
    for c in range(5):
        perm = [i + 4 * ((i // 4 == c) - (i // 4 == c + 1)) for i in range(N)]
        assert sorted(perm) == list(range(N))
        assert all(A[i][j] == A[perm[i]][perm[j]] for i in range(N) for j in range(N))
    seen = set()
    base = extra = 0
    for cols, last in representatives():
        verify(mask_of(cols, last))
        if last & 16:
            extra += 1
        else:
            base += 1
        for order in permutations(cols):
            mask = mask_of(order, last)
            assert mask.bit_count() == 10 and mask not in seen
            seen.add(mask)
    assert (base, extra) == (112, 40)
    assert len(seen) == (base + extra) * factorial(6) == 109440
    return len(seen)


def verify(mask):
    assert 0 < mask < (1 << N) and mask.bit_count() == 10
    s = [j for j in range(N) if mask & (1 << j)]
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
    z = [0] * N
    for k in reversed(range(size)):
        row = rows[k]
        rhs = det * row[-1] - sum(row[j] * z[s[j]] for j in range(k + 1, size))
        z[s[k]], rem = divmod(rhs, row[k])
        assert rem == 0
    z[b] = det - sum(z)
    assert sum(z) == det
    assert min(z) >= 0
    assert all((z[i] > 0) == bool(mask & (1 << i)) for i in range(N))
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


def boosted(row, missing):
    # Count larger members via pairs covered by triples only.
    z = weight(14, 2)
    return [
        k * z + ((value - k * z) * 10 + 9 - missing) // (10 - missing)
        for k, value in enumerate(row)
    ]


def no_pairs():
    # Seventeen vertices, no pairs. Total triple deficit is 2 mod 3.
    target = 90 * weight(12, 3) + 272 * weight(12, 4)
    x = general(13, 16)
    assert len(x) == 17
    for total, limit in ((8, 4), (11, 16)):
        loss = min((x[16] - x[16 - k]) // k for k in range(1, limit + 1))
        assert loss >= 0 and 17 * x[16] - total * loss <= target

    z = weight(14, 2)
    two = ordered(14, 13, 2)
    one = ordered(14, 14, 1)
    assert len(two) == 13 and len(one) == 14
    # Deficit five. At most two pairs are uncovered.
    for u in range(3):
        single = 5 - 2 * u
        score = (
            (136 - u - single) * max(boosted(two, 2))
            + single * max(boosted(one, 2))
            + u * 15 * z
        )
        assert 89 * weight(12, 3) + 2 * score <= target

    # Deficit two. One uncovered pair. A larger set depresses
    # the bounds at nine or more covered pairs.
    row = boosted(two, 1)
    assert max(row) == 12 * z
    score = 126 * max(row) + 9 * max(row[:11]) + 15 * z
    assert 90 * weight(12, 3) + 2 * score <= target
    assert (135 * 12 + 15) // 6 == 272
    return target


def all_pairs_degree_two():
    # The seventeen vertex links all have two singleton witnesses.
    x = ordered(13, 14, 2)
    z = weight(13, 2)
    target = 73 * weight(12, 3)
    assert len(x) == 14 and max(x) == 13 * z
    assert (17 * 13) // 3 == 73
    assert (13 * 13 + 4 * 11) // 3 == 71
    assert 71 * weight(12, 3) + weight(12, 4) <= target
    assert 12 * max(x) + 5 * max(x[:12]) <= target
    return target


@cache
def general(p, m, f=0):
    if m < 2 or p >= N - 2:
        return (0,)
    if f and p not in (13, 14):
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
        if (p, m, e) == (12, 17, 0):
            best = min(best, no_pairs())
        if (p, m, e) == (12, 17, 17):
            best = min(best, all_pairs_degree_two())
        out.append(pairs + best)
    return tuple(out) or (0,)


def upper():
    cases = (max(general(0, N)) // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert cases == (18021006, 3272200, 1808859)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo <= hi and 100 * hi < 24 * comb(N, 14)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
