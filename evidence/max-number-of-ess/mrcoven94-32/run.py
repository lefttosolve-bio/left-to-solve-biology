"""Finite ESS certificate on 31 strategies. No external data."""

if not __debug__:
    raise SystemExit(1)

from functools import cache
from itertools import combinations, permutations
from math import comb, factorial
import json

N = 31
M = 1000000
CELLS = tuple((r, c) for c in range(7) for r in range(4))


def entry(i, j):
    if i >= 28 or j >= 28:
        return int(i == j) - M if min(i, j) >= 28 else 0
    x, y = CELLS[i], CELLS[j]
    return int(x == y) - M * ((x[0] == y[0]) + (x[1] == y[1]))


A = tuple(tuple(entry(x, y) for y in range(N)) for x in range(N))


def representatives():
    # Three two-cell columns connecting all four rows, plus four singletons.
    single = (1, 2, 4, 8)
    edges = [a + b for a, b in combinations(single, 2)]
    for a, b, c in combinations(edges, 3):
        if a | b | c != 15:
            continue
        yield single + (a, b, c)


def mask_of(cols):
    return sum(col << (4 * j) for j, col in enumerate(cols))


def verify(mask):
    assert 0 < mask < (1 << N) and mask.bit_count() == 11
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
    assert sum(z) == det and min(z) >= 0
    assert all((z[i] > 0) == bool(mask & (1 << i)) for i in range(N))
    s.append(b)
    pay = [sum(row[j] * z[j] for j in s) for row in A]
    for i, value in enumerate(pay):
        if z[i]:
            assert value == pay[b]
        else:
            assert value < pay[b]


def lower():
    assert len(CELLS) == 28 and len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert M == 1000**2 and 11 * 28 < 1000
    assert 2 * (1000 - 7) * 4 > (1000 + 4) * 7
    # Generators of S_7 on columns and S_3 on the last block.
    for c in range(8):
        perm = list(range(N))
        if c < 6:
            for r in range(4):
                i = 4 * c + r
                perm[i], perm[i + 4] = i + 4, i
        else:
            i = 28 + c - 6
            perm[i], perm[i + 1] = i + 1, i
        assert sorted(perm) == list(range(N))
        assert all(A[i][j] == A[perm[i]][perm[j]] for i in range(N) for j in range(N))
    seen = set()
    for cols in representatives():
        verify(mask_of(cols) | (1 << 28))
        for order in permutations(cols):
            grid = mask_of(order)
            for i in range(28, N):
                mask = grid | (1 << i)
                assert mask.bit_count() == 11 and mask not in seen
                seen.add(mask)
    assert len(seen) == 16 * factorial(7) * 3 == 241920
    return len(seen)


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
        out.append(e * weight(p, 2) + min(extra, best))
    return tuple(out)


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
        out.append(pairs + best)
    return tuple(out) or (0,)


def upper():
    total = max(general(0, N))
    assert 68 * total == 15 * comb(N, 15) * factorial(N)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert cases == (66295631, 9397134, 5568515)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo <= hi and 10000 * hi < 2206 * comb(N, 15)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
