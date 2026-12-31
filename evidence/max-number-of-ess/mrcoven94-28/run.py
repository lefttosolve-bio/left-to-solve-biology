"""Finite ESS certificate on 26 strategies. No external data."""

if not __debug__:
    raise SystemExit(1)

from functools import cache
from itertools import combinations, permutations
from math import factorial, comb, gcd
import json

N = 26
M = 1000000
CELLS = tuple(
    (r, c) for c in range(7) for r in range(4) if (r, c) not in ((0, 5), (1, 6))
)


def entry(x, y):
    return int(x == y) - M * ((x[0] == y[0]) + (x[1] == y[1]))


A = tuple(tuple(entry(x, y) for y in CELLS) for x in CELLS)


def representatives():
    # Three two-cell columns connecting all four rows, plus four singletons.
    single = (1, 2, 4, 8)
    edges = [a + b for a, b in combinations(single, 2)]
    for a, b, c in combinations(edges, 3):
        if a | b | c != 15:
            continue
        columns = single + (a, b, c)
        for x, y in permutations(columns, 2):
            if x & 1 or y & 2:
                continue
            yield tuple(t for t in columns if t not in (x, y)) + (x, y)


def mask_of(cols):
    return sum(1 << i for i, (r, c) in enumerate(CELLS) if cols[c] >> r & 1)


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
    assert len(CELLS) == len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert M == 1000**2 and 11 * 28 < 1000
    # The adjacent transpositions generate all ordinary column permutations.
    for c in range(4):
        perm = [CELLS.index((r, j + (j == c) - (j == c + 1))) for r, j in CELLS]
        assert sorted(perm) == list(range(N))
        assert all(A[i][j] == A[perm[i]][perm[j]] for i in range(N) for j in range(N))
    masks = set()
    for cols in representatives():
        verify(mask_of(cols))
        for order in permutations(cols[:5]):
            mask = mask_of(order + cols[5:])
            assert mask.bit_count() == 10 and mask not in masks
            masks.add(mask)
    return len(masks)


@cache
def weight(p, s):
    return factorial(N) // factorial(p + s) * factorial(s)


def allocate(m, e, z, leaf):
    # t counts vertices of degree two. Then 2e-2t have degree one.
    lo = max(0, 2 * e - m)
    hi = e - leaf

    def value(t):
        return (m - 2 * e + t) * z[0] + (2 * e - 2 * t) * z[1] + t * z[2]

    return max(value(lo), value(hi))


@cache
def patterns(m, x, y, i=0):
    if i == 8:
        return ((m,),) if x == y == 0 else ()
    j, k = divmod(i, 3)
    return tuple(
        (l,) + tail
        for l in range(min(m, x + y) + 1)
        if l * (2 - j) <= x and l * (2 - k) <= y
        for tail in patterns(m - l, x - l * (2 - j), y - l * (2 - k), i + 1)
    )


def residue_bounds(m, e, f, links):
    # Histogram of (pair degree, forbidden degree) at a vertex.
    if f:
        histograms = patterns(m, 2 * (m - e), 2 * (m - f))
    else:
        histograms = (
            (m - 2 * e + t, 0, 0, 2 * e - 2 * t, 0, 0, t, 0, 0)
            for t in range(max(0, 2 * e - m), e + 1)
        )
    best = best_tree = 0
    for hist in histograms:
        # Only a sum divisible by three can count all triple incidences.
        a, b, h = 0, -(factorial(N) ** 2), -(factorial(N) ** 2)
        for i, count in enumerate(hist):
            if not count:
                continue
            j, k = divmod(i, 3)
            v = links[j + k][j > 0]
            x, y, z = (max(v[l::3], default=0) for l in range(3))
            for _ in range(count):
                a, b, h = (
                    max(a + x, b + z, h + y),
                    max(a + y, b + x, h + z),
                    max(a + z, b + y, h + x),
                )
        best = max(best, a)
        if not e or sum(hist[3:6]) >= 2:
            best_tree = max(best_tree, a)
    return best, best_tree


def dual_bounds(p, m, e, f, cap, links):
    c = len(links) - 1
    free = [max(row) for row, _ in links]
    path = [max(trees) for _, trees in links]
    normal = trees = None
    prices = (
        {(path[c] - path[2]) // (c - 2), (free[cap] - free[0]) // cap}
        if cap <= c and c > 2
        else {0}
    )
    if p <= 13 and m >= 6 and e >= m - 2:
        prices.update(x - y for row in (free, path) for x, y in zip(row[1:], row))
    if p <= 12 and e >= m - 1 and m >= 7:
        prices.update(
            (row[i] - row[j]) // (i - j)
            for row in (free, path)
            for i in range(2, c + 1)
            for j in range(i - 1)
        )
    for price in prices:
        a = [x - price * d for d, x in enumerate(path)]
        z = [
            max(x - price * d for d, x in enumerate(free[: cap + 1])),
            max(a[1 : 2 + cap]),
            max(a[2:]),
        ]
        base = 2 * (e + f) * price
        bound = base + allocate(m, e, z, 0)
        if normal is None or bound < normal:
            normal = bound
        if 0 < e < m:
            bound = base + allocate(m, e, z, 1)
            if trees is None or bound < trees:
                trees = bound
    return normal, normal if trees is None else min(normal, trees)


@cache
def table(p, m, F=()):
    if m < 2 or p >= N - 2:
        return (0,), (0,)
    full = []
    forest = []
    f = sum(F)
    cap = sum(min(2, g) for g in F)
    c = min(m - 1, 2 + cap)
    for e in range(min(m, comb(m, 2) - f, c * m // 2 - f) + 1):
        pairs = e * weight(p, 2)
        alpha = min(m - (max((e,) + F) + 1) // 2, m - (e + f + c - 1) // c, N - 1 - p)
        if alpha < 3:
            full.append(pairs)
            if e < m:
                forest.append(pairs)
            continue
        dense = len(F) == 1 and m >= 10 and min(e, f) >= m - 2
        links = []
        # Pass edge-disjoint forbidden graphs down to the vertex link.
        for d in range(c + 1):
            r = m - 1 - d
            keep = tuple(
                sorted((g - 2 * d for g in (e,) + F if g > 2 * d), reverse=True)
            )
            # Discard graphs to limit the number of states.
            if p < 9 or r > 16 or p > 14 or r < 5:
                keep = ()
            elif r > 13 or p > 13:
                keep = keep[:1]
            elif r > 8 or p != 12:
                keep = keep[:2]
            else:
                keep = keep[:3]
            links.append(table(p + 1, r, keep))
        if not F or dense:
            normal, trees = residue_bounds(m, e, f, links)
        else:
            normal, trees = dual_bounds(p, m, e, f, cap, links)
        # The weight of all larger members is a multiple of step.
        step = weight(p, 3)
        for r in range(4, alpha + 1):
            step = gcd(step, weight(p, r))
        full.append(pairs + normal - normal % step)
        if e < m:
            forest.append(pairs + trees - trees % step)
    return tuple(full) or (0,), tuple(forest) or (0,)


def upper():
    return max(1, *(t + max(table(0, N - t)[t > 0]) // factorial(N) for t in range(3)))


def main():
    lo = lower()
    assert lo == 33840 and lo**24 > 15120**N
    hi = upper()
    assert lo <= hi == 3266505 < comb(N, 13)
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
