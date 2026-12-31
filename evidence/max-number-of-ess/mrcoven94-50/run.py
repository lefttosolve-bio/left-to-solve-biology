"""Exact finite ESS bounds for 49 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial

N = 49
T = 10**9
Q = 16 * T
M = 10**42
BITS = (1, 2, 4, 8, 16)
QUOTA = (3, 3, 2, 2, 2)
COLUMNS = (7, 7, 11, 11, 19, 19, 13, 13, 21, 21, 25, 14, 22, 26, 26, 30)
DELTA = (796, 324, -248, -921, 49)
# For each mask, linear offsets in row order, then pair offsets
# in lexicographic order on the retained rows.
DATA = {
    7: ((0, -2802, 0), (207860, 209255, 208325)),
    11: ((0, -4563, 0), (216585, 217140, 214345)),
    19: ((0, -3105, 469), (204305, 206860, 205520)),
    13: ((0, -6007, -3635), (234760, 235315, 229980)),
    21: ((0, 469, 469), (206910, 206860, 205980)),
    25: ((0, -600, -1547), (217500, 216945, 214050)),
    14: ((0, -2072, 0), (236055, 234840, 231480)),
    22: ((0, 502, 785), (217075, 221185, 216145)),
    26: ((0, 2182, 1257), (217610, 218825, 214160)),
    30: ((0, -11691, -10436, -16785), (250000, 248300, 246500, 235560, 231450, 229215)),
}


ROWS = tuple(tuple(i for i in range(5) if c >> i & 1) for c in COLUMNS)
CELLS = tuple((c, i) for c, rows in enumerate(ROWS) for i in rows)
X = tuple((q + 1) * T - T // 5 - d for q, d in zip(QUOTA, DELTA))
L = {}
D = {}
for col, allowed in enumerate(ROWS):
    linear, pairs = DATA[COLUMNS[col]]
    assert len(linear) == len(allowed) and len(pairs) == comb(len(allowed), 2)
    for i, y in zip(allowed, linear):
        L[col, i] = y
        D[col, i, i] = 0
    for (i, j), y in zip(combinations(allowed, 2), pairs):
        D[col, i, j] = D[col, j, i] = T + y


def entry(c, i, b, j):
    penalty = M * ((c == b) + (i == j))
    cost = D[c, i, j] if c == b else 0
    return (M // T) * (X[i] + X[j]) + L[c, i] + L[b, j] - 16 * (penalty + cost)


def trees():
    # Orient away from row zero. Reverse order accumulates subtree totals.
    for edges in combinations(combinations(range(5), 2), 4):
        seen = {0}
        order = []
        for _ in range(4):
            for a, b in edges:
                if (a in seen) != (b in seen):
                    if b in seen:
                        a, b = b, a
                    order.append((a, b))
                    seen.add(b)
        if len(seen) == 5:
            yield order


@cache
def leaves(mask, q):
    if not mask:
        return int(not any(q))
    c = mask.bit_length() - 1
    return sum(
        leaves(mask ^ (1 << c), q[:i] + (q[i] - 1,) + q[i + 1:])
        for i in ROWS[c] if q[i]
    )


def representative(A, placement, mask):
    support = [(c, i) for c, a, b, _, _ in placement for i in (a, b)]
    q = QUOTA
    while mask:
        c = mask.bit_length() - 1
        mask ^= 1 << c
        for i in ROWS[c]:
            if q[i]:
                left = q[:i] + (q[i] - 1,) + q[i + 1:]
                if leaves(mask, left):
                    support.append((c, i))
                    q = left
                    break
    assert not any(q)
    verify(A, sorted(CELLS.index(x) for x in support))


def options(tree):
    need = [x - T * q for x, q in zip(X, QUOTA)]
    choices = []
    for a, b in reversed(tree):
        y = need[b]
        assert T // 10 < y < T - T // 10
        need[a] -= T - y
        row = []
        for c, allowed in enumerate(ROWS):
            if a in allowed and b in allowed:
                # Scaled residual payoffs at the exact target margins.
                g = {i: T * L[c, i] - (T - y) * D[c, i, a] - y * D[c, i, b]
                     for i in allowed}
                gaps = tuple((i, g[a] - g[i]) for i in allowed if i != a and i != b)
                row.append((c, a, b, g[b] - g[a], gaps))
        choices.append(row)
    assert need[0] == 0
    return reversed(choices)


def lower():
    A = tuple(tuple(entry(c, i, b, j) for b, j in CELLS) for c, i in CELLS)
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert sum(X) == Q and all(T // 10 < (q + 1) * T - x < T // 3
                               for q, x in zip(QUOTA, X))
    assert max(map(abs, L.values())) < T and max(map(abs, D.values())) < 2 * T
    assert all(d > 0 for (c, i, j), d in D.items() if i != j)
    assert 50 * max(map(abs, DELTA)) < T
    assert M % T == 0 and T % 5 == 0 and 6 * T * 10**30 < M
    assert 21 * 10 * Q < T * 10**15
    assert M > 2 * T * (20 * 21)**2
    assert 10 * 21 * 4 * T * Q < T * 10**15
    # Minimum within-column gap for any singleton choice.
    single = min(T * (L[c, i] - L[c, j] + D[c, i, j])
                 for c, i in CELLS for j in ROWS[c] if j != i)
    total = candidates = checked = 0
    samples = set()
    for tree in trees():
        witnessed = False
        for placement in product(*options(tree)):
            bits = {1 << e[0] for e in placement}
            if len(bits) < 4:
                continue
            mask = 65535 - sum(bits)
            ways = leaves(mask, QUOTA)
            if not ways:
                continue
            candidates += ways
            u = [0] * 5
            for c, a, b, diff, gaps in placement:
                u[b] = u[a] + diff
            assert single - max(u) + min(u) > T
            worst = min(gap + u[i] - u[a]
                        for c, a, b, diff, gaps in placement for i, gap in gaps)
            assert abs(worst) > T
            if worst > 0:
                total += ways
                if not witnessed:
                    # Supplement the uniform gap checks with independent
                    # face solves stratified by degrees on the two quotas.
                    deg = [sum(i in e for e in tree) for i in range(5)]
                    key = (tuple(sorted(deg[:2])), tuple(sorted(deg[2:])))
                    if key not in samples:
                        representative(A, placement, mask)
                        samples.add(key)
                    witnessed = True
        assert witnessed
        checked += 1
    assert len(samples) == 9
    assert checked == 125 and candidates == 408653704
    assert total == 385472392
    return total


def verify(A, s):
    n = len(A)
    assert len(set(s)) == len(s) == 20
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
        if p < 19:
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
            # At least h pair occurrences are unused per direction.
            loss = h * cost.get(2, 0)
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
    # Keep the union of all forbidden layers since depth 21.
    m = N - p
    if m <= 2:
        return 0
    if f and not 22 <= p <= 25:
        return general(p)
    width = 1 + min(f, max(0, 2 * (p - 21)))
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
        if value > best and 21 <= p <= 25 and e >= 3:
            value = min(value, sharp(p, m, e, f, free, width, scores))
        best = max(best, value)
    return best


def upper():
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )

    assert 49884120 * total == 419278522712716943407 * factorial(N)
    assert cases == (8405049998130, 3058382849415, 1844405614252)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo**24 > 15120**N and 385000000 <= lo <= hi
    assert comb(N, 24) == 63205303218876
    assert 1000 * hi <= 133 * comb(N, 24)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
