"""Exact finite ESS bounds for 51 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial

N = 51
T = 10**9
Q = 17 * T
M = 10**42
QUOTA = (3, 3, 3, 2, 2)
COLUMNS = (7, 7, 11, 11, 19, 19, 13, 13, 21, 21, 25, 14, 14, 22, 22, 26, 28)
DELTA = (540, 620, -162, -1037, 39)
# For each mask, linear offsets in row order, then pair offsets
# in lexicographic order on the retained rows.
DATA = {
    7: ((0, -2717, -147), (206397, 207370, 207515)),
    11: ((0, -5219, -790), (219115, 218494, 216075)),
    19: ((0, -3010, -46), (205113, 206730, 205951)),
    13: ((0, -5986, -4811), (232711, 231708, 225621)),
    21: ((0, -186, 505), (209146, 209524, 208528)),
    25: ((0, -882, -2478), (225866, 224558, 222095)),
    14: ((0, -2868, -1545), (233594, 231978, 226037)),
    22: ((0, 581, 1248), (214580, 214645, 213656)),
    26: ((0, 2943, 1829), (217941, 213032, 209170)),
    28: ((0, 2469, 6694), (193501, 235120, 202033)),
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
    return (M // T) * (X[i] + X[j]) + L[c, i] + L[b, j] - 17 * (penalty + cost)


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
            if c and COLUMNS[c] == COLUMNS[c - 1]:
                continue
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
    assert 22 * 10 * Q < T * 10**15
    assert M > 2 * T * (21 * 22)**2
    assert 10 * 22 * 4 * T * Q < T * 10**15
    # Minimum within-column gap for any singleton choice.
    single = min(T * (L[c, i] - L[c, j] + D[c, i, j])
                 for c, i in CELLS for j in ROWS[c] if j != i)
    total = candidates = checked = 0
    groups = [sum(1 << i for i, x in enumerate(COLUMNS) if x == mask)
              for mask in COLUMNS]
    samples = set()
    for tree in trees():
        witnessed = False
        for pattern in product(*options(tree)):
            # Assign repeated masks in column order. Each edge can
            # choose any unused copy, with identical target gaps.
            placement = []
            mask = (1 << len(COLUMNS)) - 1
            mult = 1
            for c, a, b, diff, gaps in pattern:
                copies = groups[c] & mask
                if not copies:
                    break
                mult *= copies.bit_count()
                bit = copies & -copies
                mask -= bit
                placement.append((bit.bit_length() - 1, a, b, diff, gaps))
            if len(placement) < 4:
                continue
            ways = mult * leaves(mask, QUOTA)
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
                    key = (tuple(sorted(deg[:3])), tuple(sorted(deg[3:])))
                    if key not in samples:
                        representative(A, placement, mask)
                        samples.add(key)
                    witnessed = True
        assert witnessed
        checked += 1
    assert len(samples) == 9
    assert checked == 125 and candidates == 927645576
    assert total == 871548440
    return total


def verify(A, s):
    n = len(A)
    assert len(set(s)) == len(s) == 21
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
            # First and last have separate, equal savings.
            saving = h
            if k >= 5:
                saving = max(h, 2 * h - 2 * (k - 3))
            extra = max(weight(p, 3), extra - excess - saving * cost.get(2, 0))
            if k == cap == 4:
                extra = min(extra, 4 * weight(p, 3) + h * weight(p, 4))
        out.append(e * weight(p, 2) + min(extra, best))
    return tuple(out)


def cycle_charge(m, e, two, negs):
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
            base += negs[neg]
            skip = curr
            if l != 1 and l != pos - 1:
                gain = negs[neg + 1] - negs[neg]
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
        # For each k, maximize over j, then apply the capped linear
        # penalty by a backward pass and take prefix maxima.
        vals = [0] * m
        for j, row in enumerate(rows):
            for k, val in enumerate(row):
                vals[k] = max(vals[k], val + w * j)
        for k in reversed(range(m - 1)):
            vals[k] = max(vals[k], vals[k + 1] - t)
        for k in range(1, m):
            vals[k] = max(vals[k], vals[k - 1])
        scores.append(vals)
    return scores


@cache
def negative(p, m, width, w, v):
    # d forbidden neighbors with negative sign reduce the partner cap.
    z = weight(p + 1, 2)
    rows = [ordered(p + 1, m - 3 - j, 2) for j in range(width)]
    return [
        max(val + v * j + (w - v) * d - z * max(0, k - max(0, r - d))
            for j, row in enumerate(rows) for k, val in enumerate(row)
            for d in range(j + 1))
        for r in range(m)
    ]


@cache
def charge_at(p, m, e, width, a, i, split):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = z if not a else 3 * z // 4
    v = 2 * z // 20 if split else w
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
        charge = cycle_charge(m, e, two, negative(p, m, width, w, v) if split else two)
    iso = max(max(ordered(p + 1, m - 1 - j, 0)) + 4 * t + w * j for j in range(width))
    return charge + 3 * a * t, iso, w + v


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
        prices_to_try = (12, 15, 10, 13, 11, 14) if width > 1 else (0,)
        if not a and p == 23 and f:
            prices_to_try = (None,) + prices_to_try
        for price in prices_to_try:
            split = price is None
            charge, iso, edge = charge_at(p, m, e, width, a, 12 if split else price, split)
            val = min(val, charge + c * max(iso, free) - f * edge)
            if e * weight(p, 2) + val <= best:
                break
        best = max(best, e * weight(p, 2) + val)
    return best


@cache
def general(p, f=0):
    # Only a vertex incident to neither graph needs general recursion.
    # Keep the union of all forbidden layers since depth 22.
    m = N - p
    if m <= 2:
        return 0
    if f and not 23 <= p <= 26:
        return general(p)
    width = 1 + min(f, max(0, 2 * (p - 22)))
    best = 0
    edges = range(min(m, comb(m, 2) - f) + 1)
    start = {22: 3, 23: 14, 24: 20, 25: 22, 26: 24}.get(p, m)
    for e in sorted(edges, key=lambda e: abs(e - start)):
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
        if value > best and 22 <= p <= 26 and e >= 3:
            value = min(value, sharp(p, m, e, f, free, width, scores))
        best = max(best, value)
    return best


def check_exchange():
    # All amounts here are doubled. d fresh vertices, r veterans.
    for size in range(3, N + 1):
        for d in range(4):
            for r in range(size - d + 1):
                n = d + r
                if not n:
                    continue
                demand = 2 * (d + 1 if d else 0) + r
                pairs = comb(n, 2) + n * (size - n)
                # b=0 denotes the last large member, b=3 covers |B|>=3.
                for b in range(4):
                    if b == 3 and size == 3 or b == 1 and n == size:
                        continue
                    old = r if size - n > int(b == 1) else 0
                    charged = n if b == 1 else int(b == 2)
                    credit = int(b == 1 or b == 2 and size == 3)
                    left = demand - 2 * (pairs - old - charged + credit)
                    if left > 0:
                        assert size == 3 and left <= min(2, d)
                        if left == 2 and b == 2:
                            assert d == 3
    for k in range(5, N + 1):
        for d in range(4):
            for r in range(k - d + 1):
                fresh = comb(d, 2) + d * (k - d)
                unseen = max(0, comb(r, 2) - r // 2,
                             comb(r, 2) + r * (k - d - r) - 2 * r)
                assert 2 * (fresh + unseen) >= 2 * (d + 1 if d else 0) + r


def upper():
    check_exchange()
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )

    assert 3763881 * total == 119448670848583566592 * factorial(N)
    assert cases == (31735506741202, 5237538921785, 3310447085847)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert lo**24 > 15120**N and 870000000 <= lo <= hi
    assert comb(N, 25) == 247959266474052
    assert 1000 * hi <= 128 * comb(N, 25)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
