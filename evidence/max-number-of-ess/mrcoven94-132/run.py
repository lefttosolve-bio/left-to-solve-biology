"""Exact finite ESS bounds for 128 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, permutations, product
from math import comb, factorial, gcd

comb = cache(comb)

N = 128
T = 10**14
M = 10**56

Q49 = (3, 3, 2, 2, 2)
C49 = (7, 7, 11, 11, 11, 13, 14, 19, 19, 21, 21, 22, 25, 26, 28, 30)
DELTA49 = (394672, 40836, -293000, -141836, -672)
DATA49 = {
    7: ((-10000000, -10000000, -9789795), (14522890, 15257910, 13931025)),
    11: ((9197089, 9197089, 10000000), (14522890, 14748020, 14305725)),
    13: ((10000000, -10000000, -10000000), (36755295, 35681195, 14515900)),
    14: ((9583134, 8899749, 10000000), (18398975, 19554440, 17762760)),
    19: ((-10000000, -9870753, -9463493), (13115355, 13712530, 13254315)),
    21: ((-9996027, -10000000, -9954521), (16328800, 16187530, 15215870)),
    22: ((-9540548, -10000000, -10000000), (17279315, 17587875, 16121695)),
    25: ((-10000000, -9559863, -10000000), (16574730, 16395065, 16028670)),
    26: ((10000000, 9998562, 9558425), (16530040, 17677260, 16028670)),
    28: ((10000000, 8223630, 8068390), (24568740, 25101315, 21186205)),
    30: ((10000000, -5361993, 3664056, -2542404), (38414835, 50000000, 45319455, 34607630, 29086420, 40827235)),
}

Q51 = (3, 3, 3, 2, 2)
C51 = (7, 7, 11, 11, 19, 19, 13, 13, 21, 21, 25, 14, 14, 22, 22, 26, 28)
DELTA51 = (312000, 312000, 652000, -318000, -958000)
DATA51 = {
    7: ((7336667, -8718333, -10000000), (-49020835, -47562500, -50000000)),
    11: ((3765000, -10000000, 3165000), (-34470835, -36408335, -35983335)),
    13: ((10000000, -7720000, 10000000), (-45645835, -46108335, -45683335)),
    14: ((-8080000, -10000000, 6990000), (-42820835, -42458335, -42033335)),
    19: ((10000000, -4105000, -6085000), (-36170835, -40233335, -37408335)),
    21: ((10000000, -5800000, -6365000), (-36045835, -38833335, -36008335)),
    22: ((10000000, 10000000, 10000000), (-33220835, -36008335, -33183335)),
    25: ((10000000, 4812500, -10000000), (-19420835, -20658335, -26545835)),
    26: ((-1260000, 10000000, -5162500), (-20008335, -21245835, -24795835)),
    28: ((-2551250, 10000000, -4462500), (-23114585, -23077085, -28295835)),
}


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


def verify(A, s, size):
    n = len(A)
    assert len(set(s)) == len(s) == size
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
    assert pay[b] < 0
    d = gcd(*z, pay[b])
    return [v // d for v in z], -pay[b] // d


def block(n, QUOTA, COLUMNS, DELTA, DATA, expected):
    width = len(COLUMNS)
    Q = width * T
    assert width in (16, 17) and len(QUOTA) == len(DELTA) == 5
    assert sum(QUOTA) == width - 4 and set(DATA) == set(COLUMNS)
    assert all(0 < c < 32 for c in COLUMNS)
    for mask in DATA:
        copies = [i for i, x in enumerate(COLUMNS) if x == mask]
        assert max(copies) - min(copies) + 1 == len(copies)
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
        return (M // T) * (X[i] + X[j]) + L[c, i] + L[b, j] - width * (penalty + cost) - 10 * M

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
        return verify(A, sorted(CELLS.index(x) for x in support), width + 4)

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

    A = tuple(tuple(entry(c, i, b, j) for b, j in CELLS) for c, i in CELLS)
    assert len(A) == n and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert sum(X) == Q and all(T // 10 < (q + 1) * T - x < T // 3
                               for q, x in zip(QUOTA, X))
    assert max(map(abs, L.values())) < T and max(map(abs, D.values())) < 2 * T
    assert all(d > 0 for (c, i, j), d in D.items() if i != j)
    assert 50 * max(map(abs, DELTA)) < T
    assert M % T == 0 and T % 5 == 0 and 6 * T * 10**38 < M
    assert 22 * 10 * Q < T * 10**19
    assert M > 2 * T * (21 * 22)**2
    assert 10 * 22 * 4 * T * Q < T * 10**19
    # Minimum within-column gap for any singleton choice.
    single = min(T * (L[c, i] - L[c, j] + D[c, i, j])
                 for c, i in CELLS for j in ROWS[c] if j != i)
    total = candidates = checked = 0
    groups = [sum(1 << i for i, x in enumerate(COLUMNS) if x == mask)
              for mask in COLUMNS]
    samples = {}
    patterns = accepted = 0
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
            patterns += 1
            u = [0] * 5
            for c, a, b, diff, gaps in placement:
                u[b] = u[a] + diff
            assert single - max(u) + min(u) > T
            worst = min(gap + u[i] - u[a]
                        for c, a, b, diff, gaps in placement for i, gap in gaps)
            assert abs(worst) > T
            if worst > 0:
                total += ways
                accepted += 1
                if not witnessed:
                    # Supplement the uniform gap checks with independent
                    # face solves stratified by degrees on the two quotas.
                    deg = [sum(i in e for e in tree) for i in range(5)]
                    key = (tuple(sorted(deg[:QUOTA.count(3)])), tuple(sorted(deg[QUOTA.count(3):])))
                    if key not in samples:
                        samples[key] = representative(A, placement, mask)
                    witnessed = True
        assert witnessed
        checked += 1
    assert len(samples) == 9
    assert max(map(max, A)) < 0
    assert checked == 125 and (patterns, accepted, candidates, total) == expected
    leaves.cache_clear()
    return A, tuple(samples.values()), total


BITS = (1, 2, 4, 8)


def row_trees(rows):
    edges = [u | v for u, v in combinations(BITS[:rows], 2)]
    for tree in combinations(edges, rows - 1):
        reached = 1
        for _ in tree:
            for edge in tree:
                if reached & edge:
                    reached |= edge
        if reached == (1 << rows) - 1:
            yield tree


def swaps(A, rows):
    cells = range(len(A))
    for c in range(len(A) // rows - 1):
        perm = [i + rows * ((i // rows == c) - (i // rows == c + 1)) for i in cells]
        assert sorted(perm) == list(cells)
        assert all(A[i][j] == A[perm[i]][perm[j]] for i in cells for j in cells)


def complete_block():
    cells = range(28)
    A = tuple(tuple(int(i == j) - 14000000 * ((i % 4 == j % 4) + (i // 4 == j // 4))
                    for j in cells) for i in cells)
    swaps(A, 4)
    assert 14000000 >= 2000**2 and 11 * 28 < 2000
    assert 2 * (2000 - 7) * 4 > 7 * (2000 + 4)
    reps = []
    for tree in row_trees(4):
        masks = BITS[:4] + tree
        s = [i for i in cells if masks[i // 4] & BITS[i % 4]]
        assert len(s) == 10 and len(set(masks)) == 7
        reps.append(verify(A, s, 10))
    assert len(reps) == 16
    return A, reps, len(reps) * factorial(7)


def lower():
    x, xs, a = block(49, Q49, C49, DELTA49, DATA49, (15003, 13890, 408463630, 387265024))
    y, ys, b = block(51, Q51, C51, DELTA51, DATA51, (8910, 8373, 927645576, 880679084))
    z, zs, c = complete_block()
    A = (tuple(row + (0,) * 79 for row in x)
         + tuple((0,) * 49 + row + (0,) * 28 for row in y)
         + tuple((0,) * 100 + row for row in z))
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(v) is int and v <= 0 for row in A for v in row)
    assert all(A[i][i] < 0 for i in range(N))
    assert (len(xs), len(ys), len(zs)) == (9, 9, 16)
    assert c == 80640

    # Check each padded representative against the full matrix. Retain
    # the largest inactive payoff in its block. All cross terms vanish.
    def products(reps, offset):
        for vec, cost in reps:
            entries = [(i + offset, v) for i, v in enumerate(vec) if v]
            pay = [sum(row[i] * v for i, v in entries) for row in A]
            end = offset + len(vec)
            assert not any(pay[:offset] + pay[end:])
            assert cost > 0 and min(vec) == 0
            assert all(pay[i] == -cost for i, v in entries)
            inactive = max(pay[i + offset] for i, v in enumerate(vec) if not v)
            yield len(entries), cost, inactive

    for X, Y, Z in product(products(xs, 0), products(ys, 49), products(zs, 100)):
        nx, u, px = X
        ny, v, py = Y
        nz, w, pz = Z
        l, m, r = v * w, u * w, u * v
        assert nx + ny + nz == 51
        assert -l * u == -m * v == -r * w
        assert max(l * px, m * py, r * pz) < -r * w
    return a * b * c


def endpoints():
    # A bit names a three-subset of five. The two halves of a mask
    # record first and last occurrences, oriented by its least vertex.
    triples = list(combinations(range(5), 3))
    for g in range(1, 6):
        edges = list(combinations(range(1, g), 2))
        for active in range(1, g + 1):
            price = [0]
            for T in triples:
                x = sum(i < active for i in T)
                y = sum(i < g for i in T)
                z = x * (12 + 9 * (3 - y))
                price += [v + z for v in price]
            # Quotient switching classes by permutations preserving activity.
            seen = set()
            for signs in range(1 << len(edges)):
                neg = [0] * g
                for idx, (u, v) in enumerate(edges):
                    if signs >> idx & 1:
                        neg[u] |= 1 << v
                        neg[v] |= 1 << u
                both = sum(
                    1 << j
                    for j, (u, v, w) in enumerate(triples)
                    if w < g and (neg[u] >> v ^ neg[u] >> w ^ neg[v] >> w) & 1
                )
                if both in seen:
                    continue
                for a in permutations(range(active)):
                    for b in permutations(range(active, g)):
                        perm = a + b
                        seen.add(sum(
                            1 << triples.index(tuple(sorted(perm[i] for i in T)))
                            for j, T in enumerate(triples) if both >> j & 1
                        ))
                dp = {both * 1025}
                for i in range(g):
                    options = []
                    for j, T in enumerate(triples):
                        if i not in T:
                            continue
                        other = (set(range(5)) - set(T)) | {i}
                        k = triples.index(tuple(sorted(other)))
                        first = 1 << (j + 10 * (neg[i] >> min(T) & 1))
                        last = 1 << (k + 10 * (1 - (neg[i] >> min(other) & 1)))
                        options.append(first | last)
                    if i >= active:
                        for u in range(5):
                            if u != i:
                                star = sum(
                                    1 << (j + 10 * (neg[i] >> min(T) & 1))
                                    for j, T in enumerate(triples)
                                    if i in T and u in T
                                )
                                rev = (star & 1023) << 10 | star >> 10
                                options.extend((star, rev))
                    dp = {mask | bits for mask in dp for bits in options}
                low = min(price[m & 1023] + price[m >> 10] for m in dp)
                assert 4 * low + 42 * (g - active) * (g - 1) >= 168 * active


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
    prices = set()
    for row in scores:
        prices.add((row[-1] - row[0], len(row) - 1))
    for num, den in prices:
        a, b, c = [max(den * y - num * j for j, y in enumerate(row)) for row in scores]
        slope = a - 2 * b + c
        val = ((m - 2 * e) * a + 2 * e * b + max(low * slope, high * slope) + 2 * f * num) // den
        if best is None or val < best:
            best = val
    return best


@cache
def units(s, a, r):
    # First r-subsets containing one side, last ones containing the other.
    return (comb(s - a, r - a) if r >= a else 0) + (comb(a, r - (s - a)) if r >= s - a else 0)


@cache
def constraints(p, r, s):
    return [(a, units(s, a, r), 2 * weight(p, s)) for a in range(r + 1)]


@cache
def prices(p, cap):
    # Nonnegative prices in doubled weight units.
    cost = {}
    for r in range(cap // 2, 0, -1):
        t = 0
        for s in (2 * r, 2 * r + 1):
            if 3 <= s <= cap:
                for a, c, v in constraints(p, r, s):
                    for i, y in cost.items():
                        v -= y * units(s, a, i)
                        if v <= 0:
                            break
                    t = max(t, (v + c - 1) // c)
                    assert t * c >= v
        assert t >= 0
        if t:
            cost[r] = t
    excess = min(
        sum(t * units(s, 0, r) for r, t in cost.items()) - 2 * weight(p, s)
        for s in range(3, cap + 1)
    )
    assert excess >= 0
    return cost, excess


def saving(h, n):
    # Each group of new entrants costs two pairs per entrant,
    # less the possible deficits at singleton sides of triples.
    if n < 5:
        return (h + 1) // 2
    return max(h, 2 * h - 3 * (n - 3))


@cache
def occurrences(p, m, h):
    cap = min(N - p - 1, m - h)
    extra = 0
    if cap >= 3:
        cost, excess = prices(p, cap)
        # First and last have equal capacities, cancelling the
        # factor of two in the price constraints.
        k = m - h
        extra = sum(
            t * (comb(k, r) + h * comb(k - 1, r - 1) if r > 1 else k) for r, t in cost.items()
        )
        # At least ceil(h/2) pair occurrences are unused per direction.
        loss = saving(h, k) * cost.get(2, 0)
        extra = max(weight(p, 3), extra - excess - loss)
    return extra


@cache
def ordered(p, m, b, extrema=False):
    if m < 2 or p >= N - 2:
        return (0,)
    counts = range(min(m - int(b > 0), comb(m, 2)) + 1)
    pair = weight(p, 2)
    if 55 <= p <= 70:
        return tuple(e * pair + occurrences(p, m, max(0, e + b - 2)) for e in counts)
    x, y, z = (max(ordered(p + 1, m - 1 - j, j, True)) for j in range(3))
    slope = x - 2 * y + z
    base = m * x
    step = pair + 2 * (y - x)
    if extrema:
        # For e >= 3 the formula is affine on each side of 2e = m.
        top = counts[-1]
        counts = [e for e in (0, 1, 2, 3, m // 2, (m + 1) // 2, top) if e <= top]
    out = []
    for e in counts:
        high = e - int(e > 0 and (b > 0 or e < 3))
        out.append(base + e * step + (high if slope >= 0 else max(0, 2 * e - m)) * slope)
    return tuple(out)


def cycle_charge(m, e, two):
    # With no leaves, use n_l = l+1 unless the prefix saturates.
    # Each saturation changes only two ranks. Optimize the gains
    # with no consecutive saturations, forcing the last one if h=pos.
    c = m - e
    best = 0
    # Smaller h are dominated by extending the negative list.
    for h in range(e // 2 - 1, e // 2 + 1):
        pos = e - h

        def cap(r):
            return max(0, c - 1 + min(h, max(0, r - 2)))

        base = sum(two[cap(r)] for r in range(1, pos + 1))
        prev = curr = 0
        for l in range(1, h + 1):
            neg = m - 3 - l
            assert neg >= 0
            base += two[neg]
            take = 0
            if l != 1 and l != pos - 1:
                take = prev + two[neg + 1] - two[neg]
                if l < pos:
                    r = l + 1
                    new = max(0, c - 1 + l)
                    take += two[new] - two[cap(r)]
            else:
                assert l < pos
            prev, curr = curr, take if l == pos else max(curr, take)
        best = max(best, base + curr)
    return best


@cache
def leaf_caps(m, e, a):
    b = e - a // 2
    c = m - a - b
    # Relax the assignment of leaves to signs. Each additional negative
    # replaces the last nonnegative by a rank with at least its cap.
    needs = []
    for k in range(1, a + b + 1):
        edges = k + max(0, k - a)
        n = max(1 + int(k > a), (edges + 1) // 2)
        pos = a + b - k
        if n > pos or min(2 * pos, pos + b) < e:
            break
        assert m - 2 - n >= c + k - 2
        needs.append(n)
    neg = [max(0, m - 2 - n) for n in needs]
    pos = a + b - len(needs)
    return neg + [max(0, bisect_left(needs, r) + c - 1) for r in range(1, pos + 1)]


# Numerators of the link transfers in units of 1/32.
TRANSFER = {59: 8, 60: 26, 61: 32, 62: 32, 63: 16, 64: 12}


@cache
def limited(p, c, slots):
    # At most slots isolates in any large member. Charge positive excess
    # over d/6 using only the two separating sides.
    m = N - p - 2
    assert 1 <= slots <= c <= m
    # For 55 or more isolates, c=m bounds the isolate pool while
    # m-55 independently bounds the complement in this universe.
    outside = m - (55 if c == m else c)
    best = []

    def capacity(a, b):
        if a == 0:
            return comb(outside, b)
        if (a, b) == (1, 0):
            return slots
        subsets = comb(slots, a) + (c - slots) * comb(slots - 1, a - 1)
        return subsets * comb(outside, b)

    for d in (2, 3, 4) if slots < 6 else (3, 4):
        cap = min(outside, (6 - d) * slots // d)
        types = sorted((capacity(a, b), a, b) for a in range(slots + 1) for b in range(cap + 1))
        total = 0
        costs = {}
        for i in reversed(range(len(types))):
            n, a, b = types[i]
            y = 0
            for _, u, v in types[i:]:
                r = a + u
                size = r + b + v
                if size < 3 or 6 * r <= d * size or r > slots or b + v > outside:
                    continue
                need = ((6 * r - d * size) * weight(p + 1, size) + size - 1) // size
                if (a, b) == (u, v):
                    y = max(y, (need + 1) // 2)
                    assert 2 * y >= need
                else:
                    y = max(y, need - costs[u, v])
                    assert y + costs[u, v] >= need
            costs[a, b] = y
            total += 2 * y * n
        best.append((d, total))
    return best


@cache
def higher(p, cap, h):
    return sum(
        t * (comb(cap, r) + h * comb(cap - 1, r - 1))
        for r, t in prices(p + 1, cap)[0].items()
        if r >= 3
    )


@cache
def intercept(p, n, slope):
    # Price the remaining weight per available vertex in the second link.
    return max(
        (4 * x - slope * i * weight(p, 2) + m - 1) // m
        for m in range(1, n + 1)
        for i, x in enumerate(ordered(p, m, 0))
    )


@cache
def link_max(p, m):
    return max(ordered(p, m, 0))


@cache
def triple_prices(p):
    t3, t4, t5 = (weight(p + 1, s) for s in (3, 4, 5))
    S = 40 * t3 - 60 * t4
    assert S >= 120 * t4 and 30 * t4 >= 120 * t5
    return t3, t4, t5, S


def adjusted(p, g, j, k, x, units=6, c=70, rate=0, leaves=False, skip=False):
    a = TRANSFER.get(p, 0) if g else 0
    # Unranked estimates may use the largest outgoing and smallest
    # incoming transfer. Ranked estimates use the actual edge count.
    if a and p in (61, 62):
        a = (rate % 100) or 64
    b = TRANSFER.get(p - 1, 0) if j else 0
    h = max(0, k + g - 2)
    n = N - p - 1 - g - j
    cap = n - h
    if c < 39 and p in (61, 62, 63, 64) and g and leaves <= 2 and cap >= 7:
        if cap >= 4:
            # A forbidden edge absent from the exchange list has both
            # endpoints among participants. With no leaves each exception
            # adds at most one nonisolate to the partner pool.
            touched = 2 * h
            if not leaves and units < 9:
                touched = min(touched, max(0, k + units + g - 2 - c))
            lost = max(0, N - p - c - leaves // 2 - 2 * (g + j) - touched)
            assert x == k * weight(p + 1, 2) + occurrences(p + 1, n, h)
            x = max(k * weight(p + 1, 2) + weight(p + 1, 3), x - lost * prices(p + 1, cap)[0][2])
    if units == 1 and g == 2 and leaves <= 4 and p in (61, 62, 63, 64):
        cap = N - p - 1 - g - j - k
        if cap >= 4:
            # All the pairs are exchanges along one path. A balanced
            # four-set split charges at least one pair off the path.
            t3 = weight(p + 1, 3)
            t4 = weight(p + 1, 4)
            mix = 2 * weight(p + 1, 5)
            assert mix <= t4
            bound = (2 * cap - 4) * t3 + (comb(cap, 2) + k * (cap - 1)) * mix
            bound += 2 * (t4 - mix) * comb(cap - 1, 2)
            bound += higher(p, cap, k)
            x = min(x, k * weight(p + 1, 2) + bound)
    y = x - k * weight(p + 1, 2)
    path = g == 2 and units == 1 and leaves <= 4
    raw = units
    units = min(c, units)
    bonus = 2 * min(3, units) * y
    if a and 1 <= units <= 3 and y:
        max_triples = max(1, 2 * cap - 4) * weight(p + 1, 3)
        bonus = min(bonus, (units * (3 * y + max_triples) + 1) // 2)
    if a and c < 70 and c and units < 6 and y:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if p in (61, 62, 63) and a and c < 70 and 6 <= units <= 8 and y:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if path and 0 < c <= 19 and p in (61, 62, 63, 64):
        # Only vertices outside the partner path can accompany an isolate.
        bonus = min(bonus, 6 * c * link_max(p + 2, N - p - 4 - j - k))
    if a and 1 <= c <= 12 and y:
        bonus = min(bonus, 6 * c * link_max(p + 2, N - p - 2 - g - j))
    if a and units == 1 and 0 < c < 70 and y:
        slots = cap
        # Pay one fifth, then price the excess in units of 1/30.
        pair = (3 * weight(p + 1, 4) + 1) // 2
        single = 4 * weight(p + 1, 3) - 2 * pair
        assert single >= pair >= 0
        if slots >= 3:
            available = slots * single + (c * (slots - 1) + h) * pair
            excess = 3 * single - 4 * weight(p + 1, 3)
            cost = max(4 * weight(p + 1, 3), 2 * (available - excess))
            bonus = min(bonus, (6 * y + cost + 4) // 5)
    # Price pairs meeting one or two isolates, in units of 1/20.
    if p in (61, 62, 63, 64) and a and 1 <= units <= 8 and c < 70 and y:
        if cap >= 3:
            t3, t4, t5, S = triple_prices(p)
            price = 24 * min(5, units) * t5
            both = comb(units, 2) + (c - units) * (units - 1)
            pairs = comb(cap, 2) + h * (cap - 1)
            meet = min(c * (cap - 1) + units * h, pairs)
            cost = (2 * cap - 4) * S + 80 * both * t3
            cost += 2 * (pairs * price + meet * (30 * t4 - price))
            cost += 20 * units * higher(p, cap, h)
            bonus = min(bonus, (cost + 19) // 20)
    if p == 62 and 1 <= c <= 7 and y and g and j == 0:
        n = N - p - 2 - g - j
        h = max(0, k + g - 2)
        K = n + 1 - h
        d = units
        capacity = c * (K - 1) + h * d - (c - d)
        if not leaves and g == 2 and raw <= c:
            capacity = min(capacity, c * (K - 1) + h * (d - 1))
        cap = min(max(1, 2 * K - 4) + 2 * (comb(d, 2) + (c - d) * (d - 1)), capacity)
        z = weight(p + 2, 2)
        for slope in (3, 4):
            bound = slope * cap * z + capacity * intercept(p + 2, n, slope)
            bonus = min(bonus, (6 * bound + 3) // 4)
    # Joint endpoint accounting replaces only the ordinary part.
    # The compensation above still uses the original ordered bound.
    if p == 62 and not j and c <= 14 and not skip:
        n = N - p - 1 - g
        h = max(0, k + g - 2)
        K = n - h
        if K >= 3:
            w3, w4 = weight(p + 1, 3), weight(p + 1, 4)
            D = comb(K, 2) + h * (K - 1)
            L = c if units >= 9 else units
            I = c * (K - 1) + h * L - (c - L)
            if not leaves and g == 2 and raw <= 8 and raw <= c:
                I = min(I, c * (K - 1) + h * (L - 1))
            H = higher(p, K, h)
            unit = 2 * w3 - 12 * w4 // 7
            assert unit >= 10 * w4 and 4 * w4 >= 14 * weight(p + 1, 5)
            lost = max(0, N - p - c - leaves // 2 - 2 * g - 2 * h) if leaves <= 4 else 0
            if g == 2 and raw <= 8 and leaves <= 4:
                lost = max(lost, N - p - c - leaves // 2 - 2 * g - max(0, k + raw - c))
            joint = K * unit + (w4 * (4 * (D - lost) + 3 * I) + 6) // 7 + H - 2 * unit
            x = k * weight(p + 1, 2) + max(w3, joint)
    if p == 63 and j:
        b = rate // 100 or 25
    if p in (62, 63) and j and rate // 100 > 32:
        b = min(64, rate // 100)
        # The contribution beyond pairs is bounded by using
        # 6*y >= 3*bonus_actual/u before substituting the bonus bound.
        u = min(3, units)
        if u == 0 or a * u <= 3 * (b - 32):
            extra = 0
        else:
            extra = ((a * u - 3 * (b - 32)) * bonus + u - 1) // u
        return (extra + 191) // 192
    return x + (a * bonus - 6 * b * x + 191) // 192


@cache
def adjmax(p, m, g, j):
    row = ordered(p + 1, m - 1 - g - j, g)
    return max(adjusted(p, g, j, k, x) for k, x in enumerate(row))


@cache
def score_grid(p, g, limit, outgoing, leaves, skip):
    return [[None] * (N - p + 1) for _ in range(10)]


@cache
def by_degree(p, g, j, limit, rate, leaves):
    # The forbidden-degree price is constant in this entire maximization.
    row = ordered(p + 1, N - p - 1 - g - j, g)
    # At these depths a zero leaf flag means only degree two is used.
    if g == 1 and p in (61, 62, 63, 64) and not leaves:
        return [0] * (N - p + 3)
    # With g=1, flags 4 and 6 differ only in simultaneous pricing.
    if g == 1 and leaves == 4 and (p != 62 or limit > 14 or j):
        return by_degree(p, g, j, limit, rate, 6)
    if j and p == 62 and limit <= 14 and rate % 10000 // 100 == 64:
        assert rate % 100 <= 32
        return [0] * (N - p + 3)
    if j and p in (62, 63) and rate % 10000 // 100 > 32:
        # No positive score if even the full bonus is canceled.
        if (rate % 100 if p == 62 else TRANSFER[p]) <= rate % 10000 // 100 - 32:
            return [0] * (N - p + 3)
    if j and limit >= 100 and rate % 10000 // 100 != 64:
        return by_degree(p, g, j, limit - 100, rate, leaves)
    if not j and p in (62, 63) and rate // 10000 == 0 and rate >= 100:
        return by_degree(p, g, j, limit, rate % 100, leaves)
    if j and rate >= 10000:
        return by_degree(p, g, j, limit, rate % 10000, leaves)

    skip = limit >= 100
    if skip:
        limit -= 100
    f, rate = divmod(rate, 10000)
    grid = score_grid(p, g, limit, rate % 100, leaves, skip) if not j and p in (62, 63) else None

    loss_unit = weight(p + 1, 2) * (rate // 100 - 32) // 64 if f else 0
    cutoff = N - p - 2 - f
    assert not f or weight(p + 1, 2) % 64 == 0

    def entry(k, units):
        loss = 0
        if k > cutoff and f:
            loss = (k - cutoff) * loss_unit
        if grid is None:
            return adjusted(p, g, j, k, row[k], units, limit, rate, leaves, skip) - loss
        if grid[units][k] is None:
            grid[units][k] = adjusted(p, g, j, k, row[k], units, limit, rate % 100, leaves, skip)
        return grid[units][k] - loss

    # A nonpositive coefficient even after full compensation.
    if p == 63 and j and not limit and rate // 100 >= 32:
        return [0] * (N - p + 3)
    if f:
        unpriced = by_degree(p, g, j, limit + 100 * skip, rate % 100, leaves)
        if cutoff >= len(row) - 1:
            return unpriced
    prefix = []
    value = 0
    loose = [entry(k, 9) for k in range(len(row))]
    for v in loose:
        if v > value:
            value = v
        prefix.append(value)
    prefix.extend([value] * (N - p + 3 - len(prefix)))
    if p in TRANSFER:
        ceiling = 9 if 6 <= limit < 70 else 6
        for r in reversed(range(len(prefix))):
            if f and r <= cutoff:
                prefix[: r + 1] = unpriced[: r + 1]
                break
            end = max(0, r + 4 - g - ceiling)
            value = prefix[end - 1] if end else 0
            for k in range(min(r + 1, len(row)) - 1, end - 1, -1):
                if loose[k] > value:
                    v = entry(k, r + 3 - g - k)
                    if v > value:
                        value = v if v < loose[k] else loose[k]
            prefix[r] = value
    return prefix


@cache
def ranked(p, m, width, i, t, limit, rate, leaves):
    w = i * weight(p + 1, 2) // 20
    scores = []
    for g in (1, 2):
        rows = [by_degree(p, g, j, limit, rate, leaves) for j in range(width)]
        prefix = rows[0].copy()
        for j in range(1, width):
            add = w * j
            for r, val in enumerate(rows[j]):
                if val + add > prefix[r]:
                    prefix[r] = val + add
        for r in reversed(range(m + 2)):
            if prefix[r] < prefix[r + 1] - t:
                prefix[r] = prefix[r + 1] - t
        assert all(x <= y for x, y in zip(prefix, prefix[1:]))
        scores.append(prefix)
    return scores


@cache
def many_caps(m, e, a, h):
    c = m - e - a // 2
    pos = e + a // 2 - h
    needs = [max((l + 1) // 2, l - a // 2) for l in range(1, h + 1)]
    caps = [m - 2 - v for v in needs]
    caps += [max(0, c - 1 + bisect_left(needs, r)) for r in range(1, pos + 1)]
    return caps


@cache
def charge_at(p, m, e, width, a, i, rate, rough):
    z = weight(p + 1, 2)
    w = i * z // 20
    t = 3 * z // 2 if a == 0 and p == 61 else z if a == 0 else (42 if p == 62 else 39) * z // 50
    limit = m - e - a // 2 if p in TRANSFER else 70
    flag = min(6, a) if p in (61, 62, 63, 64) else 0
    if p in (64,) and a:
        flag = 6
    # Share one upper estimate for all c >= 55 at transfer depths.
    if p in (59, 60):
        limit = 70
    if 55 <= limit < 70:
        limit = m - 2
        flag = 0 if not flag else 6
    if p == 62 and width >= 10 and limit <= 14:
        limit += 100
    if rough:
        limit = 70
        flag = 6 if a else 0
    width = width % 10
    one, two = ranked(p, m, width, i, t, limit, rate, flag)

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = [one[r] - two[r] for r in caps]
        gains.sort(reverse=True)
        return sum(two[r] for r in caps) + sum(gains[:leaves])

    # Saturations in the negative prefixes cannot be consecutive.
    if p in (61, 62, 63, 64) and 2 <= a <= e // 2:
        c = m - e - a // 2

        def many_leaves(h):
            pos = e + a // 2 - h
            caps = many_caps(m, e, a, h)

            def loss(idx):
                r = caps[idx]
                if not r:
                    return 0
                x = one[r] - one[r - 1]
                y = two[r] - two[r - 1]
                return x if x < y else y

            paid = best = 0
            for l in range(a, h + 1):
                u = l - a // 2 + 1
                drop = loss(l - 1) + (loss(h + u - 1) if u <= pos else 0)
                value = best + drop
                paid, best = value, value if value < paid else paid
            return part(caps, a) - best

        h = (e + a) // 2
        charge = max(many_leaves(h), many_leaves(h - 1))
    elif a == 2:
        charge = min(path_charge(m, e, one, two), part(leaf_caps(m, e, a), a))
    elif a:
        charge = part(leaf_caps(m, e, a), a)
    else:
        charge = cycle_charge(m, e, two)
    iso = max(adjmax(p, m, 0, j) + 4 * t + w * j for j in range(width))
    return charge + (5 if flag in (2, 4) else 3) * a * t, iso, w


def boost(e):
    return 64 if 1 <= e <= 21 else 52 if 22 <= e <= 24 else 43 if 25 <= e <= 30 else 32


def up(e):
    return 62 if 3 <= e <= 21 else 55 if 22 <= e <= 29 else 41 if 30 <= e <= 32 else 37 if 33 <= e <= 37 else 32 if e <= 52 else 25


# Run-length encoded choices. Each price gives a separate bound.
PLAN = """
1,10182 17,1 1,334 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,326 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,322 17,1 1,4
17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,315 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1
1,2 17,1 1,311 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,2 17,1 1,307 17,1 1,4 17,1
1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,2 17,1 1,308 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3
17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,2 17,1 1,307 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1
1,2 17,1 1,2 17,1 1,302 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1
1,302 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,296 17,1 1,5 17,1
1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,296 17,1 1,5 17,1 1,5 17,1 1,5
17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,298 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1
1,4 17,1 1,3 17,1 1,3 17,1 1,299 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1
1,293 17,1 1,6 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,294 17,1 1,6 17,1
1,5 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,295 17,1 1,6 17,1 1,5 17,1 1,5 17,1 1,5
17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,289 17,1 1,6 17,1 1,6 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 33,1 1,4 17,1
1,4 17,1 1,290 17,1 1,6 17,1 1,6 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 33,1 1,4 17,1 1,4 17,1 1,290 17,1
1,6 17,1 1,6 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 33,1 1,4 17,1 1,291 17,1 1,6 17,1 1,6 17,1 1,5 17,1 1,5
17,1 1,5 17,1 1,4 33,1 1,4 17,1 1,291 17,1 1,6 17,1 1,6 17,1 1,5 17,1 1,5 33,1 1,5 33,1 1,5 33,1 1,284
17,1 1,7 17,1 1,6 17,1 1,6 17,1 1,6 17,1 1,5 33,1 1,5 33,1 1,5 33,1 1,286 17,1 1,7 17,1 1,6 17,1 1,6 17,1
1,6 33,1 1,5 33,1 1,5 33,1 1,5 33,1 17,1 1,278 17,1 1,7 17,1 1,7 17,1 1,6 17,1 1,6 17,1 1,6 33,1 1,5 33,1
17,1 1,4 33,1 17,1 1,281 17,1 1,7 17,1 1,7 17,1 1,6 17,1 1,6 33,1 1,6 33,1 1,5 33,1 17,1 1,4 33,1 17,1
1,282 17,1 1,7 17,1 1,7 17,1 1,6 17,1 1,6 33,1 1,6 33,1 17,1 1,4 33,1 17,1 1,4 33,1 17,1 1,274 17,1 1,7
17,1 1,7 17,1 1,7 17,1 1,6 33,1 1,6 49,1 17,1 1,5 33,1 17,1 1,5 33,1 17,1 1,274 17,1 1,8 17,1 1,7 17,1
1,7 17,1 1,7 33,1 17,1 1,5 49,1 17,1 1,5 33,1 17,1 1,5 33,1 17,1 1,276 17,1 1,8 17,1 1,7 17,1 1,7 33,1
1,7 33,1 17,1 1,5 49,1 17,1 1,5 33,1 17,1 1,5 33,1 17,1 1,269 17,1 1,8 17,1 1,8 17,1 1,7 17,1 1,7 33,1
17,1 1,6 33,1 17,1 1,5 49,1 17,1 1,5 33,1 17,1 1,271 17,1 1,8 17,1 1,8 17,1 1,7 33,1 17,1 1,6 65,1 17,1
1,6 49,1 17,1 1,5 49,1 17,1 1,5 49,1 17,1 1,271 17,1 1,8 17,1 1,8 17,1 1,8 33,1 17,1 1,6 49,1 17,1 1,6
49,1 17,1 1,6 49,1 17,1 1,5 49,1 17,1 1,264 17,1 1,9 17,1 1,8 17,1 1,8 33,1 17,1 1,7 65,1 17,1 1,6 65,1
17,1 1,6 49,1 17,1 1,6 49,1 17,1 1,266 17,1 1,9 17,1 1,8 17,1 1,8 33,1 17,1 1,7 49,1 17,1 1,6 49,1 17,1
1,6 49,1 17,1 1,6 49,1 17,1 1,256 17,1 1,9 17,1 1,9 17,1 1,8 33,1 17,1 1,7 81,1 17,1 1,7 65,1 17,1 1,6
65,1 17,1 1,6 49,1 17,1 1,6 49,1 17,1 1,257 17,1 1,9 17,1 1,9 17,2 1,8 33,1 17,1 1,7 65,1 17,1 1,7 65,1
17,1 1,7 49,1 17,1 1,6 49,1 17,1 1,261 17,1 1,9 17,1 1,9 33,1 17,1 1,8 65,1 17,1 1,7 65,1 17,1 1,7 65,1
17,1 1,7 65,1 17,1 1,6 49,1 17,2 1,249 17,1 1,10 17,1 1,9 17,2 1,8 33,1 17,1 1,8 49,1 17,1 1,7 65,1 17,1
1,7 49,1 17,1 1,7 49,1 17,2 1,5 49,1 17,2 1,239 17,1 1,10 17,1 1,10 17,1 1,10 33,1 17,1 1,8 97,1 17,1 1,8
65,1 17,1 1,8 65,1 17,1 1,7 65,1 17,2 1,6 65,1 33,1 17,1 1,242 17,1 1,10 17,1 1,10 17,2 1,9 33,1 17,1 1,8
65,1 17,1 1,8 65,1 17,1 1,8 65,1 17,2 1,6 65,1 17,2 1,6 65,1 33,1 17,1 1,243 17,1 1,10 17,2 1,9 33,1 17,1
1,9 97,1 17,1 1,8 81,1 17,1 1,8 65,1 17,2 1,7 65,1 33,1 17,1 1,6 65,1 33,1 17,1 1,6 65,1 33,1 17,1 1,231
17,1 1,11 17,1 1,10 17,2 1,9 33,1 17,1 1,9 65,1 17,1 1,9 65,1 17,1 1,8 65,1 17,2 1,7 65,1 33,1 17,1 1,7
65,1 33,1 17,1 1,234 17,1 1,11 17,2 1,10 33,1 17,1 1,9 113,1 17,1 1,9 81,1 17,1 1,9 81,1 33,1 17,1 1,7
65,1 33,1 17,1 1,7 65,1 33,1 17,1 1,7 65,1 33,1 17,1 1,222 17,1 1,11 17,1 1,11 17,2 1,10 33,1 17,1 1,9
81,1 17,1 1,9 81,1 17,2 1,8 65,1 33,1 17,1 1,7 65,1 33,1 17,1 1,7 65,1 33,1 17,1 1,7 65,1 33,1 17,1 1,225
17,1 1,12 17,2 1,10 33,1 17,1 1,10 113,1 17,1 1,10 81,1 17,2 1,8 81,1 33,1 17,1 1,8 81,1 33,1 17,1 1,8
65,1 49,1 17,1 1,7 65,1 49,1 17,1 1,225 17,1 1,12 17,2 1,10 33,1 17,1 1,10 81,1 17,1 1,10 81,1 17,2 1,8
81,1 33,1 17,1 1,8 81,1 33,1 17,1 1,8 65,1 49,1 17,1 1,7 65,1 49,1 17,1 1,214 17,1 1,12 17,2 1,11 33,1
17,1 1,11 129,1 17,1 1,10 97,1 17,2 1,9 81,1 33,1 17,1 1,9 81,1 49,1 17,1 1,8 81,1 49,1 17,1 1,8 81,1
49,1 17,1 1,8 81,1 49,1 17,2 1,213 17,1 1,12 17,2 1,11 33,1 17,1 1,11 81,1 17,1 1,10 81,1 33,1 17,1 1,9
81,1 33,1 17,1 1,9 81,1 49,1 17,1 1,8 81,1 49,1 17,1 1,8 65,1 49,1 17,1 1,201 17,1 1,13 17,2 1,12 33,1
17,1 1,11 129,1 17,1 1,11 97,1 33,1 17,1 1,10 97,1 49,1 17,1 1,9 81,1 65,1 17,1 1,9 81,1 65,1 17,1 1,9
81,1 65,1 17,2 1,7 81,1 65,1 33,1 17,1 1,202 17,1 1,13 17,2 1,12 33,1 17,1 1,11 81,1 17,2 1,10 81,1 33,1
17,1 1,10 81,1 49,1 17,1 1,9 81,1 49,1 17,1 1,9 81,1 65,1 17,1 1,9 81,1 65,1 17,2 1,7 81,1 65,1 33,1 17,1
1,188 17,1 1,14 17,2 1,12 33,1 17,1 1,12 145,1 17,2 1,11 113,1 49,1 17,1 1,10 97,1 65,1 17,1 1,10 97,1
65,1 17,1 1,10 97,1 65,1 17,1 1,9 81,1 65,1 33,1 17,1 1,8 81,1 65,1 33,1 17,1 1,8 81,1 65,1 33,1 17,1
1,189 17,1 1,14 17,2 1,12 33,1 17,1 1,12 97,1 17,2 1,11 97,1 49,1 17,1 1,10 97,1 65,1 17,1 1,10 81,1 65,1
17,1 1,10 81,1 65,1 17,2 1,8 81,1 65,1 33,1 17,1 1,8 81,1 65,1 33,1 17,1 1,175 17,1 1,14 17,2 1,13 33,1
17,1 1,13 145,1 17,2 1,11 113,1 65,1 17,1 1,11 97,1 81,1 17,1 1,11 97,1 81,1 17,1 1,10 97,1 81,1 33,1
17,1 1,9 97,1 81,1 33,1 17,1 1,9 81,1 65,1 33,1 17,1 1,8 81,1 65,1 49,1 17,1 1,176 17,1 1,14 17,2 1,13
33,1 17,1 1,13 97,1 17,2 1,11 97,1 49,1 17,1 1,11 97,1 65,1 17,1 1,11 97,1 65,1 17,1 1,10 81,1 65,1 33,1
17,1 1,9 81,1 65,1 33,1 17,1 1,9 81,1 65,1 33,1 17,1 1,8 81,1 65,1 49,1 17,1 1,160 17,1 1,15 17,2 1,14
33,1 17,1 1,13 177,1 17,2 1,12 113,2 17,1 1,12 113,1 97,1 17,1 1,11 97,1 81,1 17,2 1,10 97,1 81,1 33,1
17,1 1,10 97,1 81,1 49,1 17,1 1,9 97,1 81,1 49,1 17,1 1,9 81,2 49,1 17,1 1,9 81,2 49,1 17,2 1,159 17,1
1,15 17,2 1,14 33,1 17,1 1,13 113,1 33,1 17,1 1,12 97,1 81,1 17,1 1,12 97,1 81,1 17,1 1,11 97,1 81,1 33,1
17,1 1,10 97,1 81,1 33,1 17,1 1,10 97,1 81,1 49,1 17,1 1,9 81,2 49,1 17,1 1,9 81,2 49,1 17,1 1,145 17,1
1,16 17,2 1,14 33,1 17,1 1,14 161,1 33,1 17,1 1,13 129,1 145,1 17,1 1,12 113,2 17,1 1,12 113,1 97,1 33,1
17,1 1,11 97,2 49,1 17,1 1,10 97,1 81,1 49,1 17,1 1,10 97,1 81,1 65,1 17,1 1,10 97,1 81,1 65,1 17,2 1,8
97,1 81,1 65,1 33,1 17,1 1,144 17,1 1,16 17,2 1,14 33,1 17,2 1,13 97,1 33,1 17,1 1,13 97,2 17,1 1,12 97,2
17,1 1,12 97,1 81,1 33,1 17,1 1,11 97,1 81,1 49,1 17,1 1,10 97,1 81,1 49,1 17,1 1,10 97,1 81,1 49,1 17,1
1,10 97,1 81,1 65,1 17,2 1,8 81,2 65,1 33,1 17,1 1,128 17,1 1,15 17,2 1,15 17,2 1,15 145,1 33,1 17,1 1,13
113,1 145,1 17,1 1,13 113,2 17,1 1,13 113,1 97,1 33,1 17,1 1,11 97,2 49,1 17,1 1,11 97,2 65,1 17,1 1,11
97,2 65,1 17,1 1,10 97,1 81,1 65,1 17,2 1,9 97,1 81,1 65,1 33,1 17,1 1,9 97,1 81,1 65,1 33,1 17,1 1,128
17,1 1,15 17,2 1,15 17,3 1,14 97,1 33,1 17,1 1,13 97,2 17,1 1,13 97,2 17,1 1,13 97,2 33,1 17,1 1,11 97,2
49,1 17,1 1,11 97,1 81,1 65,1 17,1 1,11 97,1 81,1 65,1 17,2 1,9 97,1 81,1 65,1 33,1 17,1 1,9 97,1 81,1
65,1 33,1 17,1 1,129 17,2 1,14 17,2 1,15 129,1 33,1 17,1 1,14 113,1 161,1 17,1 1,14 113,2 17,1 1,13 113,2
49,1 17,1 1,12 113,1 97,1 65,1 17,1 1,12 97,2 65,1 17,1 1,11 97,2 65,1 17,2 1,10 97,2 65,1 33,1 17,1 1,10
97,1 81,1 65,1 33,1 17,1 1,9 97,1 81,1 65,1 33,1 17,1 1,114 17,1 1,14 17,2 1,14 17,3 1,14 81,1 33,1 17,1
1,14 97,2 17,1 1,14 97,2 17,2 1,12 97,2 49,1 17,1 1,12 97,2 65,1 17,1 1,12 97,2 65,1 17,1 1,11 97,2 65,1
17,2 1,10 97,1 81,1 65,1 33,1 17,1 1,10 97,1 81,1 65,1 33,1 17,1 1,9 97,1 81,1 65,1 33,1 17,1 1,114 17,2
1,13 17,3 1,13 113,1 33,1 17,1 1,14 113,1 161,1 17,1 1,14 113,1 129,1 17,2 1,13 113,2 49,1 17,1 1,13
113,2 65,1 17,1 1,12 97,2 81,1 17,1 1,12 97,2 81,1 17,2 1,11 97,2 81,1 33,1 17,1 1,10 97,2 81,1 33,1 17,1
1,10 97,2 81,1 49,1 17,1 1,115 17,2 1,13 17,3 1,13 81,1 33,1 17,1 1,14 97,2 17,1 1,14 97,2 33,1 17,1 1,13
97,2 49,1 17,1 1,13 97,2 65,1 17,1 1,12 97,2 65,1 17,1 1,12 97,2 65,1 33,1 17,1 1,11 97,2 65,1 33,1 17,1
1,10 97,2 65,1 33,1 17,1 1,10 97,1 81,1 65,1 49,1 17,1 1,101 17,2 1,12 17,3 1,12 81,1 33,1 17,1 1,13
113,1 177,1 17,1 1,14 113,1 129,1 33,1 17,1 1,14 113,2 65,1 17,1 1,13 113,2 81,1 17,1 1,13 113,2 81,1
17,2 1,12 113,1 97,1 81,1 33,1 17,1 1,11 97,2 81,1 33,1 17,1 1,11 97,2 81,1 49,1 17,1 1,11 97,2 81,1 49,1
17,2 1,9 97,2 81,1 49,1 17,2 1,100 17,2 1,12 17,3 1,12 65,1 33,1 17,1 1,13 97,1 113,1 17,1 1,14 97,1
113,1 33,1 17,1 1,14 97,2 49,1 17,1 1,13 97,2 65,1 17,1 1,13 97,2 81,1 17,2 1,12 97,2 81,1 33,1 17,1 1,11
97,2 81,1 33,1 17,1 1,11 97,2 81,1 49,1 17,1 1,11 97,2 81,1 49,1 17,2 1,10 97,2 81,1 49,1 17,2 1,87 17,2
1,11 17,3 1,11 65,1 33,1 17,1 1,12 97,1 177,1 17,1 1,13 113,1 129,1 33,1 17,1 1,13 113,2 65,1 17,1 1,14
113,2 81,1 17,1 1,14 113,2 81,1 17,2 1,12 113,2 81,1 33,1 17,1 1,12 113,1 97,1 81,1 49,1 17,1 1,12 97,2
81,1 49,1 17,1 1,11 97,2 81,1 49,1 17,2 1,10 97,2 81,1 65,1 33,1 17,1 1,88 17,2 1,11 17,3 1,11 49,1 33,1
17,1 1,12 81,1 113,1 17,1 1,13 97,1 113,1 33,1 17,1 1,13 97,1 113,1 65,1 17,1 1,14 97,1 113,1 81,1 17,1
1,14 97,2 81,1 17,2 1,13 97,2 81,1 33,1 17,1 1,12 97,2 81,1 49,1 17,1 1,12 97,2 81,1 49,1 17,1 1,12 97,2
81,1 49,1 17,2 1,10 97,2 81,1 65,1 33,1 17,1 1,76 17,2 1,10 17,3 1,10 33,2 17,1 1,11 97,1 193,1 17,1 1,12
113,1 145,1 33,1 17,1 1,12 113,1 129,1 81,1 17,1 1,13 113,2 97,1 17,1 1,14 113,2 97,1 33,1 17,1 1,13
113,2 97,1 49,1 17,1 1,13 113,2 97,1 49,1 17,1 1,13 113,2 97,1 65,1 17,2 1,11 113,1 97,2 65,1 33,1 17,1
1,11 97,2 81,1 65,1 33,1 17,1 1,11 97,2 81,1 65,1 33,1 17,1 1,76 17,2 1,10 17,3 1,10 33,2 17,1 1,11 81,1
113,1 17,1 1,12 97,1 113,1 33,1 17,1 1,12 97,1 113,1 65,1 17,1 1,13 97,1 113,1 81,1 17,1 1,14 113,2 81,1
33,1 17,1 1,13 113,2 81,1 49,1 17,1 1,13 113,1 97,1 81,1 49,1 17,1 1,13 97,2 81,1 49,1 17,2 1,11 97,2
81,1 65,1 33,1 17,1 1,11 97,2 81,1 65,1 33,1 17,1 1,11 97,2 81,1 65,1 33,1 17,1 1,65 17,2 1,9 17,3 1,9
33,2 17,1 1,10 97,1 193,1 17,1 1,11 113,1 145,1 49,1 17,1 1,11 113,1 129,1 97,1 17,1 1,12 113,1 129,1
97,1 17,1 1,13 113,2 97,1 33,1 17,1 1,13 113,2 97,1 49,1 17,1 1,14 113,2 97,1 65,1 17,1 1,13 113,2 97,1
65,1 17,2 1,12 113,2 97,1 65,1 33,1 17,1 1,12 113,1 97,2 65,1 33,1 17,1 1,11 113,1 97,2 65,1 49,1 17,1
1,66 17,2 1,9 17,3 1,9 33,2 17,1 1,10 81,1 113,1 17,1 1,11 97,1 113,1 49,1 17,1 1,11 97,1 113,1 81,1 17,1
1,12 113,2 81,1 17,2 1,12 113,2 97,1 33,1 17,1 1,13 113,2 97,1 49,1 17,1 1,14 113,2 97,1 49,1 17,1 1,13
113,2 97,1 65,1 17,2 1,12 97,3 65,1 33,1 17,1 1,12 97,3 65,1 33,1 17,1 1,11 97,2 81,1 65,1 49,1 17,2 1,55
17,2 1,8 17,3 1,8 17,1 33,1 17,1 1,9 81,1 209,1 17,1 1,10 97,1 145,1 65,1 17,1 1,10 113,1 129,1 97,1 17,1
1,11 113,1 129,1 97,1 17,2 1,11 113,1 129,1 97,1 33,1 17,1 1,12 113,2 97,1 49,1 17,1 1,13 113,2 97,1 65,1
17,2 1,13 113,2 97,1 65,1 33,1 17,1 1,13 113,2 97,1 65,1 33,1 17,1 1,12 113,2 97,1 81,1 49,1 17,1 1,12
113,2 97,1 81,1 49,1 17,2 1,11 113,1 97,2 81,1 49,1 33,1 17,1 1,55 17,2 1,8 17,3 1,8 17,1 33,1 17,1 1,9
81,1 129,1 17,1 1,10 97,1 113,1 49,1 17,1 1,10 97,1 113,1 81,1 17,1 1,11 113,2 97,1 17,2 1,11 113,2 97,1
33,1 17,1 1,12 113,2 97,1 49,1 17,1 1,13 113,2 97,1 65,1 17,2 1,13 113,2 97,1 65,1 33,1 17,1 1,13 113,2
97,1 65,1 33,1 17,1 1,12 113,2 97,1 65,1 49,1 17,1 1,12 113,1 97,2 81,1 49,1 17,2 1,11 97,3 81,1 49,1
33,1 17,1 1,48 17,1 1,7 17,3 1,7 17,1 33,1 17,1 1,8 81,1 209,1 17,1 1,9 97,1 145,1 81,1 17,1 1,9 113,1
145,1 113,1 17,1 1,10 113,1 129,1 113,1 17,2 1,10 113,1 129,1 113,1 49,1 17,1 1,11 113,1 129,1 113,1 65,1
17,1 1,12 113,3 65,1 17,2 1,12 113,3 81,1 33,1 17,1 1,13 113,2 97,1 81,1 49,1 17,1 1,13 113,2 97,1 81,1
49,1 17,2 1,12 113,2 97,1 81,1 49,1 17,2 1,12 113,2 97,1 81,1 65,1 33,1 17,1 1,11 113,2 97,1 81,1 65,1
33,1 17,1 1,47 17,2 1,7 17,3 1,7 17,1 33,1 17,1 1,8 65,1 129,1 17,2 1,8 97,1 129,1 65,1 17,1 1,9 97,1
129,1 97,1 17,1 1,10 113,2 97,1 17,2 1,10 113,2 97,1 49,1 17,1 1,11 113,2 97,1 65,1 17,1 1,12 113,2 97,1
65,1 17,2 1,12 113,2 97,1 65,1 33,1 17,1 1,13 113,2 97,1 81,1 49,1 17,1 1,13 113,2 97,1 81,1 49,1 17,2
1,12 113,2 97,1 81,1 49,1 33,1 17,1 1,12 113,2 97,1 81,1 65,1 33,1 17,1 1,40 17,1 1,6 17,3 1,6 17,1 33,1
17,1 1,7 81,1 225,1 17,1 1,8 97,1 161,1 113,1 17,1 1,8 113,1 145,1 113,1 17,1 1,9 113,1 129,1 113,1 33,1
17,1 1,9 113,1 129,1 113,1 49,1 17,1 1,10 113,1 129,1 113,1 65,1 17,1 1,11 113,1 129,1 113,1 81,1 33,1
17,1 1,11 113,1 129,1 113,1 81,1 33,1 17,1 1,12 113,3 81,1 49,1 17,1 1,13 113,3 81,1 49,1 17,2 1,13 113,3
81,1 65,1 33,1 17,1 1,12 113,2 97,1 81,1 65,1 33,1 17,1 1,12 113,2 97,1 81,1 65,1 33,1 17,1 1,41 17,1 1,6
17,3 1,6 17,1 33,1 17,1 1,7 65,1 129,1 17,2 1,7 97,1 129,1 81,1 17,1 1,8 97,1 129,1 97,1 17,1 1,9 113,1
129,1 97,1 33,1 17,1 1,9 113,1 129,1 113,1 49,1 17,1 1,10 113,3 65,1 17,2 1,10 113,3 81,1 33,1 17,1 1,11
113,3 81,1 33,1 17,1 1,12 113,2 97,1 81,1 49,1 17,1 1,13 113,2 97,1 81,1 49,1 17,2 1,13 113,2 97,1 81,1
65,1 33,1 17,1 1,12 113,2 97,1 81,1 65,1 33,1 17,1 1,12 113,2 97,1 81,1 65,1 33,1 17,2 1,33 17,1 1,5 17,3
1,5 17,1 33,1 17,1 1,6 65,1 225,1 17,2 1,6 97,1 161,1 129,1 17,1 1,7 113,1 145,1 129,1 17,1 1,8 113,1
145,1 129,1 33,1 17,1 1,8 113,1 129,2 65,1 17,1 1,9 113,1 129,1 113,1 81,1 17,2 1,9 113,1 129,1 113,1
81,1 33,1 17,1 1,10 113,1 129,1 113,1 81,1 49,1 17,1 1,11 113,1 129,1 113,1 97,1 49,1 17,2 1,11 113,1
129,1 113,1 97,1 65,1 33,1 17,1 1,12 113,3 97,1 65,1 33,1 17,1 1,13 113,3 97,1 65,1 49,1 17,1 1,13 113,3
97,1 65,1 49,1 17,2 1,12 113,2 97,2 65,1 49,1 17,2 1,33 17,1 1,5 17,3 1,5 17,1 33,1 17,1 1,6 65,1 129,1
17,2 1,6 81,1 129,1 81,1 17,1 1,7 97,1 129,1 113,1 17,1 1,8 113,1 129,1 113,1 33,1 17,1 1,8 113,1 129,1
113,1 65,1 17,1 1,9 113,1 129,1 113,1 65,1 17,2 1,9 113,1 129,1 113,1 81,1 33,1 17,1 1,10 113,3 81,1 49,1
17,1 1,11 113,3 81,1 49,1 17,2 1,11 113,3 81,1 65,1 33,1 17,1 1,12 113,3 81,1 65,1 33,1 17,1 1,13 113,3
81,1 65,1 49,1 17,1 1,13 113,2 97,1 81,1 65,1 49,1 17,2 1,28 17,1 1,4 17,3 1,4 17,1 33,1 17,1 1,5 65,1
241,1 17,2 1,5 97,1 161,1 145,1 17,1 1,6 113,1 161,1 129,1 17,1 1,7 113,1 145,1 129,1 33,1 17,1 1,7 113,1
145,1 129,1 65,1 17,1 1,8 129,3 81,1 17,2 1,8 129,3 97,1 33,1 17,1 1,9 129,3 97,1 49,1 17,1 1,10 129,2
113,1 97,1 65,1 17,2 1,10 113,1 129,1 113,1 97,1 65,1 33,1 17,1 1,11 113,1 129,1 113,1 97,1 65,1 49,1
17,1 1,12 113,3 97,1 81,1 49,1 17,2 1,12 113,3 97,1 81,1 49,1 17,2 1,12 113,3 97,1 81,1 49,1 33,1 17,1
1,28 17,1 1,4 17,3 1,4 17,1 33,1 17,1 1,5 49,1 145,1 17,2 1,5 81,1 129,1 97,1 17,1 1,6 97,1 129,1 113,1
17,2 1,6 113,1 129,1 113,1 33,1 17,1 1,7 113,1 129,1 113,1 65,1 17,1 1,8 113,1 129,1 113,1 81,1 17,2 1,8
113,1 129,1 113,1 81,1 33,1 17,1 1,9 113,1 129,1 113,1 97,1 49,1 17,1 1,10 113,1 129,1 113,1 97,1 65,1
17,2 1,10 113,3 97,1 65,1 33,1 17,1 1,11 113,3 97,1 65,1 49,1 17,1 1,12 113,3 97,1 81,1 49,1 17,2 1,12
113,3 97,1 81,1 49,1 33,1 17,1 1,12 113,3 97,1 81,1 49,1 33,1 17,1 1,23 17,1 1,3 17,3 1,3 17,1 33,1 17,1
1,4 49,1 241,1 17,2 1,4 97,1 177,1 161,1 17,1 1,5 113,1 161,1 145,1 17,2 1,5 113,1 145,2 49,1 17,1 1,6
113,1 145,1 129,1 81,1 17,1 1,7 129,1 145,1 129,1 97,1 33,1 17,1 1,7 129,1 145,1 129,1 97,1 49,1 17,1 1,8
129,3 97,1 65,1 17,2 1,8 129,3 97,1 65,1 33,1 17,1 1,9 129,3 97,1 81,1 33,1 17,1 1,10 129,2 113,1 97,1
81,1 49,1 17,1 1,11 129,2 113,1 97,1 81,1 49,1 17,2 1,11 113,1 129,1 113,1 97,1 81,1 65,1 33,1 17,1 1,12
113,3 97,1 81,1 65,1 33,1 17,1 1,13 113,3 97,1 81,1 65,1 49,1 17,2 1,23 17,1 1,3 17,3 1,3 17,1 33,1 17,1
1,4 49,1 145,1 17,2 1,4 81,1 145,1 97,1 17,1 1,5 97,1 145,1 113,1 17,2 1,5 113,1 129,2 49,1 17,1 1,6
113,1 129,2 81,1 17,1 1,7 113,1 129,2 81,1 33,1 17,1 1,7 113,1 129,2 97,1 49,1 17,1 1,8 113,1 129,1 113,1
97,1 65,1 17,2 1,8 113,1 129,1 113,1 97,1 65,1 33,1 17,1 1,9 113,1 129,1 113,1 97,1 65,1 33,1 17,1 1,10
113,1 129,1 113,1 97,1 81,1 49,1 17,2 1,10 113,3 97,1 81,1 49,1 17,2 1,11 113,3 97,1 81,1 65,1 33,1 17,1
1,12 113,3 97,1 81,1 65,1 33,1 17,1 1,20 17,1 1,2 17,3 1,2 17,1 33,1 17,1 1,3 49,1 241,1 17,2 1,3 81,1
177,1 193,1 17,1 1,4 113,1 161,1 145,1 17,2 1,4 113,1 161,1 145,1 65,1 17,1 1,5 129,1 145,2 81,1 17,1 1,6
129,1 145,1 129,1 97,1 33,1 17,1 1,6 129,1 145,1 129,1 97,1 49,1 17,1 1,7 129,1 145,1 129,1 113,1 65,1
17,2 1,7 129,3 113,1 81,1 33,1 17,1 1,8 129,3 113,1 81,1 49,1 17,1 1,9 129,3 113,1 81,1 49,1 17,2 1,9
129,3 113,1 81,1 65,1 33,1 17,1 1,10 129,2 113,2 81,1 65,1 33,1 17,1 1,11 129,2 113,1 97,1 81,1 65,1 49,1
17,2 1,11 129,2 113,1 97,1 81,1 65,1 49,1 17,2 1,19 17,1 1,2 17,3 1,2 17,1 33,1 17,1 1,3 49,1 145,1 17,2
1,3 81,1 145,1 113,1 17,1 1,4 97,1 145,1 129,1 17,2 1,4 113,1 145,1 129,1 49,1 17,1 1,5 113,1 145,1 129,1
81,1 17,2 1,5 113,1 129,2 97,1 33,1 17,1 1,6 129,3 97,1 49,1 17,1 1,7 129,3 97,1 65,1 17,2 1,7 129,3 97,1
81,1 33,1 17,1 1,8 129,3 97,1 81,1 49,1 17,1 1,9 129,2 113,1 97,1 81,1 49,1 17,2 1,9 129,2 113,1 97,1
81,1 65,1 33,1 17,1 1,10 113,1 129,1 113,1 97,1 81,1 65,1 33,1 17,1 1,11 113,3 97,1 81,1 65,1 49,1 17,2
1,11 113,3 97,1 81,1 65,1 49,1 17,2 1,16 17,1 1,1 17,3 1,1 17,1 33,1 17,1 1,2 33,1 241,1 17,2 1,2 81,1
177,1 193,1 17,1 1,3 97,1 161,2 17,2 1,3 113,1 161,1 145,1 65,1 17,1 1,4 129,1 145,2 97,1 17,2 1,4 129,1
145,2 97,1 33,1 17,1 1,5 129,1 145,2 113,1 65,1 17,1 1,6 129,1 145,1 129,1 113,1 81,1 17,2 1,6 129,1
145,1 129,1 113,1 81,1 33,1 17,1 1,7 129,3 113,1 81,1 49,1 17,1 1,8 129,3 113,1 97,1 65,1 17,2 1,8 129,3
113,1 97,1 65,1 33,1 17,1 1,9 129,3 113,1 97,1 65,1 49,1 17,1 1,10 129,3 113,1 97,1 81,1 49,1 17,2 1,10
129,2 113,2 97,1 81,1 49,1 33,1 17,1 1,11 129,2 113,2 97,1 81,1 49,1 33,1 17,1 1,16 17,1 1,1 17,3 1,1
17,1 33,1 17,1 1,2 33,1 145,1 33,1 17,1 1,2 81,1 145,1 129,1 17,1 1,3 97,1 145,1 129,1 17,2 1,3 113,1
145,1 129,1 65,1 17,1 1,4 113,1 145,1 129,1 81,1 17,2 1,4 113,1 145,1 129,1 97,1 33,1 17,1 1,5 129,1
145,1 129,1 97,1 65,1 17,1 1,6 129,3 113,1 65,1 33,1 17,1 1,6 129,3 113,1 81,1 33,1 17,1 1,7 129,3 113,1
81,1 49,1 17,2 1,7 129,3 113,1 81,1 65,1 33,1 17,1 1,8 129,3 113,1 97,1 65,1 33,1 17,1 1,9 129,3 113,1
97,1 65,1 49,1 17,1 1,10 129,2 113,2 97,1 65,1 49,1 17,2 1,10 129,2 113,2 97,1 81,1 49,1 33,1 17,1 1,11
113,3 97,2 81,1 49,1 33,1 17,1 1,14 17,7 1,1 33,1 241,1 17,2 1,1 81,1 177,1 209,1 17,1 1,2 97,1 161,2
17,2 1,2 113,1 161,2 81,1 17,1 1,3 129,1 161,1 145,1 97,1 17,2 1,3 129,1 145,2 113,1 49,1 17,1 1,4 129,1
145,2 113,1 65,1 17,1 1,5 129,1 145,2 113,1 81,1 33,1 17,1 1,5 129,1 145,2 113,1 81,1 49,1 17,1 1,6 129,1
145,1 129,1 113,1 97,1 65,1 17,2 1,6 129,1 145,1 129,1 113,1 97,1 65,1 33,1 17,1 1,7 129,3 113,1 97,1
81,1 33,1 17,1 1,8 129,3 113,1 97,1 81,1 49,1 17,2 1,8 129,3 113,1 97,1 81,1 49,1 33,1 17,1 1,9 129,3
113,1 97,1 81,1 65,1 33,1 17,1 1,10 129,3 113,1 97,1 81,1 65,1 33,1 17,1 1,11 129,2 113,2 97,1 81,1 65,1
49,1 17,2 1,13 17,5 33,1 17,1 1,1 33,1 161,1 33,1 17,1 1,1 81,1 145,1 129,1 17,1 1,2 97,1 145,2 33,1 17,1
1,2 113,1 145,2 81,1 17,1 1,3 113,1 145,2 97,1 17,2 1,3 129,1 145,2 97,1 49,1 17,1 1,4 129,1 145,1 129,1
113,1 65,1 17,2 1,4 129,1 145,1 129,1 113,1 81,1 33,1 17,1 1,5 129,1 145,1 129,1 113,1 81,1 49,1 17,1 1,6
129,3 113,1 97,1 65,1 17,2 1,6 129,3 113,1 97,1 65,1 33,1 17,1 1,7 129,3 113,1 97,1 65,1 49,1 17,1 1,8
129,3 113,1 97,1 81,1 49,1 17,2 1,8 129,3 113,1 97,1 81,1 49,1 33,1 17,1 1,9 129,3 113,1 97,1 81,1 65,1
33,1 17,1 1,10 129,2 113,2 97,1 81,1 65,1 33,1 17,2 1,12 17,5 257,1 17,2 81,1 193,1 225,1 17,1 1,1 97,1
177,2 17,2 1,1 113,1 161,2 81,1 17,1 1,2 129,1 161,2 113,1 17,2 1,2 129,1 161,1 145,1 113,1 49,1 17,1 1,3
129,1 145,2 113,1 81,1 17,2 1,3 129,1 145,2 129,1 81,1 33,1 17,1 1,4 129,1 145,2 129,1 97,1 49,1 17,1 1,5
129,1 145,2 129,1 97,1 65,1 17,2 1,5 129,1 145,2 129,1 97,1 81,1 33,1 17,1 1,6 129,1 145,1 129,1 113,1
97,1 81,1 49,1 17,1 1,7 129,1 145,1 129,1 113,1 97,1 81,1 49,1 17,2 1,7 129,3 113,1 97,1 81,1 65,1 33,1
17,1 1,8 129,3 113,1 97,1 81,1 65,1 33,1 17,1 1,9 129,3 113,1 97,1 81,1 65,1 49,1 17,2 1,9 129,3 113,1
97,1 81,1 65,1 49,1 17,2 1,11 17,3 33,1 17,1 33,1 161,1 33,1 17,1 81,1 161,1 145,1 17,1 1,1 97,1 161,1
145,1 33,1 17,1 1,1 113,1 145,2 81,1 17,1 1,2 113,1 145,2 97,1 33,1 17,1 1,2 129,1 145,2 113,1 49,1 17,1
1,3 129,1 145,2 113,1 81,1 17,2 1,3 129,1 145,2 113,1 81,1 33,1 17,1 1,4 129,1 145,2 113,1 97,1 49,1 17,1
1,5 129,1 145,1 129,1 113,1 97,1 65,1 33,1 17,1 1,5 129,1 145,1 129,1 113,1 97,1 81,1 33,1 17,1 1,6 129,3
113,1 97,1 81,1 49,1 17,2 1,6 129,3 113,1 97,1 81,1 49,1 17,2 1,7 129,3 113,1 97,1 81,1 65,1 33,1 17,1
1,8 129,3 113,1 97,1 81,1 65,1 33,1 17,1 1,9 129,3 113,1 97,1 81,1 65,1 49,1 17,2 1,9 129,3 113,1 97,1
81,1 65,1 49,1 33,1 17,1 1,11 17,3 257,1 33,1 65,1 193,1 241,1 17,1 97,1 177,2 33,1 17,1 113,1 161,2 97,1
17,1 1,1 129,1 161,2 113,1 33,1 17,1 1,1 129,1 161,2 129,1 65,1 17,1 1,2 129,1 161,1 145,1 129,1 81,1
17,2 1,2 129,1 161,1 145,1 129,1 97,1 49,1 17,1 1,3 129,1 145,2 129,1 97,1 65,1 17,2 1,3 129,1 145,2
129,1 113,1 81,1 33,1 17,1 1,4 129,1 145,2 129,1 113,1 81,1 49,1 17,1 1,5 129,1 145,2 129,1 113,1 81,1
49,1 17,2 1,5 129,1 145,2 129,1 113,1 81,1 65,1 33,1 17,1 1,6 129,1 145,1 129,2 113,1 97,1 65,1 33,1 17,1
1,7 129,4 113,1 97,1 65,1 49,1 17,2 1,7 129,3 113,2 97,1 81,1 49,1 17,2 1,8 129,3 113,2 97,1 81,1 49,1
33,1 17,1 1,9 129,3 113,2 97,1 81,1 65,1 33,1 17,1 1,11 17,1 33,1 17,1 161,1 33,1 65,1 161,1 145,1 17,1
97,1 161,1 145,1 33,1 17,1 113,1 161,1 145,1 97,1 17,1 1,1 113,1 161,1 145,1 113,1 33,1 17,1 1,1 129,1
145,2 113,1 65,1 17,1 1,2 129,1 145,2 113,1 81,1 17,2 1,2 129,1 145,2 129,1 97,1 49,1 17,1 1,3 129,1
145,2 129,1 97,1 65,1 17,2 1,3 129,1 145,2 129,1 97,1 65,1 33,1 17,1 1,4 129,1 145,2 129,1 97,1 81,1 49,1
17,1 1,5 129,1 145,1 129,2 113,1 81,1 49,1 17,2 1,5 129,1 145,1 129,2 113,1 81,1 65,1 33,1 17,1 1,6 129,3
113,2 97,1 65,1 33,1 17,1 1,7 129,3 113,2 97,1 65,1 49,1 17,2 1,7 129,3 113,2 97,1 81,1 49,1 33,1 17,1
1,8 129,3 113,2 97,1 81,1 49,1 33,1 17,1 1,9 129,3 113,1 97,2 81,1 65,1 33,1 17,2 1,441 97,334 113,1
97,10 113,1 97,10 129,1 97,9 129,1 97,8 129,1 97,392 113,1 97,11 129,1 97,10 129,1 97,10 145,1 97,9 145,1
97,9 145,1 97,8 129,1 97,7 113,1 97,367 113,1 97,12 129,1 97,11 145,1 97,11 145,1 97,10 145,1 97,10 145,1
97,9 145,1 97,8 129,1 97,8 129,1 97,7 113,1 97,338 113,1 97,14 113,1 97,13 129,1 97,12 129,1 97,12 145,1
97,11 145,1 97,11 145,1 97,10 145,1 97,9 145,1 97,9 145,1 97,8 129,1 97,8 129,1 97,7 113,1 97,334 113,1
97,14 129,1 97,13 129,1 97,13 145,1 97,12 145,1 97,12 145,1 97,11 145,1 97,10 145,1 97,10 145,1 97,9
145,1 97,9 145,1 97,8 129,1 97,7 129,1 97,7 113,1 97,316 113,1 97,15 129,1 97,14 129,1 97,14 145,1 97,13
145,1 113,1 97,11 145,1 113,1 97,11 145,1 113,1 97,10 145,1 113,1 97,10 145,1 113,1 97,9 145,1 97,9 145,1
97,9 145,1 97,8 129,1 97,8 129,1 97,7 113,1 97,7 113,1 97,295 113,1 97,16 113,1 97,15 129,1 97,15 129,1
113,1 97,13 145,1 113,1 97,12 145,1 113,1 97,12 145,1 113,1 97,11 145,1 113,1 97,11 145,1 113,1 97,10
145,1 113,1 97,9 145,1 113,1 97,9 145,1 113,1 97,8 145,1 97,9 129,1 97,8 129,1 97,7 129,1 97,7 113,1 97,6
113,1 97,270 113,1 97,17 113,1 97,16 129,1 97,16 129,1 113,1 97,14 129,1 113,1 97,13 145,1 113,1 97,13
145,1 113,1 97,12 145,1 113,1 97,12 145,1 113,1 97,11 145,1 113,1 97,10 145,1 113,1 97,10 145,1 113,1
97,9 145,1 113,1 97,9 145,1 113,1 97,8 145,1 97,8 129,1 97,8 129,1 97,7 129,1 97,7 113,1 97,272 113,1
97,17 113,1 97,17 129,1 113,1 97,15 145,1 113,1 97,14 145,1 113,1 97,14 145,1 113,1 97,13 145,1 129,1
97,13 161,1 129,1 97,12 161,1 129,1 97,11 161,1 129,1 97,11 145,1 129,1 97,10 145,1 129,1 97,10 145,1
113,1 97,9 145,1 113,1 97,8 145,1 113,1 97,8 145,1 113,1 97,7 129,1 97,8 129,1 97,7 113,1 97,6 113,1
97,248 113,1 97,18 113,1 97,18 129,1 113,1 97,16 129,1 113,1 97,15 145,1 113,1 97,15 145,1 129,1 97,14
145,1 129,1 97,14 161,1 129,1 97,13 161,1 129,1 97,12 161,1 129,1 97,12 161,1 129,1 97,11 145,1 129,1
97,11 145,1 129,1 97,10 145,1 129,1 97,9 145,1 113,1 97,9 145,1 113,1 97,8 145,1 113,1 97,8 129,1 113,1
97,7 129,1 97,7 129,1 97,7 113,1 97,6 113,1 97,216 113,1 97,19 113,1 97,19 129,1 113,1 97,17 129,1 113,1
97,16 145,1 113,1 97,16 145,1 129,1 97,15 145,1 129,1 97,15 161,1 129,1 97,14 161,1 129,1 113,1 97,12
161,1 129,1 113,1 97,12 161,1 129,1 113,1 97,11 161,1 129,1 113,1 97,11 161,1 129,1 97,11 145,1 129,1
97,10 145,1 129,1 97,10 145,1 129,1 97,9 145,1 113,1 97,9 145,1 113,1 97,8 129,1 113,1 97,7 129,1 113,1
97,7 129,1 97,7 113,1 97,7 113,1 97,216 113,1 97,20 113,2 97,18 129,1 113,1 97,17 129,1 113,1 97,17 145,1
129,1 97,16 145,1 129,1 97,16 161,1 129,1 113,1 97,14 161,1 129,1 113,1 97,13 161,1 129,1 113,1 97,13
161,1 129,1 113,1 97,12 161,1 129,1 113,1 97,12 161,1 129,1 113,1 97,11 161,1 129,1 113,1 97,10 161,1
129,1 113,1 97,10 145,1 129,1 113,1 97,9 145,1 129,1 97,10 145,1 129,1 97,9 145,1 113,1 97,8 145,1 113,1
97,8 129,1 113,1 97,7 129,1 97,8 129,1 97,7 113,1 97,196 113,1 97,19 113,2 97,19 129,1 113,1 97,18 129,1
113,1 97,18 145,1 129,1 97,17 145,1 129,1 113,1 97,16 161,1 129,1 113,1 97,15 161,1 129,1 113,1 97,14
161,1 129,1 113,1 97,14 161,1 129,1 113,1 97,13 161,1 129,1 113,1 97,13 161,1 145,1 113,1 97,12 161,1
129,1 113,1 97,11 161,1 129,1 113,1 97,11 161,1 129,1 113,1 97,10 145,1 129,1 113,1 97,10 145,1 129,1
113,1 97,9 145,1 129,1 97,9 145,1 129,1 97,9 145,1 113,1 97,8 145,1 113,1 97,8 129,1 113,1 97,7 129,1
97,197 113,2 97,18 113,2 97,19 129,1 113,1 97,19 129,2 97,18 145,1 129,1 113,1 97,17 145,1 129,1 113,1
97,16 161,1 129,1 113,1 97,15 161,1 129,1 113,1 97,15 161,1 129,1 113,1 97,14 161,1 145,1 113,1 97,14
161,1 145,1 113,1 97,13 161,1 145,1 113,1 97,12 161,1 145,1 113,1 97,12 161,1 145,1 113,1 97,11 161,1
145,1 113,1 97,11 161,1 129,1 113,1 97,10 145,1 129,1 113,1 97,9 145,1 129,1 113,1 97,9 145,1 129,1 97,9
145,1 129,1 97,9 145,1 113,1 97,8 129,1 113,1 97,7 129,1 113,1 97,178 113,1 97,18 113,2 97,18 129,1 113,1
97,19 129,1 113,1 97,19 145,1 129,1 113,1 97,18 145,1 129,1 113,1 97,17 161,1 129,1 113,1 97,16 161,1
129,1 113,1 97,16 161,1 145,1 113,1 97,15 161,1 145,1 129,1 97,15 161,1 145,1 129,1 97,14 161,1 145,1
129,1 97,13 161,1 145,1 129,1 97,13 161,1 145,1 129,1 97,12 161,1 145,1 129,1 97,12 161,1 145,1 113,1
97,11 161,1 145,1 113,1 97,10 161,1 129,1 113,1 97,10 145,1 129,1 113,1 97,9 145,1 129,1 113,1 97,9 145,1
129,1 113,1 97,8 145,1 129,1 97,8 129,1 113,1 97,8 129,1 113,1 97,160 113,1 97,17 113,2 97,17 129,1 113,1
97,18 129,1 113,1 97,19 145,1 129,1 113,1 97,19 145,1 129,1 113,1 97,18 161,1 129,1 113,1 97,17 161,1
129,1 113,1 97,17 161,1 145,1 129,1 97,16 161,1 145,1 129,1 97,16 177,1 145,1 129,1 97,15 161,1 145,1
129,1 97,14 161,1 145,1 129,1 97,14 161,1 145,1 129,1 97,13 161,1 145,1 129,1 97,13 161,1 145,1 129,1
97,12 161,1 145,1 129,1 97,11 161,1 145,1 129,1 97,11 161,1 145,1 113,1 97,10 145,1 129,1 113,1 97,10
145,1 129,1 113,1 97,9 145,1 129,1 113,1 97,8 145,1 129,1 113,1 97,8 145,1 113,1 97,161 113,2 97,16 113,2
97,17 129,1 113,1 97,18 129,2 113,1 97,18 145,1 129,1 113,1 97,19 145,1 129,1 113,1 97,19 161,1 129,1
113,1 97,18 161,1 129,2 97,17 161,1 145,1 129,1 97,17 161,1 145,1 129,1 97,16 177,1 145,1 129,1 97,15
161,1 145,1 129,1 97,15 161,1 145,1 129,1 113,1 97,13 161,1 145,1 129,1 113,1 97,13 161,1 145,1 129,1
97,13 161,1 145,1 129,1 97,12 161,1 145,1 129,1 97,12 161,1 145,1 129,1 97,11 161,1 145,1 129,1 97,11
161,1 145,1 113,1 97,10 145,1 129,1 113,1 97,9 145,1 129,1 113,1 97,9 145,1 129,1 113,1 97,8 145,1 129,1
113,1 97,144 113,1 97,16 113,2 97,16 129,1 113,1 97,17 129,1 113,2 97,17 145,1 129,1 113,1 97,18 145,1
129,1 113,1 97,19 161,1 129,1 113,1 97,19 161,1 129,2 97,18 161,1 145,1 129,1 97,18 177,1 145,1 129,1
97,17 177,1 145,1 129,1 113,1 97,15 177,1 145,1 129,1 113,1 97,15 177,1 145,1 129,1 113,1 97,14 161,1
145,1 129,1 113,1 97,14 161,1 145,1 129,1 113,1 97,13 161,1 145,1 129,1 113,1 97,12 161,1 145,1 129,1
113,1 97,12 161,1 145,1 129,1 113,1 97,11 161,1 145,1 129,1 113,1 97,11 161,1 145,1 129,1 97,11 161,1
145,1 129,1 97,10 161,1 145,1 113,1 97,10 145,1 129,1 113,1 97,9 145,1 129,1 113,1 97,9 145,1 129,1 113,1
97,128 113,1 97,15 113,2 97,15 129,1 113,1 97,16 129,1 113,2 97,16 145,1 129,1 113,1 97,17 145,1 129,1
113,1 97,18 161,1 129,1 113,1 97,19 161,1 129,2 97,19 161,1 145,1 129,1 97,19 177,1 145,1 129,1 113,1
97,17 177,1 145,1 129,1 113,1 97,17 177,1 145,1 129,1 113,1 97,16 177,1 145,1 129,1 113,1 97,15 177,1
145,1 129,1 113,1 97,15 177,1 145,1 129,1 113,1 97,14 161,1 145,1 129,1 113,1 97,13 161,1 145,1 129,1
113,1 97,13 161,1 145,1 129,1 113,1 97,12 161,1 145,1 129,1 113,1 97,12 161,1 145,1 129,1 113,1 97,11
161,1 145,1 129,1 113,1 97,10 161,1 145,1 129,1 113,1 97,10 161,1 145,1 129,1 97,10 145,2 113,1 97,10
145,1 129,1 113,1 97,9 145,1 129,1 113,1 97,128 113,2 97,14 113,2 97,15 129,1 113,2 97,15 129,2 113,1
97,16 145,1 129,1 113,1 97,17 145,1 129,1 113,1 97,18 161,1 129,2 97,19 161,1 145,1 129,1 113,1 97,19
177,1 145,1 129,1 113,1 97,18 177,1 145,1 129,1 113,1 97,18 177,1 145,1 129,1 113,1 97,17 177,1 145,1
129,1 113,1 97,16 177,1 145,1 129,1 113,1 97,16 177,1 145,1 129,1 113,1 97,15 177,1 145,1 129,1 113,1
97,14 161,1 145,1 129,1 113,1 97,14 161,1 145,1 129,1 113,1 97,13 161,1 145,1 129,1 113,1 97,13 161,1
145,1 129,1 113,1 97,12 161,1 145,1 129,1 113,1 97,11 161,1 145,1 129,1 113,1 97,11 161,1 145,1 129,1
113,1 97,10 161,1 145,1 129,1 113,1 97,10 161,1 145,1 129,1 97,10 145,1 129,1 113,1 97,114 113,2 97,13
113,2 97,14 129,1 113,2 97,14 129,2 113,1 97,15 145,1 129,1 113,1 97,16 145,1 129,1 113,1 97,17 161,1
129,2 97,18 161,1 145,1 129,1 113,1 97,18 161,1 145,1 129,1 113,1 97,19 177,1 145,1 129,1 113,1 97,19
177,1 145,1 129,1 113,1 97,18 177,1 145,1 129,1 113,1 97,17 177,1 145,1 129,1 113,1 97,17 177,1 145,2
113,1 97,16 177,1 145,2 113,1 97,16 177,1 145,2 113,1 97,15 177,1 145,2 113,1 97,14 177,1 145,2 113,1
97,14 161,1 145,2 113,1 97,13 161,1 145,2 113,1 97,13 161,1 145,1 129,1 113,1 97,12 161,1 145,1 129,1
113,1 97,11 161,1 145,1 129,1 113,1 97,11 161,1 145,1 129,1 113,1 97,10 161,1 145,1 129,1 113,1 97,9
145,2 129,1 97,101 113,1 97,13 113,2 97,13 113,2 97,14 129,1 113,2 97,14 145,1 129,1 113,1 97,15 145,1
129,1 113,1 97,16 145,1 129,2 97,17 161,1 145,1 129,1 113,1 97,17 161,1 145,1 129,1 113,1 97,18 177,1
145,1 129,1 113,1 97,19 177,1 145,1 129,1 113,1 97,19 177,1 145,1 129,1 113,1 97,19 177,1 145,2 113,1
97,18 177,1 145,2 113,1 97,17 177,1 161,1 145,1 129,1 97,17 177,1 161,1 145,1 129,1 97,16 177,1 161,1
145,1 129,1 97,15 177,1 161,1 145,1 129,1 97,15 177,1 161,1 145,1 129,1 97,14 161,2 145,1 129,1 97,14
161,1 145,2 129,1 97,13 161,1 145,2 113,1 97,12 161,1 145,2 113,1 97,12 161,1 145,1 129,1 113,1 97,11
161,1 145,1 129,1 113,1 97,11 161,1 145,1 129,1 113,1 97,10 161,1 145,1 129,1 113,1 97,100 113,2 97,12
113,2 97,13 129,1 113,2 97,13 129,2 113,1 97,14 145,1 129,1 113,1 97,15 145,1 129,2 97,16 161,1 129,2
113,1 97,16 161,1 145,1 129,1 113,1 97,17 177,1 145,1 129,1 113,1 97,18 177,1 145,1 129,1 113,1 97,19
177,1 145,1 129,1 113,1 97,20 177,1 145,2 113,1 97,19 177,1 161,1 145,1 129,1 97,18 177,1 161,1 145,1
129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,16 177,1 161,1 145,1 129,1 113,1 97,15 177,1 161,1
145,1 129,1 113,1 97,15 177,1 161,1 145,1 129,1 113,1 97,14 177,1 161,1 145,1 129,1 113,1 97,14 177,1
161,1 145,1 129,1 113,1 97,13 161,2 145,1 129,1 113,1 97,12 161,2 145,1 129,1 113,1 97,12 161,1 145,2
129,1 97,12 161,1 145,2 113,1 97,12 161,1 145,1 129,1 113,1 97,11 161,1 145,1 129,1 113,1 97,10 161,1
145,1 129,1 113,1 97,88 113,2 97,11 113,2 97,12 129,1 113,2 97,12 129,2 113,1 97,13 145,1 129,1 113,1
97,14 145,1 129,1 113,1 97,15 145,1 129,2 113,1 97,15 161,1 145,1 129,1 113,1 97,16 161,1 145,1 129,1
113,1 97,17 177,1 145,1 129,1 113,1 97,18 177,1 145,1 129,1 113,1 97,19 177,1 145,2 129,1 97,20 177,1
161,1 145,1 129,1 113,1 97,18 177,1 161,1 145,1 129,1 113,1 97,18 177,1 161,1 145,1 129,1 113,1 97,17
177,1 161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,16 177,1 161,1 145,1 129,1 113,1
97,15 177,1 161,1 145,1 129,1 113,1 97,15 177,1 161,1 145,1 129,1 113,1 97,14 177,1 161,1 145,1 129,1
113,1 97,13 177,1 161,1 145,1 129,1 113,1 97,13 161,2 145,1 129,1 113,1 97,12 161,2 145,1 129,1 113,1
97,12 161,1 145,2 129,1 113,1 97,11 161,1 145,2 113,1 97,11 161,1 145,1 129,1 113,1 97,89 113,2 97,11
113,3 97,11 129,1 113,2 97,12 129,2 113,1 97,13 145,1 129,1 113,1 97,14 145,1 129,2 113,1 97,14 161,1
145,1 129,1 113,1 97,15 161,1 145,1 129,1 113,1 97,16 177,1 145,1 129,1 113,1 97,17 177,1 145,1 129,1
113,1 97,18 177,1 145,2 129,1 113,1 97,18 177,1 161,1 145,1 129,1 113,1 97,19 193,1 161,1 145,1 129,1
113,1 97,19 177,1 161,1 145,1 129,1 113,1 97,18 177,1 161,1 145,1 129,1 113,1 97,18 177,1 161,1 145,1
129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,16 177,1 161,1 145,1 129,1 113,1 97,16 177,1 161,1
145,1 129,1 113,1 97,15 177,1 161,1 145,1 129,1 113,1 97,15 177,1 161,1 145,1 129,1 113,1 97,14 177,1
161,1 145,1 129,1 113,1 97,13 161,2 145,1 129,1 113,1 97,13 161,2 145,1 129,1 113,1 97,12 161,2 145,1
129,1 113,1 97,12 161,1 145,2 129,1 113,1 97,11 161,1 145,2 129,1 97,77 113,2 97,10 113,2 97,11 129,1
113,2 97,11 129,2 113,1 97,12 145,1 129,1 113,1 97,13 145,1 129,2 113,1 97,13 161,1 145,1 129,1 113,1
97,14 161,1 145,1 129,1 113,1 97,15 177,1 145,1 129,1 113,1 97,16 177,1 145,1 129,1 113,1 97,17 177,1
145,2 129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,18 193,1 161,1 145,1 129,1 113,1 97,19 177,1
161,1 145,1 129,1 113,1 97,19 177,1 161,1 145,1 129,1 113,1 97,19 177,1 161,1 145,1 129,1 113,1 97,18
177,1 161,1 145,1 129,1 113,1 97,18 177,1 161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1
97,16 177,1 161,1 145,1 129,1 113,1 97,16 177,1 161,1 145,1 129,1 113,1 97,15 177,1 161,1 145,1 129,1
113,1 97,14 177,1 161,1 145,1 129,1 113,1 97,14 177,1 161,1 145,1 129,1 113,1 97,13 161,2 145,1 129,1
113,1 97,13 161,2 145,1 129,1 113,1 97,12 161,2 145,1 129,1 113,1 97,66 113,2 97,9 113,2 97,10 129,1
113,2 97,10 129,2 113,1 97,11 145,1 129,1 113,1 97,12 145,1 129,2 113,1 97,12 145,1 129,2 113,1 97,13
161,1 145,1 129,1 113,1 97,14 161,1 145,1 129,1 113,1 97,15 177,1 145,1 129,1 113,1 97,16 177,1 145,2
129,1 113,1 97,16 177,1 161,1 145,1 129,1 113,1 97,17 193,1 161,1 145,1 129,1 113,1 97,18 193,1 161,1
145,1 129,1 113,1 97,19 193,1 161,1 145,1 129,1 113,1 97,20 177,1 161,1 145,1 129,1 113,1 97,19 177,1
161,1 145,1 129,1 113,1 97,19 177,1 161,1 145,1 129,1 113,1 97,18 177,1 161,1 145,1 129,1 113,1 97,17
177,1 161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,16 177,1 161,1 145,1 129,1 113,1
97,16 177,1 161,1 145,1 129,1 113,1 97,15 177,1 161,1 145,1 129,1 113,1 97,14 177,1 161,1 145,1 129,1
113,1 97,14 161,2 145,1 129,1 113,1 97,13 161,2 145,1 129,1 113,1 97,67 113,2 97,9 113,3 97,9 129,1 113,2
97,10 129,2 113,1 97,11 145,1 129,1 113,2 97,11 145,1 129,2 113,1 97,12 161,1 145,1 129,1 113,1 97,13
161,1 145,1 129,1 113,1 97,14 161,1 145,1 129,1 113,1 97,15 177,1 145,2 129,1 113,1 97,15 177,1 145,2
129,1 113,1 97,16 193,1 161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,18 193,1 161,1
145,1 129,1 113,1 97,19 193,1 161,1 145,1 129,1 113,1 97,20 193,1 161,1 145,1 129,1 113,1 97,20 177,1
161,1 145,1 129,1 113,2 97,18 177,1 161,1 145,1 129,2 113,1 97,18 177,1 161,1 145,1 129,2 113,1 97,17
177,1 161,1 145,2 129,1 113,1 97,16 177,1 161,1 145,2 129,1 113,1 97,16 177,1 161,1 145,2 129,1 113,1
97,15 177,1 161,1 145,2 129,1 113,1 97,14 177,1 161,1 145,1 129,2 113,1 97,14 177,1 161,1 145,1 129,1
113,1 97,14 177,1 161,1 145,1 129,1 113,1 97,14 161,2 145,1 129,1 113,1 97,58 113,2 97,8 113,3 97,8 129,1
113,2 97,9 129,2 113,1 97,10 145,1 129,1 113,2 97,10 145,1 129,2 113,1 97,11 161,1 145,1 129,1 113,1
97,12 161,1 145,1 129,1 113,1 97,13 161,1 145,1 129,1 113,2 97,13 177,1 145,2 129,1 113,1 97,14 177,1
145,2 129,1 113,1 97,15 193,1 161,1 145,1 129,1 113,1 97,16 193,1 161,1 145,1 129,1 113,1 97,17 193,1
161,1 145,1 129,1 113,1 97,18 193,1 161,1 145,1 129,1 113,1 97,19 193,1 161,1 145,1 129,2 113,1 97,19
193,1 161,1 145,1 129,2 113,1 97,19 177,1 161,1 145,2 129,1 113,1 97,19 177,1 161,2 145,1 129,1 113,1
97,18 177,1 161,2 145,1 129,1 113,1 97,17 177,1 161,2 145,1 129,1 113,1 97,17 177,1 161,2 145,1 129,1
113,1 97,16 177,1 161,2 145,1 129,1 113,1 97,15 177,1 161,2 145,1 129,1 113,1 97,15 177,1 161,1 145,2
129,1 113,1 97,14 177,1 161,1 145,2 129,1 113,1 97,14 177,1 161,1 145,1 129,2 113,1 97,49 113,2 97,7
113,3 97,7 129,1 113,2 97,8 129,2 113,1 97,9 145,1 129,1 113,2 97,9 145,1 129,2 113,1 97,10 145,2 129,1
113,1 97,11 161,1 145,1 129,1 113,1 97,12 161,1 145,1 129,1 113,2 97,12 177,1 145,2 129,1 113,1 97,13
177,1 145,2 129,1 113,1 97,14 193,1 161,1 145,1 129,1 113,1 97,15 193,1 161,1 145,1 129,1 113,1 97,16
193,1 161,1 145,1 129,1 113,1 97,17 193,1 161,1 145,1 129,1 113,2 97,17 193,1 161,1 145,1 129,2 113,1
97,18 193,1 161,1 145,2 129,1 113,1 97,19 193,1 161,2 145,1 129,1 113,1 97,20 193,1 161,2 145,1 129,1
113,1 97,19 193,1 161,2 145,1 129,1 113,1 97,19 177,1 161,2 145,1 129,1 113,1 97,18 177,1 161,2 145,1
129,1 113,1 97,17 177,1 161,2 145,1 129,1 113,1 97,17 177,1 161,2 145,1 129,1 113,1 97,16 177,1 161,2
145,1 129,1 113,1 97,15 177,1 161,2 145,1 129,1 113,1 97,15 177,1 161,2 145,1 129,1 113,1 97,42 113,2
97,6 113,3 97,6 129,1 113,2 97,7 129,2 113,1 97,8 129,2 113,1 97,9 145,1 129,2 113,1 97,9 145,1 129,2
113,1 97,10 161,1 145,1 129,1 113,1 97,11 161,1 145,1 129,1 113,2 97,11 177,1 145,2 129,1 113,1 97,12
177,1 145,2 129,1 113,1 97,13 193,1 161,1 145,1 129,1 113,1 97,14 193,1 161,1 145,1 129,1 113,1 97,15
193,1 161,1 145,1 129,1 113,2 97,15 193,1 161,1 145,1 129,2 113,1 97,16 193,1 161,2 145,1 129,1 113,1
97,17 193,1 161,2 145,1 129,1 113,1 97,18 193,1 161,2 145,1 129,1 113,1 97,19 193,1 161,2 145,1 129,1
113,1 97,20 193,1 161,2 145,1 129,1 113,1 97,20 193,1 161,2 145,1 129,1 113,1 97,19 177,1 161,2 145,1
129,1 113,1 97,18 177,1 161,2 145,1 129,1 113,1 97,18 177,1 161,2 145,1 129,1 113,1 97,17 177,1 161,2
145,1 129,1 113,1 97,17 177,1 161,2 145,1 129,1 113,1 97,16 177,1 161,2 145,1 129,1 113,1 97,15 177,1
161,2 145,1 129,1 113,1 97,43 113,2 97,6 113,3 97,6 129,1 113,2 97,7 129,2 113,1 97,8 145,1 129,2 113,1
97,8 145,1 129,2 113,1 97,9 161,1 145,1 129,1 113,1 97,10 161,1 145,1 129,1 113,2 97,10 177,1 145,2 129,1
113,1 97,11 177,1 145,2 129,1 113,1 97,12 177,1 161,1 145,1 129,1 113,1 97,13 193,1 161,1 145,1 129,1
113,1 97,14 193,1 161,1 145,1 129,1 113,2 97,14 193,1 161,1 145,1 129,2 113,1 97,15 193,1 161,2 145,1
129,1 113,1 97,16 193,1 161,2 145,1 129,1 113,1 97,17 193,1 161,2 145,1 129,1 113,1 97,18 193,1 161,2
145,1 129,1 113,1 97,19 193,1 177,1 161,1 145,1 129,1 113,1 97,20 193,1 177,1 161,1 145,1 129,1 113,1
97,20 193,1 177,1 161,1 145,1 129,1 113,1 97,20 177,2 161,1 145,1 129,1 113,1 97,19 177,2 161,1 145,1
129,1 113,2 97,17 177,1 161,2 145,1 129,1 113,1 97,18 177,1 161,2 145,1 129,1 113,1 97,17 177,1 161,2
145,1 129,1 113,1 97,16 177,1 161,2 145,1 129,1 113,1 97,37 113,2 97,5 113,3 97,5 129,1 113,2 97,6 129,2
113,1 97,7 145,1 129,2 113,1 97,7 145,1 129,2 113,1 97,8 161,1 145,1 129,1 113,1 97,9 161,1 145,1 129,1
113,2 97,9 161,1 145,2 129,1 113,1 97,10 177,1 145,2 129,1 113,1 97,11 177,1 161,1 145,1 129,1 113,1
97,12 193,1 161,1 145,1 129,1 113,1 97,13 193,1 161,1 145,1 129,1 113,2 97,13 193,1 161,1 145,1 129,2
113,1 97,14 193,1 161,2 145,1 129,1 113,1 97,15 193,1 161,2 145,1 129,1 113,1 97,16 193,1 177,1 161,1
145,1 129,1 113,1 97,17 193,1 177,1 161,1 145,1 129,1 113,1 97,18 193,1 177,1 161,1 145,1 129,1 113,1
97,19 193,1 177,1 161,1 145,1 129,1 113,2 97,19 193,1 177,1 161,1 145,1 129,1 113,2 97,20 193,1 177,1
161,1 145,1 129,1 113,2 97,19 193,1 177,1 161,1 145,1 129,2 113,1 97,18 193,1 177,1 161,1 145,1 129,2
113,1 97,18 177,2 161,1 145,1 129,2 113,1 97,17 177,2 161,1 145,1 129,2 113,1 97,17 177,1 161,2 145,1
129,2 113,1 97,31 113,2 97,4 113,3 97,4 129,1 113,2 97,5 129,2 113,1 97,6 145,1 129,1 113,2 97,6 145,1
129,2 113,1 97,7 145,2 129,1 113,1 97,8 161,1 145,1 129,1 113,2 97,8 161,1 145,2 129,1 113,1 97,9 177,1
145,2 129,1 113,1 97,10 177,1 161,1 145,1 129,1 113,1 97,11 177,1 161,1 145,1 129,1 113,2 97,11 193,1
161,1 145,1 129,1 113,2 97,12 193,1 161,1 145,1 129,2 113,1 97,13 193,1 161,2 145,1 129,1 113,1 97,14
193,1 161,2 145,1 129,1 113,1 97,15 193,1 177,1 161,1 145,1 129,1 113,1 97,16 193,1 177,1 161,1 145,1
129,1 113,1 97,17 193,1 177,1 161,1 145,1 129,1 113,2 97,17 193,1 177,1 161,1 145,1 129,1 113,2 97,18
193,1 177,1 161,1 145,1 129,2 113,1 97,19 193,1 177,1 161,1 145,1 129,2 113,1 97,20 193,1 177,1 161,1
145,1 129,2 113,1 97,20 193,1 177,1 161,1 145,1 129,2 113,1 97,19 193,1 177,1 161,1 145,1 129,2 113,1
97,18 177,2 161,1 145,1 129,2 113,1 97,18 177,2 161,1 145,1 129,2 113,1 97,27 113,2 97,3 113,3 97,3 129,1
113,2 97,4 129,2 113,1 97,5 129,2 113,2 97,5 145,1 129,2 113,1 97,6 145,2 129,1 113,1 97,7 161,1 145,1
129,1 113,2 97,7 161,1 145,2 129,1 113,1 97,8 177,1 145,2 129,1 113,1 97,9 177,1 161,1 145,1 129,1 113,1
97,10 177,1 161,1 145,1 129,1 113,2 97,10 193,1 161,1 145,1 129,2 113,1 97,11 193,1 161,1 145,1 129,2
113,1 97,12 193,1 161,2 145,1 129,1 113,1 97,13 193,1 161,2 145,1 129,1 113,1 97,14 193,1 177,1 161,1
145,1 129,1 113,1 97,15 193,1 177,1 161,1 145,1 129,1 113,2 97,15 193,1 177,1 161,1 145,1 129,1 113,2
97,16 193,1 177,1 161,1 145,1 129,2 113,1 97,17 193,1 177,1 161,1 145,1 129,2 113,1 97,18 193,1 177,1
161,1 145,1 129,2 113,1 97,19 193,1 177,1 161,1 145,2 129,1 113,1 97,20 193,1 177,1 161,1 145,2 129,1
113,1 97,20 193,1 177,1 161,1 145,2 129,1 113,1 97,20 193,1 177,1 161,1 145,2 129,1 113,1 97,19 193,1
177,1 161,1 145,2 129,1 113,1 97,18 177,2 161,1 145,2 129,1 113,1 97,24 113,2 97,2 113,3 97,2 113,3 97,3
129,2 113,1 97,4 129,2 113,2 97,4 145,1 129,2 113,1 97,5 145,1 129,2 113,1 97,6 161,1 145,1 129,1 113,2
97,6 161,1 145,1 129,2 113,1 97,7 161,1 145,2 129,1 113,1 97,8 177,1 161,1 145,1 129,1 113,1 97,9 177,1
161,1 145,1 129,1 113,2 97,9 193,1 161,1 145,1 129,2 113,1 97,10 193,1 161,1 145,1 129,2 113,1 97,11
193,1 161,2 145,1 129,1 113,1 97,12 193,1 161,2 145,1 129,1 113,1 97,13 209,1 177,1 161,1 145,1 129,1
113,2 97,13 193,1 177,1 161,1 145,1 129,1 113,2 97,14 193,1 177,1 161,1 145,1 129,2 113,1 97,15 193,1
177,1 161,1 145,1 129,2 113,1 97,16 193,1 177,1 161,1 145,1 129,2 113,1 97,17 193,1 177,1 161,1 145,2
129,1 113,1 97,18 193,1 177,1 161,1 145,2 129,1 113,1 97,19 193,1 177,1 161,1 145,2 129,1 113,1 97,20
193,1 177,1 161,1 145,2 129,1 113,1 97,21 193,1 177,1 161,1 145,2 129,1 113,1 97,20 193,1 177,1 161,1
145,2 129,1 113,1 97,19 177,2 161,1 145,2 129,1 113,1 97,25 113,3 97,1 113,3 97,2 129,1 113,2 97,3 129,2
113,2 97,3 145,1 129,2 113,1 97,4 145,1 129,2 113,1 97,5 161,1 145,1 129,1 113,2 97,5 161,1 145,1 129,2
113,1 97,6 161,1 145,2 129,1 113,1 97,7 177,1 161,1 145,1 129,1 113,1 97,8 177,1 161,1 145,1 129,1 113,2
97,8 193,1 161,1 145,1 129,2 113,1 97,9 193,1 161,1 145,1 129,2 113,1 97,10 193,1 161,2 145,1 129,1 113,1
97,11 193,1 161,2 145,1 129,1 113,1 97,12 209,1 177,1 161,1 145,1 129,1 113,2 97,12 193,1 177,1 161,1
145,1 129,1 113,2 97,13 193,1 177,1 161,1 145,1 129,2 113,1 97,14 193,1 177,1 161,1 145,1 129,2 113,1
97,15 193,1 177,1 161,1 145,2 129,1 113,1 97,16 193,1 177,1 161,1 145,2 129,1 113,1 97,17 193,1 177,1
161,1 145,2 129,1 113,1 97,18 193,1 177,1 161,1 145,2 129,1 113,1 97,19 193,1 177,1 161,2 145,1 129,1
113,2 97,19 193,1 177,1 161,1 145,2 129,1 113,2 97,20 193,1 177,1 161,2 145,1 129,1 113,2 97,20 193,1
177,1 161,2 145,1 129,1 113,2 97,22 113,2 97,1 113,3 97,1 129,1 113,2 97,2 129,2 113,2 97,2 145,1 129,2
113,1 97,3 145,1 129,2 113,1 97,4 145,2 129,1 113,2 97,4 161,1 145,1 129,2 113,1 97,5 161,1 145,2 129,1
113,1 97,6 177,1 161,1 145,1 129,1 113,1 97,7 177,1 161,1 145,1 129,1 113,2 97,7 193,1 161,1 145,1 129,2
113,1 97,8 193,1 161,1 145,1 129,2 113,1 97,9 193,1 161,2 145,1 129,1 113,1 97,10 193,1 161,2 145,1 129,1
113,2 97,10 209,1 177,1 161,1 145,1 129,1 113,2 97,11 193,1 177,1 161,1 145,1 129,2 113,1 97,12 209,1
177,1 161,1 145,1 129,2 113,1 97,13 193,1 177,1 161,1 145,1 129,2 113,1 97,14 193,1 177,1 161,1 145,2
129,1 113,1 97,15 193,1 177,1 161,1 145,2 129,1 113,1 97,16 193,1 177,1 161,1 145,2 129,1 113,2 97,16
193,1 177,1 161,2 145,1 129,1 113,2 97,17 193,1 177,1 161,2 145,1 129,1 113,2 97,18 193,1 177,1 161,2
145,1 129,1 113,2 97,19 193,1 177,1 161,2 145,1 129,1 113,2 97,20 193,1 177,1 161,2 145,1 129,1 113,2
97,20 193,1 177,1 161,2 145,1 129,1 113,2 97,21 113,5 129,1 113,2 97,1 129,2 113,2 97,1 145,1 129,2 113,1
97,2 145,1 129,2 113,1 97,3 145,2 129,1 113,2 97,3 161,1 145,1 129,2 113,1 97,4 161,1 145,2 129,1 113,1
97,5 177,1 161,1 145,1 129,1 113,1 97,6 177,1 161,1 145,1 129,1 113,2 97,6 193,1 161,1 145,1 129,2 113,1
97,7 193,1 161,1 145,2 129,1 113,1 97,8 193,1 161,2 145,1 129,1 113,1 97,9 193,1 161,2 145,1 129,1 113,2
97,9 209,1 177,1 161,1 145,1 129,1 113,2 97,10 209,1 177,1 161,1 145,1 129,2 113,1 97,11 209,1 177,1
161,1 145,1 129,2 113,1 97,12 209,1 177,1 161,1 145,2 129,1 113,1 97,13 209,1 177,1 161,1 145,2 129,1
113,1 97,14 193,1 177,1 161,1 145,2 129,1 113,2 97,14 193,1 177,1 161,2 145,1 129,1 113,2 97,15 193,1
177,1 161,2 145,1 129,1 113,2 97,16 193,1 177,1 161,2 145,1 129,1 113,2 97,17 193,1 177,1 161,2 145,1
129,2 113,1 97,18 193,1 177,2 161,1 145,1 129,2 113,1 97,19 193,1 177,1 161,2 145,1 129,2 113,1 97,20
193,1 177,1 161,2 145,1 129,2 113,1 97,21 113,3 129,1 113,2 129,2 113,2 129,3 113,1 97,1 145,1 129,2
113,1 97,2 145,2 129,1 113,2 97,2 161,1 145,1 129,2 113,1 97,3 161,1 145,2 129,1 113,1 97,4 177,1 145,2
129,1 113,1 97,5 177,1 161,1 145,1 129,1 113,2 97,5 193,1 161,1 145,1 129,2 113,1 97,6 193,1 161,2 145,1
129,1 113,1 97,7 193,1 161,2 145,1 129,1 113,1 97,8 193,1 161,2 145,1 129,1 113,2 97,8 209,1 177,1 161,1
145,1 129,1 113,2 97,9 209,1 177,1 161,1 145,1 129,2 113,1 97,10 209,1 177,1 161,1 145,1 129,2 113,1
97,11 209,1 177,1 161,1 145,2 129,1 113,1 97,12 209,1 177,1 161,1 145,2 129,1 113,2 97,12 193,1 177,1
161,2 145,1 129,1 113,2 97,13 209,1 177,1 161,2 145,1 129,1 113,2 97,14 193,1 177,1 161,2 145,1 129,1
113,2 97,15 193,1 177,2 161,1 145,1 129,2 113,1 97,16 193,1 177,2 161,1 145,1 129,2 113,1 97,17 193,1
177,2 161,1 145,1 129,2 113,1 97,18 193,1 177,2 161,1 145,1 129,2 113,1 97,19 193,1 177,2 161,1 145,1
129,2 113,1 97,20 113,1 129,1 113,1 129,2 113,1 129,3 113,1 145,1 129,2 113,1 97,1 145,2 129,1 113,2 97,1
161,1 145,1 129,2 113,1 97,2 161,1 145,2 129,1 113,1 97,3 177,1 145,2 129,1 113,2 97,3 177,1 161,1 145,1
129,1 113,2 97,4 177,1 161,1 145,1 129,2 113,1 97,5 193,1 161,2 145,1 129,1 113,1 97,6 193,1 161,2 145,1
129,1 113,2 97,6 193,1 177,1 161,1 145,1 129,1 113,2 97,7 209,1 177,1 161,1 145,1 129,2 113,1 97,8 209,1
177,1 161,1 145,1 129,2 113,1 97,9 209,1 177,1 161,1 145,1 129,2 113,1 97,10 209,1 177,1 161,1 145,2
129,1 113,1 97,11 209,1 177,1 161,1 145,2 129,1 113,2 97,11 209,1 177,1 161,2 145,1 129,1 113,2 97,12
209,1 177,2 161,1 145,1 129,1 113,2 97,13 193,1 177,2 161,1 145,1 129,2 113,1 97,14 193,1 177,2 161,1
145,1 129,2 113,1 97,15 193,1 177,2 161,1 145,1 129,2 113,1 97,16 193,1 177,2 161,1 145,1 129,2 113,1
97,17 193,1 177,2 161,1 145,1 129,2 113,1 97,18 193,1 177,2 161,1 145,2 129,1 113,1 97,19 193,1 177,2
161,1 145,2 129,1 113,1 97,20 113,1 129,5 145,1 129,2 113,1 145,2 129,1 113,2 161,1 145,1 129,2 113,1
97,1 161,1 145,2 129,1 113,1 97,2 161,1 145,2 129,1 113,2 97,2 177,1 161,1 145,1 129,1 113,2 97,3 177,1
161,1 145,1 129,2 113,1 97,4 193,1 161,1 145,2 129,1 113,1 97,5 193,1 161,2 145,1 129,1 113,2 97,5 193,1
161,2 145,1 129,1 113,2 97,6 209,1 177,1 161,1 145,1 129,2 113,1 97,7 209,1 177,1 161,1 145,1 129,2 113,1
97,8 209,1 177,1 161,1 145,1 129,2 113,1 97,9 209,1 177,1 161,1 145,2 129,1 113,2 97,9 209,1 177,1 161,2
145,1 129,1 113,2 97,10 193,1 177,1 161,2 145,1 129,1 113,2 97,11 209,1 177,2 161,1 145,1 129,2 113,1
97,12 193,1 177,2 161,1 145,1 129,2 113,1 97,13 209,1 177,2 161,1 145,1 129,2 113,1 97,14 193,1 177,2
161,1 145,1 129,2 113,1 97,15 193,1 177,2 161,1 145,1 129,2 113,1 97,16 193,1 177,2 161,1 145,2 129,1
113,1 97,17 193,1 177,2 161,1 145,2 129,1 113,2 97,17 193,1 177,2 161,1 145,2 129,1 113,2 97,18 129,3
145,1 129,2 145,1 129,2 113,1 161,1 145,1 129,2 113,1 161,1 145,2 129,1 113,1 97,1 161,1 145,2 129,1
113,2 97,1 177,1 161,1 145,1 129,1 113,2 97,2 177,1 161,1 145,1 129,2 113,1 97,3 193,1 161,2 145,1 129,1
113,1 97,4 193,1 161,2 145,1 129,1 113,2 97,4 193,1 161,2 145,1 129,1 113,2 97,5 209,1 177,1 161,1 145,1
129,2 113,1 97,6 209,1 177,1 161,1 145,1 129,2 113,1 97,7 209,1 177,1 161,1 145,2 129,1 113,1 97,8 209,1
177,1 161,1 145,2 129,1 113,2 97,8 209,1 177,1 161,2 145,1 129,1 113,2 97,9 209,1 177,2 161,1 145,1 129,1
113,2 97,10 209,1 177,2 161,1 145,1 129,2 113,1 97,11 209,1 177,2 161,1 145,1 129,2 113,1 97,12 209,1
177,2 161,1 145,1 129,2 113,1 97,13 193,1 177,2 161,1 145,1 129,2 113,1 97,14 193,1 177,2 161,1 145,2
129,1 113,2 97,14 193,1 177,2 161,1 145,2 129,1 113,2 97,15 193,1 177,2 161,1 145,2 129,1 113,2 97,16
193,1 177,2 161,1 145,2 129,1 113,2 97,17 129,1 145,1 129,1 145,1 129,2 145,2 129,2 161,1 145,2 129,1
113,1 161,1 145,2 129,1 113,2 177,1 161,1 145,1 129,1 113,2 97,1 177,1 161,1 145,1 129,2 113,1 97,2 193,1
161,2 145,1 129,1 113,1 97,3 193,1 161,2 145,1 129,1 113,2 97,3 193,1 161,2 145,1 129,1 113,2 97,4 209,1
177,1 161,1 145,1 129,2 113,1 97,5 209,1 177,1 161,1 145,1 129,2 113,1 97,6 209,1 177,1 161,1 145,2 129,1
113,2 97,6 209,1 177,1 161,1 145,2 129,1 113,2 97,7 209,1 177,2 161,1 145,1 129,1 113,2 97,8 209,1 177,2
161,1 145,1 129,2 113,1 97,9 209,1 177,2 161,1 145,1 129,2 113,1 97,10 209,1 177,2 161,1 145,1 129,2
113,1 97,11 209,1 177,2 161,1 145,1 129,2 113,1 97,12 193,1 177,2 161,1 145,2 129,1 113,2 97,12 209,1
177,2 161,1 145,2 129,1 113,2 97,13 193,1 177,2 161,1 145,2 129,1 113,2 97,14 193,1 177,2 161,1 145,2
129,1 113,2 97,15 193,1 177,2 161,1 145,2 129,1 113,2 97,16 193,1 177,2 161,1 145,2 129,1 113,2 97,17
145,2 129,1 145,2 129,1 161,1 145,2 129,1 161,1 145,2 129,1 113,1 177,1 161,1 145,1 129,1 113,2 177,1
161,1 145,1 129,2 113,1 97,1 193,1 161,2 145,1 129,1 113,1 97,2 193,1 161,2 145,1 129,1 113,2 97,2 193,1
177,1 161,1 145,1 129,1 113,2 97,3 209,1 177,1 161,1 145,1 129,2 113,1 97,4 209,1 177,1 161,1 145,1 129,2
113,1 97,5 209,1 177,1 161,1 145,2 129,1 113,2 97,5 209,1 177,1 161,2 145,1 129,1 113,2 97,6 209,1 177,2
161,1 145,1 129,1 113,2 97,7 209,1 177,2 161,1 145,1 129,2 113,1 97,8 209,1 177,2 161,1 145,1 129,2 113,1
97,9 209,1 177,2 161,1 145,1 129,2 113,1 97,10 209,1 177,2 161,1 145,2 129,1 113,2 97,10 209,1 177,2
161,1 145,2 129,1 113,2 97,11 209,1 177,2 161,1 145,2 129,1 113,2 97,12 193,1 177,2 161,1 145,2 129,1
113,2 97,13 193,1 177,2 161,1 145,2 129,2 113,1 97,14 193,1 177,2 161,1 145,2 129,2 113,1 97,15 193,1
177,2 161,1 145,2 129,2 113,1 97,16 145,3 161,1 145,2 161,1 145,2 129,1 177,1 161,1 145,1 129,1 113,1
177,1 161,1 145,1 129,2 113,1 177,1 161,2 145,1 129,1 113,2 193,1 161,2 145,1 129,1 113,2 97,1 193,1
161,2 145,1 129,1 113,2 97,2 209,1 177,1 161,1 145,1 129,2 113,1 97,3 209,1 177,1 161,1 145,1 129,2 113,1
97,4 209,1 177,1 161,1 145,2 129,1 113,2 97,4 209,1 177,1 161,2 145,1 129,1 113,2 97,5 209,1 177,2 161,1
145,1 129,2 113,1 97,6 209,1 177,2 161,1 145,1 129,2 113,1 97,7 209,1 177,2 161,1 145,1 129,2 113,1 97,8
209,1 177,2 161,1 145,1 129,2 113,2 97,8 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,9 209,1 177,2 161,1
145,2 129,1 113,2 97,10 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,11 193,1 177,2 161,1 145,2 129,1
113,2 97,12 209,1 193,1 177,1 161,1 145,2 129,2 113,1 97,13 193,1 177,2 161,1 145,2 129,2 113,1 97,14
193,1 177,2 161,2 145,1 129,2 113,1 97,15 145,1 161,1 145,1 161,1 145,2 177,1 161,1 145,1 129,1 177,1
161,1 145,1 129,2 193,1 161,2 145,1 129,1 113,1 193,1 161,2 145,1 129,1 113,2 193,1 177,1 161,1 145,1
129,2 113,1 97,1 209,1 177,1 161,1 145,1 129,2 113,1 97,2 209,1 177,1 161,1 145,2 129,1 113,2 97,2 209,1
177,1 161,1 145,2 129,1 113,2 97,3 209,1 177,2 161,1 145,1 129,1 113,2 97,4 209,1 177,2 161,1 145,1 129,2
113,1 97,5 209,1 177,2 161,1 145,1 129,2 113,1 97,6 209,1 193,1 177,1 161,1 145,1 129,2 113,2 97,6 209,1
193,1 177,1 161,1 145,2 129,1 113,2 97,7 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,8 209,1 193,1 177,1
161,1 145,2 129,1 113,2 97,9 209,1 193,1 177,1 161,1 145,2 129,2 113,1 97,10 209,1 193,1 177,1 161,1
145,2 129,2 113,1 97,11 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,12 193,2 177,1 161,2 145,1 129,2
113,1 97,13 193,2 177,1 161,2 145,1 129,2 113,2 97,13 193,2 177,1 161,2 145,1 129,2 113,2 97,14 161,2
145,1 177,1 161,1 145,1 177,1 161,1 145,1 129,1 177,1 161,2 145,1 129,1 193,1 161,2 145,1 129,1 113,1
193,1 177,1 161,1 145,1 129,2 113,1 209,1 177,1 161,1 145,1 129,2 113,1 97,1 209,1 177,1 161,1 145,2
129,1 113,2 97,1 209,1 177,1 161,1 145,2 129,1 113,2 97,2 209,1 177,2 161,1 145,1 129,1 113,2 97,3 209,1
177,2 161,1 145,1 129,2 113,1 97,4 209,1 177,2 161,1 145,1 129,2 113,1 97,5 209,1 193,1 177,1 161,1 145,1
129,2 113,2 97,5 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,6 209,1 193,1 177,1 161,1 145,2 129,1 113,2
97,7 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,8 209,1 193,1 177,1 161,1 145,2 129,2 113,1 97,9 209,1
193,1 177,1 161,2 145,1 129,2 113,1 97,10 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,11 209,1 193,1
177,1 161,2 145,1 129,2 113,2 97,11 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,12 193,2 177,1 161,2
145,1 129,2 113,2 97,13 161,1 177,1 161,1 177,1 161,1 145,1 177,1 161,2 145,1 193,1 161,2 145,1 129,1
193,1 177,1 161,1 145,1 129,2 209,1 177,1 161,1 145,1 129,2 113,1 209,1 177,1 161,1 145,2 129,1 113,2
209,1 177,2 161,1 145,1 129,1 113,2 97,1 209,1 177,2 161,1 145,1 129,2 113,1 97,2 209,1 177,2 161,1 145,1
129,2 113,1 97,3 209,1 177,2 161,1 145,1 129,2 113,2 97,3 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,4
209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,5 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,6 209,1 193,1
177,1 161,1 145,2 129,2 113,1 97,7 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,8 209,1 193,1 177,1 161,2
145,1 129,2 113,1 97,9 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,9 209,1 193,1 177,1 161,2 145,1 129,2
113,2 97,10 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,11 193,2 177,1 161,2 145,2 129,1 113,2 97,12
193,2 177,1 161,2 145,2 129,1 113,2 97,13 177,2 161,1 177,1 161,2 193,1 161,2 145,1 193,1 177,1 161,1
145,1 129,1 209,1 177,1 161,1 145,1 129,2 209,1 177,1 161,1 145,2 129,1 113,1 209,1 177,2 161,1 145,1
129,1 113,2 209,1 177,2 161,1 145,1 129,2 113,1 97,1 209,1 177,2 161,1 145,1 129,2 113,1 97,2 209,1 177,2
161,1 145,1 129,2 113,2 97,2 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,3 209,1 193,1 177,1 161,1 145,2
129,1 113,2 97,4 209,1 193,1 177,1 161,1 145,2 129,2 113,1 97,5 209,1 193,1 177,1 161,1 145,2 129,2 113,1
97,6 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,7 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,7 209,1
193,1 177,1 161,2 145,1 129,2 113,2 97,8 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,9 209,1 193,1 177,1
161,2 145,2 129,1 113,2 97,10 209,1 193,1 177,1 161,2 145,2 129,1 113,2 97,11 209,1 193,1 177,1 161,2
145,2 129,1 113,2 97,12 177,2 161,1 193,1 161,2 193,1 177,1 161,1 145,1 209,1 177,1 161,1 145,2 209,1
177,1 161,1 145,2 129,1 209,1 177,2 161,1 145,1 129,1 113,1 209,1 177,2 161,1 145,1 129,2 113,1 209,1
177,2 161,1 145,1 129,2 113,2 209,1 193,1 177,1 161,1 145,1 129,2 113,2 97,1 209,1 193,1 177,1 161,1
145,2 129,1 113,2 97,2 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,3 209,1 193,1 177,1 161,1 145,2 129,2
113,1 97,4 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,5 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,5
209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,6 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,7 209,1 193,1
177,1 161,2 145,2 129,1 113,2 97,8 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,9 209,1 193,1 177,2 161,1
145,2 129,1 113,2 97,10 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,11 177,1 193,1 161,1 193,1 177,1
161,1 209,1 177,1 161,1 145,1 209,1 177,1 161,1 145,2 209,1 177,2 161,1 145,1 129,1 209,1 177,2 161,1
145,1 129,2 209,1 177,2 161,1 145,1 129,2 113,1 209,1 193,1 177,1 161,1 145,1 129,2 113,2 209,1 193,1
177,1 161,1 145,2 129,1 113,2 97,1 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,2 209,1 193,1 177,1 161,1
145,2 129,2 113,1 97,3 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,3 209,1 193,1 177,1 161,2 145,1 129,2
113,2 97,4 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,5 209,1 193,1 177,1 161,2 145,2 129,1 113,2 97,6
209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,7 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,8 209,1 193,1
177,2 161,1 145,2 129,2 113,1 97,9 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,10 209,1 193,1 177,2
161,1 145,2 129,2 113,1 97,11 193,2 177,1 209,1 177,1 161,1 209,1 177,1 161,2 209,1 177,2 161,1 145,1
209,1 177,2 161,1 145,1 129,1 209,1 177,2 161,1 145,1 129,2 209,1 193,1 177,1 161,1 145,2 129,1 113,1
209,1 193,1 177,1 161,1 145,2 129,1 113,2 209,1 193,1 177,1 161,1 145,2 129,2 113,1 97,1 209,1 193,1
177,1 161,2 145,1 129,2 113,2 97,1 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,2 209,1 193,1 177,1 161,2
145,1 129,2 113,2 97,3 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,4 209,1 193,1 177,2 161,1 145,2 129,1
113,2 97,5 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,6 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,7
209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,8 209,1 193,1 177,2 161,1 145,2 129,2 113,2 97,8 209,1 193,1
177,2 161,1 145,2 129,2 113,2 97,9 193,1 209,1 177,1 209,1 177,2 209,1 177,2 161,1 209,1 177,2 161,1
145,1 209,1 177,2 161,1 145,1 129,1 209,1 193,1 177,1 161,1 145,2 129,1 209,1 193,1 177,1 161,1 145,2
129,1 113,1 209,1 193,1 177,1 161,1 145,2 129,2 113,1 209,1 193,1 177,1 161,2 145,1 129,2 113,2 209,1
193,1 177,1 161,2 145,1 129,2 113,2 97,1 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,2 209,1 193,1 177,2
161,1 145,2 129,1 113,2 97,3 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,4 209,1 193,1 177,2 161,1 145,2
129,2 113,1 97,5 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,6 209,1 193,1 177,2 161,1 145,2 129,2 113,2
97,6 209,1 193,1 177,2 161,1 145,2 129,2 113,2 97,7 209,1 193,1 177,2 161,1 145,2 129,2 113,2 97,8 209,2
177,1 209,1 177,2 209,1 177,2 161,1 209,1 177,2 161,1 145,1 209,1 193,1 177,1 161,1 145,2 209,1 193,1
177,1 161,1 145,2 129,1 209,1 193,1 177,1 161,2 145,1 129,2 209,1 193,1 177,1 161,2 145,1 129,2 113,1
209,1 193,1 177,1 161,2 145,1 129,2 113,2 209,1 193,1 177,2 161,1 145,1 129,2 113,2 97,1 209,1 193,1
177,2 161,1 145,2 129,1 113,2 97,2 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,3 209,1 193,1 177,2 161,1
145,2 129,2 113,1 97,4 209,1 193,1 177,2 161,1 145,2 129,2 113,2 97,4 209,1 193,1 177,2 161,1 145,2 129,2
113,2 97,5 209,1 193,1 177,2 161,1 145,2 129,2 113,2 97,6 209,1 193,1 177,2 161,1 145,2 129,2 113,2 97,7
209,1 193,1 177,2 161,2 145,1 129,2 113,2 97,8 209,2 177,1 209,1 177,2 209,1 177,2 161,1 209,1 193,1
177,1 161,1 145,1 209,1 193,1 177,1 161,1 145,2 209,1 193,1 177,1 161,2 145,1 129,1 209,1 193,1 177,1
161,2 145,1 129,2 209,1 193,1 177,1 161,2 145,1 129,2 113,1 209,1 193,1 177,2 161,1 145,2 129,1 113,2
209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,1 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,2 209,1 193,1
177,2 161,1 145,2 129,2 113,2 97,2 209,1 193,1 177,2 161,1 145,2 129,2 113,2 97,3 209,1 193,1 177,2 161,1
145,2 129,2 113,2 97,4 209,1 193,1 177,2 161,1 145,2 129,2 113,2 97,5 209,1 193,1 177,2 161,2 145,1 129,2
113,2 97,6 209,1 193,1 177,2 161,2 145,1 129,2 113,2 97,7 209,2 177,1 209,1 193,1 177,1 209,1 193,1 177,1
161,1 209,1 193,1 177,1 161,1 145,1 209,1 193,1 177,1 161,2 145,1 209,1 193,1 177,1 161,2 145,1 129,1
209,1 193,1 177,1 161,2 145,1 129,2 209,1 193,1 177,2 161,1 145,2 129,1 113,1 209,1 193,1 177,2 161,1
145,2 129,2 113,1 209,1 193,1 177,2 161,1 145,2 129,2 113,2 209,1 193,1 177,2 161,1 145,2 129,2 113,2
97,1 209,1 193,2 177,1 161,1 145,2 129,2 113,2 97,2 209,1 193,1 177,2 161,1 145,2 129,2 113,2 97,3 209,1
193,2 177,1 161,2 145,1 129,2 113,2 97,4 209,1 193,1 177,2 161,2 145,1 129,2 113,2 97,5 209,1 193,2 177,1
161,2 145,2 129,1 113,2 97,6 209,1 193,1 177,2 161,2 145,2 129,1 113,2 97,7 209,2 193,1 209,1 193,1 177,1
209,1 193,1 177,1 161,1 209,1 193,1 177,1 161,2 209,1 193,1 177,1 161,2 145,1 209,1 193,1 177,2 161,1
145,2 209,1 193,1 177,2 161,1 145,2 129,1 209,1 193,1 177,2 161,1 145,2 129,2 209,1 193,2 177,1 161,1
145,2 129,2 113,1 209,1 193,2 177,1 161,1 145,2 129,2 113,2 209,1 193,2 177,1 161,1 145,2 129,2 113,2
97,1 209,1 193,2 177,1 161,1 145,2 129,2 113,2 97,2 209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,3 209,1
193,2 177,1 161,2 145,1 129,2 113,2 97,4 209,1 193,2 177,1 161,2 145,2 129,2 113,1 97,5 209,1 193,1 177,2
161,2 145,2 129,2 113,1 97,6 209,2 193,1 209,1 193,1 177,1 209,1 193,1 177,1 161,1 209,1 193,1 177,1
161,2 209,1 193,1 177,2 161,1 145,1 209,1 193,1 177,2 161,1 145,2 209,1 193,1 177,2 161,1 145,2 129,1
209,1 193,2 177,1 161,1 145,2 129,2 209,1 193,2 177,1 161,1 145,2 129,2 113,1 209,1 193,2 177,1 161,1
145,2 129,2 113,2 209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,1 209,1 193,2 177,1 161,2 145,1 129,2
113,2 97,2 209,1 193,2 177,1 161,2 145,2 129,1 113,2 97,3 209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,3
209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,4 225,1 209,1 193,1 209,1 193,1 177,1 209,1 193,1 177,2
209,1 193,1 177,2 161,1 209,1 193,2 177,1 161,1 145,1 209,1 193,2 177,1 161,1 145,2 209,1 193,2 177,1
161,1 145,2 129,1 209,1 193,2 177,1 161,1 145,2 129,2 209,1 193,2 177,1 161,2 145,1 129,2 113,1 209,1
193,2 177,1 161,2 145,1 129,2 113,2 209,1 193,2 177,1 161,2 145,2 129,1 113,2 97,1 209,1 193,2 177,1
161,2 145,2 129,2 113,2 97,1 209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,2 209,1 193,2 177,1 161,2 145,2
129,2 113,2 97,3 209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,4 225,2 193,1 209,1 193,2 209,1 193,2 177,1
209,1 193,2 177,1 161,1 209,1 193,2 177,1 161,1 145,1 209,1 193,2 177,1 161,1 145,2 209,1 193,2 177,1
161,2 145,1 129,1 209,1 193,2 177,1 161,2 145,1 129,2 209,1 193,2 177,1 161,2 145,2 129,2 209,1 193,2
177,1 161,2 145,2 129,2 113,1 209,1 193,2 177,1 161,2 145,2 129,2 113,2 209,1 193,2 177,1 161,2 145,2
129,2 113,2 97,1 209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,2 209,1 193,2 177,1 161,2 145,2 129,2 113,2
97,3 481,1 321,1 481,1 113,1 289,1 481,1 129,1 225,1 273,1 257,1 145,1 209,1 225,1 177,1 33,1 145,1 193,2
177,1 97,1 17,1 145,1 177,1 193,1 161,1 113,1 17,2 145,1 177,2 161,1 129,1 65,1 17,1 1,1 145,1 177,2
161,1 129,1 81,1 17,2 1,1 145,1 161,2 145,1 129,1 97,1 33,1 17,1 1,2 145,1 161,2 145,1 129,1 97,1 65,1
17,1 1,3 145,1 161,2 145,1 129,1 97,1 65,1 17,2 1,3 145,1 161,2 145,1 129,1 113,1 81,1 33,1 17,1 1,4
145,1 161,1 145,2 129,1 113,1 81,1 49,1 17,2 1,4 145,4 129,1 113,1 81,1 65,1 17,2 1,5 145,3 129,2 113,1
97,1 65,1 33,1 17,1 1,6 145,3 129,2 113,1 97,1 65,1 49,1 17,1 1,7 145,3 129,1 113,2 97,1 65,1 49,1 17,2
1,7 145,3 129,1 113,2 97,1 81,1 49,1 33,1 17,1 1,8 129,1 145,1 129,2 113,2 97,1 81,1 49,1 33,1 17,1 1,9
241,1 225,1 193,1 225,1 193,2 209,1 193,2 177,1 209,1 193,2 177,1 161,1 209,1 193,2 177,1 161,2 209,1
193,2 177,1 161,2 145,1 209,1 193,2 177,1 161,2 145,2 209,1 193,2 177,1 161,2 145,2 129,1 209,1 193,2
177,1 161,2 145,2 129,2 209,1 193,2 177,1 161,2 145,2 129,2 113,1 209,1 193,2 177,1 161,2 145,2 129,2
113,2 209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,1 209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,2 209,1
193,2 177,1 161,2 145,2 129,2 113,2 97,3 481,1 401,1 481,1 177,1 385,1 481,1 177,1 289,1 385,1 369,1
177,1 241,1 273,1 257,1 241,1 177,1 225,1 241,1 225,1 193,1 113,1 177,1 209,3 177,1 129,1 17,1 177,1
193,1 209,1 193,1 177,1 129,1 49,1 17,1 161,1 193,2 177,1 161,1 129,1 81,1 17,1 1,1 161,1 193,2 177,1
161,1 129,1 97,1 33,1 17,1 1,1 161,1 177,2 161,2 129,1 97,1 49,1 17,1 1,2 161,1 177,2 161,1 145,1 129,1
113,1 65,1 17,2 1,2 161,1 177,2 161,1 145,1 129,1 113,1 81,1 33,1 17,1 1,3 161,4 145,1 129,1 113,1 81,1
49,1 17,1 1,4 161,3 145,2 129,1 113,1 81,1 49,1 17,2 1,4 161,3 145,2 129,1 113,1 81,1 65,1 33,1 17,1 1,5
145,1 161,2 145,1 129,2 113,1 97,1 65,1 33,1 17,1 1,6 145,1 161,1 145,2 129,2 113,1 97,1 65,1 49,1 17,2
1,6 145,4 129,1 113,2 97,1 65,1 49,1 17,2 1,7 145,4 129,1 113,2 97,1 81,1 49,1 33,1 17,1 1,8 241,1 225,1
193,1 225,1 193,2 225,1 193,2 177,1 209,1 193,2 177,1 161,1 209,1 193,2 177,1 161,2 209,1 193,2 177,1
161,2 145,1 209,1 193,2 177,1 161,2 145,2 209,1 193,2 177,1 161,2 145,2 129,1 209,1 193,2 177,1 161,2
145,2 129,2 209,1 193,2 177,2 161,1 145,2 129,2 113,1 209,1 193,2 177,2 161,1 145,2 129,2 113,2 209,1
193,2 177,2 161,1 145,2 129,2 113,2 97,1 209,1 193,2 177,2 161,1 145,2 129,2 113,2 97,2 481,1 433,1 481,1
225,1 417,1 481,1 209,1 353,1 417,2 209,1 273,1 337,2 321,1 193,1 241,1 273,1 257,2 241,1 193,1 225,1
241,2 225,1 209,1 145,1 193,1 225,3 209,1 177,1 145,1 49,1 177,1 209,3 193,1 177,1 145,1 81,1 17,1 177,1
209,2 193,1 177,1 161,1 145,1 97,1 17,2 177,1 193,3 177,1 161,1 129,1 97,1 49,1 17,1 1,1 177,1 193,2
177,2 161,1 129,1 113,1 65,1 17,1 1,2 177,4 161,1 145,1 129,1 113,1 65,1 17,2 1,2 177,4 161,1 145,1 129,1
113,1 81,1 33,1 17,1 1,3 161,1 177,2 161,2 145,1 129,1 113,1 81,1 49,1 17,1 1,4 161,1 177,2 161,1 145,2
129,1 113,1 81,1 49,1 17,2 1,4 161,4 145,2 129,1 113,1 81,1 65,1 33,1 17,1 1,5 161,4 145,1 129,2 113,1
97,1 65,1 33,1 17,1 1,6 161,3 145,2 129,2 113,1 97,1 65,1 49,1 17,2 1,6 161,3 145,2 129,1 113,2 97,1 65,1
49,1 17,2 1,7 145,1 161,1 145,2 129,2 113,2 97,1 65,1 49,1 33,1 17,1 1,8 481,1 337,1 225,1 289,1 225,1
209,1 273,1 225,1 209,1 193,1 257,1 225,1 209,1 193,1 177,1 241,1 209,2 193,1 177,1 161,1 241,1 209,2
193,1 177,1 161,2 241,1 209,2 193,1 177,1 161,2 145,1 225,1 209,2 193,1 177,1 161,2 145,2 225,1 209,2
193,1 177,1 161,2 145,2 129,1 225,1 209,2 193,1 177,1 161,2 145,2 129,2 225,1 209,2 193,1 177,1 161,2
145,2 129,2 113,1 225,1 209,1 193,2 177,1 161,2 145,2 129,2 113,2 225,1 209,1 193,2 177,1 161,2 145,2
129,2 113,2 97,1 1,340 -1,1 1,18 -1,1 1,17 -1,1 1,16 -1,1 1,15 -1,1 1,14 -1,1 1,13 -1,1 1,12 -1,1 1,11
-1,1 1,89 113,5 129,1 113,2 129,2 113,2 129,3 113,2 129,4 113,2 129,5 113,2 129,223 -129,1 129,22 -129,1
129,22 -129,1 129,21 -129,1 129,20 -145,1 129,19 -145,1 129,17 -161,1 129,16 -161,1 129,15 -177,1 129,14
-161,1 129,13 -177,1 129,12 177,1 129,11 177,1 129,10 161,1 129,10 145,1 129,76 113,8 129,2 113,2 129,3
113,2 129,4 113,2 129,5 113,2 129,6 113,2 129,7 113,2 129,8 113,1 129,115 -129,1 129,18 -129,1 129,19
-129,1 129,20 -129,1 129,21 -129,1 129,22 -129,1 129,23 -145,1 129,22 -145,1 145,1 129,19 -161,1 145,1
129,18 -161,1 145,1 129,17 -177,1 145,1 129,16 -177,1 129,16 -177,1 129,15 -177,1 129,14 -177,1 129,13
177,1 129,12 177,1 129,11 177,1 129,10 161,1 129,9 161,1 129,9 145,1 129,60 113,2 97,1 113,1 97,1 113,2
97,1 113,1 129,1 113,2 129,3 113,2 129,4 113,2 129,5 113,2 129,6 113,2 129,7 113,2 129,8 113,2 129,9
113,2 129,10 113,2 129,11 113,2 129,12 -129,1 129,14 -129,1 129,15 -129,1 129,16 -129,1 129,17 -129,2
129,17 -129,1 145,1 129,18 -129,1 145,1 129,19 -145,1 145,1 129,20 -145,1 145,1 129,21 -145,1 145,1
129,22 -161,1 145,1 129,21 -161,1 145,1 129,20 -161,1 145,1 129,19 -161,1 145,1 129,18 -177,1 145,1
129,16 -177,1 145,1 129,15 -177,1 145,1 129,14 177,1 145,1 129,13 177,1 145,1 129,12 177,1 129,12 177,1
129,12 177,1 129,11 177,1 129,10 161,1 129,9 161,1 129,8 145,1 129,8 145,1 129,45 97,5 113,1 97,2 113,1
129,1 97,2 113,1 129,2 97,2 129,4 97,2 129,5 97,2 129,6 97,1 -129,1 129,7 97,1 -129,1 129,8 -129,2 129,9
-129,2 129,10 -129,2 129,11 -129,2 129,12 -129,2 129,13 -129,2 129,14 -129,2 129,15 -129,1 -145,1 129,16
-129,1 -145,1 129,17 -129,1 -145,1 129,18 -145,2 129,19 -145,2 129,20 -161,2 129,21 -161,1 161,1 129,22
-161,1 161,1 129,22 -161,1 161,1 129,21 -177,1 161,1 129,19 -177,1 161,1 129,18 -177,1 161,1 129,17
-177,1 161,1 129,16 -177,1 161,1 129,15 177,1 145,1 129,14 177,1 145,1 129,13 177,1 145,1 129,12 177,1
145,1 129,11 177,1 145,1 129,10 177,1 129,10 161,1 129,10 161,1 129,9 145,1 129,8 145,1 129,7 145,1
129,40 97,2 81,1 97,1 81,1 113,1 97,1 -129,1 113,1 129,1 97,1 -129,1 113,1 129,2 97,1 -129,1 113,1 129,3
-129,2 113,1 129,4 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,2 129,11 -129,2
129,12 -129,2 129,13 -129,1 -145,1 129,14 -129,1 -145,1 129,15 -129,1 -145,1 129,16 -145,2 129,17 -145,1
-161,1 129,18 -145,1 -161,1 129,19 -161,2 129,20 -161,2 129,21 -161,1 161,1 129,22 -161,1 161,1 129,22
-161,1 161,1 129,21 -177,1 161,1 129,20 -177,1 161,1 129,19 -177,1 161,1 129,18 193,1 161,1 129,16 177,1
161,1 129,15 177,1 161,1 129,14 177,1 161,1 129,13 177,1 145,1 129,13 177,1 145,1 129,12 177,1 145,1
129,11 177,1 145,1 129,10 161,1 129,10 161,1 129,9 161,1 129,9 145,1 129,8 145,1 129,7 145,1 129,31 97,2
-129,1 81,1 -129,1 113,1 81,1 -113,1 113,1 129,1 -129,1 -113,1 113,1 129,2 -129,2 113,1 129,3 -129,2
113,1 129,4 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,2 129,11 -129,2 129,12
-129,1 -145,1 129,13 -129,1 -145,1 129,14 -129,1 -145,1 129,15 -129,1 -145,1 129,16 -145,2 129,17 -145,2
129,18 -145,1 -161,1 129,19 -145,1 161,1 129,20 -161,1 161,1 129,21 -161,1 161,1 129,22 -161,1 161,1
129,23 -161,1 161,1 129,22 -161,1 161,1 129,20 177,1 161,1 129,19 177,1 161,1 129,18 177,1 161,1 129,17
177,1 161,1 129,16 177,1 161,1 129,15 177,1 145,1 129,14 177,1 145,1 129,13 177,1 145,1 129,12 177,1
145,1 129,11 161,1 145,1 129,10 161,1 145,1 129,10 161,1 129,10 161,1 129,9 145,1 129,8 145,1 129,8 145,1
129,27 81,2 -129,3 97,1 -129,1 -113,1 113,1 129,1 -129,1 -113,1 113,1 129,2 -129,1 -113,1 113,1 129,3
-129,2 113,1 129,4 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,2 129,11 -129,1
-145,1 129,12 -129,1 -145,1 129,13 -129,1 -145,1 129,14 -129,1 -145,1 129,15 -129,1 -145,1 129,16 -145,2
129,17 -145,2 129,18 -145,1 161,1 129,19 -145,1 161,1 129,20 -161,1 161,1 129,21 -161,1 161,1 129,22
-161,1 161,1 129,23 177,1 161,1 129,22 177,1 161,1 129,21 177,1 161,1 129,20 177,1 161,1 129,19 177,1
161,1 129,17 177,1 161,1 129,16 177,1 145,1 129,15 177,1 145,1 129,14 161,1 145,1 129,13 161,1 145,1
129,12 161,1 145,1 129,12 161,1 145,1 129,11 161,1 145,1 129,10 161,1 129,10 145,1 129,9 145,1 129,9
145,1 129,8 145,1 129,22 -129,5 97,1 -129,1 -113,1 97,1 129,1 -129,1 -113,1 113,1 129,2 -129,1 -113,1
113,1 129,3 -129,1 -113,1 113,1 129,4 -129,2 113,1 129,5 -129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2
129,10 -129,1 -145,1 129,11 -129,1 -145,1 129,12 -129,1 -145,1 129,13 -129,1 -145,1 129,14 -129,1 -145,1
129,15 -129,1 -145,1 129,16 -145,2 129,17 -145,1 161,1 129,18 -145,1 161,1 129,19 -145,1 161,1 129,20
-145,1 161,1 129,21 161,2 129,22 161,2 129,23 161,2 129,23 161,2 129,21 161,2 129,20 161,2 129,19 161,2
129,18 161,1 145,1 129,17 161,1 145,1 129,16 161,1 145,1 129,15 161,1 145,1 129,14 161,1 145,1 129,13
161,1 145,1 129,12 161,1 145,1 129,11 161,1 145,1 129,10 161,1 129,11 145,1 129,10 145,1 129,9 145,1
129,8 145,1 129,16 -129,7 -113,1 -129,1 129,1 -129,1 -113,1 -129,1 129,2 -129,1 -113,1 113,1 129,3 -129,2
113,1 129,4 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,1 -145,1 129,11 -129,1
-145,1 129,12 -129,1 -145,1 129,13 -129,1 -145,1 129,14 -129,1 -145,1 129,15 -129,1 -145,1 129,16 -145,1
161,1 129,17 -145,1 145,1 129,18 -145,1 145,1 129,19 161,1 145,1 129,20 161,1 145,1 129,21 161,1 145,1
129,22 161,1 145,1 129,23 161,1 145,1 129,23 161,1 145,1 129,22 161,1 145,1 129,21 161,1 145,1 129,19
161,1 145,1 129,18 161,1 145,1 129,17 161,1 145,1 129,16 161,1 145,1 129,15 161,1 145,1 129,14 161,1
145,1 129,13 161,1 145,1 129,12 161,1 145,1 129,12 161,1 145,1 129,11 161,1 129,11 145,1 129,10 145,1
129,10 145,1 129,9 145,1 129,8 -129,7 -113,1 -129,1 129,1 -129,1 -113,1 -129,1 129,2 -129,3 129,3 -129,2
113,1 129,4 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,2 129,11 -129,1 -145,1
129,12 -129,1 -145,1 129,13 -129,1 -145,1 129,14 -129,1 161,1 129,15 -129,1 145,1 129,16 -145,1 145,1
129,17 161,1 145,1 129,18 161,1 145,1 129,19 161,1 145,1 129,20 161,1 145,1 129,21 161,1 145,1 129,22
161,1 145,1 129,23 161,1 145,1 129,23 161,1 145,1 129,22 161,1 145,1 129,21 161,1 145,1 129,20 161,1
145,1 129,19 161,1 145,1 129,18 161,1 145,1 129,17 161,1 145,1 129,16 161,1 145,1 129,15 161,1 145,1
129,14 161,1 145,1 129,13 161,1 145,1 129,12 161,1 145,1 129,11 145,1 129,11 145,1 129,11 145,1 129,10
145,1 129,9 -129,7 -113,1 -129,1 129,1 -129,3 129,2 -129,3 129,3 -129,3 129,4 -129,2 129,6 -129,2 129,7
-129,2 129,8 -129,2 129,9 -129,2 129,10 -129,2 129,11 -129,2 129,12 -129,1 -145,1 129,13 -129,1 145,1
129,14 -129,1 145,1 129,15 161,1 145,1 129,16 161,1 145,1 129,17 161,1 145,1 129,18 161,1 145,1 129,19
161,1 145,1 129,20 161,1 145,1 129,21 161,1 145,1 129,22 161,1 145,1 129,23 161,1 145,1 129,24 161,1
145,1 129,23 161,1 145,1 129,21 161,1 145,1 129,20 161,1 145,1 129,19 161,1 145,1 129,18 161,1 145,1
129,17 161,1 145,1 129,16 161,1 145,1 129,15 161,1 145,1 129,14 161,1 145,1 129,13 161,1 145,1 129,12
145,1 129,13 145,1 129,12 145,1 129,11 145,1 129,10 -129,9 129,1 -129,3 129,2 -129,3 129,3 -129,3 129,4
-129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,2 129,11 -129,2 129,12 -129,1
145,1 129,13 -129,1 145,1 129,14 161,1 145,1 129,15 161,1 145,1 129,16 161,1 145,1 129,17 145,2 129,18
145,2 129,19 145,2 129,20 161,1 145,1 129,21 145,2 129,22 161,1 145,1 129,23 161,1 145,1 129,24 161,1
145,1 129,23 161,1 145,1 129,22 161,1 145,1 129,21 161,1 145,1 129,20 161,1 145,1 129,18 161,1 145,1
129,17 161,1 145,1 129,16 161,1 145,1 129,15 161,1 145,1 129,14 145,2 129,14 145,2 129,13 145,1 129,13
145,1 129,12 145,1 129,11 -129,9 129,1 -129,3 129,2 -129,3 129,3 -129,3 129,4 -129,2 129,6 -129,2 129,7
-129,2 129,8 -129,2 129,9 -129,2 129,10 -129,2 129,11 -129,1 161,1 129,12 -129,1 145,1 129,13 161,1 145,1
129,14 161,1 145,1 129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2 129,21
145,2 129,22 145,2 129,23 145,2 129,24 161,1 145,1 129,23 161,1 145,1 129,22 161,1 145,1 129,21 161,1
145,1 129,20 161,1 145,1 129,19 161,1 145,1 129,18 161,1 145,1 129,17 161,1 145,1 129,16 161,1 145,1
129,15 145,2 129,14 145,2 129,13 145,1 129,13 145,1 129,13 -129,9 129,1 -129,3 129,2 -129,3 129,3 -129,3
129,4 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,2 129,11 -129,1 145,1 129,12
161,1 145,1 129,13 145,2 129,14 145,2 129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2
129,20 145,2 129,21 145,2 129,22 145,2 129,23 145,2 129,24 145,2 129,24 145,2 129,23 161,1 145,1 129,22
161,1 145,1 129,20 161,1 145,1 129,19 145,2 129,18 145,2 129,17 145,2 129,16 145,2 129,15 145,2 129,14
145,2 129,14 145,1 129,14 145,1 129,13 -129,9 129,1 -129,3 129,2 -129,3 129,3 -129,3 129,4 -129,2 129,6
-129,2 129,7 -129,2 129,8 -129,2 129,9 -129,2 129,10 -129,1 145,1 129,11 161,1 145,1 129,12 161,1 145,1
129,13 145,2 129,14 145,2 129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2
129,21 145,2 129,22 145,2 129,23 145,2 129,24 145,2 129,24 145,2 129,23 145,2 129,22 145,2 129,21 145,2
129,20 145,2 129,19 145,2 129,18 145,2 129,17 145,2 129,16 145,2 129,15 145,2 129,14 145,1 129,14 -129,7
-145,1 -129,1 129,1 -129,3 129,2 -129,3 129,3 -129,3 129,4 -129,2 129,6 -129,2 129,7 -129,2 129,8 -129,2
129,9 -129,1 161,1 129,10 161,1 145,1 129,11 161,1 145,1 129,12 145,2 129,13 145,2 129,14 145,2 129,15
145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2 129,21 145,2 129,22 145,2 129,23
145,2 129,24 145,2 129,25 145,2 129,24 145,2 129,22 145,2 129,21 145,2 129,20 145,2 129,19 145,2 129,18
145,2 129,17 145,2 129,16 145,2 129,15 145,2 129,14 -129,7 -145,1 -129,1 129,1 -129,1 -145,1 -129,1 129,2
-129,1 -145,1 -129,1 129,3 -129,1 -145,1 -129,1 129,4 -129,2 145,1 129,5 -129,2 129,7 -129,2 129,8 -129,2
129,9 -129,1 161,1 129,10 161,1 145,1 129,11 161,1 145,1 129,12 145,2 129,13 145,2 129,14 145,2 129,15
145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2 129,21 145,2 129,22 145,2 129,23
145,2 129,24 145,2 129,25 145,2 129,24 145,2 129,23 145,2 129,22 145,2 129,21 145,2 129,20 145,2 129,19
145,2 129,18 145,2 129,17 145,2 129,16 -129,4 -145,1 -129,2 -145,1 -129,1 129,1 -129,1 -145,1 -129,1
129,2 -129,1 -145,1 -129,1 129,3 -129,1 -145,1 -129,1 129,4 -129,1 -145,1 145,1 129,5 -129,1 -145,1 129,7
-129,1 -145,1 129,8 -129,1 161,1 129,9 161,2 129,10 161,1 145,1 129,11 161,1 145,1 129,12 145,2 129,13
145,2 129,14 145,2 129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2 129,21
145,2 129,22 145,2 129,23 145,2 129,24 145,2 129,25 145,2 129,25 145,2 129,23 145,2 129,22 145,2 129,21
145,2 129,20 145,2 129,19 145,2 129,18 145,2 129,17 -129,4 -145,1 -129,2 -145,1 -129,1 129,1 -129,1
-145,1 -129,1 129,2 -129,1 -145,1 -129,1 129,3 -129,1 -145,1 -129,1 129,4 -129,1 -145,1 145,1 129,5
-129,1 -145,1 145,1 129,6 -129,1 -145,1 129,8 -129,1 161,1 129,9 161,2 129,10 161,1 145,1 129,11 161,1
145,1 129,12 145,2 129,13 145,2 129,14 145,2 129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19
145,2 129,20 145,2 129,21 145,2 129,22 145,2 129,23 145,2 129,24 145,2 129,25 145,2 129,25 145,2 129,24
145,2 129,23 145,2 129,22 145,2 129,21 145,2 129,19 145,2 129,18 145,2 129,18 -129,2 -145,1 -129,1 -145,1
-129,2 -145,1 -129,1 129,1 -129,1 -145,1 -129,1 129,2 -129,1 -145,1 -129,1 129,3 -129,1 -145,1 161,1
129,4 -129,1 -145,1 145,1 129,5 -129,1 -145,1 145,1 129,6 -129,1 -145,1 145,1 129,7 -129,1 161,1 129,9
161,2 129,10 161,1 145,1 129,11 161,1 145,1 129,12 145,2 129,13 145,2 129,14 145,2 129,15 145,2 129,16
145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2 129,21 145,2 129,22 145,2 129,23 145,2 129,24
145,2 129,25 145,2 129,26 145,2 129,24 145,2 129,23 145,2 129,22 145,2 129,21 145,2 129,20 145,2 129,19
-129,2 -145,1 -129,1 -145,1 -129,2 -161,1 -129,1 145,1 -129,1 -145,1 -129,1 129,2 -129,1 -145,1 -129,1
129,3 -129,1 -145,1 161,1 129,4 -129,1 -145,1 145,1 129,5 -129,1 -145,1 145,1 129,6 -129,1 177,1 145,1
129,7 -129,1 161,1 145,1 129,8 161,2 129,10 161,1 145,1 129,11 161,1 145,1 129,12 161,1 145,1 129,13
145,2 129,14 145,2 129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2 129,19 145,2 129,20 145,2 129,21
145,2 129,22 145,2 129,23 145,2 129,24 145,2 129,25 145,2 129,26 145,2 129,25 145,2 129,24 145,2 129,23
145,2 129,22 145,2 129,20 -129,2 -145,1 -129,1 -161,1 -129,2 -161,1 -129,1 145,1 -129,1 -161,1 -129,1
145,1 129,1 -129,1 -145,1 -129,1 129,3 -129,1 -145,1 161,1 129,4 -129,1 -145,1 145,1 129,5 -129,1 -145,1
145,1 129,6 -129,1 177,1 145,1 129,7 177,1 161,1 145,1 129,8 161,2 145,1 129,9 161,2 145,1 129,10 161,1
145,1 129,12 161,1 145,1 129,13 145,2 129,14 145,2 129,15 145,2 129,16 145,2 129,17 145,2 129,18 145,2
129,19 145,2 129,20 145,2 129,21 145,2 129,22 145,2 129,23 145,2 129,24 145,2 129,25 145,2 129,26 161,1
145,1 129,25 161,1 145,1 129,24 161,1 145,1 129,23 145,2 129,22 145,2 129,21 -129,2 -145,1 -129,1 -161,1
-129,2 -161,1 -129,1 145,1 -129,1 -161,1 -129,1 145,1 129,1 -129,1 -161,1 -129,1 145,1 129,2 -129,1
-145,1 161,1 129,4 -129,1 -145,1 161,1 129,5 -145,2 145,1 129,6 -145,1 177,1 145,1 129,7 177,1 161,1
145,1 129,8 161,2 145,1 129,9 161,2 145,1 129,10 161,2 145,1 129,11 161,1 145,2 129,12 161,1 145,2 129,13
161,1 145,2 129,14 145,3 129,15 145,3 129,16 145,3 129,17 145,3 129,18 145,3 129,19 145,3 129,20 145,3
129,21 145,3 129,22 145,3 129,23 161,1 145,2 129,24 161,1 145,2 129,25 161,1 145,2 129,25 161,1 145,2
129,24 161,1 145,2 129,23 161,1 145,1 129,23 -129,2 -161,1 -145,1 -161,1 -129,1 -145,1 -161,1 -129,1
161,1 -145,1 -161,1 -129,1 145,1 129,1 -145,1 -161,1 -129,1 145,1 129,2 -145,2 161,1 145,1 129,3 -145,2
161,1 129,5 -145,2 145,1 129,6 -145,1 177,1 145,1 129,7 177,1 161,1 145,1 129,8 161,2 145,1 129,9 161,2
145,1 129,10 161,2 145,1 129,11 161,1 145,2 129,12 161,1 145,2 129,13 161,1 145,2 129,14 161,1 145,2
129,15 161,1 145,2 129,16 145,3 129,17 145,3 129,18 145,3 129,19 161,1 145,2 129,20 145,3 129,21 161,1
145,2 129,22 161,1 145,2 129,23 161,1 145,2 129,24 161,1 145,2 129,25 161,1 145,2 129,26 161,1 145,2
129,24 161,1 145,2 129,23 -129,2 -161,1 -145,1 -161,1 -129,1 -145,1 -177,1 -145,1 161,1 -145,1 -161,1
-145,1 145,1 129,1 -145,1 -161,1 -145,1 145,1 129,2 -145,1 -161,1 161,1 145,1 129,3 -145,1 -161,1 161,1
145,1 129,4 -145,2 161,1 129,6 177,2 145,1 129,7 177,1 161,1 145,1 129,8 161,2 145,1 129,9 161,2 145,1
129,10 161,2 145,1 129,11 161,2 145,1 129,12 161,2 145,1 129,13 161,1 145,2 129,14 161,1 145,2 129,15
161,1 145,2 129,16 161,1 145,2 129,17 161,1 145,2 129,18 161,1 145,2 129,19 161,1 145,2 129,20 161,1
145,2 129,21 161,1 145,2 129,22 161,1 145,2 129,23 161,1 145,2 129,24 161,1 145,2 129,25 161,1 145,2
129,26 161,1 145,2 129,25 161,1 145,2 129,24 -129,1 -145,1 -161,1 -145,1 -177,1 -145,2 -177,1 -145,1
-129,1 -145,1 -161,1 -145,1 161,1 129,1 -145,1 -161,1 -145,1 145,1 129,2 -145,1 -161,1 177,1 145,1 129,3
-145,1 -161,1 161,1 145,1 129,4 -145,1 193,1 161,1 145,1 129,5 177,2 145,2 129,6 177,1 161,1 145,1 129,8
161,2 145,1 129,9 161,2 145,1 129,10 161,2 145,1 129,11 161,2 145,1 129,12 161,2 145,1 129,13 161,2 145,1
129,14 161,2 145,1 129,15 161,1 145,2 129,16 161,1 145,2 129,17 161,1 145,2 129,18 161,1 145,2 129,19
161,1 145,2 129,20 161,1 145,2 129,21 161,1 145,2 129,22 161,1 145,2 129,23 161,1 145,2 129,24 161,1
145,2 129,25 161,1 145,2 129,26 161,1 145,2 129,26 -129,1 -145,1 -161,2 -177,1 -145,1 -161,1 -177,1
-145,1 -129,1 -145,1 -177,1 -145,1 161,1 145,1 -145,1 -161,1 -145,1 161,1 129,2 -145,1 -161,1 177,1 145,1
129,3 -145,1 -161,1 161,1 145,1 129,4 -145,1 193,1 161,1 145,1 129,5 177,2 161,1 145,1 129,6 177,2 145,2
129,7 177,1 161,1 145,2 129,8 161,2 145,2 129,9 161,2 145,1 129,11 161,2 145,1 129,12 161,2 145,1 129,13
161,2 145,1 129,14 161,2 145,1 129,15 161,2 145,1 129,16 161,2 145,1 129,17 161,2 145,1 129,18 161,2
145,1 129,19 161,2 145,1 129,20 161,2 145,1 129,21 161,2 145,1 129,22 161,2 145,1 129,23 161,2 145,1
129,24 161,2 145,1 129,25 161,2 145,1 129,26 161,2 145,1 129,26 -129,1 -145,1 -177,1 -161,1 -177,1 -145,1
-161,1 -177,1 -145,1 -129,1 -161,1 -177,1 -145,1 161,1 145,1 -161,2 -145,1 161,1 145,1 129,1 -161,2 177,1
145,1 129,3 -145,1 -161,1 161,1 145,1 129,4 -145,1 193,1 161,1 145,1 129,5 177,2 161,1 145,1 129,6 177,2
161,1 145,1 129,7 177,1 161,1 145,2 129,8 161,2 145,2 129,9 161,2 145,2 129,10 161,2 145,2 129,11 161,2
145,2 129,12 161,2 145,2 129,13 161,2 145,2 129,14 161,2 145,2 129,15 161,2 145,1 129,17 161,2 145,2
129,17 161,2 145,1 129,19 161,2 145,1 129,20 161,2 145,1 129,21 161,2 145,1 129,22 161,2 145,1 129,23
161,2 145,1 129,24 161,2 145,1 129,25 161,2 145,1 129,26 -145,1 -161,1 -177,1 -161,1 -177,1 -145,1 -161,1
-193,1 -145,1 -129,1 -161,1 -177,1 -161,1 161,1 145,1 -161,1 -177,1 -145,1 161,1 145,1 129,1 -161,2 177,1
161,1 145,1 129,2 -161,2 177,1 145,2 129,3 -161,1 193,1 161,1 145,1 129,5 177,2 161,1 145,1 129,6 177,2
161,1 145,1 129,7 177,1 161,2 145,1 129,8 177,1 161,1 145,2 129,9 161,2 145,2 129,10 161,2 145,2 129,11
161,2 145,2 129,12 161,2 145,2 129,13 161,2 145,2 129,14 161,2 145,2 129,15 161,2 145,2 129,16 161,2
145,2 129,17 161,2 145,2 129,18 161,2 145,2 129,19 161,2 145,2 129,20 161,2 145,2 129,21 161,2 145,2
129,22 161,2 145,2 129,23 161,2 145,2 129,24 161,2 145,2 129,25 -145,1 -161,1 -177,1 -161,1 -193,1 -145,1
-161,1 -193,1 -161,1 -145,1 -161,1 -177,1 -161,1 177,1 145,1 -161,1 -177,1 -161,1 161,1 145,1 129,1
-161,2 177,1 161,1 145,1 129,2 -161,2 177,1 161,1 145,1 129,3 -161,1 193,1 161,1 145,2 129,4 193,1 177,1
161,1 145,2 129,5 177,2 161,1 145,1 129,7 177,2 161,1 145,1 129,8 177,1 161,2 145,1 129,9 161,3 145,1
129,10 161,2 145,2 129,11 161,2 145,2 129,12 161,2 145,2 129,13 161,2 145,2 129,14 161,2 145,2 129,15
161,2 145,2 129,16 161,2 145,2 129,17 161,2 145,2 129,18 161,2 145,2 129,19 161,2 145,2 129,20 161,2
145,2 129,21 161,2 145,2 129,22 161,2 145,2 129,23 161,2 145,2 129,24 -145,1 -161,1 -177,2 -193,1 -161,1
-177,1 -193,1 -161,1 -145,1 -161,1 -177,1 -161,1 177,1 161,1 -161,1 -177,1 -161,1 161,1 145,1 129,1
-161,1 -177,1 177,1 161,1 145,1 129,2 -161,2 177,1 161,1 145,1 129,3 209,1 193,1 161,2 145,1 129,4 193,1
177,1 161,1 145,2 129,5 177,2 161,1 145,2 129,6 177,2 161,1 145,2 129,7 177,2 161,1 145,1 129,9 177,1
161,2 145,1 129,10 161,3 145,1 129,11 161,3 145,1 129,12 161,2 145,2 129,13 161,2 145,2 129,14 161,2
145,2 129,15 161,2 145,2 129,16 161,2 145,2 129,17 161,2 145,2 129,18 161,2 145,2 129,19 161,2 145,2
129,20 161,2 145,2 129,21 161,2 145,2 129,22 161,2 145,2 129,23 161,2 145,2 129,24 -161,1 -177,1 -193,1
-177,1 -193,1 -161,1 -177,1 -193,1 -161,1 -145,1 -177,2 -161,1 177,1 161,1 -161,1 -177,1 -161,1 177,1
145,2 -161,1 -177,1 193,1 161,1 145,1 129,2 -161,1 209,1 177,1 161,1 145,1 129,3 209,1 193,1 177,1 161,1
145,1 129,4 193,1 177,1 161,2 145,1 129,5 177,2 161,1 145,2 129,6 177,2 161,1 145,2 129,7 177,2 161,1
145,2 129,8 177,1 161,2 145,2 129,9 177,1 161,2 145,2 129,10 161,3 145,2 129,11 161,3 145,2 129,12 161,3
145,1 129,14 161,3 145,1 129,15 161,2 145,2 129,16 161,2 145,2 129,17 161,2 145,2 129,18 161,2 145,2
129,19 161,2 145,2 129,20 161,2 145,2 129,21 161,2 145,2 129,22 161,2 145,2 129,23 161,2 145,2 129,24
-161,1 -177,1 -193,1 -177,1 -193,1 -161,1 -177,1 -193,1 -161,1 -145,1 -177,1 -193,1 -161,1 177,1 161,1
-177,2 -161,1 177,1 161,1 145,1 -161,1 -177,1 193,1 161,2 145,1 129,1 -161,1 209,1 177,1 161,1 145,2
129,2 209,1 193,1 177,1 161,1 145,2 129,3 193,1 177,2 161,1 145,1 129,5 193,1 177,1 161,2 145,1 129,6
177,2 161,2 145,1 129,7 177,2 161,1 145,2 129,8 177,2 161,1 145,2 129,9 177,1 161,2 145,2 129,10 177,1
161,2 145,2 129,11 161,3 145,2 129,12 161,3 145,2 129,13 161,3 145,2 129,14 161,3 145,2 129,15 161,3
145,2 129,16 161,3 145,2 129,17 161,3 145,2 129,18 161,3 145,2 129,19 161,3 145,2 129,20 161,3 145,2
129,21 161,3 145,2 129,22 -161,1 -177,1 -193,3 -161,1 -177,1 -193,1 -161,1 -145,1 -177,1 -193,1 -161,1
193,1 161,1 -177,2 209,1 177,1 161,1 145,1 -177,2 193,1 177,1 161,1 145,1 129,1 -161,1 209,1 177,1 161,2
145,1 129,2 209,1 193,1 177,1 161,1 145,2 129,3 193,2 177,1 161,1 145,2 129,4 193,1 177,1 161,2 145,2
129,5 177,2 161,2 145,1 129,7 177,2 161,2 145,1 129,8 177,2 161,1 145,2 129,9 177,2 161,1 145,2 129,10
177,1 161,2 145,2 129,11 177,1 161,2 145,2 129,12 161,3 145,2 129,13 161,3 145,2 129,14 161,3 145,2
129,15 161,3 145,2 129,16 161,3 145,2 129,17 161,3 145,2 129,18 161,3 145,2 129,19 161,3 145,2 129,20
161,3 145,2 129,21 161,3 145,2 129,22 -177,2 -193,2 -209,1 -161,1 -177,1 -193,1 -177,1 -161,1 -177,1
-193,1 -177,1 193,1 161,1 -177,2 209,1 177,1 161,1 145,1 -177,2 193,1 177,1 161,1 145,1 129,1 -177,1
209,1 177,1 161,2 145,1 129,2 209,1 193,1 177,1 161,2 145,1 129,3 193,2 177,1 161,1 145,2 129,4 193,1
177,2 161,1 145,2 129,5 177,2 161,2 145,2 129,6 177,2 161,2 145,2 129,7 177,2 161,2 145,2 129,8 177,2
161,2 145,1 129,10 177,2 161,1 145,2 129,11 177,1 161,2 145,2 129,12 177,1 161,2 145,2 129,13 177,1 161,2
145,2 129,14 161,3 145,2 129,15 161,3 145,2 129,16 161,3 145,2 129,17 161,3 145,2 129,18 161,3 145,2
129,19 161,3 145,2 129,20 161,3 145,2 129,21 -177,1 -193,3 -209,1 -177,1 -193,1 -209,1 -177,1 -161,1
-177,1 -193,1 -177,1 193,1 177,1 -177,1 -193,1 209,1 177,1 161,2 -177,2 193,1 177,1 161,1 145,2 -177,1
209,1 193,1 177,1 161,1 145,2 129,1 209,1 193,1 177,1 161,2 145,1 129,3 193,2 177,1 161,2 145,1 129,4
193,1 177,2 161,1 145,2 129,5 177,3 161,1 145,2 129,6 177,2 161,2 145,2 129,7 177,2 161,2 145,2 129,8
177,2 161,2 145,2 129,9 177,2 161,2 145,2 129,10 177,2 161,2 145,2 129,11 177,2 161,2 145,2 129,12 177,1
161,2 145,3 129,13 177,1 161,2 145,2 129,15 177,1 161,2 145,2 129,16 161,3 145,2 129,17 161,3 145,2
129,18 161,3 145,2 129,19 161,3 145,2 129,20 161,3 145,2 129,21 -177,1 -193,1 -209,3 -177,1 -193,1 -209,1
-177,1 -161,1 -193,2 -177,1 193,1 177,1 -177,1 -193,1 209,1 193,1 161,2 -177,2 193,1 177,1 161,2 145,1
225,1 209,1 193,1 177,1 161,1 145,2 129,1 209,1 193,1 177,2 161,1 145,2 129,2 193,2 177,1 161,2 145,2
129,3 193,2 177,1 161,2 145,1 129,5 193,1 177,2 161,2 145,1 129,6 177,3 161,1 145,2 129,7 177,2 161,2
145,2 129,8 177,2 161,2 145,2 129,9 177,2 161,2 145,2 129,10 177,2 161,2 145,2 129,11 177,2 161,2 145,2
129,12 177,2 161,2 145,2 129,13 177,1 161,3 145,2 129,14 177,1 161,3 145,2 129,15 177,1 161,3 145,2
129,16 177,1 161,2 145,3 129,17 177,1 161,2 145,3 129,18 177,1 161,2 145,3 129,19 161,3 145,3 129,20
-193,1 -209,4 -177,1 -193,1 -209,1 -177,1 -161,1 -193,2 -177,1 193,1 177,1 -177,1 -193,1 209,1 193,1
177,1 161,1 -177,1 -193,1 193,1 177,1 161,2 145,1 225,1 209,1 193,1 177,1 161,2 145,1 129,1 209,1 193,2
177,1 161,1 145,2 129,2 193,2 177,2 161,1 145,2 129,3 193,2 177,1 161,2 145,2 129,4 193,1 177,2 161,2
145,2 129,5 193,1 177,2 161,2 145,2 129,6 177,3 161,2 145,1 129,8 177,2 161,2 145,2 129,9 177,2 161,2
145,2 129,10 177,2 161,2 145,2 129,11 177,2 161,2 145,2 129,12 177,2 161,2 145,2 129,13 177,2 161,2 145,2
129,14 177,2 161,2 145,2 129,15 177,2 161,2 145,2 129,16 177,1 161,3 145,2 129,17 177,1 161,3 145,2
129,18 177,1 161,3 145,2 129,19 -193,1 -209,4 -177,1 -193,1 -209,1 -177,1 -161,1 -193,2 -177,1 193,1
177,1 -193,2 209,1 193,1 177,1 161,1 -177,1 225,1 193,1 177,2 161,1 145,1 225,1 209,1 193,1 177,1 161,2
145,2 209,1 193,2 177,1 161,2 145,1 129,2 193,2 177,2 161,1 145,2 129,3 193,2 177,2 161,1 145,2 129,4
193,2 177,1 161,2 145,2 129,5 193,1 177,2 161,2 145,2 129,6 177,3 161,2 145,2 129,7 177,3 161,2 145,2
129,8 177,2 161,3 145,2 129,9 177,2 161,2 145,3 129,10 177,2 161,2 145,2 129,12 177,2 161,2 145,2 129,13
177,2 161,2 145,2 129,14 177,2 161,2 145,2 129,15 177,2 161,2 145,2 129,16 177,2 161,2 145,2 129,17 177,2
161,2 145,2 129,18 177,2 161,2 145,2 129,19 -193,1 -209,4 -177,1 -209,2 -193,1 225,1 -193,2 -177,1 193,1
177,1 -193,2 209,1 193,1 177,1 161,1 -193,1 225,1 209,1 193,1 177,1 161,1 145,1 225,1 209,1 193,1 177,2
161,1 145,2 209,2 193,1 177,1 161,2 145,2 129,1 193,2 177,2 161,2 145,2 129,2 193,2 177,2 161,2 145,1
129,4 193,2 177,2 161,1 145,2 129,5 193,2 177,1 161,2 145,2 129,6 193,1 177,2 161,2 145,2 129,7 177,3
161,2 145,2 129,8 177,3 161,2 145,2 129,9 177,3 161,2 145,2 129,10 177,2 161,3 145,2 129,11 177,2 161,3
145,2 129,12 177,2 161,2 145,3 129,13 177,2 161,2 145,3 129,14 177,2 161,2 145,2 129,16 177,2 161,2 145,2
129,17 177,2 161,2 145,2 129,18 -209,3 -225,1 -209,1 -193,1 -209,2 -193,1 225,1 -193,1 -209,1 -193,1
209,1 193,1 -193,2 209,1 193,1 177,1 161,1 -193,1 225,1 209,1 193,1 177,1 161,2 225,1 209,1 193,1 177,2
161,1 145,2 209,2 193,1 177,2 161,1 145,2 129,1 209,1 193,2 177,1 161,2 145,2 129,2 193,2 177,2 161,2
145,2 129,3 193,2 177,2 161,2 145,2 129,4 193,2 177,2 161,2 145,2 129,5 193,1 177,2 161,2 145,2 129,7
193,1 177,2 161,2 145,2 129,8 177,3 161,2 145,2 129,9 177,3 161,2 145,2 129,10 177,3 161,2 145,2 129,11
177,2 161,3 145,2 129,12 177,2 161,3 145,2 129,13 177,2 161,3 145,2 129,14 177,2 161,3 145,2 129,15 177,2
161,3 145,2 129,16 177,2 161,2 145,3 129,17 -209,1 -225,1 -209,1 -225,2 -193,1 -209,2 -193,1 225,1 -193,1
-209,1 -193,1 209,1 193,1 -193,2 209,1 193,1 177,2 -193,1 225,1 209,1 193,1 177,1 161,2 225,1 209,1 193,2
177,1 161,2 145,1 209,2 193,1 177,2 161,2 145,1 129,1 209,1 193,2 177,2 161,1 145,2 129,2 193,3 177,1
161,2 145,2 129,3 193,2 177,2 161,2 145,2 129,4 193,2 177,2 161,2 145,2 129,5 193,2 177,2 161,2 145,2
129,6 193,1 177,2 161,3 145,2 129,7 177,3 161,2 145,3 129,8 177,3 161,2 145,3 129,9 177,3 161,2 145,2
129,11 177,3 161,2 145,2 129,12 177,3 161,2 145,2 129,13 177,3 161,2 145,2 129,14 177,2 161,3 145,2
129,15 177,2 161,3 145,2 129,16 -209,1 -225,4 -193,1 -209,2 -193,1 225,1 -209,2 241,1 209,1 193,1 -193,1
-209,1 225,1 193,2 177,1 -193,1 225,1 209,1 193,1 177,2 161,1 225,1 209,1 193,2 177,1 161,2 145,1 209,2
193,1 177,2 161,2 145,2 209,2 193,1 177,2 161,2 145,2 129,1 209,1 193,2 177,2 161,2 145,1 129,3 193,2
177,2 161,2 145,2 129,4 193,2 177,2 161,2 145,2 129,5 193,2 177,2 161,2 145,2 129,6 193,2 177,2 161,2
145,2 129,7 193,1 177,2 161,3 145,2 129,8 193,1 177,2 161,3 145,2 129,9 177,3 161,3 145,2 129,10 177,3
161,2 145,3 129,11 177,3 161,2 145,3 129,12 177,3 161,2 145,3 129,13 177,3 161,2 145,2 129,15 177,3 161,2
145,2 129,16 -225,5 -193,1 -209,1 -225,1 -193,1 225,1 -209,2 241,1 209,1 193,1 -193,1 -209,1 225,1 209,1
193,1 177,1 241,1 225,1 209,1 193,1 177,2 161,1 225,1 209,2 193,1 177,2 161,1 145,1 209,2 193,2 177,1
161,2 145,2 209,2 193,1 177,2 161,2 145,2 129,1 209,1 193,2 177,2 161,2 145,2 129,2 193,3 177,2 161,2
145,2 129,3 193,2 177,2 161,2 145,3 129,4 193,2 177,2 161,2 145,2 129,6 193,2 177,2 161,2 145,2 129,7
193,2 177,2 161,2 145,2 129,8 193,1 177,3 161,2 145,2 129,9 193,1 177,2 161,3 145,2 129,10 177,3 161,3
145,2 129,11 177,3 161,3 145,2 129,12 177,3 161,3 145,2 129,13 177,3 161,2 145,3 129,14 -225,5 -193,1
-209,1 -225,1 -193,1 225,1 -209,2 241,1 209,1 193,1 -209,1 257,1 225,1 209,1 193,1 177,1 241,1 225,1
209,1 193,2 177,1 161,1 225,2 209,1 193,1 177,2 161,2 209,2 193,2 177,2 161,2 145,1 209,2 193,2 177,1
161,2 145,2 129,1 209,1 193,2 177,2 161,2 145,2 129,2 193,3 177,2 161,2 145,2 129,3 193,3 177,2 161,2
145,2 129,4 193,2 177,2 161,3 145,2 129,5 193,2 177,2 161,3 145,2 129,6 193,2 177,2 161,2 145,3 129,7
193,2 177,2 161,2 145,2 129,9 193,1 177,3 161,2 145,2 129,10 193,1 177,3 161,2 145,2 129,11 177,3 161,3
145,2 129,12 177,3 161,3 145,2 129,13 -225,1 -241,1 -225,3 -193,1 -225,2 -209,1 225,1 -209,2 241,1 209,1
193,1 -209,1 257,1 225,1 209,1 193,1 177,1 241,1 225,1 209,1 193,2 177,2 225,2 209,1 193,2 177,1 161,2
225,1 209,2 193,1 177,2 161,2 145,1 209,2 193,2 177,2 161,2 145,2 209,2 193,2 177,1 161,3 145,2 129,1
209,1 193,2 177,2 161,2 145,2 129,3 193,3 177,2 161,2 145,2 129,4 193,3 177,2 161,2 145,2 129,5 193,2
177,3 161,2 145,2 129,6 193,2 177,2 161,3 145,2 129,7 193,2 177,2 161,3 145,2 129,8 193,2 177,2 161,2
145,3 129,9 193,1 177,3 161,2 145,3 129,10 193,1 177,3 161,2 145,3 129,11 193,1 177,3 161,2 145,2 129,13
-241,2 -225,1 -241,1 -225,1 -209,1 -225,2 -209,1 225,1 -209,1 -225,1 241,1 225,1 209,1 -209,1 241,1 225,1
209,1 193,2 241,1 225,1 209,2 193,1 177,2 225,2 209,1 193,2 177,2 161,1 225,1 209,2 193,2 177,1 161,2
145,1 209,2 193,2 177,2 161,2 145,2 209,2 193,2 177,2 161,2 145,2 129,1 209,2 193,2 177,2 161,2 145,2
129,2 209,1 193,2 177,2 161,3 145,2 129,3 193,3 177,2 161,2 145,3 129,4 193,3 177,2 161,2 145,2 129,6
193,2 177,3 161,2 145,2 129,7 193,2 177,3 161,2 145,2 129,8 193,2 177,2 161,3 145,2 129,9 193,2 177,2
161,3 145,2 129,10 193,2 177,2 161,3 145,2 129,11 -241,2 -225,1 -241,2 -209,1 -225,2 -209,1 241,1 -225,2
241,1 225,1 209,1 -209,1 241,1 225,1 209,1 193,2 241,2 225,1 209,1 193,2 177,1 225,2 209,1 193,2 177,2
161,1 225,1 209,2 193,2 177,2 161,2 209,3 193,1 177,2 161,2 145,2 209,2 193,2 177,2 161,2 145,2 129,1
209,2 193,2 177,2 161,2 145,2 129,2 209,1 193,3 177,2 161,2 145,2 129,3 193,3 177,2 161,3 145,2 129,4
193,3 177,2 161,3 145,2 129,5 193,3 177,2 161,2 145,3 129,6 193,2 177,3 161,2 145,3 129,7 193,2 177,3
161,2 145,2 129,9 193,2 177,3 161,2 145,2 129,10 193,2 177,2 161,3 145,2 129,11 -241,5 -209,1 -225,2
-209,1 241,1 -225,2 241,1 225,1 209,1 -209,1 241,1 225,1 209,2 193,1 241,2 225,1 209,1 193,2 177,1 225,2
209,2 193,1 177,2 161,1 225,2 209,1 193,2 177,2 161,2 225,1 209,2 193,2 177,2 161,2 145,1 209,2 193,2
177,3 161,2 145,2 209,2 193,2 177,2 161,2 145,3 129,1 209,2 193,2 177,2 161,2 145,2 129,3 209,1 193,3
177,2 161,2 145,2 129,4 193,3 177,3 161,2 145,2 129,5 193,3 177,2 161,3 145,2 129,6 193,3 177,2 161,3
145,2 129,7 193,3 177,2 161,3 145,2 129,8 193,2 177,3 161,2 145,3 129,9 -241,5 -209,1 -225,2 -209,1 241,1
-225,2 241,1 225,1 209,1 -209,1 241,1 225,2 209,1 193,1 241,2 225,1 209,1 193,2 177,1 241,1 225,1 209,2
193,2 177,2 225,2 209,2 193,1 177,2 161,2 225,1 209,2 193,2 177,2 161,2 145,1 209,3 193,2 177,2 161,2
145,2 209,2 193,2 177,3 161,2 145,2 129,1 209,2 193,2 177,2 161,3 145,2 129,2 209,2 193,2 177,2 161,2
145,3 129,3 209,1 193,3 177,2 161,2 145,3 129,4 193,3 177,3 161,2 145,2 129,6 193,3 177,3 161,2 145,2
129,7 193,3 177,2 161,3 145,2 129,8 -257,2 -241,3 -209,1 -225,1 -241,1 -209,1 241,1 -225,2 241,1 225,1
209,1 273,1 257,1 241,1 225,1 209,1 193,1 241,2 225,1 209,2 193,1 177,1 241,1 225,2 209,1 193,2 177,2
225,2 209,2 193,2 177,2 161,1 225,2 209,1 193,2 177,2 161,3 209,3 193,2 177,2 161,2 145,2 209,3 193,2
177,2 161,2 145,2 129,1 209,2 193,2 177,3 161,2 145,2 129,2 209,2 193,2 177,2 161,3 145,2 129,3 209,1
193,3 177,2 161,3 145,2 129,4 209,1 193,3 177,2 161,3 145,2 129,5 193,3 177,3 161,2 145,3 129,6 193,3
177,3 161,2 145,3 129,7 -257,2 -241,3 -225,1 -241,2 -225,1 241,1 -225,2 241,1 225,2 273,1 257,1 241,1
225,1 209,1 193,1 241,2 225,1 209,2 193,2 241,1 225,2 209,2 193,1 177,2 225,2 209,2 193,2 177,2 161,1
225,2 209,2 193,2 177,2 161,2 225,1 209,2 193,2 177,3 161,2 145,1 209,3 193,2 177,2 161,3 145,2 209,2
193,3 177,2 161,2 145,3 129,1 209,2 193,2 177,3 161,2 145,2 129,3 209,2 193,2 177,3 161,2 145,2 129,4
209,1 193,3 177,2 161,3 145,2 129,5 209,1 193,3 177,2 161,3 145,2 129,6 -257,2 -241,1 -257,1 -241,1
-225,1 -241,2 273,1 241,1 -225,1 273,1 241,2 225,1 273,1 257,1 241,1 225,1 209,2 257,1 241,1 225,2 209,1
193,2 241,2 225,1 209,2 193,2 177,1 225,3 209,1 193,2 177,2 161,1 225,2 209,2 193,2 177,2 161,2 225,1
209,3 193,2 177,2 161,2 145,1 209,3 193,2 177,3 161,2 145,2 209,3 193,2 177,2 161,3 145,2 129,1 209,2
193,3 177,2 161,3 145,2 129,2 209,2 193,3 177,2 161,2 145,3 129,3 209,2 193,2 177,3 161,2 145,3 129,4
209,1 193,3 177,3 161,2 145,2 129,6 -257,2 -241,1 -257,1 -241,1 -225,1 -241,2 273,1 241,1 -241,1 273,1
257,1 241,1 225,1 273,1 257,1 241,1 225,1 209,2 257,1 241,1 225,2 209,2 193,1 241,2 225,1 209,2 193,2
177,1 241,1 225,2 209,2 193,2 177,2 225,2 209,2 193,2 177,3 161,1 225,2 209,2 193,2 177,2 161,3 225,1
209,2 193,3 177,2 161,2 145,2 209,3 193,2 177,3 161,2 145,2 129,1 209,3 193,2 177,3 161,2 145,2 129,2
209,2 193,3 177,2 161,3 145,2 129,3 209,2 193,3 177,2 161,3 145,2 129,4 -273,1 -257,4 -225,1 -241,2 273,1
241,1 -241,1 273,1 257,1 241,1 225,1 273,1 257,1 241,1 225,2 209,1 257,1 241,2 225,1 209,2 193,1 241,2
225,2 209,1 193,2 177,1 241,1 225,2 209,2 193,2 177,2 225,3 209,2 193,2 177,2 161,1 225,2 209,2 193,2
177,3 161,2 225,2 209,2 193,2 177,2 161,3 145,1 225,1 209,2 193,3 177,2 161,3 145,2 209,3 193,3 177,2
161,2 145,3 129,1 209,3 193,2 177,3 161,2 145,3 129,2 209,2 193,3 177,3 161,2 145,2 129,4 -273,2 -257,3
-225,1 -241,2 273,1 257,1 -241,1 273,1 257,1 241,1 225,1 273,1 257,1 241,1 225,2 209,1 257,1 241,2 225,1
209,2 193,1 241,2 225,2 209,2 193,2 241,2 225,1 209,2 193,2 177,2 225,3 209,2 193,2 177,2 161,1 225,2
209,3 193,2 177,2 161,2 225,2 209,2 193,3 177,2 161,2 145,1 225,1 209,3 193,2 177,3 161,2 145,2 209,3
193,3 177,2 161,3 145,2 129,1 209,3 193,3 177,2 161,3 145,2 129,2 -273,2 -257,3 -225,1 -257,2 273,1 257,1
-241,1 273,1 257,1 241,1 225,1 273,1 257,1 241,2 225,1 209,1 257,2 241,1 225,2 209,2 241,2 225,2 209,2
193,2 241,2 225,2 209,2 193,2 177,1 241,1 225,2 209,2 193,3 177,2 225,3 209,2 193,2 177,2 161,2 225,2
209,3 193,2 177,2 161,3 225,2 209,2 193,3 177,2 161,2 145,2 225,1 209,3 193,2 177,3 161,2 145,3 209,3
193,3 177,3 161,2 145,3 129,1 -273,2 -257,3 -241,1 -257,2 273,1 257,1 -241,1 273,1 257,1 241,2 273,1
257,1 241,2 225,2 257,2 241,1 225,2 209,2 257,1 241,2 225,2 209,2 193,1 241,2 225,2 209,2 193,2 177,1
241,1 225,3 209,2 193,2 177,2 225,3 209,2 193,3 177,2 161,1 225,3 209,2 193,2 177,3 161,2 225,2 209,3
193,2 177,2 161,3 145,1 225,2 209,2 193,3 177,2 161,3 145,2 225,1 209,3 193,2 177,3 161,2 145,3 129,1
-289,1 -273,1 -257,1 -273,1 -257,1 -241,1 -257,2 273,1 257,1 -241,1 273,1 257,1 241,2 273,1 257,2 241,1
225,2 257,2 241,2 225,1 209,2 257,1 241,2 225,2 209,2 193,1 241,2 225,2 209,2 193,3 241,2 225,2 209,2
193,2 177,2 241,1 225,2 209,3 193,2 177,2 161,1 225,3 209,2 193,3 177,2 161,2 225,2 209,3 193,2 177,3
161,2 145,1 225,2 209,3 193,2 177,3 161,2 145,2 -289,1 -273,1 -257,1 -273,1 -257,1 -241,1 -257,2 273,1
257,1 305,1 273,1 257,2 241,1 273,2 257,1 241,2 225,1 257,2 241,2 225,2 209,1 257,1 241,2 225,2 209,2
193,1 241,3 225,2 209,2 193,2 241,2 225,2 209,2 193,3 177,1 241,1 225,3 209,2 193,2 177,3 225,3 209,3
193,2 177,3 161,1 225,3 209,2 193,3 177,2 161,3 225,2 209,3 193,3 177,2 161,2 145,2 -289,2 -273,3 -241,1
-257,2 289,1 257,1 305,1 289,1 273,1 257,1 241,1 273,2 257,1 241,2 225,1 273,1 257,1 241,2 225,2 209,1
257,2 241,2 225,2 209,2 257,1 241,2 225,2 209,2 193,2 241,2 225,3 209,2 193,2 177,1 241,2 225,2 209,3
193,2 177,2 241,1 225,3 209,2 193,3 177,2 161,1 225,3 209,3 193,2 177,3 161,2 -305,1 -289,1 -273,3 -241,1
465,1 321,1 289,1 273,1 305,1 289,1 273,1 257,1 241,1 273,2 257,1 241,2 225,1 273,1 257,2 241,2 225,1
209,1 257,2 241,2 225,2 209,2 257,1 241,2 225,3 209,2 193,1 241,3 225,2 209,2 193,3 241,2 225,3 209,2
193,2 177,2 241,2 225,2 209,3 193,2 177,2 161,1 241,1 225,3 209,2 193,3 177,2 161,2 -305,1 -289,1 -273,3
-257,1 385,1 321,1 289,1 273,1 305,1 289,1 273,1 257,2 289,1 273,1 257,2 241,2 273,1 257,2 241,2 225,2
257,2 241,2 225,2 209,2 257,2 241,2 225,2 209,2 193,1 257,1 241,2 225,2 209,3 193,2 241,3 225,2 209,2
193,3 177,1 241,2 225,2 209,3 193,2 177,3 -321,1 -289,1 -273,1 -289,1 -273,1 -257,1 369,1 321,1 289,1
273,1 305,1 289,1 273,1 257,2 289,1 273,2 257,1 241,2 273,2 257,1 241,2 225,2 273,1 257,2 241,2 225,2
209,1 257,2 241,2 225,2 209,3 257,1 241,3 225,2 209,2 193,2 241,3 225,2 209,3 193,2 177,1 241,2 225,3
209,2 193,3 177,2 -481,1 -369,1 -305,1 -321,1 -305,1 -273,1 401,1 369,1 321,1 289,1 337,1 321,1 289,1
273,1 257,1 305,1 289,1 273,2 257,1 241,1 289,1 273,2 257,2 241,1 225,1 273,2 257,2 241,2 225,2 273,1
257,2 241,2 225,2 209,2 257,3 241,2 225,2 209,2 193,1 257,2 241,2 225,3 209,2 193,2 257,1 241,3 225,2
209,3 193,2 177,1 1,105 -1,1 1,14 -1,1 1,15 -1,1 1,16 -1,1 1,17 -1,1 1,18 -1,1 1,19 -1,1 1,20 -1,1 1,21
-1,1 1,22 -1,1 1,23 -1,1 1,23 -1,1 1,21 -1,1 1,20 -1,1 1,19 -1,1 1,17 -1,1 1,16 -1,1 1,15 -1,1 1,131
133,5 157,1 133,2 157,1 181,1 133,1 145,1 169,1 181,1 205,1 133,1 145,1 169,1 193,1 205,1 217,1 133,1
157,1 181,1 205,1 217,1 229,1 241,1 -241,1 157,1 193,1 205,1 217,1 241,1 253,2 -241,1 157,1 193,1 217,1
229,1 241,1 253,3 -229,1 169,1 205,1 217,1 241,1 253,5 -229,1 169,1 205,1 229,1 253,7 -229,2 217,1 241,1
253,8 -229,2 229,1 241,1 253,9 -229,2 229,1 253,11 -241,2 241,1 253,12 -241,2 253,14 -241,1 -253,1 253,15
-241,1 -253,1 253,16 -253,2 253,17 -253,2 253,18 -253,2 253,19 -253,2 253,20 -253,2 253,21 -253,2 253,22
-253,1 265,1 253,23 -277,1 253,22 -277,1 253,21 -289,1 253,20 -289,1 253,18 -289,1 253,17 -289,1 253,16
325,1 253,15 289,1 253,14 265,1 253,114 -241,1 -229,1 -217,1 -229,1 -217,1 133,1 -229,1 -217,1 145,1
169,1 -229,1 -217,1 145,1 181,1 193,1 -229,1 -217,1 157,1 181,1 205,1 217,1 -229,2 157,1 193,1 205,1
229,1 241,1 -241,1 -229,1 169,1 205,1 217,1 241,1 253,2 -241,2 181,1 205,1 229,1 241,1 253,3 -217,1
-241,1 193,1 217,1 241,1 253,5 -217,1 -229,1 193,1 229,1 241,1 253,6 -217,1 -229,1 205,1 241,1 253,8
-217,1 -229,1 217,1 241,1 253,9 -229,2 229,1 253,11 -229,1 -241,1 229,1 253,12 -229,1 -241,1 241,1 253,13
-241,1 -253,1 253,15 -241,1 -253,1 253,16 -241,1 -253,1 253,17 -253,2 253,18 -253,2 253,19 -253,2 253,20
-253,2 253,21 -265,1 -253,1 253,22 -265,1 265,1 253,23 -277,1 265,1 253,22 -277,1 265,1 253,21 -289,1
253,21 -277,1 253,19 313,1 253,18 313,1 253,17 301,1 253,16 277,1 253,15 277,1 253,126 -229,1 -217,1
-205,1 -217,2 -229,1 -217,2 -229,1 193,1 -229,2 -241,1 205,1 229,1 -229,2 -241,1 217,1 241,1 253,1 -241,2
-253,1 229,1 253,3 -241,2 -253,1 241,1 253,4 -253,3 253,6 -253,3 253,7 -253,3 253,8 -253,3 253,9 -253,3
253,10 -253,2 253,12 -253,2 253,13 -253,2 253,14 -253,2 253,15 -265,1 -253,1 253,16 -277,1 -253,1 253,17
-289,1 -253,1 253,18 -289,1 -253,1 253,19 -301,1 -253,1 253,20 -301,1 -265,1 253,21 -313,1 325,1 253,22
-313,1 325,1 253,23 -325,1 325,1 253,24 -325,1 313,1 253,22 -325,1 313,1 253,21 349,1 301,1 253,20 349,1
301,1 253,19 349,1 301,1 253,17 337,1 289,1 253,16 325,1 277,1 253,15 325,1 265,1 253,14 313,1 265,1
253,13 301,1 253,13 289,1 253,12 277,1 253,11 265,1 253,73 -217,2 -205,3 -229,1 -217,2 -229,1 -253,1
-217,2 -241,2 217,1 -229,2 -253,2 229,1 253,1 -229,1 -241,1 -253,2 241,1 253,2 -229,1 -241,1 -253,2 253,4
-241,1 -253,2 229,1 253,5 -241,1 -253,2 253,7 -253,3 253,8 -253,3 253,9 -253,3 253,10 -253,3 253,11
-253,3 253,12 -265,1 -253,1 277,1 253,13 -265,1 -253,1 265,1 253,14 -289,1 -253,1 265,1 253,15 -289,1
-253,1 265,1 253,16 -301,1 -253,1 265,1 253,17 -289,1 -253,1 265,1 253,18 -301,1 -265,1 265,1 253,19
-301,1 325,1 265,1 253,20 -313,1 325,1 265,1 253,21 -313,1 313,1 265,1 253,22 -313,1 313,1 265,1 253,23
349,1 313,1 253,24 349,1 313,1 253,22 337,1 301,1 253,21 337,1 301,1 253,20 337,1 301,1 253,19 337,1
289,1 253,17 325,1 289,1 253,16 325,1 277,1 253,15 313,1 277,1 253,14 301,1 265,1 253,13 289,1 253,13
289,1 253,12 277,1 253,11 265,1 253,64 -217,1 -205,1 -193,1 -205,2 -229,1 -205,2 -229,1 -241,1 -205,1
-217,1 -241,2 -253,1 -217,1 -229,1 -241,1 -253,1 217,1 253,1 -217,1 -241,1 -253,2 241,1 253,2 -229,1
-241,1 -253,2 253,4 -229,1 -253,3 253,5 -229,1 -253,3 253,6 -241,1 -253,2 253,8 -241,1 -253,2 253,9
-253,3 253,10 -253,3 253,11 -265,1 -253,2 253,12 -277,1 -253,1 289,1 253,13 -277,1 -253,1 277,1 253,14
-277,1 -253,1 277,1 253,15 -277,1 -253,1 265,1 253,16 -289,1 -253,1 277,1 253,17 -289,1 -265,1 277,1
253,18 -301,1 325,1 277,1 253,19 -301,1 313,1 265,1 253,20 -301,1 313,1 265,1 253,21 349,1 313,1 265,1
253,22 337,1 313,1 265,1 253,23 337,1 313,1 265,1 253,24 337,1 301,1 265,1 253,22 337,1 301,1 253,22
325,1 301,1 253,21 325,1 301,1 253,20 325,1 289,1 253,18 313,1 289,1 253,17 313,1 277,1 253,16 313,1
277,1 253,15 301,1 265,1 253,14 289,1 265,1 253,13 289,1 253,13 277,1 253,12 277,1 253,61 -217,1 -205,2
-193,1 -205,1 -229,1 -193,1 -205,1 -241,1 -253,1 -205,1 -217,1 -241,2 -253,1 -205,1 -229,1 -253,3 253,1
-217,1 -241,1 -253,2 229,1 253,2 -217,1 -253,3 253,4 -229,1 -253,3 253,5 -229,1 -253,3 253,6 -241,1
-253,2 253,8 -253,3 253,9 -253,3 253,10 -253,3 253,11 -253,3 253,12 -265,1 -253,1 277,1 253,13 -265,1
-253,1 277,1 253,14 -277,1 -253,1 277,1 253,15 -277,1 -253,1 277,1 253,16 -277,1 325,1 277,1 253,17
-277,1 313,1 277,1 253,18 -289,1 313,1 277,1 253,19 337,1 301,1 265,1 253,20 337,1 301,1 265,1 253,21
325,1 301,1 265,1 253,22 325,1 301,1 265,1 253,23 325,1 301,1 265,1 253,24 325,1 301,1 265,1 253,23 325,1
301,1 265,1 253,22 325,1 301,1 253,22 313,1 289,1 253,20 313,1 289,1 253,19 313,1 289,1 253,18 301,1
277,1 253,17 301,1 277,1 253,16 301,1 265,1 253,15 289,1 265,1 253,14 289,1 253,14 277,1 253,13 277,1
253,12 265,1 253,44 -217,1 -205,2 -193,1 -217,1 -241,1 -181,1 -217,1 -253,2 -205,1 -229,1 -253,3 -205,1
-241,1 -253,3 253,1 -229,1 -253,3 229,1 253,2 -229,1 -253,3 253,4 -253,4 253,5 -253,4 253,6 -253,3 253,8
-253,3 253,9 -253,3 253,10 -253,2 277,1 253,11 -253,2 265,1 253,12 -253,2 265,1 253,13 -253,2 265,1
253,14 -265,1 313,1 265,1 253,15 -265,1 301,1 265,1 253,16 -265,1 301,1 265,1 253,17 313,1 301,1 265,1
253,18 313,1 301,1 265,1 253,19 313,1 301,1 265,1 253,20 313,1 301,1 265,1 253,21 313,1 301,1 265,1
253,22 313,1 289,1 265,1 253,23 313,1 289,1 265,1 253,24 313,1 289,1 253,25 313,1 289,1 253,24 313,1
289,1 253,23 301,1 289,1 253,21 301,1 277,1 253,20 301,1 277,1 253,19 301,1 277,1 253,18 289,1 265,1
253,17 289,1 265,1 253,16 277,1 265,1 253,15 277,1 253,15 277,1 253,14 265,1 253,50 -217,1 -205,1 -229,1
-193,1 -229,1 -253,1 -193,1 -229,1 -253,2 -217,1 -241,1 -253,3 -229,1 -253,4 253,1 -241,1 -253,3 253,3
-253,4 253,4 -253,4 253,5 -253,3 253,7 -253,3 253,8 -253,3 253,9 -253,2 277,1 253,10 -253,2 265,1 253,11
-253,2 265,1 253,12 -253,1 301,1 265,1 253,13 -253,1 289,1 265,1 253,14 313,1 289,1 265,1 253,15 313,1
289,1 265,1 253,16 301,1 289,1 265,1 253,17 301,1 289,1 265,1 253,18 301,1 289,1 265,1 253,19 301,1 289,1
265,1 253,20 301,1 289,1 265,1 253,21 301,1 289,1 265,1 253,22 301,1 289,1 253,24 301,1 289,1 253,25
301,1 277,1 253,26 301,1 277,1 253,25 301,1 277,1 253,23 301,1 277,1 253,22 289,1 277,1 253,21 289,1
265,1 253,20 289,1 265,1 253,19 289,1 265,1 253,18 277,1 265,1 253,17 277,1 253,17 265,1 253,16 265,1
253,15 265,1 253,41 -229,1 -205,1 -229,1 -193,1 -241,1 -253,1 -205,1 -241,1 -253,2 -229,1 -253,4 -241,1
-253,4 253,1 -253,4 253,3 -253,4 253,4 -253,3 265,1 253,5 -253,3 253,7 -253,3 253,8 -253,2 277,1 253,9
-253,2 265,1 253,10 -253,2 265,1 253,11 -253,1 289,1 253,13 -253,1 289,1 253,14 301,1 277,1 253,15 301,1
277,1 253,16 301,1 277,1 253,17 301,1 277,1 253,18 289,1 277,1 265,1 253,18 301,1 277,1 253,20 301,1
277,1 253,21 301,1 277,1 253,22 301,1 277,1 253,23 301,1 277,1 253,24 289,1 277,1 253,25 289,1 277,1
253,26 289,1 277,1 253,25 289,1 277,1 253,24 289,1 277,1 253,23 289,1 265,1 253,22 289,1 265,1 253,21
277,1 265,1 253,19 277,1 265,1 253,18 277,1 253,18 277,1 253,17 265,1 253,16 265,1 253,46 -229,1 -217,1
-241,1 -205,1 -241,1 -253,1 -217,1 -253,3 -241,1 -253,9 253,1 -253,4 253,3 -253,4 253,4 -253,3 253,6
-253,3 253,7 -253,2 289,1 253,8 -253,2 265,1 253,9 -253,2 265,1 253,10 -253,1 289,1 253,12 313,1 289,1
253,13 301,1 277,1 253,14 289,1 277,1 253,15 289,1 277,1 253,16 289,1 277,1 253,17 289,1 277,1 253,18
289,1 277,1 253,19 289,1 277,1 253,20 289,1 277,1 253,21 289,1 277,1 253,22 289,1 277,1 253,23 289,1
277,1 253,24 289,1 277,1 253,25 289,1 277,1 253,26 289,1 277,1 253,26 289,1 277,1 253,25 289,1 265,1
253,24 289,1 265,1 253,23 277,1 265,1 253,21 277,1 265,1 253,20 277,1 265,1 253,19 277,1 253,19 265,1
253,18 265,1 253,17 265,1 253,32 -229,1 -217,1 -253,1 -205,1 -253,2 -229,1 -253,13 253,1 -253,4 253,3
-253,4 253,4 -253,3 253,6 -253,3 253,7 -253,2 277,1 253,8 -253,2 265,1 253,9 -253,1 289,1 265,1 253,10
313,1 277,1 253,12 289,1 277,1 253,13 289,1 277,1 253,14 289,1 277,1 253,15 289,1 277,1 253,16 289,1
277,1 253,17 289,1 277,1 253,18 289,1 277,1 253,19 289,1 277,1 253,20 289,1 277,1 253,21 289,1 277,1
253,22 289,1 277,1 253,23 289,1 277,1 253,24 289,1 277,1 253,25 289,1 277,1 253,26 289,1 277,1 253,27
289,1 265,1 253,26 277,1 265,1 253,25 277,1 265,1 253,23 277,1 265,1 253,22 277,1 265,1 253,21 277,1
265,1 253,20 277,1 253,20 265,1 253,19 265,1 253,18 265,1 253,17 -241,1 -217,1 -253,1 -217,1 -253,2
-241,1 -253,13 253,1 -253,4 253,3 -253,4 253,4 -253,3 253,6 -253,3 253,7 -253,2 277,1 253,8 -253,1 313,1
265,1 253,9 -253,1 289,1 265,1 253,10 301,1 277,1 253,12 289,1 277,1 253,13 289,1 277,1 253,14 289,1
277,1 253,15 289,1 277,1 253,16 289,1 277,1 253,17 289,1 277,1 253,18 289,1 277,1 253,19 289,1 277,1
253,20 289,1 277,1 253,21 289,1 277,1 253,22 289,1 277,1 253,23 289,1 277,1 253,24 289,1 277,1 253,25
289,1 277,1 253,26 277,2 253,27 277,1 265,1 253,27 277,1 265,1 253,26 277,1 265,1 253,24 277,1 265,1
253,23 277,1 265,1 253,22 277,1 265,1 253,21 277,1 253,21 265,1 253,20 265,1 253,19 -241,1 -229,1 -253,1
-229,1 -253,16 253,1 -253,4 253,3 -253,4 253,4 -253,3 265,1 253,5 -253,2 289,1 253,7 -253,2 277,1 253,8
-253,1 301,1 265,1 253,9 301,1 289,1 265,1 253,10 289,1 277,1 265,1 253,11 289,1 277,1 265,1 253,12 289,1
277,1 265,1 253,13 289,1 277,1 265,1 253,14 289,1 277,1 253,16 289,1 277,1 265,1 253,16 289,1 277,1 265,1
253,17 289,1 277,1 265,1 253,18 289,1 277,1 265,1 253,19 289,1 277,1 265,1 253,20 289,1 277,1 265,1
253,21 289,1 277,1 253,23 289,1 277,1 253,24 289,1 277,1 253,25 289,1 277,1 253,26 277,2 253,27 277,2
253,28 277,1 265,1 253,27 277,1 265,1 253,25 277,1 265,1 253,24 277,1 265,1 253,23 277,1 265,1 253,22
277,1 253,22 265,1 253,21 -241,1 -229,1 -253,1 -241,1 -253,16 253,1 -253,4 265,1 253,2 -253,4 253,4
-253,3 265,1 253,5 -253,2 289,1 265,1 253,6 -253,2 277,1 253,8 -253,1 301,1 265,1 253,9 301,1 289,1 265,1
253,10 289,1 277,1 265,1 253,11 289,1 277,1 265,1 253,12 289,1 277,1 265,1 253,13 289,1 277,1 265,1
253,14 289,1 277,1 265,1 253,15 289,1 277,1 265,1 253,16 289,1 277,1 265,1 253,17 289,1 277,1 265,1
253,18 289,1 277,1 265,1 253,19 289,1 277,1 265,1 253,20 289,1 277,1 265,1 253,21 289,1 277,1 265,1
253,22 289,1 277,1 265,1 253,23 289,1 277,1 253,25 289,1 277,1 253,26 289,1 277,1 253,27 277,2 253,28
277,2 253,28 277,1 265,1 253,26 277,1 265,1 253,25 277,1 265,1 253,24 277,1 265,1 253,23 277,1 265,1
253,22 -253,1 -241,1 -253,18 253,1 -253,4 277,1 253,2 -253,3 301,1 253,4 -253,3 277,1 253,5 -253,2 289,1
265,1 253,6 -253,1 313,1 277,1 253,8 313,1 301,1 277,1 253,9 301,1 289,1 265,1 253,10 289,1 277,1 265,1
253,11 289,1 277,1 265,1 253,12 289,1 277,1 265,1 253,13 289,1 277,1 265,1 253,14 289,1 277,1 265,1
253,15 289,1 277,1 265,1 253,16 289,1 277,1 265,1 253,17 289,1 277,1 265,1 253,18 289,1 277,1 265,1
253,19 289,1 277,1 265,1 253,20 289,1 277,1 265,1 253,21 289,1 277,1 265,1 253,22 289,1 277,1 265,1
253,23 289,1 277,1 265,1 253,24 289,1 277,1 265,1 253,25 289,1 277,1 265,1 253,26 289,1 277,1 253,28
277,2 253,29 277,2 253,27 277,1 265,1 253,26 277,1 265,1 253,25 277,1 265,1 253,24 -253,1 -241,1 -253,18
265,1 -253,4 277,1 253,2 -253,3 301,1 265,1 253,3 -253,3 277,1 253,5 -253,2 289,1 265,1 253,6 -253,1
313,1 277,1 265,1 253,7 313,1 301,1 277,1 265,1 253,8 301,1 289,1 277,1 253,10 301,1 289,1 265,1 253,11
289,1 277,1 265,1 253,12 289,1 277,1 265,1 253,13 289,1 277,1 265,1 253,14 289,1 277,1 265,1 253,15 289,1
277,1 265,1 253,16 289,1 277,1 265,1 253,17 289,1 277,1 265,1 253,18 289,1 277,1 265,1 253,19 289,1 277,1
265,1 253,20 289,1 277,1 265,1 253,21 289,1 277,1 265,1 253,22 289,1 277,1 265,1 253,23 289,1 277,1 265,1
253,24 289,1 277,1 265,1 253,25 289,1 277,1 265,1 253,26 289,1 277,1 265,1 253,27 289,1 277,1 265,1
253,28 289,1 277,1 253,28 277,2 253,27 277,1 265,1 253,26 277,1 265,1 253,25 -253,20 277,1 -253,4 289,1
265,1 253,1 -253,3 313,1 277,1 253,3 -253,3 289,1 265,1 253,4 -253,2 301,1 277,1 253,6 -253,1 313,1 289,1
265,1 253,7 313,1 301,1 277,1 265,1 253,8 301,1 289,1 277,1 265,1 253,9 301,1 289,1 277,1 265,1 253,10
289,2 277,1 265,1 253,11 289,2 265,1 253,13 289,1 277,1 265,1 253,14 289,1 277,1 265,1 253,15 289,1 277,1
265,1 253,16 289,1 277,1 265,1 253,17 289,1 277,1 265,1 253,18 289,1 277,1 265,1 253,19 289,1 277,1 265,1
253,20 289,1 277,1 265,1 253,21 289,1 277,1 265,1 253,22 289,1 277,1 265,1 253,23 289,1 277,1 265,1
253,24 289,1 277,1 265,1 253,25 289,1 277,1 265,1 253,26 289,1 277,1 265,1 253,27 289,1 277,1 265,1
253,28 289,1 277,1 265,1 253,28 289,1 277,1 265,1 253,27 277,2 253,27 -253,20 289,1 -253,4 301,1 265,1
253,1 -253,3 313,1 277,1 253,3 -253,3 289,1 265,1 253,4 -253,2 301,1 277,1 265,1 253,5 337,1 313,1 289,1
277,1 253,7 313,1 301,1 289,1 265,1 253,8 301,2 277,1 265,1 253,9 301,1 289,1 277,1 265,1 253,10 301,1
289,1 277,1 265,1 253,11 289,2 277,1 265,1 253,12 289,2 277,1 265,1 253,13 289,2 277,1 265,1 253,14 289,2
277,1 265,1 253,15 289,2 277,1 265,1 253,16 289,2 277,1 265,1 253,17 289,2 277,1 265,1 253,18 289,2 277,1
265,1 253,19 289,2 277,1 265,1 253,20 289,2 277,1 265,1 253,21 289,2 277,1 253,23 289,2 265,1 253,24
289,1 277,1 265,1 253,25 289,1 277,1 265,1 253,26 289,1 277,1 265,1 253,27 289,1 277,1 265,1 253,28 289,1
277,1 265,1 253,29 289,1 277,1 265,1 253,28 -253,1 -265,1 -253,18 313,1 -253,4 325,1 277,1 253,1 -253,4
289,1 265,1 253,2 -253,3 301,1 277,1 265,1 253,3 -253,2 313,1 289,1 277,1 253,5 349,1 325,1 301,1 277,1
265,1 253,6 325,1 313,1 289,1 277,1 265,1 253,7 313,1 301,1 289,1 277,1 265,1 253,8 301,2 289,1 265,1
253,10 301,1 289,1 277,1 265,1 253,11 301,1 289,1 277,1 265,1 253,12 301,1 289,1 277,1 265,1 253,13 301,1
289,1 277,1 265,1 253,14 289,2 277,1 265,1 253,15 289,2 277,1 265,1 253,16 289,2 277,1 265,1 253,17 289,2
277,1 265,1 253,18 289,2 277,1 265,1 253,19 301,1 289,1 277,1 265,1 253,20 289,2 277,1 265,1 253,21 289,2
277,1 265,1 253,22 289,2 277,1 265,1 253,23 289,2 277,1 265,1 253,24 289,2 277,1 265,1 253,25 289,2 277,1
265,1 253,26 289,2 277,1 253,28 289,1 277,1 265,1 253,29 289,1 277,1 265,1 253,30 -265,1 -277,1 -253,24
289,1 265,1 -253,4 301,1 277,1 265,1 253,1 -253,3 313,1 289,1 265,1 253,3 -253,2 325,1 301,1 277,1 265,1
253,4 349,1 325,1 301,1 289,1 277,1 265,1 253,5 325,1 313,1 301,1 289,1 265,1 253,7 313,2 289,1 277,1
265,1 253,8 313,1 301,1 289,1 277,1 265,1 253,9 301,2 289,1 277,1 265,1 253,10 301,2 289,1 277,1 265,1
253,11 301,1 289,2 277,1 265,1 253,12 301,1 289,1 277,2 265,1 253,13 301,1 289,1 277,2 265,1 253,14 301,1
289,1 277,1 265,2 253,15 301,1 289,1 277,1 265,1 253,17 301,1 289,1 277,1 265,1 253,18 301,1 289,1 277,1
265,1 253,19 301,1 289,1 277,1 265,1 253,20 301,1 289,1 277,1 265,1 253,21 301,1 289,1 277,1 265,1 253,22
301,1 289,1 277,1 265,1 253,23 301,1 289,1 277,1 265,1 253,24 301,1 289,1 277,1 265,1 253,25 301,1 289,1
277,1 265,1 253,26 301,1 289,1 277,1 265,1 253,27 289,2 277,1 265,1 253,28 -277,2 -253,1 -265,1 -253,22
301,1 277,1 -253,4 313,1 289,1 265,1 253,1 -253,3 325,1 301,1 277,1 265,1 253,2 -253,2 325,1 301,1 289,1
277,1 253,4 361,1 337,1 313,1 301,1 277,1 265,1 253,5 337,1 325,1 301,1 289,1 277,1 265,1 253,6 325,1
313,1 301,1 289,1 277,1 265,1 253,7 313,2 289,1 277,1 265,2 253,8 313,1 301,1 289,1 277,1 265,1 253,10
313,1 301,1 289,1 277,1 265,1 253,11 301,2 289,1 277,1 265,1 253,12 301,2 289,1 277,1 265,1 253,13 301,2
289,1 277,1 265,1 253,14 301,2 289,1 277,1 265,1 253,15 301,2 289,1 277,1 265,1 253,16 301,2 289,1 277,1
265,1 253,17 301,2 289,1 277,1 265,1 253,18 301,2 289,1 277,1 265,1 253,19 301,2 289,1 277,1 265,1 253,20
301,1 289,2 277,1 265,1 253,21 301,1 289,2 277,1 265,1 253,22 301,1 289,2 277,1 265,1 253,23 301,1 289,1
277,1 265,1 253,25 301,1 289,1 277,1 265,1 253,26 301,1 289,1 277,1 265,1 253,27 301,1 289,1 277,1 265,1
253,28 -277,2 -253,1 -265,1 -253,16 301,1 -253,3 349,1 301,1 289,1 265,1 -253,2 349,1 313,1 289,1 277,1
265,1 253,1 -253,1 349,1 313,1 301,1 277,1 265,1 253,3 337,1 325,1 301,1 289,1 277,1 265,1 253,4 325,1
313,1 301,1 289,1 277,1 265,1 253,5 313,1 301,1 289,1 277,1 265,1 253,7 301,2 289,1 277,1 265,1 253,8
301,2 289,1 277,1 265,1 253,9 301,1 289,1 277,2 265,1 253,10 301,1 289,1 277,2 265,1 253,11 301,1 289,1
277,1 265,2 253,12 289,2 277,1 265,2 253,13 289,2 277,1 265,2 253,14 289,2 277,1 265,2 253,15 289,2 277,1
265,1 253,17 289,2 277,1 265,1 253,18 289,2 277,1 265,1 253,19 289,2 277,1 265,1 253,20 289,2 277,1 265,1
253,21 289,2 277,1 265,1 253,22 289,2 277,1 265,1 253,23 289,2 277,1 265,1 253,24 289,2 277,1 265,1
253,25 289,2 277,1 265,1 253,26 -289,2 -253,1 -265,1 -253,2 -265,1 -253,13 313,1 -253,4 313,1 289,1 277,1
-253,2 349,1 313,1 301,1 277,1 265,1 253,1 -253,1 349,1 325,1 301,1 289,1 277,1 265,1 253,2 337,1 325,1
313,1 301,1 277,1 265,1 253,4 325,1 313,1 301,1 289,1 277,1 265,1 253,5 313,2 301,1 289,1 277,1 265,1
253,6 313,1 301,1 289,1 277,2 265,1 253,7 313,1 301,1 289,1 277,1 265,2 253,8 301,2 289,1 277,1 265,1
253,10 301,2 289,1 277,1 265,1 253,11 301,1 289,2 277,1 265,1 253,12 301,1 289,2 277,1 265,1 253,13 301,1
289,2 277,1 265,1 253,14 301,1 289,2 277,1 265,1 253,15 301,1 289,2 277,1 265,1 253,16 301,1 289,1 277,2
265,1 253,17 301,1 289,1 277,2 265,1 253,18 301,1 289,1 277,2 265,1 253,19 301,1 289,1 277,2 265,1 253,20
301,1 289,1 277,2 265,1 253,21 301,1 289,1 277,2 265,1 253,22 301,1 289,1 277,1 265,2 253,23 301,1 289,1
277,1 265,1 253,25 301,1 289,1 277,1 265,1 253,26 -301,1 -289,1 -253,1 -277,1 -253,2 -265,1 -253,13 325,1
-253,4 325,1 301,1 289,1 -253,2 361,1 325,1 301,1 289,1 277,1 265,1 -253,1 361,1 325,1 313,1 301,1 277,1
265,1 253,2 349,1 337,1 313,1 301,1 289,1 277,1 265,1 253,3 337,1 325,1 313,1 301,1 289,1 277,1 265,1
253,4 325,1 313,1 301,1 289,1 277,1 265,2 253,5 313,2 301,1 289,1 277,1 265,1 253,7 313,1 301,1 289,2
277,1 265,1 253,8 313,1 301,1 289,1 277,2 265,1 253,9 301,2 289,1 277,2 265,1 253,10 301,2 289,1 277,2
265,1 253,11 301,2 289,1 277,1 265,2 253,12 301,2 289,1 277,1 265,2 253,13 301,2 289,1 277,1 265,1 253,15
301,2 289,1 277,1 265,1 253,16 301,2 289,1 277,1 265,1 253,17 301,2 289,1 277,1 265,1 253,18 301,2 289,1
277,1 265,1 253,19 301,2 289,1 277,1 265,1 253,20 301,2 289,1 277,1 265,1 253,21 301,1 289,2 277,1 265,1
253,22 301,1 289,2 277,1 265,1 253,23 301,1 289,2 277,1 265,1 253,24 301,1 289,2 277,1 265,1 253,25
-301,1 -289,1 -253,1 -277,1 -253,2 -265,1 -253,3 -265,1 -253,9 337,1 -253,4 337,1 313,1 289,1 -253,3
337,1 313,1 301,1 289,1 277,1 -253,1 373,1 337,1 325,1 301,1 289,1 277,1 265,1 253,1 349,1 337,1 325,1
313,1 301,1 289,1 277,1 265,1 253,2 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,4 325,2 313,1 301,1
289,1 277,1 265,1 253,5 325,1 313,1 301,1 289,2 277,1 265,1 253,6 313,2 301,1 289,1 277,2 265,1 253,7
313,2 301,1 289,1 277,1 265,2 253,8 313,1 301,2 289,1 277,1 265,1 253,10 313,1 301,1 289,2 277,1 265,1
253,11 301,2 289,2 277,1 265,1 253,12 301,2 289,2 277,1 265,1 253,13 301,2 289,1 277,2 265,1 253,14 301,2
289,1 277,2 265,1 253,15 301,2 289,1 277,2 265,1 253,16 301,2 289,1 277,2 265,1 253,17 301,2 289,1 277,2
265,1 253,18 301,2 289,1 277,2 265,1 253,19 301,2 289,1 277,1 265,2 253,20 301,2 289,1 277,1 265,2 253,21
301,2 289,1 277,1 265,1 253,23 301,2 289,1 277,1 265,1 253,24 -313,1 -301,1 -265,1 -289,1 -265,1 -253,1
-277,1 -265,1 -253,2 -265,1 -253,4 -265,1 -253,4 349,1 -253,4 349,1 325,1 301,1 -253,3 349,1 325,1 313,1
289,1 277,1 -253,1 373,1 349,1 325,1 313,1 301,1 289,1 277,1 265,1 361,1 349,1 337,1 313,1 301,1 289,1
277,1 265,1 253,2 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,3 337,1 325,1 313,1 301,1 289,1
277,2 265,1 253,4 325,2 313,1 301,1 289,1 277,1 265,2 253,5 325,1 313,1 301,2 289,1 277,1 265,1 253,7
313,2 301,1 289,2 277,1 265,1 253,8 313,2 301,1 289,2 277,1 265,1 253,9 313,2 301,1 289,1 277,2 265,1
253,10 313,1 301,2 289,1 277,2 265,1 253,11 313,1 301,2 289,1 277,1 265,2 253,12 313,1 301,2 289,1 277,1
265,2 253,13 313,1 301,2 289,1 277,1 265,1 253,15 313,1 301,2 289,1 277,1 265,1 253,16 313,1 301,1 289,2
277,1 265,1 253,17 313,1 301,2 289,1 277,1 265,1 253,18 313,1 301,1 289,2 277,1 265,1 253,19 313,1 301,1
289,2 277,1 265,1 253,20 313,1 301,1 289,2 277,1 265,1 253,21 313,1 301,1 289,2 277,1 265,1 253,22 301,2
289,2 277,1 265,1 253,23 -325,1 -301,1 -265,1 -289,1 -265,1 -253,1 -277,1 -265,1 -253,2 -277,1 -253,4
-265,1 -253,4 361,1 -265,1 -253,3 361,1 337,1 313,1 -265,1 -253,2 361,1 337,1 313,1 301,1 289,1 -253,1
385,1 361,1 337,1 325,1 301,1 289,1 277,1 265,1 373,1 361,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1
253,1 349,2 325,1 313,1 301,1 289,2 277,1 265,1 253,2 337,2 325,1 313,1 301,1 289,1 277,1 265,2 253,3
337,1 325,1 313,1 301,2 289,1 277,1 265,1 253,5 325,2 313,1 301,1 289,2 277,1 265,1 253,6 325,1 313,2
301,1 289,1 277,2 265,1 253,7 325,1 313,1 301,2 289,1 277,1 265,2 253,8 313,2 301,2 289,1 277,1 265,1
253,10 313,2 301,1 289,2 277,1 265,1 253,11 313,2 301,1 289,2 277,1 265,1 253,12 313,2 301,1 289,2 277,1
265,1 253,13 313,2 301,1 289,2 277,1 265,1 253,14 313,2 301,1 289,1 277,2 265,1 253,15 313,2 301,1 289,1
277,2 265,1 253,16 313,2 301,1 289,1 277,2 265,1 253,17 313,2 301,1 289,1 277,2 265,1 253,18 313,1 301,2
289,1 277,1 265,2 253,19 313,1 301,2 289,1 277,1 265,2 253,20 313,1 301,2 289,1 277,1 265,1 253,22 313,1
301,2 289,1 277,1 265,1 253,23 -325,1 -313,1 -277,1 -289,1 -277,1 -253,1 -289,1 -265,1 -253,2 -277,1
-265,1 -253,3 -265,2 -253,4 -265,1 -253,3 373,1 337,1 325,1 -265,1 -253,2 361,1 349,1 325,1 313,1 301,1
-265,1 397,1 361,1 349,1 325,1 313,1 301,1 289,1 277,1 373,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1
277,1 265,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,2 253,1 349,1 337,1 325,1 313,1 301,2
289,1 277,1 265,1 253,3 337,2 325,1 313,1 301,1 289,2 277,1 265,1 253,4 337,1 325,1 313,2 301,1 289,1
277,2 265,1 253,5 325,2 313,1 301,2 289,1 277,1 265,1 253,7 325,2 313,1 301,1 289,2 277,1 265,1 253,8
325,1 313,2 301,1 289,2 277,1 265,1 253,9 325,1 313,2 301,1 289,1 277,2 265,1 253,10 313,2 301,2 289,1
277,2 265,1 253,11 313,2 301,2 289,1 277,2 265,1 253,12 313,2 301,2 289,1 277,1 265,2 253,13 313,2 301,2
289,1 277,1 265,1 253,15 313,2 301,2 289,1 277,1 265,1 253,16 313,2 301,2 289,1 277,1 265,1 253,17 313,2
301,1 289,2 277,1 265,1 253,18 313,2 301,1 289,2 277,1 265,1 253,19 313,2 301,1 289,2 277,1 265,1 253,20
313,2 301,1 289,2 277,1 265,1 253,21 -337,1 -313,1 -277,1 -301,1 -277,1 -253,1 -289,1 -277,1 -253,2
-277,1 -265,1 -253,3 -277,1 -265,1 -253,4 -265,2 -253,2 385,1 349,1 337,1 -265,1 -253,2 373,1 349,1 337,1
325,1 301,1 -265,1 -253,1 373,1 349,1 337,1 325,1 313,1 301,1 289,1 385,1 373,1 361,1 337,1 325,1 313,1
301,1 289,1 277,2 361,2 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,1 349,2 337,1 325,1 313,1
301,1 289,2 277,1 265,1 253,2 349,1 337,1 325,2 313,1 301,1 289,1 277,2 265,1 253,3 337,2 325,1 313,1
301,2 289,1 277,1 265,1 253,5 337,1 325,2 313,1 301,1 289,2 277,1 265,1 253,6 337,1 325,1 313,2 301,1
289,2 277,1 265,1 253,7 325,2 313,1 301,2 289,1 277,2 265,1 253,8 325,2 313,1 301,2 289,1 277,1 265,2
253,9 325,2 313,1 301,2 289,1 277,1 265,1 253,11 325,1 313,2 301,1 289,2 277,1 265,1 253,12 325,1 313,2
301,1 289,2 277,1 265,1 253,13 325,1 313,2 301,1 289,2 277,1 265,1 253,14 325,1 313,2 301,1 289,2 277,1
265,1 253,15 325,1 313,2 301,1 289,1 277,2 265,1 253,16 325,1 313,2 301,1 289,1 277,2 265,1 253,17 325,1
313,2 301,1 289,1 277,2 265,1 253,18 325,1 313,1 301,2 289,1 277,1 265,2 253,19 325,1 313,1 301,2 289,1
277,1 265,2 253,20 -337,1 -325,1 -289,1 -313,1 -289,1 -265,1 -301,1 -289,1 -265,1 -253,1 -289,2 -265,2
-253,1 -289,1 -277,1 -265,2 -253,1 337,1 -277,2 -265,1 361,1 337,1 313,1 301,1 -277,1 -265,1 361,1 337,1
313,1 301,1 289,1 277,1 361,1 349,1 337,1 325,1 313,1 289,2 277,1 265,1 349,1 337,1 325,1 313,1 301,1
289,1 277,1 265,1 253,2 337,1 325,1 313,1 301,1 289,1 277,2 265,1 253,3 325,1 313,1 301,2 289,1 277,1
265,2 253,4 313,2 301,1 289,2 277,1 265,1 253,6 313,1 301,2 289,1 277,2 265,1 253,7 313,1 301,1 289,2
277,1 265,2 253,8 301,2 289,2 277,1 265,2 253,9 301,2 289,1 277,2 265,1 253,11 301,1 289,2 277,2 265,1
253,12 301,1 289,2 277,2 265,1 253,13 301,1 289,2 277,1 265,2 253,14 301,1 289,2 277,1 265,2 253,15 301,1
289,2 277,1 265,2 253,16 289,3 277,1 265,2 253,17 301,1 289,2 277,1 265,1 253,19 289,3 277,1 265,1 253,20
-349,1 -325,1 -301,1 -313,1 -289,1 -277,1 -313,1 -289,1 -277,1 -265,1 -301,1 -289,1 -277,1 -265,1 -253,1
-289,1 -277,2 -265,1 -253,1 349,1 -289,1 -277,1 -265,1 373,1 337,1 325,1 313,1 -289,1 -277,1 361,1 337,1
325,1 313,1 301,1 289,1 373,1 361,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 349,1 337,1 325,1 313,1
301,1 289,2 277,1 265,1 253,1 337,1 325,1 313,2 301,1 289,1 277,1 265,2 253,2 325,2 313,1 301,1 289,2
277,1 265,1 253,4 325,1 313,1 301,2 289,1 277,2 265,1 253,5 313,2 301,1 289,2 277,1 265,2 253,6 313,2
301,1 289,1 277,2 265,1 253,8 313,1 301,2 289,1 277,2 265,1 253,9 301,2 289,2 277,1 265,2 253,10 301,2
289,2 277,1 265,2 253,11 301,2 289,2 277,1 265,2 253,12 301,2 289,1 277,2 265,1 253,14 301,2 289,1 277,2
265,1 253,15 301,1 289,2 277,2 265,1 253,16 301,1 289,2 277,2 265,1 253,17 301,1 289,2 277,2 265,1 253,18
301,1 289,2 277,2 265,1 253,19 -361,1 -325,1 -301,1 -313,1 -301,1 -277,1 -313,1 -301,1 -277,1 -265,1
-301,1 -289,1 -277,2 -253,1 -301,1 -289,1 -277,1 -265,1 -253,1 349,1 -289,1 -277,2 373,1 349,1 325,1
313,1 -289,1 -277,1 373,1 349,1 337,1 313,1 301,1 289,1 373,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1
277,1 349,2 337,1 325,1 313,1 301,1 289,1 277,1 265,2 337,2 325,1 313,1 301,1 289,2 277,1 265,1 253,2
337,1 325,1 313,2 301,1 289,1 277,2 265,1 253,3 325,2 313,1 301,1 289,2 277,1 265,2 253,4 325,1 313,1
301,2 289,1 277,2 265,1 253,6 313,2 301,2 289,1 277,2 265,1 253,7 313,2 301,1 289,2 277,1 265,2 253,8
313,1 301,2 289,1 277,2 265,1 253,10 313,1 301,2 289,1 277,2 265,1 253,11 301,2 289,2 277,2 265,1 253,12
301,2 289,2 277,2 265,1 253,13 301,2 289,2 277,1 265,2 253,14 301,2 289,2 277,1 265,2 253,15 301,2 289,2
277,1 265,2 253,16 301,2 289,2 277,1 265,2 253,17 -361,1 -337,1 -313,1 -337,1 -313,1 -289,1 -325,1 -313,1
-289,1 -277,1 -313,1 -301,1 -289,1 -277,1 -265,1 -313,1 -301,1 -289,1 -277,1 -265,1 373,1 -301,1 -289,1
-277,2 361,1 337,1 313,1 -301,1 -289,1 385,1 349,1 337,1 325,1 301,1 289,1 385,1 373,1 349,1 337,1 325,1
313,1 301,1 289,1 277,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,1 337,2 325,1 313,1
301,1 289,2 277,1 265,1 253,2 337,1 325,1 313,1 301,2 289,1 277,1 265,2 253,3 325,2 313,1 301,1 289,1
277,2 265,1 253,5 313,2 301,2 289,1 277,1 265,2 253,6 313,2 301,1 289,2 277,1 265,2 253,7 313,1 301,2
289,1 277,2 265,1 253,9 301,2 289,2 277,2 265,1 253,10 301,2 289,2 277,1 265,2 253,11 301,2 289,1 277,2
265,2 253,12 301,2 289,1 277,2 265,2 253,13 301,1 289,2 277,2 265,1 253,15 301,1 289,2 277,2 265,1 253,16
301,1 289,2 277,2 265,1 253,17 -361,1 -337,1 -313,1 -337,1 -313,1 -289,1 -337,1 -313,1 -289,2 -325,1
-313,1 -289,2 -265,1 -313,1 -301,1 -289,2 -265,1 373,1 -301,2 -289,1 -277,1 361,1 337,1 325,1 -301,1
-289,1 385,1 361,1 337,1 325,1 313,1 301,1 385,1 373,1 361,1 337,1 325,1 313,1 301,1 289,1 277,1 361,1
349,1 337,1 325,1 313,1 301,1 289,2 277,1 265,1 349,1 337,1 325,1 313,2 301,1 289,1 277,1 265,2 253,1
337,1 325,2 313,1 301,1 289,2 277,1 265,1 253,3 325,2 313,1 301,2 289,1 277,1 265,2 253,4 325,1 313,2
301,1 289,2 277,1 265,2 253,5 313,2 301,2 289,1 277,2 265,1 253,7 313,2 301,1 289,2 277,1 265,2 253,8
313,1 301,2 289,2 277,1 265,2 253,9 301,3 289,1 277,2 265,1 253,11 301,2 289,2 277,2 265,1 253,12 301,2
289,2 277,2 265,1 253,13 301,2 289,2 277,1 265,2 253,14 301,2 289,2 277,1 265,2 253,15 301,2 289,1 277,2
265,2 253,16 -373,1 -349,1 -325,1 -337,1 -313,1 -301,1 -337,1 -313,1 -301,1 -289,1 -325,1 -313,1 -301,1
-289,1 -277,1 -313,1 -301,2 -289,1 -277,1 373,1 -313,1 -301,1 -289,2 373,1 349,1 325,1 -301,2 385,1 361,1
349,1 325,1 313,1 301,1 385,1 373,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 361,2 349,1 337,1 325,1
313,1 301,1 289,1 277,1 265,1 349,2 337,1 325,1 313,1 301,1 289,2 277,1 265,1 253,1 337,2 325,1 313,1
301,2 289,1 277,1 265,2 253,2 337,1 325,1 313,2 301,1 289,2 277,1 265,1 253,4 325,2 313,1 301,2 289,1
277,2 265,1 253,5 325,1 313,2 301,1 289,2 277,1 265,2 253,6 313,2 301,2 289,1 277,2 265,2 253,7 313,2
301,1 289,2 277,2 265,1 253,9 313,1 301,2 289,2 277,1 265,2 253,10 313,1 301,2 289,2 277,1 265,2 253,11
301,3 289,1 277,2 265,2 253,12 301,2 289,2 277,2 265,1 253,14 301,2 289,2 277,2 265,1 253,15 301,2 289,2
277,2 265,1 253,16 -373,1 -349,1 -325,1 -349,1 -325,1 -301,1 -337,1 -325,1 -301,1 -289,1 -325,1 -313,1
-301,1 -289,1 -277,1 -325,1 -313,1 -301,1 -289,1 -277,1 385,1 -313,1 -301,2 -289,1 373,1 349,1 337,1
-313,1 -301,1 385,1 373,1 349,1 337,1 325,1 313,1 397,1 385,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1
373,1 361,1 349,1 337,1 325,1 313,1 301,2 289,1 277,1 349,2 337,1 325,1 313,2 301,1 289,1 277,2 265,1
349,1 337,1 325,2 313,1 301,1 289,2 277,1 265,1 253,2 337,1 325,2 313,1 301,2 289,1 277,2 265,1 253,3
325,2 313,2 301,1 289,2 277,1 265,2 253,4 325,2 313,1 301,2 289,1 277,2 265,1 253,6 325,1 313,2 301,1
289,2 277,2 265,1 253,7 313,2 301,2 289,2 277,1 265,2 253,8 313,2 301,2 289,1 277,2 265,2 253,9 313,2
301,1 289,2 277,2 265,1 253,11 313,1 301,2 289,2 277,2 265,1 253,12 313,1 301,2 289,2 277,1 265,2 253,13
301,3 289,2 277,1 265,2 253,14 -385,1 -349,1 -337,1 -349,1 -325,1 -313,1 -349,1 -325,1 -301,2 -337,1
-325,1 -301,2 -277,1 -325,1 -313,1 -301,2 -277,1 385,1 -313,2 -301,1 -289,1 373,1 361,1 337,1 -313,1
-301,1 397,1 373,1 361,1 337,1 325,1 313,1 397,1 385,1 373,1 349,1 337,1 325,1 313,2 301,1 373,1 361,1
349,1 337,1 325,2 313,1 301,1 289,1 277,1 361,1 349,1 337,2 325,1 313,1 301,2 289,1 277,1 265,1 349,1
337,2 325,1 313,1 301,2 289,1 277,2 265,1 253,1 337,2 325,1 313,2 301,1 289,2 277,1 265,2 253,2 337,1
325,2 313,1 301,2 289,1 277,2 265,1 253,4 325,2 313,2 301,1 289,2 277,2 265,1 253,5 325,2 313,1 301,2
289,2 277,1 265,2 253,6 325,1 313,2 301,2 289,1 277,2 265,1 253,8 313,2 301,2 289,2 277,2 265,1 253,9
313,2 301,2 289,2 277,1 265,2 253,10 313,2 301,2 289,2 277,1 265,2 253,11 313,2 301,1 289,2 277,2 265,2
253,12 313,1 301,2 289,2 277,2 265,1 253,14 -397,1 -385,1 -373,2 -361,1 -337,1 -361,2 -337,1 -313,1
-349,2 -337,1 -313,1 -301,1 -337,2 -325,1 -313,1 -301,1 -289,1 -337,2 -325,1 -313,1 385,1 361,1 337,1
-325,2 409,1 373,1 361,1 337,1 325,1 313,1 409,1 385,1 373,1 349,1 337,1 325,1 313,1 301,1 289,1 373,1
361,1 349,1 337,1 325,1 313,1 301,2 289,1 277,1 349,2 337,1 325,1 313,2 301,1 289,1 277,1 265,2 349,1
337,1 325,1 313,2 301,1 289,2 277,1 265,1 253,2 337,1 325,2 313,1 301,2 289,1 277,2 265,1 253,3 325,2
313,1 301,2 289,2 277,1 265,2 253,4 325,1 313,2 301,1 289,2 277,2 265,1 253,6 313,2 301,2 289,2 277,1
265,2 253,7 313,2 301,1 289,2 277,2 265,2 253,8 313,1 301,2 289,2 277,2 265,1 253,10 301,3 289,2 277,1
265,2 253,11 301,2 289,2 277,2 265,2 253,12 -409,1 -397,1 -373,1 -385,1 -373,1 -349,1 -373,1 -361,1
-337,1 -325,1 -349,2 -337,1 -325,1 -301,1 -349,2 -337,1 -313,1 -301,1 -289,1 -337,2 -325,1 -313,1 397,1
361,1 349,1 -325,2 409,1 385,1 361,1 349,1 337,1 313,1 409,1 385,1 373,1 361,1 349,1 337,1 325,1 313,1
301,1 373,1 361,1 349,1 337,2 325,1 313,1 301,1 289,1 277,1 361,1 349,1 337,2 325,1 313,1 301,1 289,2
277,1 265,1 349,1 337,2 325,1 313,1 301,2 289,1 277,2 265,1 253,1 337,2 325,1 313,2 301,1 289,2 277,1
265,2 253,2 337,1 325,1 313,2 301,2 289,1 277,2 265,1 253,4 325,2 313,1 301,2 289,2 277,1 265,2 253,5
325,1 313,2 301,2 289,1 277,2 265,1 253,7 313,2 301,2 289,2 277,2 265,1 253,8 313,2 301,2 289,1 277,2
265,2 253,9 313,1 301,2 289,2 277,2 265,2 253,10 313,1 301,2 289,2 277,2 265,1 253,12 -409,1 -397,1
-385,2 -373,1 -349,1 -373,1 -361,1 -349,1 -325,1 -361,2 -349,1 -325,1 -313,1 -349,2 -337,1 -325,1 -313,1
-301,1 -337,3 -325,1 397,1 373,1 349,1 -337,2 409,1 385,1 361,1 349,1 337,1 325,1 409,1 397,1 373,1 361,1
349,1 337,1 325,1 313,1 301,1 373,2 361,1 349,1 337,1 325,1 313,1 301,2 289,1 361,2 349,1 337,1 325,1
313,2 301,1 289,1 277,2 349,2 337,1 325,2 313,1 301,1 289,2 277,1 265,2 337,2 325,2 313,1 301,2 289,1
277,2 265,1 253,2 337,1 325,2 313,2 301,1 289,2 277,1 265,2 253,3 325,2 313,2 301,2 289,1 277,2 265,1
253,5 325,2 313,1 301,2 289,2 277,2 265,1 253,6 325,1 313,2 301,2 289,1 277,2 265,2 253,7 313,2 301,2
289,2 277,2 265,1 253,9 313,2 301,2 289,2 277,2 265,1 253,10 313,2 301,2 289,1 277,2 265,2 253,11 -421,1
-409,1 -385,1 -397,1 -373,1 -361,1 -385,1 -373,1 -349,1 -337,1 -361,2 -349,1 -337,1 -313,1 -361,1 -349,2
-325,1 -313,1 -301,1 -349,2 -337,1 -325,1 397,1 373,1 361,1 -337,2 409,1 385,1 373,1 361,1 337,1 325,1
409,1 397,1 385,1 361,1 349,1 337,2 325,1 313,1 385,1 373,1 361,1 349,1 337,2 325,1 313,1 301,1 289,1
361,2 349,1 337,2 325,1 313,1 301,2 289,1 277,1 361,1 349,1 337,2 325,1 313,2 301,1 289,1 277,2 265,1
349,1 337,2 325,1 313,2 301,1 289,2 277,1 265,2 253,1 337,2 325,2 313,1 301,2 289,1 277,2 265,2 253,2
337,1 325,2 313,2 301,1 289,2 277,2 265,1 253,4 325,2 313,2 301,2 289,1 277,2 265,2 253,5 325,2 313,2
301,1 289,2 277,2 265,1 253,7 325,1 313,2 301,2 289,2 277,1 265,2 253,8 313,3 301,2 289,1 277,2 265,2
253,9 313,2 301,2 289,2 277,2 265,2 253,10 -433,1 -409,1 -397,2 -385,1 -361,1 -385,1 -373,1 -361,1 -337,1
-373,2 -349,1 -337,1 -325,1 -361,2 -349,1 -337,1 -325,1 -301,1 -349,2 -337,1 -325,1 409,1 385,1 361,1
-349,2 421,1 397,1 373,1 361,1 349,1 337,1 409,1 397,1 385,1 373,1 361,1 349,1 337,1 325,1 313,1 385,1
373,2 361,1 349,1 337,1 325,1 313,2 301,1 373,1 361,2 349,1 337,1 325,2 313,1 301,1 289,2 361,1 349,2
337,1 325,2 313,1 301,2 289,1 277,2 349,2 337,1 325,2 313,2 301,1 289,2 277,1 265,2 349,1 337,2 325,1
313,2 301,1 289,2 277,2 265,1 253,2 337,2 325,2 313,1 301,2 289,2 277,1 265,2 253,3 337,1 325,2 313,2
301,1 289,2 277,2 265,1 253,5 325,2 313,2 301,2 289,2 277,1 265,2 253,6 325,2 313,2 301,2 289,1 277,2
265,2 253,7 325,1 313,2 301,2 289,2 277,2 265,1 253,9 -433,1 -421,1 -397,2 -385,1 -373,1 -397,1 -385,1
-361,1 -337,1 -373,2 -361,1 -337,1 -325,1 -361,2 -349,1 -337,1 -325,1 -313,1 -361,2 -349,1 -337,1 409,1
385,1 373,1 -349,2 421,1 397,1 385,1 361,1 349,1 337,1 421,1 409,1 385,1 373,1 361,1 349,1 337,2 325,1
385,2 373,1 361,1 349,1 337,2 325,1 313,1 301,1 373,2 361,1 349,1 337,2 325,1 313,2 301,1 289,1 361,2
349,1 337,2 325,1 313,2 301,1 289,2 277,1 349,2 337,2 325,2 313,1 301,2 289,1 277,2 265,1 349,2 337,1
325,2 313,2 301,1 289,2 277,1 265,2 253,1 337,2 325,2 313,2 301,2 289,1 277,2 265,1 253,3 337,2 325,2
313,1 301,2 289,2 277,2 265,1 253,4 337,1 325,2 313,2 301,2 289,1 277,2 265,2 253,5 325,2 313,2 301,2
289,2 277,2 265,1 253,7 325,2 313,2 301,2 289,2 277,2 265,1 253,8 -445,1 -421,1 -409,2 -397,1 -373,1
-397,1 -385,1 -373,1 -349,1 -385,2 -361,1 -349,1 -337,1 -373,2 -361,1 -349,1 -337,1 -313,1 -361,2 -349,1
-337,1 421,1 397,1 373,1 -361,1 -349,1 421,1 409,1 385,1 373,1 361,1 349,1 421,1 409,1 397,1 385,1 373,1
361,1 349,1 337,1 325,1 397,1 385,1 373,2 361,1 349,1 337,1 325,2 313,1 385,1 373,1 361,2 349,1 337,1
325,2 313,1 301,2 373,1 361,2 349,1 337,2 325,1 313,2 301,1 289,1 277,1 361,2 349,1 337,2 325,1 313,2
301,1 289,2 277,1 265,1 349,2 337,2 325,2 313,1 301,2 289,1 277,2 265,1 253,1 349,1 337,2 325,2 313,2
301,1 289,2 277,2 265,1 253,2 337,2 325,2 313,2 301,2 289,2 277,1 265,2 253,3 337,2 325,2 313,2 301,1
289,2 277,2 265,1 253,5 337,1 325,2 313,2 301,2 289,2 277,2 265,1 253,6 325,3 313,2 301,2 289,1 277,2
265,2 253,7 -457,1 -433,1 -409,2 -397,1 -385,1 -409,1 -397,1 -373,1 -349,1 -385,2 -373,1 -349,1 -337,1
-373,2 -361,1 -349,1 -337,1 -325,1 -373,1 -361,2 -349,1 421,1 397,1 385,1 -361,2 433,1 409,1 397,1 373,1
361,1 349,1 421,2 397,1 385,1 373,1 361,1 349,1 337,2 397,2 385,1 373,1 361,1 349,2 337,1 325,1 313,1
385,1 373,2 361,1 349,2 337,1 325,1 313,2 301,1 373,2 361,1 349,2 337,1 325,2 313,1 301,2 289,1 361,2
349,2 337,1 325,2 313,2 301,1 289,2 277,1 361,1 349,2 337,2 325,1 313,2 301,2 289,1 277,2 265,1 349,2
337,2 325,2 313,1 301,2 289,2 277,1 265,2 253,1 349,1 337,2 325,2 313,2 301,2 289,1 277,2 265,2 253,2
337,2 325,2 313,2 301,2 289,2 277,2 265,1 253,4 337,2 325,2 313,2 301,2 289,2 277,1 265,2 253,5 337,1
325,2 313,2 301,2 289,2 277,2 265,2 253,6 -457,1 -433,1 -421,2 -409,1 -385,1 -409,1 -397,1 -385,1 -361,1
-397,1 -385,1 -373,1 -361,1 -337,1 -385,2 -373,1 -361,1 -337,1 469,1 -373,2 -361,1 -349,1 433,1 409,1
385,1 -361,1 469,1 433,1 421,1 397,1 385,1 373,1 361,1 433,1 421,1 409,1 397,1 385,1 373,1 361,1 349,1
337,1 409,1 397,1 385,1 373,2 361,1 349,1 337,1 325,2 385,2 373,1 361,2 349,1 337,2 325,1 313,1 301,1
373,2 361,2 349,1 337,2 325,1 313,2 301,1 289,1 373,1 361,2 349,1 337,2 325,2 313,1 301,2 289,1 277,1
361,2 349,2 337,1 325,2 313,2 301,1 289,2 277,1 265,1 349,3 337,2 325,1 313,2 301,2 289,1 277,2 265,2
349,2 337,2 325,2 313,1 301,2 289,2 277,2 265,1 253,2 349,1 337,2 325,2 313,2 301,2 289,2 277,1 265,2
253,3 337,3 325,2 313,2 301,1 289,2 277,2 265,2 253,4 337,2 325,2 313,2 301,2 289,2 277,2 265,1 253,6
-469,1 -445,1 -421,1 -433,1 -409,1 -385,1 -421,1 -409,1 -385,1 -361,1 -397,2 -385,1 -361,1 -349,1 -385,2
-373,1 -361,1 -349,1 469,1 -373,3 -361,1 433,1 409,1 397,1 -373,1 469,1 445,1 421,1 409,1 385,1 373,1
361,1 433,1 421,1 409,1 397,1 385,1 373,1 361,1 349,2 409,2 397,1 385,1 373,1 361,1 349,2 337,1 325,1
397,1 385,2 373,1 361,1 349,2 337,1 325,2 313,1 385,1 373,2 361,1 349,2 337,2 325,1 313,2 301,1 373,2
361,1 349,2 337,2 325,1 313,2 301,1 289,2 361,2 349,2 337,2 325,2 313,1 301,2 289,2 277,1 361,2 349,1
337,2 325,2 313,2 301,2 289,1 277,2 265,1 349,3 337,2 325,1 313,2 301,2 289,2 277,2 265,1 253,1 349,2
337,2 325,2 313,2 301,2 289,1 277,2 265,2 253,2 349,1 337,2 325,2 313,2 301,2 289,2 277,2 265,1 253,4
337,3 325,2 313,2 301,2 289,2 277,2 265,1 253,5 -481,1 -445,1 -433,2 -421,1 -397,1 -421,1 -409,1 -397,1
-373,1 -409,1 -397,1 -385,1 -373,1 -349,1 -397,2 -385,1 -361,1 -349,1 469,1 -385,2 -373,1 481,1 445,1
421,1 397,1 -373,1 469,1 445,1 421,1 409,1 397,1 385,1 373,1 445,1 433,1 421,1 409,1 397,1 385,1 373,1
361,1 349,1 421,1 409,1 397,1 385,1 373,2 361,1 349,1 337,2 397,2 385,1 373,2 361,1 349,2 337,1 325,1
313,1 385,2 373,2 361,1 349,2 337,1 325,2 313,1 301,1 373,2 361,2 349,2 337,1 325,2 313,2 301,1 289,1
373,1 361,2 349,2 337,2 325,1 313,2 301,2 289,1 277,1 361,2 349,2 337,2 325,2 313,2 301,1 289,2 277,2
361,1 349,2 337,2 325,2 313,2 301,2 289,1 277,2 265,2 349,3 337,2 325,2 313,1 301,2 289,2 277,2 265,1
253,2 349,2 337,2 325,2 313,2 301,2 289,2 277,2 265,1 253,3 -481,1 -457,1 -433,1 -445,1 -421,1 -397,1
-433,1 -421,1 -397,1 -373,1 -409,2 -397,1 -373,1 -361,1 -397,2 -385,1 -373,1 -361,1 481,1 -385,2 -373,1
481,1 445,1 421,1 409,1 -385,1 481,1 445,1 433,1 421,1 409,1 385,1 373,1 445,1 433,1 421,1 409,1 397,1
385,1 373,1 361,2 421,1 409,2 397,1 385,1 373,1 361,2 349,1 337,1 409,1 397,1 385,2 373,1 361,2 349,1
337,2 325,1 397,1 385,2 373,1 361,2 349,1 337,2 325,1 313,2 385,1 373,2 361,2 349,2 337,1 325,2 313,1
301,2 373,2 361,2 349,2 337,1 325,2 313,2 301,1 289,2 373,1 361,2 349,2 337,2 325,2 313,1 301,2 289,2
277,1 361,2 349,2 337,2 325,2 313,2 301,2 289,1 277,2 265,1 361,1 349,2 337,2 325,2 313,2 301,2 289,2
277,2 265,1 253,1 349,3 337,2 325,2 313,2 301,2 289,1 277,2 265,2 253,2 -481,1 -457,1 -445,2 -433,1
-409,1 -433,1 -421,1 -397,1 -385,1 -421,1 -409,1 -397,1 -385,1 -361,1 -409,1 -397,2 -373,1 -361,1 481,1
-397,2 -385,1 481,1 457,1 433,1 409,1 -385,1 481,1 457,1 433,1 421,1 409,1 397,1 385,1 445,2 421,2 409,1
397,1 385,1 373,1 361,1 421,2 409,1 397,1 385,2 373,1 361,1 349,2 409,2 397,1 385,1 373,2 361,1 349,2
337,1 325,1 397,2 385,1 373,2 361,1 349,2 337,2 325,1 313,1 385,2 373,2 361,2 349,1 337,2 325,2 313,1
301,1 385,1 373,2 361,2 349,1 337,2 325,2 313,2 301,1 289,1 373,2 361,2 349,2 337,1 325,2 313,2 301,2
289,2 373,1 361,2 349,2 337,2 325,2 313,2 301,1 289,2 277,2 361,2 349,2 337,2 325,2 313,2 301,2 289,2
277,1 265,2 -481,1 -469,1 -445,2 -433,1 -409,1 -433,1 -421,1 -409,1 -385,1 -421,2 -397,1 -385,1 -373,1
-409,2 -397,1 -385,1 -373,1 481,1 -397,2 -385,1 481,1 457,1 433,1 421,1 -397,1 481,1 457,1 445,1 433,1
409,1 397,1 385,1 457,1 445,1 433,1 421,1 409,1 397,1 385,1 373,2 433,1 421,1 409,2 397,1 385,1 373,2
361,1 349,1 409,2 397,2 385,1 373,2 361,1 349,2 337,1 397,2 385,2 373,1 361,2 349,2 337,1 325,2 397,1
385,2 373,1 361,2 349,2 337,2 325,1 313,2 385,2 373,2 361,1 349,2 337,2 325,2 313,1 301,2 373,3 361,1
349,2 337,2 325,2 313,2 301,2 289,1 373,2 361,2 349,2 337,2 325,1 313,2 301,2 289,2 277,1 361,3 349,2
337,2 325,2 313,2 301,2 289,1 277,2 265,1 -481,1 -469,1 -445,1 -457,1 -433,1 -421,1 -445,1 -433,1 -409,1
-397,1 -433,1 -421,1 -409,1 -385,1 -373,1 -421,1 -409,1 -397,1 -385,1 -373,1 481,1 -409,1 -397,2 481,1
457,1 445,1 421,1 -397,1 481,1 457,1 445,1 433,1 421,1 409,1 397,1 457,1 445,1 433,1 421,1 409,1 397,2
385,1 373,1 433,2 421,1 409,1 397,1 385,2 373,1 361,2 421,1 409,2 397,1 385,2 373,1 361,2 349,1 337,1
409,1 397,2 385,1 373,2 361,2 349,1 337,2 325,1 397,2 385,1 373,2 361,2 349,2 337,1 325,2 313,1 385,2
373,2 361,2 349,2 337,2 325,1 313,2 301,1 385,1 373,2 361,2 349,2 337,2 325,2 313,1 301,2 289,1 373,2
361,2 349,2 337,2 325,2 313,2 301,2 289,1 277,1 373,1 361,3 349,2 337,2 325,2 313,1 301,3 289,1 277,2
-409,1 -385,1 -361,1 -373,1 -361,1 -337,1 -349,2 -337,1 -313,1 -337,2 -325,1 409,1 385,1 -325,1 409,1
385,1 373,1 361,1 349,1 385,1 373,1 361,1 349,2 337,1 325,1 361,2 349,1 337,2 325,1 313,1 301,1 349,2
337,1 325,2 313,1 301,2 289,1 -409,1 -385,1 -373,2 -361,1 -337,1 -361,1 -349,1 -337,1 -325,1 -337,3 409,1
385,1 -337,1 409,1 397,1 373,1 361,1 349,1 385,2 373,1 361,1 349,1 337,1 325,1 373,1 361,1 349,2 337,1
325,1 313,2 349,2 337,2 325,1 313,2 301,1 289,1 -421,1 -397,1 -373,2 -361,1 -349,1 -361,2 -349,1 -325,1
-349,2 -337,1 409,1 385,1 433,1 409,1 397,1 385,1 361,2 397,1 385,1 373,1 361,1 349,1 337,2 373,1 361,2
349,1 337,1 325,2 313,1 361,1 349,2 337,1 325,2 313,1 301,2 -421,1 -397,1 -373,1 -385,1 -373,1 -349,1
-361,2 -349,1 -325,1 -349,2 457,1 409,1 397,1 433,1 409,1 397,1 385,1 373,1 361,1 397,1 385,1 373,1 361,2
349,1 337,1 373,2 361,1 349,2 337,1 325,1 313,1 361,2 349,1 337,2 325,1 313,2 301,1 -433,1 -397,1 -385,2
-373,1 -361,1 -373,1 -361,1 -349,1 -337,1 -361,2 445,1 421,1 397,1 433,1 421,1 397,1 385,1 373,1 361,1
397,1 385,2 373,1 361,1 349,1 337,1 385,1 373,1 361,2 349,1 337,1 325,2 361,2 349,2 337,1 325,2 313,1
301,1 -433,1 -409,1 -385,1 -397,1 -385,1 -361,1 -373,2 -361,1 -337,1 -361,2 445,1 421,1 397,1 433,1 421,1
409,1 397,1 373,2 397,2 385,1 373,1 361,1 349,2 385,1 373,2 361,1 349,2 337,1 325,1 -445,1 -409,1 -397,2
-385,1 -361,1 -385,1 -373,1 -361,1 -349,1 -361,2 445,1 421,1 409,1 433,1 421,1 409,1 397,1 385,1 373,1
409,1 397,1 385,1 373,2 361,1 349,1 385,2 373,1 361,2 349,1 337,1 325,1 -445,1 -421,1 -397,2 -385,1
-373,1 -385,2 -373,1 -349,1 -373,2 445,1 421,1 409,1 433,1 421,1 409,1 397,1 385,1 373,1 409,1 397,2
385,1 373,1 361,1 349,1 -457,1 -421,1 -397,1 -409,1 -397,1 -373,1 -385,2 -373,1 -349,1 -373,1 481,1 445,1
433,1 409,1 445,1 433,1 409,2 397,1 385,1 409,2 397,1 385,1 373,2 361,1 -457,1 -433,1 -409,2 -397,1
-385,1 -397,1 -385,1 -373,1 -361,1 -385,1 481,1 445,1 433,1 421,1 445,1 433,1 421,1 409,1 397,1 385,1
421,1 409,1 397,1 385,2 373,1 361,1 -469,1 -433,1 -409,1 -421,1 -409,1 -385,1 -397,2 -385,1 -361,1 -385,1
481,1 457,1 433,1 421,1 445,1 433,1 421,1 409,1 397,1 385,1 -481,1 -445,1 -421,2 -409,1 -397,1 -409,1
-397,1 -385,1 -373,1 -385,1 481,1 457,1 445,1 421,1 445,1 433,2 421,1 409,1 397,1 -481,1 -445,1 -421,1
-433,1 -421,1 -397,1 -409,2 -397,1 -373,1 -397,1 481,1 457,1 445,1 433,1 457,1 445,1 433,1 421,1 409,1
397,1 -481,1 -457,1 -433,2 -421,1 -397,1 -421,1 -409,1 -397,1 -385,1 -397,1 481,1 457,1 445,1 433,1 -1,54
1,1 -1,9 1,2 -1,8 1,4 -1,8 1,5 -1,8 1,6 -1,9 1,6 -1,8 1,8 -1,8 1,9 -1,7 1,11 -1,6 1,13 -1,6 1,14 -1,5
1,16 -1,5 1,17 -1,4 1,19 -1,4 1,20 -1,4 1,21 -1,4 1,22 -1,3 1,23 -1,3 1,21 -1,3 1,19 -1,3 1,17 -1,3 1,16
-1,3 1,14 -1,3 1,13 -1,2 1,13 -1,2 1,11 -1,2 1,10 -1,2 1,9 -1,2 1,7 -1,2 1,6 -1,2 1,6 -1,2 1,5 -1,1 1,5
-1,1 1,5 -1,1 1,4 -1,1 1,4 -1,1 1,3 -1,1 1,3 -1,1 1,2 -1,1 1,2 -1,1 1,2 -1,1 1,9 -205,2 -217,1 -205,2
-229,1 -205,2 -217,1 -241,1 -205,2 -217,1 -229,1 -253,1 -217,2 -229,1 -241,1 -253,2 -217,2 -229,1 -241,1
-253,3 -217,1 -229,1 -241,1 -253,5 -229,2 -241,1 -253,6 -229,1 -241,1 -253,8 -229,1 -241,1 -253,8 241,1
-241,1 -253,8 229,1 253,2 -229,1 -253,8 253,4 -229,1 -253,7 241,1 253,5 -253,10 253,5 -253,9 253,7 -253,8
253,9 -253,7 253,11 -253,7 253,12 -253,6 253,14 -253,6 253,15 -253,5 253,17 -253,5 253,18 -253,4 289,1
253,19 -253,4 253,21 -253,3 361,1 253,22 -289,1 -253,2 325,1 253,23 -313,1 -253,2 289,1 253,22 -349,1
-253,2 253,21 -277,1 -253,2 277,1 253,18 -289,1 -253,2 253,17 -301,1 -253,1 385,1 253,16 -325,1 -253,1
349,1 253,14 -337,1 -253,1 325,1 253,13 -289,1 -253,1 301,1 253,12 -313,1 -253,1 277,1 253,11 -337,1
-253,1 253,11 -253,1 409,1 253,8 -253,1 385,1 253,8 -253,1 373,1 253,7 -253,1 349,1 253,6 -253,1 325,1
253,6 -253,1 313,1 253,5 -265,1 301,1 253,4 -277,1 277,1 253,4 433,1 253,4 433,1 253,4 421,1 253,3 409,1
253,3 385,1 253,3 361,1 253,2 337,1 253,2 313,1 253,2 289,1 253,5 -205,2 -217,1 -193,1 -205,1 -229,1
-205,2 -217,1 -241,1 -205,2 -217,1 -229,1 -253,1 -217,2 -229,1 -241,1 -253,2 -217,2 -229,1 -253,4 -217,1
-229,1 -241,1 -253,5 -229,1 -241,2 -253,6 -229,1 -241,1 -253,8 -241,1 -253,9 253,1 -241,1 -253,8 229,1
253,2 -229,1 -253,8 253,4 -229,1 -253,7 253,6 -253,10 253,5 -253,9 253,7 -253,8 253,9 -253,7 253,11
-253,6 277,1 253,12 -253,6 253,14 -253,5 277,1 253,15 -253,4 325,1 253,17 -253,4 289,1 253,18 -253,3
349,1 265,1 253,19 -253,3 325,1 253,21 -253,3 301,1 253,22 -265,1 -253,1 361,1 277,1 253,23 -277,1 -253,1
349,1 265,1 253,23 -289,1 -253,1 337,1 253,22 -253,2 337,1 253,20 -265,1 409,1 325,1 253,18 -265,1 397,1
313,1 253,17 -277,1 385,1 289,1 253,15 -289,1 373,1 277,1 253,14 -265,1 361,1 265,1 253,13 433,1 349,1
253,12 433,1 349,1 253,11 397,1 325,1 253,9 397,1 313,1 253,8 385,1 301,1 253,8 385,1 289,1 253,7 373,1
277,1 253,6 373,1 277,1 253,6 361,1 265,1 253,5 361,1 253,6 337,1 253,5 337,1 253,4 325,1 253,4 325,1
253,4 313,1 253,3 301,1 253,3 289,1 253,3 277,1 253,2 265,1 253,2 -205,2 -217,1 -193,1 -205,1 -229,1
-193,1 -205,1 -217,1 -241,1 -205,2 -217,1 -241,1 -253,1 -205,1 -217,1 -229,1 -241,1 -253,2 -217,2 -229,1
-253,4 -217,1 -229,1 -241,1 -253,5 -229,1 -241,1 -253,7 -229,1 -241,1 -253,8 -241,1 -253,9 253,1 -241,1
-253,9 253,2 -241,1 -253,8 253,4 -241,1 -253,7 253,6 -253,9 265,1 253,5 -253,8 265,1 253,7 -253,7 289,1
253,9 -253,7 253,11 -253,6 265,1 253,12 -253,5 289,1 253,14 -253,4 325,1 265,1 253,15 -253,3 349,1 301,1
253,17 -253,3 325,1 277,1 253,18 -253,2 361,1 313,1 253,20 -253,2 349,1 301,1 253,21 -253,1 385,1 337,1
277,1 253,22 -253,1 373,1 325,1 265,1 253,23 -265,1 373,1 313,1 253,25 409,1 361,1 301,1 253,23 409,1
361,1 313,1 253,21 397,1 361,1 301,1 253,19 397,1 349,1 289,1 253,18 385,1 337,1 277,1 253,16 385,1 325,1
265,1 253,15 373,1 325,1 265,1 253,14 373,1 313,1 253,13 373,1 313,1 253,12 349,1 301,1 253,10 349,1
289,1 253,9 337,1 289,1 253,9 337,1 277,1 253,8 337,1 265,1 253,7 325,1 265,1 253,7 325,1 265,1 253,6
325,1 253,7 313,1 253,6 301,1 253,5 301,1 253,5 301,1 253,5 289,1 253,4 277,1 253,4 277,1 253,4 -193,2
-205,1 -181,1 -205,1 -229,1 -193,1 -205,1 -217,1 -253,1 -193,1 -205,1 -217,1 -241,1 -253,1 -205,2 -229,1
-241,1 -253,2 -205,1 -217,1 -229,1 -253,4 -217,1 -229,1 -241,1 -253,5 -229,1 -241,1 -253,7 -229,1 -253,9
-241,1 -253,9 253,1 -241,1 -253,9 253,2 -241,1 -253,8 253,4 -253,8 253,6 -253,9 265,1 253,5 -253,8 265,1
253,7 -253,7 277,1 253,9 -253,6 289,1 253,11 -253,5 313,1 265,1 253,12 -253,4 325,1 289,1 253,14 -253,3
349,1 301,1 265,1 253,15 -253,2 373,1 325,1 289,1 253,17 -253,2 349,1 313,1 277,1 253,18 -253,1 373,1
337,1 301,1 265,1 253,19 -253,1 361,1 325,1 289,1 253,21 385,1 349,1 313,1 277,1 253,22 373,1 349,1 313,1
265,1 253,23 373,1 337,1 301,1 265,1 253,24 373,1 337,1 289,1 253,24 373,1 337,1 301,1 253,22 361,1 337,1
289,1 253,21 361,1 325,1 277,1 253,19 361,1 313,1 277,1 253,18 349,1 313,1 265,1 253,16 349,1 313,1 265,1
253,15 349,1 301,1 253,14 349,1 301,1 253,13 325,1 289,1 253,11 325,1 289,1 253,10 325,1 277,1 253,10
325,1 277,1 253,9 313,1 265,1 253,8 313,1 265,1 253,8 313,1 265,1 253,7 313,1 253,7 301,1 253,7 289,1
253,6 289,1 253,6 289,1 253,5 277,1 253,5 -193,2 -205,1 -169,1 -205,1 -229,1 -181,1 -193,1 -217,1 -253,1
-169,1 -193,1 -217,1 -241,1 -253,1 -181,1 -205,1 -229,1 -253,3 -193,1 -217,1 -241,1 -253,4 -217,1 -229,1
-253,6 -217,1 -241,1 -253,7 -229,1 -253,9 -241,1 -253,9 253,1 -253,10 253,2 -253,9 253,4 -253,8 253,6
-253,9 265,1 253,5 -253,8 265,1 253,7 -253,6 325,1 277,1 253,9 -253,5 325,1 289,1 253,11 -253,4 337,1
301,1 265,1 253,12 -253,3 349,1 313,1 277,1 253,14 -253,2 349,1 325,1 301,1 265,1 253,15 -253,1 373,1
337,1 313,1 289,1 253,17 385,1 361,1 325,1 301,1 265,1 253,18 373,1 349,1 325,1 289,1 265,1 253,19 361,1
337,1 313,1 277,1 253,21 361,1 337,1 301,1 277,1 253,22 349,1 337,1 301,1 265,1 253,23 349,1 325,1 289,1
265,1 253,24 349,1 325,1 289,1 253,25 349,1 325,1 289,1 253,23 349,1 313,1 289,1 253,22 337,1 313,1 277,1
253,20 337,1 301,1 277,1 253,19 337,1 301,1 265,1 253,17 325,1 301,1 265,1 253,16 325,1 301,1 253,16
325,1 289,1 253,14 313,1 289,1 253,12 313,1 277,1 253,11 313,1 277,1 253,11 313,1 265,1 253,10 301,1
265,1 253,9 301,1 265,1 253,9 301,1 265,1 253,8 301,1 253,8 289,1 253,7 289,1 253,7 289,1 253,7 -193,2
-217,1 -169,1 -205,1 -229,1 -181,1 -205,1 -229,1 -253,1 -181,1 -205,1 -229,1 -253,2 -205,1 -217,1 -241,1
-253,3 -217,1 -229,1 -253,5 -229,1 -253,7 -241,1 -253,28 253,1 -253,9 253,3 -253,9 253,4 -253,8 253,6
-253,8 289,1 253,6 -253,6 337,1 289,1 253,8 -253,5 325,1 289,1 265,1 253,9 -253,4 325,1 301,1 277,1
253,11 -253,2 361,1 325,1 301,1 277,1 253,13 -253,1 361,1 337,1 313,1 289,1 265,1 253,14 361,1 349,1
325,1 301,1 277,1 253,16 349,1 337,1 313,1 289,1 265,1 253,17 349,1 325,1 313,1 289,1 265,1 253,18 337,1
325,1 301,1 277,1 253,20 337,1 313,1 301,1 265,1 253,21 325,1 313,1 289,1 265,1 253,22 325,1 313,1 289,1
253,24 325,1 301,1 277,1 253,25 325,1 301,1 277,1 253,26 325,1 301,1 277,1 253,24 325,1 301,1 265,1
253,23 313,1 289,1 265,1 253,21 313,1 289,1 265,1 253,19 313,1 289,1 253,19 313,1 289,1 253,18 313,1
277,1 253,16 301,1 277,1 253,15 301,1 265,1 253,13 301,1 265,1 253,12 289,1 265,1 253,11 289,1 265,1
253,11 289,1 253,11 289,1 253,10 289,1 253,10 277,1 253,9 277,1 253,8 -205,1 -193,1 -217,1 -169,1 -217,1
-241,1 -193,1 -205,1 -241,1 -253,1 -193,1 -217,1 -241,1 -253,2 -217,1 -229,1 -253,4 -229,1 -253,43 253,1
-253,9 253,3 -253,8 265,1 253,4 -253,7 277,1 253,6 -253,7 313,1 277,1 253,6 -253,5 337,1 301,1 277,1
253,8 -253,3 349,1 325,1 301,1 277,1 253,10 -253,2 337,1 325,1 301,1 289,1 265,1 253,11 361,1 349,1 325,1
313,1 289,1 277,1 253,13 349,1 337,1 313,1 301,1 277,1 265,1 253,14 337,1 325,1 313,1 289,1 277,1 253,16
325,2 301,1 289,1 265,1 253,17 325,1 313,1 301,1 277,1 253,19 325,1 313,1 289,1 265,1 253,20 325,1 301,1
289,1 265,1 253,21 313,1 301,1 277,1 253,23 313,1 301,1 277,1 253,24 313,1 289,1 265,1 253,25 313,1 289,1
265,1 253,26 313,1 289,1 265,1 253,25 301,1 289,1 265,1 253,24 301,1 289,1 253,23 301,1 277,1 253,21
301,1 277,1 253,20 301,1 277,1 253,18 289,1 277,1 253,17 289,1 265,1 253,16 289,1 265,1 253,14 289,1
265,1 253,13 277,1 253,13 277,1 253,12 277,1 253,12 277,1 253,11 277,1 253,10 277,1 253,10 -205,2 -229,1
-181,1 -229,1 -253,1 -193,1 -217,1 -253,2 -217,1 -229,1 -253,3 -229,1 -241,1 -253,47 265,1 253,1 -253,8
277,1 253,3 -253,7 289,1 253,5 -253,6 313,1 265,1 253,6 -253,5 337,1 313,1 289,1 265,1 253,6 -253,3 349,1
325,1 301,1 289,1 265,1 253,8 -253,1 361,1 337,1 325,1 301,1 289,1 265,1 253,10 337,2 325,1 313,1 289,1
277,1 253,12 337,1 325,1 313,1 301,1 277,1 265,1 253,13 325,1 313,1 301,1 289,1 277,1 253,15 325,1 313,1
301,1 277,1 265,1 253,16 313,1 301,1 289,1 277,1 253,18 313,1 301,1 289,1 265,1 253,19 313,1 301,1 277,1
265,1 253,20 301,1 289,1 277,1 253,22 301,1 289,1 277,1 253,23 301,1 289,1 265,1 253,24 301,1 289,1 265,1
253,25 301,1 277,1 265,1 253,26 301,1 277,1 265,1 253,26 289,1 277,1 253,25 289,1 277,1 253,24 289,1
277,1 253,22 289,1 265,1 253,21 289,1 265,1 253,19 289,1 265,1 253,18 289,1 265,1 253,17 277,1 253,16
277,1 253,15 277,1 253,14 277,1 253,13 265,1 253,12 265,1 253,12 -205,2 -229,1 -193,1 -229,1 -253,1
-217,1 -229,1 -253,2 -229,1 -241,1 -253,52 253,2 -253,7 313,1 265,1 253,3 -253,6 313,1 277,1 253,5 -253,5
325,1 289,1 253,7 -253,3 349,1 325,1 313,1 301,1 277,1 253,7 -253,1 349,1 337,1 325,1 313,1 289,1 277,1
265,1 253,8 337,1 325,2 313,1 301,1 277,1 265,1 253,10 325,2 313,1 301,1 289,1 265,1 253,12 325,1 313,1
301,1 289,1 277,1 265,1 253,13 313,2 301,1 277,1 265,1 253,15 313,1 301,1 289,1 277,1 265,1 253,16 301,2
289,1 265,1 253,18 301,1 289,1 277,1 265,1 253,19 301,1 289,1 277,1 253,21 301,1 289,1 265,1 253,22 289,1
277,1 265,1 253,23 289,1 277,1 265,1 253,24 289,1 277,1 253,26 289,1 277,1 253,27 289,1 277,1 253,28
289,1 277,1 253,26 289,1 265,1 253,25 277,1 265,1 253,23 277,1 265,1 253,22 277,1 265,1 253,20 277,1
265,1 253,19 277,1 253,19 265,1 253,17 265,1 253,16 265,1 253,15 265,1 253,14 265,1 253,13 -217,2 -241,1
-193,1 -241,1 -253,1 -229,1 -241,1 -253,2 -241,1 -253,43 289,1 -253,8 289,1 253,2 -253,7 289,1 265,1
253,3 -253,6 301,1 265,1 253,5 -253,5 301,1 277,1 253,7 -253,1 361,1 337,1 325,1 313,1 301,1 289,1 277,1
253,7 337,2 325,1 313,1 301,1 289,1 277,1 253,9 325,2 313,1 301,1 289,1 277,1 265,1 253,10 313,2 301,1
289,1 277,1 265,1 253,12 313,2 301,1 289,1 277,1 265,1 253,13 313,1 301,1 289,1 277,1 265,1 253,15 301,2
289,1 277,1 253,17 301,1 289,1 277,1 265,1 253,18 301,1 289,1 277,1 265,1 253,19 289,2 265,1 253,21 289,1
277,1 265,1 253,22 289,1 277,1 265,1 253,23 289,1 277,1 265,1 253,24 289,1 277,1 253,26 289,1 265,1
253,27 289,1 277,1 253,28 277,1 265,1 253,28 277,1 265,1 253,26 277,1 265,1 253,24 277,1 265,1 253,23
277,1 265,1 253,21 277,1 253,21 277,1 253,20 265,1 253,18 265,1 253,17 265,1 253,16 -217,2 -241,1 -205,1
-253,2 -241,1 -253,47 277,1 -253,7 313,1 277,1 253,2 -253,6 313,1 289,1 253,4 -253,5 313,1 289,1 265,1
253,5 -253,4 313,1 301,1 277,1 253,7 337,2 325,1 313,2 301,1 289,1 265,1 253,7 325,2 313,1 301,1 289,2
265,1 253,9 313,2 301,2 289,1 277,1 265,1 253,10 313,1 301,2 289,1 277,1 265,1 253,12 301,2 289,1 277,1
265,1 253,14 301,2 289,1 277,1 265,1 253,15 301,1 289,1 277,1 265,1 253,17 289,2 277,1 265,1 253,18 289,2
277,1 265,1 253,19 289,1 277,1 265,1 253,21 289,1 277,1 265,1 253,22 289,1 277,1 265,1 253,23 289,1 277,1
253,25 277,1 265,1 253,26 277,1 265,1 253,27 277,1 265,1 253,28 277,1 265,1 253,29 277,1 265,1 253,27
277,1 265,1 253,25 277,1 265,1 253,24 277,1 253,23 277,1 253,22 277,1 253,21 265,1 253,19 265,1 253,18
-217,1 -229,1 -253,1 -217,1 -253,49 313,1 277,1 -253,7 301,1 277,1 253,2 -253,6 301,1 277,1 265,1 253,3
-253,4 325,1 301,1 289,1 265,1 253,5 -253,3 337,1 313,1 289,1 277,1 253,7 325,3 313,1 301,1 289,1 277,1
265,1 253,7 313,3 301,1 289,1 277,1 265,1 253,9 313,2 301,1 289,2 277,1 265,1 253,10 313,1 301,2 289,1
277,1 265,1 253,12 301,2 289,1 277,1 265,1 253,14 301,1 289,2 277,1 265,1 253,15 301,1 289,1 277,1 265,1
253,17 289,2 277,1 265,1 253,18 289,1 277,2 265,1 253,19 289,1 277,1 265,1 253,21 289,1 277,1 265,1
253,22 289,1 277,1 265,1 253,23 277,2 265,1 253,24 277,1 265,1 253,26 277,1 265,1 253,27 277,1 265,1
253,28 277,1 265,1 253,29 277,1 265,1 253,28 277,1 265,1 253,26 277,1 265,1 253,25 277,1 265,1 253,23
277,1 253,23 265,1 253,22 265,1 253,20 -229,2 -253,1 -217,1 -253,49 301,1 277,1 -253,6 325,1 301,1 277,1
253,2 -253,5 325,1 301,1 277,1 265,1 253,3 -253,4 325,1 301,1 289,1 265,1 253,5 -253,2 349,1 325,1 301,1
289,1 277,1 253,7 325,2 313,2 301,1 289,1 277,1 265,1 253,7 313,2 301,2 289,1 277,2 265,1 253,8 313,1
301,2 289,2 277,1 265,1 253,10 301,2 289,2 277,1 265,1 253,12 301,2 289,1 277,1 265,2 253,13 301,1 289,2
277,1 265,1 253,15 301,1 289,1 277,1 265,2 253,16 289,2 277,1 265,1 253,18 289,1 277,2 265,1 253,19 289,1
277,1 265,1 253,21 289,1 277,1 265,1 253,22 277,2 265,1 253,23 277,2 265,1 253,24 277,2 253,26 277,1
265,1 253,27 277,1 265,1 253,28 277,1 265,1 253,29 277,1 265,1 253,29 277,1 265,1 253,27 277,1 265,1
253,26 277,1 265,1 253,24 277,1 265,1 253,23 277,1 253,23 -229,2 -253,1 -229,1 -253,48 337,1 301,1 277,1
-253,6 325,1 301,1 277,1 265,1 253,1 -253,4 349,1 313,1 301,1 289,1 265,1 253,3 -253,3 337,1 313,1 301,1
289,1 277,1 253,5 -253,2 337,1 313,1 301,1 289,1 277,1 265,1 253,6 325,2 313,2 301,1 289,2 277,1 265,1
253,6 313,2 301,2 289,2 277,1 265,1 253,8 313,1 301,2 289,2 277,1 265,1 253,10 301,2 289,2 277,1 265,1
253,12 301,2 289,1 277,2 265,1 253,13 301,1 289,2 277,1 265,1 253,15 301,1 289,1 277,2 265,1 253,16 289,2
277,1 265,1 253,18 289,2 277,1 265,1 253,19 289,1 277,2 265,1 253,20 289,1 277,1 265,1 253,22 289,1 277,1
265,1 253,23 277,2 265,1 253,24 277,2 265,1 253,25 277,2 265,1 253,26 277,2 265,1 253,27 277,1 265,1
253,29 277,1 265,1 253,30 277,1 265,1 253,29 277,1 265,1 253,27 277,1 265,1 253,26 277,1 265,1 253,24
277,1 265,1 253,23 -229,2 -253,1 -241,1 -253,48 325,1 301,1 277,1 -253,5 349,1 313,1 301,1 277,1 265,1
253,1 -253,4 337,1 313,1 301,1 289,1 265,1 253,3 -253,2 349,1 325,1 313,1 301,1 289,1 277,1 253,5 373,1
349,1 325,1 313,1 301,1 289,1 277,1 265,1 253,6 325,1 313,3 301,1 289,2 277,1 265,1 253,6 313,2 301,2
289,2 277,1 265,1 253,8 313,1 301,2 289,2 277,1 265,1 253,10 301,3 289,1 277,1 265,2 253,11 301,2 289,2
277,1 265,1 253,13 301,1 289,2 277,1 265,2 253,14 301,1 289,1 277,2 265,1 253,16 289,2 277,1 265,2 253,17
289,2 277,1 265,1 253,19 289,1 277,2 265,1 253,20 289,1 277,1 265,2 253,21 289,1 277,1 265,1 253,23 289,1
277,1 265,1 253,24 277,2 265,1 253,25 277,2 265,1 253,26 277,2 265,1 253,27 277,2 265,1 253,28 277,1
265,1 253,30 277,1 265,1 253,30 277,1 265,1 253,28 277,1 265,1 253,27 277,1 265,1 253,25 277,1 265,1
253,24 -217,1 -229,1 -253,1 -241,1 -253,48 325,1 301,1 289,1 -253,5 337,1 313,1 301,1 289,1 277,1 253,1
-253,3 361,1 325,1 313,1 301,1 289,1 277,1 253,3 -253,2 349,1 325,1 313,1 301,1 289,1 277,1 265,1 253,4
361,1 349,1 325,1 313,1 301,1 289,2 265,1 253,6 325,1 313,3 301,2 289,1 277,1 265,1 253,6 313,2 301,2
289,2 277,1 265,1 253,8 313,1 301,2 289,2 277,2 265,1 253,9 301,3 289,1 277,2 265,1 253,11 301,2 289,2
277,1 265,1 253,13 301,2 289,1 277,2 265,1 253,14 301,1 289,2 277,1 265,1 253,16 289,2 277,2 265,1 253,17
289,2 277,1 265,2 253,18 289,2 277,1 265,1 253,20 289,1 277,2 265,1 253,21 289,1 277,2 265,1 253,22 289,1
277,1 265,2 253,23 289,1 277,1 265,1 253,25 289,1 277,1 265,1 253,26 289,1 277,1 265,1 253,27 289,1 277,1
265,1 253,28 277,2 265,1 253,29 277,2 265,1 253,30 277,1 265,1 253,30 277,1 265,1 253,28 277,1 265,1
253,27 277,1 265,1 253,25 -229,1 -253,43 337,1 -253,6 349,1 325,1 301,1 289,1 -253,4 361,1 337,1 313,1
301,1 289,1 277,1 253,1 -253,3 349,1 325,1 313,1 301,1 289,1 277,1 265,1 253,2 385,1 361,1 337,1 325,1
313,1 301,1 289,1 277,1 265,1 253,4 349,1 337,1 325,1 313,1 301,2 289,1 277,1 265,1 253,5 313,4 301,2
289,1 277,1 265,2 253,5 313,2 301,2 289,2 277,2 265,1 253,7 313,1 301,3 289,1 277,2 265,1 253,9 301,3
289,2 277,1 265,1 253,11 301,2 289,2 277,1 265,2 253,12 301,2 289,1 277,2 265,1 253,14 301,1 289,2 277,1
265,2 253,15 289,3 277,1 265,1 253,17 289,2 277,2 265,1 253,18 289,2 277,1 265,2 253,19 289,2 277,1 265,1
253,21 289,1 277,2 265,1 253,22 289,1 277,2 265,1 253,23 289,1 277,1 265,2 253,24 289,1 277,1 265,1
253,26 289,1 277,1 265,1 253,27 289,1 277,1 265,1 253,28 289,1 277,1 265,1 253,29 277,2 265,1 253,30
277,2 265,1 253,30 277,2 265,1 253,28 277,1 265,2 253,27 277,1 265,1 253,26 -241,1 -253,43 325,1 -253,6
337,1 325,1 301,1 289,1 -253,4 349,1 325,1 313,1 301,1 289,1 277,1 265,1 -253,2 361,1 337,1 325,1 313,1
301,1 289,1 277,1 265,1 253,2 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,4 349,1 337,1
325,1 313,1 301,2 289,1 277,1 265,1 253,5 313,4 301,2 289,1 277,2 265,1 253,5 313,3 301,2 289,1 277,2
265,1 253,7 313,1 301,3 289,2 277,1 265,1 253,9 301,3 289,2 277,1 265,2 253,10 301,2 289,2 277,2 265,1
253,12 301,2 289,2 277,1 265,2 253,13 301,1 289,2 277,2 265,1 253,15 301,1 289,2 277,1 265,2 253,16 289,2
277,2 265,1 253,18 289,2 277,2 265,1 253,19 289,2 277,1 265,2 253,20 289,2 277,1 265,1 253,22 289,1 277,2
265,1 253,23 289,1 277,2 265,1 253,24 289,1 277,1 265,2 253,25 289,1 277,2 265,1 253,26 289,1 277,1 265,2
253,27 289,1 277,1 265,1 253,29 289,1 277,1 265,1 253,30 289,1 277,1 265,1 253,31 277,2 265,1 253,30
277,2 265,1 253,28 -241,1 -253,42 361,1 325,1 -253,5 361,1 337,1 325,1 313,1 301,1 -253,3 373,1 349,1
337,1 313,1 301,1 289,1 277,1 265,1 -253,1 373,1 349,1 337,1 325,1 313,1 301,2 289,1 277,1 253,2 361,1
349,1 337,1 325,1 313,1 301,2 289,1 277,1 265,1 253,3 337,2 325,1 313,2 301,1 289,1 277,1 265,1 253,5
325,1 313,3 301,2 289,2 277,1 265,1 253,5 313,3 301,2 289,2 277,1 265,2 253,6 313,2 301,2 289,2 277,1
265,2 253,8 313,1 301,2 289,2 277,2 265,1 253,10 301,3 289,2 277,1 265,2 253,11 301,2 289,2 277,2 265,1
253,13 301,2 289,2 277,1 265,2 253,14 301,1 289,2 277,2 265,1 253,16 301,1 289,2 277,1 265,2 253,17 301,1
289,2 277,1 265,1 253,19 289,2 277,2 265,1 253,20 289,2 277,1 265,2 253,21 289,2 277,1 265,2 253,22 289,2
277,1 265,1 253,24 289,1 277,2 265,1 253,25 289,2 277,1 265,1 253,26 289,1 277,2 265,1 253,27 289,1 277,2
265,1 253,28 289,1 277,1 265,2 253,29 289,1 277,1 265,1 253,31 289,1 277,1 265,1 253,30 289,1 277,1 265,1
253,29 -253,43 349,1 337,1 -253,5 361,1 337,1 325,1 313,1 301,1 -253,3 361,1 349,1 337,1 325,1 313,1
301,1 289,1 277,1 385,1 373,1 349,1 337,1 325,1 313,2 301,1 289,1 277,1 265,1 253,1 361,1 349,1 337,1
325,1 313,2 301,1 289,1 277,1 265,1 253,3 337,2 325,2 313,1 301,1 289,2 277,1 265,1 253,4 325,2 313,3
301,2 289,1 277,2 265,1 253,4 313,3 301,3 289,1 277,2 265,1 253,6 313,2 301,3 289,1 277,2 265,1 253,8
313,1 301,3 289,2 277,1 265,2 253,9 301,3 289,2 277,2 265,1 253,11 301,3 289,1 277,2 265,1 253,13 301,2
289,2 277,2 265,1 253,14 301,2 289,2 277,1 265,2 253,15 301,1 289,2 277,2 265,1 253,17 301,1 289,2 277,1
265,2 253,18 301,1 289,2 277,1 265,1 253,20 289,2 277,2 265,1 253,21 289,2 277,2 265,1 253,22 289,2 277,1
265,2 253,23 289,2 277,1 265,2 253,24 289,2 277,1 265,2 253,25 289,2 277,1 265,1 253,27 289,2 277,1 265,1
253,28 289,1 277,2 265,1 253,29 289,1 277,2 265,1 253,30 289,1 277,2 265,1 253,29 289,1 277,1 265,2
253,28 -265,1 -253,42 349,1 337,1 -253,5 361,1 337,1 325,1 313,1 301,1 -253,2 385,1 361,1 349,1 337,1
325,1 313,1 301,1 289,1 277,1 373,1 361,1 349,1 337,2 325,1 313,1 301,1 289,1 277,1 265,1 253,1 361,1
349,1 337,1 325,2 313,1 301,1 289,2 277,1 265,1 253,2 349,1 337,1 325,2 313,1 301,2 289,1 277,1 265,1
253,4 325,2 313,3 301,2 289,2 277,1 265,1 253,4 313,4 301,2 289,2 277,1 265,1 253,6 313,3 301,2 289,2
277,1 265,2 253,7 313,2 301,2 289,2 277,2 265,1 253,9 313,1 301,3 289,2 277,1 265,2 253,10 313,1 301,2
289,2 277,2 265,1 253,12 301,3 289,2 277,1 265,2 253,13 301,2 289,2 277,2 265,1 253,15 301,2 289,2 277,1
265,2 253,16 301,2 289,1 277,2 265,1 253,18 301,1 289,2 277,2 265,1 253,19 301,1 289,2 277,1 265,2 253,20
301,1 289,2 277,1 265,1 253,22 301,1 289,1 277,2 265,1 253,23 301,1 289,1 277,2 265,1 253,24 301,1 289,1
277,2 265,1 253,25 289,2 277,2 265,1 253,26 289,2 277,1 265,2 253,27 289,2 277,1 265,1 253,29 289,2 277,1
265,1 253,30 289,2 277,1 265,1 253,29 -289,1 -277,1 -253,1 -265,1 -253,30 361,1 325,1 -253,4 349,1 337,1
325,1 301,2 -253,1 373,1 349,1 337,1 325,1 313,1 301,1 289,2 277,1 349,1 337,1 325,1 313,2 301,1 289,2
277,1 265,1 253,1 325,2 313,1 301,2 289,2 277,1 265,1 253,3 313,2 301,2 289,2 277,1 265,1 253,5 313,1
301,2 289,2 277,2 265,1 253,6 301,3 289,3 277,2 265,1 253,6 289,4 277,2 265,2 253,8 289,3 277,2 265,2
253,10 289,2 277,2 265,2 253,12 289,1 277,3 265,2 253,13 277,3 265,2 253,15 277,3 265,2 253,16 277,2
265,2 253,18 277,2 265,2 253,19 277,2 265,1 253,21 277,1 265,2 253,22 277,1 265,2 253,23 277,1 265,2
253,24 277,1 265,2 253,25 277,1 265,1 253,27 277,1 265,1 253,28 265,2 253,29 265,2 253,30 265,2 253,31
-289,2 -253,1 -265,1 -253,2 -265,1 -253,27 361,1 337,1 -253,4 349,1 337,1 325,1 313,1 301,1 385,1 361,1
349,1 337,1 325,1 313,2 301,1 289,1 277,1 349,1 337,1 325,2 313,1 301,2 289,1 277,1 265,1 253,1 325,2
313,2 301,2 289,1 277,1 265,2 253,2 325,1 313,2 301,2 289,1 277,2 265,1 253,4 313,2 301,2 289,2 277,1
265,1 253,6 301,4 289,2 277,2 265,2 253,5 301,2 289,3 277,2 265,2 253,7 289,4 277,2 265,2 253,9 289,3
277,2 265,2 253,11 289,2 277,2 265,2 253,13 289,1 277,3 265,2 253,14 289,1 277,2 265,2 253,16 277,3 265,2
253,17 277,3 265,1 253,19 277,2 265,2 253,20 277,2 265,2 253,21 277,2 265,2 253,22 277,2 265,1 253,24
277,1 265,2 253,25 277,1 265,2 253,26 277,1 265,2 253,27 277,1 265,2 253,28 277,1 265,2 253,29 -301,1
-289,1 -253,1 -277,1 -253,2 -265,1 -253,27 361,1 337,1 -253,4 361,1 337,1 325,1 313,1 301,1 373,2 349,1
337,2 325,1 313,1 301,1 289,2 349,2 337,1 325,1 313,2 301,1 289,2 277,1 265,1 337,1 325,2 313,2 301,1
289,2 277,1 265,1 253,2 325,2 313,1 301,2 289,2 277,1 265,2 253,3 313,3 301,1 289,2 277,2 265,1 253,5
313,1 301,4 289,2 277,2 265,2 253,4 301,3 289,3 277,2 265,2 253,6 301,2 289,3 277,2 265,2 253,8 289,4
277,2 265,2 253,10 289,3 277,2 265,2 253,12 289,2 277,3 265,1 253,14 289,2 277,2 265,2 253,15 289,1 277,3
265,1 253,17 289,1 277,2 265,2 253,18 289,1 277,2 265,2 253,19 277,3 265,1 253,21 277,2 265,2 253,22
277,2 265,2 253,23 277,2 265,2 253,24 277,2 265,2 253,25 277,2 265,2 253,26 277,2 265,1 253,28 277,2
265,1 253,29 -313,1 -289,1 -265,1 -289,1 -265,1 -253,1 -289,1 -265,1 -253,2 -277,1 -265,1 -253,3 -265,2
-253,4 -265,1 -253,21 337,1 313,1 -253,5 337,1 325,1 313,1 301,1 289,1 -253,2 361,1 337,1 325,1 313,1
301,1 289,1 277,2 265,1 349,1 337,1 325,2 313,1 301,1 289,1 277,2 265,1 253,2 325,2 313,1 301,2 289,1
277,2 265,1 253,4 313,2 301,2 289,1 277,2 265,1 253,6 301,3 289,3 277,2 265,2 253,5 301,1 289,3 277,3
265,2 253,7 289,3 277,2 265,2 253,10 289,1 277,3 265,2 253,12 277,3 265,3 253,13 277,3 265,2 253,15 277,2
265,2 253,17 277,2 265,2 253,18 277,1 265,3 253,19 277,1 265,2 253,21 277,1 265,2 253,22 265,3 253,23
265,2 253,25 265,2 253,26 265,2 253,27 265,2 253,28 -313,1 -301,1 -265,1 -289,1 -277,1 -253,1 -289,1
-277,1 -253,2 -277,2 -253,3 -265,2 -253,4 -265,1 -253,21 337,1 325,1 -265,1 -253,3 373,1 349,1 325,1
313,1 301,1 289,1 -265,1 -253,1 361,1 349,1 325,1 313,2 301,1 289,1 277,1 265,1 349,2 337,1 325,1 313,1
301,2 289,1 277,1 265,2 253,1 337,1 325,1 313,2 301,1 289,2 277,1 265,2 253,3 325,1 313,2 301,1 289,2
277,2 265,1 253,5 313,1 301,3 289,3 277,2 265,2 253,4 301,2 289,3 277,3 265,1 253,7 289,3 277,3 265,2
253,9 289,2 277,3 265,2 253,11 289,1 277,3 265,2 253,13 277,3 265,3 253,14 277,3 265,2 253,16 277,2 265,3
253,17 277,2 265,2 253,19 277,2 265,2 253,20 277,1 265,3 253,21 277,1 265,2 253,23 277,1 265,2 253,24
277,1 265,2 253,25 277,1 265,2 253,26 277,1 265,2 253,27 -325,1 -301,1 -277,1 -301,1 -277,1 -253,1 -301,1
-277,1 -253,2 -289,1 -277,1 -265,1 -253,2 -277,1 -265,2 -253,3 -265,2 -253,5 -265,1 -253,7 -265,1 -253,6
349,1 325,1 -265,1 -253,3 373,1 349,1 337,1 325,1 301,2 -265,1 385,1 361,1 349,1 337,1 325,1 313,1 301,1
289,2 277,1 349,2 337,1 325,1 313,2 301,1 289,2 277,1 265,1 253,1 337,1 325,2 313,1 301,2 289,2 277,1
265,1 253,3 325,2 313,1 301,2 289,2 277,1 265,2 253,4 313,2 301,3 289,3 277,2 265,1 253,4 301,3 289,3
277,2 265,2 253,6 301,1 289,4 277,2 265,2 253,8 289,3 277,3 265,2 253,10 289,2 277,3 265,2 253,12 289,1
277,3 265,2 253,14 277,4 265,2 253,15 277,3 265,2 253,17 277,3 265,2 253,18 277,2 265,2 253,20 277,2
265,2 253,21 277,2 265,2 253,22 277,2 265,2 253,23 277,2 265,2 253,24 277,1 265,2 253,26 277,1 265,2
253,27 -337,1 -313,1 -277,1 -301,1 -277,1 -265,1 -301,1 -289,1 -265,1 -253,1 -289,1 -277,1 -265,1 -253,2
-277,2 -265,1 -253,3 -277,1 -265,2 -253,4 -265,2 -253,6 -265,1 -253,6 349,1 337,1 -265,1 -253,3 373,1
349,1 337,1 325,1 313,1 301,1 -265,1 385,1 361,1 349,1 337,1 325,1 313,2 301,1 289,1 277,1 361,1 349,1
337,2 325,1 313,1 301,2 289,1 277,2 265,1 337,2 325,1 313,2 301,2 289,1 277,2 265,1 253,2 325,2 313,2
301,2 289,1 277,2 265,1 253,4 313,3 301,3 289,3 277,2 265,1 253,3 313,1 301,3 289,3 277,2 265,2 253,5
301,2 289,4 277,2 265,2 253,7 301,1 289,3 277,3 265,2 253,9 289,3 277,3 265,2 253,11 289,2 277,3 265,2
253,13 289,2 277,2 265,3 253,14 289,1 277,3 265,2 253,16 289,1 277,2 265,3 253,17 277,3 265,2 253,19
277,3 265,2 253,20 277,3 265,2 253,21 277,2 265,2 253,23 277,2 265,2 253,24 277,2 265,2 253,25 277,2
265,2 253,26 -337,1 -313,1 -289,1 -313,1 -289,1 -265,1 -301,1 -289,1 -265,1 -253,1 -289,2 -265,2 -253,1
-289,1 -277,1 -265,2 -253,2 -277,2 -265,1 -253,4 -277,1 -265,2 -253,5 -265,2 -253,5 361,1 337,1 -277,1
-265,1 -253,2 373,1 361,1 349,1 325,1 313,2 -277,1 385,1 373,1 361,1 349,1 337,1 325,1 313,1 301,2 289,1
361,1 349,2 337,1 325,2 313,1 301,1 289,2 277,1 265,1 349,1 337,1 325,2 313,2 301,1 289,2 277,1 265,2
253,1 337,1 325,2 313,2 301,1 289,2 277,2 265,1 253,3 325,1 313,4 301,2 289,3 277,1 265,2 253,2 313,2
301,3 289,3 277,2 265,2 253,4 301,4 289,3 277,2 265,2 253,6 301,2 289,3 277,3 265,2 253,8 301,1 289,3
277,3 265,2 253,10 289,3 277,3 265,2 253,12 289,3 277,2 265,2 253,14 289,2 277,3 265,2 253,15 289,2 277,2
265,2 253,17 289,1 277,3 265,2 253,18 289,1 277,3 265,2 253,19 289,1 277,2 265,2 253,21 289,1 277,2 265,2
253,22 289,1 277,2 265,2 253,23 277,3 265,2 253,24 277,3 265,2 253,25 -349,1 -325,1 -289,1 -313,1 -289,1
-277,1 -313,1 -289,1 -277,1 -265,1 -301,1 -289,1 -277,1 -265,1 -253,1 -289,2 -277,1 -265,1 -253,2 -277,2
-265,2 -253,3 -277,2 -265,1 -253,5 -277,1 -265,2 -253,4 361,1 349,1 -277,1 -265,1 -253,2 385,1 361,1
349,1 337,1 325,1 313,1 397,1 385,1 373,1 361,1 349,1 337,1 325,2 313,1 301,1 289,1 361,2 349,1 337,2
325,1 313,2 301,1 289,2 277,1 349,1 337,2 325,2 313,1 301,2 289,2 277,1 265,1 253,1 337,2 325,1 313,2
301,2 289,2 277,1 265,2 253,2 325,3 313,3 301,2 289,2 277,2 265,2 253,1 313,4 301,2 289,3 277,2 265,2
253,3 313,2 301,3 289,3 277,2 265,1 253,6 301,3 289,3 277,3 265,1 253,8 301,2 289,3 277,3 265,2 253,9
301,1 289,3 277,3 265,2 253,11 289,4 277,2 265,2 253,13 289,3 277,3 265,1 253,15 289,3 277,2 265,2 253,16
289,2 277,3 265,2 253,17 289,2 277,2 265,2 253,19 289,2 277,2 265,2 253,20 289,2 277,2 265,2 253,21 289,1
277,3 265,2 253,22 289,1 277,2 265,2 253,24 -325,1 -361,1 -301,1 -349,1 -313,1 -277,1 -337,1 -313,1
-289,1 -277,1 -325,1 -313,1 -301,1 -289,1 -265,1 -313,1 -301,1 -289,2 -265,1 -253,1 -301,1 -289,3 -265,1
-253,2 -289,2 -277,2 -265,1 -253,3 -289,1 -277,3 -265,1 -253,4 -325,1 -277,2 -265,2 -253,2 349,1 325,1
313,1 -325,1 -301,1 -265,2 361,1 337,1 325,1 313,1 301,1 289,1 277,1 -325,1 385,1 349,1 337,1 325,1 313,2
301,1 289,1 277,1 265,2 349,1 337,1 325,2 313,1 301,1 289,2 277,1 265,2 253,2 325,2 313,1 301,2 289,2
277,1 265,2 253,4 313,3 301,2 289,3 277,2 265,2 253,3 301,3 289,2 277,3 265,2 253,6 289,3 277,3 265,3
253,8 289,2 277,3 265,2 253,11 277,3 265,3 253,13 277,2 265,3 253,15 277,1 265,3 253,17 265,4 253,18
265,3 253,20 265,3 253,21 265,2 253,23 265,2 253,24 265,2 253,25 -337,1 -361,1 -313,1 -349,1 -325,1
-289,1 -349,1 -325,1 -301,1 -277,1 -325,1 -313,1 -301,1 -289,1 -265,1 -313,2 -301,1 -289,1 -277,1 -253,1
-301,2 -289,2 -277,1 -265,1 -253,1 -301,1 -289,3 -277,1 -265,1 -253,2 -289,2 -277,2 -265,2 -253,3 -325,1
-277,3 -265,1 -253,2 349,1 325,1 313,1 -325,1 -313,1 -277,1 -265,1 361,1 349,1 337,1 325,1 313,1 301,1
289,1 -325,1 373,1 361,1 349,1 337,1 325,1 313,1 301,1 289,2 277,1 265,1 349,1 337,2 325,1 313,1 301,2
289,1 277,2 265,1 253,2 325,2 313,2 301,2 289,1 277,2 265,1 253,4 313,4 301,2 289,2 277,3 265,1 253,3
301,4 289,2 277,3 265,2 253,5 301,1 289,3 277,3 265,2 253,8 289,3 277,3 265,2 253,10 289,1 277,3 265,3
253,12 277,3 265,3 253,14 277,2 265,3 253,16 277,2 265,3 253,17 277,1 265,3 253,19 265,4 253,20 265,3
253,22 265,3 253,23 265,3 253,24 -349,1 -373,1 -313,1 -361,1 -325,1 -301,1 -349,1 -325,1 -301,1 -289,1
-337,1 -325,1 -301,2 -277,1 -325,1 -313,1 -301,2 -277,1 -253,1 -313,1 -301,2 -289,1 -277,1 -265,1 -253,1
-301,2 -289,2 -277,1 -265,1 -253,2 -301,1 -289,3 -277,1 -265,1 -253,3 -337,1 -289,1 -277,3 -265,1 -253,1
349,1 337,1 325,1 -337,1 -313,1 -277,2 361,1 349,1 337,1 325,1 313,1 301,1 289,1 -337,1 373,1 361,1 349,1
337,1 325,1 313,2 301,1 289,1 277,2 349,2 337,1 325,2 313,1 301,2 289,1 277,2 265,1 253,1 337,1 325,2
313,2 301,1 289,2 277,2 265,1 253,3 325,2 313,2 301,3 289,2 277,2 265,2 253,2 313,2 301,3 289,2 277,3
265,2 253,4 301,2 289,3 277,3 265,2 253,7 289,4 277,3 265,2 253,9 289,2 277,3 265,3 253,11 289,1 277,3
265,3 253,13 277,3 265,3 253,15 277,3 265,2 253,17 277,2 265,3 253,18 277,2 265,2 253,20 277,1 265,3
253,21 277,1 265,3 253,22 277,1 265,2 253,24 -349,1 -373,1 -325,1 -361,1 -337,1 -301,1 -361,1 -337,1
-313,1 -289,1 -337,1 -325,1 -313,1 -301,1 -277,1 -325,1 -313,2 -301,1 -289,1 -265,1 -313,2 -301,2 -289,1
-277,1 -253,1 -313,1 -301,2 -289,2 -277,1 -265,1 -253,1 -301,2 -289,2 -277,2 -265,1 -253,2 -337,1 -289,3
-277,1 -265,2 361,1 337,1 325,1 -337,1 -313,1 -289,1 -277,1 373,1 349,1 337,1 325,1 313,1 301,2 397,1
373,1 361,1 349,1 337,1 325,2 313,1 301,1 289,2 277,1 349,2 337,2 325,1 313,2 301,1 289,2 277,1 265,2
337,2 325,1 313,2 301,2 289,2 277,1 265,2 253,2 325,3 313,2 301,3 289,2 277,2 265,2 253,1 313,3 301,3
289,2 277,3 265,2 253,3 301,4 289,2 277,3 265,2 253,6 301,2 289,3 277,3 265,2 253,8 289,3 277,3 265,3
253,10 289,2 277,3 265,3 253,12 289,1 277,3 265,3 253,14 277,4 265,2 253,16 277,3 265,3 253,17 277,2
265,3 253,19 277,2 265,3 253,20 277,2 265,2 253,22 -361,1 -385,1 -325,1 -373,1 -337,1 -313,1 -361,1
-337,1 -313,1 -301,1 -349,1 -337,1 -313,2 -289,1 -325,2 -313,1 -301,1 -289,1 -265,1 -325,1 -313,2 -301,1
-289,1 -277,1 -253,1 -313,2 -301,2 -289,1 -277,1 -265,1 -253,1 -313,1 -301,2 -289,2 -277,1 -265,1 -253,2
-349,1 -301,1 -289,2 -277,2 385,1 361,1 349,1 325,1 -349,1 -325,1 -289,2 373,1 361,1 349,1 337,1 325,1
313,1 301,1 385,1 373,1 361,1 349,2 337,1 325,1 313,2 301,1 289,1 277,1 361,1 349,2 337,1 325,2 313,1
301,2 289,1 277,2 265,1 337,2 325,2 313,2 301,1 289,2 277,2 265,1 253,2 325,4 313,2 301,3 289,2 277,2
265,2 313,4 301,3 289,2 277,2 265,3 253,2 313,1 301,4 289,2 277,3 265,2 253,5 301,3 289,3 277,2 265,3
253,7 301,1 289,3 277,3 265,3 253,9 289,3 277,3 265,3 253,11 289,2 277,3 265,3 253,13 289,1 277,4 265,2
253,15 277,4 265,2 253,17 277,3 265,3 253,18 277,3 265,2 253,20 277,3 265,2 253,21 -373,1 -397,1 -337,1
-373,1 -349,1 -313,1 -373,1 -349,1 -325,1 -301,1 -349,1 -337,1 -325,1 -313,1 -289,1 -337,1 -325,2 -313,1
-301,1 -277,1 -325,2 -313,2 -301,1 -289,1 -265,1 -313,3 -301,2 -289,1 -277,1 -253,1 -313,2 -301,2 -289,1
-277,2 -265,1 -253,1 -349,1 -301,2 -289,2 -277,1 397,1 361,1 349,1 337,1 -349,1 -325,1 -289,1 409,1 373,1
361,1 349,1 337,1 325,1 313,2 397,1 385,1 373,1 361,1 349,1 337,1 325,2 313,1 301,2 289,1 361,2 349,1
337,2 325,1 313,2 301,1 289,2 277,1 265,1 349,1 337,2 325,2 313,1 301,2 289,2 277,1 265,2 253,1 337,1
325,4 313,2 301,3 289,2 277,2 265,1 325,2 313,3 301,3 289,2 277,2 265,2 253,2 313,2 301,4 289,2 277,3
265,2 253,4 301,4 289,3 277,2 265,3 253,6 301,2 289,3 277,3 265,2 253,9 301,1 289,3 277,3 265,2 253,11
289,3 277,3 265,3 253,12 289,2 277,3 265,3 253,14 289,2 277,3 265,2 253,16 289,1 277,3 265,3 253,17 289,1
277,3 265,2 253,19 277,3 265,3 253,20 -373,1 -397,1 -337,1 -385,1 -349,1 -325,1 -373,1 -349,1 -325,1
-313,1 -349,2 -325,2 -301,1 -337,2 -325,1 -313,1 -301,1 -277,1 -337,1 -325,1 -313,2 -301,1 -289,1 -265,1
-325,1 -313,3 -301,1 -289,1 -277,1 -265,1 -313,2 -301,3 -289,1 -277,1 -265,1 -253,1 -361,1 -313,1 -301,2
-289,2 397,1 373,1 349,1 337,1 -361,1 -337,1 -301,1 409,1 385,1 361,1 349,1 337,2 325,1 313,1 397,1 385,1
373,1 361,1 349,2 337,1 325,1 313,2 301,1 289,1 361,2 349,2 337,1 325,2 313,1 301,2 289,2 277,1 349,2
337,2 325,1 313,2 301,2 289,2 277,1 265,2 337,3 325,3 313,2 301,3 289,2 277,2 325,3 313,3 301,3 289,2
277,3 265,1 253,1 313,4 301,3 289,2 277,3 265,2 253,3 313,2 301,3 289,3 277,2 265,2 253,6 301,3 289,3
277,3 265,2 253,8 301,2 289,3 277,3 265,2 253,10 301,1 289,3 277,3 265,2 253,12 289,3 277,3 265,3 253,13
289,3 277,3 265,2 253,15 289,2 277,3 265,2 253,17 289,2 277,3 265,2 253,18 289,1 277,3 265,3 253,19
-385,1 -409,1 -349,1 -385,1 -361,1 -325,1 -385,1 -361,1 -337,1 -313,1 -361,1 -349,1 -337,1 -325,1 -301,1
-349,1 -337,2 -325,1 -313,1 -289,1 -337,2 -325,2 -313,1 -301,1 -277,1 -325,2 -313,2 -301,1 -289,2 -265,1
-325,1 -313,3 -301,1 -289,2 -277,1 -253,1 -361,1 -313,2 -301,2 -289,1 397,1 373,1 361,1 349,1 -361,1
-337,1 -301,1 409,1 385,1 373,1 361,1 349,1 337,1 325,1 313,1 397,1 385,1 373,1 361,2 349,1 337,2 325,1
313,1 301,2 373,1 361,2 349,1 337,2 325,1 313,2 301,2 289,1 277,1 349,2 337,2 325,2 313,2 301,2 289,1
277,2 265,1 337,4 325,3 313,2 301,2 289,2 277,2 325,4 313,3 301,3 289,2 277,2 265,2 325,1 313,4 301,3
289,2 277,3 265,2 253,2 313,3 301,3 289,3 277,2 265,3 253,4 313,1 301,4 289,3 277,2 265,2 253,7 301,3
289,3 277,3 265,2 253,9 301,2 289,3 277,3 265,2 253,11 301,1 289,3 277,3 265,3 253,12 289,4 277,3 265,2
253,14 289,3 277,3 265,2 253,16 289,3 277,2 265,3 253,17 289,2 277,3 265,2 253,19 -397,1 -409,1 -361,1
-397,1 -361,1 -337,1 -385,1 -361,1 -337,1 -325,1 -361,2 -337,1 -325,1 -313,1 -349,2 -337,1 -325,1 -313,1
-289,1 -349,1 -337,1 -325,2 -313,1 -301,1 -277,1 -337,1 -325,3 -313,1 -301,1 -289,1 -277,1 -325,2 -313,2
-301,2 -289,1 -277,1 -265,1 -373,1 -313,3 -301,1 -289,1 409,1 385,1 361,1 349,1 -373,1 -349,1 -313,1
409,1 385,1 373,1 361,1 349,1 337,2 325,1 397,2 385,1 373,1 361,1 349,2 337,1 325,2 313,1 301,1 373,2
361,1 349,2 337,2 325,1 313,2 301,1 289,2 361,1 349,2 337,2 325,2 313,2 301,1 289,2 277,2 349,2 337,3
325,3 313,2 301,2 289,3 337,2 325,3 313,3 301,2 289,3 277,2 265,1 325,3 313,3 301,3 289,2 277,3 265,1
253,2 313,4 301,3 289,3 277,2 265,2 253,4 313,2 301,4 289,2 277,3 265,2 253,6 313,1 301,3 289,3 277,3
265,2 253,8 301,3 289,3 277,3 265,2 253,10 301,2 289,3 277,3 265,2 253,12 301,1 289,4 277,2 265,3 253,13
301,1 289,3 277,3 265,2 253,15 289,4 277,2 265,3 253,16 289,3 277,3 265,2 253,18 -409,1 -421,1 -361,1
-409,1 -373,1 -337,1 -397,1 -373,1 -349,1 -325,1 -373,1 -361,1 -349,1 -337,1 -313,1 -361,1 -349,2 -337,1
-325,1 -301,1 -349,2 -337,2 -313,1 -301,1 -289,1 -337,2 -325,2 -313,1 -301,1 -289,1 -277,1 -337,1 -325,3
-313,1 -301,1 -289,2 -265,1 -373,1 -325,1 -313,3 -301,1 409,1 385,1 373,1 361,1 -373,1 -349,1 -313,1
409,1 397,1 385,1 373,1 361,1 349,1 337,1 325,1 409,1 397,1 385,1 373,1 361,2 349,1 337,2 325,1 313,2
373,2 361,2 349,2 337,1 325,2 313,2 301,1 289,1 361,2 349,2 337,2 325,2 313,1 301,2 289,2 277,1 349,3
337,3 325,3 313,2 301,2 289,2 337,3 325,3 313,3 301,3 289,2 277,2 325,4 313,3 301,3 289,2 277,3 265,1
253,1 325,2 313,3 301,3 289,3 277,2 265,2 253,3 313,4 301,3 289,3 277,2 265,2 253,5 313,2 301,4 289,2
277,3 265,2 253,7 313,1 301,3 289,3 277,3 265,2 253,9 301,3 289,4 277,2 265,2 253,11 301,3 289,3 277,2
265,2 253,13 301,2 289,3 277,3 265,2 253,14 301,1 289,4 277,2 265,2 253,16 301,1 289,3 277,3 265,2 253,17
-421,1 -433,1 -373,1 -409,1 -373,1 -349,1 -397,1 -373,1 -349,1 -337,1 -373,2 -349,1 -337,1 -325,1 -361,2
-349,1 -337,1 -325,1 -301,1 -349,2 -337,2 -325,1 -313,1 -289,1 -349,1 -337,2 -325,2 -313,1 -301,1 -277,1
-337,2 -325,2 -313,2 -301,1 -289,1 -277,1 -385,1 -325,3 -313,1 -301,1 409,1 397,1 373,1 361,1 -385,1
-361,1 -325,1 421,1 397,1 385,1 373,1 361,1 349,2 337,1 409,1 397,1 385,2 373,1 361,1 349,2 337,1 325,2
313,1 385,1 373,2 361,2 349,1 337,2 325,2 313,1 301,2 361,3 349,2 337,1 325,2 313,2 301,2 289,1 277,1
361,1 349,3 337,3 325,3 313,2 301,3 349,1 337,4 325,2 313,3 301,2 289,3 277,1 337,2 325,3 313,3 301,3
289,3 277,1 265,2 325,3 313,3 301,3 289,3 277,2 265,2 253,2 325,1 313,4 301,3 289,3 277,2 265,2 253,4
313,3 301,4 289,2 277,3 265,2 253,6 313,2 301,4 289,2 277,3 265,2 253,8 313,1 301,4 289,3 277,2 265,2
253,10 301,4 289,3 277,2 265,2 253,12 301,3 289,3 277,3 265,2 253,13 301,2 289,4 277,2 265,2 253,15 301,2
289,3 277,3 265,2 253,16 -433,1 -445,1 -373,1 -421,1 -385,1 -349,1 -409,1 -385,1 -361,1 -337,1 -385,1
-373,1 -361,1 -349,1 -325,1 -373,1 -361,2 -349,1 -337,1 -313,1 -361,2 -349,1 -337,1 -325,1 -313,1 -301,1
-349,2 -337,2 -325,1 -313,1 -301,1 -289,1 -349,1 -337,2 -325,2 -313,1 -301,1 -289,1 -277,1 -385,1 -337,1
-325,2 -313,2 421,1 397,1 385,1 373,1 -385,1 -361,1 -325,1 421,1 409,1 397,1 385,1 373,1 361,1 349,1
337,1 409,2 397,1 385,1 373,2 361,1 349,2 337,1 325,2 385,2 373,1 361,2 349,2 337,2 325,1 313,2 301,1
373,1 361,2 349,2 337,2 325,2 313,2 301,2 289,1 361,2 349,4 337,2 325,3 313,2 301,2 349,3 337,3 325,3
313,2 301,3 289,2 337,3 325,4 313,2 301,3 289,2 277,2 265,1 325,5 313,3 301,2 289,3 277,2 265,2 253,1
325,3 313,3 301,3 289,3 277,2 265,2 253,3 325,1 313,4 301,3 289,2 277,3 265,2 253,5 313,3 301,4 289,2
277,3 265,2 253,7 313,2 301,4 289,3 277,2 265,2 253,9 313,1 301,4 289,3 277,2 265,2 253,11 301,4 289,3
277,2 265,3 253,12 301,4 289,3 277,2 265,2 253,14 301,3 289,3 277,2 265,2 253,16 -445,2 -385,1 -421,1
-385,1 -361,1 -421,1 -385,1 -361,1 -349,1 -397,1 -385,1 -361,1 -349,1 -337,1 -373,2 -361,1 -349,1 -337,1
-313,1 -361,2 -349,2 -337,1 -325,1 -301,1 -361,1 -349,2 -337,2 -325,1 -313,1 -289,1 -349,2 -337,2 -325,2
-313,1 -301,1 -289,1 -397,1 -337,2 -325,2 -313,1 421,1 409,1 385,1 373,1 -397,1 -373,1 -325,1 421,1 409,1
397,1 385,1 373,1 361,2 349,1 421,1 409,1 397,1 385,2 373,1 361,2 349,1 337,2 325,1 385,2 373,2 361,2
349,2 337,1 325,2 313,2 373,2 361,2 349,2 337,2 325,2 313,2 301,1 289,1 361,4 349,3 337,2 325,3 313,2
301,1 349,4 337,3 325,3 313,2 301,3 289,1 349,1 337,4 325,3 313,2 301,3 289,2 277,2 337,2 325,4 313,3
301,2 289,3 277,2 265,2 325,4 313,3 301,3 289,2 277,3 265,2 253,2 325,2 313,4 301,3 289,2 277,3 265,2
253,4 325,1 313,4 301,3 289,2 277,3 265,2 253,6 313,4 301,3 289,2 277,3 265,2 253,8 313,3 301,3 289,3
277,2 265,2 253,10 313,2 301,3 289,3 277,2 265,3 253,11 313,1 301,4 289,2 277,3 265,2 253,13 313,1 301,3
289,3 277,2 265,2 253,15 -445,2 -385,1 -433,1 -397,1 -361,1 -421,1 -397,1 -373,1 -349,1 -397,1 -385,1
-373,1 -361,1 -337,1 -385,1 -373,1 -361,2 -337,1 -325,1 -373,1 -361,2 -349,1 -337,1 -325,1 -313,1 -361,2
-349,2 -337,1 -325,1 -313,1 -301,1 -361,1 -349,2 -337,2 -325,1 -313,1 -301,1 -289,1 -397,1 -349,1 -337,2
-325,2 433,1 409,1 397,1 385,1 -397,1 -373,1 -337,1 433,1 421,1 397,2 385,1 373,1 361,1 349,1 421,1 409,2
397,1 385,1 373,2 361,1 349,2 337,2 397,1 385,2 373,2 361,2 349,1 337,2 325,2 313,1 385,1 373,2 361,2
349,2 337,2 325,2 313,1 301,2 373,2 361,3 349,3 337,2 325,3 313,2 361,2 349,3 337,3 325,3 313,3 301,2
349,2 337,4 325,3 313,2 301,3 289,2 277,1 337,4 325,3 313,3 301,2 289,3 277,2 265,1 337,2 325,3 313,3
301,3 289,3 277,2 265,1 253,2 325,4 313,3 301,3 289,3 277,2 265,1 253,4 325,2 313,4 301,3 289,2 277,3
265,2 253,5 325,1 313,4 301,3 289,2 277,3 265,2 253,7 313,4 301,3 289,3 277,2 265,2 253,9 313,3 301,3
289,3 277,2 265,2 253,11 313,2 301,4 289,2 277,3 265,2 253,12 313,2 301,3 289,3 277,2 265,2 253,14 313,1
301,4 289,2 277,3 265,2 253,15 -457,2 -397,1 -433,1 -397,1 -373,1 -433,1 -397,1 -373,1 -361,1 -409,1
-397,1 -373,1 -361,1 -337,1 -385,2 -373,1 -361,1 -349,1 -325,1 -373,2 -361,2 -349,1 -337,1 -313,1 -373,1
-361,2 -349,2 -337,1 -325,1 -301,1 -361,2 -349,2 -337,1 -325,2 -313,1 -289,1 -409,1 -349,2 -337,2 -325,1
433,1 421,1 397,1 385,1 -409,1 -385,1 469,1 433,1 421,1 409,1 397,1 385,1 373,1 361,2 433,1 421,1 409,1
397,2 385,1 373,2 361,1 349,2 337,1 397,2 385,2 373,2 361,1 349,2 337,2 325,2 385,2 373,2 361,2 349,2
337,2 325,1 313,2 301,1 373,3 361,3 349,3 337,2 325,3 313,1 361,3 349,3 337,3 325,3 313,2 301,2 349,4
337,3 325,3 313,3 301,2 289,2 349,1 337,4 325,3 313,3 301,3 289,2 277,2 337,3 325,3 313,3 301,3 289,3
277,2 265,1 253,1 337,1 325,4 313,3 301,3 289,3 277,2 265,1 253,3 325,4 313,3 301,3 289,3 277,2 265,1
253,5 325,2 313,4 301,3 289,2 277,3 265,2 253,6 325,2 313,3 301,3 289,3 277,2 265,2 253,8 313,4 301,3
289,3 277,2 265,2 253,10 313,4 301,3 289,2 277,3 265,2 253,11 313,3 301,3 289,3 277,2 265,2 253,13 313,3
301,3 289,2 277,2 265,2 253,15 -469,1 -457,1 -409,1 -445,1 -409,1 -373,1 -433,1 -409,1 -385,1 -361,1
-409,1 -397,1 -385,1 -373,1 -349,1 -397,1 -385,1 -373,1 -361,1 -349,1 -337,1 -385,1 -373,2 -361,1 -349,1
-337,1 -325,1 -373,2 -361,2 -349,1 -337,1 -325,1 -313,1 -361,3 -349,2 -337,1 -325,1 -313,1 -301,1 -409,1
-361,1 -349,2 -337,1 -325,1 445,1 421,1 409,1 397,1 -409,1 -385,1 469,1 445,1 421,1 409,1 397,2 385,1
373,1 361,1 433,1 421,1 409,2 397,1 385,2 373,1 361,2 349,1 337,1 409,1 397,2 385,2 373,1 361,2 349,2
337,2 325,1 385,2 373,3 361,2 349,2 337,1 325,2 313,2 385,1 373,4 361,2 349,3 337,2 325,3 361,5 349,3
337,2 325,3 313,2 301,1 361,2 349,3 337,3 325,3 313,3 301,2 289,1 349,3 337,3 325,3 313,3 301,3 289,2
277,1 337,4 325,4 313,2 301,3 289,3 277,1 265,2 337,3 325,3 313,3 301,3 289,2 277,2 265,2 253,2 337,1
325,4 313,3 301,3 289,2 277,2 265,2 253,4 325,4 313,3 301,3 289,3 277,2 265,1 253,6 325,3 313,3 301,3
289,2 277,3 265,2 253,7 325,2 313,3 301,3 289,3 277,2 265,2 253,9 325,1 313,4 301,3 289,2 277,2 265,2
253,11 313,4 301,3 289,3 277,2 265,2 253,12 313,4 301,3 289,2 277,2 265,2 253,14 -469,1 -457,1 -409,1
-445,1 -409,1 -385,1 -445,1 -409,1 -385,1 -373,1 -421,1 -409,1 -385,1 -373,1 -349,1 -397,2 -385,1 -373,1
-361,1 -337,1 -385,2 -373,2 -361,1 -349,1 -325,1 -373,3 -361,1 -349,1 -337,2 -313,1 -373,1 -361,3 -349,1
-337,1 -325,2 -301,1 -421,1 -361,2 -349,2 -337,1 445,1 433,1 409,1 397,1 -421,1 -397,1 469,1 445,1 433,1
421,1 409,1 397,1 385,1 373,2 433,2 421,1 409,2 397,1 385,2 373,1 361,2 349,1 409,2 397,2 385,1 373,2
361,2 349,2 337,1 325,1 397,1 385,2 373,2 361,2 349,2 337,2 325,2 313,1 385,3 373,3 361,3 349,2 337,2
325,2 373,2 361,4 349,3 337,2 325,3 313,2 361,3 349,4 337,2 325,3 313,3 301,2 349,4 337,3 325,3 313,3
301,3 289,2 349,2 337,4 325,3 313,3 301,2 289,2 277,2 265,1 337,4 325,3 313,3 301,3 289,2 277,2 265,2
253,1 337,3 325,3 313,3 301,3 289,2 277,2 265,2 253,3 337,1 325,4 313,3 301,3 289,2 277,2 265,2 253,5
325,4 313,3 301,3 289,3 277,2 265,1 253,7 325,3 313,3 301,3 289,3 277,2 265,2 253,8 325,2 313,4 301,3
289,2 277,2 265,2 253,10 325,2 313,3 301,3 289,2 277,3 265,2 253,11 325,1 313,4 301,3 289,2 277,2 265,2
253,13 -481,1 -469,1 -421,1 -457,1 -421,1 -397,1 -445,1 -421,1 -397,1 -373,1 -421,1 -409,1 -397,1 -385,1
-361,1 -409,1 -397,1 -385,1 -373,1 -361,1 -349,1 -397,1 -385,2 -373,1 -361,1 -349,1 -337,1 -385,2 -373,2
-361,1 -349,1 -337,1 -325,1 -373,2 -361,2 -349,2 -337,1 -325,1 -313,1 -421,1 -361,3 -349,1 -337,1 457,1
433,1 421,1 409,1 -421,1 -397,1 469,1 457,1 433,1 421,1 409,2 397,1 385,1 373,1 445,1 433,1 421,2 409,1
397,2 385,1 373,2 361,1 349,1 421,1 409,2 397,1 385,2 373,2 361,2 349,1 337,2 397,2 385,2 373,2 361,2
349,2 337,2 325,2 385,4 373,3 361,3 349,2 337,3 373,4 361,3 349,3 337,2 325,3 313,1 361,5 349,3 337,3
325,2 313,3 301,1 361,2 349,4 337,3 325,2 313,3 301,3 289,1 349,4 337,3 325,3 313,3 301,2 289,2 277,2
349,2 337,3 325,4 313,2 301,3 289,2 277,2 265,2 337,4 325,3 313,3 301,3 289,2 277,2 265,2 253,2 337,3
325,3 313,3 301,3 289,2 277,2 265,2 253,4 337,2 325,3 313,3 301,3 289,2 277,2 265,2 253,6 325,4 313,4
301,2 289,3 277,2 265,2 253,7 325,4 313,3 301,3 289,2 277,2 265,2 253,9 325,3 313,3 301,3 289,3 277,1
265,2 253,11 325,2 313,4 301,2 289,3 277,2 265,2 253,12 -481,1 -469,1 -421,1 -457,1 -421,1 -397,1 -457,1
-421,1 -397,1 -385,1 -433,1 -421,1 -397,1 -385,1 -361,1 -409,2 -397,1 -385,1 -373,1 -349,1 -397,2 -385,2
-361,1 -349,1 -337,1 -385,2 -373,2 -361,1 -349,1 -337,1 -325,1 -385,1 -373,2 -361,2 -349,1 -337,2 -313,1
-433,1 -373,1 -361,2 -349,2 457,1 445,1 421,1 409,1 -433,1 -409,1 481,1 457,1 445,1 433,1 421,1 409,1
397,1 385,2 445,2 433,1 421,1 409,2 397,1 385,2 373,1 361,2 421,2 409,1 397,2 385,2 373,2 361,2 349,1
337,1 409,1 397,2 385,2 373,2 361,2 349,2 337,2 325,1 397,2 385,4 373,2 361,3 349,2 337,2 385,2 373,3
361,3 349,3 337,3 325,2 373,2 361,4 349,3 337,3 325,3 313,2 361,4 349,3 337,3 325,3 313,2 301,2 289,1
361,1 349,4 337,3 325,3 313,3 301,2 289,2 277,1 349,3 337,4 325,3 313,3 301,2 289,2 277,2 265,1 349,2
337,3 325,3 313,3 301,3 289,2 277,2 265,2 253,1 337,4 325,3 313,3 301,3 289,2 277,2 265,2 253,3 337,3
325,3 313,3 301,3 289,2 277,2 265,2 253,5 337,2 325,4 313,3 301,2 289,3 277,2 265,1 253,7 337,1 325,4
313,3 301,3 289,2 277,2 265,2 253,8 325,4 313,3 301,3 289,2 277,2 265,2 253,10 325,4 313,3 301,2 289,3
277,2 265,2 253,11 325,3 313,3 301,3 289,2 277,2 265,2 253,13 -481,2 -433,1 -469,1 -433,1 -409,1 -457,1
-433,1 -409,1 -385,1 -433,1 -421,1 -409,1 -385,1 -373,1 -421,1 -409,1 -397,1 -385,1 -373,1 -361,1 -409,1
-397,2 -385,1 -373,1 -361,1 -349,1 -397,1 -385,2 -373,2 -361,1 -349,1 -337,1 -385,2 -373,2 -361,2 -349,1
-337,1 -325,1 -433,1 -373,2 -361,2 -349,1 469,1 445,1 433,1 421,1 -433,1 -409,1 481,1 457,1 445,1 433,1
421,1 409,2 397,1 385,1 457,1 445,1 433,2 421,1 409,2 397,1 385,2 373,1 361,1 421,2 409,2 397,2 385,2
373,2 361,1 349,2 409,2 397,2 385,2 373,2 361,2 349,2 337,2 397,4 385,3 373,2 361,3 349,2 337,1 385,3
373,4 361,3 349,2 337,3 325,1 373,4 361,3 349,3 337,3 325,2 313,2 373,1 361,4 349,3 337,3 325,3 313,2
301,2 361,3 349,3 337,3 325,3 313,3 301,2 289,2 349,5 337,3 325,3 313,3 301,2 289,2 277,2 349,3 337,4
325,3 313,3 301,2 289,2 277,2 265,1 253,1 349,2 337,3 325,3 313,3 301,3 289,2 277,2 265,2 253,2 337,4
325,3 313,3 301,3 289,2 277,2 265,2 253,4 337,3 325,4 313,3 301,2 289,2 277,2 265,2 253,6 337,2 325,4
313,3 301,3 289,2 277,2 265,1 253,8 337,2 325,3 313,3 301,3 289,2 277,2 265,2 253,9 337,1 325,4 313,3
301,2 289,3 277,2 265,1 253,11 325,4 313,3 301,3 289,2 277,2 265,2 253,12 -481,2 -433,1 -469,1 -433,1
-409,1 -457,1 -433,1 -409,1 -397,1 -433,2 -409,1 -397,1 -373,1 -421,2 -409,1 -397,1 -373,1 -361,1 -409,2
-397,1 -385,1 -373,1 -361,1 -349,1 -397,2 -385,2 -373,1 -361,1 -349,1 -337,1 -397,1 -385,2 -373,2 -361,1
-349,1 -337,1 -325,1 -445,1 -385,1 -373,2 -361,2 469,1 445,1 433,1 421,1 -433,1 -409,1 481,1 469,1 457,1
445,1 433,1 421,1 409,1 397,2 457,1 445,2 433,1 421,2 409,1 397,2 385,1 373,2 433,1 421,2 409,2 397,2
385,1 373,2 361,2 349,1 409,3 397,2 385,2 373,2 361,2 349,1 337,2 409,2 397,3 385,3 373,2 361,3 349,2
397,1 385,4 373,3 361,3 349,2 337,3 385,1 373,4 361,3 349,3 337,3 325,2 313,1 373,3 361,3 349,3 337,3
325,3 313,2 301,1 361,4 349,3 337,3 325,4 313,2 301,2 289,1 361,2 349,4 337,3 325,3 313,3 301,2 289,2
277,1 349,4 337,4 325,3 313,3 301,2 289,2 277,1 265,2 349,3 337,3 325,4 313,3 301,2 289,2 277,2 265,1
253,2 349,2 337,3 325,4 313,2 301,3 289,2 277,2 265,2 253,3 337,4 325,4 313,3 301,2 289,2 277,2 265,2
253,5 337,4 325,3 313,3 301,2 289,3 277,1 265,2 253,7 337,3 325,3 313,3 301,3 289,2 277,2 265,2 253,8
337,2 325,4 313,3 301,2 289,2 277,2 265,2 253,10 337,2 325,3 313,3 301,3 289,2 277,2 265,2 253,11 -481,2
-445,1 -469,1 -445,1 -409,1 -469,1 -433,1 -421,1 -397,1 -445,1 -433,1 -409,1 -397,1 -385,1 -433,1 -421,1
-409,1 -397,1 -385,1 -361,1 -421,1 -409,1 -397,2 -385,1 -373,1 -349,1 -409,1 -397,2 -385,1 -373,2 -361,1
-337,1 -397,2 -385,2 -373,1 -361,2 -349,1 -337,1 -445,1 -385,2 -373,2 -361,1 469,1 457,1 433,1 421,1
-445,1 -421,1 481,1 469,1 457,1 445,1 433,1 421,1 409,2 397,1 457,2 445,1 433,2 421,1 409,2 397,1 385,2
373,1 433,2 421,2 409,2 397,1 385,2 373,2 361,2 421,1 409,2 397,2 385,2 373,2 361,2 349,2 337,1 409,3
397,3 385,3 373,2 361,3 349,1 397,2 385,4 373,3 361,3 349,2 337,2 385,3 373,3 361,3 349,3 337,3 325,2
373,4 361,3 349,3 337,3 325,3 313,2 373,1 361,4 349,4 337,2 325,4 313,2 301,2 361,3 349,4 337,3 325,3
313,3 301,2 289,1 277,1 361,2 349,3 337,4 325,3 313,2 301,3 289,2 277,1 265,1 349,4 337,3 325,4 313,2
301,3 289,2 277,1 265,2 253,1 349,3 337,3 325,4 313,3 301,2 289,2 277,2 265,1 253,3 349,2 337,4 325,3
313,3 301,2 289,2 277,2 265,2 253,4 349,1 337,4 325,3 313,3 301,2 289,2 277,2 265,2 253,6 337,4 325,3
313,3 301,3 289,2 277,2 265,1 253,8 337,3 325,4 313,2 301,3 289,2 277,2 265,2 253,9 337,3 325,3 313,3
301,3 289,2 277,1 265,2 253,11 -481,2 -445,1 -469,1 -445,1 -421,1 -469,1 -445,1 -421,1 -397,1 -445,1
-433,1 -421,1 -409,1 -385,1 -433,1 -421,2 -397,1 -385,1 -373,1 -421,1 -409,2 -397,1 -385,1 -373,1 -361,1
-409,2 -397,1 -385,2 -373,1 -361,1 -349,1 -397,2 -385,2 -373,2 -361,1 -349,1 -337,1 -445,1 -385,2 -373,2
-361,1 469,1 457,1 445,1 433,1 -445,1 -421,1 481,1 469,1 457,1 445,1 433,2 421,1 409,1 397,1 457,2 445,2
433,1 421,2 409,1 397,2 385,1 373,1 433,2 421,2 409,2 397,2 385,2 373,2 361,1 421,2 409,2 397,2 385,2
373,2 361,2 349,2 409,4 397,3 385,3 373,2 361,3 397,4 385,3 373,3 361,2 349,3 337,1 385,4 373,3 361,3
349,3 337,3 325,1 385,1 373,4 361,3 349,3 337,3 325,3 313,1 373,3 361,3 349,4 337,2 325,3 313,3 301,1
361,5 349,3 337,3 325,3 313,2 301,2 289,2 361,3 349,4 337,3 325,3 313,2 301,2 289,2 277,2 361,1 349,4
337,4 325,2 313,3 301,3 289,1 277,2 265,2 349,4 337,3 325,3 313,3 301,3 289,2 277,1 265,2 253,2 349,3
337,4 325,3 313,3 301,2 289,2 277,2 265,1 253,4 349,2 337,4 325,3 313,3 301,2 289,2 277,2 265,2 253,5
349,1 337,4 325,3 313,3 301,2 289,2 277,2 265,2 253,7 337,4 325,4 313,2 301,3 289,2 277,2 265,1 253,9
337,4 325,3 313,3 301,2 289,2 277,2 265,2 253,10 -481,2 -445,1 -481,1 -445,1 -421,1 -469,1 -445,1 -421,1
-409,1 -445,2 -421,1 -409,1 -385,1 -433,2 -421,1 -409,1 -397,1 -373,1 -421,2 -409,1 -397,1 -385,1 -373,1
-361,1 -409,2 -397,2 -385,1 -373,1 -361,1 -349,1 -409,1 -397,2 -385,2 -373,1 -361,1 -349,1 -337,1 -445,1
-397,1 -385,2 -373,2 469,1 457,1 445,1 433,1 -445,1 -433,1 481,1 469,1 457,1 445,2 433,1 421,1 409,2
469,1 457,1 445,2 433,2 421,1 409,2 397,1 385,2 445,1 433,2 421,2 409,2 397,2 385,1 373,2 361,1 421,3
409,2 397,2 385,2 373,2 361,2 349,1 421,2 409,3 397,3 385,3 373,2 361,2 409,1 397,4 385,3 373,3 361,3
349,2 397,1 385,4 373,3 361,3 349,3 337,3 385,2 373,4 361,3 349,3 337,3 325,2 313,1 373,4 361,4 349,3
337,3 325,2 313,2 301,1 373,2 361,4 349,3 337,3 325,3 313,2 301,2 289,1 361,4 349,4 337,3 325,3 313,2
301,2 289,2 277,1 361,3 349,3 337,3 325,4 313,2 301,2 289,2 277,2 265,1 361,1 349,4 337,3 325,3 313,3
301,2 289,2 277,2 265,2 253,1 349,4 337,4 325,3 313,2 301,3 289,2 277,1 265,2 253,3 349,3 337,4 325,3
313,3 301,2 289,2 277,2 265,1 253,5 349,2 337,4 325,3 313,3 301,2 289,2 277,2 265,2 253,6 349,2 337,3
325,3 313,3 301,3 289,2 277,1 265,2 253,8 -481,2 -457,1 -481,1 -445,1 -433,1 -469,1 -445,1 -433,1 -409,1
-457,1 -445,1 -421,1 -409,1 -397,1 -445,1 -433,1 -421,1 -409,1 -397,1 -373,1 -421,2 -409,2 -397,1 -385,1
-361,1 -421,1 -409,2 -397,1 -385,2 -373,1 -361,1 -409,2 -397,2 -385,1 -373,2 -361,1 -349,1 -457,1 -397,2
-385,2 -373,1 469,1 457,1 445,1 433,1 -457,1 -433,1 481,1 469,1 457,2 445,1 433,1 421,2 409,1 469,1 457,2
445,1 433,2 421,2 409,1 397,2 385,1 445,1 433,3 421,1 409,2 397,2 385,2 373,2 433,1 421,2 409,2 397,2
385,2 373,2 361,2 349,1 421,3 409,3 397,3 385,2 373,3 361,1 409,2 397,4 385,3 373,3 361,2 349,2 397,3
385,3 373,3 361,3 349,3 337,2 385,4 373,3 361,3 349,3 337,3 325,2 385,1 373,4 361,4 349,3 337,3 325,2
313,2 373,3 361,4 349,3 337,3 325,3 313,2 301,2 373,1 361,4 349,4 337,3 325,3 313,2 301,2 289,2 361,4
349,3 337,3 325,4 313,2 301,2 289,2 277,2 361,3 349,3 337,3 325,4 313,2 301,2 289,2 277,2 265,1 253,1
361,1 349,4 337,3 325,4 313,2 301,2 289,2 277,2 265,2 253,2 349,4 337,4 325,3 313,2 301,3 289,2 277,1
265,2 253,4 349,3 337,4 325,3 313,3 301,2 289,2 277,2 265,1 253,6 -481,2 -457,1 -481,1 -457,1 -433,1
-469,1 -445,1 -433,1 -409,1 -457,1 -445,1 -433,1 -409,1 -397,1 -445,1 -433,1 -421,1 -409,1 -397,1 -385,1
-433,1 -421,2 -409,1 -397,1 -385,1 -373,1 -421,1 -409,2 -397,2 -385,1 -373,1 -361,1 -409,2 -397,2 -385,2
-373,1 -361,1 -349,1 -457,1 -397,2 -385,2 -373,1 481,1 469,1 457,1 445,1 -457,1 -433,1 481,1 469,2 457,1
445,1 433,2 421,1 409,1 469,1 457,2 445,2 433,2 421,1 409,2 397,1 385,1 445,2 433,2 421,2 409,2 397,2
385,2 373,1 433,1 421,3 409,2 397,2 385,2 373,2 361,2 421,4 409,3 397,3 385,2 373,3 409,4 397,3 385,3
373,2 361,3 349,1 397,4 385,3 373,3 361,3 349,3 337,1 385,5 373,3 361,3 349,3 337,3 325,1 385,2 373,4
361,3 349,3 337,3 325,3 313,1 373,4 361,4 349,3 337,3 325,3 313,2 301,1 373,3 361,3 349,4 337,3 325,2
313,3 301,2 289,1 373,1 361,4 349,3 337,3 325,3 313,3 301,2 289,2 277,1 361,4 349,3 337,3 325,3 313,3
301,2 289,2 277,1 265,2 361,2 349,4 337,3 325,4 313,2 301,2 289,2 277,2 265,1 253,2 361,1 349,4 337,4
325,3 313,2 301,2 289,2 277,2 265,2 253,3 349,4 337,4 325,3 313,2 301,3 289,2 277,1 265,2 253,5 -481,2
-457,1 -481,1 -457,1 -433,1 -469,1 -457,1 -433,1 -421,1 -457,1 -445,1 -433,1 -421,1 -397,1 -445,1 -433,2
-421,1 -397,1 -385,1 -433,2 -421,1 -409,1 -397,1 -385,1 -373,1 -421,2 -409,2 -397,1 -385,1 -373,1 -361,1
-421,1 -409,2 -397,2 -385,1 -373,1 -361,1 -349,1 -457,1 -409,1 -397,2 -385,2 481,1 469,1 457,1 445,1
-457,1 -433,1 481,1 469,2 457,1 445,2 433,1 421,2 469,2 457,1 445,2 433,2 421,2 409,1 397,2 445,2 433,3
421,2 409,2 397,1 385,2 373,1 433,2 421,2 409,3 397,2 385,2 373,2 361,1 433,1 421,4 409,3 397,2 385,3
373,2 409,5 397,3 385,3 373,2 361,3 397,5 385,3 373,3 361,3 349,3 397,2 385,4 373,3 361,3 349,3 337,3
385,4 373,3 361,3 349,4 337,2 325,2 313,1 385,1 373,4 361,4 349,3 337,3 325,2 313,2 301,1 373,4 361,3
349,3 337,4 325,2 313,2 301,2 289,1 373,2 361,4 349,3 337,4 325,2 313,2 301,2 289,2 277,1 361,5 349,3
337,3 325,3 313,2 301,3 289,1 277,2 265,1 361,3 349,4 337,3 325,3 313,3 301,2 289,2 277,1 265,2 253,1
361,2 349,4 337,3 325,3 313,3 301,2 289,2 277,2 265,1 253,3 -481,2 -457,1 -481,1 -457,1 -433,1 -469,1
-457,1 -433,1 -421,1 -457,1 -445,1 -433,1 -421,1 -409,1 -445,2 -433,1 -421,1 -409,1 -385,1 -433,2 -421,2
-397,2 -373,1 -421,3 -409,1 -397,1 -385,2 -361,1 -421,1 -409,2 -397,2 -385,1 -373,2 -361,1 -457,1 -409,1
-397,2 -385,2 481,1 469,1 457,1 445,1 -457,1 -445,1 481,2 469,1 457,2 445,1 433,2 421,1 469,2 457,2 445,2
433,1 421,2 409,2 397,1 445,3 433,2 421,2 409,2 397,2 385,2 433,3 421,2 409,2 397,2 385,2 373,2 361,1
433,2 421,4 409,3 397,2 385,3 373,1 421,2 409,4 397,3 385,2 373,3 361,2 409,2 397,4 385,3 373,3 361,3
349,2 397,3 385,4 373,3 361,3 349,3 337,2 385,5 373,3 361,3 349,3 337,3 325,2 385,2 373,4 361,4 349,3
337,3 325,2 313,2 373,5 361,3 349,3 337,3 325,3 313,2 301,2 373,3 361,4 349,3 337,3 325,3 313,2 301,2
289,2 373,2 361,4 349,3 337,3 325,3 313,2 301,2 289,2 277,2 361,4 349,4 337,3 325,3 313,2 301,2 289,2
277,2 265,2 361,3 349,4 337,3 325,3 313,3 301,2 289,2 277,1 265,2 253,2 -481,2 -457,1 -481,1 -457,1
-445,1 -481,1 -457,1 -433,1 -421,1 -457,2 -433,1 -421,1 -409,1 -445,2 -433,1 -421,1 -409,1 -397,1 -433,2
-421,2 -409,1 -397,1 -385,1 -433,1 -421,2 -409,2 -397,1 -385,1 -373,1 -421,2 -409,2 -397,2 -385,1 -373,1
-361,1 -457,1 -409,2 -397,2 -385,1 481,1 469,1 457,1 445,1 -457,1 -445,1 481,2 469,1 457,2 445,1 433,2
421,1 469,2 457,2 445,2 433,2 421,2 409,1 397,1 457,1 445,2 433,2 421,3 409,2 397,1 385,2 433,3 421,2
409,3 397,2 385,2 373,2 433,3 421,3 409,3 397,3 385,2 373,1 421,3 409,3 397,3 385,3 373,3 361,1 409,3
397,4 385,3 373,3 361,3 349,1 397,4 385,4 373,3 361,3 349,3 337,1 397,1 385,5 373,3 361,3 349,3 337,3
325,1 385,3 373,4 361,3 349,4 337,2 325,3 313,1 385,2 373,4 361,3 349,3 337,3 325,3 313,2 301,1 373,4
361,4 349,3 337,3 325,3 313,2 301,2 289,1 373,3 361,3 349,4 337,3 325,3 313,2 301,2 289,2 277,1 373,1
361,4 349,4 337,3 325,3 313,2 301,2 289,2 277,2 265,1 -481,2 -457,1 -481,1 -457,1 -445,1 -481,1 -457,1
-445,1 -421,1 -457,2 -445,1 -421,1 -409,1 -457,1 -445,1 -433,1 -421,1 -409,1 -397,1 -445,1 -433,2 -421,1
-409,1 -397,1 -385,1 -433,1 -421,2 -409,2 -397,1 -385,1 -373,1 -421,2 -409,2 -397,2 -385,1 -373,1 -361,1
-457,1 -409,2 -397,2 -385,1 481,1 469,1 457,2 -457,1 -445,1 481,2 469,1 457,2 445,2 433,1 421,1 469,2
457,2 445,2 433,2 421,2 409,2 457,1 445,3 433,2 421,2 409,2 397,2 385,1 445,1 433,3 421,2 409,2 397,2
385,2 373,2 433,4 421,3 409,3 397,3 385,2 421,4 409,3 397,3 385,3 373,3 409,4 397,4 385,3 373,3 361,2
349,1 409,1 397,4 385,4 373,3 361,3 349,2 337,1 397,3 385,3 373,4 361,3 349,3 337,2 325,1 385,4 373,4
361,3 349,4 337,2 325,2 313,1 385,3 373,4 361,3 349,3 337,3 325,2 313,2 301,1 385,1 373,4 361,4 349,3
337,3 325,2 313,2 301,2 289,1 373,4 361,3 349,4 337,3 325,2 313,3 301,2 289,1 277,1 -481,2 -469,1 -481,1
-457,1 -445,1 -481,1 -457,1 -445,1 -433,1 -469,1 -457,1 -445,1 -433,1 -409,1 -457,1 -445,1 -433,1 -421,1
-409,1 -397,1 -445,1 -433,2 -421,1 -409,1 -397,1 -385,1 -433,2 -421,2 -409,1 -397,1 -385,1 -373,1 -433,1
-421,2 -409,2 -397,1 -385,1 -373,1 -361,1 -469,1 -421,1 -409,2 -397,2 481,1 469,1 457,2 -469,1 -445,1
481,2 469,2 457,1 445,2 433,2 469,3 457,2 445,2 433,2 421,1 409,2 457,2 445,2 433,2 421,2 409,2 397,2
385,1 445,1 433,3 421,2 409,3 397,2 385,2 373,1 433,5 421,3 409,3 397,2 385,2 421,4 409,4 397,3 385,3
373,2 409,5 397,3 385,3 373,3 361,3 409,2 397,4 385,3 373,3 361,3 349,3 397,4 385,3 373,4 361,3 349,3
337,2 397,1 385,4 373,4 361,3 349,3 337,3 325,2 385,4 373,3 361,4 349,3 337,3 325,2 313,2 385,2 373,4
361,3 349,4 337,3 325,2 313,2 301,2 373,5 361,3 349,3 337,4 325,2 313,2 301,2 289,2 -481,2 -469,1 -481,1
-469,1 -445,1 -481,1 -457,1 -445,1 -433,1 -469,1 -457,1 -445,1 -433,1 -409,1 -457,1 -445,2 -433,1 -421,1
-397,1 -445,2 -433,1 -421,1 -409,2 -385,1 -433,2 -421,2 -409,1 -397,2 -385,1 -433,1 -421,2 -409,2 -397,1
-385,2 -373,1 -469,1 -421,1 -409,2 -397,2 481,1 469,2 457,1 -469,1 -445,1 481,2 469,2 457,2 445,1 433,2
469,3 457,2 445,2 433,2 421,2 409,1 457,2 445,3 433,2 421,2 409,2 397,2 445,2 433,3 421,2 409,2 397,2
385,2 373,1 445,1 433,4 421,3 409,3 397,3 385,1 433,1 421,4 409,4 397,3 385,2 373,2 421,2 409,4 397,3
385,3 373,3 361,2 409,3 397,4 385,3 373,3 361,3 349,2 397,4 385,4 373,3 361,4 349,2 337,2 397,2 385,4
373,4 361,3 349,3 337,3 325,1 385,4 373,4 361,3 349,4 337,2 325,3 313,1 385,3 373,4 361,3 349,4 337,2
325,3 313,2 301,1 -481,2 -469,1 -481,1 -469,1 -445,1 -481,1 -457,1 -445,1 -433,1 -469,1 -457,1 -445,1
-433,1 -421,1 -457,1 -445,2 -433,1 -421,1 -409,1 -445,2 -433,2 -421,1 -409,1 -397,1 -433,3 -421,1 -409,2
-397,1 -385,1 -433,1 -421,3 -409,1 -397,2 -385,1 -373,1 -469,1 -421,2 -409,2 -397,1 481,1 469,2 457,1
-469,1 -445,1 481,2 469,2 457,2 445,2 433,1 469,3 457,2 445,2 433,2 421,2 409,1 457,2 445,3 433,2 421,2
409,2 397,2 445,2 433,3 421,2 409,3 397,2 385,2 445,2 433,4 421,3 409,3 397,3 433,2 421,4 409,3 397,3
385,3 373,1 421,3 409,4 397,3 385,3 373,3 361,1 409,4 397,4 385,3 373,3 361,3 349,1 409,1 397,4 385,4
373,3 361,3 349,3 337,1 397,3 385,4 373,3 361,4 349,3 337,2 325,1 397,1 385,4 373,4 361,3 349,3 337,3
325,2 313,1 385,4 373,4 361,3 349,3 337,3 325,2 313,2 301,1 -481,2 -469,1 -481,1 -469,1 -445,1 -481,1
-469,1 -445,1 -433,1 -469,1 -457,1 -445,1 -433,1 -421,1 -457,2 -445,1 -433,1 -421,1 -409,1 -445,2 -433,2
-421,1 -409,1 -397,1 -445,1 -433,2 -421,2 -409,1 -397,1 -385,1 -433,2 -421,2 -409,2 -397,1 -385,1 -373,1
-469,1 -421,2 -409,2 -397,1 481,1 469,2 457,1 -469,1 -445,1 481,2 469,2 457,2 445,2 433,1 481,1 469,2
457,2 445,3 433,2 421,2 457,3 445,2 433,3 421,2 409,2 397,1 445,3 433,2 421,3 409,2 397,2 385,2 445,3
433,4 421,3 409,2 397,3 433,3 421,4 409,3 397,3 385,3 421,3 409,4 397,4 385,3 373,2 361,1 409,5 397,3
385,4 373,3 361,2 349,1 409,2 397,4 385,4 373,3 361,3 349,3 397,4 385,4 373,3 361,4 349,2 337,3 397,2
385,4 373,4 361,3 349,3 337,3 325,2 -481,2 -469,1 -481,1 -469,1 -445,1 -481,1 -469,1 -445,1 -433,1 -469,1
-457,1 -445,1 -433,1 -421,1 -457,2 -445,1 -433,1 -421,1 -409,1 -445,2 -433,2 -421,1 -409,1 -397,1 -445,1
-433,2 -421,2 -409,1 -397,1 -385,1 -433,2 -421,2 -409,2 -397,1 -385,1 -373,1 -469,1 -421,2 -409,2 -397,1
481,1 469,2 457,1 -469,1 -457,1 481,2 469,2 457,2 445,2 433,1 481,1 469,2 457,3 445,2 433,2 421,2 457,3
445,3 433,2 421,2 409,2 397,1 445,3 433,3 421,2 409,3 397,2 385,1 445,4 433,3 421,3 409,3 397,2 433,4
421,3 409,4 397,3 385,2 421,4 409,4 397,3 385,3 373,3 421,1 409,4 397,4 385,3 373,3 361,3 409,3 397,4
385,3 373,4 361,3 349,2 397,5 385,4 373,3 361,3 349,3 337,2 397,3 385,4 373,3 361,4 349,3 337,2 325,2
-481,2 -469,1 -481,1 -469,1 -457,1 -481,1 -469,1 -457,1 -433,1 -469,1 -457,1 -445,1 -433,1 -421,1 -457,2
-445,1 -433,1 -421,1 -409,1 -457,1 -445,2 -433,1 -421,1 -409,1 -397,1 -445,1 -433,3 -421,1 -409,1 -397,1
-385,1 -433,3 -421,2 -409,1 -397,2 -385,1 -469,1 -433,1 -421,2 -409,2 481,1 469,2 457,1 -469,1 -457,1
481,2 469,3 457,2 445,1 433,1 481,1 469,3 457,2 445,2 433,2 421,2 457,3 445,3 433,2 421,3 409,2 445,4
433,2 421,3 409,2 397,2 385,1 445,4 433,4 421,3 409,3 397,1 433,4 421,4 409,3 397,3 385,2 421,5 409,4
397,3 385,3 373,2 421,2 409,4 397,4 385,3 373,3 361,2 409,4 397,4 385,3 373,3 361,3 349,2 409,1 397,5
385,3 373,4 361,3 349,3 337,1 -481,2 -469,1 -481,1 -469,1 -457,1 -481,1 -469,1 -457,1 -445,1 -469,2
-457,1 -445,1 -421,1 -457,2 -445,1 -433,1 -421,1 -409,1 -457,1 -445,2 -433,1 -421,1 -409,1 -397,1 -445,2
-433,2 -421,1 -409,2 -397,1 -433,3 -421,2 -409,1 -397,2 -385,1 -469,1 -433,1 -421,2 -409,2 481,2 469,1
457,1 -469,1 -457,1 481,3 469,2 457,2 445,2 481,1 469,3 457,2 445,3 433,2 421,1 457,4 445,2 433,3 421,2
409,2 457,1 445,3 433,3 421,2 409,3 397,2 445,5 433,3 421,3 409,3 397,1 433,5 421,4 409,3 397,3 385,1
433,1 421,5 409,3 397,3 385,3 373,2 421,3 409,4 397,3 385,4 373,3 361,1 409,5 397,3 385,4 373,3 361,3
349,1 409,2 397,4 385,4 373,4 361,3 349,2 337,1 -1,53 1,2 -1,7 1,4 -1,6 1,6 -1,5 1,8 -1,4 1,10 -1,3 1,12
-1,2 1,14 -1,2 1,15 -1,1 1,313 -1,1 1,14 -1,1 1,13 -1,1 1,12 -1,1 1,11 -1,1 1,10 -1,1 1,8 -1,1 1,8 -1,1
1,7 -1,1 1,6 -1,1 1,6 -1,1 1,6 -1,1 1,4 -1,1 1,4 -1,1 1,4 -1,1 1,2 -1,1 1,2 -1,1 1,2 -1,1 1,7 -1,1 1,1
-1,1 1,6 -209,64 145,1 161,1 -209,8 145,1 177,1 193,1 209,1 -209,7 161,1 177,1 209,4 -209,6 177,1 193,1
209,6 -209,5 177,1 209,9 -209,4 193,1 209,11 -209,3 193,1 209,13 -209,3 209,15 -209,2 209,17 -209,2
209,18 -209,1 209,20 -209,1 209,21 -209,1 209,22 241,1 209,23 225,1 209,24 241,1 209,25 225,1 209,24
241,1 209,22 257,1 209,20 273,1 209,19 -209,1 209,18 -209,1 209,16 -209,1 209,15 -209,1 209,14 -209,1
209,13 -209,1 241,1 209,11 -241,1 257,1 209,10 -209,1 209,10 -209,1 225,1 209,8 -209,1 241,1 209,7 -209,1
257,1 209,7 -257,1 273,1 209,6 -289,1 289,1 209,6 -241,1 273,1 209,4 -289,1 289,1 209,4 -321,1 305,1
209,4 -209,1 209,3 -209,1 209,3 -209,1 209,3 -209,1 209,2 321,1 209,2 321,1 209,2 321,1 209,2 337,1 209,2
337,1 209,1 321,1 209,1 321,1 209,1 289,1 209,1 257,1 209,1 -209,65 129,1 -209,9 129,1 177,1 193,1 -209,8
145,1 177,1 209,3 -209,7 161,1 193,1 209,5 -209,6 161,1 209,8 -209,5 177,1 209,10 -209,5 209,12 -209,4
209,14 -209,3 209,16 -209,3 209,17 -209,2 209,19 -209,2 209,20 -209,2 209,21 -209,1 225,1 209,22 -209,1
225,1 209,23 -209,1 225,1 209,24 -209,1 225,1 209,24 -209,1 225,1 209,23 -209,1 225,1 209,21 -209,1 225,1
209,19 -209,1 241,1 209,18 -209,1 241,1 209,17 -209,1 257,1 209,15 -209,1 257,1 209,14 -225,1 273,1
209,13 -257,1 289,1 209,12 -289,1 289,1 209,12 -209,1 273,1 209,10 -209,1 273,1 209,9 -241,1 289,1 209,8
-273,1 289,1 209,8 -289,1 305,1 209,7 -305,1 305,1 209,7 -289,1 305,1 209,6 -305,1 305,1 209,5 -321,1
321,1 209,5 -225,1 209,4 -241,1 225,1 209,3 337,1 209,4 337,1 209,3 321,1 209,3 321,1 209,3 321,1 209,3
337,1 209,3 337,1 209,2 321,1 209,2 321,1 209,2 305,1 209,2 -209,3 -193,1 -209,2 -193,1 -209,38 -193,1
-209,9 -193,1 -209,10 -193,1 -209,10 177,1 -209,10 177,1 209,2 -209,9 193,1 209,4 -209,8 209,7 -209,7
209,9 -209,6 209,11 -209,5 209,13 -209,4 209,15 -209,4 209,16 -209,3 209,18 -209,3 209,19 -209,2 225,1
209,20 -209,2 209,22 -209,2 209,23 -209,1 257,1 209,24 -209,1 257,1 209,25 -209,1 257,1 209,24 -209,1
257,1 209,22 -209,1 257,1 209,21 -209,1 273,1 209,19 -209,1 273,1 209,18 -225,1 273,1 209,17 -241,1 289,1
209,16 -257,1 289,1 225,1 209,14 -289,1 305,1 225,1 209,13 -305,1 305,1 225,1 209,12 -241,1 289,1 225,1
209,10 -257,1 289,1 225,1 209,9 -273,1 305,1 225,1 209,9 -289,1 305,1 225,1 209,8 -305,1 305,1 241,1
209,7 -321,1 321,1 241,1 209,7 -305,1 305,1 225,1 209,6 -321,1 321,1 241,1 209,5 -337,1 321,1 241,1 209,5
337,1 257,1 209,4 337,1 257,1 209,4 337,1 257,1 209,4 337,1 257,1 209,3 321,1 241,1 209,3 321,1 241,1
209,3 337,1 241,1 209,3 337,1 241,1 209,3 337,1 241,1 209,2 321,1 241,1 209,2 321,1 241,1 209,2 -209,1
-193,1 -209,1 -177,1 -209,2 -177,1 -193,1 -209,2 -193,2 -209,33 -193,1 -209,9 -177,1 -193,1 -209,9 -177,1
-193,1 -209,10 -193,2 -209,9 177,1 209,1 -209,10 193,1 209,3 -209,9 209,6 -209,8 209,8 -209,7 209,10
-209,6 209,12 -209,5 209,14 -209,4 225,1 209,15 -209,4 209,17 -209,3 225,1 209,18 -209,3 209,20 -209,2
257,1 209,21 -209,2 241,1 209,22 -209,2 241,1 209,23 -209,2 241,1 209,24 -209,2 241,1 209,25 -209,1 289,1
241,1 209,23 -225,1 289,1 241,1 209,21 -225,1 289,1 241,1 209,20 -241,1 289,1 241,1 209,18 -257,1 289,1
241,1 209,17 -273,1 305,1 241,1 209,16 -289,1 305,1 257,1 209,15 -305,1 305,1 257,1 209,14 -305,1 321,1
257,1 209,13 -257,1 305,1 257,1 209,11 -273,1 305,1 257,1 209,10 -289,1 305,1 257,1 209,10 -305,1 321,1
257,1 209,9 -321,1 321,1 257,1 209,8 -321,1 321,1 257,1 209,8 -305,1 321,1 257,1 209,7 -321,1 321,1 257,1
209,6 -337,1 321,1 257,1 209,6 337,1 273,1 209,5 337,1 273,1 209,5 337,1 273,1 209,5 337,1 273,1 209,5
337,1 273,1 209,4 337,1 273,1 209,4 337,1 273,1 209,4 337,1 273,1 209,4 337,1 273,1 209,3 337,1 273,1
209,3 -209,1 -193,2 -161,1 -193,1 -209,1 -161,1 -177,1 -209,2 -177,2 -193,1 -209,2 -193,2 -209,28 -177,1
-209,9 -161,1 -177,1 -209,9 -145,1 -177,1 -193,1 -209,9 -177,2 -193,1 -209,9 193,1 -193,3 -209,8 209,3
-209,10 209,5 -209,9 209,7 -209,8 209,9 -209,7 209,11 -209,6 209,13 -209,5 209,15 -209,4 225,1 209,16
-209,4 209,18 -209,3 241,1 209,19 -209,3 225,1 209,20 -209,2 273,1 225,1 209,21 -209,2 257,1 225,1 209,22
-209,2 257,1 225,1 209,23 -209,2 257,1 209,25 -225,1 -209,1 257,1 209,24 -241,1 289,1 257,1 209,22 -241,1
289,1 257,1 209,21 -257,1 289,1 257,1 209,20 -273,1 305,1 257,1 209,18 -273,1 305,1 257,1 209,17 -289,1
305,1 257,1 225,1 209,15 -305,1 305,1 273,1 225,1 209,14 -305,1 321,1 273,1 225,1 209,13 -273,1 305,1
257,1 225,1 209,11 -273,1 305,1 257,1 225,1 209,11 -289,1 305,1 273,1 225,1 209,10 -305,1 321,1 273,1
225,1 209,9 -321,1 321,1 273,1 225,1 209,9 -321,1 321,1 273,1 225,1 209,8 -305,1 321,1 273,1 225,1 209,7
-321,1 321,1 273,1 225,1 209,6 -321,1 321,1 273,1 225,1 209,6 321,1 289,1 241,1 209,5 337,1 289,1 241,1
209,5 337,1 289,1 225,1 209,5 337,1 289,1 225,1 209,4 321,1 273,1 225,1 209,4 321,1 273,1 225,1 209,4
321,1 273,1 225,1 209,4 321,1 273,1 225,1 209,3 321,1 273,1 225,1 209,3 -209,1 -193,1 -209,1 -177,1
-193,1 -209,1 -177,1 -193,1 -209,2 -193,2 -209,3 -193,1 -209,29 -177,1 -209,9 -161,1 -193,1 -209,9 -145,1
-177,1 -209,10 -177,2 -209,10 209,1 -193,1 -209,10 209,3 -209,9 209,6 -209,8 209,8 -209,7 209,10 -209,6
209,12 -209,5 209,14 -209,4 225,1 209,15 -209,4 209,17 -209,3 225,1 209,18 -209,2 257,1 225,1 209,19
-209,2 241,1 225,1 209,20 -209,2 241,1 209,22 -209,1 273,1 241,1 209,23 -209,1 257,1 241,1 209,24 -209,1
257,1 241,1 209,25 289,1 273,1 241,1 209,25 289,1 273,1 241,1 209,23 289,1 273,1 241,1 209,22 289,1 273,1
241,1 209,20 305,1 273,1 241,1 209,19 305,1 273,1 241,1 209,18 305,1 273,1 241,1 209,17 321,1 289,1 241,1
209,16 321,1 289,1 257,1 209,15 305,1 273,1 241,1 209,13 305,1 289,1 241,1 209,12 321,1 289,1 241,1
209,11 321,1 289,1 241,1 209,11 321,1 289,1 257,1 209,10 321,1 289,1 257,1 209,9 321,1 289,1 257,1 209,8
337,1 289,1 257,1 209,8 337,1 289,1 257,1 209,7 305,1 257,1 225,1 209,6 305,1 257,1 225,1 209,6 305,1
257,1 225,1 209,5 305,1 257,1 209,6 -209,1 -193,1 -209,1 -177,1 -209,2 -177,1 -193,1 -209,2 -193,2
-209,33 -177,1 -209,9 -161,1 -193,1 -209,9 -161,1 -193,1 -209,10 -193,2 -209,10 209,1 -209,10 209,4
-209,9 209,6 -209,8 209,8 -209,7 209,10 -209,5 225,1 209,12 -209,4 241,1 209,14 -209,3 257,1 209,16
-209,3 225,1 209,17 -209,2 241,1 225,1 209,18 -209,1 273,1 241,1 209,20 -209,1 257,1 225,1 209,21 273,1
257,1 225,1 209,22 273,1 257,1 225,1 209,23 273,1 257,1 225,1 209,24 273,1 257,1 225,1 209,25 273,1 257,1
225,1 209,25 273,1 257,1 225,1 209,24 273,1 257,1 225,1 209,22 273,1 257,1 225,1 209,21 289,1 257,1 225,1
209,20 289,1 257,1 225,1 209,18 289,1 257,1 241,1 209,17 289,1 273,1 241,1 209,16 289,1 273,1 241,1
209,15 289,1 257,1 225,1 209,13 289,1 273,1 241,1 209,13 289,1 273,1 241,1 209,12 305,1 273,1 241,1
209,11 305,1 273,1 241,1 209,11 305,1 273,1 241,1 209,10 305,1 273,1 241,1 209,9 305,1 273,1 241,1 209,8
305,1 273,1 241,1 209,8 -209,3 -177,1 -209,2 -177,1 -193,1 -209,2 -193,1 -209,34 -193,1 -209,9 -177,1
-193,1 -209,9 -161,1 -193,1 -209,10 -193,2 -209,9 193,1 209,1 -209,10 209,4 -209,9 209,6 -209,7 209,9
-209,6 209,11 -209,5 209,13 -209,4 225,1 209,14 -209,3 225,1 209,16 -209,2 241,1 225,1 209,17 -209,1
257,1 225,1 209,19 257,1 241,1 225,1 209,20 257,1 241,1 225,1 209,21 257,1 241,1 225,1 209,22 257,1 241,1
225,1 209,23 257,1 241,1 225,1 209,24 257,1 241,1 225,1 209,25 257,1 241,1 225,1 209,26 257,1 241,1 225,1
209,24 257,1 241,1 225,1 209,23 257,1 241,1 225,1 209,21 273,1 241,1 225,1 209,20 273,1 241,1 225,1
209,19 273,1 257,1 225,1 209,18 273,1 257,1 225,1 209,17 273,1 257,1 225,1 209,16 273,1 257,1 225,1
209,14 273,1 257,1 225,1 209,13 273,1 257,1 225,1 209,12 289,1 257,1 225,1 209,12 289,1 257,1 225,1
209,11 289,1 257,1 225,1 209,11 289,1 257,1 225,1 209,9 289,1 257,1 225,1 209,9 289,1 257,1 225,1 209,8
-209,3 -193,1 -209,2 -193,1 -209,38 -193,1 -209,9 -177,1 -209,10 -177,1 -193,1 -209,21 209,2 -209,10
209,4 -209,8 209,7 -209,7 209,9 -209,5 241,1 209,11 -209,4 225,1 209,13 -209,3 241,1 209,15 -209,2 241,1
225,1 209,16 -209,1 257,1 225,1 209,18 257,1 241,1 225,1 209,19 241,2 225,1 209,20 241,2 225,1 209,21
241,2 209,23 241,1 225,1 209,24 241,1 225,1 209,25 241,2 209,26 257,1 241,1 209,27 257,1 241,1 209,26
257,1 241,1 209,25 257,1 241,1 209,23 257,1 241,1 225,1 209,21 257,1 241,1 225,1 209,20 257,1 241,1 225,1
209,18 273,1 241,1 225,1 209,17 273,1 257,1 225,1 209,16 257,1 241,1 225,1 209,15 273,1 241,1 225,1
209,14 273,1 241,1 225,1 209,13 273,1 257,1 225,1 209,12 273,1 257,1 225,1 209,12 273,1 257,1 225,1
209,11 273,1 257,1 225,1 209,10 273,1 257,1 225,1 209,9 273,1 257,1 225,1 209,9 -209,3 -193,1 -209,2
-193,1 -209,38 -193,1 -209,9 -177,1 -209,10 -177,1 -209,22 209,2 -209,9 225,1 209,4 -209,8 209,7 -209,6
225,1 209,9 -209,5 225,1 209,11 -209,3 241,1 225,1 209,13 -209,2 241,1 225,1 209,15 -209,1 257,1 225,2
209,16 257,1 241,1 225,1 209,18 241,2 225,1 209,19 241,1 225,2 209,20 241,1 225,1 209,22 241,1 225,1
209,23 241,1 225,1 209,24 241,1 225,1 209,25 241,1 225,1 209,26 241,1 225,1 209,27 241,1 225,1 209,27
241,1 225,1 209,25 241,1 225,1 209,24 257,1 241,1 209,23 257,1 241,1 209,21 257,1 241,1 209,20 257,1
241,1 225,1 209,18 257,1 241,1 225,1 209,17 257,1 241,1 209,16 257,1 241,1 225,1 209,15 257,1 241,1 225,1
209,14 257,1 241,1 225,1 209,13 273,1 241,1 225,1 209,12 273,1 241,1 225,1 209,12 -209,3 -193,1 -209,2
-193,1 -209,38 -193,1 -209,9 -177,1 -209,10 -193,1 -209,22 209,2 -209,9 209,5 -209,7 225,1 209,7 -209,5
257,1 225,1 209,9 -209,4 241,1 225,1 209,11 -209,2 257,1 241,1 225,1 209,13 -209,1 257,1 241,1 225,1
209,15 257,1 241,1 225,1 209,17 241,2 225,1 209,18 241,1 225,2 209,19 241,1 225,1 209,21 241,1 225,1
209,22 241,1 225,1 209,23 241,1 225,1 209,24 241,1 225,1 209,25 241,1 225,1 209,26 241,1 225,1 209,27
241,1 225,1 209,28 241,1 225,1 209,26 241,1 225,1 209,25 241,1 225,1 209,23 241,1 225,1 209,22 241,2
209,21 257,1 241,1 209,20 257,1 241,1 225,1 209,18 257,1 241,1 209,17 257,1 241,1 209,16 257,1 241,1
209,15 257,1 241,1 209,15 257,1 241,1 225,1 209,13 257,1 241,1 225,1 209,12 -209,3 -193,1 -209,51 -193,1
-209,10 -193,1 -209,21 225,1 209,2 -209,9 209,5 -209,7 225,1 209,7 -209,5 241,1 209,10 -209,3 241,1 225,1
209,12 -209,1 273,1 241,1 225,1 209,14 257,1 241,1 225,2 209,15 241,2 225,1 209,17 241,1 225,2 209,18
241,1 225,1 209,20 225,2 209,21 225,2 209,22 225,2 209,23 225,2 209,24 225,2 209,25 241,1 225,1 209,26
241,1 225,1 209,27 241,1 225,1 209,28 241,1 225,1 209,27 241,1 225,1 209,25 241,1 225,1 209,24 241,1
225,1 209,23 241,1 225,1 209,22 241,1 225,1 209,20 257,1 241,1 209,19 241,1 225,1 209,18 241,1 225,1
209,17 257,1 241,1 209,16 257,1 241,1 209,15 -209,55 -193,1 -209,32 225,1 209,2 -209,8 225,1 209,5 -209,6
241,1 225,1 209,7 -209,4 241,1 225,1 209,10 -209,2 257,1 241,1 225,1 209,12 273,1 257,1 241,1 225,1
209,14 241,2 225,1 209,16 241,1 225,2 209,17 241,1 225,2 209,18 225,2 209,20 225,2 209,21 225,2 209,22
225,2 209,23 225,2 209,24 225,2 209,25 225,2 209,26 225,2 209,27 241,1 225,1 209,28 241,1 225,1 209,28
241,1 225,1 209,26 241,1 225,1 209,25 241,1 225,1 209,23 241,1 225,1 209,22 241,1 225,1 209,21 241,1
225,1 209,20 241,1 225,1 209,18 241,1 225,1 209,18 241,1 225,1 209,17 -209,55 -193,1 -209,21 241,1
-209,10 209,3 -209,7 257,1 225,1 209,5 -209,5 257,1 225,1 209,8 -209,3 257,1 241,1 225,1 209,10 -209,1
273,1 241,2 225,1 209,12 257,1 241,1 225,2 209,14 241,2 225,1 209,16 241,1 225,2 209,17 225,2 209,19
225,2 209,20 225,2 209,21 225,2 209,22 225,2 209,23 225,2 209,24 225,2 209,25 225,2 209,26 225,2 209,27
225,2 209,28 225,2 209,29 241,1 225,1 209,27 241,1 225,1 209,26 241,1 225,1 209,24 241,1 225,1 209,23
241,1 225,1 209,22 241,1 225,1 209,21 241,1 225,1 209,19 -209,77 241,1 -209,9 241,1 209,3 -209,7 241,1
225,1 209,5 -209,5 241,1 225,1 209,8 -209,2 273,1 257,1 241,1 225,1 209,10 257,2 241,1 225,2 209,12 241,2
225,2 209,14 241,1 225,2 209,16 241,1 225,2 209,17 225,2 209,19 225,2 209,20 225,2 209,21 225,2 209,22
225,2 209,23 225,2 209,24 225,2 209,25 225,2 209,26 225,2 209,27 225,2 209,28 225,2 209,29 225,2 209,28
241,1 225,1 209,26 241,1 225,1 209,25 241,1 225,1 209,24 241,1 225,1 209,23 241,1 225,1 209,22 -209,77
225,1 -209,9 241,1 209,3 -209,6 257,1 241,1 225,1 209,5 -209,4 257,1 241,1 225,1 209,8 -209,1 273,1 257,1
241,2 225,1 209,10 257,2 241,1 225,2 209,12 241,2 225,2 209,14 241,1 225,2 209,16 225,3 209,17 225,2
209,19 225,2 209,20 225,2 209,21 225,2 209,22 225,2 209,23 225,2 209,24 225,2 209,25 225,2 209,26 225,2
209,27 225,2 209,28 225,2 209,29 225,2 209,29 225,2 209,27 241,1 225,1 209,26 241,1 225,1 209,25 241,1
225,1 209,23 241,1 225,1 209,22 -209,55 -225,1 -209,20 257,1 225,1 -209,8 257,1 241,1 225,1 209,2 -209,6
257,1 241,1 225,1 209,5 -209,3 273,1 257,1 241,1 225,2 209,7 273,2 257,1 241,2 225,1 209,10 257,1 241,2
225,2 209,12 241,2 225,2 209,14 241,1 225,2 209,16 225,3 209,17 225,3 209,18 225,2 209,20 225,2 209,21
225,2 209,22 225,2 209,23 225,2 209,24 225,2 209,25 225,2 209,26 225,2 209,27 225,2 209,28 225,2 209,29
225,2 209,30 225,2 209,28 241,1 225,1 209,27 241,1 225,1 209,25 241,1 225,1 209,24 241,1 225,1 209,23
-209,3 -225,1 -209,51 -225,1 -209,20 257,1 225,1 -209,8 257,1 241,1 225,1 209,2 -209,5 273,1 257,1 241,1
225,1 209,5 -209,2 273,1 257,2 241,1 225,2 209,7 273,1 257,2 241,2 225,1 209,10 257,1 241,2 225,2 209,12
241,2 225,2 209,14 241,1 225,3 209,15 225,3 209,17 225,3 209,18 225,2 209,20 225,2 209,21 225,2 209,22
225,2 209,23 225,2 209,24 225,2 209,25 225,2 209,26 225,2 209,27 225,2 209,28 225,2 209,29 225,2 209,30
225,2 209,29 241,1 225,1 209,28 241,1 225,1 209,26 241,1 225,1 209,25 -209,3 -225,1 -209,2 -225,1 -209,48
-225,1 -209,10 -225,1 -209,9 241,1 225,1 -209,7 273,1 241,2 225,1 209,2 -209,4 273,1 257,1 241,2 225,1
209,5 -209,1 289,1 273,1 257,1 241,2 225,2 209,7 257,2 241,3 225,2 209,9 257,1 241,2 225,2 209,12 241,2
225,3 209,13 241,1 225,3 209,15 225,3 209,17 225,3 209,18 225,2 209,20 225,2 209,21 225,2 209,22 225,2
209,23 225,2 209,24 225,2 209,25 225,2 209,26 225,2 209,27 225,2 209,28 225,2 209,29 225,2 209,30 225,2
209,30 241,1 225,1 209,28 241,1 225,1 209,27 -209,3 -241,1 -209,2 -225,1 -209,38 -225,1 -209,9 -225,1
-209,10 -225,1 -209,8 273,1 241,1 225,1 -209,6 289,1 257,1 241,2 225,1 209,2 -209,3 289,1 273,1 257,1
241,2 225,1 209,5 273,2 257,2 241,2 225,2 209,7 257,2 241,3 225,2 209,9 241,3 225,3 209,11 241,2 225,3
209,13 241,1 225,3 209,15 225,3 209,17 225,3 209,18 225,3 209,19 225,2 209,21 225,2 209,22 225,2 209,23
225,2 209,24 225,2 209,25 225,2 209,26 225,2 209,27 225,2 209,28 225,2 209,29 225,2 209,30 225,2 209,31
241,1 225,1 209,29 -209,3 -241,1 -209,2 -225,1 -209,38 -225,1 -209,9 -241,1 -209,10 -225,1 -209,8 257,1
241,2 -209,6 273,1 257,1 241,2 225,1 209,2 -209,2 289,1 273,2 257,1 241,2 225,2 209,4 273,2 257,2 241,2
225,2 209,7 257,2 241,3 225,2 209,9 241,3 225,3 209,11 241,2 225,3 209,13 241,1 225,3 209,15 241,1 225,3
209,16 225,3 209,18 225,3 209,19 225,3 209,20 225,2 209,22 225,2 209,23 225,2 209,24 225,2 209,25 225,2
209,26 225,2 209,27 225,2 209,28 225,2 209,29 225,2 209,30 241,1 225,1 209,31 -209,3 -241,1 -209,2 -225,1
-209,38 -241,1 -209,9 -241,1 -209,10 -225,2 -209,6 289,1 257,1 241,2 -209,5 289,1 273,1 257,1 241,2 225,1
209,2 -209,1 305,1 289,1 273,1 257,2 241,2 225,2 209,4 273,2 257,2 241,2 225,3 209,6 257,2 241,3 225,2
209,9 241,4 225,2 209,11 241,2 225,3 209,13 241,2 225,2 209,15 241,1 225,3 209,16 225,3 209,18 225,3
209,19 225,3 209,20 225,3 209,21 225,3 209,22 225,3 209,23 225,2 209,25 225,2 209,26 225,2 209,27 225,2
209,28 225,2 209,29 241,1 225,2 209,29 -209,1 -225,1 -209,1 -257,1 -209,2 -241,1 -225,1 -209,2 -225,1
-209,34 -241,1 -209,9 -241,1 -225,1 -209,9 -241,1 -225,1 -209,6 273,1 257,1 241,2 -225,2 -209,2 305,1
289,1 273,1 257,1 241,2 225,2 209,1 305,1 289,2 273,1 257,2 241,2 225,2 209,4 273,2 257,2 241,3 225,2
209,6 257,2 241,3 225,3 209,8 257,1 241,3 225,3 209,10 241,3 225,3 209,12 241,2 225,3 209,14 241,1 225,3
209,16 241,1 225,3 209,17 225,3 209,19 225,3 209,20 225,3 209,21 225,3 209,22 225,3 209,23 225,3 209,24
225,3 209,25 225,3 209,26 225,3 209,27 241,1 225,2 209,28 241,1 225,2 209,29 -209,1 -225,1 -209,1 -257,1
-209,2 -241,1 -225,1 -209,2 -225,2 -209,33 -257,1 -209,9 -257,1 -225,1 -209,8 289,1 -241,1 -225,1 -209,5
305,1 273,1 257,2 241,1 -225,2 -209,1 321,1 289,1 273,2 257,2 241,1 225,2 209,1 289,2 273,2 257,3 241,2
225,2 209,3 273,2 257,3 241,2 225,2 209,6 257,3 241,3 225,2 209,8 257,1 241,3 225,3 209,10 241,3 225,3
209,12 241,2 225,3 209,14 241,2 225,3 209,15 241,1 225,3 209,17 241,1 225,3 209,18 225,3 209,20 225,3
209,21 225,3 209,22 225,3 209,23 225,3 209,24 225,3 209,25 241,1 225,2 209,26 241,1 225,2 209,27 241,1
225,2 209,28 -209,1 -241,1 -209,1 -273,1 -225,1 -209,1 -241,1 -225,1 -209,2 -225,3 -209,2 -225,1 -209,29
-257,1 -209,9 -257,1 -225,1 -209,8 289,1 -241,2 -209,5 289,1 273,1 257,2 241,1 -225,3 305,1 289,1 273,2
257,2 241,2 225,1 209,1 289,2 273,3 257,2 241,2 225,2 209,3 273,2 257,3 241,2 225,3 209,5 257,3 241,3
225,2 209,8 257,1 241,4 225,2 209,10 241,3 225,3 209,12 241,3 225,3 209,13 241,2 225,3 209,15 241,2 225,3
209,16 241,1 225,3 209,18 241,1 225,3 209,19 241,1 225,3 209,20 241,1 225,3 209,21 241,1 225,2 209,23
241,1 225,2 209,24 241,1 225,2 209,25 241,1 225,2 209,26 241,1 225,2 209,27 -209,1 -241,1 -225,1 -273,1
-225,1 -209,1 -257,1 -241,1 -209,2 -241,1 -225,3 -209,1 -225,3 -209,27 -257,1 -209,9 -257,1 -241,1 -209,7
305,1 289,1 -241,2 -225,1 -209,3 305,1 289,1 273,2 257,1 241,1 -241,2 305,2 289,1 273,2 257,2 241,2 225,2
289,2 273,3 257,2 241,2 225,2 209,3 273,2 257,3 241,3 225,2 209,5 257,3 241,3 225,3 209,7 257,2 241,3
225,3 209,9 241,4 225,3 209,11 241,3 225,3 209,13 241,2 225,3 209,15 241,2 225,3 209,16 241,2 225,3
209,17 241,1 225,3 209,19 241,1 225,3 209,20 241,1 225,3 209,21 241,1 225,3 209,22 241,1 225,3 209,23
241,1 225,3 209,24 241,1 225,3 209,25 241,1 225,3 209,26 -209,1 -241,1 -225,1 -273,1 -241,1 -209,1 -257,1
-241,1 -225,1 -209,1 -241,2 -225,2 -209,1 -225,4 -209,2 -225,2 -209,22 -273,1 -209,9 -257,1 -241,1 -209,7
305,1 289,1 -257,1 -241,1 -225,1 -209,2 321,1 305,1 289,1 273,2 257,1 241,1 321,2 305,1 289,2 273,2 257,2
241,2 225,2 289,2 273,3 257,2 241,3 225,2 209,2 273,2 257,4 241,2 225,3 209,4 257,4 241,3 225,2 209,7
257,2 241,4 225,2 209,9 257,1 241,3 225,3 209,11 241,4 225,3 209,12 241,3 225,3 209,14 241,2 225,3 209,16
241,2 225,3 209,17 241,2 225,3 209,18 241,2 225,2 209,20 241,2 225,2 209,21 241,2 225,2 209,22 241,2
225,2 209,23 241,2 225,2 209,24 241,2 225,2 209,25 -225,1 -257,1 -241,1 -289,1 -241,1 -225,1 -257,1
-241,1 -225,1 -209,1 -241,2 -225,2 -209,1 -241,1 -225,3 -209,2 -225,4 -209,4 -225,1 -209,15 -273,1 -209,9
-273,1 -241,1 -209,7 305,1 289,1 -257,1 -241,1 -225,1 -209,2 321,1 305,1 289,1 273,2 257,2 321,1 305,2
289,2 273,3 257,2 241,2 225,1 289,2 273,3 257,3 241,2 225,2 209,2 273,3 257,3 241,3 225,2 209,4 257,4
241,3 225,3 209,6 257,3 241,3 225,3 209,8 257,1 241,4 225,3 209,10 241,4 225,3 209,12 241,3 225,3 209,14
241,3 225,3 209,15 241,2 225,3 209,17 241,2 225,3 209,18 241,2 225,3 209,19 241,2 225,3 209,20 241,2
225,3 209,21 241,2 225,2 209,23 241,2 225,2 209,24 241,2 225,2 209,25 -225,1 -257,1 -241,1 -289,1 -241,1
-225,1 -273,1 -257,1 -225,1 -209,1 -257,1 -241,2 -225,1 -209,1 -241,2 -225,3 -209,1 -225,5 -209,2 -225,4
-209,5 -225,1 -209,7 -273,1 -209,9 -273,1 -257,1 -209,6 321,1 305,1 289,1 -257,2 -241,1 -209,1 321,1
305,2 289,1 273,2 257,2 305,3 289,3 273,2 257,2 241,2 225,1 289,3 273,3 257,2 241,3 225,2 209,1 273,3
257,3 241,3 225,3 209,3 273,1 257,4 241,3 225,2 209,6 257,3 241,4 225,2 209,8 257,2 241,4 225,2 209,10
257,1 241,4 225,3 209,11 241,4 225,3 209,13 241,3 225,3 209,15 241,3 225,3 209,16 241,3 225,3 209,17
241,2 225,3 209,19 241,2 225,3 209,20 241,2 225,3 209,21 241,2 225,3 209,22 241,2 225,3 209,23 -241,1
-273,1 -241,1 -305,1 -257,1 -225,1 -273,1 -257,1 -241,1 -225,1 -257,2 -241,2 -209,1 -241,4 -225,1 -209,1
-241,2 -225,3 -209,2 -225,5 -209,3 -225,4 -209,5 -289,1 -225,1 -209,8 -273,1 -257,1 -209,6 321,1 305,1
289,1 -273,1 -257,1 -241,1 337,1 321,1 305,2 289,2 273,1 257,2 305,3 289,3 273,2 257,3 241,2 289,3 273,3
257,3 241,2 225,2 209,1 273,4 257,3 241,3 225,2 209,3 273,2 257,3 241,3 225,3 209,5 257,4 241,3 225,3
209,7 257,3 241,3 225,3 209,9 257,2 241,3 225,3 209,11 241,4 225,3 209,13 241,4 225,3 209,14 241,4 225,2
209,16 241,3 225,3 209,17 241,3 225,3 209,18 241,3 225,3 209,19 241,3 225,2 209,21 241,3 225,2 209,22
241,3 225,2 209,23 -241,1 -273,1 -257,1 -305,1 -257,1 -241,1 -273,1 -257,1 -241,1 -225,1 -257,2 -241,2
-209,1 -257,1 -241,3 -225,1 -209,1 -241,4 -225,1 -209,2 -225,5 -209,3 -225,5 -209,4 -289,1 -225,3 -209,6
-289,1 -257,1 -209,5 337,1 321,1 305,1 289,1 -273,1 -257,1 337,2 321,1 305,2 289,2 273,2 257,1 305,4
289,2 273,3 257,2 241,2 289,3 273,4 257,2 241,3 225,2 273,4 257,4 241,2 225,3 209,2 273,2 257,4 241,3
225,3 209,4 257,4 241,4 225,2 209,7 257,3 241,4 225,3 209,8 257,2 241,4 225,3 209,10 257,1 241,4 225,3
209,12 257,1 241,4 225,2 209,14 241,4 225,3 209,15 241,4 225,3 209,16 241,4 225,2 209,18 241,3 225,3
209,19 241,3 225,3 209,20 241,3 225,3 209,21 241,3 225,3 209,22 -241,1 -289,1 -257,1 -305,1 -257,1 -241,1
-289,1 -273,1 -241,1 -225,1 -273,1 -257,2 -241,1 -225,1 -257,2 -241,2 -225,1 -209,1 -241,4 -225,2 -209,1
-241,3 -225,3 -209,2 -225,6 -209,3 -289,1 -225,4 -209,5 -289,1 -273,1 -225,2 -209,3 337,1 321,1 305,1
289,1 -273,1 353,1 337,1 321,2 305,2 289,2 273,2 257,1 305,4 289,3 273,2 257,3 241,1 289,4 273,3 257,3
241,2 225,2 289,1 273,4 257,3 241,3 225,2 209,2 273,3 257,4 241,3 225,2 209,4 273,1 257,4 241,3 225,3
209,6 257,4 241,3 225,3 209,8 257,3 241,4 225,2 209,10 257,2 241,4 225,3 209,11 257,1 241,4 225,3 209,13
257,1 241,4 225,2 209,15 241,4 225,3 209,16 241,4 225,3 209,17 241,4 225,2 209,19 241,4 225,2 209,20
241,4 225,2 209,21 -257,1 -289,1 -257,1 -321,1 -273,1 -241,1 -289,1 -273,1 -257,1 -241,1 -273,2 -257,2
-225,1 -257,4 -241,1 -209,1 -241,5 -225,1 -209,1 -241,4 -225,2 -209,2 -241,3 -225,3 -209,3 -305,1 -225,5
-209,4 -289,1 -273,1 -225,3 -209,1 353,1 321,2 305,1 289,1 337,3 321,2 305,2 289,3 273,2 305,4 289,3
273,3 257,2 241,1 289,4 273,4 257,2 241,3 225,1 289,2 273,3 257,4 241,2 225,3 209,1 273,4 257,3 241,3
225,3 209,3 273,2 257,4 241,3 225,3 209,5 257,5 241,3 225,3 209,7 257,3 241,4 225,3 209,9 257,3 241,3
225,3 209,11 257,2 241,4 225,3 209,12 257,2 241,3 225,3 209,14 257,1 241,4 225,3 209,15 257,1 241,3 225,3
209,17 257,1 241,3 225,3 209,18 257,1 241,3 225,3 209,19 257,1 241,3 225,3 209,20 -257,1 -305,1 -273,1
-321,1 -273,1 -257,1 -289,1 -273,1 -257,1 -241,1 -273,2 -257,2 -225,1 -257,4 -241,1 -225,1 -257,3 -241,2
-225,1 -209,1 -241,5 -225,2 -209,1 -241,4 -225,3 -209,2 -305,1 -241,2 -225,3 -209,4 -289,1 -273,1 -225,4
337,1 321,2 305,2 337,3 321,2 305,3 289,2 273,2 305,5 289,3 273,2 257,3 305,1 289,4 273,3 257,3 241,2
225,1 289,2 273,4 257,3 241,3 225,3 273,4 257,4 241,3 225,2 209,3 273,3 257,3 241,4 225,2 209,5 273,1
257,4 241,4 225,2 209,7 257,4 241,4 225,2 209,9 257,3 241,4 225,3 209,10 257,3 241,3 225,3 209,12 257,2
241,4 225,3 209,13 257,2 241,3 225,3 209,15 257,2 241,3 225,3 209,16 257,2 241,3 225,2 209,18 257,1 241,4
225,2 209,19 257,1 241,4 225,2 209,20 -273,1 -305,1 -273,1 -321,1 -273,1 -257,1 -305,1 -289,1 -257,1
-241,1 -289,1 -273,2 -257,1 -225,1 -273,1 -257,3 -241,1 -225,1 -257,4 -241,2 -209,1 -257,2 -241,4 -225,1
-209,1 -241,5 -225,2 -209,2 -305,1 -241,3 -225,3 -209,3 -305,1 -289,1 -241,1 -225,2 353,1 337,1 321,2
305,2 337,3 321,3 305,2 289,2 273,2 321,1 305,4 289,3 273,3 257,2 305,2 289,4 273,3 257,3 241,2 289,3
273,4 257,3 241,3 225,2 273,5 257,4 241,3 225,2 209,2 273,3 257,4 241,3 225,3 209,4 273,2 257,4 241,3
225,3 209,6 257,5 241,3 225,3 209,8 257,4 241,4 225,2 209,10 257,3 241,4 225,3 209,11 257,3 241,3 225,3
209,13 257,2 241,4 225,3 209,14 257,2 241,4 225,2 209,16 257,2 241,3 225,3 209,17 257,2 241,3 225,3
209,18 -273,1 -305,1 -289,1 -337,1 -289,1 -257,1 -305,1 -289,1 -273,1 -257,1 -289,1 -273,2 -257,1 -241,1
-273,3 -257,2 -225,1 -257,5 -241,1 -225,1 -257,4 -241,2 -225,1 -209,1 -257,2 -241,4 -225,2 -209,1 -321,1
-241,4 -225,3 -209,1 353,1 -305,1 -289,1 -241,2 -225,1 353,1 337,1 321,2 305,2 337,3 321,3 305,2 289,3
273,1 321,2 305,4 289,3 273,2 257,2 305,2 289,4 273,3 257,3 241,2 289,4 273,3 257,4 241,2 225,2 289,1
273,5 257,3 241,3 225,3 209,1 273,4 257,4 241,3 225,3 209,3 273,3 257,4 241,3 225,3 209,5 273,1 257,5
241,3 225,3 209,7 257,5 241,3 225,3 209,9 257,4 241,4 225,2 209,11 257,4 241,3 225,3 209,12 257,3 241,4
225,2 209,14 257,3 241,3 225,3 209,15 257,3 241,3 225,3 209,16 257,3 241,3 225,2 209,18 -289,1 -321,1
-289,1 -337,1 -289,1 -273,1 -305,1 -289,1 -273,1 -257,1 -289,2 -273,2 -241,1 -273,4 -257,1 -225,1 -273,2
-257,3 -241,1 -225,1 -257,5 -241,2 -209,1 -257,4 -241,3 -225,1 -209,1 -321,1 -257,1 -241,4 -225,2 -209,1
353,1 -305,1 -289,1 -241,2 369,1 353,1 337,2 321,2 305,1 337,3 321,3 305,3 289,2 273,1 321,2 305,4 289,3
273,3 257,1 305,3 289,4 273,3 257,3 241,1 289,4 273,4 257,3 241,3 225,1 289,2 273,4 257,4 241,3 225,2
209,1 273,5 257,4 241,3 225,2 209,3 273,3 257,4 241,4 225,2 209,5 273,2 257,4 241,4 225,2 209,7 273,1
257,5 241,3 225,3 209,8 257,5 241,3 225,3 209,10 257,4 241,4 225,2 209,12 257,4 241,3 225,3 209,13 257,4
241,3 225,2 209,15 257,3 241,3 225,3 209,16 257,3 241,3 225,3 209,17 -289,1 -321,1 -289,1 -337,1 -289,1
-273,1 -321,1 -305,1 -273,1 -257,1 -289,3 -273,1 -241,1 -289,1 -273,3 -257,1 -241,1 -273,4 -257,1 -241,1
-225,1 -257,5 -241,2 -225,1 -257,4 -241,3 -225,1 -209,1 -321,1 -257,2 -241,4 -225,2 353,1 -321,1 -305,1
-241,1 385,1 369,1 353,1 337,2 321,2 305,1 337,4 321,3 305,2 289,3 321,3 305,4 289,3 273,2 257,1 305,4
289,3 273,4 257,2 241,1 289,5 273,4 257,3 241,3 289,3 273,4 257,4 241,2 225,3 289,1 273,5 257,3 241,3
225,3 209,2 273,4 257,4 241,3 225,3 209,4 273,3 257,4 241,3 225,3 209,6 273,2 257,4 241,4 225,2 209,8
273,1 257,5 241,3 225,2 209,10 273,1 257,4 241,3 225,3 209,11 257,5 241,3 225,2 209,13 257,4 241,3 225,3
209,14 257,4 241,3 225,3 209,15 257,4 241,3 225,2 209,17 -289,1 -337,1 -305,1 -353,1 -305,1 -289,1 -321,1
-305,1 -289,1 -273,1 -305,1 -289,2 -273,1 -257,1 -289,2 -273,3 -241,1 -273,4 -257,2 -225,1 -273,3 -257,3
-241,1 -225,1 -257,5 -241,3 -209,1 -337,1 -257,3 -241,4 369,1 353,1 -321,1 -305,1 -257,1 369,2 353,1
337,2 321,2 305,1 337,4 321,3 305,3 289,2 321,4 305,3 289,3 273,3 305,5 289,3 273,3 257,3 305,2 289,4
273,4 257,3 241,2 289,4 273,4 257,3 241,3 225,2 289,2 273,4 257,4 241,3 225,3 209,1 273,5 257,4 241,3
225,3 209,3 273,4 257,4 241,3 225,3 209,5 273,3 257,4 241,3 225,3 209,7 273,2 257,4 241,4 225,2 209,9
273,2 257,4 241,3 225,3 209,10 273,1 257,4 241,3 225,3 209,12 273,1 257,4 241,3 225,3 209,13 257,5 241,3
225,2 209,15 -305,1 -337,1 -305,1 -353,1 -305,1 -289,1 -321,1 -305,1 -289,1 -273,1 -305,2 -289,2 -257,1
-289,4 -273,1 -241,1 -289,1 -273,4 -257,1 -241,1 -273,4 -257,2 -241,1 -225,1 -273,2 -257,4 -241,2 -225,1
-337,1 -257,4 -241,3 369,1 353,1 -321,1 -305,1 385,1 369,2 353,1 337,3 321,2 337,5 321,3 305,2 289,2
321,4 305,4 289,3 273,2 305,5 289,4 273,3 257,2 305,3 289,4 273,3 257,3 241,2 289,5 273,4 257,3 241,3
225,1 289,3 273,4 257,4 241,3 225,2 209,1 289,1 273,5 257,4 241,3 225,2 209,3 273,5 257,4 241,3 225,3
209,4 273,4 257,4 241,3 225,3 209,6 273,3 257,4 241,3 225,3 209,8 273,2 257,4 241,4 225,2 209,10 273,2
257,4 241,3 225,3 209,11 273,1 257,5 241,3 225,2 209,13 273,1 257,4 241,3 225,3 209,14 -305,1 -353,1
-305,1 -369,1 -321,1 -289,1 -337,1 -321,1 -289,1 -273,1 -305,3 -289,1 -257,1 -305,1 -289,3 -273,1 -257,1
-289,3 -273,2 -257,1 -241,1 -273,5 -257,2 -241,1 -273,4 -257,3 -241,1 -225,1 -337,1 -273,1 -257,4 -241,2
369,1 353,1 401,1 385,2 369,2 353,2 337,2 321,2 353,1 337,4 321,3 305,3 289,1 321,5 305,4 289,3 273,1
321,2 305,4 289,4 273,3 257,1 305,4 289,4 273,3 257,4 305,1 289,5 273,4 257,3 241,3 289,4 273,4 257,4
241,3 225,2 289,2 273,5 257,3 241,4 225,2 209,2 289,1 273,5 257,3 241,3 225,3 209,4 273,5 257,4 241,3
225,2 209,6 273,4 257,4 241,3 225,3 209,7 273,3 257,4 241,3 225,3 209,9 273,3 257,4 241,3 225,3 209,10
273,2 257,4 241,3 225,3 209,12 273,2 257,4 241,3 225,3 209,13 -321,1 -369,1 -321,1 -369,1 -321,1 -305,1
-337,1 -321,1 -305,1 -289,1 -321,1 -305,2 -289,1 -273,1 -305,2 -289,2 -273,1 -257,1 -289,4 -273,2 -241,1
-289,2 -273,4 -257,1 -241,1 -273,5 -257,2 -241,1 -225,1 -353,1 -273,3 -257,3 385,1 369,1 353,1 385,3
369,2 353,2 337,2 321,2 353,2 337,4 321,3 305,3 337,2 321,4 305,3 289,3 273,1 321,3 305,4 289,3 273,4
305,5 289,4 273,3 257,3 305,2 289,5 273,3 257,4 241,2 289,5 273,4 257,3 241,3 225,2 289,3 273,5 257,3
241,3 225,3 209,1 289,2 273,5 257,3 241,3 225,3 209,3 289,1 273,5 257,3 241,3 225,3 209,5 273,5 257,4
241,3 225,2 209,7 273,4 257,4 241,3 225,3 209,8 273,4 257,3 241,3 225,3 209,10 273,3 257,4 241,3 225,3
209,11 273,3 257,4 241,3 225,2 209,13 -321,1 -369,1 -321,1 -369,1 -321,1 -305,1 -337,1 -321,1 -305,1
-289,1 -321,2 -305,2 -273,1 -305,3 -289,2 -257,1 -289,5 -273,1 -257,1 -289,4 -273,2 -257,1 -241,1 -289,2
-273,4 -257,2 -241,1 -353,1 -273,4 -257,2 385,1 369,1 353,1 385,3 369,2 353,3 337,2 321,1 353,3 337,4
321,3 305,2 337,2 321,5 305,3 289,3 321,4 305,4 289,3 273,3 305,5 289,4 273,4 257,2 305,3 289,5 273,3
257,4 241,1 289,6 273,4 257,4 241,2 225,1 289,4 273,5 257,3 241,3 225,2 209,1 289,3 273,4 257,4 241,3
225,2 209,3 289,2 273,4 257,4 241,3 225,3 209,4 289,1 273,5 257,3 241,4 225,2 209,6 273,5 257,4 241,3
225,2 209,8 273,4 257,4 241,3 225,3 209,9 273,4 257,4 241,3 225,2 209,11 273,4 257,3 241,3 225,3 209,12
-337,1 -369,1 -321,1 -385,1 -337,1 -305,1 -353,1 -337,1 -305,1 -289,1 -321,3 -305,1 -273,1 -321,1 -305,3
-289,1 -273,1 -305,2 -289,3 -273,1 -257,1 -289,5 -273,2 -241,1 -289,3 -273,4 -257,1 -241,1 -353,1 -289,1
-273,4 401,1 385,1 369,2 385,3 369,2 353,3 337,2 321,1 353,3 337,4 321,3 305,2 337,3 321,5 305,3 289,2
321,4 305,5 289,3 273,2 321,1 305,5 289,4 273,3 257,2 305,4 289,4 273,4 257,3 241,1 305,2 289,5 273,4
257,3 241,3 289,5 273,4 257,4 241,3 225,2 289,4 273,4 257,4 241,3 225,2 209,2 289,3 273,4 257,4 241,3
225,2 209,4 289,2 273,4 257,4 241,3 225,3 209,5 289,1 273,5 257,3 241,4 225,2 209,7 273,5 257,4 241,3
225,2 209,9 273,5 257,3 241,3 225,3 209,10 273,4 257,4 241,3 225,2 209,12 -337,1 -385,1 -337,1 -385,1
-337,1 -321,1 -353,1 -337,1 -321,1 -289,1 -337,1 -321,2 -305,1 -289,1 -321,2 -305,2 -289,1 -273,1 -305,4
-289,1 -273,1 -257,1 -305,1 -289,4 -273,2 -257,1 -289,4 -273,3 -257,1 -241,1 -369,1 -289,2 -273,3 401,1
385,1 369,2 385,3 369,3 353,2 337,3 353,4 337,4 321,3 305,1 337,4 321,4 305,3 289,2 321,5 305,4 289,4
273,1 321,2 305,5 289,4 273,4 305,5 289,4 273,4 257,3 305,3 289,5 273,3 257,4 241,2 305,1 289,5 273,4
257,4 241,2 225,2 289,5 273,4 257,4 241,2 225,3 209,1 289,4 273,4 257,4 241,3 225,2 209,3 289,3 273,4
257,4 241,3 225,2 209,5 289,2 273,5 257,3 241,3 225,3 209,6 289,1 273,5 257,3 241,4 225,2 209,8 289,1
273,5 257,3 241,3 225,2 209,10 273,5 257,4 241,3 225,2 209,11 -353,1 -385,1 -337,1 -385,1 -337,1 -321,1
-353,1 -337,1 -321,1 -305,1 -337,2 -321,1 -305,1 -289,1 -321,3 -305,2 -273,1 -305,4 -289,2 -273,1 -305,3
-289,3 -273,1 -257,1 -289,5 -273,2 -257,1 -241,1 -369,1 -289,3 -273,2 401,1 385,1 369,2 385,3 369,3 353,3
337,2 353,5 337,4 321,2 305,1 337,5 321,4 305,3 289,1 337,1 321,5 305,4 289,3 273,1 321,4 305,4 289,4
273,3 305,6 289,4 273,4 257,2 305,4 289,4 273,4 257,4 241,1 305,2 289,5 273,4 257,4 241,2 225,1 289,6
273,4 257,4 241,2 225,2 209,1 289,5 273,4 257,3 241,3 225,3 209,2 289,4 273,4 257,4 241,3 225,2 209,4
289,3 273,4 257,4 241,3 225,2 209,6 289,2 273,5 257,3 241,3 225,3 209,7 289,2 273,4 257,4 241,3 225,2
209,9 289,1 273,5 257,3 241,3 225,3 209,10 -353,1 -401,1 -337,1 -385,1 -353,1 -321,1 -353,2 -321,1 -305,1
-337,2 -321,2 -289,1 -321,4 -305,1 -289,1 -321,2 -305,3 -289,1 -273,1 -305,4 -289,2 -273,1 -257,1 -305,2
-289,4 -273,2 -257,1 -369,1 -289,4 417,1 401,1 385,2 369,1 385,4 369,3 353,2 337,2 369,1 353,5 337,3
321,3 337,6 321,4 305,3 337,2 321,5 305,4 289,3 321,5 305,4 289,4 273,2 321,2 305,5 289,4 273,4 257,1
305,5 289,4 273,4 257,3 241,1 305,3 289,5 273,4 257,3 241,3 305,2 289,5 273,4 257,3 241,3 225,2 289,6
273,4 257,3 241,3 225,2 209,2 289,5 273,4 257,4 241,2 225,3 209,3 289,4 273,4 257,4 241,3 225,2 209,5
289,3 273,5 257,3 241,3 225,2 209,7 289,3 273,4 257,3 241,3 225,3 209,8 289,2 273,5 257,3 241,3 225,2
209,10 -369,1 -401,1 -353,1 -401,1 -353,1 -337,1 -369,1 -353,1 -337,1 -305,1 -353,1 -337,2 -321,1 -305,1
-337,1 -321,3 -305,1 -289,1 -321,3 -305,2 -289,1 -273,1 -305,5 -289,2 -273,1 -305,4 -289,3 -273,1 -257,1
-369,1 -305,1 -289,2 433,1 417,1 401,1 385,2 369,1 385,4 369,3 353,3 337,1 369,2 353,5 337,3 321,2 353,2
337,5 321,4 305,2 337,4 321,4 305,4 289,2 321,6 305,4 289,3 273,2 321,3 305,5 289,4 273,3 257,1 305,6
289,4 273,4 257,3 305,4 289,5 273,4 257,3 241,2 305,3 289,5 273,4 257,3 241,2 225,2 305,2 289,5 273,4
257,3 241,3 225,2 209,1 289,6 273,4 257,3 241,3 225,2 209,3 289,5 273,4 257,4 241,2 225,3 209,4 289,4
273,4 257,4 241,3 225,2 209,6 289,4 273,4 257,3 241,3 225,2 209,8 289,3 273,4 257,4 241,3 225,2 209,9
-369,1 -401,1 -353,1 -401,1 -353,1 -337,1 -369,1 -353,1 -337,1 -321,1 -353,1 -337,2 -321,1 -305,1 -337,2
-321,2 -305,1 -289,1 -321,4 -305,2 -273,1 -321,2 -305,4 -289,1 -273,1 -305,5 -289,2 -273,1 -257,1 -385,1
-305,2 -289,1 433,1 417,1 401,2 385,1 369,1 385,5 369,3 353,3 369,3 353,4 337,4 321,1 353,3 337,5 321,3
305,2 337,5 321,4 305,4 289,1 337,1 321,6 305,4 289,4 321,4 305,5 289,4 273,3 321,2 305,5 289,4 273,4
257,2 305,5 289,5 273,4 257,3 241,1 305,4 289,5 273,3 257,4 241,2 225,1 305,3 289,5 273,3 257,4 241,2
225,3 305,2 289,5 273,4 257,3 241,3 225,2 209,2 305,1 289,5 273,4 257,3 241,3 225,2 209,4 289,5 273,4
257,4 241,2 225,3 209,5 289,4 273,5 257,3 241,3 225,2 209,7 289,4 273,4 257,4 241,2 225,3 209,8 -385,1
-417,1 -369,1 -401,1 -369,1 -337,1 -369,2 -337,1 -321,1 -353,2 -337,2 -305,1 -337,3 -321,2 -289,1 -337,1
-321,4 -305,1 -289,1 -321,4 -305,2 -289,1 -273,1 -321,1 -305,5 -289,2 -273,1 -385,1 -305,2 449,1 433,1
417,1 401,2 385,2 401,2 385,4 369,3 353,2 369,4 353,4 337,3 321,1 353,4 337,5 321,3 305,1 337,6 321,4
305,3 289,1 337,3 321,5 305,4 289,3 321,5 305,5 289,4 273,2 321,3 305,5 289,4 273,4 257,1 321,1 305,6
289,4 273,4 257,2 241,1 305,5 289,5 273,4 257,2 241,3 305,4 289,4 273,4 257,4 241,2 225,2 305,3 289,5
273,3 257,4 241,2 225,3 209,1 305,2 289,5 273,4 257,3 241,3 225,2 209,3 305,1 289,5 273,4 257,3 241,3
225,2 209,5 289,5 273,4 257,4 241,2 225,3 209,6 289,5 273,4 257,3 241,3 225,2 209,8 -385,1 -417,1 -369,1
-401,1 -369,1 -353,1 -385,1 -369,1 -353,1 -321,1 -369,1 -353,2 -337,1 -305,1 -353,1 -337,3 -321,1 -305,1
-337,2 -321,3 -305,1 -289,1 -321,4 -305,3 -273,1 -321,3 -305,3 -289,2 -273,1 -385,1 -305,2 433,2 417,1
401,2 385,2 401,3 385,3 369,3 353,2 369,5 353,4 337,3 353,5 337,5 321,3 353,1 337,6 321,4 305,3 337,4
321,5 305,3 289,3 337,1 321,5 305,5 289,4 273,1 321,4 305,5 289,4 273,4 321,2 305,6 289,4 273,3 257,3
305,6 289,4 273,4 257,3 241,2 305,5 289,4 273,4 257,3 241,3 225,1 305,4 289,4 273,5 257,2 241,3 225,2
209,1 305,3 289,5 273,3 257,4 241,2 225,3 209,2 305,2 289,5 273,4 257,3 241,3 225,2 209,4 305,2 289,4
273,4 257,3 241,3 225,2 209,6 305,1 289,5 273,4 257,3 241,3 225,2 209,7 -401,1 -433,1 -369,1 -417,1
-369,1 -353,1 -385,1 -369,1 -353,1 -337,1 -369,1 -353,2 -337,1 -321,1 -353,2 -337,2 -321,1 -305,1 -337,4
-321,1 -305,1 -289,1 -337,1 -321,4 -305,2 -289,1 -321,4 -305,3 -289,1 -273,1 -385,1 -321,1 449,1 433,2
417,2 401,2 385,1 401,3 385,4 369,3 353,1 385,1 369,5 353,4 337,2 369,1 353,6 337,3 321,3 353,3 337,5
321,4 305,2 337,5 321,5 305,3 289,2 337,2 321,6 305,4 289,4 321,6 305,4 289,4 273,3 321,4 305,5 289,4
273,3 257,2 321,2 305,5 289,4 273,4 257,3 241,1 305,6 289,4 273,4 257,3 241,2 225,1 305,5 289,4 273,4
257,3 241,3 225,2 305,4 289,5 273,4 257,2 241,3 225,2 209,2 305,3 289,5 273,4 257,3 241,2 225,3 209,3
305,3 289,4 273,4 257,3 241,3 225,2 209,5 305,2 289,5 273,3 257,4 241,2 225,3 209,6 -401,1 -433,1 -385,1
-417,1 -385,1 -353,1 -385,2 -353,1 -337,1 -369,2 -353,2 -321,1 -353,3 -337,2 -305,1 -337,4 -321,2 -305,1
-337,3 -321,3 -305,1 -289,1 -321,5 -305,2 -289,1 449,1 -401,1 -321,1 449,1 433,2 417,2 401,2 385,1 401,4
385,4 369,2 353,1 385,3 369,4 353,3 337,2 369,3 353,5 337,3 321,2 353,4 337,5 321,4 305,1 337,6 321,5
305,4 337,4 321,5 305,4 289,3 337,1 321,6 305,4 289,4 273,2 321,5 305,5 289,4 273,3 257,1 321,3 305,5
289,4 273,4 257,3 321,2 305,5 289,4 273,4 257,3 241,2 305,6 289,4 273,4 257,3 241,2 225,2 305,5 289,4
273,4 257,3 241,3 225,2 209,1 305,4 289,5 273,4 257,3 241,2 225,2 209,3 305,4 289,4 273,4 257,3 241,2
225,3 209,4 305,3 289,5 273,3 257,3 241,3 225,2 209,6 -417,1 -433,1 -385,1 -417,1 -385,1 -369,1 -401,1
-385,1 -369,1 -337,1 -369,3 -353,1 -321,1 -369,1 -353,3 -337,1 -321,1 -353,2 -337,3 -321,1 -305,1 -337,4
-321,2 -305,1 -289,1 -337,2 -321,4 -305,2 449,1 -401,1 465,1 449,1 433,2 417,2 401,2 385,1 401,5 385,3
369,3 385,4 369,4 353,3 337,1 369,4 353,5 337,3 321,1 353,5 337,5 321,3 305,1 353,2 337,5 321,5 305,3
337,5 321,5 305,4 289,2 337,3 321,5 305,4 289,4 273,1 321,6 305,5 289,4 273,3 321,5 305,4 289,5 273,3
257,2 321,3 305,5 289,4 273,4 257,2 241,2 321,2 305,5 289,4 273,4 257,3 241,2 225,1 321,1 305,5 289,4
273,4 257,3 241,2 225,3 305,5 289,5 273,3 257,3 241,3 225,2 209,2 305,5 289,4 273,4 257,3 241,2 225,2
209,4 -417,1 -449,1 -385,1 -433,1 -401,1 -369,1 -401,1 -385,1 -369,1 -353,1 -385,1 -369,2 -353,1 -337,1
-369,2 -353,2 -337,1 -321,1 -353,3 -337,2 -321,1 -305,1 -337,5 -321,2 -305,1 -337,4 -321,3 -305,1 449,1
465,1 449,2 433,3 417,2 401,2 417,2 401,4 385,3 369,2 385,5 369,4 353,3 369,5 353,4 337,4 353,7 337,4
321,3 353,3 337,5 321,4 305,3 337,6 321,5 305,4 289,1 337,4 321,5 305,4 289,4 337,2 321,5 305,4 289,5
273,2 321,6 305,4 289,4 273,3 257,2 321,4 305,5 289,4 273,4 257,2 241,1 321,3 305,5 289,4 273,4 257,2
241,3 321,2 305,5 289,4 273,4 257,3 241,2 225,2 321,1 305,5 289,5 273,3 257,3 241,2 225,3 209,1 305,6
289,4 273,3 257,3 241,3 225,2 209,3 -433,1 -449,1 -401,1 -433,1 -401,1 -369,1 -401,2 -369,1 -353,1 -385,2
-369,1 -353,1 -337,1 -369,3 -353,1 -337,1 -321,1 -353,4 -337,2 -321,1 -353,2 -337,4 -321,1 -305,1 -337,4
-321,3 -305,1 449,1 465,1 449,3 433,2 417,2 401,2 417,3 401,4 385,3 369,1 385,6 369,4 353,2 369,6 353,4
337,3 369,2 353,6 337,4 321,2 353,5 337,4 321,4 305,2 353,2 337,5 321,5 305,4 337,5 321,5 305,4 289,3
337,3 321,5 305,5 289,3 273,2 337,1 321,6 305,4 289,4 273,3 257,1 321,5 305,5 289,4 273,3 257,3 321,4
305,5 289,4 273,4 257,2 241,2 321,3 305,5 289,4 273,4 257,2 241,3 225,1 321,2 305,5 289,4 273,4 257,3
241,2 225,2 209,1 -433,1 -465,1 -401,1 -433,1 -401,1 -385,1 -417,1 -401,1 -385,1 -353,1 -385,3 -369,1
-337,1 -385,1 -369,2 -353,2 -337,1 -369,2 -353,3 -337,1 -321,1 -353,3 -337,3 -321,1 -305,1 -353,1 -337,4
-321,2 465,1 449,1 465,1 449,3 433,2 417,3 401,1 417,4 401,3 385,3 369,1 401,2 385,5 369,3 353,2 385,2
369,5 353,4 337,2 369,4 353,5 337,4 321,1 353,6 337,5 321,4 353,3 337,5 321,5 305,3 337,6 321,5 305,4
289,2 337,4 321,5 305,5 289,3 273,1 337,3 321,5 305,4 289,4 273,3 337,1 321,6 305,4 289,4 273,3 257,2
321,5 305,5 289,4 273,3 257,3 241,1 321,4 305,5 289,4 273,3 257,3 241,2 225,1 321,3 305,5 289,5 273,3
257,2 241,3 225,2 -433,1 -465,1 -401,1 -449,1 -417,1 -385,1 -417,1 -401,1 -385,1 -369,1 -401,1 -385,2
-369,1 -353,1 -385,1 -369,3 -353,1 -337,1 -369,3 -353,2 -337,1 -321,1 -353,4 -337,3 -321,1 -353,3 -337,3
-321,1 465,1 449,1 465,2 449,2 433,3 417,2 401,1 417,5 401,3 385,3 401,4 385,4 369,3 353,1 385,4 369,5
353,3 337,1 369,5 353,5 337,4 369,1 353,6 337,5 321,3 353,5 337,5 321,4 305,2 353,2 337,6 321,4 305,4
289,1 337,6 321,4 305,5 289,3 337,4 321,5 305,5 289,3 273,2 337,2 321,6 305,4 289,4 273,3 257,1 337,1
321,5 305,5 289,4 273,3 257,3 321,5 305,5 289,4 273,3 257,3 241,2 -449,1 -465,1 -417,1 -449,1 -417,1
-385,1 -417,1 -401,1 -385,1 -369,1 -401,2 -385,1 -369,1 -353,1 -385,3 -369,1 -353,1 -337,1 -369,4 -353,2
-321,1 -369,2 -353,3 -337,2 -321,1 -353,4 -337,3 465,1 449,1 465,2 449,3 433,2 417,9 401,3 385,2 401,5
385,4 369,3 385,5 369,4 353,4 369,6 353,5 337,3 369,3 353,5 337,4 321,3 353,6 337,5 321,4 305,1 353,3
337,6 321,4 305,4 353,1 337,6 321,4 305,5 289,2 337,5 321,5 305,4 289,4 273,1 337,4 321,5 305,4 289,4
273,3 337,2 321,6 305,4 289,4 273,3 257,2 337,1 321,6 305,4 289,4 273,3 257,3 241,1 -465,1 -481,1 -417,1
-449,1 -417,1 -401,1 -433,1 -417,1 -401,1 -369,1 -401,3 -385,1 -353,1 -385,3 -369,2 -337,1 -385,1 -369,3
-353,2 -337,1 -369,3 -353,3 -337,1 -321,1 -369,1 -353,4 -337,2 465,5 449,3 433,2 417,2 433,2 417,5 401,3
385,1 401,6 385,4 369,2 385,6 369,4 353,3 385,2 369,6 353,4 337,2 369,5 353,4 337,4 321,2 369,1 353,6
337,5 321,4 353,5 337,5 321,4 305,3 353,3 337,5 321,4 305,5 289,1 337,6 321,5 305,4 289,4 337,5 321,5
305,4 289,4 273,2 337,4 321,5 305,4 289,4 273,3 257,1 -465,1 -481,1 -417,1 -465,1 -433,1 -401,1 -433,1
-417,1 -401,1 -385,1 -417,1 -401,2 -385,1 -369,1 -401,1 -385,3 -369,1 -353,1 -385,3 -369,2 -353,1 -337,1
-369,4 -353,2 -337,1 -321,1 -369,3 -353,3 -337,1 481,1 465,4 449,3 433,3 417,1 433,4 417,3 401,4 417,2
401,5 385,4 369,1 401,2 385,6 369,3 353,2 385,4 369,5 353,4 337,1 369,6 353,5 337,4 369,3 353,5 337,5
321,3 353,6 337,5 321,4 305,2 353,4 337,5 321,5 305,3 289,1 353,2 337,6 321,4 305,4 289,3 337,6 321,5
305,4 289,3 273,2 337,5 321,5 305,4 289,4 273,2 257,1 -481,2 -433,1 -465,1 -433,1 -401,1 -433,1 -417,1
-401,1 -385,1 -417,2 -401,1 -385,1 -369,1 -401,2 -385,2 -369,1 -353,1 -385,3 -369,2 -353,1 -337,1 -385,1
-369,4 -353,2 -337,1 -369,4 -353,3 481,1 465,5 449,3 433,2 417,1 433,5 417,3 401,3 417,4 401,4 385,4
401,4 385,5 369,3 353,1 385,5 369,5 353,4 385,1 369,6 353,5 337,3 369,4 353,6 337,4 321,2 369,2 353,5
337,5 321,4 305,1 353,5 337,5 321,5 305,3 353,3 337,6 321,4 305,4 289,2 353,2 337,5 321,5 305,4 289,3
273,1 337,6 321,5 305,4 289,3 273,3 -481,2 -433,1 -465,1 -433,1 -417,1 -433,2 -417,1 -385,1 -417,2 -401,2
-369,1 -401,3 -385,2 -353,1 -401,1 -385,3 -369,2 -353,1 -385,3 -369,3 -353,1 -337,1 -369,4 -353,3 481,1
465,1 481,1 465,3 449,3 433,8 417,4 401,2 417,5 401,4 385,3 401,5 385,5 369,3 385,7 369,4 353,3 385,3
369,5 353,5 337,2 369,6 353,5 337,4 321,1 369,3 353,6 337,4 321,4 353,7 337,4 321,5 305,2 353,5 337,5
321,4 305,4 289,1 353,3 337,5 321,5 305,4 289,3 -481,2 -433,1 -465,1 -433,1 -417,1 -449,1 -433,1 -417,1
-401,1 -433,1 -417,2 -401,1 -385,1 -417,1 -401,3 -385,1 -369,1 -401,2 -385,3 -369,1 -353,1 -385,3 -369,3
-353,1 -337,1 -385,2 -369,3 -353,2 481,1 465,1 481,1 465,4 449,3 433,2 449,2 433,4 417,4 401,1 417,6
401,4 385,2 401,6 385,4 369,3 401,2 385,6 369,4 353,2 385,4 369,5 353,4 337,2 369,7 353,5 337,4 369,4
353,6 337,4 321,3 369,2 353,6 337,4 321,5 305,1 353,6 337,5 321,4 305,4 353,4 337,5 321,5 305,4 289,2
-481,2 -449,1 -465,1 -449,1 -417,1 -449,1 -433,1 -417,1 -401,1 -433,1 -417,2 -401,1 -385,1 -417,2 -401,2
-385,1 -369,1 -401,3 -385,2 -369,1 -353,1 -385,4 -369,2 -353,2 -385,3 -369,3 -353,1 481,1 465,1 481,2
465,3 449,3 433,2 449,3 433,4 417,3 401,1 433,1 417,6 401,3 385,2 417,2 401,5 385,4 369,2 401,3 385,6
369,4 353,1 385,6 369,4 353,5 385,2 369,6 353,4 337,4 369,6 353,5 337,4 321,2 369,3 353,6 337,5 321,3
305,1 369,1 353,6 337,5 321,4 305,3 353,6 337,4 321,5 305,4 289,1 -481,2 -449,1 -481,1 -449,1 -417,1
-449,1 -433,1 -417,1 -401,1 -433,2 -417,1 -401,1 -385,1 -417,3 -401,1 -385,1 -369,1 -401,3 -385,3 -353,1
-401,2 -385,3 -369,2 -353,1 -385,4 -369,3 481,4 465,4 449,3 433,1 449,4 433,4 417,3 433,2 417,6 401,3
385,1 417,3 401,5 385,4 369,1 401,5 385,5 369,3 353,1 385,7 369,4 353,4 385,4 369,5 353,4 337,3 369,7
353,5 337,4 321,1 369,5 353,5 337,4 321,4 369,2 353,6 337,5 321,4 305,2 -481,2 -449,1 -481,1 -449,1
-433,1 -449,2 -433,1 -401,1 -433,2 -417,2 -385,1 -417,3 -401,2 -369,1 -401,4 -385,2 -369,1 -401,3 -385,3
-369,1 -353,1 -385,4 -369,3 481,4 465,4 449,3 433,1 449,4 433,4 417,3 433,4 417,4 401,4 417,4 401,5 385,4
401,6 385,4 369,4 401,2 385,6 369,4 353,3 385,5 369,5 353,4 337,2 385,2 369,6 353,4 337,5 369,6 353,5
337,4 321,3 369,4 353,5 337,5 321,4 305,1 -481,2 -449,1 -481,1 -449,1 -433,1 -449,2 -433,1 -417,1 -433,3
-417,1 -401,1 -417,3 -401,2 -385,1 -417,2 -401,3 -385,1 -369,1 -401,3 -385,3 -369,1 -353,1 -401,1 -385,4
-369,2 481,5 465,3 449,9 433,4 417,2 433,4 417,5 401,3 417,5 401,5 385,3 401,7 385,4 369,3 401,3 385,6
369,4 353,2 385,6 369,5 353,4 337,1 385,3 369,6 353,5 337,3 369,7 353,5 337,4 321,2 369,5 353,5 337,5
321,4 1,448 65,1054 81,1 65,1 81,1 65,1 81,1 65,1 81,1 177,1 65,543 81,1 65,2 81,1 65,2 97,1 65,2 97,1
65,2 113,1 65,1 113,1 65,1 113,1 65,1 113,1 65,1 177,1 65,549 81,1 65,4 81,1 65,4 97,1 65,3 113,1 65,3
113,1 65,3 129,1 65,3 129,1 65,3 145,1 65,2 145,1 65,2 145,1 65,2 161,1 81,1 65,1 161,1 81,1 65,1 161,1
81,1 65,1 161,1 81,1 65,553 81,1 65,5 97,1 65,4 97,1 65,4 113,1 65,4 113,1 65,4 129,1 65,3 129,1 81,1
65,2 145,1 81,1 65,2 145,1 81,1 65,2 145,1 81,1 65,2 161,1 97,1 65,1 161,1 97,1 65,1 161,1 97,1 65,1
161,1 97,1 65,1 161,1 97,1 65,558 81,1 65,6 81,1 65,5 97,1 65,5 113,1 65,5 113,1 65,5 113,1 65,4 129,1
81,1 65,3 129,1 81,1 65,3 145,1 97,1 65,3 145,1 97,1 65,2 145,1 97,1 65,2 161,1 97,1 65,2 161,1 97,1 65,2
161,1 113,1 65,2 161,1 113,1 65,2 161,1 113,1 65,1 161,1 113,1 65,550 81,1 65,7 81,1 65,7 97,1 65,6 97,1
65,6 113,1 65,6 113,1 81,1 65,4 129,1 81,1 65,4 129,1 81,1 65,4 129,1 97,1 65,4 145,1 97,1 65,3 145,1
97,1 65,3 145,1 113,1 65,3 161,1 113,1 65,3 161,1 113,1 65,2 161,1 113,1 65,2 161,1 113,1 65,2 161,1
113,1 65,2 161,1 113,1 65,2 161,1 113,1 65,554 81,1 65,8 81,1 65,7 97,1 65,7 97,1 65,7 113,1 81,1 65,5
113,1 81,1 65,5 129,1 81,1 65,5 129,1 97,1 65,5 129,1 97,1 65,4 145,1 97,1 65,4 145,1 113,1 65,4 145,1
113,1 81,1 65,3 145,1 113,1 81,1 65,2 161,1 113,1 81,1 65,2 161,1 113,1 81,1 65,2 161,1 113,1 81,1 65,2
161,1 129,1 81,1 65,2 161,1 129,1 81,1 65,1 161,1 129,1 81,1 65,542 81,1 65,9 81,1 65,9 81,1 65,8 97,1
65,8 97,1 65,8 113,1 81,1 65,6 113,1 81,1 65,6 129,1 97,1 65,6 129,1 97,1 65,5 129,1 97,1 65,5 129,1 97,1
81,1 65,4 145,1 113,1 81,1 65,3 145,1 113,1 81,1 65,3 145,1 113,1 81,1 65,3 161,1 113,1 81,1 65,3 161,1
129,1 81,1 65,3 161,1 129,1 97,1 65,2 161,1 129,1 97,1 65,2 161,1 129,1 97,1 65,2 177,1 129,1 97,1 65,2
161,1 129,1 97,1 65,540 81,1 65,10 81,1 65,10 97,1 65,9 97,1 65,9 97,1 81,1 65,7 113,1 81,1 65,7 113,1
81,1 65,7 113,1 97,1 65,6 129,1 97,1 81,1 65,5 129,1 97,1 81,1 65,5 129,1 113,1 81,1 65,4 145,1 113,1
81,1 65,4 145,1 113,1 81,1 65,4 145,1 113,1 97,1 65,4 161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,3 161,1
129,1 97,1 65,3 161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,2 177,1 129,1 97,1 65,526
81,1 65,12 81,1 65,11 81,1 65,11 97,1 65,10 97,1 81,1 65,9 97,1 81,1 65,8 113,1 81,1 65,8 113,1 97,1 65,8
113,1 97,1 81,1 65,6 129,1 97,1 81,1 65,6 129,1 97,1 81,1 65,5 129,1 113,1 81,1 65,5 145,1 113,1 81,1
65,5 145,1 113,1 97,1 65,5 145,1 113,1 97,1 65,4 145,1 129,1 97,1 65,4 161,1 129,1 97,1 65,4 161,1 129,1
97,1 65,4 161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,517 81,1
65,13 81,1 65,12 81,1 65,12 97,1 65,11 97,1 81,1 65,10 97,1 81,1 65,9 113,1 81,1 65,9 113,1 97,1 81,1
65,7 113,1 97,1 81,1 65,7 129,1 97,1 81,1 65,7 129,1 113,1 81,1 65,6 129,1 113,1 97,1 65,6 145,1 113,1
97,1 65,6 145,1 113,1 97,1 65,5 145,1 113,1 97,1 65,5 145,1 129,1 97,1 65,5 161,1 129,1 97,1 81,1 65,3
161,1 129,1 113,1 81,1 65,3 161,1 129,1 113,1 81,1 65,3 161,1 129,1 113,1 81,1 65,3 161,1 129,1 113,1
81,1 65,3 161,1 129,1 113,1 81,1 65,492 81,1 65,15 81,1 65,14 81,1 65,14 97,1 65,13 97,1 81,1 65,11 97,1
81,1 65,11 97,1 81,1 65,10 113,1 97,1 81,1 65,9 113,1 97,1 81,1 65,8 113,1 97,1 81,1 65,8 129,1 97,1 81,1
65,7 129,1 113,1 97,1 65,7 129,1 113,1 97,1 65,7 145,1 113,1 97,1 65,6 145,1 113,1 97,1 81,1 65,5 145,1
129,1 97,1 81,1 65,5 145,1 129,1 113,1 81,1 65,4 161,1 129,1 113,1 81,1 65,4 161,1 129,1 113,1 81,1 65,4
161,1 129,1 113,1 81,1 65,4 161,1 129,1 113,1 81,1 65,3 177,1 145,1 113,1 81,1 65,3 177,1 145,1 113,1
81,1 65,460 81,1 65,17 81,1 65,17 81,1 65,16 81,1 65,15 97,1 81,1 65,13 97,1 81,1 65,13 97,1 81,1 65,12
113,1 81,2 65,10 113,1 97,1 81,1 65,10 113,1 97,1 81,1 65,9 113,1 97,1 81,1 65,9 129,1 97,1 81,1 65,8
129,1 113,1 97,1 65,8 129,1 113,1 97,1 81,1 65,7 129,1 113,1 97,1 81,1 65,6 145,1 113,1 97,1 81,1 65,6
145,1 129,1 113,1 81,1 65,6 145,1 129,1 113,1 81,1 65,5 145,1 129,1 113,1 81,1 65,5 161,1 129,1 113,1
81,1 65,5 161,1 129,1 113,1 97,1 65,4 161,1 129,1 113,1 97,1 65,4 177,1 145,1 113,1 97,1 65,4 177,1 145,1
113,1 97,1 65,446 81,1 65,19 81,1 65,18 81,1 65,17 81,2 65,15 97,1 81,1 65,15 97,1 81,1 65,14 97,1 81,2
65,12 113,1 97,1 81,1 65,11 113,1 97,1 81,1 65,11 113,1 97,1 81,1 65,10 113,1 97,1 81,1 65,10 129,1 113,1
97,1 65,9 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,7 145,1 113,1
97,1 81,1 65,7 145,1 129,1 113,1 81,1 65,6 145,1 129,1 113,1 81,1 65,6 161,1 129,1 113,1 97,1 65,6 161,1
129,1 113,1 97,1 65,5 161,1 129,1 113,1 97,1 65,5 161,1 145,1 113,1 97,1 65,5 177,1 145,1 113,1 97,1 81,1
65,4 177,1 145,1 129,1 97,1 81,1 65,446 81,1 65,19 81,1 65,18 81,1 65,17 81,2 65,16 97,1 81,1 65,15 97,1
81,1 65,14 97,1 81,2 65,12 97,1 81,2 65,12 113,1 97,1 81,1 65,11 113,1 97,1 81,1 65,11 113,1 97,1 81,1
65,10 113,1 97,2 65,10 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,7
129,1 113,1 97,1 81,1 65,7 145,1 113,2 81,1 65,7 145,1 129,1 113,1 81,1 65,6 145,1 129,1 113,1 97,1 65,6
145,1 129,1 113,1 97,1 65,6 145,1 129,1 113,1 97,1 65,5 161,1 129,1 113,1 97,1 65,5 161,1 129,1 113,1
97,1 81,1 65,449 81,1 65,19 81,1 65,18 81,1 65,18 81,2 65,16 97,1 81,1 65,15 97,1 81,1 65,14 97,1 81,2
65,13 97,1 81,2 65,12 113,1 97,1 81,1 65,11 113,1 97,1 81,1 65,11 113,1 97,1 81,1 65,10 113,1 97,2 65,10
129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,7 129,1 113,1 97,1 81,1
65,7 129,1 113,1 97,1 81,1 65,7 145,1 113,2 81,1 65,6 145,1 129,1 113,1 81,1 65,6 145,1 129,1 113,1 97,1
65,6 145,1 129,1 113,1 97,1 65,6 145,1 129,1 113,1 97,1 65,450 81,1 65,20 81,1 65,19 81,1 65,18 81,2
65,16 97,1 81,1 65,15 97,1 81,1 65,14 97,1 81,2 65,13 97,1 81,2 65,12 97,2 81,1 65,12 113,1 97,1 81,1
65,11 113,1 97,1 81,1 65,10 113,1 97,1 81,1 65,10 113,1 97,2 81,1 65,9 129,1 113,1 97,1 81,1 65,8 129,1
113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,7 129,1 113,1 97,1 81,1 65,7 129,1 113,1 97,1 81,1 65,7
145,1 113,2 81,1 65,6 145,1 129,1 113,1 97,1 65,6 145,1 129,1 113,1 97,1 65,452 81,1 65,20 81,1 65,19
81,1 65,18 81,2 65,16 97,1 81,1 65,15 97,1 81,1 65,15 97,1 81,2 65,13 97,1 81,2 65,12 97,2 81,1 65,12
113,1 97,1 81,1 65,11 113,1 97,1 81,1 65,11 113,1 97,1 81,1 65,10 113,1 97,2 81,1 65,9 113,2 97,1 81,1
65,8 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,7 129,1 113,1 97,1 81,1 65,7 129,1 113,1 97,1
81,1 65,7 129,1 113,1 97,1 81,1 65,6 129,1 113,2 81,1 65,6 81,1 65,424 81,1 65,21 81,1 65,20 81,1 65,19
81,1 65,18 81,2 65,16 97,1 81,1 65,16 97,1 81,1 65,15 97,1 81,2 65,13 97,1 81,2 65,13 97,2 81,1 65,12
113,1 97,1 81,1 65,11 113,1 97,1 81,1 65,11 113,1 97,1 81,1 65,10 113,1 97,2 81,1 65,9 113,1 97,2 81,1
65,8 113,2 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,7 129,1 113,1 97,1 81,1
65,7 129,1 113,1 97,1 81,1 65,7 81,1 65,425 81,1 65,22 81,1 65,20 81,1 65,19 81,1 65,19 81,2 65,17 97,1
81,1 65,16 97,1 81,2 65,14 97,1 81,2 65,13 97,1 81,2 65,13 97,2 81,1 65,12 97,2 81,1 65,12 113,1 97,1
81,1 65,11 113,1 97,1 81,2 65,10 113,1 97,2 81,1 65,9 113,1 97,2 81,1 65,9 113,2 97,1 81,1 65,8 129,1
113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,7 81,1 65,4 81,1 65,421 81,1
65,22 81,1 65,21 81,1 65,20 81,2 65,18 81,2 65,17 97,1 81,1 65,16 97,1 81,2 65,14 97,1 81,2 65,14 97,1
81,2 65,13 97,2 81,1 65,12 97,2 81,1 65,12 113,1 97,1 81,1 65,11 113,1 97,1 81,2 65,10 113,1 97,2 81,1
65,9 113,1 97,2 81,1 65,9 113,2 97,1 81,1 65,9 113,2 97,1 81,1 65,8 129,1 113,1 97,1 81,1 65,8 81,1 65,4
81,1 65,422 81,1 65,22 81,1 65,21 81,1 65,20 81,2 65,18 81,2 65,17 97,1 81,1 65,16 97,1 81,2 65,15 97,1
81,2 65,14 97,1 81,2 65,13 97,2 81,1 65,13 97,2 81,1 65,12 113,1 97,1 81,1 65,12 113,1 97,1 81,2 65,10
113,1 97,2 81,1 65,10 113,1 97,2 81,1 65,9 113,1 97,2 81,1 65,9 113,2 97,1 81,1 65,8 81,1 65,4 81,1
65,398 81,1 65,24 81,1 65,22 81,1 65,21 81,1 65,20 81,2 65,18 81,2 65,18 97,1 81,1 65,17 97,1 81,2 65,15
97,1 81,2 65,14 97,1 81,2 65,14 97,2 81,1 65,13 97,2 81,1 65,12 113,1 97,1 81,2 65,11 113,1 97,1 81,2
65,10 113,1 97,2 81,1 65,10 113,1 97,2 81,1 65,9 113,1 97,2 81,1 65,9 81,1 65,4 81,1 65,398 81,1 65,24
81,1 65,23 81,1 65,22 81,1 65,21 81,2 65,19 81,2 65,18 97,1 81,2 65,16 97,1 81,2 65,15 97,1 81,2 65,15
97,1 81,2 65,14 97,2 81,1 65,13 97,2 81,1 65,13 97,2 81,2 65,11 113,1 97,1 81,2 65,11 113,1 97,2 81,1
65,10 113,1 97,2 81,1 65,10 81,1 65,1 81,1 65,2 81,1 65,398 81,1 65,24 81,1 65,23 81,1 65,22 81,2 65,20
81,2 65,19 81,2 65,18 97,1 81,2 65,16 97,1 81,2 65,15 97,1 81,2 65,15 97,1 81,2 65,14 97,2 81,1 65,13
97,2 81,2 65,12 97,2 81,2 65,11 113,1 97,1 81,2 65,11 113,1 97,2 81,1 65,10 81,3 65,2 81,1 65,399 81,1
65,25 81,1 65,23 81,1 65,22 81,2 65,20 81,2 65,19 81,2 65,18 97,1 81,2 65,17 97,1 81,2 65,16 97,1 81,2
65,15 97,1 81,2 65,14 97,2 81,1 65,14 97,2 81,2 65,12 97,2 81,2 65,12 113,1 97,1 81,2 65,11 97,1 81,2
65,2 81,1 65,2 81,1 65,369 81,1 65,26 81,1 65,25 81,1 65,24 81,1 65,23 81,2 65,21 81,2 65,20 81,3 65,18
97,1 81,2 65,17 97,1 81,2 65,16 97,1 81,2 65,15 97,1 81,2 65,15 97,2 81,1 65,14 97,2 81,2 65,12 97,2 81,2
65,12 97,1 81,3 65,1 81,1 65,2 81,1 65,342 81,1 65,26 81,1 65,27 81,1 65,25 81,1 65,24 81,2 65,22 81,2
65,21 81,3 65,19 81,3 65,18 97,1 81,2 65,17 97,1 81,2 65,16 97,1 81,2 65,16 97,1 81,2 65,15 97,2 81,2
65,13 97,2 81,2 65,13 97,1 81,5 65,2 81,2 65,341 81,1 65,26 81,1 65,27 81,1 65,26 81,2 65,23 81,2 65,22
81,2 65,21 81,3 65,19 81,3 65,18 97,1 81,2 65,17 97,1 81,2 65,17 97,1 81,2 65,16 97,1 81,3 65,14 97,2
81,2 65,14 97,1 81,5 65,2 81,2 65,2 81,1 65,312 81,1 65,25 81,1 65,26 81,1 65,27 81,1 65,26 81,2 65,24
81,2 65,23 81,3 65,21 81,3 65,20 81,3 65,19 97,1 81,2 65,18 97,1 81,2 65,17 97,1 81,2 65,16 97,2 81,2
65,15 97,1 81,6 65,1 81,2 65,2 81,1 65,287 81,1 65,24 81,1 65,25 81,1 65,26 81,1 65,27 81,2 65,25 81,2
65,24 81,3 65,22 81,3 65,21 81,3 65,20 97,1 81,2 65,19 97,1 81,2 65,18 97,1 81,2 65,17 97,1 81,3 65,16
97,1 81,4 97,1 81,4 65,2 81,1 65,287 81,1 65,24 81,1 65,25 81,1 65,26 81,1 65,27 81,2 65,26 81,2 65,24
81,3 65,22 81,3 65,21 81,3 65,20 97,1 81,2 65,19 97,1 81,2 65,18 97,1 81,3 65,17 97,1 81,4 97,1 81,5 65,1
81,2 65,3 81,1 65,258 81,1 65,23 81,1 65,24 81,1 65,25 81,1 65,26 81,2 65,26 81,2 65,26 81,3 65,24 81,3
65,23 81,3 65,22 81,3 65,21 97,1 81,2 65,20 97,1 81,2 65,19 97,3 81,2 97,1 81,8 65,3 81,1 65,235 81,1
65,22 81,1 65,23 81,1 65,24 81,1 65,25 81,2 65,25 81,2 65,26 81,3 65,25 81,3 65,24 81,3 65,23 81,3 65,22
97,1 81,2 65,21 97,1 81,2 65,20 97,1 81,3 65,18 113,1 97,2 81,2 97,1 81,10 65,1 81,2 65,4 81,1 65,229
81,1 65,22 81,1 65,23 81,1 65,24 81,1 65,25 81,2 65,25 81,3 65,25 81,3 65,26 81,3 65,25 81,3 65,23 81,3
65,22 97,1 81,2 65,21 97,1 81,3 65,19 113,1 97,2 81,2 97,1 81,13 65,2 81,1 65,1 81,1 65,6 81,1 65,179
81,1 65,20 81,1 65,21 81,1 65,22 81,1 65,23 81,2 65,23 81,2 65,24 81,3 65,24 81,3 65,25 81,3 65,26 81,3
65,25 81,3 65,24 81,3 65,23 97,1 81,3 65,21 113,1 97,3 81,1 97,1 81,2 97,1 81,11 65,1 81,4 65,3 81,1 65,1
81,1 65,159 81,1 65,19 81,1 65,20 81,1 65,21 81,1 65,22 81,2 65,22 81,2 65,23 81,3 65,23 81,3 65,24 81,3
65,25 81,3 65,26 81,3 65,25 81,3 65,24 97,1 81,3 65,22 113,1 97,5 81,2 97,1 81,11 65,1 81,4 65,3 81,1
65,1 81,2 65,4 81,1 65,1 81,1 65,114 81,1 65,17 81,1 65,18 81,1 65,19 81,1 65,20 81,1 65,21 81,2 65,21
81,2 65,22 81,3 65,22 81,3 65,23 81,3 65,24 81,3 65,25 81,3 65,26 81,3 65,26 81,4 65,24 113,1 97,5 81,2
97,2 81,16 65,2 81,4 65,4 81,3 65,6 81,1 65,1 81,1 65,7 81,1 65,1 81,1 65,47 81,1 65,14 81,1 65,15 81,1
65,16 81,1 65,17 81,1 65,18 81,1 65,19 81,1 65,20 81,2 65,20 81,3 65,20 81,3 65,21 81,3 65,22 81,3 65,23
81,3 65,24 81,3 65,25 81,3 65,26 81,4 65,25 97,1 81,3 65,24 113,1 97,5 81,2 97,2 81,2 97,1 81,13 65,2
81,4 65,4 81,4 65,5 81,3 65,7 81,1 65,1 81,1 65,8 81,1 65,1 81,1 65,9 81,1 65,12 81,1 65,13 81,1 65,14
81,1 65,15 81,1 65,16 81,1 65,17 81,1 65,18 81,2 65,18 81,3 65,18 81,3 65,19 81,3 65,20 81,3 65,21 81,3
65,22 81,3 65,23 81,3 65,24 81,4 65,24 81,4 65,25 81,4 65,26 113,1 97,9 81,2 97,1 81,13 65,2 81,5 65,3
81,4 65,5 81,4 65,6 81,3 65,8 81,3 65,9 81,1 65,1 81,1 65,10 81,1 65,1 81,1 65,11 81,1 65,1 81,1 65,12
81,1 65,1 81,1 65,13 81,1 65,1 81,1 65,14 81,3 65,15 81,3 65,16 81,3 65,17 81,3 65,18 81,3 65,19 81,3
65,20 81,3 65,21 81,3 65,22 81,3 65,23 81,4 65,23 81,4 65,24 81,4 65,25 113,1 97,9 81,2 97,1 81,14 65,1
81,5 65,3 81,5 65,4 81,4 65,6 81,4 65,7 81,3 65,9 81,3 65,10 81,3 65,11 81,3 65,12 81,3 65,13 81,3 65,14
81,3 65,15 81,3 65,16 81,3 65,17 81,3 65,18 81,3 65,19 81,3 65,20 81,3 65,21 81,4 65,21 81,4 65,22 81,4
65,23 81,4 65,24 113,1 97,1 113,1 97,2 113,1 97,5 81,1 97,2 81,3 97,1 81,9 65,1 81,6 65,2 81,5 65,4 81,5
65,5 81,4 65,7 81,4 65,8 81,4 65,9 81,3 65,11 81,3 65,12 81,3 65,13 81,3 65,14 81,3 65,15 81,3 65,16 81,3
65,17 81,3 65,18 81,3 65,19 81,4 65,19 81,4 65,20 81,4 65,21 81,4 65,22 81,4 65,23 81,4 65,24 129,1 113,2
97,2 113,1 97,8 81,3 97,1 81,16 65,2 81,5 65,4 81,5 65,5 81,5 65,6 81,4 65,8 81,4 65,9 81,4 65,10 81,4
65,11 81,4 65,12 81,4 65,13 81,4 65,14 81,4 65,15 81,4 65,16 81,4 65,17 81,4 65,18 81,4 65,19 81,4 65,20
81,4 65,21 81,4 65,22 81,4 65,23 129,1 113,2 97,2 113,1 97,10 81,1 97,2 81,4 97,1 81,10 65,2 81,6 65,3
81,5 65,5 81,5 65,6 81,5 65,7 81,4 65,9 81,4 65,10 81,4 65,11 81,4 65,12 81,4 65,13 81,4 65,14 81,4 65,15
81,4 65,16 81,4 65,17 81,4 65,18 81,4 65,19 81,4 65,20 81,4 65,21 81,4 65,22 129,1 113,2 97,2 113,1 97,13
81,2 97,1 81,1 97,1 81,11 65,1 81,6 65,3 81,6 65,4 81,5 65,6 81,5 65,7 81,5 65,8 81,5 65,9 81,4 65,11
81,4 65,12 81,4 65,13 81,4 65,14 81,4 65,15 81,4 65,16 81,4 65,17 81,4 65,18 81,4 65,19 81,4 65,20 81,5
65,20 81,5 65,21 129,1 113,3 97,1 113,1 97,2 113,1 97,11 81,1 97,1 81,1 97,2 81,5 97,1 81,4 65,1 81,7
65,2 81,6 65,4 81,6 65,5 81,6 65,6 81,5 65,8 81,5 65,9 81,5 65,10 81,5 65,11 81,5 65,12 81,5 65,13 81,5
65,14 81,5 65,15 81,5 65,16 81,5 65,17 81,5 65,18 81,5 65,19 97,1 81,4 65,20 129,1 113,5 97,2 113,1 97,11
81,1 97,4 81,3 97,1 81,1 97,1 81,12 65,2 81,7 65,3 81,6 65,5 81,6 65,6 81,6 65,7 81,5 65,9 81,5 65,10
81,5 65,11 81,5 65,12 81,5 65,13 81,5 65,14 81,5 65,15 81,5 65,16 81,5 65,17 81,5 65,18 81,5 65,19 97,1
81,4 65,20 129,1 113,5 97,2 113,2 97,10 81,1 97,4 81,3 97,4 81,4 97,1 81,1 97,1 81,5 65,1 81,7 65,3 81,7
65,4 81,6 65,6 81,6 65,7 81,6 65,8 81,6 65,9 81,5 65,11 81,5 65,12 81,5 65,13 81,5 65,14 81,5 65,15 81,5
65,16 81,5 65,17 97,1 81,4 65,18 97,1 81,4 65,19 129,1 113,5 97,2 113,2 97,16 81,2 97,4 81,4 97,3 81,5
65,1 97,1 81,1 97,1 81,4 65,3 81,7 65,4 81,7 65,5 81,6 65,7 81,6 65,8 81,6 65,9 81,6 65,10 81,6 65,11
81,6 65,12 81,5 65,14 81,5 65,15 81,5 65,16 97,1 81,4 65,17 97,1 81,5 65,17 97,1 81,5 65,18 129,1 113,9
97,2 113,1 97,13 81,2 97,5 81,3 97,4 81,4 65,1 97,1 81,1 97,1 81,5 65,2 97,1 81,1 97,1 81,4 65,4 97,1
81,6 65,5 81,7 65,6 81,6 65,8 81,6 65,9 81,6 65,10 81,6 65,11 81,6 65,12 81,6 65,13 81,6 65,14 97,1 81,5
65,15 97,1 81,5 65,16 97,1 81,5 65,17 145,1 113,1 129,1 113,7 97,2 113,1 97,14 81,1 97,5 81,3 97,4 81,5
97,4 81,4 65,2 97,3 81,5 65,3 97,1 81,1 97,1 81,4 65,5 97,1 81,6 65,6 97,1 81,6 65,7 97,1 81,6 65,8 97,1
81,5 65,10 97,1 81,5 65,11 97,1 81,5 65,12 97,1 81,5 65,13 97,1 81,5 65,14 97,1 81,5 65,15 97,1 81,5
65,16 145,1 129,2 113,2 129,1 113,5 97,1 113,2 97,13 81,1 97,5 81,3 97,5 81,4 97,4 81,5 65,1 97,4 81,4
65,3 97,3 81,5 65,4 97,3 81,4 65,6 97,1 81,1 97,1 81,4 65,7 97,1 81,6 65,8 97,1 81,6 65,9 97,1 81,6 65,10
97,1 81,6 65,11 97,1 81,5 65,13 97,1 81,5 65,14 97,1 81,5 65,15 97,2 81,4 65,16 145,1 129,2 113,2 129,1
113,8 97,3 113,1 97,16 81,2 97,5 81,4 97,5 81,4 65,1 97,4 81,5 65,2 97,4 81,4 65,4 97,3 81,5 65,5 97,3
81,5 65,6 97,3 81,4 65,8 97,3 81,4 65,9 97,3 81,4 65,10 97,3 81,4 65,11 97,3 81,4 65,12 97,3 81,4 65,13
97,3 81,4 65,14 97,3 81,4 65,15 145,1 129,2 113,2 129,1 113,10 97,1 113,1 97,16 81,2 97,6 81,3 97,5 81,4
65,1 97,5 81,4 65,2 97,4 81,5 65,3 97,4 81,4 65,5 97,4 81,4 65,6 97,3 81,5 65,7 97,3 81,5 65,8 97,3 81,4
65,10 97,3 81,4 65,11 97,3 81,4 65,12 97,3 81,4 65,13 97,3 81,4 65,14 145,1 129,3 113,1 129,1 113,13 97,4
113,1 97,11 81,1 97,6 81,3 97,6 81,4 97,5 81,4 65,2 97,5 81,4 65,3 97,4 81,5 65,4 97,4 81,4 65,6 97,4
81,4 65,7 97,4 81,4 65,8 97,3 81,5 65,9 97,3 81,5 65,10 97,3 81,4 65,12 97,3 81,4 65,13 97,3 81,4 65,14
145,1 129,5 113,13 97,2 113,1 97,1 113,1 97,11 81,1 97,7 81,2 97,6 81,4 97,5 81,5 65,1 97,5 81,4 65,3
97,5 81,4 65,4 97,4 81,5 65,5 97,4 81,4 65,7 97,4 81,4 65,8 97,4 81,4 65,9 97,4 81,4 65,10 97,4 81,4
65,11 97,4 81,4 65,12 145,1 129,5 113,2 129,1 113,11 97,1 113,4 97,5 113,1 97,12 81,2 97,6 81,4 97,6 81,4
65,1 97,5 81,5 65,2 97,5 81,4 65,4 97,5 81,4 65,5 97,5 81,4 65,6 97,4 81,5 65,7 97,4 81,4 65,9 97,4 81,4
65,10 97,4 81,4 65,11 97,4 81,4 65,12 145,1 129,5 113,2 129,1 113,11 97,1 113,4 97,3 113,1 97,1 113,1
97,12 81,2 97,7 81,3 97,6 81,5 97,6 81,4 65,2 97,5 81,5 65,3 97,5 81,4 65,5 97,5 81,4 65,6 97,5 81,4 65,7
97,5 81,4 65,8 97,4 81,5 65,9 97,4 81,4 65,11 161,1 129,5 113,2 129,2 113,16 97,2 113,4 97,4 113,1 97,1
113,1 97,5 81,1 97,7 81,3 97,7 81,4 97,6 81,4 65,2 97,6 81,4 65,3 97,6 81,4 65,4 97,5 81,5 65,5 97,5 81,4
65,7 97,5 81,4 65,8 97,5 81,4 65,9 97,5 81,4 65,10 161,1 129,1 145,1 129,7 113,16 97,2 113,4 97,4 113,3
97,5 81,1 113,1 97,1 113,1 97,5 81,2 97,7 81,4 97,7 81,4 65,1 97,6 81,5 65,2 97,6 81,4 65,4 97,6 81,4
65,5 97,6 81,4 65,6 97,5 81,4 65,8 97,5 81,4 65,9 161,1 145,2 129,7 113,2 129,1 113,14 97,1 113,5 97,3
113,4 97,5 113,3 97,5 81,2 113,1 97,1 113,1 97,5 81,3 97,7 81,4 65,1 97,7 81,4 65,2 97,6 81,5 65,3 97,6
81,4 65,5 97,6 81,4 65,6 97,6 81,4 65,7 97,6 81,4 65,8 161,1 145,2 129,2 145,1 129,5 113,1 129,2 113,13
97,1 113,5 97,3 113,4 97,5 113,4 97,5 81,1 113,3 97,5 81,3 113,1 97,1 113,1 97,5 81,4 113,1 97,6 81,4
65,2 97,7 81,4 65,3 97,7 81,4 65,4 97,6 81,4 65,6 97,6 81,4 65,7 97,6 81,4 65,8 161,1 145,2 129,2 145,1
129,8 113,3 129,1 113,16 97,2 113,5 97,4 113,4 97,5 81,1 113,4 97,4 81,3 113,3 97,5 81,4 113,1 97,1 113,1
97,5 81,4 65,1 113,1 97,6 81,4 65,3 113,1 97,6 81,4 65,4 97,7 81,4 65,5 97,7 81,4 65,6 161,1 145,2 129,2
145,1 129,10 113,1 129,1 113,16 97,2 113,5 97,4 113,5 97,4 81,1 113,4 97,5 81,2 113,4 97,4 81,4 113,3
97,5 81,4 65,1 113,1 97,1 113,1 97,5 81,4 65,2 113,1 97,6 81,4 65,4 113,1 97,6 81,4 65,5 113,1 97,6 81,4
65,6 177,1 145,5 129,13 113,16 97,1 113,6 97,3 113,5 97,5 113,5 97,4 81,2 113,4 97,5 81,3 113,4 97,4 81,4
65,1 113,3 97,5 81,4 65,2 113,3 97,5 81,4 65,3 113,3 97,5 81,4 65,4 113,1 97,6 81,4 65,6 177,1 145,5
129,2 145,1 129,11 113,1 129,1 113,1 129,1 113,11 97,1 113,7 97,2 113,6 97,4 113,5 97,5 81,1 113,5 97,4
81,3 113,4 97,5 81,4 113,4 97,5 81,4 65,1 113,3 97,5 81,4 65,3 113,3 97,5 81,4 65,4 481,1 225,1 257,1
161,2 177,1 145,2 161,1 145,7 129,1 145,1 129,9 113,1 129,5 113,3 129,4 113,5 129,4 113,4 97,2 129,1
113,1 129,1 113,5 97,3 113,7 97,4 81,1 113,7 97,4 81,2 113,6 97,4 81,4 113,6 97,4 81,4 65,1 113,5 97,5
81,3 65,3 113,5 97,5 81,3 65,4 1,460
"""


def prices_to_try():
    for item in PLAN.split():
        code, count = map(int, item.split(","))
        assert code and count > 0
        for _ in range(count):
            yield code


schedule = prices_to_try()
FLOORS = {
    60: [4845509513, 4806177952, 4794458610, 4782998019, 4765339459, 4754861204, 4744382950, 4733904695, 4723426441, 4712852669, 4702374415, 4691896160, 4681417906, 4670022804, 4659012979, 4647617878, 4643301133, 4639109831, 4634918529, 4630727228, 4625884168, 4620645040, 4615405913, 4610166786, 4604927659, 4599688531, 4594449404, 4589210277, 4582999682, 4576712729, 4570425776, 4564138824, 4557851871, 4551564918, 4545277965, 4538991013, 4532285352, 4524950573, 4517615795, 4510281017, 4502946239, 4495611461, 4488276682, 4480941904, 4473607126, 4465482866, 4457100262, 4448717659, 4440335055, 4431952451, 4423569848, 4415187244, 4406804640, 4397778805, 4388348376, 4378917947, 4369487518, 4360057089, 4350626660, 4341196231, 4331765802, 4322273540, 4311795286, 4301317031, 4290838777, 4280360522, 4269882267, 4258487166, 4246961086],
    61: [4845509513, 4823301153, 4801034862, 4778690956, 4755311351, 4734444579, 4724424749, 4713550463, 4702417318, 4690499080, 4678252620, 4665375616, 4652567177, 4639207403, 4625847628, 4611526056, 4597052967, 4581531103, 4566197350, 4550610947, 4534836385, 4518136667, 4501436949, 4483754483, 4465941450, 4447543678, 4428617330, 4409690983, 4390094901, 4370055239, 4349729837, 4328576861, 4307423884, 4286002475, 4263736184, 4241469894, 4218817575, 4195437969, 4172058364, 4147604864, 4123111944, 4097981614, 4072375379, 4046769145, 4021012721, 3994425236, 3967705687, 3940633953, 3912801089, 3884968225, 3856145165, 3827198987, 3797814464, 3767754971, 3737695479, 3707092646, 3675919839, 3644741431, 3612455309, 3580169188, 3547172925, 3513773488, 3480374052, 3446974615, 3413575179, 3380175743, 3346776306, 3313376870],
    62: [4842648782, 4818321659, 4801968782, 4784678697, 4766279153, 4748072099, 4733951372, 4718831134, 4703978908, 4688558431, 4671560045, 4654375603, 4635733425, 4616296452, 4595349001, 4574334119, 4551950745, 4530436849, 4508346119, 4484677480, 4460802182, 4435437765, 4453227610, 4428088646, 4401757156, 4402176937, 4376840735, 4350643855, 4324080827, 4296776720, 4268777257, 4298005230, 4272184896, 4245505490, 4218824479, 4191830515, 4164025484, 4135623117, 4106417044, 4077153999, 4047030277, 4016436871, 3985330124, 3953837446, 3921992368, 3889292687, 3856573602, 3823007168, 3788894688, 3754467577, 3720040465, 3685613354, 3651186242, 3616759131, 3582332020, 3547904908, 3513477797, 3479050686, 3444623574, 3410196463, 3375769352, 3341342240, 3306915129, 3272488018, 3238060906, 3203633795, 3169206684],
    63: [4836273799, 4815617532, 4796389932, 4766505218, 4744913064, 4724440522, 4705448252, 4689288900, 4673603362, 4656817469, 4639528491, 4622139576, 4603312944, 4583746077, 4563482917, 4542759409, 4521175224, 4498837350, 4475720082, 4451123886, 4425819821, 4399997497, 4389924758, 4364153915, 4337678874, 4310233563, 4281927574, 4253008057, 4223325880, 4192676504, 4224228098, 4196375383, 4168367536, 4161373234, 4133815856, 4106109061, 4077747039, 4048941056, 4054089480, 4025648329, 3996385284, 3966511975, 3936050918, 3905066517, 3873224852, 3841324716, 3808618961, 3775298981, 3741428492, 3707001381, 3672574269, 3638147158, 3603720046, 3815540202, 3786277157, 3756869162, 3726745440, 3696311604, 3665327204, 3633843260, 3601998182, 3569438465, 3536732709, 3503190227, 3468763116, 3434336005],
    64: [4630079238, 4618050986, 4605859308, 4594194285, 4582438874, 4571169552, 4561598821, 4552388696, 4543043092, 4534316723, 4525788436, 4517333089, 4508761601, 4499855085, 4490948568, 4482042052, 4472928657, 4462908827, 4452888996, 4442869165, 4432849334, 4421898097, 4410764952, 4399631807, 4388498661, 4376761009, 4364514549, 4352268089, 4340021629, 4327664650, 4315047942, 4301688167, 4288328393, 4274968618, 4261608844, 4248109117, 4233636028, 4219438979, 4204965890, 4190492801, 4176019712, 4161342633, 4146028240, 4130441837, 4114855433, 4099269030, 4082821311, 4066267998, 4049568280, 4032868562, 4016168844, 3998793659, 3980980627, 3963167594, 3945354561, 3927014608, 3908088261, 3889161913, 3870235566, 3850485874, 3830446213, 3810406551, 3789965768, 3768812792, 3746824830],
    65: [4489894475, 4481041109, 4471289861, 4461826933, 4451956114, 4442085294, 4432214475, 4422343655, 4412472836, 4401852190, 4391806250, 4380844035, 4370188670, 4359150162, 4348179216, 4337085933, 4325689586, 4314641862, 4302686439, 4290424379, 4278786081, 4266001213, 4253776583, 4241059716, 4228835086, 4215685224, 4203199302, 4190151930, 4177369007, 4163678783, 4149979342, 4135922178, 4122518805, 4108285986, 4094531710, 4080297955, 4066532118, 4052071097, 4037841389, 4023086317, 4008927680, 3994488927, 3980599246, 3965872286, 3951606040, 3936728640, 3922604664, 3907661735, 3893482682, 3878689253, 3864456132, 3849709092, 3835819970, 3821203991, 3807347808, 3793263534, 3779641803, 3766020072, 3752398341, 3738776610, 3724913668, 3710244111, 3695345343, 3679627961],
    66: [4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4216006047, 4215212246, 4214774588, 4214517115, 4213578462, 4212621752, 4211665041, 4210708331, 4209751621, 4208794911, 4207838201, 4206881490, 4205924780, 4204968070, 4204011360, 4203054650, 4202097939, 4201141229, 4200184519, 4199016645, 4198059935, 4197103225, 4196146515, 4194711449, 4192798029, 4191343773, 4189606403, 4188171338, 4186257918, 4183808828, 4181895407, 4180168105, 4178254685, 4174806701, 4172893280, 4169631560, 4167718139, 4163270390, 4161356970, 4157626822, 4155713401, 4150250196, 4148336775, 4143056276, 4141142856, 4134668688, 4132755268, 4127000175, 4125086754, 4117585705, 4115672284, 4108350070, 4106436650, 4097912844, 4095999424, 4088196110, 4086282690, 4076714254, 4074800833, 4065418442, 4063505022, 4055048634, 4053135214, 4044230976, 4042317555, 4032946921, 4031033500, 4021196469, 4019283049, 4008979622, 4007066201, 3996296378, 3994382957, 3983146738, 3981233317, 3969530702, 3967617281, 3955448269, 3953534849, 3940899441, 3938986020, 3925884216, 3923970795, 3910402595, 3908489174, 3894454577, 3892541157, 3878190504, 3876126743, 3861776090, 3859245934, 3844895281, 3841898728, 3827366983, 3824085125, 3809165571, 3806271523],
}


def sharp(p, m, e, f, free, width, scores, floor):
    # Include the case of at most one positive direction.
    best = max(ordered(p, m, 0)[e], floor)
    s0, s1, s2 = map(max, scores)
    pair = e * weight(p, 2)
    # Base 100 digits from low to high: outgoing numerator,
    # incoming numerator, lower bound on forbidden endpoints.
    rate = 0
    if p == 61:
        rate = boost(e)
    if p == 62:
        rate = boost(f) * 100 + up(e) + 10000 * (f if boost(f) > 32 else 0)
    if p == 63:
        rate = up(f) * 100 + 10000 * (f if up(f) > 32 else 0)
    for b in reversed(range(max(0, 2 * e - m), e + 1)):
        a = 2 * (e - b)
        c = m - a - b
        # Ignore forbidden degrees to skip cases already covered.
        coarse = a * s1 + b * s2 + c * s0
        if pair + coarse <= best:
            continue
        val = coarse
        code = next(schedule)
        rough, i = code > 0, abs(code) - 1
        charge, iso, w = charge_at(
            p, m, e, width + 10 * (p == 62 and not rough and not (f <= 21 and e > 37)),
            a, i, rate % 10000 if rough else rate, rough)
        val = min(val, charge + c * max(iso, free) - 2 * f * w)
        best = max(best, pair + val)
    return best


@cache
def general(p, f=0):
    # Only a vertex incident to neither graph needs general recursion.
    # At each transfer the child retains just the current pair graph.
    m = N - p
    if m <= 2:
        return 0
    if f and not 60 <= p <= 66:
        return general(p)
    width = (5 if p == 66 else 3) if f else 1
    best = 0
    if p in FLOORS and f < len(FLOORS[p]):
        best = FLOORS[p][f] * comb(N, 64) * factorial(m) // 10**11
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e if p <= 64 else e + f)
        scores = [[adjmax(p, m, g, j) if g or j else free for j in range(width)] for g in range(3)]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 59 <= p <= 66 and e >= 3:
            value = min(value, sharp(p, m, e, f, free, width, scores, best))
        best = max(best, value)
    return best


def path_charge(m, e, one, two):
    # Two leaves. A saturated prefix of length l has only l-1 neighbors.
    c = m - e - 1
    best = 0
    for h in range((e + 1) // 2, (e + 2) // 2 + 1):
        pos = e + 1 - h
        non = [max(0, c - 1 + min(h, r)) for r in range(pos)]
        base = sum(two[r] for r in non)
        prev = curr = 0
        for l in range(1, h + 1):
            r = m - 2 - l
            base += two[r]
            gain = two[r + 1] - two[r]
            if l <= pos:
                gain += two[non[l - 1] + 1] - two[non[l - 1]]
            if l > 1:
                prev, curr = curr, max(curr, prev + gain)
        best = max(best, base + curr)
    return best + 2 * max(x - y for x, y in zip(one, two))


def upper():
    assert tuple(TRANSFER) == tuple(range(59, 65))
    assert all(0 < x <= 32 for x in TRANSFER.values())
    assert all(32 <= boost(e) <= 64 and 25 <= up(e) <= 64 for e in range(N + 1))
    for p in TRANSFER:
        assert all(weight(p + 2, s) % 32 == 0 for s in range(2, N - p - 2))
    endpoints()
    # Compute each retained layer once. Release its auxiliary tables before
    # entering the next layer. No general child returns to a smaller depth.
    for p in reversed(range(60, 67)):
        top = N - p if p < 66 else 2 * (N - p)
        for f in range(top + 1):
            general(p, f)
            if p in (62, 63) and f in (8, 16, 24, 32, 40, 48, 56):
                ranked.cache_clear()
                charge_at.cache_clear()
        for fn in (by_degree, ranked, charge_at, limited, score_grid):
            fn.cache_clear()
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )


    assert next(schedule, None) is None
    assert total * 1262836283982 == 1465591039338717194052504426503821245350018506559 * factorial(N)
    assert cases == (
        1160555060009352079348927516191086841,
        473896317918795558406752026831891112,
        270356919847206882086462360569551958,
    )
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 275 * 10**20 <= lo == 27502772500349638410240 <= hi
    assert lo**24 > 15120**N
    sperner = comb(N, N // 2)
    assert sperner == 23951146041928082866135587776380551750
    assert 48455095133 * sperner < 10**12 * hi < 48455095134 * sperner
    assert 1000 * hi < 49 * sperner
    print(json.dumps({"interval": [str(lo), str(hi)]}))
