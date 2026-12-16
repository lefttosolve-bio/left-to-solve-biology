"""Exact finite ESS bounds for 134 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from bisect import bisect_left
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd

comb = cache(comb)

N = 134
M = 10**57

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

GAME57 = (
    (3, 3, 3, 3, 3),
    (7, 13, 14, 14, 19, 21, 22, 22, 25, 25, 25, 25, 26, 26, 26, 39, 45, 46, 53),
    (-235000, -585000, -960000, 890000, 890000),
    {
        7: ((99370000, 93331667, 100000000), (100000000, 100000000, 100000000)),
        13: ((81431667, 84721667, 85446667), (100000000, 94580000, 90778333)),
        14: ((74971667, 80521667, 79046667), (76838333, 100000000, 87238333)),
        19: ((78271667, 80171667, 80521667), (100000000, 75828333, 86228333)),
        21: ((78871667, 81521667, 82246667), (100000000, 97140000, 87578333)),
        22: ((74971667, 80521667, 79046667), (76838333, 100000000, 87238333)),
        25: ((71521667, 71521667, 69346667), (100000000, 77578333, 77578333)),
        26: ((70121667, 70121667, 69346667), (100000000, 100000000, 100000000)),
        39: ((84470000, 77403333, 62585000), (100000000, 71926667, 98608333)),
        45: ((78871667, 81521667, 82246667), (100000000, 97140000, 87578333)),
        46: ((79371667, 91668333, 94126667), (35733333, 63295000, 100000000)),
        53: ((81431667, 84721667, 85446667), (100000000, 94580000, 90778333)),
    },
)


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


def block(n, T, QUOTA, COLUMNS, DELTA, DATA, expected):
    width = len(COLUMNS)
    Q = width * T
    assert width in (16, 19) and len(QUOTA) == len(DELTA) == 5
    assert sum(QUOTA) == width - 4 and set(DATA) == set(COLUMNS)
    assert all(0 < c and (c % 32).bit_count() >= 3 for c in COLUMNS)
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
    assert M % T == 0 and T % 5 == 0 and 6 * T * 10**40 < M
    assert 24 * 10 * Q < T * 10**20
    assert M > 2 * T * (23 * 24)**2
    assert 10 * 24 * 4 * T * Q < T * 10**20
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
                    degrees = [sum(i in edge for edge in tree) for i in range(5)]
                    profile = tuple(tuple(sorted(degrees[i] for i in range(5) if QUOTA[i] == q))
                                    for q in (2, 3))
                    if profile not in samples:
                        samples[profile] = representative(A, placement, mask)
                    witnessed = True
        assert witnessed
        checked += 1
    assert len(samples) == (9 if n == 49 else 3)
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
    x, xs, a = block(49, 10**14, Q49, C49, DELTA49, DATA49, (15003, 13890, 408463630, 387265024))
    q, types, d, params = GAME57
    offsets = {m: (linear, tuple(5 * v for v in pairs))
               for m, (pairs, linear) in params.items()}
    y, ys, b = block(57, 10**15, q, types, tuple(4 * v for v in d), offsets,
                     (15610, 14251, 10631621696, 10167803988))
    z, zs, c = complete_block()
    A = (tuple(row + (0,) * 85 for row in x)
         + tuple((0,) * 49 + row + (0,) * 28 for row in y)
         + tuple((0,) * 106 + row for row in z))
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(v) is int and v <= 0 for row in A for v in row)
    assert all(A[i][i] < 0 for i in range(N))
    assert (len(xs), len(ys), len(zs)) == (9, 3, 16)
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

    for X, Y, Z in product(products(xs, 0), products(ys, 49), products(zs, 106)):
        nx, u, px = X
        ny, v, py = Y
        nz, w, pz = Z
        l, m, r = v * w, u * w, u * v
        assert nx + ny + nz == 53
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
def prices(p, cap):
    # Nonnegative prices in doubled weight units.
    cost = {}
    for r in range(cap // 2, 0, -1):
        t = 0
        for s in (2 * r, 2 * r + 1):
            if 3 <= s <= cap:
                # For each subset size the balanced partition uses the fewest occurrences.
                a = r
                c = units(s, a, r)
                v = 2 * weight(p, s)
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
        # Deduct unused pairs, including destroyed pairs for five or more slots.
        loss = saving(h, k) * cost.get(2, 0)
        extra = max(weight(p, 3), extra - excess - loss)
    return extra


@cache
def ordered(p, m, b):
    if m < 2 or p >= N - 2:
        return (0,)
    counts = range(min(m - int(b > 0), comb(m, 2)) + 1)
    pair = weight(p, 2)
    if 58 <= p <= 73:
        return tuple(e * pair + occurrences(p, m, max(0, e + b - 2)) for e in counts)
    x, y, z = (max(ordered(p + 1, m - 1 - j, j)) for j in range(3))
    slope = x - 2 * y + z
    base = m * x
    step = pair + 2 * (y - x)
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
TRANSFER = {62: 8, 63: 26, 64: 32, 65: 32, 66: 16, 67: 12}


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


def adjusted(p, g, j, k, x, units=6, c=72, rate=0, leaves=False, skip=False):
    a = TRANSFER.get(p, 0) if g else 0
    # Unranked estimates may use the largest outgoing and smallest
    # incoming transfer. Ranked estimates use the actual edge count.
    if a and p in (64, 65):
        a = (rate % 100) or 64
    b = TRANSFER.get(p - 1, 0) if j else 0
    if p not in TRANSFER and not b:
        return x
    h = max(0, k + g - 2)
    n = N - p - 1 - g - j
    cap = n - h
    if p in (64, 65, 66, 67) and c < 39 and g and leaves <= 2 and cap >= 7:
        # A forbidden edge absent from the exchange list has both
        # endpoints among participants. With no leaves each exception
        # adds at most one nonisolate to the partner pool.
        touched = 2 * h
        if not leaves and units < 9:
            touched = min(touched, max(0, k + units + g - 2 - c))
        lost = max(0, N - p - c - leaves // 2 - 2 * (g + j) - touched)
        assert x == k * weight(p + 1, 2) + occurrences(p + 1, n, h)
        x = max(k * weight(p + 1, 2) + weight(p + 1, 3), x - lost * prices(p + 1, cap)[0][2])
    if p in (64, 65, 66, 67) and g == 2 and units == 1 and leaves <= 4:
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
    if a and c < 72 and c and units < 6 and y:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if p in (64, 65, 66) and a and c < 72 and 6 <= units <= 8 and y:
        for d, v in limited(p, c, units):
            bonus = min(bonus, d * y + v)
    if path and 0 < c <= 19 and p in (64, 65, 66, 67):
        # Only vertices outside the partner path can accompany an isolate.
        bonus = min(bonus, 6 * c * link_max(p + 2, N - p - 4 - j - k))
    if a and 1 <= c <= 12 and y:
        bonus = min(bonus, 6 * c * link_max(p + 2, N - p - 2 - g - j))
    if a and units == 1 and 0 < c < 72 and y:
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
    if p in (64, 65, 66, 67) and a and 1 <= units <= 8 and c < 72 and y:
        if cap >= 3:
            t3, t4, t5 = weight(p + 1, 3), weight(p + 1, 4), weight(p + 1, 5)
            S = 40 * t3 - 60 * t4
            price = 24 * min(5, units) * t5
            assert S >= 120 * t4 and 30 * t4 >= price
            both = comb(units, 2) + (c - units) * (units - 1)
            pairs = comb(cap, 2) + h * (cap - 1)
            meet = min(c * (cap - 1) + units * h, pairs)
            cost = (2 * cap - 4) * S + 80 * both * t3
            cost += 2 * (pairs * price + meet * (30 * t4 - price))
            cost += 20 * units * higher(p, cap, h)
            bonus = min(bonus, (cost + 19) // 20)
    if p == 65 and 1 <= c <= 7 and y and g and j == 0:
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
    if p == 65 and not j and c <= 14 and not skip:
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
    if p == 66 and j:
        b = rate // 100 or 25
    if p in (65, 66) and j and rate // 100 > 32:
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
    if g == 1 and p in (64, 65, 66, 67) and not leaves:
        return [0] * (N - p + 3)
    if j and p == 65 and limit <= 14 and rate % 10000 // 100 == 64:
        assert rate % 100 <= 32
        return [0] * (N - p + 3)
    if j and p in (65, 66) and rate % 10000 // 100 > 32:
        # No positive score if even the full bonus is canceled.
        if (rate % 100 if p == 65 else TRANSFER[p]) <= rate % 10000 // 100 - 32:
            return [0] * (N - p + 3)
    if j and limit >= 100 and rate % 10000 // 100 != 64:
        return by_degree(p, g, j, limit - 100, rate, leaves)
    if not j and p in (65, 66) and rate // 10000 == 0 and rate >= 100:
        return by_degree(p, g, j, limit, rate % 100, leaves)
    if j and rate >= 10000:
        return by_degree(p, g, j, limit, rate % 10000, leaves)

    skip = limit >= 100
    if skip:
        limit -= 100
    f, rate = divmod(rate, 10000)
    grid = score_grid(p, g, limit, rate % 100, leaves, skip) if not j and p in (65, 66) else None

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
    if p == 66 and j and not limit and rate // 100 >= 32:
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
        ceiling = 9 if 6 <= limit < 72 else 6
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
    t = 3 * z // 2 if a == 0 and p == 64 else z if a == 0 else (42 if p == 65 else 39) * z // 50
    limit = m - e - a // 2 if p in TRANSFER else 72
    flag = min(6, a) if p in (64, 65, 66, 67) else 0
    if p == 67 and a:
        flag = 6
    # Share one upper estimate for all c >= 55 at transfer depths.
    if p in (62, 63):
        limit = 72
    if 55 <= limit < 72:
        limit = m - 2
        flag = 0 if not flag else 6
    if p == 65 and width >= 10 and limit <= 14:
        limit += 100
    if rough:
        limit = 72
        flag = 6 if a else 0
    width = width % 10
    one, two = ranked(p, m, width, i, t, limit, rate, flag)

    def part(caps, leaves):
        # Best assignment of the specified number of leaves to ranks.
        gains = sorted((one[r] - two[r] for r in caps), reverse=True)
        return sum(two[r] for r in caps) + sum(gains[:leaves])

    # Saturations in the negative prefixes cannot be consecutive.
    if p in (64, 65, 66, 67) and 2 <= a <= e // 2:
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
                paid, best = best + drop, min(best + drop, paid)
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
    return 62 if 3 <= e <= 21 else 55 if 22 <= e <= 29 else 41 if 30 <= e <= 32 else 37 if 33 <= e <= 37 else 32 if e <= 54 else 25


# Price choices with run lengths. Each choice supplies an independent bound.
PLAN = """
1,11293 17,1 1,6 17,1 1,347 17,1 1,3 17,1 1,2 17,1 1,343 17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,2
17,1 1,2 17,1 1,332 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,2 17,1 1,2 17,1 1,334 17,1 1,3
17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,2 17,1 1,2 17,1 1,335 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,3 17,1
1,2 17,1 1,2 17,1 1,328 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,2 17,1
1,323 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,325 17,1 1,4 17,1
1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,327 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3
17,1 1,3 17,1 1,3 17,1 1,2 17,1 1,327 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1
1,322 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,3 17,1 1,322 17,1 1,4 17,1
1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,324 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3
17,1 1,3 17,1 1,320 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,3 17,1 1,320
17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,3 17,1 1,320 17,1 1,5 17,1 1,5 17,1 1,4 17,1
1,4 17,1 1,4 17,1 1,3 17,1 1,322 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,318 17,1
1,5 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,4 17,1 1,318 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4
17,1 1,4 17,1 1,4 17,1 1,319 17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 17,1 1,315 17,1 1,6
17,1 1,5 17,1 1,5 17,1 1,5 17,1 1,4 17,1 1,4 33,1 1,315 17,1 1,6 17,1 1,5 17,1 1,5 17,1 1,5 33,1
1,5 33,1 1,4 33,1 1,310 17,1 1,6 17,1 1,6 17,1 1,5 17,1 1,5 17,1 1,5 33,1 1,5 33,1 1,311 17,1
1,6 17,1 1,6 17,1 1,6 17,1 1,5 17,1 1,5 33,1 1,5 33,1 17,1 1,310 17,1 1,6 17,1 1,6 17,1 1,6 17,1
1,5 33,1 1,5 33,1 17,1 1,306 17,1 1,7 17,1 1,6 17,1 1,6 17,1 1,6 33,1 1,5 33,1 17,1 1,4 33,1
17,1 1,306 17,1 1,7 17,1 1,6 17,1 1,6 17,1 1,6 33,1 17,1 1,4 33,1 17,1 1,4 33,1 17,1 1,309 17,1
1,7 17,1 1,6 17,1 1,6 33,1 1,6 33,1 17,1 1,5 33,1 17,1 1,301 17,1 1,7 17,1 1,7 17,1 1,6 17,1 1,6
33,1 17,1 1,5 33,1 17,1 1,5 33,1 17,1 1,304 17,1 1,7 17,1 1,7 17,1 1,7 33,1 17,1 1,5 49,1 17,1
1,5 49,1 17,1 1,5 49,1 17,1 1,297 17,1 1,7 17,1 1,7 17,1 1,7 17,1 1,7 33,1 17,1 1,5 49,1 17,1
1,5 49,1 17,1 1,299 17,1 1,8 17,1 1,7 17,1 1,7 33,1 17,1 1,6 49,1 17,1 1,5 49,1 17,1 1,5 49,1
17,1 1,293 17,1 1,8 17,1 1,8 17,1 1,7 17,2 1,6 33,1 17,1 1,6 49,1 17,1 1,6 49,1 17,1 1,5 49,1
17,1 1,295 17,1 1,8 17,1 1,8 17,2 1,7 49,1 17,1 1,6 49,1 17,1 1,6 49,1 17,1 1,6 49,1 17,1 1,295
17,1 1,8 17,1 1,8 17,2 1,7 49,1 17,1 1,6 49,1 17,1 1,6 49,1 17,1 1,6 49,1 17,1 1,288 17,1 1,9
17,1 1,8 17,2 1,7 49,1 17,1 1,7 65,1 17,1 1,6 65,1 17,1 1,6 65,1 17,1 1,6 49,1 17,1 1,290 17,1
1,9 17,1 1,8 17,2 1,7 49,1 17,1 1,7 49,1 17,1 1,6 49,1 17,1 1,6 49,1 17,1 1,283 17,1 1,9 17,1
1,9 17,2 1,8 65,1 17,1 1,7 65,1 17,1 1,7 65,1 17,1 1,7 65,1 17,1 1,6 65,1 17,2 1,282 17,1 1,9
17,1 1,9 17,2 1,8 49,1 17,1 1,7 65,1 17,1 1,7 65,1 17,1 1,7 65,1 17,2 1,5 65,1 33,1 17,1 1,274
17,1 1,10 17,1 1,9 17,2 1,8 65,1 17,1 1,8 65,1 17,1 1,7 65,1 17,1 1,7 65,1 17,2 1,6 65,1 33,1
17,1 1,276 17,1 1,10 17,1 1,9 17,2 1,8 49,1 17,1 1,8 65,1 17,1 1,8 65,1 17,1 1,7 65,1 33,1 17,1
1,6 65,1 33,1 17,1 1,267 17,1 1,10 17,1 1,10 17,2 1,9 81,1 17,1 1,8 81,1 17,1 1,8 81,1 17,2 1,7
65,1 33,1 17,1 1,6 65,1 33,1 17,1 1,6 65,1 33,1 17,1 1,269 17,1 1,10 17,2 1,9 17,2 1,9 65,1 17,1
1,8 65,1 17,1 1,8 65,1 17,2 1,7 65,1 33,1 17,1 1,7 65,1 33,1 17,1 1,259 17,1 1,11 17,1 1,10 17,2
1,9 81,1 17,1 1,9 81,1 17,1 1,9 81,1 17,2 1,7 81,1 33,1 17,1 1,7 81,1 49,1 17,1 1,7 65,1 49,1
17,1 1,260 17,1 1,11 17,2 1,9 17,2 1,9 65,1 17,1 1,9 65,1 17,1 1,9 65,1 33,1 17,1 1,7 65,1 33,1
17,1 1,7 65,1 49,1 17,1 1,7 65,1 49,1 17,1 1,250 17,1 1,11 17,1 1,11 17,2 1,10 97,1 17,1 1,9
81,1 17,2 1,8 81,1 33,1 17,1 1,8 81,1 49,1 17,1 1,8 81,1 49,1 17,1 1,7 81,1 49,1 17,1 1,7 81,1
49,1 17,1 1,252 17,1 1,11 17,2 1,10 17,2 1,10 65,1 17,1 1,10 81,1 17,2 1,8 81,1 33,1 17,1 1,8
81,1 49,1 17,1 1,8 81,1 49,1 17,1 1,7 81,1 49,1 17,1 1,240 17,1 1,12 17,2 1,11 17,2 1,10 97,1
17,1 1,10 97,1 17,2 1,9 81,1 49,1 17,1 1,8 81,1 49,1 17,1 1,8 81,1 65,1 17,1 1,8 81,1 65,1 17,1
1,8 81,1 65,1 17,2 1,240 17,1 1,12 17,2 1,11 17,2 1,10 65,1 17,1 1,10 81,1 17,2 1,9 81,1 49,1
17,1 1,9 81,1 49,1 17,1 1,8 81,1 49,1 17,1 1,8 81,1 65,1 17,1 1,8 81,1 65,1 33,1 17,1 1,229 17,1
1,13 17,2 1,11 17,2 1,11 129,1 17,1 1,11 97,1 33,1 17,1 1,9 97,1 65,1 17,1 1,9 97,1 65,1 17,1
1,9 97,1 65,1 17,1 1,9 81,1 65,1 33,1 17,1 1,7 81,1 65,1 33,1 17,1 1,230 17,1 1,13 17,2 1,11
17,2 1,11 81,1 17,1 1,11 81,1 33,1 17,1 1,9 81,1 49,1 17,1 1,9 81,1 65,1 17,1 1,9 81,1 65,1 17,1
1,9 81,1 65,1 33,1 17,1 1,7 81,1 65,1 33,1 17,1 1,218 17,1 1,13 17,2 1,12 17,2 1,12 113,1 17,1
1,11 97,1 33,1 17,1 1,10 97,1 65,1 17,1 1,10 97,1 65,1 17,1 1,9 97,1 81,1 17,1 1,9 97,1 81,1
33,1 17,1 1,8 81,1 65,1 33,1 17,1 1,8 81,1 65,1 49,1 17,1 1,218 17,1 1,13 17,2 1,12 17,2 1,12
81,1 17,2 1,10 81,1 33,1 17,1 1,10 81,1 65,1 17,1 1,10 97,1 65,1 17,1 1,9 81,1 65,1 17,2 1,8
81,1 65,1 33,1 17,1 1,8 81,1 65,1 33,1 17,1 1,221 17,2 1,13 17,2 1,12 145,1 17,2 1,11 113,1 81,1
17,1 1,11 113,1 81,1 17,1 1,10 97,1 81,1 17,1 1,10 97,1 81,1 33,1 17,1 1,9 97,1 81,1 33,1 17,1
1,8 97,1 81,1 49,1 17,1 1,8 97,1 81,1 49,1 17,1 1,206 17,1 1,14 17,2 1,13 17,2 1,12 97,1 17,2
1,11 97,1 65,1 17,1 1,11 97,1 81,1 17,1 1,10 97,1 81,1 17,1 1,10 97,1 81,1 33,1 17,1 1,9 97,1
81,1 33,1 17,1 1,9 97,1 81,1 49,1 17,1 1,8 81,2 49,1 17,1 1,207 17,2 1,13 17,2 1,13 129,1 17,2
1,12 113,2 17,1 1,11 113,1 97,1 17,1 1,11 113,1 97,1 17,1 1,11 97,2 33,1 17,1 1,9 97,1 81,1 49,1
17,1 1,9 97,1 81,1 49,1 17,1 1,9 97,1 81,1 65,1 17,1 1,9 97,1 81,1 65,1 17,2 1,191 17,1 1,14
17,2 1,13 17,2 1,13 81,1 17,2 1,12 97,1 81,1 17,1 1,11 97,1 81,1 17,1 1,11 97,1 81,1 33,1 17,1
1,10 97,1 81,1 33,1 17,1 1,9 97,1 81,1 49,1 17,1 1,9 97,1 81,1 49,1 17,1 1,9 97,1 81,1 49,1 17,1
1,194 17,2 1,14 17,2 1,13 113,1 17,2 1,12 113,2 17,1 1,12 113,1 97,1 17,1 1,12 113,1 97,1 33,1
17,1 1,10 97,2 49,1 17,1 1,10 97,2 49,1 17,1 1,10 97,2 65,1 17,1 1,9 97,1 81,1 65,1 17,1 1,9
97,1 81,1 65,1 33,1 17,1 1,193 17,2 1,14 17,2 1,14 81,1 17,2 1,12 97,1 81,1 17,1 1,12 97,1 81,1
17,1 1,12 97,1 81,1 33,1 17,1 1,10 97,1 81,1 49,1 17,1 1,10 97,1 81,1 49,1 17,1 1,10 97,1 81,1
65,1 17,1 1,10 97,1 81,1 65,1 17,2 1,8 97,1 81,1 65,1 33,1 17,1 1,178 17,2 1,14 17,2 1,14 81,1
17,2 1,13 113,1 129,1 17,1 1,13 113,2 17,1 1,12 113,1 97,1 33,1 17,1 1,11 97,2 49,1 17,1 1,11
97,2 65,1 17,1 1,10 97,2 65,1 17,1 1,10 97,2 65,1 17,2 1,9 97,2 65,1 33,1 17,1 1,9 97,1 81,1
65,1 33,1 17,1 1,178 17,2 1,14 17,2 1,14 65,1 17,2 1,13 97,1 81,1 17,1 1,13 97,2 17,1 1,12 97,2
33,1 17,1 1,11 97,2 49,1 17,1 1,11 97,2 65,1 17,1 1,10 97,2 65,1 17,1 1,10 97,1 81,1 65,1 17,2
1,9 97,1 81,1 65,1 33,1 17,1 1,162 17,2 1,15 17,2 1,15 81,1 17,2 1,13 97,1 129,1 17,1 1,13 113,2
17,1 1,13 113,2 33,1 17,1 1,12 113,1 97,1 65,1 17,1 1,11 113,1 97,1 65,1 17,1 1,11 97,2 65,1
17,1 1,11 97,2 81,1 33,1 17,1 1,9 97,2 81,1 33,1 17,1 1,9 97,2 81,1 33,1 17,1 1,162 17,2 1,15
17,2 1,15 65,1 17,2 1,14 81,2 17,1 1,13 97,2 17,1 1,13 97,2 33,1 17,1 1,12 97,2 49,1 17,1 1,11
97,2 65,1 17,1 1,11 97,2 65,1 17,2 1,10 97,2 65,1 33,1 17,1 1,10 97,2 65,1 33,1 17,1 1,9 97,2
65,1 33,1 17,1 1,145 17,2 1,15 17,2 1,15 49,1 17,2 1,14 97,1 145,1 17,1 1,14 97,1 113,1 17,1
1,14 113,2 49,1 17,1 1,12 113,2 65,1 17,1 1,12 113,2 81,1 17,1 1,12 113,1 97,1 81,1 17,2 1,10
113,1 97,1 81,1 33,1 17,1 1,10 97,2 81,1 33,1 17,1 1,10 97,2 81,1 49,1 17,1 1,146 17,2 1,15 17,2
1,15 49,1 17,2 1,14 81,1 97,1 17,1 1,14 97,2 17,1 1,14 97,2 49,1 17,1 1,12 97,2 65,1 17,1 1,12
97,2 65,1 17,1 1,12 97,2 81,1 17,2 1,10 97,2 81,1 33,1 17,1 1,10 97,2 81,1 33,1 17,1 1,10 97,2
81,1 49,1 17,1 1,130 17,2 1,14 17,2 1,15 33,1 17,2 1,15 97,1 145,1 17,1 1,15 113,1 129,1 17,1
1,14 113,2 49,1 17,1 1,13 113,2 65,1 17,1 1,13 113,2 81,1 17,1 1,12 113,2 81,1 33,1 17,1 1,11
113,1 97,1 81,1 33,1 17,1 1,11 113,1 97,1 81,1 49,1 17,1 1,11 97,2 81,1 49,1 17,1 1,10 97,2 81,1
49,1 17,2 1,129 17,2 1,14 17,2 1,15 33,1 17,2 1,15 81,1 97,1 17,1 1,15 97,2 17,2 1,13 97,2 49,1
17,1 1,13 97,2 65,1 17,1 1,13 97,2 81,1 17,1 1,12 97,2 81,1 33,1 17,1 1,11 97,2 81,1 33,1 17,1
1,11 97,2 81,1 49,1 17,1 1,11 97,2 81,1 49,1 17,1 1,10 97,2 81,1 49,1 17,2 1,114 17,2 1,13 17,2
1,14 17,3 1,14 81,1 161,1 17,1 1,15 97,1 129,1 17,2 1,14 113,1 129,1 65,1 17,1 1,14 113,2 81,1
17,1 1,13 113,2 81,1 17,1 1,13 113,2 81,1 33,1 17,1 1,12 113,2 81,1 49,1 17,1 1,11 113,2 97,1
49,1 17,1 1,11 113,1 97,1 81,1 65,1 17,2 1,10 113,1 97,1 81,1 65,1 33,1 17,1 1,115 17,2 1,13
17,2 1,14 33,1 17,2 1,14 81,1 97,1 17,1 1,15 97,1 113,1 33,1 17,1 1,14 97,1 113,1 49,1 17,1 1,14
97,1 113,1 81,1 17,1 1,13 113,2 81,1 17,2 1,12 113,2 81,1 33,1 17,1 1,12 113,1 97,1 81,1 49,1
17,1 1,12 97,2 81,1 49,1 17,1 1,11 97,2 81,1 49,1 17,2 1,10 97,2 81,1 65,1 33,1 17,1 1,102 17,1
1,12 17,2 1,13 17,3 1,13 81,1 161,1 17,1 1,14 97,1 129,1 33,1 17,1 1,14 113,1 129,1 65,1 17,1
1,14 113,1 129,1 81,1 17,1 1,14 113,2 97,1 17,2 1,13 113,2 97,1 33,1 17,1 1,12 113,2 97,1 49,1
17,1 1,12 113,2 97,1 65,1 17,1 1,12 113,2 97,1 65,1 33,1 17,1 1,11 113,2 97,1 65,1 33,1 17,1
1,10 113,1 97,2 65,1 33,1 17,1 1,101 17,2 1,12 17,2 1,13 17,3 1,13 65,1 97,1 17,1 1,14 97,1
113,1 33,1 17,1 1,14 97,1 113,1 65,1 17,1 1,14 97,1 113,1 81,1 17,1 1,14 113,2 81,1 17,2 1,13
113,2 81,1 33,1 17,1 1,13 113,2 97,1 49,1 17,1 1,12 113,2 97,1 65,1 17,2 1,11 113,1 97,2 65,1
33,1 17,1 1,11 113,1 97,2 65,1 33,1 17,1 1,10 97,2 81,1 65,1 33,1 17,1 1,89 17,1 1,11 17,2 1,12
17,3 1,12 81,1 177,1 17,1 1,13 97,1 145,1 33,1 17,1 1,13 113,1 129,1 81,1 17,1 1,14 113,1 129,1
97,1 17,1 1,15 113,1 129,1 97,1 33,1 17,1 1,13 113,2 97,1 49,1 17,1 1,13 113,2 97,1 65,1 17,1
1,13 113,2 97,1 65,1 17,2 1,12 113,2 97,1 65,1 33,1 17,1 1,11 113,2 97,1 65,1 33,1 17,1 1,11
113,2 97,1 81,1 49,1 17,1 1,90 17,1 1,11 17,2 1,12 17,3 1,12 65,1 113,1 17,1 1,13 81,1 113,1
33,1 17,1 1,13 97,1 113,1 65,1 17,1 1,14 97,1 113,1 81,1 17,1 1,15 113,2 97,1 33,1 17,1 1,14
113,2 97,1 49,1 17,1 1,13 113,2 97,1 49,1 17,1 1,13 113,2 97,1 65,1 17,2 1,12 113,2 97,1 65,1
33,1 17,1 1,11 113,2 97,1 65,1 33,1 17,1 1,11 113,2 97,1 65,1 49,1 17,1 1,78 17,1 1,10 17,2 1,11
17,3 1,11 65,1 177,1 17,1 1,12 97,1 145,1 33,1 17,1 1,12 113,1 129,1 97,1 17,1 1,13 113,1 129,1
97,1 17,1 1,14 113,1 129,1 97,1 33,1 17,1 1,14 113,1 129,1 97,1 49,1 17,1 1,14 113,1 129,1 113,1
65,1 17,1 1,14 113,2 97,1 65,1 33,1 17,1 1,12 113,2 97,1 81,1 33,1 17,1 1,12 113,2 97,1 81,1
49,1 17,1 1,12 113,2 97,1 81,1 49,1 17,2 1,10 113,2 97,1 81,1 49,1 17,2 1,77 17,1 1,10 17,2 1,11
17,3 1,11 65,1 113,1 17,1 1,12 81,1 113,1 33,1 17,1 1,12 97,1 113,1 81,1 17,1 1,13 113,2 97,1
17,1 1,14 113,2 97,1 33,1 17,1 1,14 113,2 97,1 49,1 17,1 1,14 113,2 97,1 65,1 17,1 1,14 113,2
97,1 65,1 33,1 17,1 1,12 113,2 97,1 65,1 33,1 17,1 1,12 113,2 97,1 81,1 49,1 17,1 1,12 113,2
97,1 81,1 49,1 17,2 1,11 113,2 97,1 81,1 49,1 33,1 17,1 1,66 17,1 1,9 17,2 1,10 17,3 1,10 65,1
193,1 17,1 1,11 97,1 145,1 49,1 17,1 1,11 113,1 145,1 97,1 17,1 1,12 113,1 129,1 113,1 17,2 1,12
113,1 129,1 113,1 33,1 17,1 1,13 113,1 129,1 113,1 65,1 17,1 1,14 113,1 129,1 113,1 65,1 17,2
1,13 113,1 129,1 113,1 81,1 33,1 17,1 1,13 113,3 81,1 49,1 17,1 1,13 113,3 81,1 49,1 17,1 1,13
113,3 81,1 49,1 17,2 1,11 113,2 97,1 81,1 65,1 33,1 17,1 1,67 17,1 1,9 17,2 1,10 17,3 1,10 49,1
113,1 17,1 1,11 81,1 129,1 49,1 17,1 1,11 97,1 129,1 81,1 17,1 1,12 113,1 129,1 97,1 17,2 1,12
113,1 129,1 97,1 33,1 17,1 1,13 113,1 129,1 97,1 65,1 17,1 1,14 113,2 97,1 65,1 17,2 1,13 113,2
97,1 81,1 33,1 17,1 1,13 113,2 97,1 81,1 49,1 17,1 1,13 113,2 97,1 81,1 49,1 17,1 1,13 113,2
97,1 81,1 49,1 17,2 1,11 113,2 97,1 81,1 65,1 33,1 17,1 1,57 17,1 1,8 17,2 1,9 17,3 1,9 49,1
193,1 17,1 1,10 97,1 161,1 65,1 17,1 1,10 113,1 145,1 113,1 17,1 1,11 113,1 145,1 113,1 17,2
1,11 113,1 129,1 113,1 49,1 17,1 1,12 113,1 129,1 113,1 65,1 17,1 1,13 113,1 129,1 113,1 81,1
17,2 1,13 129,2 113,1 81,1 33,1 17,1 1,14 113,1 129,1 113,1 81,1 49,1 17,1 1,14 113,1 129,1
113,1 81,1 49,1 17,2 1,12 113,3 97,1 65,1 33,1 17,1 1,12 113,3 97,1 65,1 33,1 17,1 1,12 113,3
97,1 65,1 49,1 17,1 1,57 17,1 1,8 17,2 1,9 17,3 1,9 49,1 113,1 17,1 1,10 81,1 129,1 49,1 17,1
1,10 97,1 129,1 97,1 17,1 1,11 113,1 129,1 97,1 17,2 1,11 113,1 129,1 113,1 49,1 17,1 1,12 113,1
129,1 113,1 65,1 17,1 1,13 113,1 129,1 113,1 81,1 17,2 1,13 113,1 129,1 113,1 81,1 33,1 17,1
1,14 113,3 81,1 49,1 17,1 1,14 113,3 81,1 49,1 17,2 1,12 113,3 81,1 65,1 33,1 17,1 1,12 113,3
81,1 65,1 33,1 17,1 1,12 113,2 97,1 81,1 65,1 49,1 17,1 1,48 17,1 1,7 17,2 1,8 17,3 1,8 49,1
209,1 17,1 1,9 81,1 161,1 97,1 17,1 1,9 113,1 145,1 113,1 17,1 1,10 113,1 145,1 129,1 17,2 1,10
113,1 145,1 129,1 49,1 17,1 1,11 129,3 81,1 17,1 1,12 129,2 113,1 81,1 33,1 17,1 1,12 129,2
113,1 97,1 49,1 17,1 1,13 129,2 113,1 97,1 49,1 17,1 1,14 129,2 113,1 97,1 65,1 17,2 1,13 129,2
113,1 97,1 65,1 33,1 17,1 1,13 113,1 129,1 113,1 97,1 65,1 49,1 17,1 1,12 113,3 97,1 81,1 49,1
17,2 1,11 113,3 97,1 81,1 49,1 17,2 1,48 17,1 1,7 17,2 1,8 17,3 1,8 49,1 129,1 17,1 1,9 81,1
129,1 65,1 17,1 1,9 97,1 129,1 97,1 17,1 1,10 113,1 129,1 113,1 33,1 17,1 1,10 113,1 129,1 113,1
49,1 17,1 1,11 113,1 129,1 113,1 65,1 17,1 1,12 113,1 129,1 113,1 81,1 33,1 17,1 1,12 113,1
129,1 113,1 81,1 49,1 17,1 1,13 113,1 129,1 113,1 81,1 49,1 17,1 1,14 113,1 129,1 113,1 97,1
65,1 33,1 17,1 1,13 113,3 97,1 65,1 33,1 17,1 1,13 113,3 97,1 65,1 49,1 17,1 1,13 113,3 97,1
65,1 49,1 17,2 1,40 17,1 1,6 17,2 1,7 17,3 1,7 33,1 209,1 17,1 1,8 81,1 161,1 113,1 17,1 1,8
97,1 161,1 129,1 17,1 1,9 113,1 145,1 129,1 33,1 17,1 1,9 113,1 145,1 129,1 65,1 17,1 1,10 129,1
145,1 129,1 81,1 17,2 1,10 129,1 145,1 129,1 97,1 33,1 17,1 1,11 129,3 97,1 49,1 17,1 1,12 129,3
97,1 65,1 17,2 1,12 129,3 97,1 65,1 33,1 17,1 1,13 129,2 113,1 97,1 81,1 33,1 17,1 1,14 129,2
113,1 97,1 81,1 49,1 17,1 1,13 129,2 113,1 97,1 81,1 49,1 17,2 1,12 129,2 113,1 97,1 81,1 65,1
33,1 17,1 1,41 17,1 1,6 17,2 1,7 17,3 1,7 33,1 129,1 17,1 1,8 81,1 129,1 81,1 17,1 1,8 97,1
129,1 113,1 17,1 1,9 113,1 129,1 113,1 33,1 17,1 1,9 113,1 129,1 113,1 65,1 17,1 1,10 113,1
129,1 113,1 81,1 17,2 1,10 113,1 129,1 113,1 81,1 33,1 17,1 1,11 113,1 129,1 113,1 97,1 49,1
17,1 1,12 129,2 113,1 97,1 65,1 17,2 1,12 129,2 113,1 97,1 65,1 33,1 17,1 1,13 113,1 129,1 113,1
97,1 65,1 33,1 17,1 1,14 113,1 129,1 113,1 97,1 81,1 49,1 17,2 1,12 113,3 97,1 81,1 49,1 17,2
1,12 113,3 97,1 81,1 49,1 33,1 17,1 1,40 17,2 1,6 17,3 1,6 33,1 225,1 17,1 1,7 81,1 177,1 129,1
17,1 1,7 97,1 161,1 129,1 17,1 1,8 113,1 161,1 129,1 33,1 17,1 1,8 129,1 145,1 129,1 65,1 17,1
1,9 129,1 145,1 129,1 97,1 17,2 1,9 129,1 145,1 129,1 97,1 33,1 17,1 1,10 129,1 145,1 129,1 97,1
65,1 17,1 1,11 129,1 145,1 129,1 97,1 65,1 17,2 1,11 129,3 97,1 81,1 33,1 17,1 1,12 129,3 97,1
81,1 49,1 17,1 1,13 129,3 113,1 81,1 49,1 17,2 1,13 129,2 113,1 97,1 81,1 65,1 33,1 17,1 1,13
129,2 113,1 97,1 81,1 65,1 33,1 17,1 1,13 129,2 113,1 97,1 81,1 65,1 49,1 17,1 1,34 17,1 1,5
17,3 1,5 17,3 1,6 33,1 129,1 17,2 1,6 81,1 145,1 81,1 17,1 1,7 97,1 145,1 113,1 17,1 1,8 113,1
145,1 113,1 33,1 17,1 1,8 113,1 145,1 129,1 65,1 17,1 1,9 113,1 129,2 81,1 17,2 1,9 129,3 97,1
33,1 17,1 1,10 129,3 97,1 49,1 17,1 1,11 129,3 97,1 65,1 17,2 1,11 129,3 97,1 81,1 33,1 17,1
1,12 129,2 113,1 97,1 81,1 49,1 17,1 1,13 129,2 113,1 97,1 81,1 49,1 17,2 1,13 129,2 113,1 97,1
81,1 65,1 33,1 17,1 1,13 129,2 113,1 97,1 81,1 65,1 33,1 17,1 1,35 17,1 1,5 17,3 1,5 33,1 225,1
17,1 1,6 81,1 177,1 145,1 17,1 1,6 97,1 161,1 145,1 17,1 1,7 113,1 161,1 145,1 49,1 17,1 1,7
129,1 161,1 145,1 81,1 17,1 1,8 129,1 145,2 97,1 33,1 17,1 1,8 129,1 145,2 97,1 49,1 17,1 1,9
129,1 145,1 129,1 113,1 65,1 17,1 1,10 129,1 145,1 129,1 113,1 81,1 33,1 17,1 1,10 129,1 145,1
129,1 113,1 81,1 49,1 17,1 1,11 129,3 113,1 81,1 49,1 17,2 1,11 129,3 113,1 81,1 65,1 33,1 17,1
1,12 129,3 113,1 97,1 65,1 33,1 17,1 1,13 129,3 113,1 97,1 65,1 49,1 17,1 1,13 129,3 113,1 97,1
65,1 49,1 17,2 1,28 17,1 1,4 17,3 1,4 17,3 1,5 33,1 129,1 17,2 1,5 65,1 145,1 97,1 17,1 1,6 97,1
145,1 113,1 17,1 1,7 113,1 145,1 129,1 49,1 17,1 1,7 113,1 145,1 129,1 81,1 17,1 1,8 113,1 145,1
129,1 81,1 33,1 17,1 1,8 129,1 145,1 129,1 97,1 49,1 17,1 1,9 129,1 145,1 129,1 97,1 65,1 17,2
1,9 129,3 97,1 65,1 33,1 17,1 1,10 129,3 113,1 81,1 49,1 17,1 1,11 129,3 113,1 81,1 49,1 17,2
1,11 129,3 113,1 81,1 65,1 33,1 17,1 1,12 129,3 113,1 81,1 65,1 33,1 17,1 1,13 129,2 113,2 97,1
65,1 49,1 17,1 1,13 129,2 113,2 97,1 65,1 49,1 17,2 1,28 17,1 1,4 17,3 1,4 17,1 241,1 17,2 1,4
65,1 177,1 161,1 17,1 1,5 97,1 161,1 145,1 17,1 1,6 113,1 161,1 145,1 49,1 17,1 1,6 129,1 161,1
145,1 97,1 17,1 1,7 129,1 161,1 145,1 97,1 33,1 17,1 1,7 129,1 145,2 113,1 49,1 17,1 1,8 129,1
145,2 113,1 65,1 17,2 1,8 129,1 145,2 113,1 81,1 33,1 17,1 1,9 129,1 145,1 129,1 113,1 81,1 49,1
17,1 1,10 129,1 145,1 129,1 113,1 97,1 65,1 17,2 1,10 129,1 145,1 129,1 113,1 97,1 65,1 33,1
17,1 1,11 129,3 113,1 97,1 65,1 33,1 17,1 1,12 129,3 113,1 97,1 81,1 49,1 17,2 1,12 129,3 113,1
97,1 81,1 49,1 33,1 17,1 1,13 129,3 113,1 97,1 81,1 65,1 33,1 17,1 1,24 17,1 1,4 17,2 1,3 17,3
1,4 33,1 145,1 17,2 1,4 65,1 145,1 97,1 17,1 1,5 97,1 145,1 129,1 17,2 1,5 113,1 145,1 129,1
49,1 17,1 1,6 113,1 145,1 129,1 81,1 17,1 1,7 113,1 145,1 129,1 97,1 33,1 17,1 1,7 129,1 145,1
129,1 97,1 49,1 17,1 1,8 129,1 145,1 129,1 113,1 65,1 17,2 1,8 129,1 145,1 129,1 113,1 81,1 33,1
17,1 1,9 129,1 145,1 129,1 113,1 81,1 49,1 17,1 1,10 129,3 113,1 81,1 65,1 17,2 1,10 129,3 113,1
97,1 65,1 33,1 17,1 1,11 129,3 113,1 97,1 65,1 33,1 17,1 1,12 129,3 113,1 97,1 81,1 49,1 17,2
1,12 129,3 113,1 97,1 81,1 49,1 33,1 17,1 1,13 129,3 113,1 97,1 81,1 65,1 33,1 17,1 1,24 17,1
1,3 17,3 1,3 17,1 241,1 17,2 1,3 65,1 177,2 17,1 1,4 97,1 177,1 161,1 17,2 1,4 113,1 161,2 65,1
17,1 1,5 129,1 161,1 145,1 97,1 17,1 1,6 129,1 161,1 145,1 113,1 33,1 17,1 1,6 129,1 161,1 145,1
113,1 65,1 17,1 1,7 129,1 145,2 113,1 81,1 17,2 1,7 129,1 145,2 113,1 81,1 49,1 17,1 1,8 129,1
145,2 113,1 97,1 49,1 17,1 1,9 129,1 145,2 113,1 97,1 65,1 33,1 17,1 1,9 129,1 145,1 129,1 113,1
97,1 81,1 33,1 17,1 1,10 129,1 145,1 129,1 113,1 97,1 81,1 49,1 17,1 1,11 129,1 145,1 129,1
113,1 97,1 81,1 49,1 17,2 1,11 129,3 113,1 97,1 81,1 65,1 33,1 17,1 1,12 129,3 113,1 97,1 81,1
65,1 33,1 17,1 1,13 129,3 113,1 97,1 81,1 65,1 49,1 17,2 1,19 17,1 1,3 17,2 1,2 17,3 1,3 17,1
145,1 17,2 1,3 65,1 145,1 113,1 17,1 1,4 97,1 145,1 129,1 17,2 1,4 113,1 145,2 65,1 17,1 1,5
113,1 145,2 97,1 17,2 1,5 129,1 145,2 97,1 33,1 17,1 1,6 129,1 145,2 113,1 65,1 17,1 1,7 129,1
145,2 113,1 81,1 33,1 17,1 1,7 129,1 145,1 129,1 113,1 81,1 49,1 17,1 1,8 129,1 145,1 129,1
113,1 97,1 49,1 17,2 1,8 129,1 145,1 129,1 113,1 97,1 65,1 33,1 17,1 1,9 129,1 145,1 129,1 113,1
97,1 65,1 33,1 17,1 1,10 129,3 113,1 97,1 81,1 49,1 17,2 1,10 129,3 113,1 97,1 81,1 49,1 17,2
1,11 129,3 113,1 97,1 81,1 65,1 33,1 17,1 1,12 129,3 113,1 97,1 81,1 65,1 33,1 17,1 1,20 17,1
1,2 17,3 1,2 17,1 241,1 17,2 1,2 65,1 193,2 17,1 1,3 97,1 177,1 161,1 17,2 1,3 113,1 161,2 81,1
17,1 1,4 129,1 161,2 97,1 17,2 1,4 129,1 161,2 113,1 49,1 17,1 1,5 129,1 161,1 145,1 113,1 65,1
17,1 1,6 129,1 161,1 145,1 129,1 81,1 33,1 17,1 1,6 129,1 145,2 129,1 97,1 49,1 17,1 1,7 145,3
129,1 97,1 65,1 17,2 1,7 145,3 129,1 97,1 65,1 33,1 17,1 1,8 129,1 145,2 129,1 113,1 81,1 49,1
17,1 1,9 129,1 145,2 129,1 113,1 81,1 49,1 17,2 1,9 129,1 145,1 129,2 113,1 81,1 65,1 33,1 17,1
1,10 129,1 145,1 129,2 113,1 81,1 65,1 33,1 17,1 1,11 129,1 145,1 129,1 113,2 97,1 65,1 49,1
17,2 1,11 129,3 113,2 97,1 65,1 49,1 17,2 1,16 17,1 1,2 17,2 1,1 17,3 1,2 17,1 145,1 17,2 1,2
65,1 161,1 129,1 17,1 1,3 97,1 161,1 145,1 17,2 1,3 113,1 161,1 145,1 65,1 17,1 1,4 113,1 161,1
145,1 97,1 17,2 1,4 129,1 145,2 113,1 49,1 17,1 1,5 129,1 145,2 113,1 65,1 17,1 1,6 129,1 145,2
113,1 81,1 33,1 17,1 1,6 129,1 145,2 113,1 97,1 49,1 17,1 1,7 129,1 145,2 129,1 97,1 65,1 17,2
1,7 129,1 145,2 129,1 97,1 65,1 33,1 17,1 1,8 129,1 145,1 129,2 97,1 81,1 49,1 17,1 1,9 129,1
145,1 129,1 113,1 97,1 81,1 49,1 17,2 1,9 129,1 145,1 129,1 113,1 97,1 81,1 65,1 33,1 17,1 1,10
129,3 113,1 97,1 81,1 65,1 33,1 17,1 1,11 129,3 113,1 97,1 81,1 65,1 49,1 17,2 1,11 129,3 113,1
97,2 65,1 49,1 17,2 1,16 17,1 1,1 17,3 1,1 17,1 241,1 17,2 1,1 65,1 193,1 209,1 17,1 1,2 97,1
177,2 17,2 1,2 113,1 177,1 161,1 81,1 17,1 1,3 129,1 161,2 113,1 17,2 1,3 129,1 161,2 129,1 49,1
17,1 1,4 129,1 161,2 129,1 81,1 17,2 1,4 129,1 161,2 129,1 97,1 33,1 17,1 1,5 145,1 161,1 145,1
129,1 97,1 65,1 17,1 1,6 145,1 161,1 145,1 129,1 113,1 65,1 17,2 1,6 145,3 129,1 113,1 81,1 33,1
17,1 1,7 145,3 129,1 113,1 81,1 49,1 17,1 1,8 145,3 129,1 113,1 97,1 65,1 17,2 1,8 145,3 129,1
113,1 97,1 65,1 33,1 17,1 1,9 145,3 129,1 113,1 97,1 65,1 49,1 17,1 1,10 145,2 129,2 113,1 97,1
81,1 49,1 17,2 1,10 129,1 145,1 129,2 113,1 97,1 81,1 49,1 33,1 17,1 1,11 129,1 145,1 129,2
113,1 97,1 81,1 65,1 33,1 17,1 1,14 17,1 1,1 17,5 1,1 17,1 145,1 17,2 1,1 65,1 161,1 129,1 17,1
1,2 81,1 161,1 145,1 17,2 1,2 113,1 161,1 145,1 81,1 17,1 1,3 113,1 161,1 145,1 97,1 17,2 1,3
129,1 161,1 145,1 113,1 49,1 17,1 1,4 129,1 161,1 145,1 113,1 81,1 17,2 1,4 129,1 161,1 145,1
129,1 97,1 33,1 17,1 1,5 129,1 145,2 129,1 97,1 65,1 17,1 1,6 129,1 145,2 129,1 97,1 65,1 33,1
17,1 1,6 129,1 145,2 129,1 113,1 81,1 33,1 17,1 1,7 129,1 145,2 129,1 113,1 81,1 49,1 17,2 1,7
129,1 145,2 129,1 113,1 81,1 65,1 33,1 17,1 1,8 129,1 145,2 129,1 113,1 97,1 65,1 33,1 17,1 1,9
129,1 145,1 129,2 113,1 97,1 65,1 49,1 17,2 1,9 129,1 145,1 129,2 113,1 97,1 81,1 49,1 17,2 1,10
129,4 113,1 97,1 81,1 49,1 33,1 17,1 1,13 17,5 241,1 17,2 49,1 193,1 225,1 17,1 1,1 97,1 177,2
17,2 1,1 113,1 177,2 97,1 17,1 1,2 129,1 177,1 161,1 113,1 17,2 1,2 129,1 161,2 129,1 65,1 17,1
1,3 129,1 161,2 129,1 81,1 17,2 1,3 145,1 161,2 129,1 97,1 49,1 17,1 1,4 145,1 161,2 129,1 113,1
65,1 17,1 1,5 145,1 161,2 129,1 113,1 81,1 33,1 17,1 1,5 145,1 161,1 145,1 129,1 113,1 81,1 49,1
17,1 1,6 145,1 161,1 145,1 129,1 113,1 97,1 65,1 17,2 1,6 145,3 129,1 113,1 97,1 65,1 33,1 17,1
1,7 145,3 129,1 113,1 97,1 81,1 49,1 17,1 1,8 145,3 129,1 113,1 97,1 81,1 49,1 17,2 1,8 145,3
129,1 113,1 97,1 81,1 49,1 33,1 17,1 1,9 145,3 129,1 113,1 97,1 81,1 65,1 33,1 17,1 1,10 145,2
129,2 113,1 97,1 81,1 65,1 33,1 17,2 1,12 17,5 161,1 17,2 49,1 161,1 145,1 17,1 1,1 81,1 161,1
145,1 33,1 17,1 1,1 113,1 161,2 81,1 17,1 1,2 113,1 161,2 113,1 33,1 17,1 1,2 129,1 161,2 129,1
65,1 17,1 1,3 129,1 161,2 129,1 81,1 17,2 1,3 129,1 161,1 145,1 129,1 97,1 49,1 17,1 1,4 129,1
161,1 145,1 129,1 97,1 65,1 17,2 1,4 145,1 161,1 145,1 129,1 113,1 81,1 33,1 17,1 1,5 145,3
129,1 113,1 81,1 49,1 17,1 1,6 145,3 129,1 113,1 97,1 65,1 17,2 1,6 145,3 129,1 113,1 97,1 65,1
33,1 17,1 1,7 145,3 129,1 113,1 97,1 81,1 49,1 17,1 1,8 145,3 129,1 113,1 97,1 81,1 49,1 17,2
1,8 145,3 129,1 113,1 97,1 81,1 65,1 33,1 17,1 1,9 145,2 129,2 113,1 97,1 81,1 65,1 33,1 17,1
1,10 129,1 145,1 129,2 113,1 97,1 81,1 65,1 49,1 17,2 1,11 17,3 241,1 17,1 49,1 193,1 225,1 17,1
81,1 193,2 33,1 17,1 113,1 177,2 97,1 17,1 1,1 129,1 177,2 129,1 33,1 17,1 1,1 129,1 177,1 161,1
129,1 65,1 17,1 1,2 129,1 177,1 161,1 145,1 97,1 17,2 1,2 145,1 161,2 145,1 113,1 49,1 17,1 1,3
145,1 161,2 145,1 113,1 65,1 17,2 1,3 145,1 161,2 145,1 113,1 81,1 33,1 17,1 1,4 145,1 161,2
145,1 113,1 97,1 49,1 17,1 1,5 145,1 161,2 145,1 129,1 97,1 65,1 17,2 1,5 145,1 161,1 145,2
129,1 97,1 81,1 33,1 17,1 1,6 145,1 161,1 145,1 129,2 97,1 81,1 49,1 17,1 1,7 145,3 129,2 113,1
81,1 49,1 17,2 1,7 145,3 129,2 113,1 81,1 65,1 33,1 17,1 1,8 145,3 129,1 113,2 97,1 65,1 33,1
17,1 1,9 145,3 129,1 113,2 97,1 65,1 49,1 17,2 1,9 145,3 129,1 113,2 97,1 81,1 49,1 33,1 17,1
1,11 17,3 161,1 33,1 49,1 161,1 145,1 17,1 81,1 161,2 33,1 17,1 97,1 161,2 97,1 17,1 1,1 113,1
161,2 113,1 33,1 17,1 1,1 129,1 161,2 129,1 65,1 17,1 1,2 129,1 161,2 129,1 97,1 33,1 17,1 1,2
129,1 161,2 129,1 97,1 49,1 17,1 1,3 145,1 161,2 129,1 113,1 65,1 17,2 1,3 145,1 161,1 145,1
129,1 113,1 81,1 33,1 17,1 1,4 145,1 161,1 145,1 129,1 113,1 97,1 49,1 17,1 1,5 145,1 161,1
145,1 129,1 113,1 97,1 65,1 33,1 17,1 1,5 145,3 129,1 113,1 97,1 81,1 33,1 17,1 1,6 145,3 129,1
113,1 97,1 81,1 49,1 17,2 1,6 145,3 129,1 113,1 97,1 81,1 65,1 33,1 17,1 1,7 145,3 129,1 113,1
97,1 81,1 65,1 33,1 17,1 1,8 145,3 129,1 113,2 81,1 65,1 49,1 17,2 1,8 145,3 129,1 113,2 97,1
65,1 49,1 17,2 1,9 145,2 129,2 113,2 97,1 81,1 49,1 33,1 17,1 1,478 97,376 129,1 97,9 129,1 97,9
145,1 97,8 145,1 97,8 161,1 97,7 129,1 97,7 113,1 97,418 129,1 97,10 145,1 97,10 145,1 97,9
145,1 97,9 161,1 97,8 161,1 97,8 145,1 97,7 129,1 97,6 129,1 97,6 113,1 97,385 113,1 97,12 129,1
97,11 129,1 97,11 145,1 97,10 145,1 97,10 161,1 97,9 161,1 97,8 161,1 97,8 145,1 97,7 145,1 97,7
129,1 97,6 129,1 97,378 113,1 97,13 129,1 97,12 129,1 97,12 145,1 97,11 145,1 97,10 161,1 97,10
161,1 97,9 161,1 97,9 161,1 97,8 161,1 97,8 145,1 97,7 145,1 97,7 129,1 97,6 129,1 97,6 113,1
97,353 113,1 97,14 129,1 97,13 129,1 97,12 145,1 97,12 145,1 97,11 161,1 113,1 97,10 161,1 113,1
97,9 161,1 113,1 97,9 161,1 113,1 97,8 161,1 113,1 97,8 161,1 97,8 145,1 97,8 145,1 97,7 145,1
97,6 129,1 97,6 113,1 97,5 113,1 97,338 113,1 97,15 113,1 97,14 129,1 97,13 129,1 113,1 97,12
145,1 113,1 97,11 145,1 113,1 97,11 161,1 113,1 97,10 161,1 113,1 97,10 161,1 113,1 97,9 161,1
113,1 97,9 161,1 113,1 97,8 161,1 113,1 97,7 161,1 113,1 97,7 145,1 97,7 145,1 97,7 129,1 97,6
129,1 97,6 113,1 97,5 113,1 97,336 113,1 97,15 129,1 97,14 129,1 113,1 97,13 145,1 113,1 97,12
145,1 113,1 97,12 161,1 129,1 97,11 161,1 129,1 97,11 161,1 129,1 97,10 161,1 129,1 97,9 161,1
129,1 97,9 161,1 129,1 97,8 161,1 113,1 97,8 161,1 113,1 97,7 145,1 113,1 97,7 145,1 97,7 145,1
97,7 129,1 97,6 129,1 97,6 113,1 97,322 113,1 97,16 129,1 97,15 129,1 113,1 97,14 145,1 113,1
97,13 145,1 129,1 97,13 161,1 129,1 97,12 161,1 129,1 97,11 161,1 129,1 97,11 161,1 129,1 97,10
161,1 129,1 97,10 161,1 129,1 97,9 161,1 129,1 97,9 161,1 129,1 97,8 161,1 129,1 97,8 161,1
113,1 97,7 145,1 113,1 97,7 145,1 113,1 97,6 145,1 97,6 129,1 97,6 129,1 97,5 113,1 97,296 113,1
97,17 113,2 97,15 129,1 113,1 97,15 129,1 113,1 97,14 145,1 129,1 97,14 145,1 129,1 97,13 161,1
129,1 97,12 161,1 129,1 97,12 161,1 129,1 97,11 161,1 129,1 97,11 161,1 129,1 97,10 161,1 129,1
97,10 161,1 129,1 97,9 161,1 129,1 97,9 161,1 129,1 97,8 161,1 129,1 97,7 145,1 113,1 97,7 145,1
113,1 97,6 145,1 113,1 97,6 129,1 97,6 129,1 97,6 113,1 97,5 113,1 97,274 113,1 97,18 113,1
97,17 129,1 113,1 97,16 129,1 113,1 97,15 145,1 129,1 97,14 145,1 129,1 97,14 161,1 129,1 97,13
161,1 129,1 113,1 97,12 161,1 145,1 113,1 97,11 177,1 145,1 113,1 97,11 161,1 145,1 113,1 97,10
161,1 145,1 113,1 97,10 161,1 145,1 113,1 97,9 161,1 145,1 97,9 161,1 129,1 97,9 161,1 129,1
97,8 161,1 129,1 97,8 161,1 129,1 97,7 145,1 113,1 97,7 145,1 113,1 97,6 145,1 113,1 97,6 129,1
97,6 129,1 97,6 113,1 97,276 113,1 97,18 129,1 113,1 97,17 129,1 113,1 97,16 145,1 129,1 97,15
145,1 129,1 97,15 161,1 129,1 113,1 97,13 161,1 129,1 113,1 97,13 161,1 145,1 113,1 97,12 177,1
145,1 113,1 97,12 177,1 145,1 113,1 97,11 161,1 145,1 113,1 97,11 177,1 145,1 113,1 97,10 161,1
145,1 113,1 97,9 161,1 145,1 113,1 97,9 161,1 145,1 113,1 97,8 161,1 129,1 113,1 97,8 161,1
129,1 97,8 161,1 129,1 97,8 145,1 129,1 97,7 145,1 113,1 97,7 145,1 113,1 97,6 129,1 113,1 97,5
129,1 97,258 113,1 97,19 113,2 97,18 129,1 113,1 97,17 129,2 97,16 145,1 129,1 97,16 145,1 129,1
113,1 97,14 161,1 129,1 113,1 97,14 161,1 145,1 113,1 97,13 177,1 145,1 113,1 97,13 177,1 145,1
113,1 97,12 177,1 145,1 113,1 97,11 177,1 145,1 113,1 97,11 177,1 145,1 113,1 97,10 161,1 145,1
113,1 97,10 161,1 145,1 113,1 97,9 161,1 145,1 113,1 97,9 161,1 145,1 113,1 97,8 161,1 129,1
113,1 97,8 161,1 129,1 97,8 145,1 129,1 97,7 145,1 129,1 97,7 145,1 113,1 97,6 145,1 113,1 97,6
129,1 97,237 113,1 97,20 113,2 97,19 129,1 113,1 97,18 129,2 97,17 145,1 129,1 113,1 97,16 145,1
129,1 113,1 97,15 161,1 129,1 113,1 97,15 161,1 145,1 113,1 97,14 161,1 145,1 113,1 97,14 177,1
145,1 129,1 97,13 177,1 145,1 129,1 97,12 177,1 145,1 129,1 97,12 177,1 145,1 129,1 97,11 177,1
145,1 129,1 97,11 177,1 145,1 129,1 97,10 161,1 145,1 129,1 97,10 161,1 145,1 113,1 97,9 161,1
145,1 113,1 97,9 161,1 145,1 113,1 97,8 161,1 129,1 113,1 97,7 161,1 129,1 113,1 97,7 145,1
129,1 97,7 145,1 129,1 97,7 145,1 113,1 97,6 129,1 113,1 97,237 113,2 97,20 113,2 97,19 129,1
113,1 97,18 129,2 113,1 97,17 145,1 129,1 113,1 97,16 145,1 129,1 113,1 97,16 161,1 145,1 113,1
97,15 161,1 145,1 129,1 97,15 177,1 145,1 129,1 97,14 177,1 145,1 129,1 97,13 177,1 145,1 129,1
97,13 177,1 145,1 129,1 97,12 177,1 145,1 129,1 97,12 177,1 145,1 129,1 97,11 177,1 145,1 129,1
97,11 177,1 145,1 129,1 97,10 161,1 145,1 129,1 97,9 161,1 145,1 129,1 97,9 161,1 145,1 113,1
97,8 161,1 145,1 113,1 97,8 161,1 129,1 113,1 97,7 161,1 129,1 113,1 97,7 145,1 129,1 97,7 145,1
129,1 97,217 113,2 97,19 113,2 97,20 129,1 113,1 97,19 129,2 113,1 97,18 145,1 129,1 113,1 97,17
145,1 129,1 113,1 97,17 161,1 145,1 113,1 97,16 161,1 145,1 129,1 97,15 177,1 145,1 129,1 97,15
177,1 145,1 129,1 97,14 177,1 145,1 129,1 97,14 177,1 145,1 129,1 97,13 177,1 145,1 129,1 97,13
177,1 161,1 129,1 97,12 177,1 161,1 129,1 97,12 177,1 161,1 129,1 97,11 177,1 145,1 129,1 97,10
161,1 145,1 129,1 97,10 161,1 145,1 129,1 97,9 161,1 145,1 129,1 97,9 161,1 145,1 113,1 97,8
161,1 145,1 113,1 97,8 161,1 129,1 113,1 97,7 145,1 129,1 113,1 97,7 145,1 129,1 97,217 113,2
97,19 113,2 97,20 129,2 113,1 97,19 145,1 129,1 113,1 97,18 145,1 129,1 113,1 97,18 145,2 113,1
97,17 161,1 145,1 129,1 97,16 161,1 145,1 129,1 97,16 177,1 145,1 129,1 97,15 177,1 145,1 129,1
113,1 97,14 177,1 145,1 129,1 113,1 97,13 177,1 161,1 129,1 113,1 97,13 177,1 161,1 129,1 113,1
97,12 177,1 161,1 129,1 113,1 97,12 177,1 161,1 129,1 113,1 97,11 177,1 161,1 129,1 113,1 97,10
177,1 161,1 129,1 113,1 97,10 177,1 161,1 129,1 113,1 97,9 161,1 145,1 129,1 97,10 161,1 145,1
129,1 97,9 161,1 145,1 129,1 97,9 161,1 145,1 129,1 97,8 161,1 145,1 113,1 97,8 161,1 129,1
113,1 97,7 145,1 129,1 113,1 97,196 113,2 97,18 113,2 97,19 129,2 113,1 97,19 129,2 113,1 97,19
145,1 129,1 113,1 97,19 145,1 129,1 113,1 97,18 161,1 145,1 129,1 97,17 161,1 145,1 129,1 97,17
177,1 145,1 129,1 113,1 97,15 177,1 145,1 129,1 113,1 97,15 177,1 145,1 129,1 113,1 97,14 177,1
161,1 145,1 113,1 97,14 177,1 161,1 145,1 113,1 97,13 177,1 161,1 145,1 113,1 97,13 177,1 161,1
145,1 113,1 97,12 177,1 161,1 145,1 113,1 97,11 177,1 161,1 145,1 113,1 97,11 177,1 161,1 145,1
113,1 97,10 177,1 161,1 129,1 113,1 97,10 177,1 161,1 129,1 113,1 97,9 161,1 145,1 129,1 113,1
97,9 161,1 145,1 129,1 97,9 161,1 145,1 129,1 97,9 161,1 145,1 129,1 97,8 161,1 145,1 113,1
97,178 113,2 97,17 113,2 97,18 129,1 113,2 97,18 129,2 113,1 97,19 145,1 129,1 113,1 97,20 145,1
129,1 113,1 97,19 161,1 145,1 129,1 97,18 161,1 145,1 129,1 97,18 177,1 145,1 129,1 113,1 97,16
177,1 145,1 129,1 113,1 97,16 177,1 145,1 129,1 113,1 97,15 177,1 161,1 145,1 113,1 97,15 177,1
161,1 145,1 113,1 97,14 177,1 161,1 145,1 113,1 97,13 177,1 161,1 145,1 113,1 97,13 177,1 161,1
145,1 113,1 97,12 177,1 161,1 145,1 113,1 97,12 177,1 161,1 145,1 113,1 97,11 177,1 161,1 145,1
113,1 97,11 177,1 161,1 145,1 113,1 97,10 177,1 161,1 145,1 113,1 97,10 177,1 161,1 129,1 113,1
97,9 161,1 145,1 129,1 113,1 97,8 161,1 145,1 129,1 97,9 161,1 145,1 129,1 97,8 161,1 145,1
129,1 97,162 113,1 97,16 113,2 97,17 113,2 97,18 129,2 113,1 97,18 129,2 113,1 97,19 145,1 129,1
113,1 97,20 145,2 129,1 97,20 161,1 145,1 129,1 97,19 161,1 145,1 129,1 113,1 97,17 177,1 145,1
129,1 113,1 97,17 177,1 145,1 129,1 113,1 97,16 177,1 161,1 145,1 113,1 97,16 177,1 161,1 145,1
113,1 97,15 193,1 161,1 145,1 113,1 97,14 177,1 161,1 145,1 113,1 97,14 177,1 161,1 145,1 129,1
97,13 177,1 161,1 145,1 129,1 97,13 177,1 161,1 145,1 129,1 97,12 177,1 161,1 145,1 129,1 97,12
177,1 161,1 145,1 113,1 97,11 177,1 161,1 145,1 113,1 97,11 177,1 161,1 145,1 113,1 97,10 177,1
161,1 145,1 113,1 97,9 161,2 129,1 113,1 97,9 161,1 145,1 129,1 113,1 97,8 161,1 145,1 129,1
113,1 97,8 161,1 145,1 129,1 97,161 113,2 97,16 113,2 97,17 129,2 113,1 97,17 129,2 113,1 97,18
145,1 129,1 113,1 97,19 145,1 129,2 97,20 161,1 145,1 129,1 113,1 97,19 161,1 145,1 129,1 113,1
97,18 161,1 145,1 129,1 113,1 97,18 177,1 145,2 113,1 97,17 177,1 161,1 145,1 113,1 97,17 193,1
161,1 145,1 113,1 97,16 177,1 161,1 145,1 129,1 97,15 193,1 161,1 145,1 129,1 97,15 193,1 161,1
145,1 129,1 97,14 177,1 161,1 145,1 129,1 97,14 177,1 161,1 145,1 129,1 97,13 177,1 161,1 145,1
129,1 97,13 177,1 161,1 145,1 129,1 97,12 177,1 161,1 145,1 129,1 97,12 177,1 161,1 145,1 129,1
97,11 177,1 161,1 145,1 113,1 97,10 177,1 161,1 145,1 113,1 97,10 177,1 161,1 145,1 113,1 97,9
161,1 145,1 129,1 113,1 97,9 161,1 145,1 129,1 113,1 97,8 161,1 145,1 129,1 113,1 97,144 113,2
97,15 113,2 97,16 129,1 113,2 97,16 129,2 113,1 97,17 145,1 129,1 113,1 97,18 145,1 129,2 97,19
145,2 129,1 113,1 97,19 161,1 145,1 129,1 113,1 97,19 161,1 145,1 129,1 113,1 97,19 177,1 145,2
113,1 97,18 177,1 161,1 145,1 113,1 97,18 193,1 161,1 145,1 129,1 97,17 193,1 161,1 145,1 129,1
97,17 193,1 161,1 145,1 129,1 97,16 193,1 161,1 145,1 129,1 113,1 97,14 193,1 161,1 145,1 129,1
113,1 97,14 193,1 161,1 145,1 129,1 113,1 97,13 177,1 161,1 145,1 129,1 113,1 97,13 177,1 161,1
145,1 129,1 113,1 97,12 177,1 161,1 145,1 129,1 113,1 97,12 177,1 161,1 145,1 129,1 113,1 97,11
177,1 161,1 145,1 129,1 97,11 177,1 161,1 145,1 129,1 97,11 177,1 161,1 145,1 129,1 97,10 177,1
161,1 145,1 113,1 97,10 161,2 145,1 113,1 97,9 161,1 145,1 129,1 113,1 97,130 113,1 97,14 113,2
97,15 113,3 97,15 129,2 113,1 97,16 129,2 113,1 97,17 145,1 129,2 97,18 145,2 129,1 113,1 97,18
161,1 145,1 129,1 113,1 97,19 161,1 145,1 129,1 113,1 97,20 177,1 145,2 113,1 97,19 177,1 161,1
145,1 113,1 97,19 193,1 161,1 145,1 129,1 97,18 193,1 161,1 145,1 129,1 97,18 193,1 161,1 145,1
129,1 113,1 97,16 193,1 161,1 145,1 129,1 113,1 97,15 193,1 161,1 145,1 129,1 113,1 97,15 193,1
161,1 145,1 129,1 113,1 97,14 193,1 161,1 145,1 129,1 113,1 97,14 193,1 161,1 145,1 129,1 113,1
97,13 177,1 161,1 145,1 129,1 113,1 97,13 177,1 161,1 145,1 129,1 113,1 97,12 177,1 161,1 145,1
129,1 113,1 97,11 177,1 161,1 145,1 129,1 113,1 97,11 177,1 161,1 145,1 129,1 113,1 97,10 177,1
161,1 145,1 129,1 113,1 97,10 177,1 161,1 145,1 129,1 97,10 177,1 161,1 145,1 129,1 97,10 161,2
145,1 113,1 97,129 113,2 97,14 113,3 97,14 129,2 113,1 97,15 129,2 113,1 97,16 145,1 129,2 97,17
145,1 129,2 113,1 97,17 161,1 145,1 129,1 113,1 97,18 161,1 145,1 129,1 113,1 97,19 177,1 145,2
113,1 97,20 177,1 161,1 145,1 113,1 97,20 177,1 161,1 145,1 129,1 97,19 193,1 161,1 145,1 129,1
113,1 97,18 193,1 161,1 145,1 129,1 113,1 97,17 193,1 161,1 145,1 129,1 113,1 97,16 193,1 161,1
145,1 129,1 113,1 97,16 193,1 161,1 145,1 129,1 113,1 97,15 193,1 161,2 129,1 113,1 97,15 193,1
161,2 129,1 113,1 97,14 193,1 161,2 129,1 113,1 97,14 193,1 161,2 129,1 113,1 97,13 177,1 161,2
129,1 113,1 97,12 177,1 161,2 129,1 113,1 97,12 177,1 161,1 145,1 129,1 113,1 97,11 177,1 161,1
145,1 129,1 113,1 97,11 177,1 161,1 145,1 129,1 113,1 97,10 177,1 161,1 145,1 129,1 113,1 97,10
177,1 161,1 145,1 129,1 113,1 97,9 177,1 161,1 145,1 129,1 97,115 113,2 97,13 113,3 97,13 129,1
113,2 97,14 129,2 113,1 97,15 145,1 129,1 113,1 97,16 145,1 129,2 113,1 97,16 145,2 129,1 113,1
97,17 161,1 145,1 129,1 113,1 97,18 161,1 145,1 129,1 113,1 97,19 177,1 145,2 129,1 97,20 177,1
161,1 145,1 129,1 113,1 97,19 177,1 161,1 145,1 129,1 113,1 97,19 193,1 161,1 145,1 129,1 113,1
97,18 193,1 161,1 145,1 129,1 113,1 97,18 193,1 161,1 145,1 129,1 113,1 97,17 193,1 161,2 129,1
113,1 97,16 193,1 161,2 129,1 113,1 97,16 193,1 177,1 161,1 145,1 113,1 97,15 193,1 177,1 161,1
145,1 113,1 97,15 193,1 177,1 161,1 145,1 113,1 97,14 193,1 177,1 161,1 145,1 113,1 97,13 177,2
161,1 145,1 113,1 97,13 177,1 161,2 129,1 113,1 97,12 177,1 161,2 129,1 113,1 97,12 177,1 161,1
145,1 129,1 113,1 97,11 177,1 161,1 145,1 129,1 113,1 97,11 177,1 161,1 145,1 129,1 113,1 97,10
177,1 161,1 145,1 129,1 113,1 97,10 177,1 161,1 145,1 129,1 113,1 97,101 113,1 97,12 113,2 97,13
113,3 97,13 129,2 113,1 97,14 129,2 113,1 97,15 145,1 129,2 113,1 97,15 145,2 129,1 113,1 97,16
161,1 145,1 129,1 113,1 97,17 161,1 145,1 129,1 113,1 97,18 177,1 145,2 129,1 97,19 177,1 161,1
145,1 129,1 113,1 97,19 193,1 161,1 145,1 129,1 113,1 97,20 193,1 161,1 145,1 129,1 113,1 97,19
193,1 161,1 145,1 129,1 113,1 97,19 193,1 161,1 145,1 129,1 113,1 97,18 193,1 161,2 129,1 113,1
97,17 193,1 177,1 161,1 145,1 113,1 97,17 193,1 177,1 161,1 145,1 129,1 97,16 193,1 177,1 161,1
145,1 129,1 97,16 193,1 177,1 161,1 145,1 129,1 97,15 193,1 177,1 161,1 145,1 129,1 97,15 193,1
177,1 161,1 145,1 129,1 97,14 193,1 177,1 161,1 145,1 129,1 97,13 177,2 161,1 145,1 129,1 97,13
177,2 161,1 145,1 129,1 97,12 177,1 161,2 145,1 113,1 97,12 177,1 161,2 129,1 113,1 97,11 177,1
161,1 145,1 129,1 113,1 97,11 177,1 161,1 145,1 129,1 113,1 97,89 113,1 97,11 113,2 97,12 113,3
97,12 129,2 113,1 97,13 129,2 113,1 97,14 145,1 129,2 113,1 97,14 145,2 129,1 113,1 97,15 145,2
129,1 113,1 97,16 161,1 145,1 129,1 113,1 97,17 161,1 145,2 129,1 97,18 177,1 161,1 145,1 129,1
113,1 97,18 177,1 161,1 145,1 129,1 113,1 97,19 193,1 161,1 145,1 129,1 113,1 97,20 193,1 161,1
145,1 129,1 113,1 97,20 193,1 161,1 145,1 129,1 113,1 97,19 193,1 161,2 145,1 113,1 97,18 193,1
177,1 161,1 145,1 129,1 97,18 193,1 177,1 161,1 145,1 129,1 113,1 97,16 193,1 177,1 161,1 145,1
129,1 113,1 97,16 193,1 177,1 161,1 145,1 129,1 113,1 97,15 193,1 177,1 161,1 145,1 129,1 113,1
97,15 193,1 177,1 161,1 145,1 129,1 113,1 97,14 193,1 177,1 161,1 145,1 129,1 113,1 97,13 193,1
177,1 161,1 145,1 129,1 113,1 97,13 193,1 177,1 161,1 145,1 129,1 113,1 97,12 177,2 161,1 145,1
129,1 113,1 97,12 177,2 161,1 145,1 129,1 97,12 177,1 161,2 145,1 129,1 97,12 177,1 161,2 145,1
113,1 97,89 113,2 97,11 113,3 97,11 113,3 97,12 129,2 113,1 97,13 129,3 113,1 97,13 145,1 129,2
113,1 97,14 145,2 129,1 113,1 97,15 161,1 145,1 129,1 113,1 97,16 161,1 145,2 129,1 97,17 177,1
161,1 145,1 129,1 113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,18 193,1 161,1 145,1 129,1 113,1
97,19 193,1 161,1 145,1 129,1 113,1 97,20 193,1 161,2 129,1 113,1 97,20 193,1 161,2 145,1 129,1
97,20 193,1 177,1 161,1 145,1 129,1 113,1 97,18 193,1 177,1 161,1 145,1 129,1 113,1 97,17 193,1
177,1 161,1 145,1 129,1 113,1 97,17 193,1 177,1 161,1 145,1 129,1 113,1 97,16 193,1 177,1 161,1
145,1 129,1 113,1 97,16 193,1 177,1 161,1 145,1 129,1 113,1 97,15 193,1 177,1 161,1 145,1 129,1
113,1 97,14 193,1 177,1 161,1 145,1 129,1 113,1 97,14 193,1 177,1 161,1 145,1 129,1 113,1 97,13
193,1 177,1 161,1 145,1 129,1 113,1 97,13 177,2 161,1 145,1 129,1 113,1 97,12 177,2 161,1 145,1
129,1 113,1 97,12 177,2 161,1 145,1 129,1 113,1 97,78 113,1 97,10 113,3 97,10 113,3 97,11 129,2
113,1 97,12 129,2 113,1 97,13 145,1 129,2 113,1 97,13 145,2 129,1 113,1 97,14 161,1 145,1 129,1
113,1 97,15 161,1 145,1 129,1 113,2 97,15 177,1 145,2 129,1 113,1 97,16 177,1 161,1 145,1 129,1
113,1 97,17 177,1 161,1 145,1 129,1 113,1 97,18 193,1 161,1 145,1 129,1 113,1 97,19 193,1 161,1
145,1 129,1 113,1 97,20 193,1 161,2 145,1 129,1 113,1 97,20 209,1 177,1 161,1 145,1 129,1 113,1
97,19 193,1 177,1 161,1 145,1 129,1 113,1 97,18 193,1 177,1 161,1 145,1 129,1 113,1 97,18 193,1
177,1 161,1 145,1 129,1 113,1 97,17 193,1 177,1 161,1 145,1 129,1 113,1 97,17 193,1 177,1 161,1
145,1 129,1 113,1 97,16 193,1 177,1 161,1 145,1 129,1 113,1 97,16 193,1 177,1 161,1 145,1 129,1
113,1 97,15 193,1 177,1 161,1 145,1 129,1 113,1 97,14 193,1 177,1 161,1 145,1 129,1 113,1 97,14
193,1 177,1 161,1 145,1 129,1 113,1 97,13 193,1 177,1 161,1 145,1 129,1 113,1 97,13 177,2 161,1
145,1 129,1 113,1 97,12 177,2 161,1 145,1 129,1 113,1 97,68 113,1 97,9 113,2 97,10 113,3 97,10
129,2 113,1 97,11 129,2 113,1 97,12 145,1 129,2 113,1 97,12 145,2 129,1 113,1 97,13 161,1 145,1
129,1 113,1 97,14 161,1 145,1 129,1 113,2 97,14 161,1 145,2 129,1 113,1 97,15 177,1 161,1 145,1
129,1 113,1 97,16 177,1 161,1 145,1 129,1 113,1 97,17 193,1 161,1 145,1 129,1 113,1 97,18 193,1
161,2 129,2 113,1 97,18 193,1 161,2 145,1 129,1 113,1 97,19 209,1 177,1 161,1 145,1 129,1 113,1
97,20 209,1 177,1 161,1 145,1 129,1 113,1 97,20 209,1 177,1 161,1 145,1 129,1 113,1 97,19 209,1
177,1 161,1 145,1 129,1 113,1 97,18 193,1 177,1 161,1 145,1 129,1 113,1 97,18 193,1 177,1 161,1
145,1 129,1 113,1 97,17 193,1 177,1 161,1 145,1 129,1 113,1 97,17 193,1 177,1 161,1 145,1 129,1
113,1 97,16 193,1 177,1 161,1 145,1 129,1 113,1 97,15 193,1 177,1 161,1 145,1 129,1 113,1 97,15
193,1 177,1 161,1 145,1 129,1 113,1 97,14 193,1 177,1 161,1 145,1 129,1 113,1 97,14 193,1 177,1
161,1 145,1 129,1 113,1 97,13 193,1 177,1 161,1 145,1 129,1 113,1 97,68 113,2 97,9 113,3 97,9
129,1 113,2 97,10 129,2 113,1 97,11 129,3 113,1 97,11 145,1 129,2 113,1 97,12 145,2 129,1 113,1
97,13 161,1 145,1 129,1 113,2 97,13 161,1 145,2 129,1 113,1 97,14 177,1 161,1 145,1 129,1 113,1
97,15 177,1 161,1 145,1 129,1 113,1 97,16 177,1 161,1 145,1 129,1 113,1 97,17 193,1 161,1 145,1
129,2 113,1 97,17 193,1 161,2 145,1 129,1 113,1 97,18 209,1 177,1 161,1 145,1 129,1 113,1 97,19
193,1 177,1 161,1 145,1 129,1 113,1 97,20 209,1 177,1 161,1 145,1 129,1 113,1 97,20 193,1 177,1
161,1 145,1 129,1 113,1 97,19 209,1 177,1 161,1 145,1 129,1 113,1 97,19 193,1 177,1 161,1 145,1
129,1 113,1 97,18 193,1 177,1 161,1 145,1 129,1 113,1 97,18 193,1 177,1 161,1 145,1 129,1 113,1
97,17 193,1 177,1 161,1 145,1 129,2 113,1 97,16 193,1 177,1 161,1 145,1 129,2 113,1 97,15 193,1
177,1 161,1 145,1 129,2 113,1 97,14 193,1 177,1 161,1 145,1 129,2 113,1 97,14 193,1 177,1 161,1
145,1 129,1 113,1 97,14 193,1 177,1 161,1 145,1 129,1 113,1 97,60 113,1 97,8 113,3 97,8 113,3
97,9 129,2 113,1 97,10 129,3 113,1 97,10 145,1 129,2 113,1 97,11 145,2 129,1 113,1 97,12 161,1
145,1 129,1 113,2 97,12 161,1 145,2 129,1 113,1 97,13 177,1 161,1 145,1 129,1 113,1 97,14 177,1
161,1 145,1 129,1 113,1 97,15 177,1 161,1 145,1 129,1 113,1 97,16 193,1 161,2 129,2 113,1 97,16
193,1 161,2 145,1 129,1 113,1 97,17 209,1 177,1 161,1 145,1 129,1 113,1 97,18 209,1 177,1 161,1
145,1 129,1 113,1 97,19 209,1 177,1 161,1 145,1 129,1 113,1 97,20 209,1 177,1 161,1 145,1 129,1
113,1 97,21 209,1 177,1 161,1 145,1 129,1 113,1 97,20 209,1 177,1 161,1 145,1 129,1 113,2 97,18
209,1 177,1 161,1 145,2 129,1 113,1 97,18 193,1 177,1 161,1 145,2 129,1 113,1 97,17 193,1 177,1
161,2 145,1 129,1 113,1 97,17 193,1 177,1 161,2 145,1 129,1 113,1 97,16 193,1 177,1 161,2 145,1
129,1 113,1 97,15 193,1 177,1 161,2 145,1 129,1 113,1 97,15 193,1 177,1 161,2 145,1 129,1 113,1
97,14 193,1 177,1 161,2 145,1 129,1 113,1 97,14 193,1 177,1 161,1 145,2 129,1 113,1 97,50 113,1
97,7 113,3 97,7 113,3 97,8 129,2 113,1 97,9 129,2 113,2 97,9 145,1 129,2 113,1 97,10 145,2 129,1
113,1 97,11 145,2 129,1 113,2 97,11 161,1 145,2 129,1 113,1 97,12 161,1 145,2 129,1 113,1 97,13
177,1 161,1 145,1 129,1 113,1 97,14 177,1 161,1 145,1 129,1 113,2 97,14 193,1 161,1 145,1 129,2
113,1 97,15 193,1 161,2 145,1 129,1 113,1 97,16 209,1 177,1 161,1 145,1 129,1 113,1 97,17 209,1
177,1 161,1 145,1 129,1 113,1 97,18 209,1 177,1 161,1 145,1 129,1 113,1 97,19 209,1 177,1 161,1
145,1 129,1 113,1 97,20 209,1 177,1 161,1 145,1 129,2 113,1 97,20 209,1 177,1 161,1 145,1 129,2
113,1 97,20 209,1 177,1 161,1 145,2 129,1 113,1 97,19 209,1 177,1 161,2 145,1 129,1 113,1 97,18
209,1 177,2 161,1 145,1 129,1 113,1 97,18 193,1 177,2 161,1 145,1 129,1 113,1 97,17 193,1 177,2
161,1 145,1 129,1 113,1 97,17 193,1 177,2 161,1 145,1 129,1 113,1 97,16 193,1 177,2 161,1 145,1
129,1 113,1 97,15 193,1 177,2 161,1 145,1 129,1 113,1 97,15 193,1 177,1 161,2 145,1 129,1 113,1
97,43 113,1 97,6 113,3 97,6 113,3 97,7 129,2 113,1 97,8 129,2 113,2 97,8 145,1 129,2 113,1 97,9
145,2 129,1 113,1 97,10 145,2 129,1 113,2 97,10 161,1 145,2 129,1 113,1 97,11 161,1 145,2 129,1
113,1 97,12 177,1 161,1 145,1 129,1 113,1 97,13 177,1 161,1 145,1 129,1 113,2 97,13 193,1 161,1
145,1 129,2 113,1 97,14 193,1 161,2 145,1 129,1 113,1 97,15 193,1 177,1 161,1 145,1 129,1 113,1
97,16 209,1 177,1 161,1 145,1 129,1 113,1 97,17 209,1 177,1 161,1 145,1 129,1 113,2 97,17 209,1
177,1 161,1 145,1 129,1 113,2 97,18 209,1 177,1 161,1 145,1 129,2 113,1 97,19 209,1 177,1 161,1
145,2 129,1 113,1 97,20 209,1 177,2 161,1 145,1 129,1 113,1 97,20 209,1 177,2 161,1 145,1 129,1
113,1 97,19 209,1 177,2 161,1 145,1 129,1 113,1 97,19 209,1 177,2 161,1 145,1 129,1 113,1 97,18
209,1 177,2 161,1 145,1 129,1 113,1 97,18 193,1 177,2 161,1 145,1 129,1 113,1 97,17 193,1 177,2
161,1 145,1 129,1 113,1 97,16 193,1 177,2 161,1 145,1 129,1 113,1 97,16 193,1 177,2 161,1 145,1
129,1 113,1 97,37 113,1 97,5 113,2 97,6 113,3 97,6 129,1 113,2 97,7 129,2 113,2 97,7 129,3 113,1
97,8 145,1 129,2 113,1 97,9 145,2 129,1 113,2 97,9 161,1 145,2 129,1 113,1 97,10 161,1 145,2
129,1 113,1 97,11 177,1 161,1 145,1 129,1 113,1 97,12 177,1 161,1 145,1 129,1 113,2 97,12 193,1
161,1 145,1 129,2 113,1 97,13 193,1 161,2 145,1 129,1 113,1 97,14 209,1 177,1 161,1 145,1 129,1
113,1 97,15 209,1 177,1 161,1 145,1 129,1 113,1 97,16 209,1 177,1 161,1 145,1 129,1 113,2 97,16
209,1 177,1 161,1 145,1 129,2 113,1 97,17 209,1 177,1 161,1 145,2 129,1 113,1 97,18 209,1 177,1
161,1 145,2 129,1 113,1 97,19 209,1 177,2 161,1 145,1 129,1 113,1 97,20 209,1 177,2 161,1 145,1
129,1 113,1 97,21 209,1 177,2 161,1 145,1 129,1 113,1 97,20 209,1 177,2 161,1 145,1 129,1 113,1
97,19 209,1 193,1 177,1 161,1 145,1 129,1 113,1 97,19 193,1 177,2 161,1 145,1 129,1 113,1 97,18
193,1 177,2 161,1 145,1 129,1 113,1 97,18 193,1 177,2 161,1 145,1 129,1 113,1 97,17 193,1 177,2
161,1 145,1 129,1 113,1 97,37 113,2 97,5 113,3 97,5 113,3 97,6 129,2 113,2 97,6 129,3 113,1 97,7
145,1 129,2 113,1 97,8 145,2 129,1 113,2 97,8 161,1 145,1 129,2 113,1 97,9 161,1 145,2 129,1
113,1 97,10 177,1 161,1 145,1 129,1 113,1 97,11 177,1 161,1 145,1 129,1 113,2 97,11 177,1 161,1
145,1 129,2 113,1 97,12 193,1 161,2 145,1 129,1 113,1 97,13 193,1 177,1 161,1 145,1 129,1 113,1
97,14 209,1 177,1 161,1 145,1 129,1 113,1 97,15 209,1 177,1 161,1 145,1 129,1 113,2 97,15 209,1
177,1 161,1 145,1 129,2 113,1 97,16 209,1 177,1 161,1 145,2 129,1 113,1 97,17 209,1 177,2 161,1
145,1 129,1 113,1 97,18 209,1 177,2 161,1 145,1 129,1 113,1 97,19 209,1 177,2 161,1 145,1 129,1
113,1 97,20 209,1 193,1 177,1 161,1 145,1 129,1 113,1 97,21 209,1 193,1 177,1 161,1 145,1 129,1
113,1 97,21 209,1 193,1 177,1 161,1 145,1 129,1 113,2 97,19 209,1 193,1 177,1 161,1 145,1 129,1
113,2 97,18 209,1 193,1 177,1 161,1 145,1 129,2 113,1 97,18 193,2 177,1 161,1 145,1 129,2 113,1
97,17 193,2 177,1 161,1 145,1 129,2 113,1 97,17 193,1 177,2 161,1 145,1 129,2 113,1 97,32 113,1
97,4 113,3 97,4 113,3 97,5 129,2 113,2 97,5 129,3 113,1 97,6 145,1 129,2 113,1 97,7 145,2 129,1
113,2 97,7 161,1 145,1 129,2 113,1 97,8 161,1 145,2 129,1 113,1 97,9 161,2 145,1 129,1 113,1
97,10 177,1 161,1 145,1 129,1 113,2 97,10 177,1 161,1 145,1 129,2 113,1 97,11 193,1 161,2 145,1
129,1 113,1 97,12 193,1 177,1 161,1 145,1 129,1 113,1 97,13 193,1 177,1 161,1 145,1 129,1 113,2
97,13 209,1 177,1 161,1 145,1 129,2 113,1 97,14 209,1 177,1 161,1 145,1 129,2 113,1 97,15 209,1
177,1 161,1 145,2 129,1 113,1 97,16 209,1 177,2 161,1 145,1 129,1 113,1 97,17 209,1 177,2 161,1
145,1 129,1 113,1 97,18 209,1 177,2 161,1 145,1 129,1 113,1 97,19 209,1 193,1 177,1 161,1 145,1
129,1 113,2 97,19 209,1 193,1 177,1 161,1 145,1 129,1 113,2 97,20 209,1 193,1 177,1 161,1 145,1
129,2 113,1 97,20 209,1 193,1 177,1 161,1 145,1 129,2 113,1 97,19 209,1 193,1 177,1 161,1 145,1
129,2 113,1 97,19 209,1 193,1 177,1 161,1 145,1 129,2 113,1 97,18 209,1 193,1 177,1 161,1 145,2
129,1 113,1 97,18 193,2 177,1 161,1 145,2 129,1 113,1 97,28 113,1 97,3 113,3 97,3 113,3 97,4
129,2 113,2 97,4 129,3 113,1 97,5 145,1 129,2 113,1 97,6 145,2 129,1 113,2 97,6 161,1 145,1
129,2 113,1 97,7 161,1 145,2 129,1 113,1 97,8 161,2 145,1 129,1 113,1 97,9 177,1 161,1 145,1
129,1 113,2 97,9 177,1 161,1 145,1 129,2 113,1 97,10 193,1 161,2 145,1 129,1 113,1 97,11 193,1
177,1 161,1 145,1 129,1 113,1 97,12 193,1 177,1 161,1 145,1 129,1 113,2 97,12 209,1 177,1 161,1
145,1 129,2 113,1 97,13 209,1 177,1 161,1 145,1 129,2 113,1 97,14 209,1 177,1 161,1 145,2 129,1
113,1 97,15 209,1 177,2 161,1 145,1 129,1 113,1 97,16 209,1 193,1 177,1 161,1 145,1 129,1 113,2
97,16 209,1 193,1 177,1 161,1 145,1 129,1 113,2 97,17 209,1 193,1 177,1 161,1 145,1 129,2 113,1
97,18 209,1 193,1 177,1 161,1 145,1 129,2 113,1 97,19 209,1 193,1 177,1 161,1 145,1 129,2 113,1
97,20 209,1 193,1 177,1 161,1 145,2 129,1 113,1 97,21 209,1 193,1 177,1 161,1 145,2 129,1 113,1
97,20 209,1 193,1 177,1 161,1 145,2 129,1 113,1 97,19 209,1 193,1 177,1 161,1 145,2 129,1 113,1
97,19 209,1 193,1 177,1 161,1 145,2 129,1 113,1 97,25 113,1 97,2 113,3 97,2 113,3 97,3 129,2
113,1 97,4 129,3 113,1 97,4 145,1 129,2 113,1 97,5 145,2 129,1 113,2 97,5 145,2 129,2 113,1 97,6
161,1 145,2 129,1 113,1 97,7 161,1 145,2 129,1 113,1 97,8 177,1 161,1 145,1 129,1 113,2 97,8
177,1 161,1 145,1 129,2 113,1 97,9 177,1 161,2 145,1 129,1 113,1 97,10 193,1 161,2 145,1 129,1
113,1 97,11 193,1 177,1 161,1 145,1 129,1 113,2 97,11 209,1 177,1 161,1 145,1 129,2 113,1 97,12
209,1 177,1 161,1 145,1 129,2 113,1 97,13 209,1 177,1 161,1 145,2 129,1 113,1 97,14 209,1 177,2
161,1 145,1 129,1 113,1 97,15 209,1 177,2 161,1 145,1 129,1 113,2 97,15 209,1 193,1 177,1 161,1
145,1 129,1 113,2 97,16 209,1 193,1 177,1 161,1 145,1 129,2 113,1 97,17 209,1 193,1 177,1 161,1
145,1 129,2 113,1 97,18 209,1 193,1 177,1 161,1 145,2 129,1 113,1 97,19 209,1 193,1 177,1 161,1
145,2 129,1 113,1 97,20 209,1 193,1 177,1 161,1 145,2 129,1 113,1 97,21 209,1 193,1 177,1 161,1
145,2 129,1 113,1 97,21 209,1 193,1 177,1 161,1 145,2 129,1 113,1 97,20 209,1 193,1 177,1 161,2
145,1 129,1 113,1 97,19 209,1 193,1 177,1 161,2 145,1 129,1 113,1 97,23 113,1 97,1 113,3 97,1
113,3 97,2 129,2 113,1 97,3 129,2 113,2 97,3 129,3 113,1 97,4 145,2 129,1 113,2 97,4 145,2 129,2
113,1 97,5 161,1 145,2 129,1 113,1 97,6 161,1 145,2 129,1 113,1 97,7 177,1 161,1 145,1 129,1
113,2 97,7 177,1 161,1 145,1 129,2 113,1 97,8 177,1 161,2 145,1 129,1 113,1 97,9 193,1 177,1
161,1 145,1 129,1 113,2 97,9 193,1 177,1 161,1 145,1 129,1 113,2 97,10 209,1 177,1 161,1 145,1
129,2 113,1 97,11 209,1 177,1 161,1 145,2 129,1 113,1 97,12 209,1 177,2 161,1 145,1 129,1 113,1
97,13 209,1 177,2 161,1 145,1 129,1 113,2 97,13 209,1 193,1 177,1 161,1 145,1 129,1 113,2 97,14
209,1 193,1 177,1 161,1 145,1 129,2 113,1 97,15 209,1 193,1 177,1 161,1 145,1 129,2 113,1 97,16
209,1 193,1 177,1 161,1 145,1 129,2 113,1 97,17 209,1 193,1 177,1 161,1 145,2 129,1 113,1 97,18
209,1 193,1 177,1 161,1 145,2 129,1 113,1 97,19 209,1 193,1 177,1 161,1 145,2 129,1 113,1 97,20
209,1 193,1 177,1 161,2 145,1 129,1 113,1 97,21 209,1 193,1 177,1 161,2 145,1 129,1 113,2 97,20
209,1 193,1 177,1 161,2 145,1 129,1 113,2 97,20 209,1 193,1 177,1 161,2 145,1 129,1 113,2 97,22
113,6 97,1 113,3 97,2 129,2 113,2 97,2 129,3 113,1 97,3 145,1 129,2 113,2 97,3 145,2 129,1 113,2
97,4 161,1 145,2 129,1 113,1 97,5 161,1 145,2 129,1 113,2 97,5 161,2 145,1 129,1 113,2 97,6
177,1 161,1 145,1 129,2 113,1 97,7 177,1 161,2 145,1 129,1 113,1 97,8 193,1 161,2 145,1 129,1
113,2 97,8 193,1 177,1 161,1 145,1 129,1 113,2 97,9 209,1 177,1 161,1 145,1 129,2 113,1 97,10
209,1 177,1 161,1 145,2 129,1 113,1 97,11 209,1 177,2 161,1 145,1 129,1 113,1 97,12 209,1 177,2
161,1 145,1 129,1 113,2 97,12 225,1 193,1 177,1 161,1 145,1 129,1 113,2 97,13 209,1 193,1 177,1
161,1 145,1 129,2 113,1 97,14 225,1 193,1 177,1 161,1 145,1 129,2 113,1 97,15 209,1 193,1 177,1
161,1 145,2 129,1 113,1 97,16 209,1 193,1 177,1 161,1 145,2 129,1 113,1 97,17 209,1 193,1 177,1
161,1 145,2 129,1 113,1 97,18 209,1 193,1 177,1 161,2 145,1 129,1 113,2 97,18 209,1 193,1 177,1
161,2 145,1 129,1 113,2 97,19 209,1 193,1 177,1 161,2 145,1 129,1 113,2 97,20 209,1 193,1 177,1
161,2 145,1 129,1 113,2 97,21 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,22 113,7 97,1 129,2
113,2 97,1 129,3 113,1 97,2 145,1 129,2 113,2 97,2 145,2 129,1 113,2 97,3 161,1 145,2 129,1
113,1 97,4 161,1 145,2 129,1 113,2 97,4 161,2 145,1 129,1 113,2 97,5 177,1 161,1 145,1 129,2
113,1 97,6 177,1 161,2 145,1 129,1 113,1 97,7 193,1 161,2 145,1 129,1 113,2 97,7 193,1 177,1
161,1 145,1 129,1 113,2 97,8 209,1 177,1 161,1 145,1 129,2 113,1 97,9 209,1 177,1 161,1 145,2
129,1 113,1 97,10 209,1 177,2 161,1 145,1 129,1 113,2 97,10 209,1 177,2 161,1 145,1 129,1 113,2
97,11 225,1 193,1 177,1 161,1 145,1 129,2 113,1 97,12 209,1 193,1 177,1 161,1 145,1 129,2 113,1
97,13 225,1 193,1 177,1 161,1 145,1 129,2 113,1 97,14 209,1 193,1 177,1 161,1 145,2 129,1 113,1
97,15 225,1 193,1 177,1 161,1 145,2 129,1 113,2 97,15 209,1 193,1 177,1 161,1 145,2 129,1 113,2
97,16 209,1 193,1 177,1 161,2 145,1 129,1 113,2 97,17 209,1 193,1 177,1 161,2 145,1 129,1 113,2
97,18 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,19 209,1 193,1 177,1 161,2 145,1 129,2 113,1
97,20 209,1 193,1 177,2 161,1 145,1 129,2 113,1 97,21 209,1 193,1 177,2 161,1 145,1 129,2 113,1
97,22 113,5 129,2 113,2 129,3 113,1 97,1 145,1 129,2 113,1 97,2 145,2 129,1 113,2 97,2 145,3
129,1 113,1 97,3 161,1 145,2 129,1 113,2 97,3 161,2 145,1 129,1 113,2 97,4 177,1 161,1 145,1
129,2 113,1 97,5 177,1 161,2 145,1 129,1 113,1 97,6 193,1 161,2 145,1 129,1 113,2 97,6 193,1
177,1 161,1 145,1 129,1 113,2 97,7 209,1 177,1 161,1 145,1 129,2 113,1 97,8 209,1 177,1 161,1
145,2 129,1 113,1 97,9 209,1 177,2 161,1 145,1 129,1 113,2 97,9 209,1 177,2 161,1 145,1 129,1
113,2 97,10 225,1 193,1 177,1 161,1 145,1 129,2 113,1 97,11 209,1 193,1 177,1 161,1 145,1 129,2
113,1 97,12 225,1 193,1 177,1 161,1 145,2 129,1 113,1 97,13 209,1 193,1 177,1 161,1 145,2 129,1
113,1 97,14 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,14 209,1 193,1 177,1 161,2 145,1 129,1
113,2 97,15 209,1 193,1 177,1 161,2 145,1 129,1 113,2 97,16 209,1 193,1 177,1 161,2 145,1 129,2
113,1 97,17 209,1 193,1 177,2 161,1 145,1 129,2 113,1 97,18 209,1 193,1 177,2 161,1 145,1 129,2
113,1 97,19 209,1 193,1 177,2 161,1 145,1 129,2 113,1 97,20 209,1 193,1 177,2 161,1 145,1 129,2
113,1 97,21 113,3 129,2 113,1 129,3 113,1 145,1 129,2 113,2 145,2 129,1 113,2 97,1 145,3 129,1
113,1 97,2 161,1 145,2 129,1 113,2 97,2 161,2 145,1 129,1 113,2 97,3 177,1 161,1 145,1 129,2
113,1 97,4 177,1 161,2 145,1 129,1 113,1 97,5 193,1 161,2 145,1 129,1 113,2 97,5 193,1 177,1
161,1 145,1 129,2 113,1 97,6 193,1 177,1 161,1 145,1 129,2 113,1 97,7 209,1 177,1 161,1 145,2
129,1 113,1 97,8 209,1 177,2 161,1 145,1 129,1 113,2 97,8 209,1 177,2 161,1 145,1 129,1 113,2
97,9 225,1 193,1 177,1 161,1 145,1 129,2 113,1 97,10 225,1 193,1 177,1 161,1 145,1 129,2 113,1
97,11 225,1 193,1 177,1 161,1 145,2 129,1 113,1 97,12 225,1 193,1 177,1 161,1 145,2 129,1 113,2
97,12 225,1 193,1 177,1 161,2 145,1 129,1 113,2 97,13 209,1 193,1 177,1 161,2 145,1 129,1 113,2
97,14 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,15 209,1 193,1 177,1 161,2 145,1 129,2 113,1
97,16 209,1 193,1 177,2 161,1 145,1 129,2 113,1 97,17 209,1 193,1 177,2 161,1 145,1 129,2 113,1
97,18 209,1 193,2 177,1 161,1 145,2 129,1 113,1 97,19 209,1 193,1 177,2 161,1 145,2 129,1 113,1
97,20 113,1 129,8 113,1 145,2 129,1 113,2 145,2 129,2 113,1 97,1 161,1 145,2 129,1 113,2 97,1
161,1 145,2 129,1 113,2 97,2 177,1 161,1 145,1 129,2 113,1 97,3 177,1 161,2 145,1 129,1 113,1
97,4 193,1 161,2 145,1 129,1 113,2 97,4 193,1 177,1 161,1 145,1 129,2 113,1 97,5 193,1 177,1
161,1 145,1 129,2 113,1 97,6 209,1 177,1 161,1 145,2 129,1 113,2 97,6 209,1 177,2 161,1 145,1
129,1 113,2 97,7 209,1 177,2 161,1 145,1 129,1 113,2 97,8 225,1 193,1 177,1 161,1 145,1 129,2
113,1 97,9 209,1 193,1 177,1 161,1 145,1 129,2 113,1 97,10 225,1 193,1 177,1 161,1 145,2 129,1
113,2 97,10 225,1 193,1 177,1 161,1 145,2 129,1 113,2 97,11 225,1 193,1 177,1 161,2 145,1 129,1
113,2 97,12 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,13 225,1 193,1 177,1 161,2 145,1 129,2
113,1 97,14 209,1 193,1 177,2 161,1 145,1 129,2 113,1 97,15 209,1 193,1 177,2 161,1 145,1 129,2
113,1 97,16 209,1 193,1 177,2 161,1 145,2 129,1 113,1 97,17 209,1 193,2 177,1 161,1 145,2 129,1
113,2 97,17 209,1 193,2 177,1 161,1 145,2 129,1 113,2 97,18 209,1 193,2 177,1 161,1 145,2 129,1
113,2 97,19 129,6 145,2 129,1 113,1 145,2 129,2 113,1 161,1 145,2 129,1 113,2 161,1 145,2 129,1
113,2 97,1 177,1 161,1 145,1 129,2 113,1 97,2 177,1 161,2 145,1 129,1 113,2 97,2 177,1 161,2
145,1 129,1 113,2 97,3 193,1 177,1 161,1 145,1 129,2 113,1 97,4 193,1 177,1 161,1 145,1 129,2
113,1 97,5 209,1 177,1 161,1 145,2 129,1 113,2 97,5 209,1 177,2 161,1 145,1 129,1 113,2 97,6
209,1 177,2 161,1 145,1 129,2 113,1 97,7 225,1 193,1 177,1 161,1 145,1 129,2 113,1 97,8 225,1
193,1 177,1 161,1 145,1 129,2 113,1 97,9 225,1 193,1 177,1 161,1 145,2 129,1 113,2 97,9 225,1
193,1 177,1 161,1 145,2 129,1 113,2 97,10 225,1 193,1 177,1 161,2 145,1 129,1 113,2 97,11 225,1
193,1 177,1 161,2 145,1 129,2 113,1 97,12 225,1 193,1 177,2 161,1 145,1 129,2 113,1 97,13 209,1
193,1 177,2 161,1 145,1 129,2 113,1 97,14 209,1 193,2 177,1 161,1 145,2 129,1 113,1 97,15 209,1
193,2 177,1 161,1 145,2 129,1 113,2 97,15 209,1 193,2 177,1 161,1 145,2 129,1 113,2 97,16 209,1
193,2 177,1 161,1 145,2 129,1 113,2 97,17 209,1 193,2 177,1 161,1 145,2 129,1 113,2 97,18 129,3
145,2 129,1 145,2 129,2 161,1 145,2 129,1 113,1 161,1 145,2 129,1 113,2 161,2 145,1 129,2 113,1
97,1 177,1 161,2 145,1 129,1 113,2 97,1 177,1 161,2 145,1 129,1 113,2 97,2 193,1 177,1 161,1
145,1 129,2 113,1 97,3 193,1 177,1 161,1 145,1 129,2 113,1 97,4 193,1 177,1 161,1 145,2 129,1
113,2 97,4 209,1 177,2 161,1 145,1 129,1 113,2 97,5 209,1 177,2 161,1 145,1 129,2 113,1 97,6
225,1 193,1 177,1 161,1 145,1 129,2 113,1 97,7 225,1 193,1 177,1 161,1 145,2 129,1 113,2 97,7
225,1 193,1 177,1 161,1 145,2 129,1 113,2 97,8 225,1 193,1 177,1 161,1 145,2 129,1 113,2 97,9
225,1 193,1 177,1 161,2 145,1 129,2 113,1 97,10 225,1 193,1 177,1 161,2 145,1 129,2 113,1 97,11
225,1 193,2 177,1 161,1 145,1 129,2 113,1 97,12 225,1 193,2 177,1 161,1 145,1 129,2 113,1 97,13
225,1 193,2 177,1 161,1 145,2 129,1 113,2 97,13 209,1 193,2 177,1 161,1 145,2 129,1 113,2 97,14
209,1 193,2 177,1 161,1 145,2 129,1 113,2 97,15 209,1 193,2 177,1 161,1 145,2 129,1 113,2 97,16
209,1 193,2 177,1 161,1 145,2 129,2 113,1 97,17 129,1 145,4 129,1 161,1 145,2 129,1 161,1 145,2
129,1 113,1 161,2 145,1 129,2 113,1 177,1 161,2 145,1 129,1 113,2 177,1 161,2 145,1 129,1 113,2
97,1 193,1 177,1 161,1 145,1 129,2 113,1 97,2 193,1 177,1 161,1 145,1 129,2 113,1 97,3 193,1
177,1 161,1 145,2 129,1 113,2 97,3 209,1 177,2 161,1 145,1 129,1 113,2 97,4 209,1 177,2 161,1
145,1 129,2 113,1 97,5 225,1 193,1 177,1 161,1 145,1 129,2 113,1 97,6 225,1 193,1 177,1 161,1
145,2 129,1 113,2 97,6 225,1 193,1 177,1 161,1 145,2 129,1 113,2 97,7 225,1 193,1 177,1 161,2
145,1 129,1 113,2 97,8 225,1 193,1 177,1 161,2 145,1 129,2 113,1 97,9 225,1 193,1 177,2 161,1
145,1 129,2 113,1 97,10 225,1 193,2 177,1 161,1 145,1 129,2 113,1 97,11 225,1 193,2 177,1 161,1
145,2 129,1 113,2 97,11 225,1 193,2 177,1 161,1 145,2 129,1 113,2 97,12 225,1 193,2 177,1 161,1
145,2 129,1 113,2 97,13 225,1 193,2 177,1 161,1 145,2 129,1 113,2 97,14 209,1 193,2 177,1 161,1
145,2 129,2 113,1 97,15 209,1 193,2 177,1 161,2 145,1 129,2 113,1 97,16 209,1 193,2 177,1 161,2
145,1 129,2 113,1 97,17 145,3 161,1 145,2 161,1 145,2 129,1 161,2 145,1 129,2 177,1 161,2 145,1
129,1 113,1 177,1 161,2 145,1 129,1 113,2 193,1 161,2 145,1 129,2 113,1 97,1 193,1 177,1 161,1
145,1 129,2 113,1 97,2 193,1 177,1 161,1 145,2 129,1 113,2 97,2 209,1 177,2 161,1 145,1 129,1
113,2 97,3 209,1 177,2 161,1 145,1 129,2 113,1 97,4 225,1 193,1 177,1 161,1 145,1 129,2 113,1
97,5 209,1 193,1 177,1 161,1 145,2 129,1 113,2 97,5 225,1 193,1 177,1 161,1 145,2 129,1 113,2
97,6 225,1 193,1 177,1 161,2 145,1 129,2 113,1 97,7 225,1 193,1 177,1 161,2 145,1 129,2 113,1
97,8 225,1 193,1 177,2 161,1 145,1 129,2 113,1 97,9 225,1 193,2 177,1 161,1 145,2 129,1 113,2
97,9 225,1 193,2 177,1 161,1 145,2 129,1 113,2 97,10 225,1 193,2 177,1 161,1 145,2 129,1 113,2
97,11 225,1 193,2 177,1 161,1 145,2 129,1 113,2 97,12 225,1 193,2 177,1 161,1 145,2 129,2 113,1
97,13 209,1 193,2 177,1 161,2 145,1 129,2 113,1 97,14 209,1 193,2 177,1 161,2 145,1 129,2 113,1
97,15 209,1 193,2 177,1 161,2 145,1 129,2 113,1 97,16 145,3 161,1 145,2 161,2 145,1 129,1 177,1
161,2 145,1 129,1 177,1 161,2 145,1 129,1 113,1 193,1 161,2 145,1 129,2 113,1 193,1 177,1 161,1
145,2 129,1 113,2 193,1 177,1 161,1 145,2 129,1 113,2 97,1 209,1 177,2 161,1 145,1 129,2 113,1
97,2 209,1 177,2 161,1 145,1 129,2 113,1 97,3 225,1 193,1 177,1 161,1 145,1 129,2 113,2 97,3
225,1 193,1 177,1 161,1 145,2 129,1 113,2 97,4 225,1 193,1 177,1 161,1 145,2 129,1 113,2 97,5
225,1 193,1 177,1 161,2 145,1 129,2 113,1 97,6 225,1 193,2 177,1 161,1 145,1 129,2 113,1 97,7
225,1 193,2 177,1 161,1 145,1 129,2 113,2 97,7 225,1 193,2 177,1 161,1 145,2 129,1 113,2 97,8
225,1 193,2 177,1 161,1 145,2 129,1 113,2 97,9 225,1 193,2 177,1 161,1 145,2 129,1 113,2 97,10
225,1 193,2 177,1 161,1 145,2 129,2 113,1 97,11 225,1 209,1 193,1 177,1 161,2 145,1 129,2 113,1
97,12 225,1 193,2 177,1 161,2 145,1 129,2 113,1 97,13 225,1 209,1 193,1 177,1 161,2 145,1 129,2
113,1 97,14 209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,14 161,2 145,1 161,2 145,1 177,1 161,2
145,1 177,1 161,2 145,1 129,1 193,1 161,2 145,1 129,2 193,1 177,1 161,1 145,2 129,1 113,1 193,1
177,1 161,1 145,2 129,1 113,2 209,1 177,2 161,1 145,1 129,2 113,1 97,1 209,1 177,2 161,1 145,1
129,2 113,1 97,2 225,1 193,1 177,1 161,1 145,1 129,2 113,2 97,2 225,1 193,1 177,1 161,1 145,2
129,1 113,2 97,3 225,1 193,1 177,1 161,1 145,2 129,1 113,2 97,4 225,1 193,1 177,1 161,2 145,1
129,2 113,1 97,5 225,1 193,2 177,1 161,1 145,1 129,2 113,1 97,6 225,1 193,2 177,1 161,1 145,1
129,2 113,2 97,6 225,1 193,2 177,1 161,1 145,2 129,1 113,2 97,7 225,1 193,2 177,1 161,1 145,2
129,1 113,2 97,8 225,1 209,1 193,1 177,1 161,1 145,2 129,2 113,1 97,9 225,1 193,2 177,1 161,2
145,1 129,2 113,1 97,10 225,1 209,1 193,1 177,1 161,2 145,1 129,2 113,1 97,11 225,1 209,1 193,1
177,1 161,2 145,1 129,2 113,2 97,11 225,1 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,12 209,2
193,1 177,1 161,2 145,2 129,1 113,2 97,13 225,1 209,1 193,1 177,1 161,2 145,2 129,1 113,2 97,14
161,3 177,1 161,2 177,1 161,2 145,1 193,1 161,2 145,1 129,1 193,1 177,1 161,1 145,2 129,1 193,1
177,1 161,2 145,1 129,1 113,1 209,1 177,2 161,1 145,1 129,2 113,1 209,1 177,2 161,1 145,1 129,2
113,2 225,1 193,1 177,1 161,1 145,2 129,1 113,2 97,1 225,1 193,1 177,1 161,1 145,2 129,1 113,2
97,2 225,1 193,1 177,1 161,2 145,1 129,2 113,1 97,3 225,1 193,1 177,1 161,2 145,1 129,2 113,1
97,4 225,1 193,2 177,1 161,1 145,1 129,2 113,2 97,4 225,1 193,2 177,1 161,1 145,2 129,1 113,2
97,5 225,1 193,2 177,1 161,1 145,2 129,1 113,2 97,6 225,1 193,2 177,1 161,1 145,2 129,1 113,2
97,7 225,1 209,1 193,1 177,1 161,1 145,2 129,2 113,1 97,8 225,1 209,1 193,1 177,1 161,2 145,1
129,2 113,1 97,9 225,1 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,9 225,1 209,1 193,1 177,1
161,2 145,1 129,2 113,2 97,10 225,1 209,1 193,1 177,1 161,2 145,2 129,1 113,2 97,11 225,1 209,1
193,1 177,1 161,2 145,2 129,1 113,2 97,12 225,1 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,13
161,1 177,1 161,1 177,1 161,2 193,1 161,2 145,1 193,1 177,1 161,1 145,2 193,1 177,1 161,2 145,1
129,1 209,1 177,2 161,1 145,1 129,2 209,1 177,2 161,1 145,1 129,2 113,1 225,1 193,1 177,1 161,1
145,2 129,1 113,2 225,1 193,1 177,1 161,1 145,2 129,1 113,2 97,1 225,1 193,1 177,1 161,2 145,1
129,2 113,1 97,2 225,1 193,1 177,1 161,2 145,1 129,2 113,1 97,3 225,1 193,2 177,1 161,1 145,1
129,2 113,2 97,3 225,1 193,2 177,1 161,1 145,2 129,1 113,2 97,4 225,1 193,2 177,1 161,1 145,2
129,1 113,2 97,5 225,1 193,2 177,1 161,1 145,2 129,2 113,1 97,6 225,1 209,1 193,1 177,1 161,2
145,1 129,2 113,1 97,7 225,1 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,7 225,1 209,1 193,1
177,1 161,2 145,1 129,2 113,2 97,8 225,1 209,1 193,1 177,1 161,2 145,2 129,1 113,2 97,9 225,1
209,1 193,1 177,1 161,2 145,2 129,1 113,2 97,10 225,1 209,1 193,1 177,2 161,1 145,2 129,1 113,2
97,11 225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,12 177,2 161,1 193,1 177,1 161,1 193,1
177,1 161,1 145,1 193,1 177,2 161,1 145,1 209,1 177,2 161,1 145,1 129,1 209,1 177,2 161,1 145,1
129,2 225,1 193,1 177,1 161,1 145,2 129,1 113,1 225,1 193,1 177,1 161,1 145,2 129,1 113,2 225,1
193,1 177,1 161,2 145,1 129,2 113,1 97,1 225,1 193,1 177,2 161,1 145,1 129,2 113,2 97,1 225,1
193,2 177,1 161,1 145,1 129,2 113,2 97,2 225,1 193,2 177,1 161,1 145,2 129,1 113,2 97,3 225,1
209,1 193,1 177,1 161,1 145,2 129,2 113,1 97,4 225,1 209,1 193,1 177,1 161,1 145,2 129,2 113,1
97,5 225,1 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,5 225,1 209,1 193,1 177,1 161,2 145,1
129,2 113,2 97,6 225,1 209,1 193,1 177,1 161,2 145,2 129,1 113,2 97,7 225,1 209,1 193,1 177,1
161,2 145,2 129,1 113,2 97,8 225,1 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,9 225,1 209,1
193,1 177,2 161,1 145,2 129,2 113,1 97,10 225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,11
225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,12 177,3 193,1 177,1 161,1 193,1 177,2 161,1
209,1 177,2 161,1 145,1 209,1 177,2 161,1 145,1 129,1 209,1 193,1 177,1 161,1 145,2 129,1 225,1
193,1 177,1 161,1 145,2 129,2 225,1 193,1 177,1 161,2 145,1 129,2 113,1 225,1 193,2 177,1 161,1
145,1 129,2 113,2 225,1 193,2 177,1 161,1 145,2 129,1 113,2 97,1 225,1 193,2 177,1 161,1 145,2
129,1 113,2 97,2 225,1 209,1 193,1 177,1 161,1 145,2 129,2 113,1 97,3 225,1 209,1 193,1 177,1
161,1 145,2 129,2 113,1 97,4 225,1 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,4 225,1 209,1
193,1 177,1 161,2 145,1 129,2 113,2 97,5 225,1 209,1 193,1 177,1 161,2 145,2 129,1 113,2 97,6
225,1 209,1 193,1 177,1 161,2 145,2 129,1 113,2 97,7 225,1 209,1 193,1 177,2 161,1 145,2 129,2
113,1 97,8 225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,9 225,1 209,1 193,1 177,2 161,1
145,2 129,2 113,1 97,10 225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,2 97,10 193,2 177,1 193,1
177,2 209,1 177,2 161,1 209,1 193,1 177,1 161,1 145,1 209,1 193,1 177,1 161,1 145,2 225,1 193,1
177,1 161,2 145,1 129,1 225,1 193,1 177,1 161,2 145,1 129,2 225,1 193,2 177,1 161,1 145,1 129,2
113,1 225,1 193,2 177,1 161,1 145,2 129,1 113,2 225,1 193,2 177,1 161,1 145,2 129,1 113,2 97,1
225,1 209,1 193,1 177,1 161,1 145,2 129,2 113,1 97,2 225,1 209,1 193,1 177,1 161,2 145,1 129,2
113,2 97,2 225,1 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,3 225,1 209,1 193,1 177,1 161,2
145,1 129,2 113,2 97,4 225,1 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,5 225,1 209,1 193,1
177,2 161,1 145,2 129,1 113,2 97,6 225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,7 225,1
209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,8 225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,2
97,8 225,1 209,1 193,1 177,2 161,2 145,1 129,2 113,2 97,9 225,1 209,1 193,1 177,2 161,2 145,1
129,2 113,2 97,10 193,2 177,1 209,1 177,2 209,1 193,1 177,1 161,1 209,1 193,1 177,1 161,1 145,1
225,1 193,1 177,1 161,2 145,1 225,1 193,1 177,1 161,2 145,1 129,1 225,1 193,2 177,1 161,1 145,1
129,2 225,1 193,2 177,1 161,1 145,2 129,1 113,1 225,1 193,2 177,1 161,1 145,2 129,2 113,1 225,1
209,1 193,1 177,1 161,1 145,2 129,2 113,1 97,1 225,1 209,1 193,1 177,1 161,2 145,1 129,2 113,2
97,1 225,1 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,2 225,1 209,1 193,1 177,1 161,2 145,2
129,1 113,2 97,3 225,1 209,1 193,1 177,2 161,1 145,2 129,1 113,2 97,4 225,1 209,1 193,1 177,2
161,1 145,2 129,2 113,1 97,5 225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,6 225,1 209,1
193,1 177,2 161,1 145,2 129,2 113,2 97,6 225,1 209,1 193,1 177,2 161,2 145,1 129,2 113,2 97,7
225,1 209,1 193,1 177,2 161,2 145,1 129,2 113,2 97,8 225,1 209,1 193,2 177,1 161,2 145,1 129,2
113,2 97,9 209,2 177,1 209,1 193,1 177,1 209,1 193,1 177,1 161,1 225,1 193,1 177,1 161,2 225,1
193,2 177,1 161,1 145,1 225,1 193,2 177,1 161,1 145,2 225,1 193,2 177,1 161,1 145,2 129,1 225,1
193,2 177,1 161,1 145,2 129,2 225,1 209,1 193,1 177,1 161,2 145,1 129,2 113,1 225,1 209,1 193,1
177,1 161,2 145,1 129,2 113,2 225,1 209,1 193,1 177,1 161,2 145,1 129,2 113,2 97,1 225,1 209,1
193,1 177,1 161,2 145,2 129,1 113,2 97,2 225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,3
225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,4 225,1 209,1 193,1 177,2 161,1 145,2 129,2
113,2 97,4 225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,2 97,5 225,1 209,1 193,2 177,1 161,2
145,1 129,2 113,2 97,6 225,1 209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,7 225,1 209,1 193,2
177,1 161,2 145,2 129,1 113,2 97,8 209,2 193,1 209,1 193,1 177,1 225,1 193,1 177,1 161,1 225,1
193,2 177,1 161,1 225,1 193,2 177,1 161,1 145,1 225,1 193,2 177,1 161,1 145,2 225,1 193,2 177,1
161,1 145,2 129,1 225,1 209,1 193,1 177,1 161,2 145,1 129,2 225,1 209,1 193,1 177,1 161,2 145,1
129,2 113,1 225,1 209,1 193,1 177,1 161,2 145,1 129,2 113,2 225,1 209,1 193,1 177,2 161,1 145,2
129,1 113,2 97,1 225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,1 97,2 225,1 209,1 193,1 177,2
161,1 145,2 129,2 113,2 97,2 225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,2 97,3 225,1 209,1
193,1 177,2 161,2 145,1 129,2 113,2 97,4 225,1 209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,5
225,1 209,1 193,2 177,1 161,2 145,2 129,1 113,2 97,6 225,1 209,1 193,2 177,1 161,2 145,2 129,1
113,2 97,7 225,1 209,1 193,2 177,1 161,2 145,2 129,2 113,1 97,8 209,2 193,1 225,1 193,1 177,1
225,1 193,2 177,1 225,1 193,2 177,1 161,1 225,1 193,2 177,1 161,1 145,1 225,1 193,2 177,1 161,1
145,2 225,1 209,1 193,1 177,1 161,2 145,1 129,1 225,1 209,1 193,1 177,1 161,2 145,1 129,2 225,1
209,1 193,1 177,1 161,2 145,2 129,1 113,1 225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,1 225,1
209,1 193,1 177,2 161,1 145,2 129,2 113,2 225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,2 97,1
225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,2 97,2 225,1 209,1 193,2 177,1 161,2 145,1 129,2
113,2 97,3 225,1 209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,4 225,1 209,1 193,2 177,1 161,2
145,2 129,1 113,2 97,5 225,1 209,1 193,2 177,1 161,2 145,2 129,2 113,1 97,6 225,1 209,1 193,2
177,1 161,2 145,2 129,2 113,1 97,7 225,1 209,1 193,1 225,1 193,2 225,1 193,2 177,1 225,1 193,2
177,1 161,1 225,1 193,2 177,1 161,1 145,1 225,1 209,1 193,1 177,1 161,2 145,1 225,1 209,1 193,1
177,1 161,2 145,1 129,1 225,1 209,1 193,1 177,1 161,2 145,2 129,1 225,1 209,1 193,1 177,2 161,1
145,2 129,2 225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,1 225,1 209,1 193,1 177,2 161,1 145,2
129,2 113,2 225,1 209,1 193,2 177,1 161,1 145,2 129,2 113,2 97,1 225,1 209,1 193,2 177,1 161,2
145,1 129,2 113,2 97,2 225,1 209,1 193,2 177,1 161,2 145,2 129,1 113,2 97,3 225,1 209,1 193,2
177,1 161,2 145,2 129,2 113,1 97,4 225,1 209,1 193,2 177,1 161,2 145,2 129,2 113,1 97,5 225,1
209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,5 225,2 193,1 225,1 193,2 225,1 193,2 177,1 225,1
193,2 177,1 161,1 225,1 209,1 193,1 177,1 161,2 225,1 209,1 193,1 177,1 161,2 145,1 225,1 209,1
193,1 177,2 161,1 145,2 225,1 209,1 193,1 177,2 161,1 145,2 129,1 225,1 209,1 193,1 177,2 161,1
145,2 129,2 225,1 209,1 193,1 177,2 161,1 145,2 129,2 113,1 225,1 209,1 193,2 177,1 161,2 145,1
129,2 113,2 225,1 209,1 193,2 177,1 161,2 145,1 129,2 113,2 97,1 225,1 209,1 193,2 177,1 161,2
145,2 129,1 113,2 97,2 225,1 209,1 193,2 177,1 161,2 145,2 129,2 113,1 97,3 225,1 209,1 193,2
177,1 161,2 145,2 129,2 113,2 97,3 225,1 209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,4 225,1
209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,5 225,2 193,1 225,1 193,2 225,1 193,2 177,1 225,1
209,1 193,1 177,1 161,1 225,1 209,1 193,1 177,1 161,2 225,1 209,1 193,1 177,2 161,1 145,1 225,1
209,1 193,1 177,2 161,1 145,2 225,1 209,1 193,1 177,2 161,1 145,2 129,1 225,1 209,1 193,1 177,2
161,1 145,2 129,2 225,1 209,1 193,2 177,1 161,2 145,1 129,2 113,1 225,1 209,1 193,2 177,1 161,2
145,2 129,1 113,2 225,1 209,1 193,2 177,1 161,2 145,2 129,2 113,1 97,1 225,1 209,1 193,2 177,1
161,2 145,2 129,2 113,2 97,1 225,1 209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,2 225,1 209,1
193,2 177,1 161,2 145,2 129,2 113,2 97,3 225,1 209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,4
225,2 193,1 225,1 193,2 225,1 209,1 193,1 177,1 225,1 209,1 193,1 177,1 161,1 225,1 209,1 193,1
177,2 161,1 225,1 209,1 193,1 177,2 161,1 145,1 225,1 209,1 193,1 177,2 161,1 145,2 225,1 209,1
193,2 177,1 161,2 145,1 129,1 225,1 209,1 193,2 177,1 161,2 145,1 129,2 225,1 209,1 193,2 177,1
161,2 145,2 129,2 225,1 209,1 193,2 177,1 161,2 145,2 129,2 113,1 225,1 209,1 193,2 177,1 161,2
145,2 129,2 113,2 225,1 209,1 193,2 177,1 161,2 145,2 129,2 113,2 97,1 225,1 209,1 193,2 177,1
161,2 145,2 129,2 113,2 97,2 225,1 209,1 193,2 177,2 161,1 145,2 129,2 113,2 97,3 225,1 209,1
193,2 177,2 161,1 145,2 129,2 113,2 97,4 225,2 209,1 225,1 209,1 193,1 225,1 209,1 193,1 177,1
225,1 209,1 193,1 177,2 225,1 209,1 193,1 177,2 161,1 225,1 209,1 193,2 177,1 161,1 145,1 225,1
209,1 193,2 177,1 161,2 145,1 225,1 209,1 193,2 177,1 161,2 145,2 225,1 209,1 193,2 177,1 161,2
145,2 129,1 225,1 209,1 193,2 177,1 161,2 145,2 129,2 225,1 209,1 193,2 177,1 161,2 145,2 129,2
113,1 225,1 209,1 193,2 177,1 161,2 145,2 129,2 113,2 225,1 209,1 193,2 177,1 161,2 145,2 129,2
113,2 97,1 225,1 209,1 193,2 177,2 161,1 145,2 129,2 113,2 97,2 225,1 209,1 193,2 177,2 161,1
145,2 129,2 113,2 97,3 481,1 337,1 481,1 81,1 273,1 481,1 113,1 241,1 273,1 257,1 129,1 209,1
225,1 193,1 33,1 145,1 209,2 177,1 113,1 17,1 145,1 193,2 177,1 129,1 33,1 17,1 145,1 193,2
177,1 129,1 65,1 17,1 1,1 161,1 193,2 161,1 145,1 97,1 17,2 1,1 161,1 177,2 161,1 145,1 113,1
49,1 17,1 1,2 161,1 177,2 161,1 145,1 113,1 65,1 17,2 1,2 161,1 177,2 161,1 145,1 113,1 81,1
33,1 17,1 1,3 161,1 177,2 161,1 145,1 113,1 97,1 49,1 17,1 1,4 161,4 145,1 113,1 97,1 65,1 17,2
1,4 161,3 145,2 129,1 97,1 65,1 33,1 17,1 1,5 161,3 145,2 129,1 97,1 81,1 49,1 17,1 1,6 145,1
161,2 145,1 129,2 97,1 81,1 49,1 17,2 1,6 145,1 161,2 145,1 129,2 113,1 81,1 65,1 33,1 17,1 1,7
145,1 161,1 145,2 129,1 113,2 81,1 65,1 33,1 17,1 1,8 145,4 129,1 113,2 97,1 65,1 49,1 17,2 1,8
145,4 129,1 113,2 97,1 65,1 49,1 17,2 1,9 241,1 225,1 209,1 225,1 209,1 193,1 225,1 209,1 193,1
177,1 225,1 209,1 193,2 177,1 225,1 209,1 193,2 177,1 161,1 225,1 209,1 193,2 177,1 161,2 225,1
209,2 193,1 177,1 161,2 145,1 225,1 209,1 193,2 177,1 161,2 145,2 225,1 209,2 193,1 177,1 161,2
145,2 129,1 225,1 209,2 193,1 177,1 161,2 145,2 129,2 225,1 209,2 193,1 177,2 161,1 145,2 129,2
113,1 225,1 209,2 193,1 177,2 161,1 145,2 129,2 113,2 225,1 209,2 193,1 177,2 161,2 145,1 129,2
113,2 97,1 225,1 209,1 193,2 177,2 161,2 145,2 129,2 113,1 97,2 225,1 209,2 193,1 177,2 161,2
145,2 129,2 113,2 97,2 481,1 417,1 481,1 161,1 385,1 481,1 161,1 273,1 369,2 161,1 257,1 273,2
241,1 177,1 241,2 225,1 209,1 113,1 177,1 225,2 209,1 193,1 129,1 17,1 177,1 209,3 177,1 145,1
49,1 17,1 177,1 209,2 193,1 177,1 145,1 81,1 17,1 1,1 177,1 193,3 177,1 145,1 97,1 33,1 17,1 1,1
177,1 193,2 177,1 161,1 145,1 113,1 65,1 17,1 1,2 177,1 193,2 177,1 161,1 145,1 113,1 81,1 17,2
1,2 161,1 177,3 161,1 145,1 113,1 81,1 33,1 17,1 1,3 161,1 177,3 161,1 145,1 113,1 97,1 49,1
17,1 1,4 161,1 177,2 161,2 145,1 129,1 97,1 65,1 17,2 1,4 161,1 177,2 161,1 145,2 129,1 97,1
65,1 33,1 17,1 1,5 161,1 177,1 161,2 145,2 129,1 97,1 81,1 49,1 17,1 1,6 161,4 145,1 129,2 97,1
81,1 49,1 17,2 1,6 161,4 145,1 129,1 113,1 97,1 81,1 65,1 33,1 17,1 1,7 161,3 145,2 129,1 113,1
97,1 81,1 65,1 33,1 17,1 1,8 161,3 145,2 129,1 113,1 97,1 81,1 65,1 49,1 17,2 1,8 241,1 225,1
209,1 225,1 209,2 225,1 209,2 193,1 225,1 209,2 193,1 177,1 225,1 209,2 193,1 177,1 161,1 225,1
209,2 193,1 177,1 161,2 225,1 209,2 193,1 177,1 161,2 145,1 225,1 209,2 193,1 177,2 161,1 145,2
225,1 209,2 193,1 177,2 161,1 145,2 129,1 225,1 209,2 193,1 177,2 161,1 145,2 129,2 225,1 209,2
193,1 177,2 161,2 145,1 129,3 225,1 209,2 193,1 177,2 161,2 145,2 129,2 113,1 225,1 209,2 193,1
177,2 161,2 145,2 129,2 113,2 225,1 209,2 193,1 177,2 161,2 145,2 129,2 113,2 97,1 481,1 433,1
481,1 209,1 417,1 481,1 193,1 353,1 417,2 193,1 273,1 337,2 321,1 193,1 257,1 273,2 257,1 241,1
193,1 241,1 257,1 241,1 225,1 209,1 145,1 193,1 225,1 241,1 225,1 209,1 193,1 145,1 33,1 193,1
225,2 209,2 177,1 145,1 81,1 17,1 193,1 209,3 193,1 177,1 145,1 97,1 17,2 193,1 209,2 193,2
177,1 145,1 113,1 49,1 17,1 1,1 177,1 209,2 193,1 177,1 161,1 145,1 113,1 65,1 17,1 1,2 177,1
193,3 177,1 161,1 145,1 113,1 81,1 33,1 17,1 1,2 177,1 193,2 177,2 161,1 145,1 113,1 81,1 49,1
17,1 1,3 177,1 193,2 177,2 161,1 145,1 113,1 97,1 49,1 17,1 1,4 177,4 161,2 145,1 113,1 97,1
65,1 33,1 17,1 1,4 177,4 161,1 145,2 113,1 97,1 65,1 33,1 17,1 1,5 177,3 161,2 145,1 129,1 113,1
97,1 81,1 49,1 17,1 1,6 161,1 177,2 161,2 145,1 129,1 113,1 97,1 81,1 49,1 17,2 1,6 161,1 177,1
161,2 145,2 129,1 113,1 97,1 81,1 65,1 33,1 17,1 1,7 161,4 145,2 129,1 113,1 97,1 81,1 65,1 33,1
17,1 1,8 161,4 145,2 129,1 113,1 97,1 81,1 65,1 33,1 17,1 1,9 481,1 337,1 241,1 305,1 225,2
289,1 225,2 209,1 273,1 225,2 193,2 257,1 225,2 209,1 193,1 177,1 257,1 225,1 209,2 193,1 177,1
161,1 257,1 225,1 209,2 193,1 177,1 161,2 241,1 225,1 209,2 193,1 177,1 161,2 145,1 241,1 225,1
209,2 193,1 177,1 161,2 145,2 241,1 225,1 209,1 193,2 177,2 161,1 145,2 129,1 241,1 225,1 209,2
193,1 177,2 161,1 145,2 129,2 241,1 225,1 209,1 193,2 177,2 161,1 145,2 129,2 113,1 241,1 225,1
209,1 193,2 177,2 161,2 145,2 129,2 113,1 225,2 209,1 193,2 177,2 161,2 145,2 129,2 113,2 1,496
-1,1 1,11 -1,1 1,10 -1,1 1,89 129,408 161,1 129,17 161,1 129,16 177,1 129,15 -161,1 129,14
-193,1 129,13 -177,1 129,12 -193,1 129,11 -209,1 129,11 -209,1 129,10 193,1 129,9 193,1 129,8
193,1 129,8 193,1 129,7 145,1 129,6 145,1 129,368 145,1 129,23 145,1 129,21 161,1 129,20 177,1
129,19 -161,1 129,18 177,1 129,17 -177,1 129,16 -193,1 129,15 -193,1 145,1 129,13 -193,1 145,1
129,12 -209,1 145,1 129,11 -209,1 129,11 -209,1 129,10 209,1 129,10 209,1 129,9 193,1 129,8
193,1 129,8 177,1 129,7 177,1 129,6 161,1 129,6 161,1 129,309 145,1 129,23 161,1 129,24 -145,1
145,1 129,22 161,1 145,1 129,21 -161,1 145,1 129,20 -161,1 145,1 129,19 -177,1 161,1 129,17
-177,1 161,1 129,16 -193,1 161,1 129,15 -193,1 161,1 129,14 -193,1 161,1 129,13 -193,1 161,1
129,13 -209,1 161,1 129,12 209,1 161,1 129,11 209,1 161,1 129,10 209,1 145,1 129,9 209,1 145,1
129,9 193,1 145,1 129,8 193,1 129,8 193,1 129,7 193,1 129,7 177,1 129,6 177,1 129,6 161,1 129,5
145,1 129,5 145,1 129,22 113,1 129,207 145,1 129,20 -129,1 145,1 129,20 -129,1 145,1 129,21
-145,1 145,1 129,22 -145,1 145,1 129,23 -161,1 161,1 129,23 -161,1 161,1 129,22 -161,1 161,1
129,20 -177,1 161,1 129,19 -193,1 161,1 129,18 -177,1 161,1 129,17 -193,1 177,1 129,16 -193,1
177,1 129,15 -209,1 177,1 129,14 209,1 177,1 129,13 209,1 177,1 129,12 209,1 177,1 129,11 209,1
161,1 129,11 209,1 161,1 129,10 209,1 161,1 129,9 209,1 161,1 129,8 193,1 145,1 129,8 193,1
145,1 129,7 193,1 145,1 129,6 177,1 129,7 177,1 129,6 177,1 129,6 161,1 129,5 161,1 129,5 145,1
129,13 113,3 129,1 113,1 129,1 113,2 129,3 113,1 129,4 113,1 129,136 -129,1 145,1 129,16 -129,1
145,1 129,17 -129,1 145,1 129,18 -129,1 145,1 129,19 -145,1 161,1 129,20 -145,1 161,1 129,21
-145,1 161,1 129,22 -161,1 161,1 129,23 -161,1 161,1 129,23 -161,1 161,1 129,22 -177,1 177,1
129,21 -177,1 177,1 129,20 -193,1 177,1 129,19 -193,1 177,1 129,18 -193,1 177,1 129,17 -193,1
177,1 129,16 -209,1 177,1 129,15 209,1 177,1 129,14 209,1 177,1 129,13 209,1 177,1 129,12 209,1
177,1 129,11 209,1 177,1 129,10 209,1 177,1 129,10 209,1 161,1 129,9 193,1 161,1 129,8 193,1
161,1 129,8 193,1 161,1 129,7 193,1 145,1 129,6 193,1 145,1 129,6 177,1 129,6 177,1 129,6 161,1
129,5 161,1 129,5 145,1 129,4 113,5 129,1 113,2 129,2 113,2 129,3 113,2 129,4 113,2 129,5 113,2
129,6 113,2 129,7 113,1 -129,1 129,9 -129,1 129,9 113,1 -129,1 129,10 113,1 -129,1 129,11 -129,2
129,12 -129,2 129,13 -129,1 -145,1 129,14 -129,1 -145,1 129,15 -129,1 -145,1 129,16 -129,1
-145,1 129,17 -129,1 -161,1 129,18 -145,1 -161,1 129,19 -145,1 -161,1 129,20 -161,2 129,21
-161,2 129,22 -161,1 177,1 129,23 -177,1 177,1 129,24 -177,1 177,1 129,23 -177,1 177,1 129,22
-193,1 177,1 129,20 -193,1 177,1 129,19 -193,1 177,1 129,18 -193,1 177,1 129,17 -193,1 177,1
129,16 209,1 177,1 129,15 209,1 177,1 129,14 209,1 177,1 129,13 209,1 177,1 129,13 209,1 177,1
129,12 209,1 177,1 129,11 209,1 177,1 129,10 209,1 177,1 129,10 193,1 177,1 129,9 193,1 161,1
129,8 193,1 161,1 129,7 193,1 161,1 129,7 193,1 145,1 129,6 177,1 145,1 129,6 177,1 145,1 129,5
177,1 129,6 161,1 129,5 113,2 97,1 113,1 -129,1 113,2 -129,1 129,2 113,1 -129,1 129,3 113,1
-129,1 129,4 113,1 -129,1 129,5 113,1 -129,1 129,6 113,1 -129,1 129,7 -129,2 129,8 -129,2 129,9
-129,2 129,10 -129,1 -145,1 129,11 -129,1 -145,1 129,12 -129,1 -145,1 129,13 -129,1 -145,1
129,14 -129,1 -161,1 129,15 -129,1 -161,1 129,16 -129,1 -161,1 129,17 -145,1 -161,1 129,18
-145,1 -161,1 129,19 -161,2 129,20 -161,2 129,21 -161,1 -177,1 129,22 -177,1 177,1 129,23 -177,1
177,1 129,24 -177,1 177,1 145,1 129,22 -193,1 177,1 145,1 129,21 -193,1 177,1 145,1 129,20
-193,1 177,1 145,1 129,19 -193,1 177,1 145,1 129,18 -193,1 177,1 145,1 129,17 209,1 177,1 145,1
129,16 209,1 177,1 145,1 129,15 209,1 177,1 145,1 129,14 209,1 177,1 145,1 129,13 209,1 177,1
145,1 129,12 209,1 177,1 145,1 129,11 209,1 177,1 129,12 209,1 177,1 129,11 193,1 177,1 129,10
193,1 177,1 129,9 193,1 161,1 129,9 193,1 161,1 129,8 193,1 161,1 129,7 193,1 161,1 129,7 177,1
145,1 129,6 177,1 145,1 129,6 177,1 145,1 129,5 113,1 97,1 -129,1 113,1 -129,1 113,1 97,1 -129,1
129,2 97,1 -129,1 129,3 97,1 -129,1 129,4 97,1 -129,1 129,5 -129,2 129,6 -129,2 129,7 -129,2
129,8 -129,1 -145,1 129,9 -129,1 -145,1 129,10 -129,1 -145,1 129,11 -129,1 -145,1 129,12 -129,1
-145,1 129,13 -129,1 -161,1 129,14 -129,1 -161,1 129,15 -129,1 -161,1 129,16 -145,1 -161,1
129,17 -145,1 -161,1 129,18 -145,1 -161,1 129,19 -161,2 129,20 -161,1 177,1 129,21 -161,1 177,1
129,22 -161,1 177,1 129,23 -177,1 177,1 145,1 129,23 -177,1 177,1 145,1 129,23 -177,1 177,1
145,1 129,22 -177,1 177,1 145,1 129,21 -193,1 177,1 145,1 129,19 193,1 177,1 145,1 129,18 193,1
177,1 145,1 129,17 193,1 177,1 145,1 129,16 193,1 177,1 145,1 129,15 193,1 177,1 145,1 129,14
193,1 177,1 145,1 129,13 193,1 177,1 145,1 129,13 193,1 177,1 145,1 129,12 193,1 177,1 145,1
129,11 193,1 177,1 129,11 193,1 177,1 129,10 193,1 177,1 129,10 193,1 161,1 129,9 193,1 161,1
129,8 193,1 161,1 129,8 177,1 161,1 129,7 177,1 161,1 129,7 177,1 145,1 129,6 97,2 -129,1 97,1
-129,1 113,1 97,1 -129,1 113,1 129,1 -129,2 129,3 -129,2 129,4 -129,2 129,5 -129,2 129,6 -129,2
129,7 -129,1 -145,1 129,8 -129,1 -145,1 129,9 -129,1 -145,1 129,10 -129,1 -145,1 129,11 -129,1
-145,1 129,12 -129,1 -145,1 129,13 -129,1 -145,1 129,14 -129,1 -161,1 129,15 -145,1 -161,1
129,16 -145,1 -161,1 129,17 -145,1 -161,1 129,18 -145,1 177,1 129,19 -161,1 177,1 129,20 -161,1
161,1 129,21 -161,1 161,1 145,1 129,21 -161,1 161,1 145,1 129,22 -177,1 177,1 145,1 129,23 193,1
177,1 145,1 129,23 193,1 177,1 145,1 129,22 193,1 177,1 145,1 129,21 193,1 177,1 145,1 129,20
193,1 177,1 145,1 129,19 193,1 177,1 145,1 129,18 193,1 177,1 145,1 129,17 193,1 177,1 145,1
129,16 193,1 177,1 145,1 129,15 193,1 177,1 145,1 129,14 193,1 177,1 145,1 129,13 193,1 177,1
145,1 129,12 193,1 177,1 145,1 129,11 193,1 177,1 145,1 129,11 193,1 177,1 129,11 193,1 161,1
129,10 193,1 161,1 129,9 177,1 161,1 129,9 177,1 161,1 129,8 177,1 161,1 129,8 177,1 145,1 129,7
97,2 -129,1 97,1 -129,1 113,1 -129,2 113,1 129,1 -129,2 129,3 -129,2 129,4 -129,2 129,5 -129,2
129,6 -129,1 -145,1 129,7 -129,1 -145,1 129,8 -129,1 -145,1 129,9 -129,1 -145,1 129,10 -129,1
-145,1 129,11 -129,1 -145,1 129,12 -129,1 -145,1 129,13 -129,1 -145,1 129,14 -129,1 -145,1
129,15 -145,1 -161,1 129,16 -145,1 161,1 129,17 -145,1 161,1 129,18 -145,1 161,1 129,19 -161,1
161,1 129,20 177,1 161,1 129,21 177,1 161,1 145,1 129,21 177,1 161,1 145,1 129,22 177,1 161,1
145,1 129,23 177,1 161,1 145,1 129,24 177,1 161,1 145,1 129,23 177,2 145,1 129,21 177,2 145,1
129,20 177,2 145,1 129,19 177,2 145,1 129,18 177,2 145,1 129,17 193,1 177,1 145,1 129,16 193,1
177,1 145,1 129,15 193,1 177,1 145,1 129,14 193,1 177,1 145,1 129,13 193,1 177,1 145,1 129,13
193,1 177,1 145,1 129,12 193,1 161,1 145,1 129,11 177,1 161,1 129,11 177,1 161,1 129,11 177,1
161,1 129,10 177,1 161,1 129,9 177,1 161,1 129,9 177,1 161,1 129,8 81,1 -129,4 113,1 -129,2
113,1 129,1 -129,2 129,3 -129,2 129,4 -129,2 129,5 -129,1 -145,1 129,6 -129,1 -145,1 129,7
-129,1 -145,1 129,8 -129,1 -145,1 129,9 -129,1 -145,1 129,10 -129,1 -145,1 129,11 -129,1 -145,1
129,12 -129,1 -145,1 129,13 -129,1 -145,1 129,14 -129,1 -145,1 129,15 -145,1 161,1 129,16 -145,1
161,1 129,17 -145,1 161,1 129,18 177,1 161,1 129,19 177,1 161,1 129,20 177,1 161,1 145,1 129,20
177,1 161,1 145,1 129,21 177,1 161,1 145,1 129,22 177,1 161,1 145,1 129,23 177,1 161,1 145,1
129,24 177,1 161,1 145,1 129,23 177,1 161,1 145,1 129,22 177,1 161,1 145,1 129,21 177,1 161,1
145,1 129,20 177,2 145,1 129,19 177,2 145,1 129,17 177,2 145,1 129,17 177,2 145,1 129,16 177,2
145,1 129,15 177,2 145,1 129,14 177,1 161,1 145,1 129,13 177,1 161,1 145,1 129,12 177,1 161,1
145,1 129,11 177,1 161,1 129,12 177,1 161,1 129,11 177,1 161,1 129,10 177,1 161,1 129,10 177,1
161,1 129,9 -129,8 113,1 129,1 -129,2 129,3 -129,2 129,4 -129,2 129,5 -129,1 -145,1 129,6 -129,1
-145,1 129,7 -129,1 -145,1 129,8 -129,1 -145,1 129,9 -129,1 -145,1 129,10 -129,1 -145,1 129,11
-129,1 -145,1 129,12 -129,1 -145,1 129,13 -129,1 161,1 129,14 -129,1 161,1 129,15 -145,1 161,1
129,16 161,2 129,17 161,2 129,18 161,2 129,19 161,2 129,20 161,2 145,1 129,20 161,2 145,1 129,21
161,2 145,1 129,22 177,1 161,1 145,1 129,23 161,2 145,1 129,24 177,1 161,1 145,1 129,23 177,1
161,1 145,1 129,22 177,1 161,1 145,1 129,21 177,1 161,1 145,1 129,20 177,1 161,1 145,1 129,19
177,1 161,1 145,1 129,18 177,1 161,1 145,1 129,17 177,1 161,1 145,1 129,16 177,1 161,1 145,1
129,15 177,1 161,1 145,1 129,14 177,1 161,1 145,1 129,13 177,1 161,1 145,1 129,13 177,1 161,1
145,1 129,12 177,1 161,1 129,12 177,1 161,1 129,11 177,1 161,1 129,11 177,1 161,1 129,10 -129,9
129,1 -129,2 129,3 -129,2 129,4 -129,2 129,5 -129,1 -145,1 129,6 -129,1 -145,1 129,7 -129,1
-145,1 129,8 -129,1 -145,1 129,9 -129,1 -145,1 129,10 -129,1 -145,1 129,11 -129,1 -145,1 129,12
-129,1 161,1 129,13 -129,1 161,1 129,14 161,2 129,15 161,2 129,16 161,2 129,17 161,2 129,18
161,2 129,19 161,2 129,20 161,2 145,1 129,20 161,2 145,1 129,21 161,2 145,1 129,22 161,2 145,1
129,23 161,2 145,1 129,24 161,2 145,1 129,24 177,1 161,1 145,1 129,23 177,1 161,1 145,1 129,22
177,1 161,1 145,1 129,20 177,1 161,1 145,1 129,19 177,1 161,1 145,1 129,18 177,1 161,1 145,1
129,17 177,1 161,1 145,1 129,16 177,1 161,1 145,1 129,15 177,1 161,1 145,1 129,15 177,1 161,1
145,1 129,14 177,1 161,1 145,1 129,13 177,1 161,1 145,1 129,12 177,1 161,1 129,12 177,1 161,1
129,12 177,1 161,1 129,11 -129,9 129,1 -129,2 129,3 -129,2 129,4 -129,1 -145,1 129,5 -129,1
-145,1 129,6 -129,1 -145,1 129,7 -129,1 -145,1 129,8 -129,1 -145,1 129,9 -129,1 -145,1 129,10
-129,1 -145,1 129,11 -129,1 161,1 129,12 161,2 129,13 161,2 129,14 161,1 145,1 129,15 161,1
145,1 129,16 161,1 145,1 129,17 161,2 129,18 161,2 129,19 161,2 129,20 161,2 145,1 129,20 161,2
145,1 129,21 161,2 145,1 129,22 161,2 145,1 129,23 161,2 145,1 129,24 161,2 145,1 129,24 161,2
145,1 129,23 177,1 161,1 145,1 129,22 177,1 161,1 145,1 129,21 177,1 161,1 145,1 129,20 177,1
161,1 145,1 129,19 177,1 161,1 145,1 129,18 177,1 161,1 145,1 129,17 177,1 161,1 145,1 129,16
177,1 161,1 145,1 129,15 177,1 161,1 145,1 129,14 177,1 161,1 145,1 129,13 177,1 161,1 145,1
129,13 177,1 161,1 129,13 177,1 161,1 129,12 -129,7 -145,1 -129,1 129,1 -129,1 -145,1 -129,1
129,2 -129,1 -145,1 129,4 -129,1 -145,1 129,5 -129,1 -145,1 129,6 -129,1 -145,1 129,7 -129,1
-145,1 129,8 -129,1 -145,1 129,9 -129,1 -145,1 129,10 -129,1 161,1 129,11 -129,1 161,1 129,12
161,2 129,13 161,1 145,1 129,14 161,1 145,1 129,15 161,1 145,1 129,16 161,1 145,1 129,17 161,1
145,1 129,18 161,2 129,19 161,2 145,1 129,19 161,2 145,1 129,20 161,2 145,1 129,21 161,2 145,1
129,22 161,2 145,1 129,23 161,2 145,1 129,24 161,2 145,1 129,25 161,2 145,1 129,24 161,2 145,1
129,22 161,2 145,1 129,21 177,1 161,1 145,1 129,20 177,1 161,1 145,1 129,19 177,1 161,1 145,1
129,18 177,1 161,1 145,1 129,17 177,1 161,1 145,1 129,16 177,1 161,1 145,1 129,15 177,1 161,1
145,1 129,15 177,1 161,1 145,1 129,14 177,1 161,1 145,1 129,13 177,1 161,1 145,1 129,12 -129,7
-145,1 -129,1 129,1 -129,1 -145,1 -129,1 129,2 -129,1 -145,1 -129,1 129,3 -129,1 -145,1 129,5
-129,1 -145,1 129,6 -129,1 -145,1 129,7 -129,1 -145,1 129,8 -129,1 -145,1 129,9 -129,1 -145,1
129,10 -129,1 161,1 129,11 161,2 129,12 161,2 129,13 161,1 145,1 129,14 161,1 145,1 129,15 161,1
145,1 129,16 161,1 145,1 129,17 161,1 145,1 129,18 161,2 129,19 161,2 145,1 129,19 161,2 145,1
129,20 161,2 145,1 129,21 161,2 145,1 129,22 161,2 145,1 129,23 161,2 145,1 129,24 161,2 145,1
129,25 161,2 145,1 129,24 161,2 145,1 129,23 161,2 145,1 129,22 161,2 145,1 129,21 161,2 145,1
129,20 177,1 161,1 145,1 129,19 177,1 161,1 145,1 129,18 177,1 161,1 145,1 129,17 177,1 161,1
145,1 129,16 177,1 161,1 145,1 129,15 177,1 161,1 145,1 129,14 177,1 161,1 145,1 129,13 177,1
161,1 145,1 129,13 -129,4 -145,1 -129,2 -145,1 -129,1 129,1 -129,1 -145,1 -129,1 129,2 -129,1
-145,1 -129,1 129,3 -129,1 -145,1 145,1 129,4 -129,1 -145,1 129,6 -129,1 -145,1 129,7 -129,1
-145,1 129,8 -129,1 -145,1 129,9 -129,1 161,1 129,10 161,2 129,11 161,2 129,12 161,2 129,13
161,1 145,1 129,14 161,1 145,1 129,15 161,1 145,1 129,16 161,1 145,1 129,17 161,1 145,2 129,17
161,2 145,1 129,18 161,2 145,1 129,19 161,2 145,1 129,20 161,2 145,1 129,21 161,2 145,1 129,22
161,2 145,1 129,23 161,2 145,1 129,24 161,2 145,1 129,25 161,2 145,1 129,25 161,2 145,1 129,23
161,2 145,1 129,22 161,2 145,1 129,21 161,2 145,1 129,20 161,2 145,1 129,19 161,2 145,1 129,18
177,1 161,1 145,1 129,17 177,1 161,1 145,1 129,16 177,1 161,1 145,1 129,15 161,2 145,1 129,15
161,2 145,1 129,14 -129,4 -145,1 -129,2 -145,1 -129,1 129,1 -129,1 -145,1 -129,1 129,2 -129,1
-145,1 -129,1 129,3 -129,1 -145,1 145,1 129,4 -129,1 -145,1 145,1 129,5 -129,1 -145,1 129,7
-129,1 -145,1 129,8 -129,1 -145,1 129,9 -129,1 161,1 129,10 161,2 129,11 161,2 129,12 161,2
129,13 161,1 145,1 129,14 161,1 145,1 129,15 161,1 145,1 129,16 161,1 145,2 129,16 161,1 145,2
129,17 161,2 145,1 129,18 161,2 145,1 129,19 161,2 145,1 129,20 161,2 145,1 129,21 161,2 145,1
129,22 161,2 145,1 129,23 161,2 145,1 129,24 161,2 145,1 129,25 161,2 145,1 129,25 161,2 145,1
129,24 161,2 145,1 129,23 161,2 145,1 129,22 161,2 145,1 129,20 161,2 145,1 129,19 161,2 145,1
129,19 161,2 145,1 129,18 161,2 145,1 129,17 177,1 161,1 145,1 129,16 161,2 145,1 129,15 -129,2
-145,1 -129,1 -145,1 -129,2 -145,1 -129,1 129,1 -129,1 -145,1 -129,1 129,2 -129,1 -145,1 -129,1
129,3 -129,1 -145,1 145,1 129,4 -129,1 -145,1 145,1 129,5 -129,1 -145,1 145,1 129,6 -129,1
-145,1 145,1 129,7 -129,1 161,1 129,9 161,2 129,10 161,2 129,11 161,2 129,12 161,2 129,13 161,1
145,1 129,14 161,1 145,1 129,15 161,1 145,2 129,15 161,1 145,2 129,16 161,2 145,1 129,17 161,2
145,1 129,18 161,2 145,1 129,19 161,2 145,1 129,20 161,2 145,1 129,21 161,2 145,1 129,22 161,2
145,1 129,23 161,2 145,1 129,24 161,2 145,1 129,25 161,2 145,1 129,25 161,2 145,1 129,24 161,2
145,1 129,23 161,2 145,1 129,22 161,2 145,1 129,21 161,2 145,1 129,20 161,2 145,1 129,19 161,2
145,1 129,18 161,2 145,1 129,17 161,2 145,1 129,16 -129,2 -145,1 -129,1 -145,1 -129,2 -161,1
-129,1 129,1 -129,1 -161,1 -129,1 129,2 -129,1 -145,1 -129,1 129,3 -129,1 -145,1 145,1 129,4
-129,1 -145,1 145,1 129,5 -129,1 -145,1 145,1 129,6 -129,1 -145,1 145,1 129,7 -129,1 161,1 145,1
129,8 161,2 145,1 129,9 161,2 145,1 129,10 161,2 145,1 129,11 161,2 145,1 129,12 161,2 145,1
129,13 161,2 145,1 129,14 161,2 145,1 129,15 161,2 145,1 129,16 161,2 145,1 129,17 161,2 145,1
129,18 161,2 145,1 129,19 161,2 145,1 129,20 161,2 145,1 129,21 161,2 145,1 129,22 161,2 145,1
129,23 161,2 145,1 129,24 161,2 145,1 129,25 161,2 145,1 129,26 161,2 145,1 129,25 161,2 145,1
129,24 161,2 145,1 129,23 161,2 145,1 129,21 161,2 145,1 129,20 161,2 145,1 129,19 161,2 145,1
129,19 161,2 145,1 129,18 -129,2 -145,1 -129,1 -161,1 -129,2 -161,1 -129,1 129,1 -129,1 -161,1
-129,1 129,2 -129,1 -161,1 -129,1 129,3 -129,1 -145,1 161,1 129,4 -129,1 -145,1 145,1 129,5
-129,1 -145,1 145,1 129,6 -129,1 -145,1 145,1 129,7 177,1 161,1 145,1 129,8 161,2 145,1 129,9
161,2 145,1 129,10 161,2 145,1 129,11 161,2 145,1 129,12 161,2 145,1 129,13 161,2 145,1 129,14
161,2 145,1 129,15 161,2 145,1 129,16 161,2 145,1 129,17 161,2 145,1 129,18 161,2 145,1 129,19
161,2 145,1 129,20 161,2 145,1 129,21 161,2 145,1 129,22 161,2 145,1 129,23 161,2 145,1 129,24
161,2 145,1 129,25 161,2 145,1 129,26 161,2 145,1 129,25 161,2 145,1 129,24 161,2 145,1 129,23
161,2 145,1 129,22 161,2 145,1 129,21 161,2 145,1 129,20 161,2 145,1 129,19 161,2 145,1 129,18
-129,2 -145,1 -129,1 -161,1 -129,2 -161,1 -129,1 145,1 -129,1 -161,1 -129,1 129,2 -129,1 -161,1
-129,1 129,3 -129,1 -161,1 161,1 129,4 -129,1 -145,1 145,1 129,5 -129,1 -145,1 145,1 129,6
-129,1 177,1 145,1 129,7 177,1 161,1 145,1 129,8 161,2 145,1 129,9 161,2 145,1 129,10 161,2
145,1 129,11 161,2 145,1 129,12 161,2 145,1 129,13 161,2 145,1 129,14 161,2 145,1 129,15 161,2
145,1 129,16 161,2 145,1 129,17 161,2 145,1 129,18 161,2 145,1 129,19 161,2 145,1 129,20 161,2
145,1 129,21 161,2 145,1 129,22 161,2 145,1 129,23 161,2 145,1 129,24 161,2 145,1 129,25 161,2
145,1 129,26 161,2 145,1 129,26 161,2 145,1 129,25 161,2 145,1 129,24 161,2 145,1 129,22 161,2
145,1 129,21 161,2 145,1 129,20 161,2 145,1 129,19 -129,2 -145,1 -129,1 -161,1 -129,2 -161,1
-129,1 145,1 -129,1 -161,1 -129,1 145,1 129,1 -129,1 -161,1 -145,1 129,3 -129,1 -161,1 161,1
129,4 -129,1 -161,1 145,1 129,5 -129,1 -145,1 145,1 129,6 -129,1 177,1 145,1 129,7 177,1 161,1
145,1 129,8 161,2 145,1 129,9 161,2 145,1 129,10 161,2 145,1 129,11 161,2 145,1 129,12 161,2
145,1 129,13 161,2 145,1 129,14 161,2 145,1 129,15 161,2 145,1 129,16 161,2 145,1 129,17 161,2
145,1 129,18 161,2 145,1 129,19 161,2 145,1 129,20 161,2 145,1 129,21 161,2 145,1 129,22 161,2
145,1 129,23 161,2 145,1 129,24 161,2 145,1 129,25 161,2 145,1 129,26 161,2 145,1 129,26 161,2
145,1 129,25 161,2 145,1 129,24 161,2 145,1 129,23 161,2 145,1 129,22 161,2 145,1 129,21 -129,2
-161,1 -129,1 -161,1 -129,2 -177,1 -145,1 145,1 -129,1 -161,1 -145,1 145,1 129,1 -129,1 -161,1
-145,1 145,1 129,2 -129,1 -161,1 161,1 145,1 129,3 -145,1 -161,1 161,1 129,5 -145,1 -161,1 161,1
129,6 -145,1 177,1 145,1 129,7 177,2 145,1 129,8 177,1 161,1 145,1 129,9 161,2 145,1 129,10
161,2 145,1 129,11 161,2 145,1 129,12 161,2 145,1 129,13 161,2 145,1 129,14 161,2 145,1 129,15
161,2 145,1 129,16 161,2 145,1 129,17 161,2 145,1 129,18 161,2 145,1 129,19 161,2 145,1 129,20
161,2 145,2 129,20 161,2 145,2 129,21 161,2 145,2 129,22 161,2 145,2 129,23 161,2 145,2 129,24
161,2 145,2 129,25 161,2 145,2 129,26 161,2 145,2 129,25 161,2 145,2 129,24 161,2 145,2 129,22
161,2 145,2 129,21 161,2 145,2 129,20 -129,2 -161,1 -129,1 -177,1 -145,1 -129,1 -177,1 -145,1
161,1 -145,1 -161,1 -145,1 145,1 129,1 -145,1 -161,1 -145,1 145,1 129,2 -145,1 -161,1 161,1
145,1 129,3 -145,1 -161,1 161,1 145,1 129,4 -145,1 -161,1 161,1 145,1 129,5 -145,1 177,1 161,1
145,1 129,6 177,2 145,1 129,8 177,1 161,1 145,1 129,9 161,2 145,1 129,10 161,2 145,1 129,11
161,2 145,1 129,12 161,2 145,1 129,13 161,2 145,1 129,14 161,2 145,1 129,15 161,2 145,1 129,16
161,2 145,2 129,16 161,2 145,2 129,17 161,2 145,2 129,18 161,2 145,2 129,19 161,2 145,2 129,20
161,2 145,2 129,21 161,2 145,2 129,22 161,2 145,2 129,23 161,2 145,2 129,24 161,2 145,2 129,25
161,2 145,2 129,26 161,2 145,2 129,25 161,2 145,2 129,24 161,2 145,2 129,23 161,2 145,2 129,22
-129,2 -161,1 -145,1 -177,1 -145,2 -177,1 -145,1 161,1 -145,1 -177,1 -145,1 145,1 129,1 -145,1
-161,1 -145,1 145,1 129,2 -145,1 -161,1 177,1 145,1 129,3 -145,1 -161,1 161,1 145,1 129,4 -145,1
-161,1 161,1 145,1 129,5 193,1 177,1 161,1 145,1 129,6 177,2 161,1 145,1 129,7 177,2 145,2 129,8
177,1 161,1 145,2 129,9 161,2 145,2 129,10 161,2 145,2 129,11 161,2 145,2 129,12 161,2 145,2
129,13 161,2 145,2 129,14 161,2 145,2 129,15 161,2 145,2 129,16 161,2 145,2 129,17 161,2 145,2
129,18 161,2 145,2 129,19 161,2 145,2 129,20 161,2 145,2 129,21 161,2 145,2 129,22 161,2 145,2
129,23 161,2 145,2 129,24 161,2 145,2 129,25 161,3 145,1 129,26 161,3 145,1 129,26 161,3 145,1
129,25 161,2 145,2 129,24 -129,2 -177,1 -145,1 -177,1 -145,2 -177,1 -145,1 161,1 -145,1 -177,1
-145,1 161,1 129,1 -145,1 -161,1 -145,1 145,1 129,2 -145,1 -161,1 177,1 145,1 129,3 -145,1
-161,1 161,1 145,1 129,4 -145,1 193,1 161,1 145,1 129,5 193,1 177,1 161,1 145,1 129,6 177,2
161,1 145,1 129,7 177,2 161,1 145,1 129,8 177,1 161,2 145,1 129,9 177,1 161,1 145,2 129,10 161,2
145,2 129,11 161,2 145,2 129,12 161,2 145,2 129,13 161,2 145,2 129,14 161,2 145,2 129,15 161,2
145,2 129,16 161,2 145,2 129,17 161,2 145,2 129,18 161,2 145,2 129,19 161,2 145,2 129,20 161,2
145,2 129,21 161,3 145,1 129,22 161,3 145,1 129,23 161,3 145,1 129,24 161,3 145,1 129,25 161,3
145,1 129,26 161,3 145,1 129,26 177,1 161,2 145,1 129,25 177,1 161,2 145,1 129,24 -129,1 -145,1
-177,1 -145,1 -177,1 -145,2 -193,1 -145,1 177,1 -145,1 -177,1 -161,1 161,1 145,1 -145,1 -177,1
-145,1 161,1 145,1 129,1 -145,1 -161,1 177,1 145,2 129,2 -145,1 -161,1 161,1 145,1 129,4 -145,1
193,1 161,1 145,1 129,5 193,1 177,1 161,1 145,1 129,6 177,2 161,1 145,1 129,7 177,2 161,1 145,1
129,8 177,2 161,1 145,1 129,9 177,1 161,2 145,1 129,10 161,3 145,1 129,11 161,3 145,1 129,12
161,2 145,2 129,13 161,2 145,2 129,14 161,2 145,2 129,15 161,2 145,2 129,16 161,2 145,2 129,17
161,3 145,1 129,18 161,3 145,1 129,19 161,3 145,1 129,20 161,3 145,1 129,21 161,3 145,1 129,22
161,3 145,1 129,23 161,3 145,1 129,24 161,3 145,1 129,25 177,1 161,2 145,1 129,26 177,1 161,2
145,1 129,27 177,1 161,2 145,1 129,26 -129,1 -145,1 -177,1 -161,1 -193,1 -161,2 -193,1 -161,1
177,1 -161,1 -177,1 -161,1 161,1 145,1 -161,1 -177,1 -161,1 161,1 145,1 129,1 -161,1 -177,1
177,1 161,1 145,1 129,2 -161,2 177,1 161,1 145,1 129,3 -161,1 193,1 161,1 145,2 129,4 193,1
177,1 161,1 145,2 129,5 177,2 161,1 145,1 129,7 177,2 161,1 145,1 129,8 177,2 161,1 145,1 129,9
177,2 161,1 145,1 129,10 177,1 161,2 145,1 129,11 177,1 161,2 145,1 129,12 161,3 145,1 129,13
161,3 145,1 129,14 161,3 145,1 129,15 161,3 145,1 129,16 161,3 145,1 129,17 161,3 145,1 129,18
161,3 145,1 129,19 161,3 145,1 129,20 161,3 145,1 129,21 161,3 145,1 129,22 161,3 145,1 129,23
161,3 145,1 129,24 177,1 161,2 145,1 129,25 177,1 161,2 145,1 129,26 177,1 161,2 145,1 129,27
177,1 161,2 145,1 129,26 -145,2 -177,1 -161,1 -193,1 -161,2 -193,1 -161,1 193,1 -161,1 -177,1
-161,1 177,1 145,1 -161,1 -177,1 -161,1 161,1 145,1 129,1 -161,1 -177,1 177,1 161,1 145,1 129,2
-161,1 -177,1 177,1 161,1 145,1 129,3 -161,1 193,1 177,1 161,1 145,1 129,4 193,2 161,1 145,2
129,5 177,2 161,1 145,2 129,6 177,2 161,1 145,2 129,7 177,2 161,1 145,2 129,8 177,2 161,1 145,2
129,9 177,2 161,1 145,2 129,10 177,1 161,2 145,2 129,11 177,1 161,2 145,2 129,12 177,1 161,2
145,2 129,13 161,3 145,2 129,14 161,3 145,2 129,15 161,3 145,2 129,16 161,3 145,2 129,17 161,3
145,2 129,18 161,3 145,2 129,19 161,3 145,2 129,20 177,1 161,2 145,2 129,21 177,1 161,2 145,2
129,22 177,1 161,2 145,2 129,23 177,1 161,2 145,2 129,24 177,1 161,2 145,2 129,25 177,1 161,2
145,2 129,26 -145,1 -161,1 -193,1 -161,1 -193,1 -161,2 -193,1 -161,1 193,1 -161,1 -193,1 -161,1
177,1 161,1 -161,1 -177,1 -161,1 161,1 145,1 129,1 -161,1 -177,1 193,1 161,1 145,1 129,2 -161,1
-177,1 177,1 161,1 145,1 129,3 -161,1 193,1 177,1 161,1 145,1 129,4 193,2 177,1 161,1 145,1
129,5 193,1 177,1 161,2 145,1 129,6 177,2 161,1 145,2 129,7 177,2 161,1 145,2 129,8 177,2 161,1
145,2 129,9 177,2 161,1 145,2 129,10 177,2 161,1 145,2 129,11 177,2 161,1 145,2 129,12 177,1
161,2 145,2 129,13 177,1 161,2 145,2 129,14 177,1 161,2 145,2 129,15 177,1 161,2 145,2 129,16
177,1 161,2 145,2 129,17 177,1 161,2 145,2 129,18 177,1 161,2 145,2 129,19 177,1 161,2 145,2
129,20 177,1 161,2 145,2 129,21 177,1 161,2 145,2 129,22 177,1 161,2 145,2 129,23 177,1 161,2
145,2 129,24 177,1 161,2 145,2 129,25 177,1 161,2 145,2 129,26 -145,1 -161,1 -193,1 -177,1
-193,1 -161,1 -177,1 -193,1 -161,1 193,1 -161,1 -193,1 -161,1 177,1 161,1 -161,1 -177,1 -161,1
177,1 161,1 145,1 -161,1 -177,1 193,1 161,1 145,2 129,1 -161,1 -177,1 177,1 161,1 145,2 129,2
209,1 193,1 177,1 161,1 145,1 129,4 193,2 177,1 161,1 145,1 129,5 193,1 177,1 161,2 145,1 129,6
177,2 161,2 145,1 129,7 177,2 161,2 145,1 129,8 177,2 161,1 145,2 129,9 177,2 161,1 145,2 129,10
177,2 161,1 145,2 129,11 177,2 161,1 145,2 129,12 177,2 161,1 145,2 129,13 177,2 161,1 145,2
129,14 177,1 161,2 145,2 129,15 177,1 161,2 145,2 129,16 177,1 161,2 145,2 129,17 177,1 161,2
145,2 129,18 177,1 161,2 145,2 129,19 177,1 161,2 145,2 129,20 177,1 161,2 145,2 129,21 177,1
161,2 145,2 129,22 177,2 161,1 145,2 129,23 177,2 161,1 145,2 129,24 177,2 161,1 145,2 129,25
-161,2 -193,1 -177,1 -193,1 -161,1 -177,1 -193,1 -161,1 193,1 -177,1 -193,1 -177,1 177,1 161,1
-177,2 209,1 177,1 161,1 145,1 -161,1 -177,1 193,1 177,1 161,1 145,1 129,1 -161,1 209,1 177,1
161,1 145,2 129,2 209,1 193,1 177,1 161,1 145,2 129,3 193,2 177,1 161,1 145,2 129,4 193,2 177,1
161,1 145,2 129,5 193,1 177,1 161,2 145,1 129,7 177,2 161,2 145,1 129,8 177,2 161,2 145,1 129,9
177,2 161,2 145,1 129,10 177,2 161,2 145,1 129,11 177,2 161,2 145,1 129,12 177,2 161,1 145,2
129,13 177,2 161,1 145,2 129,14 177,2 161,1 145,2 129,15 177,2 161,1 145,2 129,16 177,2 161,1
145,2 129,17 177,2 161,1 145,2 129,18 177,2 161,2 145,1 129,19 177,2 161,2 145,1 129,20 177,2
161,2 145,1 129,21 177,2 161,2 145,1 129,22 177,2 161,2 145,1 129,23 177,2 161,2 145,1 129,24
177,2 161,2 145,1 129,25 -161,1 -177,1 -193,1 -177,1 -209,1 -177,2 -209,1 -177,1 -161,1 -177,1
-193,1 -177,1 193,1 161,1 -177,1 -193,1 209,1 177,1 161,1 145,1 -177,2 193,1 177,1 161,1 145,1
129,1 -177,1 209,1 193,1 177,1 161,1 145,1 129,2 209,1 193,1 177,1 161,2 145,1 129,3 193,2 177,1
161,1 145,2 129,4 193,2 177,1 161,1 145,2 129,5 193,1 177,2 161,1 145,2 129,6 177,3 161,1 145,2
129,7 177,2 161,2 145,2 129,8 177,2 161,2 145,2 129,9 177,2 161,2 145,2 129,10 177,2 161,2 145,2
129,11 177,2 161,2 145,2 129,12 177,2 161,2 145,2 129,13 177,2 161,2 145,2 129,14 177,2 161,2
145,2 129,15 177,2 161,2 145,2 129,16 177,2 161,2 145,2 129,17 177,2 161,2 145,2 129,18 177,2
161,2 145,2 129,19 177,2 161,2 145,2 129,20 177,2 161,2 145,2 129,21 177,2 161,2 145,2 129,22
177,2 161,2 145,2 129,23 -161,1 -177,1 -193,1 -177,1 -209,1 -177,2 -209,1 -177,1 -161,1 -177,1
-193,1 -177,1 193,1 161,1 -177,1 -193,1 209,1 177,1 161,1 145,1 -177,1 -193,1 193,1 177,1 161,1
145,2 -177,1 209,1 193,1 177,1 161,1 145,1 129,2 209,2 177,2 161,1 145,1 129,3 193,2 177,1 161,2
145,1 129,4 193,2 177,1 161,2 145,1 129,5 193,2 177,1 161,1 145,2 129,6 193,1 177,2 161,1 145,2
129,7 177,3 161,1 145,2 129,8 177,2 161,2 145,2 129,9 177,2 161,2 145,2 129,10 177,2 161,2 145,2
129,11 177,2 161,2 145,2 129,12 177,2 161,2 145,2 129,13 177,2 161,2 145,2 129,14 177,2 161,2
145,2 129,15 177,2 161,2 145,2 129,16 177,2 161,2 145,2 129,17 177,2 161,2 145,2 129,18 177,2
161,2 145,2 129,19 177,2 161,2 145,2 129,20 177,2 161,2 145,2 129,21 177,2 161,2 145,2 129,22
177,2 161,2 145,2 129,23 -177,2 -209,1 -193,1 -209,1 -177,1 -193,1 -209,1 -177,1 -161,1 -177,1
-193,1 -177,1 193,1 177,1 -177,1 -193,1 209,1 177,1 161,2 -177,1 -193,1 193,1 177,1 161,1 145,2
-177,1 209,1 193,1 177,1 161,1 145,2 129,1 209,2 193,1 177,1 161,1 145,2 129,2 209,1 193,1 177,1
161,2 145,2 129,3 193,2 177,1 161,2 145,1 129,5 193,2 177,1 161,2 145,1 129,6 193,2 177,1 161,2
145,1 129,7 193,1 177,2 161,2 145,1 129,8 177,3 161,1 145,2 129,9 177,3 161,1 145,2 129,10 177,2
161,2 145,2 129,11 177,2 161,2 145,2 129,12 177,2 161,2 145,2 129,13 177,2 161,2 145,2 129,14
177,2 161,2 145,2 129,15 177,2 161,2 145,2 129,16 177,2 161,2 145,2 129,17 177,2 161,2 145,2
129,18 177,2 161,2 145,2 129,19 177,2 161,2 145,2 129,20 177,2 161,2 145,2 129,21 177,2 161,2
145,2 129,22 -177,1 -193,1 -209,1 -193,1 -209,1 -177,1 -193,1 -209,1 -177,1 -161,1 -193,2 -177,1
193,1 177,1 -177,1 -193,1 209,1 193,1 177,1 161,1 -177,1 -193,1 209,1 177,1 161,2 145,1 -177,1
209,1 193,1 177,1 161,2 145,1 129,1 209,2 193,1 177,1 161,1 145,2 129,2 209,1 193,1 177,2 161,1
145,2 129,3 193,2 177,2 161,1 145,2 129,4 193,2 177,1 161,2 145,2 129,5 193,2 177,1 161,2 145,2
129,6 193,1 177,2 161,2 145,2 129,7 177,3 161,2 145,2 129,8 177,3 161,2 145,2 129,9 177,3 161,2
145,1 129,11 177,3 161,2 145,1 129,12 177,3 161,1 145,2 129,13 177,2 161,2 145,2 129,14 177,2
161,2 145,2 129,15 177,2 161,2 145,2 129,16 177,2 161,2 145,2 129,17 177,2 161,2 145,2 129,18
177,2 161,2 145,2 129,19 177,2 161,2 145,2 129,20 177,2 161,2 145,2 129,21 177,2 161,2 145,2
129,22 -177,1 -193,1 -209,1 -193,1 -209,1 -177,1 -193,1 -209,1 -177,1 -161,1 -193,1 -209,1
-177,1 193,1 177,1 -193,2 209,1 193,1 177,1 161,1 -177,1 -193,1 209,1 177,2 161,1 145,1 -177,1
209,1 193,1 177,1 161,2 145,1 129,1 209,2 193,1 177,1 161,2 145,1 129,2 209,1 193,2 177,1 161,1
145,2 129,3 193,2 177,2 161,1 145,2 129,4 193,2 177,2 161,1 145,2 129,5 193,2 177,1 161,2 145,2
129,6 193,2 177,1 161,2 145,2 129,7 193,1 177,2 161,2 145,2 129,8 193,1 177,2 161,2 145,2 129,9
177,3 161,2 145,2 129,10 177,3 161,2 145,2 129,11 177,3 161,2 145,2 129,12 177,3 161,2 145,2
129,13 177,3 161,2 145,2 129,14 177,3 161,2 145,2 129,15 177,3 161,2 145,2 129,16 177,3 161,2
145,2 129,17 177,3 161,2 145,2 129,18 177,3 161,2 145,2 129,19 177,3 161,2 145,2 129,20 177,3
161,2 145,2 129,21 -193,2 -209,2 -225,1 -193,2 -209,1 -193,1 -177,1 -193,1 -209,1 -193,1 209,1
177,1 -193,2 225,1 193,1 177,1 161,1 -193,2 209,1 193,1 177,1 161,1 145,1 -177,1 225,1 193,1
177,2 161,1 145,2 209,2 193,1 177,1 161,2 145,2 129,1 209,2 193,1 177,1 161,2 145,2 129,2 209,1
193,2 177,1 161,2 145,1 129,4 193,2 177,2 161,2 145,1 129,5 193,2 177,2 161,1 145,2 129,6 193,2
177,2 161,1 145,2 129,7 193,2 177,1 161,2 145,2 129,8 193,1 177,2 161,2 145,2 129,9 193,1 177,2
161,2 145,2 129,10 177,3 161,2 145,2 129,11 177,3 161,2 145,2 129,12 177,3 161,2 145,2 129,13
177,3 161,2 145,2 129,14 177,3 161,2 145,2 129,15 177,3 161,2 145,2 129,16 177,3 161,2 145,2
129,17 177,3 161,2 145,2 129,18 177,3 161,2 145,2 129,19 177,3 161,2 145,2 129,20 -193,1 -209,1
-225,1 -209,1 -225,1 -193,1 -209,1 -225,1 -193,1 -177,1 -193,1 -209,1 -193,1 209,1 193,1 -193,1
-209,1 225,1 193,1 177,1 161,1 -193,2 209,1 193,1 177,1 161,2 241,1 225,1 193,2 177,1 161,1
145,2 225,1 209,1 193,1 177,2 161,1 145,2 129,1 209,2 193,1 177,2 161,1 145,2 129,2 209,1 193,2
177,1 161,2 145,2 129,3 193,3 177,1 161,2 145,2 129,4 193,2 177,2 161,2 145,2 129,5 193,2 177,2
161,2 145,2 129,6 193,2 177,2 161,2 145,2 129,7 193,2 177,2 161,2 145,1 129,9 193,2 177,1 161,2
145,2 129,10 193,1 177,2 161,2 145,2 129,11 193,1 177,2 161,2 145,2 129,12 177,3 161,2 145,2
129,13 177,3 161,2 145,2 129,14 177,3 161,2 145,2 129,15 177,3 161,2 145,2 129,16 177,3 161,2
145,2 129,17 177,3 161,2 145,2 129,18 177,3 161,2 145,2 129,19 177,3 161,2 145,2 129,20 -193,1
-209,1 -225,1 -209,1 -225,1 -193,1 -209,1 -225,1 -193,1 -177,1 -193,1 -209,1 -193,1 209,1 193,1
-193,1 -209,1 225,1 193,1 177,2 -193,2 209,1 193,1 177,1 161,2 241,1 225,1 209,1 193,1 177,1
161,2 145,1 225,1 209,1 193,2 177,1 161,2 145,1 129,1 209,2 193,1 177,2 161,1 145,2 129,2 209,2
193,1 177,2 161,1 145,2 129,3 209,1 193,2 177,1 161,2 145,2 129,4 193,2 177,2 161,2 145,2 129,5
193,2 177,2 161,2 145,2 129,6 193,2 177,2 161,2 145,2 129,7 193,2 177,2 161,2 145,2 129,8 193,2
177,2 161,2 145,2 129,9 193,2 177,2 161,2 145,2 129,10 193,1 177,2 161,3 145,2 129,11 193,1
177,2 161,3 145,2 129,12 193,1 177,2 161,3 145,2 129,13 193,1 177,2 161,3 145,2 129,14 177,3
161,2 145,2 129,16 177,3 161,2 145,2 129,17 177,3 161,2 145,2 129,18 177,3 161,2 145,2 129,19
177,3 161,2 145,2 129,20 -209,1 -225,4 -193,1 -209,1 -225,1 -193,1 -177,1 -209,2 -193,1 209,1
193,1 -193,1 -209,1 225,1 209,1 193,1 177,1 -193,1 241,1 209,1 193,1 177,2 161,1 241,1 225,1
209,1 193,1 177,2 161,1 145,1 225,1 209,1 193,2 177,1 161,2 145,2 209,2 193,1 177,2 161,2 145,2
129,1 209,2 193,1 177,2 161,2 145,2 129,2 209,1 193,2 177,2 161,2 145,1 129,4 193,3 177,1 161,2
145,2 129,5 193,3 177,1 161,2 145,2 129,6 193,2 177,2 161,2 145,2 129,7 193,2 177,2 161,2 145,2
129,8 193,2 177,2 161,2 145,2 129,9 193,2 177,2 161,2 145,2 129,10 193,2 177,2 161,2 145,2
129,11 193,2 177,2 161,2 145,2 129,12 193,1 177,3 161,2 145,2 129,13 193,1 177,3 161,2 145,2
129,14 193,1 177,3 161,2 145,2 129,15 193,1 177,3 161,2 145,2 129,16 193,1 177,3 161,2 145,2
129,17 193,1 177,2 161,3 145,2 129,18 -209,1 -225,3 -241,1 -193,1 -209,1 -225,1 -193,1 241,1
-209,2 -193,1 209,1 193,1 -209,2 225,1 209,1 193,1 177,1 -193,1 241,1 209,1 193,2 177,1 161,1
241,1 225,1 209,1 193,1 177,2 161,1 145,1 225,1 209,2 193,1 177,2 161,1 145,2 209,2 193,2 177,1
161,2 145,2 129,1 209,2 193,1 177,2 161,2 145,2 129,2 209,2 193,1 177,2 161,2 145,2 129,3 209,1
193,2 177,2 161,2 145,2 129,4 193,3 177,2 161,2 145,2 129,5 193,3 177,2 161,2 145,2 129,6 193,2
177,2 161,2 145,2 129,8 193,2 177,2 161,2 145,2 129,9 193,2 177,2 161,2 145,2 129,10 193,2 177,2
161,2 145,2 129,11 193,2 177,2 161,2 145,2 129,12 193,2 177,2 161,2 145,2 129,13 193,2 177,2
161,2 145,2 129,14 193,1 177,3 161,2 145,2 129,15 193,1 177,3 161,2 145,2 129,16 193,1 177,3
161,2 145,2 129,17 -209,1 -225,3 -241,1 -193,1 -225,2 -209,1 241,1 -209,1 -225,1 -209,1 225,1
193,1 -209,2 225,1 209,1 193,1 177,1 -193,1 241,1 225,1 209,1 193,1 177,1 161,1 241,1 225,1
209,1 193,2 177,1 161,2 225,2 209,1 193,1 177,2 161,2 145,1 209,2 193,2 177,2 161,1 145,2 129,1
209,2 193,2 177,1 161,2 145,2 129,2 209,2 193,1 177,2 161,2 145,2 129,3 209,1 193,2 177,2 161,2
145,2 129,4 209,1 193,2 177,2 161,2 145,2 129,5 193,3 177,2 161,2 145,2 129,6 193,3 177,2 161,2
145,2 129,7 193,2 177,2 161,3 145,2 129,8 193,2 177,2 161,3 145,2 129,9 193,2 177,2 161,3 145,2
129,10 193,2 177,2 161,2 145,3 129,11 193,2 177,2 161,2 145,2 129,13 193,2 177,2 161,2 145,2
129,14 193,2 177,2 161,2 145,2 129,15 193,2 177,2 161,2 145,2 129,16 193,2 177,2 161,2 145,2
129,17 -225,1 -241,1 -225,2 -241,1 -209,1 -225,2 -209,1 241,1 -209,1 -225,1 -209,1 225,1 209,1
-209,2 225,1 209,1 193,1 177,1 -209,1 241,1 225,1 209,1 193,1 177,2 241,1 225,1 209,1 193,2
177,1 161,2 225,2 209,1 193,1 177,2 161,2 145,1 225,1 209,2 193,1 177,2 161,2 145,2 209,2 193,2
177,2 161,2 145,2 129,1 209,2 193,2 177,2 161,1 145,2 129,3 209,2 193,1 177,2 161,2 145,2 129,4
209,1 193,2 177,2 161,2 145,2 129,5 193,3 177,2 161,2 145,2 129,6 193,3 177,2 161,2 145,2 129,7
193,3 177,2 161,2 145,2 129,8 193,2 177,3 161,2 145,2 129,9 193,2 177,3 161,2 145,2 129,10 193,2
177,2 161,3 145,2 129,11 193,2 177,2 161,3 145,2 129,12 193,2 177,2 161,3 145,2 129,13 193,2
177,2 161,3 145,2 129,14 193,2 177,2 161,3 145,2 129,15 -225,1 -241,4 -209,1 -225,2 -209,1 241,1
-209,1 -225,1 257,1 225,1 209,1 -209,2 225,1 209,1 193,2 -209,1 241,1 225,1 209,1 193,1 177,2
241,1 225,1 209,2 193,1 177,2 161,1 225,2 209,1 193,2 177,1 161,2 145,1 225,1 209,2 193,1 177,2
161,2 145,2 209,2 193,2 177,2 161,2 145,2 129,1 209,2 193,2 177,2 161,2 145,2 129,2 209,2 193,2
177,2 161,2 145,2 129,3 209,2 193,1 177,2 161,3 145,2 129,4 209,1 193,2 177,2 161,2 145,3 129,5
193,3 177,2 161,2 145,2 129,7 193,3 177,2 161,2 145,2 129,8 193,3 177,2 161,2 145,2 129,9 193,3
177,2 161,2 145,2 129,10 193,2 177,3 161,2 145,2 129,11 193,2 177,3 161,2 145,2 129,12 193,2
177,3 161,2 145,2 129,13 193,2 177,3 161,2 145,2 129,14 -225,1 -241,4 -209,1 -225,1 -241,1
-209,1 241,1 -225,2 257,1 225,1 209,1 -209,1 -225,1 241,1 209,2 193,1 257,1 241,1 225,1 209,1
193,2 177,1 241,1 225,1 209,2 193,1 177,2 161,1 225,2 209,1 193,2 177,2 161,2 225,2 209,1 193,2
177,2 161,1 145,2 209,3 193,1 177,2 161,2 145,2 129,1 209,2 193,2 177,2 161,2 145,2 129,2 209,2
193,2 177,2 161,2 145,2 129,3 209,2 193,2 177,2 161,2 145,2 129,4 209,2 193,2 177,2 161,2 145,2
129,5 209,1 193,2 177,3 161,2 145,2 129,6 193,3 177,2 161,3 145,2 129,7 193,3 177,2 161,3 145,2
129,8 193,3 177,2 161,2 145,3 129,9 193,3 177,2 161,2 145,3 129,10 193,3 177,2 161,2 145,2
129,12 193,3 177,2 161,2 145,2 129,13 193,2 177,3 161,2 145,2 129,14 -241,5 -209,1 -225,1 -241,1
-209,1 241,1 -225,2 257,1 225,1 209,1 -209,1 -225,1 241,1 225,1 209,1 193,1 257,1 241,1 225,1
209,1 193,2 177,1 241,1 225,2 209,1 193,2 177,1 161,1 225,2 209,2 193,1 177,2 161,2 225,2 209,1
193,2 177,2 161,2 145,1 225,1 209,2 193,2 177,2 161,2 145,2 209,3 193,1 177,2 161,3 145,2 129,1
209,2 193,2 177,2 161,2 145,2 129,3 209,2 193,2 177,2 161,2 145,2 129,4 209,2 193,2 177,2 161,2
145,2 129,5 209,1 193,3 177,2 161,2 145,2 129,6 209,1 193,2 177,3 161,2 145,2 129,7 193,3 177,3
161,2 145,2 129,8 193,3 177,2 161,3 145,2 129,9 193,3 177,2 161,3 145,2 129,10 193,3 177,2 161,3
145,2 129,11 193,3 177,2 161,3 145,2 129,12 -241,1 -257,1 -241,3 -209,1 -225,1 -241,1 -209,1
241,1 -225,2 257,1 225,1 209,1 -225,1 273,1 241,1 225,1 209,1 193,1 257,1 241,1 225,1 209,2
193,1 177,1 241,2 225,1 209,1 193,2 177,2 225,2 209,2 193,2 177,1 161,2 225,2 209,2 193,1 177,2
161,2 145,1 225,1 209,2 193,2 177,2 161,2 145,2 209,3 193,2 177,2 161,2 145,2 129,1 209,3 193,2
177,2 161,2 145,2 129,2 209,2 193,2 177,2 161,3 145,2 129,3 209,2 193,2 177,2 161,3 145,2 129,4
209,2 193,2 177,2 161,2 145,3 129,5 209,1 193,3 177,2 161,2 145,2 129,7 209,1 193,3 177,2 161,2
145,2 129,8 193,3 177,3 161,2 145,2 129,9 193,3 177,3 161,2 145,2 129,10 193,3 177,3 161,2 145,2
129,11 -241,1 -257,1 -241,3 -225,1 -241,2 -225,1 241,1 -225,2 257,1 225,1 209,1 -225,1 273,1
241,1 225,1 209,1 193,1 257,1 241,1 225,1 209,2 193,2 241,2 225,1 209,2 193,1 177,2 241,1 225,2
209,1 193,2 177,2 161,1 225,2 209,2 193,2 177,2 161,2 225,2 209,1 193,2 177,2 161,2 145,2 225,1
209,2 193,2 177,2 161,2 145,2 129,1 209,3 193,2 177,2 161,2 145,2 129,2 209,3 193,2 177,2 161,2
145,2 129,3 209,2 193,2 177,3 161,2 145,2 129,4 209,2 193,2 177,2 161,3 145,2 129,5 209,2 193,2
177,2 161,3 145,2 129,6 209,2 193,2 177,2 161,3 145,2 129,7 209,1 193,3 177,2 161,2 145,3 129,8
209,1 193,3 177,2 161,2 145,3 129,9 193,3 177,3 161,2 145,2 129,11 -257,2 -241,1 -257,1 -241,1
-225,1 -241,2 -225,1 257,1 -225,1 -241,1 257,1 241,1 225,1 -225,1 273,1 241,1 225,1 209,2 257,1
241,1 225,2 209,1 193,2 241,2 225,1 209,2 193,2 177,1 241,1 225,2 209,1 193,2 177,2 161,1 225,2
209,2 193,2 177,2 161,2 225,2 209,2 193,2 177,2 161,2 145,1 225,2 209,1 193,2 177,3 161,2 145,2
209,3 193,2 177,2 161,3 145,2 129,1 209,3 193,2 177,2 161,2 145,2 129,3 209,3 193,2 177,2 161,2
145,2 129,4 209,2 193,3 177,2 161,2 145,2 129,5 209,2 193,2 177,3 161,2 145,2 129,6 209,2 193,2
177,3 161,2 145,2 129,7 209,2 193,2 177,2 161,3 145,2 129,8 209,1 193,3 177,2 161,3 145,2 129,9
-257,2 -241,1 -257,2 -225,1 -241,2 -225,1 257,1 -241,2 257,1 241,1 225,1 -225,1 273,1 241,1
225,1 209,2 257,2 241,1 225,1 209,1 193,2 241,2 225,1 209,2 193,2 177,1 241,2 225,1 209,2 193,2
177,1 161,1 225,3 209,1 193,2 177,2 161,2 225,2 209,2 193,2 177,2 161,2 145,1 225,2 209,2 193,2
177,2 161,2 145,2 225,1 209,2 193,3 177,2 161,2 145,2 129,1 209,3 193,2 177,3 161,2 145,2 129,2
209,3 193,2 177,2 161,3 145,2 129,3 209,3 193,2 177,2 161,3 145,2 129,4 209,2 193,3 177,2 161,2
145,3 129,5 209,2 193,3 177,2 161,2 145,2 129,7 209,2 193,2 177,3 161,2 145,2 129,8 209,2 193,2
177,3 161,2 145,2 129,9 -257,5 -225,1 -241,2 -225,1 257,1 -241,2 257,1 241,1 225,1 -225,1 273,1
241,1 225,2 209,1 257,2 241,1 225,1 209,2 193,1 241,2 225,2 209,1 193,2 177,1 241,2 225,1 209,2
193,2 177,2 241,1 225,2 209,2 193,2 177,2 161,1 225,2 209,2 193,2 177,2 161,3 225,2 209,2 193,2
177,2 161,2 145,2 225,2 209,2 193,2 177,2 161,2 145,2 129,1 225,1 209,2 193,3 177,2 161,2 145,2
129,2 209,3 193,2 177,3 161,2 145,2 129,3 209,3 193,2 177,3 161,2 145,2 129,4 209,3 193,2 177,2
161,3 145,2 129,5 209,2 193,3 177,2 161,3 145,2 129,6 209,2 193,3 177,2 161,3 145,2 129,7 -257,1
-273,1 -257,3 -225,1 -241,1 -257,1 -225,1 257,1 -241,2 257,1 241,1 225,1 -225,1 273,1 241,2
225,1 209,1 257,2 241,1 225,1 209,2 193,1 257,1 241,1 225,2 209,2 193,2 241,2 225,2 209,1 193,2
177,2 241,1 225,2 209,2 193,2 177,2 161,1 225,3 209,2 193,2 177,2 161,2 225,2 209,2 193,2 177,3
161,2 145,1 225,2 209,2 193,2 177,2 161,3 145,2 225,1 209,3 193,2 177,2 161,2 145,3 129,1 209,3
193,3 177,2 161,2 145,3 129,2 209,3 193,3 177,2 161,2 145,2 129,4 209,3 193,2 177,3 161,2 145,2
129,5 209,3 193,2 177,3 161,2 145,2 129,6 209,2 193,3 177,2 161,3 145,2 129,7 -273,2 -257,3
-225,1 -257,2 -225,1 257,1 -241,2 257,1 241,1 225,1 289,1 273,1 257,1 241,1 225,1 209,1 257,2
241,1 225,2 209,1 193,1 257,1 241,2 225,1 209,2 193,2 241,2 225,2 209,2 193,2 177,1 241,2 225,1
209,2 193,2 177,2 161,1 225,3 209,2 193,2 177,2 161,2 225,3 209,2 193,2 177,2 161,2 145,1 225,2
209,2 193,3 177,2 161,2 145,2 225,2 209,2 193,2 177,3 161,2 145,2 129,1 225,1 209,3 193,2 177,2
161,3 145,2 129,2 225,1 209,3 193,2 177,2 161,3 145,2 129,3 209,3 193,3 177,2 161,2 145,3 129,4
209,3 193,3 177,2 161,2 145,3 129,5 -273,2 -257,3 -241,1 -257,2 289,1 257,1 -241,2 257,1 241,2
289,1 273,1 257,1 241,1 225,1 209,1 257,2 241,1 225,2 209,2 257,1 241,2 225,2 209,1 193,2 241,2
225,2 209,2 193,2 177,1 241,2 225,2 209,2 193,2 177,2 241,1 225,2 209,2 193,2 177,3 161,1 225,3
209,2 193,2 177,2 161,3 225,2 209,3 193,2 177,2 161,2 145,2 225,2 209,2 193,3 177,2 161,2 145,2
129,1 225,2 209,2 193,2 177,3 161,2 145,2 129,2 225,1 209,3 193,2 177,3 161,2 145,2 129,3 209,4
193,2 177,3 161,2 145,2 129,4 209,3 193,3 177,2 161,3 145,2 129,5 -273,2 -257,1 -273,1 -257,1
-241,1 -257,2 289,1 257,1 -241,1 289,1 273,1 257,1 241,1 289,1 273,1 257,1 241,1 225,2 273,1
257,1 241,2 225,1 209,2 257,2 241,1 225,2 209,2 193,1 241,3 225,1 209,2 193,2 177,1 241,2 225,2
209,2 193,2 177,2 241,2 225,2 209,2 193,2 177,2 161,1 225,3 209,2 193,3 177,2 161,2 225,3 209,2
193,2 177,3 161,2 145,1 225,2 209,3 193,2 177,2 161,3 145,2 225,2 209,2 193,3 177,2 161,3 145,2
129,1 225,2 209,2 193,3 177,2 161,2 145,3 129,2 225,1 209,3 193,2 177,3 161,2 145,3 129,3 -273,2
-257,1 -273,1 -257,1 -241,1 -257,2 289,1 257,1 -257,1 289,1 273,1 257,1 241,1 289,1 273,1 257,1
241,1 225,2 273,1 257,1 241,2 225,2 209,1 257,2 241,1 225,2 209,2 193,1 257,1 241,2 225,2 209,2
193,2 241,2 225,2 209,2 193,2 177,2 241,2 225,2 209,2 193,2 177,2 161,1 241,1 225,2 209,3 193,2
177,2 161,2 225,3 209,2 193,3 177,2 161,2 145,1 225,3 209,2 193,2 177,3 161,2 145,2 225,2 209,3
193,2 177,3 161,2 145,2 129,1 225,2 209,2 193,3 177,2 161,3 145,2 129,2 225,2 209,2 193,3 177,2
161,3 145,2 129,3 -289,1 -273,4 -241,1 -257,2 289,1 273,1 -257,1 289,1 273,1 257,1 241,1 289,1
273,1 257,1 241,2 225,1 273,1 257,2 241,1 225,2 209,1 257,2 241,2 225,1 209,2 193,1 257,1 241,2
225,2 209,2 193,2 241,3 225,2 209,2 193,2 177,1 241,2 225,2 209,2 193,3 177,2 241,2 225,2 209,2
193,2 177,3 161,1 241,1 225,2 209,3 193,2 177,2 161,3 225,3 209,2 193,3 177,2 161,2 145,2 225,3
209,2 193,3 177,2 161,2 145,3 225,2 209,3 193,2 177,3 161,2 145,3 129,1 -289,2 -273,3 -241,1
-257,2 289,1 273,1 -257,1 289,1 273,1 257,1 241,1 289,1 273,1 257,2 241,1 225,1 273,1 257,2
241,2 225,1 209,1 257,2 241,2 225,2 209,2 257,2 241,1 225,2 209,2 193,2 257,1 241,2 225,2 209,2
193,2 177,1 241,2 225,3 209,2 193,2 177,2 241,2 225,2 209,2 193,3 177,2 161,1 241,1 225,3 209,2
193,2 177,3 161,2 225,3 209,3 193,2 177,3 161,2 145,1 225,3 209,3 193,2 177,2 161,3 145,2 225,3
209,2 193,3 177,2 161,3 145,2 129,1 -289,2 -273,3 -257,1 -273,2 289,1 273,1 -257,1 289,1 273,1
257,1 241,1 289,1 273,1 257,2 241,1 225,1 273,2 257,1 241,2 225,2 257,2 241,2 225,2 209,2 257,2
241,2 225,2 209,2 193,1 257,1 241,2 225,2 209,2 193,3 241,3 225,2 209,2 193,2 177,2 241,2 225,2
209,3 193,2 177,2 161,1 241,2 225,2 209,2 193,3 177,2 161,2 241,1 225,3 209,2 193,3 177,2 161,2
145,1 225,3 209,3 193,2 177,3 161,2 145,2 -305,1 -289,1 -273,3 -257,1 -273,2 289,1 273,1 -257,1
289,1 273,1 257,2 289,1 273,2 257,1 241,2 273,2 257,1 241,2 225,2 273,1 257,2 241,2 225,1 209,2
257,2 241,2 225,2 209,2 193,1 257,2 241,2 225,2 209,2 193,2 241,3 225,2 209,2 193,3 177,1 241,3
225,2 209,2 193,2 177,3 241,2 225,2 209,3 193,2 177,3 161,1 241,2 225,2 209,3 193,2 177,2 161,3
241,1 225,3 209,2 193,3 177,2 161,3 145,1 -305,1 -289,1 -273,1 -289,1 -273,1 -257,1 -273,2 289,1
273,1 -257,1 305,1 273,2 257,1 289,2 273,1 257,1 241,2 273,2 257,2 241,1 225,2 273,1 257,2 241,2
225,2 209,1 257,2 241,2 225,2 209,3 257,2 241,2 225,2 209,2 193,2 257,1 241,2 225,3 209,2 193,2
177,1 241,3 225,2 209,3 193,2 177,2 241,2 225,3 209,2 193,3 177,2 161,1 241,2 225,3 209,2 193,2
177,3 161,2 -305,2 -289,3 -257,1 -273,2 305,1 273,1 321,1 305,1 289,1 273,1 257,1 289,2 273,1
257,2 241,1 273,2 257,2 241,2 225,1 273,2 257,1 241,2 225,2 209,1 257,3 241,2 225,2 209,2 257,2
241,2 225,2 209,3 193,1 257,2 241,2 225,2 209,2 193,3 257,1 241,2 225,3 209,2 193,2 177,2 241,3
225,2 209,3 193,2 177,2 161,1 241,2 225,3 209,2 193,3 177,2 161,2 -305,2 -289,3 -257,1 -273,2
305,1 289,1 321,1 305,1 289,1 273,1 257,1 289,2 273,1 257,2 241,1 289,1 273,2 257,1 241,2 225,1
273,2 257,2 241,2 225,2 273,1 257,2 241,2 225,2 209,2 257,2 241,3 225,2 209,2 193,1 257,2 241,2
225,2 209,3 193,2 257,1 241,3 225,2 209,2 193,3 177,1 241,3 225,3 209,2 193,2 177,3 241,3 225,2
209,3 193,2 177,3 161,1 -321,1 -305,1 -289,3 -273,1 417,1 353,1 305,1 289,1 321,1 305,1 289,1
273,1 257,1 305,1 289,1 273,2 257,1 241,1 289,1 273,2 257,2 241,2 273,2 257,2 241,2 225,2 273,1
257,2 241,3 225,2 209,1 257,3 241,2 225,2 209,2 193,1 257,2 241,3 225,2 209,2 193,2 257,2 241,2
225,2 209,3 193,2 177,1 257,1 241,3 225,2 209,3 193,2 177,2 -337,1 -305,1 -289,1 -305,1 -289,1
-273,1 401,1 337,1 305,1 289,1 321,1 305,1 289,1 273,2 305,1 289,1 273,2 257,2 289,2 273,1 257,2
241,2 273,3 257,1 241,2 225,2 273,2 257,2 241,2 225,2 209,1 273,1 257,2 241,2 225,3 209,2 257,3
241,2 225,2 209,3 193,1 257,2 241,3 225,2 209,2 193,3 257,2 241,2 225,3 209,2 193,2 177,2 -481,1
-369,1 -321,2 -305,1 -289,1 417,1 401,1 337,1 305,1 353,1 337,1 305,1 289,1 273,1 321,1 305,1
289,1 273,2 257,1 305,1 289,2 273,1 257,2 241,1 289,2 273,2 257,2 241,1 225,1 289,1 273,2 257,2
241,2 225,2 273,2 257,2 241,3 225,2 209,1 273,2 257,2 241,2 225,2 209,3 273,1 257,2 241,3 225,2
209,2 193,2 257,3 241,2 225,3 209,2 193,2 177,1 1,190 -1,1 1,19 -1,1 1,20 -1,1 1,21 -1,1 1,22
-1,1 1,23 -1,1 1,24 -1,1 1,24 -1,1 1,23 -1,1 1,21 -1,1 1,20 -1,1 1,19 -1,1 1,17 -1,1 1,16 -1,1
1,15 -1,1 1,14 -1,1 1,122 157,5 181,1 157,1 169,1 181,1 193,1 169,2 193,1 205,1 217,1 169,1
181,1 193,1 205,1 229,1 241,1 169,1 181,1 205,1 217,1 229,1 241,1 253,1 181,1 193,1 205,1 229,1
241,1 253,3 181,1 193,1 217,1 229,1 241,1 253,4 181,1 193,1 217,1 241,1 253,6 181,1 205,1 229,1
241,1 253,7 193,1 205,1 229,1 253,9 193,1 217,1 241,1 253,10 -253,1 217,1 253,12 -253,1 229,1
253,13 -253,1 229,1 253,14 -253,1 241,1 253,15 -253,1 241,1 253,16 -253,1 241,1 253,17 -253,1
253,19 -253,1 253,20 -253,1 253,21 -253,1 253,22 -253,1 253,23 -253,1 253,24 -253,1 253,25
-265,1 253,24 -265,1 253,22 -289,1 253,21 -301,1 253,20 -313,1 253,19 -301,1 253,17 -313,1
253,16 337,1 253,15 325,1 253,14 289,1 253,13 265,1 253,109 133,5 157,1 133,2 169,1 181,1 121,1
133,1 169,1 193,1 205,1 -241,1 133,1 181,1 205,1 217,1 229,1 -253,1 -229,1 181,1 205,1 229,1
241,1 253,1 -253,1 -241,1 193,1 217,1 229,1 253,3 -253,1 -241,1 205,1 229,1 241,1 253,4 -241,2
205,1 229,1 253,6 -241,1 -229,1 217,1 241,1 253,7 -241,1 -229,1 229,1 253,9 -241,1 -229,1 229,1
253,10 -241,1 -229,1 241,1 253,11 -241,2 253,13 -253,1 -241,1 253,14 -253,2 253,15 -253,2 253,16
-253,2 253,17 -253,2 253,18 -253,2 253,19 -253,2 253,20 -253,2 253,21 -253,2 253,22 -265,1
-253,1 253,23 -277,1 277,1 253,24 -289,1 277,1 253,24 -289,1 277,1 253,22 -301,1 277,1 253,21
-313,1 277,1 253,20 -313,1 265,1 253,19 337,1 265,1 253,17 337,1 253,17 325,1 253,16 325,1
253,15 301,1 253,14 289,1 253,13 277,1 253,12 265,1 253,93 -241,2 -205,1 -229,1 -217,1 -229,1
-241,1 -229,1 -241,1 217,1 -241,1 -229,1 -241,1 229,1 253,1 -253,1 -241,1 -253,1 241,1 253,2
-253,1 -241,1 205,1 241,1 253,3 -253,2 217,1 253,5 -253,2 229,1 253,6 -253,2 241,1 253,7 -253,2
253,9 -253,2 253,10 -253,2 253,11 -253,2 253,12 -253,2 253,13 -253,2 253,14 -253,2 253,15 -253,2
253,16 -265,1 -253,1 253,17 -277,1 -253,1 253,18 -289,1 -253,1 253,19 -301,1 -265,1 253,20
-325,1 -265,1 265,1 253,20 -313,1 -277,1 265,1 253,21 -337,1 -277,1 265,1 253,22 -337,1 337,1
265,1 253,23 -337,1 337,1 265,1 253,24 -337,1 337,1 253,24 -349,1 337,1 253,23 -349,1 337,1
253,21 385,1 325,1 253,20 373,1 325,1 253,19 373,1 325,1 253,18 361,1 313,1 253,17 361,1 301,1
253,16 349,1 301,1 253,15 349,1 289,1 253,14 337,1 277,1 253,13 325,1 265,1 253,12 313,1 253,12
301,1 253,11 289,1 253,10 265,1 253,59 -229,2 -205,1 -229,1 -217,1 -229,2 -217,1 -241,1 -253,1
-241,1 -229,1 -241,1 -253,1 241,1 -241,2 -253,1 205,1 253,2 -241,2 -253,1 229,1 253,3 -253,3
241,1 253,4 -253,3 253,6 -253,3 253,7 -253,3 253,8 -253,3 253,9 -253,3 253,10 -253,3 253,11
-253,3 253,12 -253,2 277,1 253,13 -265,1 -253,1 265,1 253,14 -277,1 -253,1 277,1 253,15 -289,1
-253,1 277,1 253,16 -301,1 -253,1 277,1 253,17 -313,1 -265,1 277,1 253,18 -313,1 -277,1 277,1
253,19 -325,1 -277,1 277,1 253,20 -325,1 -289,1 277,1 253,21 -325,1 349,1 277,1 253,22 -337,1
337,1 277,1 253,23 -337,1 337,1 277,1 253,24 -337,1 337,1 277,1 253,24 -349,1 337,1 277,1 253,23
373,1 337,1 277,1 253,22 373,1 337,1 265,1 253,20 361,1 325,1 265,1 253,19 361,1 325,1 265,1
253,18 361,1 325,1 253,18 361,1 313,1 253,17 349,1 313,1 253,16 349,1 301,1 253,15 337,1 289,1
253,14 325,1 289,1 253,13 313,1 277,1 253,12 313,1 265,1 253,11 301,1 253,11 289,1 253,10 265,1
253,50 -229,1 -217,1 -193,1 -217,1 -205,1 -229,1 -217,1 -205,1 -229,1 -253,1 -229,1 -217,1
-241,1 -253,1 217,1 -229,2 -253,2 241,1 253,1 -241,2 -253,2 253,3 -241,2 -253,2 253,4 -241,1
-253,3 253,5 -253,3 253,7 -253,3 253,8 -253,3 253,9 -253,3 253,10 -253,3 253,11 -265,1 -253,2
253,12 -265,1 -253,2 253,13 -277,1 -253,1 289,1 253,14 -289,1 -253,1 289,1 253,15 -301,1 -265,1
289,1 253,16 -301,1 -265,1 289,1 253,17 -313,1 -277,1 289,1 253,18 -313,1 -277,1 289,1 253,19
-313,1 -277,1 289,1 253,20 -313,1 337,1 289,1 253,21 -325,1 337,1 289,1 253,22 -325,1 337,1
289,1 253,23 -337,1 337,1 289,1 253,24 361,1 337,1 289,1 253,25 361,1 337,1 289,1 253,24 361,1
337,1 277,1 253,23 361,1 325,1 277,1 253,21 361,1 325,1 277,1 253,20 361,1 325,1 277,1 253,19
349,1 325,1 265,1 253,18 349,1 313,1 265,1 253,17 337,1 313,1 265,1 253,16 337,1 301,1 253,16
337,1 301,1 253,15 325,1 289,1 253,14 313,1 277,1 253,13 313,1 277,1 253,12 301,1 265,1 253,11
289,1 253,11 277,1 253,10 265,1 253,37 -229,1 -217,1 -181,1 -205,1 -193,1 -229,1 -217,1 -193,1
-229,1 -253,1 -217,2 -241,1 -253,2 -217,1 -229,1 -253,3 253,1 -229,1 -241,1 -253,2 229,1 253,2
-241,1 -253,3 253,4 -241,1 -253,3 253,5 -241,1 -253,3 253,6 -253,4 253,7 -253,3 253,9 -253,3
253,10 -265,1 -253,2 253,11 -277,1 -253,2 253,12 -277,1 -253,2 253,13 -277,1 -253,1 289,1 253,14
-289,1 -253,1 289,1 253,15 -289,1 -265,1 289,1 253,16 -289,1 -265,1 289,1 253,17 -301,1 -277,1
289,1 253,18 -301,1 -277,1 289,1 253,19 -313,1 337,1 289,1 253,20 -313,1 337,1 289,1 253,21
-313,1 325,1 289,1 253,22 361,1 325,1 289,1 253,23 361,1 325,1 289,1 253,24 349,1 325,1 289,1
253,25 349,1 325,1 289,1 253,25 349,1 325,1 289,1 253,24 349,1 325,1 289,1 253,22 349,1 325,1
277,1 253,21 349,1 325,1 277,1 253,20 349,1 313,1 277,1 253,19 337,1 313,1 265,1 253,18 337,1
313,1 265,1 253,17 337,1 301,1 265,1 253,16 325,1 301,1 253,16 325,1 289,1 253,15 313,1 289,1
253,14 313,1 277,1 253,13 301,1 277,1 253,12 301,1 265,1 253,11 289,1 253,11 277,1 253,11 265,1
253,20 -217,2 -181,1 -205,1 -193,1 -241,1 -205,2 -241,1 -253,1 -205,1 -217,1 -253,3 -217,1
-229,1 -253,3 253,1 -229,1 -253,4 253,2 -229,1 -253,3 253,4 -241,1 -253,3 253,5 -253,4 253,6
-253,4 253,7 -253,3 253,9 -253,3 253,10 -253,3 253,11 -265,1 -253,2 253,12 -265,1 -253,1 289,1
253,13 -277,1 -253,1 289,1 253,14 -277,1 -253,1 289,1 253,15 -289,1 -253,1 289,1 253,16 -289,1
-265,1 289,1 253,17 -289,1 325,1 289,1 253,18 -289,1 325,1 289,1 253,19 -301,1 325,1 289,1
253,20 349,1 325,1 289,1 253,21 337,1 325,1 289,1 253,22 337,1 325,1 289,1 253,23 337,1 325,1
289,1 253,24 337,1 325,1 289,1 253,25 337,1 325,1 289,1 253,26 337,1 325,1 289,1 253,25 337,1
313,1 277,1 253,23 337,1 313,1 277,1 253,22 337,1 313,1 277,1 253,21 337,1 313,1 277,1 253,20
337,1 313,1 265,1 253,19 325,1 301,1 265,1 253,18 325,1 301,1 265,1 253,16 325,1 301,1 253,16
313,1 289,1 253,16 313,1 289,1 253,15 301,1 277,1 253,14 301,1 277,1 253,13 289,1 265,1 253,12
277,1 253,12 277,1 253,11 265,1 253,11 -229,1 -217,1 -205,1 -193,1 -205,1 -241,1 -193,1 -217,1
-253,2 -205,1 -229,1 -253,3 -217,1 -253,4 253,1 -229,1 -253,4 253,2 -253,4 253,4 -253,4 253,5
-253,4 253,6 -253,3 265,1 253,7 -253,3 253,9 -253,3 253,10 -253,3 253,11 -253,2 289,1 253,12
-253,2 289,1 253,13 -265,1 -253,1 277,1 253,14 -265,1 -253,1 277,1 253,15 -277,1 325,1 277,1
253,16 -277,1 313,1 277,1 253,17 349,1 313,1 277,1 253,18 337,1 313,1 289,1 253,19 337,1 313,1
289,1 253,20 325,1 313,1 289,1 253,21 325,1 313,1 289,1 253,22 325,1 313,1 289,1 253,23 337,1
313,1 289,1 253,24 325,1 313,1 277,1 253,25 325,1 313,1 277,1 253,26 325,1 313,1 277,1 253,25
325,1 313,1 277,1 253,24 325,1 313,1 277,1 253,23 325,1 301,1 277,1 253,22 325,1 301,1 277,1
253,21 325,1 301,1 265,1 253,19 313,1 301,1 265,1 253,18 313,1 289,1 265,1 253,17 313,1 289,1
253,17 313,1 289,1 253,16 301,1 277,1 253,15 301,1 277,1 253,14 289,1 265,1 253,14 289,1 265,1
253,13 277,1 253,13 277,1 253,12 -229,1 -217,2 -193,1 -229,1 -253,1 -205,1 -241,1 -253,2 -217,1
-253,4 -241,1 -253,4 253,1 -253,5 253,2 -253,4 253,4 -253,4 253,5 -253,4 253,6 -253,3 253,8
-253,3 253,9 -253,3 253,10 -253,2 289,1 253,11 -253,2 277,1 253,12 -253,2 277,1 253,13 -253,1
313,1 277,1 253,14 -265,1 301,1 277,1 253,15 337,1 301,1 277,1 253,16 325,1 301,1 277,1 253,17
325,1 301,1 277,1 253,18 313,1 301,1 277,1 253,19 313,1 301,1 277,1 253,20 313,1 301,1 277,1
253,21 325,1 301,1 277,1 253,22 325,1 301,1 277,1 253,23 325,1 301,1 277,1 253,24 325,1 301,1
277,1 253,25 325,1 301,1 277,1 253,26 325,1 301,1 277,1 253,26 325,1 301,1 277,1 253,25 313,1
301,1 277,1 253,24 313,1 301,1 265,1 253,22 313,1 301,1 265,1 253,21 313,1 289,1 265,1 253,20
313,1 289,1 265,1 253,19 313,1 289,1 253,19 301,1 289,1 253,18 301,1 277,1 253,17 301,1 277,1
253,16 289,1 277,1 253,15 289,1 265,1 253,14 277,1 265,1 253,13 277,1 253,14 -229,1 -217,1
-241,1 -205,1 -241,1 -253,1 -217,1 -253,3 -241,1 -253,9 253,1 -253,5 253,2 -253,4 253,4 -253,4
253,5 -253,3 265,1 253,6 -253,3 253,8 -253,3 253,9 -253,2 277,1 253,10 -253,2 277,1 253,11
-253,2 277,1 253,12 -253,1 301,1 277,1 253,13 325,1 301,1 277,1 253,14 313,1 301,1 277,1 253,15
313,1 301,1 277,1 253,16 313,1 301,1 277,1 253,17 313,1 301,1 277,1 253,18 313,1 301,1 277,1
253,19 313,1 301,1 277,1 253,20 313,1 301,1 277,1 253,21 313,1 301,1 277,1 253,22 313,1 301,1
277,1 253,23 313,1 301,1 277,1 253,24 313,1 301,1 277,1 253,25 313,1 301,1 277,1 253,26 313,1
301,1 277,1 253,27 313,1 301,1 277,1 253,26 313,1 289,1 265,1 253,24 313,1 289,1 265,1 253,23
313,1 289,1 265,1 253,22 301,1 289,1 265,1 253,21 301,1 289,1 265,1 253,20 301,1 289,1 253,20
301,1 277,1 253,19 289,1 277,1 253,18 289,1 277,1 253,17 289,1 265,1 253,16 277,1 265,1 253,15
277,1 253,15 -241,1 -229,1 -253,1 -217,1 -253,2 -241,1 -253,13 253,1 -253,4 253,3 -253,4 253,4
-253,4 253,5 -253,3 265,1 253,6 -253,3 253,8 -253,2 289,1 253,9 -253,2 277,1 253,10 -253,1 313,1
277,1 253,11 -253,1 301,1 265,1 253,12 313,1 289,1 265,1 253,13 313,1 289,1 265,1 253,14 301,1
289,1 265,1 253,15 301,1 289,1 265,1 253,16 301,1 289,1 277,1 253,17 301,1 289,1 277,1 253,18
301,1 289,1 277,1 253,19 301,1 289,1 277,1 253,20 301,1 289,1 277,1 253,21 301,1 289,1 277,1
253,22 301,1 289,1 277,1 253,23 313,1 289,1 277,1 253,24 301,1 289,1 277,1 253,25 301,1 289,1
277,1 253,26 301,1 289,1 265,1 253,27 301,1 289,1 265,1 253,27 301,1 289,1 265,1 253,25 301,1
289,1 265,1 253,24 301,1 289,1 265,1 253,23 301,1 289,1 265,1 253,22 301,1 289,1 265,1 253,21
301,1 277,1 253,21 289,1 277,1 253,20 289,1 277,1 253,19 289,1 265,1 253,18 289,1 265,1 253,17
277,1 265,1 253,16 -241,1 -229,1 -253,1 -229,1 -253,16 253,1 -253,4 265,1 253,2 -253,4 253,4
-253,3 277,1 253,5 -253,3 265,1 253,6 -253,2 301,1 253,8 -253,2 277,1 253,9 -253,2 277,1 253,10
-253,1 301,1 277,1 253,11 313,1 289,1 265,1 253,12 301,1 289,1 265,1 253,13 301,1 289,1 265,1
253,14 301,1 289,1 265,1 253,15 301,1 289,1 265,1 253,16 301,1 289,1 277,1 253,17 301,1 289,1
277,1 253,18 301,1 289,1 277,1 253,19 301,1 289,1 277,1 253,20 301,1 289,1 277,1 253,21 301,1
289,1 277,1 253,22 301,1 289,1 277,1 253,23 301,1 289,1 277,1 253,24 301,1 289,1 277,1 253,25
301,1 289,1 277,1 253,26 301,1 289,1 265,1 253,27 301,1 289,1 265,1 253,27 301,1 289,1 265,1
253,26 301,1 289,1 265,1 253,25 301,1 289,1 265,1 253,24 301,1 289,1 265,1 253,23 301,1 277,1
265,1 253,22 289,1 277,1 253,21 289,1 277,1 253,20 289,1 277,1 253,19 289,1 265,1 253,18 277,1
265,1 253,18 -241,2 -253,1 -229,1 -253,16 253,1 -253,4 265,1 253,2 -253,4 253,4 -253,3 277,1
253,5 -253,3 265,1 253,6 -253,2 289,1 265,1 253,7 -253,2 277,1 253,9 -253,1 313,1 277,1 253,10
325,1 301,1 277,1 253,11 313,1 289,1 277,1 253,12 301,1 289,1 277,1 253,13 301,1 289,1 265,1
253,14 301,1 289,1 265,1 253,15 301,1 289,1 277,1 253,16 301,1 289,1 277,1 253,17 301,1 289,1
277,1 253,18 301,1 289,1 277,1 253,19 301,1 289,1 277,1 253,20 301,1 289,1 277,1 253,21 301,1
289,1 277,1 253,22 301,1 289,1 277,1 253,23 301,1 289,1 277,1 253,24 301,1 289,1 277,1 253,25
301,1 289,1 277,1 253,26 301,1 289,1 277,1 253,27 301,1 289,1 265,1 253,28 301,1 289,1 265,1
253,27 301,1 289,1 265,1 253,26 301,1 289,1 265,1 253,25 301,1 289,1 265,1 253,24 289,1 277,1
265,1 253,22 289,1 277,1 265,1 253,21 289,1 277,1 253,21 289,1 277,1 253,20 289,1 277,1 253,19
-253,1 -241,1 -253,1 -241,1 -253,16 253,1 -253,4 277,1 253,2 -253,4 265,1 253,3 -253,3 277,1
253,5 -253,3 265,1 253,6 -253,2 289,1 265,1 253,7 -253,2 277,1 265,1 253,8 -253,1 301,1 277,1
253,10 313,1 301,1 277,1 253,11 301,1 289,1 277,1 253,12 301,1 289,1 277,1 253,13 301,1 289,1
277,1 253,14 301,1 289,1 277,1 253,15 301,1 289,1 277,1 253,16 301,1 289,1 277,1 253,17 301,1
289,1 277,1 253,18 301,1 289,1 277,1 253,19 301,1 289,1 277,1 253,20 301,1 289,1 277,1 253,21
301,1 289,1 277,1 253,22 301,1 289,1 277,1 253,23 301,1 289,1 277,1 253,24 301,1 289,1 277,1
253,25 301,1 289,1 277,1 253,26 301,1 289,1 277,1 253,27 301,1 289,1 277,1 253,28 301,1 289,1
277,1 253,28 301,1 289,1 265,1 253,27 301,1 289,1 265,1 253,26 301,1 289,1 265,1 253,24 289,2
265,1 253,23 289,1 277,1 265,1 253,22 289,1 277,1 265,1 253,21 289,1 277,1 253,21 -253,20 265,1
-253,4 289,1 253,2 -253,4 265,1 253,3 -253,3 289,1 253,5 -253,3 277,1 253,6 -253,2 289,1 265,1
253,7 -253,1 325,1 289,1 265,1 253,8 325,1 301,1 277,1 265,1 253,9 313,1 301,1 277,1 265,1
253,10 301,1 289,1 277,1 265,1 253,11 301,1 289,1 277,1 265,1 253,12 301,1 289,1 277,1 265,1
253,13 301,1 289,1 277,1 265,1 253,14 301,1 289,1 277,1 265,1 253,15 301,1 289,1 277,1 265,1
253,16 301,1 289,1 277,1 265,1 253,17 301,1 289,1 277,1 265,1 253,18 301,1 289,1 277,1 265,1
253,19 301,1 289,1 277,1 265,1 253,20 301,1 289,1 277,1 265,1 253,21 301,1 289,1 277,1 265,1
253,22 301,1 289,1 277,1 265,1 253,23 301,1 289,1 277,1 265,1 253,24 301,1 289,1 277,1 253,26
301,1 289,1 277,1 253,27 301,1 289,1 277,1 253,28 301,1 289,1 277,1 253,29 301,1 289,1 277,1
253,28 301,1 289,1 265,1 253,27 301,1 289,1 265,1 253,25 301,1 289,1 265,1 253,24 289,1 277,1
265,1 253,23 289,1 277,1 265,1 253,22 -253,20 277,1 -253,5 265,1 253,1 -253,4 277,1 253,3 -253,3
301,1 265,1 253,4 -253,2 325,1 277,1 265,1 253,5 -253,2 301,1 277,1 253,7 -253,1 325,1 289,1
265,1 253,8 325,1 313,1 289,1 265,1 253,9 313,1 301,1 277,1 265,1 253,10 313,1 301,1 277,1 265,1
253,11 301,1 289,1 277,1 265,1 253,12 301,1 289,1 277,1 265,1 253,13 301,1 289,1 277,1 265,1
253,14 301,1 289,1 277,1 265,1 253,15 301,1 289,1 277,1 265,1 253,16 301,1 289,1 277,1 265,1
253,17 301,1 289,1 277,1 265,1 253,18 301,1 289,1 277,1 265,1 253,19 301,1 289,1 277,1 265,1
253,20 301,1 289,1 277,1 265,1 253,21 301,1 289,1 277,1 265,1 253,22 301,1 289,1 277,1 265,1
253,23 301,1 289,1 277,1 265,1 253,24 301,1 289,1 277,1 265,1 253,25 301,1 289,1 277,1 265,1
253,26 301,1 289,1 277,1 265,1 253,27 301,1 289,1 277,1 265,1 253,28 301,1 289,1 277,1 253,29
301,1 289,1 277,1 253,28 301,1 289,1 277,1 253,27 301,1 289,1 265,1 253,25 301,1 289,1 265,1
253,24 -253,20 289,1 -253,5 265,1 253,1 -253,4 289,1 265,1 253,2 -253,3 301,1 277,1 253,4 -253,2
325,1 289,1 265,1 253,5 -253,2 301,1 277,1 265,1 253,6 -253,1 325,1 289,1 277,1 265,1 253,7
325,1 313,1 289,1 277,1 253,9 313,1 301,1 289,1 265,1 253,10 313,1 301,1 289,1 265,1 253,11
301,2 277,1 265,1 253,12 301,2 277,1 265,1 253,13 301,1 289,1 277,1 265,1 253,14 301,1 289,1
277,1 265,1 253,15 301,1 289,1 277,1 265,1 253,16 301,1 289,1 277,1 265,1 253,17 301,2 277,1
265,1 253,18 301,2 277,1 265,1 253,19 301,2 277,1 265,1 253,20 301,2 277,1 265,1 253,21 301,2
277,1 265,1 253,22 301,2 277,1 265,1 253,23 301,2 277,1 265,1 253,24 301,2 277,1 265,1 253,25
301,2 277,1 265,1 253,26 301,1 289,1 277,1 265,1 253,27 301,1 289,1 277,1 265,1 253,28 301,1
289,1 277,1 265,1 253,29 301,1 289,1 277,1 265,1 253,28 301,1 289,1 277,1 265,1 253,27 301,1
289,1 277,1 253,26 301,1 289,1 277,1 253,25 -253,20 313,1 -253,5 277,1 253,1 -253,4 289,1 265,1
253,2 -253,3 313,1 277,1 265,1 253,3 -253,2 325,1 289,1 277,1 253,5 -253,2 313,1 289,1 265,1
253,6 349,1 325,1 301,1 277,1 265,1 253,7 325,1 313,1 289,1 277,1 265,1 253,8 313,1 301,1 289,1
277,1 265,1 253,9 313,1 301,1 289,1 277,1 265,1 253,10 313,1 301,1 289,1 277,1 265,1 253,11
301,2 289,1 277,1 253,13 301,2 289,1 277,1 253,14 301,2 289,1 277,1 253,15 301,2 289,1 277,1
253,16 301,2 289,1 277,1 253,17 301,2 289,1 277,1 253,18 301,2 289,1 277,1 253,19 301,2 289,1
277,1 253,20 301,2 289,1 277,1 253,21 301,2 289,1 277,1 253,22 301,2 289,1 277,1 253,23 301,2
289,1 265,1 253,24 301,2 289,1 265,1 253,25 301,2 289,1 265,1 253,26 301,2 289,1 265,1 253,27
301,2 277,1 265,1 253,28 301,2 277,1 265,1 253,29 301,1 289,1 277,1 265,1 253,29 301,1 289,1
277,1 265,1 253,28 301,1 289,1 277,1 265,1 253,26 -253,1 -265,1 -253,1 -265,1 -253,22 289,1
265,1 -253,4 301,1 277,1 253,2 -253,3 313,1 289,1 265,1 253,3 -253,2 337,1 301,1 277,1 265,1
253,4 -253,1 361,1 313,1 289,1 277,1 265,1 253,5 349,1 325,1 301,1 289,1 277,1 253,7 325,1 313,1
301,1 277,1 265,1 253,8 325,1 313,1 289,1 277,1 265,1 253,9 313,1 301,1 289,1 277,1 265,1 253,10
313,1 301,1 289,1 277,1 265,1 253,11 313,1 301,1 289,1 277,1 265,1 253,12 313,1 301,1 289,1
277,1 265,1 253,13 301,2 289,1 277,1 265,1 253,14 301,2 289,1 277,1 265,1 253,15 301,2 289,1
277,1 265,1 253,16 301,2 289,1 277,1 265,1 253,17 313,1 301,1 289,1 277,1 265,1 253,18 313,1
301,1 289,1 277,1 265,1 253,19 313,1 301,1 289,1 277,1 265,1 253,20 313,1 301,1 289,1 277,1
265,1 253,21 313,1 301,1 289,1 277,1 265,1 253,22 313,1 301,1 289,1 277,1 265,1 253,23 313,1
301,1 289,1 277,1 265,1 253,24 313,1 301,1 289,1 277,1 253,26 313,1 301,1 289,1 277,1 253,27
301,2 289,1 277,1 253,28 301,2 289,1 265,1 253,29 301,2 289,1 265,1 253,30 301,2 277,1 265,1
253,29 -265,1 -277,1 -253,1 -265,1 -253,22 301,1 277,1 -253,4 313,1 289,1 265,1 253,1 -253,3
325,1 301,1 277,1 265,1 253,2 -253,2 337,1 313,1 289,1 277,1 253,4 -253,1 361,1 325,1 301,1
277,1 265,1 253,5 349,1 337,1 313,1 289,1 277,1 265,1 253,6 337,1 325,1 301,1 289,1 277,1 265,1
253,7 325,1 313,1 301,1 289,1 277,1 265,1 253,8 325,1 313,1 301,1 289,1 277,1 265,1 253,9 313,2
289,1 277,1 265,1 253,11 313,1 301,1 289,1 277,1 265,1 253,12 313,1 301,1 289,1 277,1 265,1
253,13 313,1 301,1 289,1 277,1 265,1 253,14 313,1 301,1 289,1 277,1 265,1 253,15 313,1 301,1
289,1 277,1 265,1 253,16 313,1 301,1 289,1 277,1 265,1 253,17 313,1 301,1 289,1 277,1 265,1
253,18 313,1 301,1 289,1 277,1 265,1 253,19 313,1 301,1 289,1 277,1 265,1 253,20 313,1 301,1
289,1 277,1 265,1 253,21 313,1 301,1 289,1 277,1 265,1 253,22 313,1 301,1 289,1 277,1 265,1
253,23 313,1 301,1 289,1 277,1 265,1 253,24 313,1 301,1 289,1 277,1 265,1 253,25 313,1 301,1
289,1 277,1 265,1 253,26 313,1 301,1 289,1 277,1 265,1 253,27 313,1 301,1 289,1 277,1 265,1
253,28 313,1 301,1 289,1 277,1 265,1 253,29 313,1 301,1 289,1 277,1 253,30 -265,1 -289,1 -253,1
-265,1 -253,22 313,1 289,1 -253,4 325,1 301,1 277,1 265,1 -253,3 337,1 301,1 289,1 265,1 253,2
-253,2 349,1 313,1 301,1 277,1 265,1 253,3 -253,1 361,1 325,1 301,1 289,1 277,1 265,1 253,4
349,1 337,1 313,1 301,1 289,1 277,1 253,6 337,1 325,1 313,1 289,1 277,1 265,1 253,7 325,2 301,1
289,1 277,1 265,1 253,8 325,1 313,1 301,1 289,1 277,1 265,1 253,9 325,1 313,1 301,1 289,1 277,1
265,1 253,10 313,2 301,1 289,1 277,1 265,1 253,11 313,2 301,1 289,1 277,1 265,1 253,12 313,2
301,1 289,1 277,1 265,1 253,13 313,1 301,2 289,1 277,1 265,1 253,14 313,1 301,2 289,1 277,1
265,1 253,15 313,1 301,2 289,1 277,1 265,1 253,16 313,1 301,2 289,1 277,1 265,1 253,17 313,1
301,2 289,1 277,1 265,1 253,18 313,2 301,1 289,1 277,1 265,1 253,19 313,2 301,1 289,1 277,1
253,21 313,1 301,2 289,1 277,1 253,22 313,1 301,2 289,1 277,1 253,23 313,1 301,1 289,2 265,1
253,24 313,1 301,1 289,1 277,1 265,1 253,25 313,1 301,1 289,1 277,1 265,1 253,26 313,1 301,1
289,1 277,1 265,1 253,27 313,1 301,1 289,1 277,1 265,1 253,28 313,1 301,1 289,1 277,1 265,1
253,29 -277,2 -253,1 -277,1 -253,2 -265,1 -253,13 313,1 -253,4 313,1 289,1 277,1 -253,3 325,1
301,1 277,1 265,1 253,1 -253,2 337,1 313,1 289,1 277,1 265,1 253,2 361,1 337,1 313,1 301,1 289,1
265,1 253,4 337,1 325,1 313,1 289,1 277,1 265,1 253,5 325,1 313,1 301,1 289,1 277,1 265,1 253,6
313,2 301,1 289,1 277,1 265,1 253,7 313,1 301,1 289,1 277,2 265,1 253,8 313,1 301,1 289,1 277,1
265,1 253,10 313,1 301,1 289,1 277,1 265,1 253,11 301,2 289,1 277,1 265,1 253,12 301,2 289,1
277,1 265,1 253,13 301,2 289,1 277,1 265,1 253,14 301,2 289,1 277,1 265,1 253,15 301,2 289,1
277,1 265,1 253,16 301,2 289,1 277,1 265,1 253,17 301,2 289,1 277,1 265,1 253,18 301,2 289,1
277,1 265,1 253,19 301,2 289,1 277,1 265,1 253,20 301,2 289,1 277,1 265,1 253,21 301,2 289,1
277,1 265,1 253,22 301,2 289,1 277,1 265,1 253,23 301,2 289,1 277,1 265,1 253,24 301,2 289,1
277,1 265,1 253,25 301,2 289,1 277,1 265,1 253,26 301,2 289,1 277,1 265,1 253,27 301,2 289,1
277,1 265,1 253,28 -289,2 -253,1 -277,1 -253,2 -265,1 -253,3 -265,1 -253,9 313,1 -253,4 325,1
301,1 277,1 -253,3 337,1 313,1 289,1 277,1 265,1 -253,2 337,1 313,1 301,1 277,1 265,1 253,2
361,1 349,1 325,1 301,1 289,1 277,1 265,1 253,3 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,4
325,2 313,1 289,1 277,1 265,1 253,6 325,1 313,1 301,1 289,1 277,1 265,1 253,7 313,2 301,1 289,1
277,1 265,1 253,8 313,2 301,1 289,1 277,1 265,1 253,9 313,1 301,1 289,2 277,1 265,1 253,10 313,1
301,1 289,2 277,1 265,1 253,11 313,1 301,1 289,2 277,1 265,1 253,12 313,1 301,1 289,1 277,2
265,1 253,13 313,1 301,1 289,1 277,2 265,1 253,14 313,1 301,1 289,1 277,2 265,1 253,15 313,1
301,1 289,1 277,2 265,1 253,16 313,1 301,1 289,1 277,2 265,1 253,17 313,1 301,1 289,1 277,2
265,1 253,18 313,1 301,1 289,1 277,2 265,1 253,19 313,1 301,1 289,1 277,1 265,1 253,21 313,1
301,1 289,1 277,1 265,1 253,22 313,1 301,1 289,1 277,1 265,1 253,23 313,1 301,1 289,1 277,1
265,1 253,24 313,1 301,1 289,1 277,1 265,1 253,25 313,1 301,1 289,1 277,1 265,1 253,26 313,1
301,1 289,1 277,1 265,1 253,27 -301,1 -289,1 -253,1 -277,1 -253,2 -265,1 -253,3 -265,1 -253,9
325,1 -253,4 337,1 313,1 289,1 -253,3 337,1 313,1 301,1 277,1 265,1 -253,2 349,1 325,1 301,1
289,1 277,1 265,1 253,1 373,1 349,1 325,1 313,1 301,1 289,1 265,2 253,2 349,1 337,1 325,1 301,1
289,1 277,1 265,1 253,4 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,5 325,2 313,1 301,1 289,1
277,1 265,1 253,6 325,1 313,1 301,1 289,1 277,2 265,1 253,7 325,1 313,1 301,1 289,1 277,1 265,2
253,8 313,2 301,1 289,1 277,1 265,1 253,10 313,2 301,1 289,1 277,1 265,1 253,11 313,1 301,2
289,1 277,1 265,1 253,12 313,1 301,2 289,1 277,1 265,1 253,13 313,1 301,2 289,1 277,1 265,1
253,14 313,1 301,2 289,1 277,1 265,1 253,15 313,1 301,2 289,1 277,1 265,1 253,16 313,1 301,2
289,1 277,1 265,1 253,17 313,1 301,2 289,1 277,1 265,1 253,18 313,1 301,2 289,1 277,1 265,1
253,19 313,1 301,2 289,1 277,1 265,1 253,20 313,1 301,2 289,1 277,1 265,1 253,21 313,1 301,2
289,1 277,1 265,1 253,22 313,1 301,2 289,1 277,1 265,1 253,23 313,1 301,2 289,1 277,1 265,1
253,24 313,1 301,1 289,2 277,1 265,1 253,25 313,1 301,1 289,1 277,2 265,1 253,26 -301,2 -253,1
-289,1 -265,1 -253,1 -277,1 -265,1 -253,2 -265,1 -253,4 -265,1 -253,4 349,1 -265,1 -253,3 349,1
313,1 301,1 -253,3 349,1 325,1 301,1 289,1 277,1 -253,2 349,1 325,1 313,1 301,1 289,1 265,1
253,1 373,1 361,1 337,1 313,1 301,1 289,1 277,1 265,1 253,2 349,1 337,1 325,1 313,1 301,1 289,1
277,1 265,1 253,3 337,2 313,1 301,1 289,1 277,2 265,1 253,4 337,1 325,1 313,1 301,1 289,1 277,1
265,1 253,6 325,2 313,1 301,1 289,1 277,1 265,1 253,7 325,1 313,1 301,2 289,1 277,1 265,1 253,8
325,1 313,1 301,1 289,2 277,1 265,1 253,9 313,2 301,1 289,2 277,1 265,1 253,10 313,2 301,1 289,1
277,2 265,1 253,11 313,2 301,1 289,1 277,2 265,1 253,12 313,2 301,1 289,1 277,2 265,1 253,13
313,2 301,1 289,1 277,2 265,1 253,14 313,2 301,1 289,1 277,1 265,2 253,15 313,2 301,1 289,1
277,1 265,2 253,16 313,2 301,1 289,1 277,1 265,1 253,18 313,2 301,1 289,1 277,1 265,1 253,19
313,2 301,1 289,1 277,1 265,1 253,20 313,2 301,1 289,1 277,1 265,1 253,21 313,2 301,1 289,1
277,1 265,1 253,22 313,2 301,1 289,1 277,1 265,1 253,23 313,2 301,1 289,1 277,1 265,1 253,24
313,2 301,1 289,1 277,1 265,1 253,25 -313,1 -301,1 -265,1 -289,1 -265,1 -253,1 -277,1 -265,1
-253,2 -277,1 -265,1 -253,3 -265,1 -253,4 361,1 -265,1 -253,3 361,1 325,1 313,1 -265,1 -253,2
361,1 337,1 313,1 301,1 289,1 -265,1 -253,1 361,1 337,1 325,1 301,1 289,1 277,1 265,1 385,1
361,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,1 361,1 349,1 337,1 313,1 301,1 289,1 277,1
265,2 253,2 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,4 337,2 325,1 313,1 301,1 289,1
277,1 265,1 253,5 337,1 325,1 313,1 301,1 289,2 277,1 265,1 253,6 325,2 313,1 301,1 289,1 277,2
265,1 253,7 325,2 313,1 301,1 289,1 277,1 265,2 253,8 325,1 313,2 301,1 289,1 277,1 265,1 253,10
325,1 313,1 301,2 289,1 277,1 265,1 253,11 325,1 313,1 301,2 289,1 277,1 265,1 253,12 313,2
301,2 289,1 277,1 265,1 253,13 313,2 301,2 289,1 277,1 265,1 253,14 313,2 301,2 289,1 277,1
265,1 253,15 313,2 301,1 289,2 277,1 265,1 253,16 313,2 301,1 289,2 277,1 265,1 253,17 313,2
301,1 289,2 277,1 265,1 253,18 313,2 301,1 289,2 277,1 265,1 253,19 313,2 301,1 289,2 277,1
265,1 253,20 313,2 301,1 289,2 277,1 265,1 253,21 313,2 301,1 289,2 277,1 265,1 253,22 313,2
301,1 289,1 277,2 265,1 253,23 313,2 301,1 289,1 277,1 265,2 253,24 -325,1 -313,1 -265,1 -301,1
-277,1 -253,1 -289,1 -265,1 -253,2 -277,1 -265,1 -253,3 -277,1 -265,1 -253,4 -265,1 -253,3 373,1
337,1 313,1 -265,1 -253,2 373,1 337,1 325,1 313,1 289,1 -265,1 -253,1 373,1 349,1 325,1 313,1
301,1 289,1 277,1 385,1 373,1 349,1 337,1 313,1 301,1 289,1 277,1 265,2 361,2 337,1 325,1 313,1
301,1 289,1 277,1 265,1 253,2 349,2 337,1 313,2 301,1 289,1 277,1 265,1 253,3 349,1 337,1 325,1
313,1 301,1 289,1 277,2 265,1 253,4 337,2 325,1 313,1 301,1 289,1 277,1 265,1 253,6 337,1 325,1
313,2 301,1 289,1 277,1 265,1 253,7 325,2 313,1 301,2 289,1 277,1 265,1 253,8 325,2 313,1 301,1
289,2 277,1 265,1 253,9 325,2 313,1 301,1 289,2 277,1 265,1 253,10 325,1 313,2 301,1 289,1 277,2
265,1 253,11 325,1 313,2 301,1 289,1 277,2 265,1 253,12 325,1 313,2 301,1 289,1 277,2 265,1
253,13 325,1 313,2 301,1 289,1 277,1 265,2 253,14 325,1 313,2 301,1 289,1 277,1 265,1 253,16
325,1 313,2 301,1 289,1 277,1 265,1 253,17 325,1 313,2 301,1 289,1 277,1 265,1 253,18 325,1
313,2 301,1 289,1 277,1 265,1 253,19 325,1 313,2 301,1 289,1 277,1 265,1 253,20 325,1 313,2
301,1 289,1 277,1 265,1 253,21 325,1 313,2 301,1 289,1 277,1 265,1 253,22 325,1 313,2 301,1
289,1 277,1 265,1 253,23 325,1 313,1 301,2 289,1 277,1 265,1 253,24 -337,1 -313,1 -277,1 -301,1
-277,1 -253,1 -289,1 -277,1 -253,2 -277,1 -265,1 -253,3 -277,1 -265,1 -253,4 -277,1 -265,1
-253,2 385,1 349,1 325,1 -265,1 -253,2 385,1 349,1 337,1 313,1 301,1 -265,1 -253,1 385,1 361,1
337,1 325,1 313,1 301,1 277,1 397,1 385,1 361,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 373,1
361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,1 361,1 349,1 337,1 325,1 313,1 301,1
289,1 277,2 265,1 253,2 349,2 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,4 349,1 337,1 325,1
313,1 301,2 289,1 277,1 265,1 253,5 337,2 325,1 313,1 301,1 289,2 277,1 265,1 253,6 337,1 325,2
313,1 301,1 289,2 277,1 265,1 253,7 337,1 325,1 313,2 301,1 289,1 277,2 265,1 253,8 325,2 313,2
301,1 289,1 277,1 265,1 253,10 325,2 313,1 301,2 289,1 277,1 265,1 253,11 325,2 313,1 301,2
289,1 277,1 265,1 253,12 325,2 313,1 301,2 289,1 277,1 265,1 253,13 325,2 313,1 301,2 289,1
277,1 265,1 253,14 325,2 313,1 301,2 289,1 277,1 265,1 253,15 325,2 313,1 301,2 289,1 277,1
265,1 253,16 325,2 313,1 301,1 289,2 277,1 265,1 253,17 325,2 313,1 301,1 289,2 277,1 265,1
253,18 325,2 313,1 301,1 289,2 277,1 265,1 253,19 325,2 313,1 301,1 289,2 277,1 265,1 253,20
325,2 313,1 301,1 289,1 277,2 265,1 253,21 325,2 313,1 301,1 289,1 277,2 265,1 253,22 -337,1
-313,1 -277,1 -301,1 -289,1 -253,1 -289,1 -277,1 -265,1 -253,1 -289,1 -277,1 -253,3 -277,1
-265,1 -253,4 -277,1 -265,1 -253,3 361,1 337,1 -277,1 -265,1 -253,1 397,1 361,1 337,1 325,1
313,1 -277,1 -265,1 385,1 361,1 349,1 337,1 313,1 301,1 289,1 409,1 385,1 373,1 349,1 337,1
325,1 313,1 301,1 289,1 277,1 385,1 373,1 349,1 337,1 325,1 313,1 301,1 289,1 277,2 265,1 361,2
349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,2 361,1 349,1 337,1 325,1 313,1 301,2 289,1
277,1 265,1 253,3 349,2 337,1 325,1 313,1 301,1 289,2 277,1 265,1 253,4 349,1 337,1 325,2 313,1
301,1 289,1 277,2 265,1 253,5 337,2 325,1 313,2 301,1 289,1 277,1 265,1 253,7 337,2 325,1 313,1
301,2 289,1 277,1 265,1 253,8 337,1 325,2 313,1 301,2 289,1 277,1 265,1 253,9 337,1 325,2 313,1
301,1 289,2 277,1 265,1 253,10 337,1 325,2 313,1 301,1 289,2 277,1 265,1 253,11 325,2 313,2
301,1 289,1 277,2 265,1 253,12 325,2 313,2 301,1 289,1 277,2 265,1 253,13 325,2 313,2 301,1
289,1 277,2 265,1 253,14 325,2 313,2 301,1 289,1 277,1 265,2 253,15 325,2 313,2 301,1 289,1
277,1 265,1 253,17 325,2 313,2 301,1 289,1 277,1 265,1 253,18 325,2 313,2 301,1 289,1 277,1
265,1 253,19 325,2 313,2 301,1 289,1 277,1 265,1 253,20 325,2 313,2 301,1 289,1 277,1 265,1
253,21 325,2 313,1 301,2 289,1 277,1 265,1 253,22 -349,1 -325,1 -289,1 -313,1 -289,1 -265,1
-313,1 -289,1 -277,1 -265,1 -301,1 -289,1 -277,1 -265,1 -253,1 -289,2 -277,1 -265,1 -253,1 349,1
-289,1 -277,1 -265,2 349,1 325,1 301,1 -289,1 -277,1 373,1 349,1 325,1 313,1 301,1 277,1 385,1
373,1 349,1 325,1 313,1 301,1 289,1 277,1 265,1 361,1 349,1 337,1 325,1 301,1 289,2 277,1 265,1
253,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,3 337,1 325,1 313,1 301,1 289,2 277,1
265,1 253,4 325,2 313,1 301,1 289,1 277,2 265,1 253,5 325,1 313,1 301,2 289,1 277,1 265,2 253,6
313,2 301,1 289,2 277,1 265,1 253,8 313,2 301,1 289,1 277,2 265,1 253,9 313,1 301,2 289,1 277,2
265,1 253,10 313,1 301,2 289,1 277,2 265,1 253,11 313,1 301,1 289,2 277,1 265,2 253,12 301,2
289,2 277,1 265,2 253,13 301,2 289,2 277,1 265,2 253,14 301,2 289,2 277,1 265,1 253,16 301,2
289,2 277,1 265,1 253,17 301,2 289,2 277,1 265,1 253,18 301,2 289,2 277,1 265,1 253,19 301,2
289,2 277,1 265,1 253,20 301,2 289,2 277,1 265,1 253,21 -349,1 -325,1 -301,1 -325,1 -301,1
-277,1 -313,1 -301,1 -277,1 -265,1 -301,1 -289,1 -277,2 -253,1 -301,1 -289,1 -277,1 -265,1
-253,1 349,1 -289,2 -277,1 397,1 349,1 325,1 313,1 -289,1 -277,1 373,1 349,1 337,1 313,1 301,1
289,1 385,1 373,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 361,1 349,1 337,1 325,1 313,1 301,1
289,1 277,1 265,1 253,1 349,1 337,1 325,1 313,1 301,1 289,2 277,1 265,1 253,2 337,2 325,1 313,1
301,1 289,1 277,1 265,2 253,3 325,2 313,1 301,2 289,1 277,1 265,1 253,5 325,2 313,1 301,1 289,2
277,1 265,1 253,6 325,1 313,1 301,2 289,1 277,2 265,1 253,7 313,2 301,2 289,1 277,1 265,2 253,8
313,2 301,1 289,2 277,1 265,2 253,9 313,2 301,1 289,2 277,1 265,1 253,11 313,1 301,2 289,2 277,1
265,1 253,12 313,1 301,2 289,1 277,2 265,1 253,13 313,1 301,2 289,1 277,2 265,1 253,14 313,1
301,2 289,1 277,2 265,1 253,15 313,1 301,2 289,1 277,2 265,1 253,16 301,3 289,1 277,1 265,2
253,17 313,1 301,2 289,1 277,1 265,2 253,18 313,1 301,2 289,1 277,1 265,2 253,19 313,1 301,2
289,1 277,1 265,2 253,20 -361,1 -337,1 -301,1 -325,1 -301,1 -277,1 -325,1 -301,1 -289,1 -277,1
-313,1 -301,1 -277,2 -253,1 -301,1 -289,1 -277,2 -265,1 361,1 -301,1 -289,1 -277,1 397,1 361,1
337,1 325,1 -289,2 385,1 361,1 337,1 325,1 313,1 301,1 397,1 373,1 361,1 337,1 325,1 313,1 301,1
289,1 277,1 361,2 349,1 325,1 313,2 301,1 289,1 277,1 265,1 349,2 337,1 325,1 313,1 301,1 289,1
277,1 265,2 253,1 337,2 325,1 313,1 301,2 289,1 277,1 265,1 253,3 337,1 325,2 313,1 301,1 289,1
277,2 265,1 253,4 325,2 313,1 301,2 289,1 277,2 265,1 253,5 325,2 313,1 301,1 289,2 277,1 265,2
253,6 325,1 313,2 301,1 289,2 277,1 265,1 253,8 313,2 301,2 289,1 277,2 265,1 253,9 313,2 301,2
289,1 277,2 265,1 253,10 313,2 301,1 289,2 277,2 265,1 253,11 313,2 301,1 289,2 277,1 265,2
253,12 313,2 301,1 289,2 277,1 265,2 253,13 313,2 301,1 289,2 277,1 265,1 253,15 313,1 301,2
289,2 277,1 265,1 253,16 313,1 301,2 289,2 277,1 265,1 253,17 313,1 301,2 289,2 277,1 265,1
253,18 313,1 301,2 289,1 277,2 265,1 253,19 -361,1 -337,1 -313,1 -337,1 -313,1 -289,1 -337,1
-313,1 -289,2 -325,1 -313,1 -289,2 -265,1 -313,1 -301,1 -289,2 -265,1 385,1 -313,1 -301,1 -289,2
373,1 349,1 325,1 -301,1 -289,2 373,1 349,1 325,1 313,1 301,1 -301,1 397,1 361,1 349,1 325,1
313,1 301,1 289,1 277,1 373,1 361,1 349,1 337,1 313,2 301,1 289,1 277,1 265,1 349,2 337,1 325,1
313,1 301,1 289,1 277,1 265,1 253,2 337,2 325,1 313,1 301,1 289,2 277,1 265,1 253,3 337,1 325,1
313,2 301,1 289,1 277,2 265,1 253,4 325,2 313,1 301,1 289,2 277,1 265,2 253,5 325,1 313,2 301,1
289,1 277,2 265,1 253,7 313,2 301,2 289,1 277,2 265,1 253,8 313,2 301,1 289,2 277,1 265,2 253,9
313,2 301,1 289,2 277,1 265,2 253,10 313,1 301,2 289,2 277,1 265,1 253,12 313,1 301,2 289,1
277,2 265,1 253,13 313,1 301,2 289,1 277,2 265,1 253,14 301,2 289,2 277,2 265,1 253,15 301,2
289,2 277,2 265,1 253,16 301,2 289,2 277,1 265,2 253,17 301,2 289,2 277,1 265,2 253,18 -373,1
-349,1 -325,1 -349,1 -313,1 -301,1 -337,1 -313,1 -301,1 -289,1 -325,1 -313,1 -301,1 -289,1
-277,1 -313,2 -301,1 -289,1 -277,1 397,1 -313,1 -301,1 -289,2 385,1 349,1 337,1 -301,2 -289,1
373,1 349,1 337,1 313,1 301,1 -301,1 397,1 373,1 349,1 337,1 325,1 313,1 301,1 289,1 373,1 361,1
349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 361,1 349,1 337,1 325,1 313,1 301,2 289,1 277,1
265,1 253,1 349,1 337,1 325,2 313,1 301,1 289,1 277,2 265,1 253,2 337,2 325,1 313,1 301,1 289,2
277,1 265,1 253,4 337,1 325,1 313,2 301,1 289,1 277,2 265,1 253,5 325,2 313,1 301,2 289,1 277,1
265,2 253,6 325,1 313,2 301,1 289,2 277,1 265,2 253,7 325,1 313,1 301,2 289,2 277,1 265,1 253,9
313,2 301,2 289,1 277,2 265,1 253,10 313,2 301,1 289,2 277,2 265,1 253,11 313,2 301,1 289,2
277,1 265,2 253,12 313,1 301,2 289,2 277,1 265,2 253,13 313,1 301,2 289,2 277,1 265,2 253,14
313,1 301,2 289,2 277,1 265,1 253,16 313,1 301,2 289,1 277,2 265,1 253,17 313,1 301,2 289,1
277,2 265,1 253,18 -373,1 -349,1 -325,1 -349,1 -325,1 -301,1 -337,1 -325,1 -301,1 -289,1 -337,1
-325,1 -301,2 -277,1 -325,1 -313,1 -301,1 -289,1 -277,1 -265,1 -313,2 -301,1 -289,1 385,1 361,1
337,1 -313,1 -301,1 -289,1 373,1 361,1 337,1 325,1 313,1 -313,1 397,1 373,1 361,1 337,1 325,1
313,1 301,1 289,1 373,2 361,1 337,1 325,1 313,2 301,1 289,1 277,1 361,2 349,1 337,1 325,1 313,1
301,1 289,1 277,1 265,2 349,2 337,1 325,1 313,1 301,2 289,1 277,1 265,1 253,2 337,2 325,1 313,2
301,1 289,1 277,2 265,1 253,3 337,2 325,1 313,1 301,2 289,1 277,1 265,2 253,4 337,1 325,1 313,2
301,1 289,2 277,1 265,1 253,6 325,2 313,1 301,2 289,1 277,2 265,1 253,7 325,1 313,2 301,2 289,1
277,2 265,1 253,8 325,1 313,2 301,1 289,2 277,1 265,2 253,9 313,2 301,2 289,2 277,1 265,2 253,10
313,2 301,2 289,1 277,2 265,1 253,12 313,2 301,2 289,1 277,2 265,1 253,13 313,2 301,2 289,1
277,2 265,1 253,14 313,2 301,1 289,2 277,2 265,1 253,15 313,1 301,2 289,2 277,1 265,2 253,16
-385,1 -361,1 -337,1 -361,1 -325,1 -313,1 -349,1 -325,1 -313,1 -301,1 -337,1 -325,1 -313,1
-301,1 -277,1 -325,1 -313,1 -301,2 -289,1 -265,1 -325,1 -313,1 -301,2 385,1 361,1 349,1 -313,2
-301,1 385,1 361,1 349,1 337,1 313,1 421,1 397,1 373,1 361,1 349,1 337,1 325,1 313,1 301,1 385,1
373,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 373,1 361,1 349,1 337,1 325,1 313,1 301,2
289,1 277,1 265,1 361,1 349,1 337,1 325,2 313,1 301,1 289,1 277,2 265,1 253,1 349,1 337,2 325,1
313,1 301,2 289,1 277,1 265,2 253,2 337,2 325,1 313,2 301,1 289,2 277,1 265,1 253,4 337,1 325,2
313,1 301,2 289,1 277,2 265,1 253,5 325,2 313,2 301,1 289,2 277,1 265,2 253,6 325,2 313,1 301,2
289,2 277,1 265,2 253,7 325,2 313,1 301,2 289,1 277,2 265,1 253,9 325,1 313,2 301,2 289,1 277,2
265,1 253,10 313,3 301,1 289,2 277,2 265,1 253,11 313,2 301,2 289,2 277,1 265,2 253,12 313,2
301,2 289,2 277,1 265,2 253,13 313,2 301,2 289,2 277,1 265,1 253,15 313,2 301,2 289,1 277,2
265,1 253,16 -385,1 -361,1 -337,1 -361,1 -337,1 -313,1 -349,1 -337,1 -313,1 -301,1 -337,1 -325,1
-313,1 -301,1 -289,1 -337,1 -325,1 -313,1 -301,1 -289,1 421,1 -325,1 -313,1 -301,2 397,1 373,1
349,1 -325,1 -313,1 421,1 385,1 373,1 349,1 337,1 325,1 421,1 397,1 385,1 361,1 349,1 337,1
325,1 313,1 301,1 385,1 373,1 361,1 349,1 337,1 325,1 313,2 301,1 289,1 373,1 361,1 349,1 337,2
325,1 313,1 301,1 289,1 277,2 361,1 349,2 337,1 325,1 313,1 301,2 289,1 277,1 265,2 349,2 337,1
325,1 313,2 301,1 289,2 277,1 265,1 253,2 349,1 337,1 325,2 313,1 301,2 289,1 277,2 265,1 253,3
337,2 325,1 313,2 301,1 289,2 277,1 265,2 253,4 337,1 325,2 313,1 301,2 289,2 277,1 265,1 253,6
325,2 313,2 301,2 289,1 277,2 265,1 253,7 325,2 313,2 301,1 289,2 277,2 265,1 253,8 325,2 313,1
301,2 289,2 277,1 265,2 253,9 325,1 313,2 301,2 289,2 277,1 265,1 253,11 325,1 313,2 301,2 289,1
277,2 265,1 253,12 325,1 313,2 301,2 289,1 277,2 265,1 253,13 313,3 301,1 289,2 277,2 265,1
253,14 313,3 301,1 289,2 277,1 265,2 253,15 -397,3 -385,2 -349,1 -373,2 -349,1 -325,1 -361,2
-349,1 -325,1 -313,1 -349,2 -337,1 -325,1 -313,1 -289,1 -337,1 -349,1 -337,1 -313,1 409,1 373,1
349,1 -337,2 -325,1 385,1 361,1 349,1 337,1 325,1 -325,1 409,1 385,1 361,1 349,1 337,1 325,1
313,1 301,1 385,1 373,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 361,2 349,1 337,1 325,1
313,1 301,2 289,1 277,1 265,1 349,2 337,1 325,1 313,2 301,1 289,1 277,2 265,1 253,1 349,1 337,1
325,2 313,1 301,1 289,2 277,1 265,2 253,2 337,2 325,1 313,1 301,2 289,1 277,2 265,1 253,4 337,1
325,1 313,2 301,1 289,2 277,1 265,2 253,5 325,2 313,1 301,2 289,2 277,1 265,2 253,6 325,1 313,2
301,2 289,1 277,2 265,1 253,8 313,3 301,1 289,2 277,2 265,1 253,9 313,2 301,2 289,2 277,1 265,2
253,10 313,2 301,2 289,1 277,2 265,2 253,11 313,2 301,1 289,2 277,2 265,1 253,13 313,1 301,2
289,2 277,2 265,1 253,14 -409,1 -397,2 -385,2 -361,1 -373,2 -349,1 -325,1 -361,1 -373,1 -349,1
-325,1 -313,1 -349,1 -361,1 -349,1 -325,1 -313,1 -301,1 -349,2 -337,1 -325,1 409,1 373,1 361,1
-337,3 397,1 373,1 349,1 337,1 325,1 -337,1 409,1 385,1 373,1 349,1 337,1 325,1 313,1 301,1
385,2 361,1 349,1 337,1 325,1 313,2 301,1 289,1 373,1 361,1 349,1 337,1 325,2 313,1 301,1 289,1
277,2 361,1 349,1 337,2 325,1 313,1 301,2 289,1 277,1 265,2 349,2 337,1 325,1 313,2 301,1 289,1
277,2 265,1 253,2 337,2 325,2 313,1 301,1 289,2 277,1 265,2 253,3 337,1 325,2 313,1 301,2 289,1
277,2 265,2 253,4 325,2 313,2 301,2 289,1 277,2 265,1 253,6 325,2 313,2 301,1 289,2 277,1 265,2
253,7 325,1 313,2 301,2 289,1 277,2 265,2 253,8 325,1 313,2 301,1 289,2 277,2 265,1 253,10 313,2
301,2 289,2 277,2 265,1 253,11 313,2 301,2 289,2 277,1 265,2 253,12 313,2 301,2 289,2 277,1
265,2 253,13 -409,2 -397,2 -385,1 -361,1 -385,2 -361,1 -337,1 -373,2 -349,1 -337,1 -313,1 -361,2
-349,1 -337,1 -313,1 -301,1 -349,2 -337,1 -325,1 409,1 385,1 361,1 -337,1 -349,1 -337,1 397,1
373,1 361,1 349,1 337,1 433,1 409,1 385,1 373,1 361,1 349,1 337,1 325,1 313,1 385,2 373,1 361,1
349,1 337,1 325,1 313,1 301,1 289,1 373,2 361,1 349,1 337,1 325,1 313,1 301,2 289,1 277,1 361,2
349,1 337,1 325,1 313,2 301,1 289,1 277,2 265,1 349,2 337,1 325,2 313,1 301,2 289,1 277,1 265,2
253,1 349,1 337,2 325,1 313,2 301,1 289,2 277,1 265,1 253,3 337,2 325,1 313,2 301,2 289,1 277,2
265,1 253,4 337,1 325,2 313,2 301,1 289,2 277,1 265,2 253,5 325,2 313,2 301,2 289,1 277,2 265,1
253,7 325,2 313,2 301,1 289,2 277,2 265,1 253,8 325,2 313,1 301,2 289,2 277,1 265,2 253,9 325,1
313,2 301,2 289,2 277,1 265,2 253,10 313,3 301,2 289,1 277,2 265,1 253,12 -421,1 -409,1 -397,3
-373,1 -385,2 -361,1 -337,1 -373,2 -361,1 -337,1 -325,1 -361,2 -349,1 -337,1 -325,1 -313,1
-349,1 -361,1 -349,1 -337,1 421,1 385,1 361,1 -349,2 445,1 397,1 385,1 361,1 349,1 337,1 433,1
409,1 397,1 373,1 361,1 349,1 337,1 325,1 313,1 397,1 385,1 373,1 361,1 349,1 337,1 325,1 313,2
301,1 373,2 361,1 349,1 337,1 325,2 313,1 301,1 289,2 361,2 349,1 337,2 325,1 313,1 301,2 289,1
277,1 265,1 361,1 349,1 337,2 325,1 313,2 301,1 289,2 277,1 265,1 253,1 349,2 337,1 325,2 313,1
301,2 289,1 277,2 265,1 253,2 349,1 337,1 325,2 313,2 301,1 289,2 277,1 265,2 253,3 337,2 325,1
313,2 301,2 289,1 277,2 265,1 253,5 337,1 325,2 313,2 301,1 289,2 277,2 265,1 253,6 325,2 313,2
301,2 289,2 277,1 265,2 253,7 325,2 313,2 301,2 289,1 277,2 265,2 253,8 325,2 313,2 301,1 289,2
277,2 265,1 253,10 325,1 313,2 301,2 289,2 277,2 265,1 253,11 -433,1 -421,1 -409,2 -397,1 -373,1
-397,1 -385,1 -373,1 -349,1 -373,1 -385,1 -361,1 -349,1 -325,1 -373,2 -361,1 -337,1 -325,1
-313,1 -361,2 -349,1 -337,1 421,1 397,1 373,1 -349,2 445,1 409,1 385,1 373,1 361,1 337,1 433,1
421,1 397,1 385,1 373,1 361,1 349,1 337,1 325,1 397,1 385,1 373,1 361,2 349,1 337,1 325,1 313,1
301,1 385,1 373,1 361,1 349,2 337,1 325,1 313,2 301,1 289,1 373,1 361,2 349,1 337,1 325,2 313,1
301,1 289,2 277,1 361,2 349,1 337,1 325,2 313,1 301,2 289,1 277,2 265,1 349,2 337,2 325,1 313,2
301,1 289,2 277,1 265,2 253,1 349,1 337,2 325,2 313,1 301,2 289,1 277,2 265,1 253,3 337,2 325,2
313,2 301,1 289,2 277,2 265,1 253,4 337,2 325,2 313,1 301,2 289,2 277,1 265,2 253,5 337,1 325,2
313,2 301,2 289,1 277,2 265,1 253,7 325,3 313,1 301,2 289,2 277,2 265,1 253,8 325,2 313,2 301,2
289,2 277,1 265,2 253,9 325,2 313,2 301,2 289,2 277,1 265,2 253,10 -445,1 -421,1 -409,2 -397,1
-373,1 -397,2 -373,1 -349,1 -385,2 -373,1 -349,1 -337,1 -373,2 -361,1 -349,1 -337,1 -325,1
-361,3 -337,1 421,1 397,1 373,1 -361,2 445,1 409,1 397,1 373,1 361,1 349,1 433,1 421,1 397,1
385,1 373,1 361,1 349,1 337,1 325,1 397,2 385,1 373,1 361,1 349,1 337,1 325,2 313,1 385,2 373,1
361,1 349,1 337,2 325,1 313,1 301,1 289,1 373,2 361,1 349,1 337,2 325,1 313,2 301,1 289,1 277,1
361,2 349,2 337,1 325,1 313,2 301,1 289,2 277,1 265,1 361,1 349,2 337,1 325,2 313,1 301,2 289,1
277,2 265,1 253,1 349,2 337,2 325,1 313,2 301,1 289,2 277,2 265,1 253,2 349,1 337,2 325,2 313,1
301,2 289,2 277,1 265,2 253,3 337,2 325,2 313,2 301,2 289,1 277,2 265,1 253,5 337,2 325,2 313,2
301,1 289,2 277,2 265,1 253,6 337,1 325,2 313,2 301,2 289,2 277,1 265,2 253,7 337,1 325,2 313,2
301,2 289,1 277,2 265,1 253,9 325,3 313,1 301,2 289,2 277,2 265,1 253,10 -445,1 -433,1 -421,2
-409,1 -385,1 -409,1 -397,1 -373,1 -361,1 -385,2 -373,1 -349,1 -337,1 -373,1 -385,1 -373,1
-349,1 -337,1 -325,1 -373,2 -361,1 -349,1 433,1 409,1 385,1 -361,2 445,1 421,1 397,1 385,1 373,1
349,1 433,1 421,1 409,1 397,1 373,1 361,1 349,2 337,1 409,1 397,1 385,1 373,1 361,2 349,1 337,1
325,1 313,1 385,2 373,1 361,2 349,1 337,1 325,1 313,2 301,1 373,2 361,2 349,1 337,1 325,2 313,1
301,2 289,1 373,1 361,2 349,1 337,2 325,1 313,2 301,1 289,2 277,1 361,2 349,1 337,2 325,1 313,2
301,2 289,1 277,2 265,1 361,1 349,2 337,1 325,2 313,2 301,1 289,2 277,1 265,2 253,1 349,2 337,2
325,1 313,2 301,2 289,1 277,2 265,1 253,3 349,1 337,2 325,2 313,2 301,1 289,2 277,2 265,1 253,4
337,3 325,1 313,2 301,2 289,2 277,1 265,2 253,5 337,2 325,2 313,2 301,2 289,1 277,2 265,1 253,7
337,2 325,2 313,1 301,2 289,2 277,2 265,1 253,8 -457,1 -433,1 -421,2 -409,1 -385,1 -409,1 -397,1
-385,1 -361,1 -397,2 -385,1 -361,1 -349,1 -385,2 -373,1 -361,1 -349,1 -325,1 -373,2 -361,1
-349,1 433,1 409,1 385,1 -373,2 445,1 421,1 397,1 385,1 373,1 361,1 445,1 433,1 409,1 397,1
385,1 373,1 361,1 349,1 337,1 409,2 397,1 385,1 373,1 361,1 349,1 337,1 325,2 397,1 385,2 373,1
361,1 349,1 337,2 325,1 313,1 301,1 385,1 373,2 361,1 349,2 337,1 325,1 313,2 301,1 289,1 373,2
361,1 349,2 337,1 325,2 313,1 301,2 289,1 277,1 361,2 349,2 337,2 325,1 313,2 301,1 289,2 277,1
265,1 361,2 349,1 337,2 325,2 313,1 301,2 289,1 277,2 265,2 349,3 337,1 325,2 313,2 301,1 289,2
277,2 265,1 253,2 349,2 337,2 325,2 313,1 301,2 289,2 277,1 265,2 253,3 349,1 337,2 325,2 313,2
301,2 289,1 277,2 265,2 253,4 337,3 325,2 313,1 301,2 289,2 277,2 265,1 253,6 337,2 325,2 313,2
301,2 289,2 277,1 265,2 253,7 -457,1 -445,1 -433,2 -421,1 -397,1 -421,1 -409,1 -385,1 -373,1
-397,2 -385,1 -361,1 -349,1 -385,3 -361,1 -349,1 -337,1 -385,2 -373,1 -361,1 445,1 421,1 397,1
-373,2 445,1 421,1 409,1 397,1 373,1 361,1 445,1 433,1 421,1 397,1 385,1 373,1 361,2 349,1 421,1
409,1 397,1 385,1 373,1 361,2 349,1 337,1 325,1 397,2 385,1 373,1 361,2 349,1 337,1 325,2 313,1
385,2 373,1 361,2 349,1 337,2 325,1 313,1 301,2 373,2 361,2 349,1 337,2 325,1 313,2 301,1 289,2
373,1 361,2 349,2 337,1 325,2 313,1 301,2 289,1 277,2 361,2 349,2 337,2 325,1 313,2 301,2 289,1
277,2 265,1 361,1 349,2 337,2 325,2 313,1 301,2 289,2 277,1 265,2 253,1 349,3 337,1 325,2 313,2
301,2 289,1 277,2 265,2 253,2 349,2 337,2 325,2 313,2 301,1 289,2 277,2 265,1 253,4 349,1 337,2
325,2 313,2 301,2 289,2 277,1 265,2 253,5 337,3 325,2 313,2 301,2 289,1 277,2 265,2 253,6 -469,1
-445,1 -433,2 -421,1 -397,1 -421,1 -409,1 -397,1 -373,1 -409,2 -385,1 -373,1 -361,1 -397,2
-385,1 -373,1 -349,1 -337,1 -385,2 -373,1 -361,1 445,1 421,1 409,1 -373,2 457,1 433,1 409,1
397,1 385,1 373,1 445,1 433,1 421,1 409,1 397,1 385,1 373,1 361,1 349,1 421,1 409,1 397,2 385,1
373,1 361,1 349,1 337,2 409,1 397,1 385,2 373,1 361,1 349,2 337,1 325,1 313,1 397,1 385,1 373,2
361,1 349,2 337,1 325,2 313,1 301,1 385,1 373,2 361,1 349,2 337,2 325,1 313,2 301,1 289,1 373,2
361,2 349,1 337,2 325,2 313,1 301,2 289,1 277,1 373,1 361,2 349,2 337,1 325,2 313,2 301,1 289,2
277,2 361,2 349,2 337,2 325,1 313,2 301,2 289,1 277,2 265,1 253,1 361,1 349,2 337,2 325,2 313,2
301,1 289,2 277,2 265,1 253,2 349,3 337,2 325,1 313,2 301,2 289,2 277,2 265,1 253,3 349,2 337,2
325,2 313,2 301,2 289,1 277,2 265,2 253,4 349,2 337,2 325,2 313,2 301,1 289,2 277,2 265,1 253,6
-481,1 -457,1 -433,1 -445,1 -433,1 -409,1 -433,1 -421,1 -397,1 -385,1 -409,2 -397,1 -373,1
-361,1 -397,2 -385,1 -373,1 -361,1 -349,1 -397,2 -385,1 -373,1 457,1 433,1 409,1 -385,2 457,1
433,1 421,1 409,1 385,1 373,1 457,1 445,1 421,1 409,1 397,1 385,1 373,2 361,1 421,2 409,1 397,1
385,1 373,2 361,1 349,1 337,1 409,2 397,1 385,1 373,2 361,1 349,1 337,2 325,1 397,2 385,1 373,2
361,1 349,2 337,1 325,1 313,2 385,2 373,2 361,1 349,2 337,1 325,2 313,1 301,2 385,1 373,2 361,1
349,2 337,2 325,1 313,2 301,1 289,2 373,2 361,2 349,1 337,2 325,2 313,1 301,2 289,1 277,2 361,3
349,2 337,1 325,2 313,2 301,2 289,1 277,2 265,1 361,2 349,2 337,2 325,2 313,1 301,2 289,2 277,1
265,2 253,1 361,1 349,2 337,2 325,2 313,2 301,2 289,1 277,2 265,1 253,3 349,3 337,2 325,2 313,2
301,1 289,2 277,2 265,1 253,4 349,2 337,2 325,2 313,2 301,2 289,2 277,2 265,1 253,5 -481,1
-457,1 -445,2 -433,1 -409,1 -433,1 -421,1 -409,1 -385,1 -421,2 -397,1 -385,1 -361,1 -409,2
-397,1 -373,1 -361,1 -349,1 -397,2 -385,1 -373,1 457,1 433,1 421,1 -385,2 469,1 445,1 421,1
409,1 397,1 385,1 457,1 445,1 433,1 421,1 409,1 397,1 385,1 373,1 361,1 433,1 421,1 409,1 397,2
385,1 373,1 361,1 349,2 409,2 397,1 385,2 373,1 361,2 349,1 337,1 325,1 397,2 385,2 373,1 361,2
349,1 337,2 325,1 313,1 397,1 385,2 373,1 361,2 349,1 337,2 325,1 313,2 301,1 385,2 373,1 361,2
349,2 337,1 325,2 313,2 301,1 289,1 373,2 361,2 349,2 337,2 325,1 313,2 301,2 289,1 277,1 373,2
361,1 349,2 337,2 325,2 313,2 301,1 289,2 277,1 265,1 361,3 349,2 337,2 325,1 313,2 301,2 289,1
277,2 265,1 253,1 361,2 349,2 337,2 325,2 313,2 301,1 289,2 277,2 265,1 253,2 361,2 349,2 337,1
325,2 313,2 301,2 289,2 277,1 265,2 253,3 361,1 349,2 337,2 325,2 313,2 301,2 289,1 277,2 265,2
253,4 -481,1 -469,1 -445,1 -457,1 -433,1 -421,1 -445,1 -433,1 -409,1 -385,1 -421,2 -409,1 -385,1
-373,1 -409,2 -397,1 -385,1 -373,1 -361,1 -397,3 -385,1 457,1 445,1 421,1 -397,2 469,1 445,1
433,1 421,1 397,1 385,1 457,2 433,1 421,1 409,1 397,1 385,1 373,2 433,2 421,1 409,1 397,1 385,1
373,2 361,1 349,1 421,1 409,2 397,1 385,1 373,2 361,1 349,2 337,1 409,1 397,2 385,1 373,2 361,1
349,2 337,1 325,2 397,2 385,1 373,2 361,1 349,2 337,2 325,1 313,2 385,2 373,2 361,2 349,1 337,2
325,2 313,1 301,2 385,1 373,2 361,2 349,2 337,1 325,2 313,2 301,1 289,2 373,2 361,2 349,2 337,2
325,2 313,1 301,2 289,2 277,1 373,1 361,2 349,2 337,2 325,2 313,2 301,2 289,1 277,2 265,1 361,3
349,2 337,2 325,2 313,1 301,2 289,2 277,1 265,2 253,1 361,2 349,2 337,2 325,2 313,2 301,2 289,2
277,1 265,1 253,3 -481,1 -469,1 -457,2 -445,1 -421,1 -445,1 -433,1 -409,1 -397,1 -433,1 -421,1
-409,1 -397,1 -373,1 -421,1 -409,2 -385,1 -373,1 -361,1 -409,2 -397,1 -385,1 469,1 445,1 421,1
-397,2 469,1 445,1 433,1 421,1 409,1 397,1 469,1 457,1 445,1 433,1 421,1 409,1 397,1 385,1 373,1
445,1 433,1 421,1 409,1 397,2 385,1 373,1 361,2 421,2 409,1 397,1 385,2 373,1 361,2 349,1 337,1
409,2 397,1 385,2 373,1 361,2 349,1 337,2 325,1 397,2 385,2 373,1 361,2 349,2 337,1 325,2 313,1
397,1 385,2 373,2 361,1 349,2 337,2 325,1 313,2 301,1 385,2 373,2 361,2 349,1 337,2 325,2 313,1
301,2 289,1 385,1 373,2 361,2 349,2 337,1 325,2 313,2 301,2 289,1 277,1 373,2 361,2 349,2 337,2
325,2 313,1 301,2 289,2 277,1 265,1 373,1 361,2 349,2 337,2 325,2 313,2 301,2 289,2 277,1 265,1
253,1 361,3 349,2 337,2 325,2 313,2 301,1 289,2 277,2 265,1 253,2 -481,1 -469,1 -457,2 -445,1
-421,1 -445,1 -433,1 -421,1 -397,1 -433,2 -409,1 -397,1 -385,1 -421,2 -409,1 -397,1 -385,1
-361,1 -409,2 -397,1 -385,1 469,1 445,1 433,1 -397,2 469,1 457,1 445,1 421,1 409,1 397,1 469,1
457,1 445,1 433,1 421,1 409,1 397,1 385,1 373,1 445,1 433,1 421,2 409,1 397,1 385,1 373,2 361,1
421,2 409,2 397,1 385,1 373,2 361,1 349,2 409,2 397,2 385,1 373,2 361,1 349,2 337,1 325,1 409,1
397,2 385,1 373,2 361,2 349,1 337,2 325,1 313,1 397,2 385,1 373,2 361,2 349,2 337,1 325,2 313,1
301,1 385,2 373,2 361,2 349,2 337,2 325,1 313,2 301,2 385,2 373,2 361,1 349,2 337,2 325,2 313,2
301,2 289,1 373,3 361,2 349,2 337,2 325,1 313,2 301,2 289,2 277,1 373,2 361,2 349,2 337,2 325,2
313,2 301,2 289,1 277,2 265,1 -433,2 -421,3 -397,1 -421,1 -409,1 -397,1 -385,1 -409,2 -397,1
-385,1 -361,1 -397,2 -385,1 469,1 457,1 433,1 481,1 469,1 457,1 445,1 433,1 421,1 409,1 457,1
445,1 433,1 421,1 409,1 397,1 385,2 433,1 421,2 409,1 397,1 385,2 373,1 361,1 421,1 409,2 397,1
385,2 373,1 361,2 349,1 409,1 397,2 385,1 373,2 361,2 349,1 337,2 397,2 385,1 373,2 361,2 349,2
337,1 325,2 385,2 373,2 361,2 349,2 337,2 325,1 313,2 385,1 373,2 361,2 349,2 337,2 325,2 313,1
301,2 373,2 361,2 349,2 337,2 325,2 313,2 301,2 289,1 373,2 361,2 349,2 337,2 325,2 313,1 301,2
289,2 277,1 361,3 349,2 337,2 325,2 313,2 301,2 289,2 277,1 265,1 -397,5 -385,1 -397,2 -385,1
-373,1 -385,2 481,1 457,1 445,1 469,1 457,1 445,1 433,1 421,1 409,1 433,2 421,1 409,2 397,1
385,1 421,2 409,1 397,2 385,1 373,1 361,1 409,2 397,1 385,2 373,1 361,2 349,1 397,2 385,2 373,1
361,2 349,2 337,1 385,2 373,2 361,2 349,2 337,2 325,1 385,1 373,2 361,2 349,2 337,2 325,2 313,1
373,2 361,2 349,2 337,2 325,2 313,2 301,1 373,1 361,2 349,3 337,1 325,2 313,2 301,2 289,1 361,3
349,2 337,2 325,2 313,2 301,2 289,2 361,2 349,2 337,2 325,2 313,2 301,2 289,2 277,2 -421,1
-397,1 -385,2 -373,1 -349,1 -361,2 -349,1 -337,1 -349,3 433,1 409,1 -337,1 433,1 409,1 397,1
373,1 361,1 409,1 397,1 385,1 373,1 361,1 349,1 337,1 385,1 373,1 361,2 349,1 337,1 325,1 313,1
373,1 361,1 349,2 337,1 325,2 313,1 301,1 361,1 349,2 337,1 325,2 313,1 301,2 289,1 -421,1
-409,1 -385,2 -373,1 -361,1 -373,2 -349,1 -337,1 -361,2 -349,1 433,1 409,1 -349,1 433,1 409,1
397,1 385,1 373,1 409,1 397,1 385,1 373,1 361,1 349,1 337,1 385,2 373,1 361,1 349,1 337,2 325,1
373,1 361,2 349,1 337,2 325,1 313,2 361,2 349,1 337,2 325,1 313,2 301,1 289,1 -433,1 -409,1
-385,1 -397,1 -385,1 -361,1 -373,2 -361,1 -337,1 -361,2 -349,1 433,1 409,1 -349,1 433,1 421,1
397,1 385,1 373,1 409,2 385,2 373,1 361,1 349,1 385,2 373,1 361,2 349,1 337,1 325,1 373,2 361,1
349,2 337,1 325,2 313,1 361,2 349,2 337,1 325,2 313,1 301,2 -433,1 -409,1 -397,2 -385,1 -373,1
-385,1 -373,1 -361,1 -349,1 -361,3 433,1 409,1 457,1 433,1 421,1 397,1 385,1 373,1 409,2 397,1
385,1 373,1 361,1 349,1 397,1 385,1 373,2 361,1 349,1 337,2 373,2 361,2 349,1 337,2 325,1 313,1
373,1 361,2 349,1 337,2 325,1 313,2 301,1 -445,1 -421,1 -397,1 -409,1 -397,1 -373,1 -385,2
-373,1 -349,1 -373,2 -361,1 433,1 421,1 457,1 433,1 421,1 409,1 397,1 385,1 421,1 409,1 397,1
385,1 373,1 361,2 397,2 385,1 373,1 361,1 349,2 337,1 385,1 373,2 361,1 349,2 337,1 325,2 -457,1
-421,1 -409,2 -397,1 -373,1 -385,2 -373,1 -361,1 -373,2 469,1 433,1 421,1 457,1 445,1 421,1
409,1 397,1 385,1 421,1 409,1 397,1 385,2 373,1 361,1 397,2 385,1 373,2 361,1 349,1 337,1 385,2
373,1 361,2 349,1 337,2 325,1 -457,1 -433,1 -409,2 -397,1 -385,1 -397,2 -373,1 -361,1 -385,2
469,1 445,1 421,1 457,1 445,1 421,1 409,1 397,1 385,1 421,2 409,1 397,1 385,1 373,1 361,1 409,1
397,1 385,2 373,1 361,1 349,2 385,2 373,2 361,1 349,2 337,1 325,1 -469,1 -433,1 -409,1 -421,1
-409,1 -385,1 -397,2 -385,1 -361,1 -385,2 469,1 445,1 433,1 457,1 445,1 433,1 421,1 409,1 397,1
433,1 421,1 409,1 397,1 385,2 373,1 409,1 397,2 385,1 373,2 361,1 349,1 -469,1 -445,1 -421,2
-409,1 -397,1 -409,1 -397,1 -385,1 -373,1 -385,2 469,1 445,1 433,1 457,1 445,1 433,1 421,1 409,1
397,1 433,1 421,1 409,2 397,1 385,1 373,1 409,2 397,1 385,2 373,1 361,2 -481,1 -445,1 -421,1
-433,1 -421,1 -397,1 -409,2 -397,1 -373,1 -397,2 469,1 457,1 433,1 469,1 457,1 433,1 421,1 409,1
397,1 433,2 421,1 409,1 397,1 385,2 -481,1 -457,1 -433,2 -421,1 -397,1 -409,2 -397,1 -385,1
-397,2 469,1 457,1 445,1 469,1 457,1 445,1 433,1 421,1 409,1 433,2 421,1 409,1 397,2 385,1
-481,1 -457,1 -433,2 -421,1 -409,1 -421,2 -397,1 -385,1 -409,2 469,1 457,1 445,1 469,1 457,1
445,1 433,1 421,1 409,1 445,1 433,1 421,2 409,1 397,1 385,1 -481,1 -457,1 -433,1 -445,1 -433,1
-409,1 -421,2 -409,1 -385,1 -409,2 481,1 457,1 445,1 469,1 457,1 445,1 433,1 421,2 -481,1 -469,1
-445,2 -433,1 -421,1 -433,1 -421,1 -409,1 -397,1 -409,2 481,1 457,1 445,1 469,1 457,1 445,2
433,1 421,1 -481,1 -469,1 -445,2 -433,1 -421,1 -433,2 -409,1 -397,1 -421,1 -409,1 481,1 469,1
457,1 469,2 457,1 445,1 433,1 421,1 -1,53 1,2 -1,8 1,3 -1,8 1,4 -1,7 1,6 -1,7 1,7 -1,7 1,8 -1,8
1,8 -1,7 1,10 -1,6 1,12 -1,6 1,13 -1,5 1,15 -1,4 1,17 -1,4 1,18 -1,4 1,19 -1,3 1,21 -1,3 1,22
-1,3 1,23 -1,3 1,24 -1,2 1,25 -1,2 1,23 -1,2 1,22 -1,2 1,20 -1,2 1,18 -1,2 1,16 -1,2 1,15 -1,2
1,14 -1,2 1,13 -1,2 1,12 -1,1 1,11 -1,1 1,10 -1,1 1,9 -1,1 1,7 -1,1 1,6 -1,1 1,6 -1,1 1,5 -1,1
1,5 -1,1 1,4 -1,1 1,4 -1,1 1,24 -229,2 -241,1 -229,1 -241,1 -253,1 -241,2 -253,2 -241,2 -253,42
241,1 -253,8 241,1 253,2 -253,8 253,4 -253,7 253,6 -253,7 253,7 -253,7 253,8 -253,8 253,8 -253,7
253,10 -253,6 253,12 -253,5 253,14 -253,4 289,1 253,15 -253,4 253,17 -253,3 301,1 253,18 -253,3
253,20 -253,2 349,1 253,21 -253,2 301,1 253,22 -253,2 265,1 253,23 -253,2 253,25 -253,1 373,1
253,26 -253,1 349,1 253,24 -253,1 337,1 253,23 -253,1 325,1 253,21 -253,1 301,1 253,19 -253,1
301,1 253,17 433,1 277,1 253,16 421,1 265,1 253,15 421,1 253,14 397,1 253,13 385,1 253,12 373,1
253,11 373,1 253,10 289,1 253,8 289,1 253,7 277,1 253,7 277,1 253,51 -229,2 -241,1 -229,1 -241,1
-253,1 -241,2 -253,2 -241,2 -253,42 241,1 -253,8 217,1 253,2 -253,8 253,4 -253,7 241,1 253,5
-253,7 253,7 -253,7 253,8 -253,8 253,8 -253,7 253,10 -253,5 289,1 253,12 -253,4 325,1 253,14
-253,4 277,1 253,15 -253,3 313,1 253,17 -253,2 361,1 289,1 253,18 -253,2 325,1 265,1 253,19
-253,2 313,1 253,21 -253,1 361,1 289,1 253,22 -253,1 349,1 265,1 253,23 385,1 337,1 253,25 385,1
325,1 253,26 373,1 313,1 253,26 373,1 301,1 253,24 361,1 301,1 253,22 361,1 289,1 253,20 361,1
289,1 253,18 349,1 277,1 253,17 349,1 265,1 253,16 349,1 253,15 337,1 253,14 325,1 253,13 325,1
253,12 325,1 253,11 277,1 253,9 277,1 253,8 277,1 253,8 277,1 253,7 265,1 253,6 265,1 253,43
-229,2 -241,1 -229,1 -241,1 -253,1 -229,1 -241,1 -253,2 -241,2 -253,42 217,1 -253,9 253,2 -253,8
253,4 -253,8 253,5 -253,7 253,7 -253,7 253,8 -253,8 253,8 -253,7 253,10 -253,5 289,1 253,12
-253,4 301,1 265,1 253,13 -253,3 325,1 277,1 253,15 -253,2 349,1 301,1 253,17 -253,2 325,1 289,1
253,18 -253,1 361,1 313,1 265,1 253,19 385,1 349,1 301,1 253,21 361,1 337,1 289,1 253,22 361,1
325,1 277,1 253,23 361,1 313,1 265,1 253,24 349,1 313,1 253,26 349,1 301,1 253,27 337,1 301,1
253,25 337,1 289,1 253,23 337,1 289,1 253,21 337,1 289,1 253,20 325,1 277,1 253,18 325,1 277,1
253,17 325,1 265,1 253,16 325,1 265,1 253,14 313,1 253,14 313,1 253,13 313,1 253,12 277,1 253,10
277,1 253,9 277,1 253,9 277,1 253,8 265,1 253,7 265,1 253,7 265,1 253,6 265,1 253,27 -229,2
-241,1 -229,1 -241,1 -253,1 -229,1 -241,1 -253,2 -241,2 -253,3 -241,1 -253,48 253,2 -253,9 253,3
-253,8 253,5 -253,7 253,7 -253,7 253,8 -253,8 253,8 -253,6 313,1 253,10 -253,5 289,1 253,12
-253,3 349,1 301,1 265,1 253,13 -253,2 361,1 313,1 289,1 253,15 -253,2 337,1 301,1 265,1 253,16
-253,1 349,1 325,1 289,1 253,18 361,1 349,1 313,1 277,1 253,19 361,1 337,1 301,1 265,1 253,20
349,1 325,1 289,1 253,22 349,1 325,1 277,1 253,23 337,1 313,1 277,1 253,24 337,1 301,1 265,1
253,25 337,1 301,1 265,1 253,26 337,1 301,1 253,26 325,1 289,1 253,24 325,1 289,1 253,23 325,1
289,1 253,21 325,1 289,1 253,19 313,1 277,1 253,18 313,1 277,1 253,17 313,1 277,1 253,16 313,1
265,1 253,14 313,1 265,1 253,13 313,1 265,1 253,12 289,1 253,11 289,1 253,10 277,1 253,10 277,1
253,9 277,1 253,8 277,1 253,8 277,1 253,7 277,1 253,26 -217,2 -229,1 -217,1 -229,1 -253,1 -229,2
-253,2 -229,1 -241,1 -253,3 -241,1 -253,49 253,1 -253,9 253,3 -253,8 253,5 -253,7 289,1 253,6
-253,7 253,8 -253,8 265,1 253,7 -253,6 313,1 265,1 253,9 -253,4 325,1 301,1 265,1 253,11 -253,3
337,1 301,1 277,1 253,13 -253,2 349,1 313,1 289,1 253,15 -253,1 349,1 325,1 301,1 277,1 253,16
361,1 349,1 325,1 289,1 265,1 253,17 349,1 337,1 313,1 277,1 253,19 349,1 325,1 301,1 277,1
253,20 337,1 325,1 289,1 265,1 253,21 337,1 313,1 289,1 253,23 337,1 313,1 277,1 253,24 337,1
301,1 277,1 253,25 325,1 301,1 265,1 253,26 325,1 301,1 265,1 253,27 325,1 301,1 265,1 253,25
325,1 289,1 253,24 325,1 289,1 253,22 325,1 289,1 253,21 313,1 289,1 253,19 313,1 277,1 253,18
313,1 277,1 253,17 313,1 277,1 253,15 313,1 277,1 253,14 313,1 265,1 253,13 289,1 253,12 289,1
253,11 289,1 253,11 289,1 253,10 289,1 253,9 277,1 253,9 277,1 253,8 277,1 253,8 265,1 253,7
-217,2 -229,1 -205,1 -229,1 -241,1 -217,1 -229,1 -241,1 -253,1 -229,2 -253,3 -229,1 -241,1
-253,4 -241,1 -253,43 253,1 -253,9 253,3 -253,8 265,1 253,4 -253,8 253,6 -253,7 265,1 253,7
-253,7 337,1 277,1 253,7 -253,6 313,1 277,1 253,9 -253,4 325,1 301,1 277,1 253,11 -253,2 361,1
337,1 301,1 289,1 253,13 -253,1 361,1 337,1 313,1 289,1 265,1 253,14 361,1 349,1 325,1 301,1
277,1 253,16 349,1 337,1 313,1 301,1 265,1 253,17 349,1 337,1 313,1 289,1 265,1 253,18 349,1
325,1 301,1 277,1 253,20 337,1 325,1 301,1 277,1 253,21 337,1 313,1 289,1 265,1 253,22 337,1
313,1 289,1 265,1 253,23 325,1 313,1 277,1 253,25 325,1 301,1 277,1 253,26 325,1 301,1 277,1
253,27 325,1 301,1 265,1 253,26 325,1 301,1 265,1 253,24 325,1 301,1 265,1 253,22 313,1 289,1
265,1 253,21 313,1 289,1 253,20 313,1 289,1 253,19 313,1 289,1 253,18 313,1 277,1 253,16 313,1
277,1 253,15 313,1 277,1 253,14 289,1 265,1 253,12 289,1 265,1 253,12 289,1 265,1 253,11 289,1
253,11 289,1 253,10 289,1 253,10 289,1 253,9 289,1 253,9 -205,2 -217,1 -193,1 -217,1 -241,1
-193,1 -217,1 -241,1 -253,1 -205,1 -217,1 -241,1 -253,2 -217,1 -241,1 -253,4 -241,1 -253,43
253,1 -253,9 265,1 253,2 -253,8 301,1 253,4 -253,8 253,6 -253,7 277,1 253,7 -253,7 337,1 289,1
253,7 -253,5 361,1 313,1 289,1 253,9 -253,3 349,1 325,1 301,1 277,1 253,11 -253,2 349,1 337,1
313,1 289,1 265,1 253,12 373,1 349,1 337,1 313,1 301,1 277,1 253,14 349,2 325,1 313,1 289,1
265,1 253,15 349,1 337,1 325,1 301,1 277,1 253,17 349,1 337,1 313,1 289,1 265,1 253,18 337,1
325,1 313,1 289,1 265,1 253,19 337,1 325,1 301,1 277,1 253,21 337,1 325,1 301,1 277,1 253,22
337,1 313,1 289,1 265,1 253,23 325,1 313,1 289,1 265,1 253,24 325,1 313,1 289,1 265,1 253,25
325,1 313,1 277,1 253,27 325,1 301,1 277,1 253,27 325,1 301,1 277,1 253,26 325,1 301,1 277,1
253,24 325,1 301,1 277,1 253,22 313,1 301,1 265,1 253,21 313,1 289,1 265,1 253,19 313,1 289,1
265,1 253,18 313,1 289,1 253,18 313,1 289,1 253,17 313,1 289,1 253,16 301,1 277,1 253,14 301,1
277,1 253,13 301,1 265,1 253,12 301,1 265,1 253,11 301,1 265,1 253,11 289,1 265,1 253,10 289,1
265,1 253,9 289,1 265,1 253,9 -217,1 -205,1 -229,1 -181,1 -229,1 -253,1 -193,1 -217,1 -253,2
-217,1 -229,1 -253,3 -229,1 -241,1 -253,4 -241,1 -253,43 253,1 -253,9 253,3 -253,8 277,1 253,4
-253,7 301,1 253,6 -253,6 313,1 277,1 253,7 -253,6 349,1 313,1 277,1 253,7 -253,4 349,1 325,1
301,1 277,1 253,9 -253,2 349,1 337,1 313,1 301,1 277,1 253,11 361,1 349,1 337,1 325,1 301,1
289,1 265,1 253,12 349,1 337,1 325,1 313,1 289,1 277,1 253,14 337,2 313,1 301,1 289,1 265,1
253,15 337,1 325,1 313,1 289,1 277,1 253,17 337,1 325,1 301,1 289,1 265,1 253,18 325,1 313,1
301,1 277,1 265,1 253,19 325,1 313,1 301,1 277,1 253,21 325,1 313,1 289,1 277,1 253,22 325,1
301,1 289,1 265,1 253,23 325,1 301,1 289,1 265,1 253,24 313,1 301,1 277,1 253,26 313,1 301,1
277,1 253,27 313,1 301,1 277,1 253,28 313,1 301,1 277,1 253,27 313,1 289,1 277,1 253,25 313,1
289,1 265,1 253,23 313,1 289,1 265,1 253,22 313,1 289,1 265,1 253,20 313,1 289,1 265,1 253,19
301,1 289,1 253,19 301,1 277,1 253,18 301,1 277,1 253,16 289,1 265,1 253,15 289,1 265,1 253,14
289,1 265,1 253,13 289,1 265,1 253,12 289,1 265,1 253,11 289,1 265,1 253,11 -217,1 -205,1 -229,1
-181,1 -229,1 -253,1 -205,1 -229,1 -253,2 -229,1 -241,1 -253,3 -241,1 -253,48 289,1 253,1 -253,8
301,1 253,3 -253,7 313,1 265,1 253,4 -253,6 325,1 277,1 253,6 -253,5 337,1 301,1 265,1 253,7
-253,5 349,1 325,1 301,1 277,1 253,7 -253,3 349,1 325,1 313,1 289,1 277,1 253,9 349,2 325,1
313,1 301,1 289,1 277,1 253,11 337,2 325,1 313,1 289,1 277,1 265,1 253,12 337,1 325,1 313,1
301,1 289,1 265,1 253,14 325,2 313,1 289,1 277,1 265,1 253,15 325,1 313,1 301,1 289,1 265,1
253,17 325,1 313,1 301,1 277,1 265,1 253,18 313,1 301,1 289,1 277,1 253,20 313,1 301,1 289,1
265,1 253,21 313,1 301,1 289,1 265,1 253,22 313,1 301,1 277,1 265,1 253,23 313,1 301,1 277,1
253,25 301,1 289,1 277,1 253,26 301,1 289,1 277,1 253,27 301,1 289,1 265,1 253,28 301,1 289,1
265,1 253,28 301,1 289,1 265,1 253,26 301,1 289,1 265,1 253,24 301,1 289,1 265,1 253,23 301,1
277,1 253,22 301,1 277,1 253,21 301,1 277,1 253,19 301,1 277,1 253,18 301,1 277,1 253,17 289,1
265,1 253,15 289,1 265,1 253,14 289,1 265,1 253,14 289,1 265,1 253,13 277,1 265,1 253,12 -217,2
-241,1 -193,1 -241,1 -253,1 -217,1 -241,1 -253,2 -241,1 -253,53 277,1 253,1 -253,8 289,1 253,3
-253,7 289,1 265,1 253,4 -253,6 301,1 277,1 253,6 -253,5 313,1 289,1 265,1 253,7 -253,4 349,1
325,1 313,1 289,1 265,1 253,7 373,1 361,1 349,1 337,1 313,1 301,1 289,1 265,1 253,9 337,1 325,2
313,1 301,1 289,1 265,1 253,11 325,2 313,1 301,1 289,1 277,1 253,13 325,1 313,1 301,1 289,1
277,1 265,1 253,14 325,1 313,1 301,1 289,1 277,1 253,16 313,2 301,1 277,1 265,1 253,17 313,1
301,1 289,1 277,1 265,1 253,18 313,1 301,1 289,1 277,1 253,20 301,2 277,1 265,1 253,21 301,1
289,1 277,1 265,1 253,22 301,1 289,1 277,1 265,1 253,23 301,1 289,1 277,1 253,25 301,1 289,1
265,1 253,26 301,1 289,1 265,1 253,27 301,1 289,1 265,1 253,28 301,1 277,1 265,1 253,29 301,1
277,1 265,1 253,27 301,1 277,1 265,1 253,25 289,1 277,1 253,25 289,1 277,1 253,23 289,1 277,1
253,22 289,1 277,1 253,20 289,1 277,1 253,19 289,1 265,1 253,18 277,1 265,1 253,16 277,1 265,1
253,15 277,1 265,1 253,14 -217,2 -241,1 -205,1 -253,2 -229,1 -253,47 313,1 -253,8 313,1 277,1
253,1 -253,7 313,1 277,1 253,3 -253,6 313,1 289,1 265,1 253,4 -253,5 325,1 289,1 277,1 253,6
-253,4 325,1 301,1 277,1 265,1 253,7 -253,2 373,1 349,1 337,1 313,1 301,1 289,1 265,1 253,7
349,2 337,1 325,1 313,1 301,1 289,1 265,1 253,9 325,2 313,1 301,1 289,1 277,1 265,1 253,11 325,1
313,2 301,1 289,1 277,1 253,13 313,2 301,1 289,1 277,1 265,1 253,14 313,2 301,1 289,1 277,1
253,16 313,1 301,1 289,1 277,1 265,1 253,17 313,1 301,1 289,1 277,1 265,1 253,18 301,2 289,1
265,1 253,20 301,1 289,1 277,1 265,1 253,21 301,1 289,1 277,1 265,1 253,22 301,1 289,1 277,1
265,1 253,23 301,1 289,1 277,1 253,25 301,1 289,1 265,1 253,26 301,1 289,1 265,1 253,27 289,1
277,1 265,1 253,28 289,1 277,1 265,1 253,29 289,1 277,1 265,1 253,28 289,1 277,1 265,1 253,26
289,1 277,1 253,26 289,1 277,1 253,24 289,1 277,1 253,23 289,1 277,1 253,21 289,1 277,1 253,20
289,1 265,1 253,19 277,1 265,1 253,17 -229,2 -253,1 -217,1 -253,2 -241,1 -253,47 301,1 -253,8
301,1 265,1 253,1 -253,6 337,1 301,1 277,1 253,3 -253,5 325,1 301,1 277,1 265,1 253,4 -253,4
337,1 313,1 289,1 265,1 253,6 -253,3 337,1 313,1 301,1 277,1 265,1 253,7 373,1 361,1 349,1 337,1
325,1 313,1 301,1 277,1 265,1 253,7 337,2 325,1 313,1 301,1 289,1 277,1 265,1 253,9 325,1 313,2
301,1 289,1 277,1 265,1 253,11 313,2 301,1 289,2 277,1 253,13 313,2 301,1 289,1 277,1 265,1
253,14 313,1 301,1 289,1 277,2 253,16 301,2 289,1 277,1 265,1 253,17 301,2 289,1 277,1 265,1
253,18 301,1 289,1 277,1 265,1 253,20 301,1 289,1 277,1 265,1 253,21 301,1 289,1 277,1 265,1
253,22 301,1 289,1 277,1 265,1 253,23 301,1 289,1 277,1 253,25 289,1 277,1 265,1 253,26 289,1
277,1 265,1 253,27 289,1 277,1 265,1 253,28 289,1 277,1 265,1 253,29 289,1 277,1 265,1 253,29
289,1 277,1 265,1 253,27 289,1 277,1 253,27 289,1 277,1 253,25 289,1 277,1 253,24 289,1 277,1
253,22 289,1 265,1 253,21 289,1 265,1 253,20 -229,2 -253,1 -217,1 -253,50 301,1 -253,7 325,1
289,1 277,1 253,1 -253,6 325,1 301,1 277,1 253,3 -253,5 325,1 301,1 277,1 265,1 253,4 -253,3
361,1 325,1 313,1 289,1 277,1 253,6 -253,2 361,1 325,1 313,1 301,1 277,1 265,1 253,7 361,1 349,1
337,1 325,2 313,1 301,1 277,1 265,1 253,7 337,1 325,2 313,1 301,1 289,1 277,1 265,1 253,9 325,1
313,2 301,1 289,1 277,1 265,1 253,11 313,2 301,1 289,2 277,1 265,1 253,12 313,1 301,2 289,1
277,1 265,1 253,14 313,1 301,1 289,1 277,2 265,1 253,15 301,2 289,1 277,1 265,1 253,17 301,2
289,1 277,1 265,1 253,18 301,1 289,1 277,1 265,1 253,20 301,1 289,1 277,1 265,1 253,21 301,1
289,1 277,1 265,1 253,22 301,1 289,1 277,1 265,1 253,23 289,2 277,1 253,25 289,1 277,1 265,1
253,26 289,1 277,1 265,1 253,27 289,1 277,1 265,1 253,28 289,1 277,1 265,1 253,29 289,1 277,1
265,1 253,30 289,1 277,1 265,1 253,28 289,1 277,1 265,1 253,27 289,1 277,1 265,1 253,25 289,1
277,1 253,25 289,1 277,1 253,23 289,1 277,1 253,22 289,1 265,1 253,21 -229,2 -253,1 -229,1
-253,49 325,1 301,1 -253,7 313,1 289,1 277,1 253,1 -253,5 337,1 313,1 301,1 277,1 253,3 -253,4
337,1 313,1 301,1 289,1 265,1 253,4 -253,3 337,1 325,1 301,1 289,1 277,1 253,6 -253,1 373,1
337,1 325,1 313,1 301,1 277,1 265,1 253,7 349,2 337,1 325,1 313,2 301,1 289,1 265,1 253,7 325,3
313,1 301,1 289,1 277,1 265,1 253,9 313,2 301,2 289,1 277,1 265,1 253,11 313,2 301,1 289,2 277,1
265,1 253,12 313,1 301,2 289,1 277,1 265,1 253,14 301,2 289,2 277,1 265,1 253,15 301,2 289,1
277,1 265,1 253,17 301,2 289,1 277,1 265,1 253,18 301,1 289,1 277,2 265,1 253,19 301,1 289,1
277,1 265,1 253,21 301,1 289,1 277,1 265,1 253,22 289,2 277,1 265,1 253,23 289,2 277,1 265,1
253,24 289,2 277,1 253,26 289,1 277,1 265,1 253,27 289,1 277,1 265,1 253,28 289,1 277,1 265,1
253,29 289,1 277,1 265,1 253,30 289,1 277,1 265,1 253,30 289,1 277,1 265,1 253,28 289,1 277,1
265,1 253,26 289,1 277,1 265,1 253,25 289,1 277,1 253,24 289,1 277,1 253,23 289,1 277,1 253,22
-229,2 -253,1 -241,1 -253,49 325,1 301,1 -253,6 337,1 313,1 301,1 277,1 253,1 -253,5 337,1 313,1
301,1 277,1 265,1 253,2 -253,3 361,1 337,1 313,1 301,1 289,1 265,1 253,4 -253,2 361,1 337,1
325,1 301,1 289,1 277,1 265,1 253,5 373,1 361,1 337,1 325,1 313,1 301,1 289,1 265,1 253,7 349,1
337,2 325,1 313,2 301,1 289,1 277,1 253,7 325,3 313,1 301,1 289,2 277,1 265,1 253,8 313,3 301,1
289,1 277,2 265,1 253,10 313,2 301,1 289,2 277,1 265,1 253,12 313,1 301,2 289,1 277,1 265,2
253,13 301,2 289,2 277,1 265,1 253,15 301,2 289,1 277,2 265,1 253,16 301,2 289,1 277,1 265,1
253,18 301,1 289,2 277,1 265,1 253,19 301,1 289,1 277,2 265,1 253,20 301,1 289,1 277,1 265,1
253,22 301,1 289,1 277,1 265,1 253,23 301,1 289,1 277,1 265,1 253,24 289,2 277,1 265,1 253,25
289,2 277,1 265,1 253,26 289,2 277,1 253,28 289,1 277,1 265,1 253,29 289,1 277,1 265,1 253,30
289,1 277,1 265,1 253,31 289,1 277,1 265,1 253,29 289,1 277,1 265,1 253,28 289,1 277,1 265,1
253,26 289,1 277,1 265,1 253,25 289,1 277,1 265,1 253,23 289,1 277,1 265,1 253,22 -241,1 -229,1
-253,51 313,1 301,1 -253,6 337,1 313,1 301,1 277,1 265,1 -253,4 361,1 337,1 313,1 301,1 289,1
265,1 253,2 -253,3 349,1 337,1 313,1 301,1 289,1 277,1 253,4 -253,1 373,1 349,1 337,1 313,2
289,1 277,1 265,1 253,5 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 253,7 349,1 337,2 325,1
313,2 301,1 289,1 277,1 265,1 253,6 325,3 313,1 301,2 289,1 277,1 265,1 253,8 313,3 301,1 289,2
277,1 265,1 253,10 313,2 301,2 289,1 277,1 265,1 253,12 313,1 301,2 289,2 277,1 265,1 253,13
313,1 301,2 289,1 277,1 265,1 253,15 301,2 289,2 277,1 265,1 253,16 301,2 289,1 277,1 265,2
253,17 301,2 289,1 277,1 265,1 253,19 301,1 289,2 277,1 265,1 253,20 301,1 289,1 277,2 265,1
253,21 301,1 289,1 277,1 265,1 253,23 301,1 289,1 277,1 265,1 253,24 301,1 289,1 277,1 265,1
253,25 289,2 277,1 265,1 253,26 289,2 277,1 265,1 253,27 289,2 277,1 265,1 253,28 289,2 277,1
265,1 253,29 289,1 277,1 265,1 253,31 289,1 277,1 265,1 253,30 289,1 277,1 265,1 253,29 289,1
277,1 265,1 253,27 289,1 277,1 265,1 253,26 289,1 277,1 265,1 253,25 289,1 277,1 265,1 253,23
-241,2 -253,50 349,1 325,1 301,1 -253,5 361,1 337,1 313,1 301,1 289,1 265,1 -253,4 349,1 325,1
313,1 301,1 289,1 277,1 253,2 -253,2 373,1 349,1 325,1 313,1 301,1 289,1 277,1 265,1 253,3 385,1
361,1 349,1 337,1 313,2 301,1 289,1 265,1 253,5 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1
265,1 253,6 337,3 325,1 313,2 301,1 289,1 277,1 265,1 253,6 325,3 313,1 301,2 289,1 277,1 265,1
253,8 313,3 301,1 289,2 277,1 265,1 253,10 313,2 301,2 289,1 277,2 265,1 253,11 313,1 301,2
289,2 277,1 265,1 253,13 313,1 301,2 289,1 277,2 265,1 253,14 301,2 289,2 277,1 265,1 253,16
301,2 289,2 277,1 265,1 253,17 301,2 289,1 277,1 265,2 253,18 301,1 289,2 277,1 265,1 253,20
301,1 289,2 277,1 265,1 253,21 301,1 289,1 277,2 265,1 253,22 301,1 289,1 277,1 265,2 253,23
301,1 289,1 277,1 265,1 253,25 301,1 289,1 277,1 265,1 253,26 301,1 289,1 277,1 265,1 253,27
301,1 289,1 277,1 265,1 253,28 289,2 277,1 265,1 253,29 289,2 277,1 265,1 253,30 289,2 277,1
265,1 253,31 289,1 277,2 253,30 289,1 277,1 265,1 253,29 289,1 277,1 265,1 253,27 289,1 277,1
265,1 253,26 -241,1 -253,51 337,1 325,1 301,1 -253,5 361,1 337,1 313,1 301,1 289,1 277,1 -253,3
373,1 349,1 337,1 313,1 301,1 289,1 277,1 265,1 253,1 -253,2 361,1 349,1 325,1 313,2 289,1 277,1
265,1 253,3 373,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,4 349,2 337,1 325,1
313,1 301,1 289,1 277,1 265,1 253,6 337,3 325,2 313,1 301,1 289,1 277,1 265,1 253,6 325,3 313,2
301,1 289,1 277,2 265,1 253,7 313,3 301,2 289,1 277,2 265,1 253,9 313,2 301,2 289,2 277,1 265,1
253,11 313,2 301,2 289,1 277,1 265,2 253,12 313,1 301,2 289,2 277,1 265,1 253,14 313,1 301,2
289,1 277,2 265,1 253,15 301,2 289,2 277,1 265,1 253,17 301,2 289,1 277,2 265,1 253,18 301,2
289,1 277,2 265,1 253,19 301,2 289,1 277,1 265,1 253,21 301,1 289,2 277,1 265,1 253,22 301,1
289,2 277,1 265,1 253,23 301,1 289,1 277,2 265,1 253,24 301,1 289,1 277,2 265,1 253,25 301,1
289,1 277,1 265,1 253,27 301,1 289,1 277,1 265,1 253,28 301,1 289,1 277,1 265,1 253,29 301,1
289,1 277,1 265,1 253,30 301,1 289,1 277,1 265,1 253,31 301,1 289,1 277,1 265,1 253,30 289,2
277,1 265,1 253,29 289,2 277,1 265,1 253,27 -241,1 -253,43 361,1 -253,6 373,1 337,1 325,1 313,1
-253,4 385,1 349,1 337,1 325,1 301,1 289,1 277,1 -253,3 361,1 349,1 337,1 325,1 313,1 301,1
277,1 265,1 253,1 397,1 373,1 361,1 349,1 325,2 313,1 301,1 289,1 277,1 265,1 253,2 361,2 349,1
337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,4 349,2 337,1 325,1 313,1 301,2 289,1 277,1 253,6
337,3 325,2 313,1 301,2 289,1 277,1 265,1 253,5 325,3 313,2 301,1 289,2 277,1 265,1 253,7 325,1
313,2 301,2 289,2 277,1 265,1 253,9 313,3 301,1 289,2 277,1 265,2 253,10 313,2 301,2 289,1 277,2
265,1 253,12 313,1 301,2 289,2 277,1 265,2 253,13 313,1 301,2 289,1 277,2 265,1 253,15 313,1
301,2 289,1 277,2 265,1 253,16 301,2 289,2 277,1 265,1 253,18 301,2 289,2 277,1 265,1 253,19
301,2 289,1 277,2 265,1 253,20 301,2 289,1 277,1 265,2 253,21 301,1 289,2 277,1 265,1 253,23
301,1 289,2 277,1 265,1 253,24 301,1 289,2 277,1 265,1 253,25 301,1 289,1 277,2 265,1 253,26
301,1 289,1 277,2 265,1 253,27 301,1 289,1 277,1 265,2 253,28 301,1 289,1 277,1 265,1 253,30
301,1 289,1 277,1 265,1 253,31 301,1 289,1 277,1 265,1 253,31 301,1 289,1 277,1 265,1 253,30
301,1 289,1 277,1 265,1 253,29 -253,44 361,1 -253,6 361,1 337,1 325,1 313,1 -253,4 373,1 349,1
337,1 325,1 313,1 301,1 289,1 -253,2 385,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1
385,1 373,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 253,2 361,2 349,1 337,1 325,1
313,1 301,1 289,1 277,1 265,1 253,4 349,2 337,1 325,1 313,2 301,1 289,1 277,1 265,1 253,5 337,3
325,2 313,2 301,1 289,1 277,1 265,1 253,5 325,3 313,2 301,2 289,1 277,1 265,1 253,7 325,1 313,3
301,1 289,2 277,1 265,2 253,8 313,3 301,2 289,1 277,2 265,1 253,10 313,2 301,2 289,2 277,1 265,1
253,12 313,2 301,2 289,1 277,2 265,1 253,13 313,2 301,1 289,2 277,1 265,2 253,14 313,1 301,2
289,2 277,1 265,1 253,16 313,1 301,2 289,1 277,2 265,1 253,17 301,2 289,2 277,1 265,2 253,18
301,2 289,2 277,1 265,1 253,20 301,2 289,1 277,2 265,1 253,21 301,2 289,1 277,2 265,1 253,22
301,2 289,1 277,1 265,2 253,23 301,2 289,1 277,1 265,1 253,25 301,2 289,1 277,1 265,1 253,26
301,1 289,2 277,1 265,1 253,27 301,1 289,2 277,1 265,1 253,28 301,1 289,2 277,1 265,1 253,29
301,1 289,1 277,2 265,1 253,30 301,1 289,1 277,1 265,2 253,30 301,1 289,1 277,1 265,1 253,30
-253,44 361,1 -253,6 361,1 349,1 325,1 313,1 -253,4 373,1 349,1 337,1 325,1 313,1 301,1 289,1
-253,2 373,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 265,1 373,2 361,1 349,1 337,1 325,1
313,1 301,1 289,1 277,1 265,1 253,2 361,2 349,1 337,1 325,1 313,2 301,1 289,1 277,1 265,1 253,3
349,2 337,1 325,2 313,1 301,1 289,1 277,1 265,1 253,5 337,3 325,2 313,2 301,1 289,2 277,1 265,1
253,4 337,1 325,3 313,2 301,1 289,2 277,1 265,1 253,6 325,2 313,2 301,2 289,1 277,2 265,1 253,8
325,1 313,2 301,2 289,2 277,1 265,1 253,10 313,3 301,2 289,1 277,2 265,1 253,11 313,2 301,2
289,2 277,1 265,1 253,13 313,2 301,2 289,1 277,2 265,1 253,14 313,2 301,1 289,2 277,1 265,2
253,15 313,1 301,2 289,2 277,1 265,1 253,17 313,1 301,2 289,1 277,2 265,1 253,18 313,1 301,2
289,1 277,1 265,2 253,19 313,1 301,1 289,2 277,1 265,1 253,21 301,2 289,2 277,1 265,1 253,22
301,2 289,1 277,2 265,1 253,23 301,2 289,1 277,2 265,1 253,24 301,2 289,1 277,1 265,2 253,25
301,2 289,1 277,1 265,1 253,27 301,2 289,1 277,1 265,1 253,28 301,2 289,1 277,1 265,1 253,29
301,2 289,1 277,1 265,1 253,30 301,1 289,2 277,1 265,1 253,30 301,1 289,2 277,1 265,1 253,29
-289,1 -301,1 -253,1 -265,1 -253,2 -265,1 -253,28 349,1 -253,5 361,1 337,1 313,1 301,1 -253,3
361,1 337,1 325,1 313,1 301,1 289,1 277,1 361,2 349,1 337,1 325,1 313,1 301,1 289,1 277,2 265,1
349,1 337,1 325,1 313,2 301,1 289,2 277,1 265,1 253,2 325,2 313,2 301,1 289,2 277,1 265,1 253,4
325,1 313,2 301,2 289,1 277,1 265,2 253,5 313,2 301,2 289,2 277,1 265,1 253,7 313,3 301,2 289,2
277,1 265,2 253,6 301,3 289,2 277,2 265,2 253,8 301,1 289,3 277,2 265,1 253,11 289,3 277,2 265,2
253,12 289,2 277,3 265,1 253,14 289,2 277,2 265,2 253,15 289,2 277,2 265,1 253,17 289,1 277,2
265,2 253,18 289,1 277,2 265,2 253,19 277,3 265,1 253,21 277,2 265,2 253,22 277,2 265,2 253,23
277,2 265,2 253,24 277,2 265,1 253,26 277,2 265,1 253,27 277,2 265,1 253,28 277,2 265,1 253,29
277,2 265,1 253,30 277,1 265,2 253,31 -289,1 -301,1 -253,1 -277,1 -253,2 -265,1 -253,28 349,1
-253,5 361,1 337,1 325,1 313,1 -253,2 385,1 361,1 337,1 325,1 313,2 301,1 289,1 361,2 349,1
337,1 325,1 313,1 301,2 289,1 277,1 265,1 349,1 337,1 325,2 313,1 301,2 289,1 277,1 265,1 253,2
337,1 325,2 313,1 301,2 289,1 277,2 265,1 253,3 325,2 313,1 301,2 289,2 277,1 265,1 253,5 325,1
313,2 301,1 289,2 277,1 265,2 253,6 325,1 313,3 301,2 289,1 277,2 265,1 253,6 313,1 301,3 289,2
277,2 265,1 253,8 301,2 289,2 277,2 265,2 253,10 301,1 289,3 277,2 265,1 253,12 289,3 277,2
265,2 253,13 289,3 277,2 265,1 253,15 289,2 277,2 265,2 253,16 289,2 277,2 265,1 253,18 289,2
277,1 265,2 253,19 289,1 277,2 265,2 253,20 289,1 277,2 265,2 253,21 289,1 277,2 265,1 253,23
289,1 277,2 265,1 253,24 289,1 277,1 265,2 253,25 277,2 265,2 253,26 277,2 265,2 253,27 277,2
265,1 253,29 277,2 265,1 253,30 277,2 265,1 253,31 -301,2 -253,1 -277,1 -265,1 -253,1 -277,1
-253,3 -265,1 -253,24 361,1 -253,5 361,1 337,1 325,1 313,1 -253,2 373,1 361,1 349,1 337,1 325,1
313,1 301,1 289,1 361,2 349,1 337,1 325,2 313,1 301,1 289,1 277,2 349,1 337,2 325,1 313,2 301,1
289,2 277,1 265,1 253,1 337,2 325,1 313,2 301,1 289,2 277,1 265,1 253,3 325,2 313,2 301,2 289,1
277,1 265,2 253,4 325,1 313,2 301,2 289,2 277,1 265,1 253,6 325,2 313,2 301,2 289,2 277,2 265,1
253,5 313,2 301,3 289,2 277,1 265,2 253,7 301,3 289,2 277,2 265,2 253,9 301,2 289,2 277,2 265,2
253,11 301,1 289,3 277,2 265,1 253,13 289,3 277,2 265,2 253,14 289,3 277,2 265,1 253,16 289,3
277,1 265,2 253,17 289,2 277,2 265,2 253,18 289,2 277,2 265,1 253,20 289,2 277,2 265,1 253,21
289,2 277,1 265,2 253,22 289,1 277,2 265,2 253,23 289,1 277,2 265,2 253,24 289,1 277,2 265,1
253,26 289,1 277,2 265,1 253,27 289,1 277,2 265,1 253,28 289,1 277,2 265,1 253,29 -313,1 -301,1
-265,1 -301,1 -265,1 -253,1 -301,1 -277,1 -253,2 -277,2 -253,3 -277,1 -265,1 -253,4 -265,1
-253,6 -265,1 -253,15 337,1 -265,1 -253,4 373,1 337,1 325,1 301,1 289,1 -265,1 -253,2 361,1
337,1 325,1 313,1 301,1 289,1 277,1 265,1 385,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,2
265,1 253,1 349,1 337,1 325,1 313,2 301,1 289,1 277,2 265,1 253,3 325,2 313,2 301,1 289,1 277,2
265,1 253,5 325,1 313,2 301,1 289,2 277,1 265,2 253,6 325,1 313,2 301,2 289,2 277,2 265,1 253,6
301,3 289,2 277,2 265,2 253,8 289,3 277,3 265,2 253,10 289,2 277,3 265,2 253,12 289,2 277,2
265,2 253,14 289,1 277,2 265,3 253,15 277,3 265,2 253,17 277,3 265,2 253,18 277,2 265,2 253,20
277,2 265,2 253,21 277,2 265,2 253,22 277,2 265,2 253,23 277,2 265,1 253,25 277,1 265,2 253,26
277,1 265,2 253,27 277,1 265,2 253,28 277,1 265,2 253,29 -325,1 -313,1 -265,1 -301,1 -277,1
-253,1 -301,1 -277,1 -253,2 -289,1 -277,1 -265,1 -253,2 -277,1 -265,2 -253,3 -265,2 -253,5
-265,1 -253,7 -265,1 -253,6 373,1 337,1 -265,1 -253,4 373,1 349,1 325,1 313,1 301,1 -265,1
-253,2 361,1 349,1 337,1 325,1 313,1 301,1 289,1 277,1 373,1 361,1 349,1 337,1 325,1 313,1 301,2
289,1 277,1 265,1 253,1 349,1 337,1 325,2 313,1 301,2 289,1 277,1 265,2 253,2 337,1 325,2 313,1
301,2 289,1 277,2 265,1 253,4 325,2 313,1 301,2 289,1 277,2 265,1 253,6 325,2 313,2 301,2 289,2
277,2 265,1 253,5 313,1 301,3 289,2 277,2 265,2 253,7 301,1 289,3 277,3 265,1 253,10 289,3 277,3
265,2 253,11 289,2 277,3 265,2 253,13 289,2 277,2 265,2 253,15 289,1 277,3 265,2 253,16 289,1
277,2 265,2 253,18 289,1 277,2 265,2 253,19 277,3 265,2 253,20 277,3 265,1 253,22 277,2 265,2
253,23 277,2 265,2 253,24 277,2 265,2 253,25 277,2 265,2 253,26 277,2 265,1 253,28 277,2 265,1
253,29 -325,1 -313,1 -277,1 -301,1 -277,1 -253,1 -301,1 -289,1 -265,1 -253,1 -289,1 -277,1
-265,1 -253,2 -277,2 -265,1 -253,3 -277,1 -265,2 -253,4 -265,2 -253,6 -265,1 -253,6 373,1 337,1
-277,1 -253,4 373,1 349,1 337,1 313,1 301,1 -265,2 -253,1 361,1 349,1 337,1 325,1 313,1 301,1
289,1 277,1 373,1 361,1 349,1 337,1 325,2 313,1 301,1 289,1 277,2 265,1 349,2 337,1 325,1 313,2
301,1 289,2 277,1 265,1 253,2 337,2 325,1 313,2 301,1 289,2 277,1 265,1 253,4 325,2 313,2 301,1
289,2 277,1 265,2 253,5 325,2 313,3 301,2 289,2 277,1 265,2 253,4 313,2 301,3 289,2 277,2 265,1
253,7 301,2 289,3 277,2 265,2 253,9 301,1 289,3 277,2 265,2 253,11 289,3 277,3 265,1 253,13
289,3 277,2 265,2 253,14 289,2 277,2 265,2 253,16 289,2 277,2 265,2 253,17 289,1 277,3 265,2
253,18 289,1 277,2 265,2 253,20 289,1 277,2 265,2 253,21 289,1 277,2 265,2 253,22 289,1 277,2
265,2 253,23 277,3 265,1 253,25 277,2 265,2 253,26 277,2 265,2 253,27 277,2 265,2 253,28 -337,1
-325,1 -289,1 -313,1 -289,1 -265,1 -313,1 -289,1 -265,1 -253,1 -289,2 -265,2 -253,1 -289,1
-277,1 -265,2 -253,2 -277,2 -265,2 -253,3 -277,1 -265,2 -253,5 -265,2 -253,5 373,1 349,1 -277,1
-265,1 -253,3 373,1 349,1 337,1 325,1 313,1 -277,1 -265,1 397,1 373,1 349,1 337,1 325,1 313,2
301,1 289,1 373,2 349,2 337,1 325,1 313,1 301,2 289,1 277,1 265,1 349,2 337,1 325,2 313,1 301,2
289,1 277,2 265,1 253,1 337,2 325,2 313,1 301,2 289,1 277,2 265,1 253,3 325,3 313,1 301,2 289,2
277,1 265,1 253,5 337,1 325,2 313,2 301,2 289,2 277,2 265,1 253,4 313,3 301,3 289,2 277,2 265,1
253,6 301,3 289,3 277,2 265,2 253,8 301,2 289,3 277,2 265,2 253,10 301,1 289,3 277,2 265,2
253,12 289,3 277,3 265,2 253,13 289,3 277,2 265,2 253,15 289,2 277,3 265,2 253,16 289,2 277,2
265,2 253,18 289,2 277,2 265,2 253,19 289,2 277,2 265,2 253,20 289,2 277,2 265,1 253,22 289,1
277,2 265,2 253,23 289,1 277,2 265,2 253,24 289,1 277,2 265,2 253,25 289,1 277,2 265,2 253,26
-337,1 -325,1 -289,1 -313,1 -289,1 -265,1 -313,1 -289,1 -277,1 -253,1 -301,1 -289,1 -277,1
-265,1 -253,1 -289,2 -277,1 -265,1 -253,2 -277,2 -265,2 -253,3 -277,2 -265,1 -253,5 -277,1
-265,2 -253,4 385,1 349,1 -277,1 -265,1 -253,3 373,1 361,1 337,1 325,1 313,1 -277,1 -265,1 397,1
373,1 361,1 349,1 337,1 325,1 313,1 301,1 289,1 373,2 361,1 349,1 337,1 325,2 313,1 301,1 289,2
277,1 361,1 349,1 337,2 325,1 313,2 301,1 289,2 277,1 265,1 253,1 349,1 337,2 325,1 313,2 301,1
289,2 277,1 265,2 253,2 337,1 325,2 313,2 301,2 289,1 277,2 265,1 253,4 337,2 325,2 313,2 301,2
289,2 277,2 265,1 253,3 325,1 313,3 301,2 289,3 277,1 265,2 253,5 313,1 301,3 289,3 277,2 265,2
253,7 301,3 289,3 277,2 265,2 253,9 301,2 289,3 277,2 265,2 253,11 301,1 289,3 277,2 265,2
253,13 301,1 289,3 277,2 265,2 253,14 289,3 277,2 265,2 253,16 289,3 277,2 265,2 253,17 289,3
277,2 265,2 253,18 289,2 277,2 265,2 253,20 289,2 277,2 265,2 253,21 289,2 277,2 265,2 253,22
289,2 277,2 265,2 253,23 289,2 277,2 265,1 253,25 289,2 277,2 265,1 253,26 -349,1 -325,1 -301,1
-325,1 -301,1 -277,1 -325,1 -301,1 -277,1 -265,1 -301,2 -277,2 -253,1 -301,1 -289,1 -277,1
-265,1 -253,2 -289,1 -277,2 -265,1 -253,3 -277,2 -265,2 -253,4 -277,2 -265,2 -253,3 385,1 361,1
-289,1 -265,2 -253,2 385,1 361,1 349,1 337,1 325,1 -277,2 397,1 373,1 361,1 349,1 337,1 325,2
313,1 301,1 385,1 373,1 361,1 349,2 337,1 325,1 313,2 301,1 289,1 277,1 361,2 349,1 337,1 325,2
313,2 301,1 289,2 277,1 265,1 349,2 337,1 325,2 313,1 301,2 289,2 277,1 265,1 253,2 337,2 325,2
313,2 301,1 289,2 277,1 265,2 253,3 337,2 325,3 313,2 301,2 289,2 277,1 265,2 253,2 325,2 313,3
301,2 289,2 277,2 265,2 253,4 313,2 301,3 289,3 277,2 265,1 253,7 313,1 301,3 289,3 277,2 265,1
253,9 301,3 289,3 277,2 265,2 253,10 301,2 289,3 277,2 265,2 253,12 301,2 289,3 277,2 265,1
253,14 301,1 289,3 277,2 265,2 253,15 301,1 289,3 277,2 265,2 253,16 301,1 289,2 277,2 265,2
253,18 301,1 289,2 277,2 265,2 253,19 289,3 277,2 265,2 253,20 289,3 277,2 265,1 253,22 289,3
277,2 265,1 253,23 289,2 277,2 265,2 253,24 289,2 277,2 265,2 253,25 -325,1 -361,1 -301,1 -349,1
-313,1 -289,1 -337,1 -325,1 -301,1 -277,1 -325,1 -313,1 -301,1 -289,1 -265,1 -313,1 -301,2
-289,1 -277,1 -253,1 -301,2 -289,2 -277,1 -265,1 -253,1 -301,1 -289,2 -277,2 -265,1 -253,2
-289,2 -277,2 -265,1 -253,4 -325,1 -277,3 -265,1 -253,2 361,1 337,1 313,1 -325,1 -301,1 -277,1
-265,2 361,1 337,1 325,1 313,1 301,1 289,1 -325,1 -301,1 373,1 349,1 337,1 325,1 313,1 301,1
289,2 277,1 265,1 361,1 349,1 337,1 325,2 313,1 301,1 289,2 277,1 265,1 253,2 337,2 325,1 313,2
301,1 289,1 277,2 265,1 253,4 325,2 313,1 301,2 289,1 277,2 265,2 253,5 325,2 313,2 301,2 289,2
277,2 265,2 253,4 313,1 301,3 289,2 277,2 265,2 253,7 289,4 277,2 265,3 253,9 289,2 277,3 265,2
253,12 289,1 277,3 265,2 253,14 277,3 265,3 253,15 277,2 265,3 253,17 277,2 265,2 253,19 277,1
265,3 253,20 277,1 265,3 253,21 277,1 265,2 253,23 277,1 265,2 253,24 265,3 253,25 -337,1 -373,1
-313,1 -361,1 -325,1 -289,1 -349,1 -325,1 -301,1 -289,1 -325,2 -301,2 -265,1 -313,2 -301,2
-277,1 -253,1 -313,1 -301,2 -289,1 -277,1 -265,1 -253,1 -301,2 -289,2 -277,1 -265,1 -253,2
-289,3 -277,2 -265,1 -253,3 -337,1 -289,1 -277,2 -265,2 -253,1 361,1 337,1 325,1 -337,1 -313,1
-277,2 -265,1 361,1 337,1 325,1 313,1 301,1 289,1 -337,1 -313,1 373,1 361,1 337,1 325,2 313,1
301,1 289,1 277,2 361,1 349,2 337,1 325,1 313,1 301,2 289,1 277,2 265,1 253,1 337,2 325,2 313,1
301,2 289,1 277,2 265,1 253,3 325,2 313,2 301,1 289,2 277,2 265,1 253,5 325,3 313,2 301,2 289,2
277,2 265,1 253,4 313,2 301,2 289,3 277,2 265,2 253,6 301,2 289,3 277,2 265,2 253,9 289,3 277,3
265,2 253,11 289,2 277,3 265,2 253,13 289,1 277,3 265,2 253,15 277,3 265,3 253,16 277,3 265,2
253,18 277,2 265,3 253,19 277,2 265,2 253,21 277,2 265,2 253,22 277,1 265,3 253,23 -337,1 -373,1
-313,1 -361,1 -325,1 -301,1 -361,1 -337,1 -313,1 -289,1 -337,1 -325,1 -313,1 -301,1 -277,1
-325,1 -313,2 -301,1 -289,1 -265,1 -313,2 -301,2 -289,1 -277,1 -253,1 -301,2 -289,2 -277,2
-265,1 -253,1 -301,2 -289,2 -277,1 -265,2 -253,2 -337,1 -289,2 -277,2 -265,1 -253,1 361,1 349,1
325,1 -337,1 -313,1 -277,2 385,1 361,1 349,1 337,1 325,1 313,1 301,1 -337,1 -313,1 373,1 361,1
349,1 337,1 325,1 313,1 301,2 289,1 277,1 361,2 349,1 337,1 325,2 313,1 301,1 289,2 277,1 265,2
349,1 337,2 325,1 313,2 301,1 289,2 277,1 265,2 253,2 337,1 325,2 313,1 301,2 289,2 277,1 265,2
253,4 337,1 325,2 313,2 301,2 289,2 277,2 265,2 253,3 313,3 301,2 289,3 277,2 265,2 253,5 301,3
289,3 277,2 265,2 253,8 301,1 289,3 277,3 265,2 253,10 289,3 277,3 265,2 253,12 289,2 277,3
265,2 253,14 289,1 277,3 265,3 253,15 277,4 265,2 253,17 277,3 265,2 253,19 277,3 265,2 253,20
277,2 265,3 253,21 277,2 265,2 253,23 -349,1 -385,1 -325,1 -373,1 -337,1 -301,1 -361,1 -337,1
-313,1 -301,1 -337,2 -313,2 -277,1 -325,2 -313,1 -301,1 -289,1 -265,1 -325,1 -313,1 -301,2
-289,1 -277,1 -253,1 -313,1 -301,3 -289,1 -277,1 -265,1 -253,1 -301,3 -289,2 -277,1 -265,1
-253,2 -349,1 -301,1 -289,2 -277,2 -265,1 373,1 349,1 337,1 -349,1 -325,1 -289,2 385,1 361,1
349,1 337,1 325,1 313,1 301,1 -349,1 397,1 373,1 361,1 349,1 337,1 325,2 313,1 301,1 289,1 277,1
361,2 349,1 337,2 325,1 313,1 301,2 289,1 277,2 265,1 349,2 337,1 325,2 313,1 301,2 289,1 277,2
265,1 253,2 337,2 325,1 313,2 301,2 289,1 277,2 265,2 253,3 337,2 325,2 313,2 301,2 289,2 277,2
265,2 253,2 313,4 301,2 289,2 277,3 265,1 253,5 301,4 289,2 277,3 265,2 253,7 301,2 289,3 277,3
265,2 253,9 289,4 277,3 265,2 253,11 289,3 277,3 265,2 253,13 289,2 277,3 265,2 253,15 289,1
277,3 265,3 253,16 289,1 277,3 265,2 253,18 277,3 265,3 253,19 277,3 265,2 253,21 277,3 265,2
253,22 -361,1 -385,1 -337,1 -373,1 -337,1 -313,1 -373,1 -349,1 -325,1 -301,1 -349,1 -337,1
-325,1 -313,1 -289,1 -337,1 -325,2 -313,1 -301,1 -277,1 -325,2 -313,2 -301,1 -277,1 -265,1
-313,2 -301,2 -289,1 -277,1 -265,1 -253,1 -313,1 -301,3 -289,1 -277,1 -265,2 -253,1 -349,1
-301,2 -289,2 -277,1 -265,1 373,1 349,1 337,1 -349,1 -325,1 -289,2 385,1 373,1 361,1 337,1 325,2
313,1 -349,1 397,1 373,1 361,1 349,2 337,1 325,1 313,1 301,2 289,1 373,1 361,1 349,2 337,1 325,2
313,1 301,2 289,1 277,1 265,1 349,2 337,2 325,1 313,2 301,1 289,2 277,2 265,1 253,1 337,2 325,2
313,2 301,1 289,2 277,2 265,1 253,3 337,3 325,2 313,2 301,2 289,2 277,2 265,2 253,1 325,2 313,3
301,2 289,2 277,2 265,2 253,4 313,2 301,3 289,2 277,3 265,2 253,6 301,3 289,3 277,3 265,2 253,8
301,2 289,3 277,2 265,3 253,10 289,4 277,3 265,2 253,12 289,3 277,3 265,2 253,14 289,2 277,3
265,2 253,16 289,2 277,3 265,2 253,17 289,1 277,3 265,3 253,18 289,1 277,3 265,2 253,20 289,1
277,3 265,2 253,21 -373,1 -397,1 -337,1 -385,1 -349,1 -313,1 -373,1 -349,1 -325,1 -313,1 -349,2
-325,1 -313,1 -289,1 -337,2 -325,1 -313,1 -301,1 -277,1 -325,2 -313,2 -301,1 -289,1 -265,1
-325,1 -313,3 -301,1 -289,1 -277,1 -253,1 -313,2 -301,2 -289,2 -277,1 -265,1 -253,1 -361,1
-313,1 -301,2 -289,1 -277,2 373,1 361,1 349,1 -361,1 -337,1 -301,1 -289,1 397,1 373,1 361,1
349,1 337,1 325,1 313,1 -361,1 397,1 385,1 373,1 361,1 349,1 337,1 325,2 313,1 301,1 289,1 373,1
361,2 349,1 337,2 325,1 313,2 301,1 289,2 277,1 361,1 349,2 337,1 325,2 313,1 301,2 289,2 277,1
265,2 349,1 337,2 325,1 313,2 301,2 289,2 277,1 265,2 253,2 349,1 337,2 325,3 313,2 301,2 289,2
277,1 265,2 253,1 325,3 313,2 301,3 289,2 277,2 265,2 253,3 313,3 301,3 289,2 277,3 265,2 253,5
313,1 301,3 289,3 277,2 265,2 253,8 301,3 289,3 277,2 265,3 253,9 301,2 289,3 277,2 265,3 253,11
301,1 289,3 277,3 265,2 253,13 289,3 277,3 265,2 253,15 289,3 277,2 265,3 253,16 289,2 277,3
265,2 253,18 289,2 277,3 265,2 253,19 289,2 277,2 265,2 253,21 -373,1 -409,1 -349,1 -385,1
-361,1 -325,1 -385,1 -361,1 -337,1 -313,1 -361,1 -349,1 -337,1 -325,1 -301,1 -349,1 -337,1
-325,2 -313,1 -289,1 -337,1 -325,3 -301,1 -289,1 -277,1 -325,2 -313,2 -301,1 -289,1 -277,1
-265,1 -325,1 -313,3 -301,1 -289,1 -277,1 -265,1 -253,1 -361,1 -313,1 -301,3 -289,1 -277,1 385,1
361,1 349,1 -361,1 -337,1 -301,2 397,1 373,1 361,1 349,1 337,1 325,2 421,1 397,1 385,1 373,1
361,1 349,2 337,1 325,1 313,2 301,1 373,2 361,1 349,2 337,1 325,2 313,1 301,2 289,1 277,1 361,1
349,2 337,2 325,1 313,2 301,2 289,1 277,2 265,1 349,2 337,1 325,2 313,2 301,2 289,1 277,2 265,2
253,1 349,2 337,2 325,2 313,2 301,3 289,1 277,2 265,2 325,4 313,2 301,3 289,2 277,2 265,2 253,2
313,4 301,3 289,2 277,2 265,2 253,5 313,2 301,3 289,3 277,2 265,2 253,7 301,4 289,3 277,2 265,2
253,9 301,3 289,3 277,2 265,2 253,11 301,2 289,3 277,3 265,2 253,12 301,1 289,3 277,3 265,2
253,14 289,4 277,2 265,2 253,16 289,3 277,3 265,2 253,17 289,3 277,2 265,3 253,18 -385,1 -409,1
-349,1 -397,1 -361,1 -325,1 -385,1 -361,1 -337,1 -325,1 -361,2 -337,1 -325,1 -301,1 -349,2
-337,1 -325,1 -313,1 -289,1 -337,2 -325,2 -313,1 -301,1 -277,1 -337,1 -325,2 -313,2 -301,1
-289,1 -265,1 -325,2 -313,2 -301,2 -289,1 -277,1 -253,1 -373,1 -313,3 -301,1 -289,2 385,1 373,1
349,1 -373,1 -349,1 -313,1 -301,1 397,1 385,1 373,1 361,1 349,1 337,1 325,1 421,1 397,1 385,1
373,1 361,2 349,1 337,1 325,2 313,1 301,1 385,1 373,1 361,2 349,1 337,2 325,1 313,2 301,1 289,2
361,2 349,2 337,1 325,2 313,2 301,1 289,2 277,2 349,2 337,2 325,2 313,2 301,1 289,2 277,2 265,2
349,3 337,2 325,2 313,2 301,2 289,2 277,2 265,1 337,2 325,3 313,2 301,3 289,2 277,2 265,2 253,1
325,2 313,3 301,3 289,2 277,2 265,2 253,4 313,3 301,3 289,3 277,2 265,2 253,6 313,2 301,3 289,3
277,2 265,2 253,8 301,4 289,3 277,2 265,2 253,10 301,3 289,3 277,2 265,2 253,12 301,2 289,3
277,3 265,2 253,13 301,2 289,3 277,2 265,2 253,15 301,1 289,3 277,3 265,2 253,16 289,4 277,2
265,2 253,18 -397,1 -421,1 -361,1 -397,1 -373,1 -337,1 -397,1 -373,1 -349,1 -325,1 -373,1 -361,1
-349,1 -337,1 -313,1 -361,1 -349,1 -337,2 -313,1 -301,1 -349,1 -337,3 -313,1 -301,1 -289,1
-337,2 -325,2 -313,1 -301,1 -289,1 -277,1 -337,1 -325,2 -313,2 -301,1 -289,1 -277,1 -265,1
-373,1 -325,1 -313,2 -301,2 -289,1 397,1 373,1 361,1 -373,1 -349,1 -313,2 397,1 385,1 373,1
361,1 349,1 337,1 325,1 421,1 409,1 397,1 385,1 373,1 361,1 349,2 337,1 325,1 313,2 385,1 373,2
361,1 349,2 337,2 325,1 313,2 301,1 289,1 373,1 361,2 349,1 337,2 325,2 313,2 301,1 289,2 277,1
361,1 349,2 337,2 325,2 313,1 301,2 289,2 277,1 265,2 361,1 349,2 337,3 325,2 313,2 301,2 289,2
277,2 337,3 325,3 313,2 301,3 289,2 277,2 265,1 253,1 325,3 313,3 301,3 289,2 277,2 265,2 253,3
325,1 313,3 301,3 289,3 277,2 265,2 253,5 313,3 301,3 289,3 277,2 265,2 253,7 313,2 301,3 289,3
277,2 265,2 253,9 301,4 289,3 277,2 265,2 253,11 301,3 289,3 277,3 265,2 253,12 301,3 289,3
277,2 265,2 253,14 301,2 289,3 277,2 265,2 253,16 301,2 289,3 277,2 265,2 253,17 -409,1 -421,1
-361,1 -409,1 -373,1 -349,1 -397,1 -373,1 -349,1 -337,1 -373,2 -349,1 -337,1 -313,1 -361,2
-349,1 -337,1 -325,1 -301,1 -349,2 -337,2 -325,1 -313,1 -289,1 -349,1 -337,2 -325,2 -313,1
-301,1 -277,1 -337,2 -325,2 -313,2 -301,1 -289,1 -265,1 -385,1 -325,2 -313,2 -301,1 433,1 397,1
373,1 361,1 -385,1 -361,1 -313,1 433,1 409,1 385,1 373,2 361,1 349,1 337,1 421,1 409,1 397,1
385,1 373,1 361,2 349,1 337,2 325,1 313,1 385,2 373,1 361,2 349,2 337,1 325,2 313,1 301,2 373,1
361,2 349,2 337,2 325,1 313,2 301,2 289,1 277,1 361,2 349,2 337,1 325,2 313,2 301,2 289,2 277,2
361,2 349,2 337,3 325,2 313,2 301,2 289,2 277,1 337,4 325,3 313,2 301,2 289,2 277,3 265,1 325,4
313,3 301,3 289,2 277,2 265,2 253,2 325,2 313,3 301,3 289,3 277,2 265,2 253,4 313,4 301,3 289,3
277,2 265,2 253,6 313,3 301,3 289,3 277,2 265,2 253,8 313,2 301,3 289,3 277,2 265,2 253,10 313,1
301,3 289,3 277,2 265,2 253,12 301,4 289,2 277,3 265,2 253,13 301,3 289,3 277,2 265,2 253,15
301,3 289,2 277,3 265,2 253,16 -409,1 -433,1 -373,1 -421,1 -385,1 -349,1 -409,1 -385,1 -361,1
-337,1 -385,1 -373,1 -361,1 -349,1 -325,1 -373,1 -361,1 -349,2 -325,1 -313,1 -361,1 -349,2
-337,1 -325,1 -313,1 -301,1 -349,2 -337,2 -325,1 -313,1 -301,1 -289,1 -349,1 -337,2 -325,2
-313,1 -301,1 -289,1 -277,1 -385,1 -337,1 -325,2 -313,2 433,1 409,1 385,1 373,1 -385,1 -361,1
-325,1 433,1 409,1 397,1 385,1 373,1 361,1 349,1 337,1 421,1 409,1 397,1 385,2 373,1 361,1 349,2
337,1 325,2 397,1 385,1 373,2 361,2 349,1 337,2 325,1 313,2 301,1 373,2 361,2 349,2 337,2 325,1
313,2 301,2 289,1 361,2 349,2 337,2 325,2 313,2 301,2 289,1 277,2 361,3 349,2 337,3 325,2 313,2
301,2 289,2 349,2 337,3 325,3 313,2 301,2 289,3 277,1 265,1 337,2 325,3 313,3 301,3 289,2 277,2
265,2 253,1 325,3 313,4 301,2 289,3 277,2 265,2 253,3 325,2 313,3 301,3 289,3 277,2 265,2 253,5
313,4 301,3 289,3 277,2 265,2 253,7 313,3 301,3 289,3 277,2 265,2 253,9 313,2 301,3 289,3 277,2
265,2 253,11 313,1 301,4 289,2 277,3 265,2 253,12 313,1 301,3 289,3 277,2 265,2 253,14 301,4
289,2 277,3 265,1 253,16 -421,1 -445,1 -385,1 -421,1 -385,1 -361,1 -409,1 -385,1 -361,1 -349,1
-385,2 -361,1 -349,1 -325,1 -373,2 -361,1 -349,1 -337,1 -313,1 -361,2 -349,2 -337,1 -325,1
-301,1 -361,1 -349,2 -337,2 -325,1 -313,1 -289,1 -349,2 -337,2 -325,1 -313,2 -301,1 -277,1
-397,1 -337,2 -325,2 -313,1 433,1 409,1 385,1 373,1 -397,1 -373,1 -325,1 433,1 421,1 397,1 385,1
373,2 361,1 349,1 433,1 421,1 409,1 397,1 385,1 373,2 361,1 349,1 337,2 325,1 397,1 385,2 373,2
361,1 349,2 337,2 325,1 313,2 385,1 373,2 361,2 349,1 337,2 325,2 313,2 301,1 289,1 373,1 361,2
349,2 337,2 325,2 313,2 301,1 289,2 277,1 373,1 361,3 349,2 337,2 325,3 313,2 301,2 289,1 349,3
337,3 325,3 313,2 301,2 289,2 277,2 337,3 325,3 313,3 301,3 289,2 277,2 265,2 337,1 325,4 313,3
301,2 289,3 277,2 265,2 253,2 325,3 313,3 301,3 289,3 277,2 265,2 253,4 325,2 313,3 301,3 289,3
277,2 265,2 253,6 313,4 301,3 289,3 277,2 265,2 253,8 313,3 301,3 289,3 277,2 265,2 253,10 313,2
301,4 289,2 277,2 265,3 253,11 313,2 301,3 289,3 277,2 265,2 253,13 313,1 301,4 289,2 277,2
265,2 253,15 -433,1 -457,1 -385,1 -433,1 -397,1 -361,1 -421,1 -397,1 -373,1 -349,1 -397,1 -385,1
-373,1 -361,1 -337,1 -385,1 -373,1 -361,2 -337,1 -325,1 -373,1 -361,2 -349,1 -337,1 -325,1
-313,1 -361,2 -349,2 -337,1 -325,1 -313,1 -301,1 -349,3 -337,2 -325,1 -313,1 -301,1 -289,1
-397,1 -349,1 -337,2 -325,2 445,1 409,1 397,1 385,1 -397,1 -373,1 -337,1 445,1 421,1 409,1 397,1
385,1 373,1 361,1 349,1 433,1 421,1 409,1 397,1 385,2 373,1 361,2 349,1 337,2 397,2 385,2 373,1
361,2 349,2 337,1 325,2 313,1 385,2 373,2 361,1 349,2 337,2 325,2 313,1 301,2 373,2 361,2 349,2
337,2 325,2 313,1 301,2 289,2 373,2 361,3 349,2 337,2 325,3 313,2 301,2 361,1 349,3 337,3 325,3
313,2 301,3 289,1 277,1 349,1 337,3 325,3 313,3 301,3 289,2 277,2 265,1 337,3 325,3 313,3 301,2
289,3 277,2 265,1 253,2 337,1 325,3 313,3 301,3 289,2 277,3 265,1 253,4 325,3 313,3 301,3 289,2
277,3 265,2 253,5 325,2 313,3 301,3 289,3 277,2 265,2 253,7 325,1 313,3 301,3 289,3 277,2 265,2
253,9 313,4 301,3 289,2 277,2 265,2 253,11 313,3 301,3 289,3 277,2 265,2 253,12 313,2 301,4
289,2 277,2 265,2 253,14 -445,1 -457,1 -397,1 -445,1 -397,1 -373,1 -433,1 -397,1 -373,1 -361,1
-397,2 -373,1 -361,1 -337,1 -385,2 -373,1 -361,1 -349,1 -325,1 -373,2 -361,2 -349,1 -337,1
-313,1 -373,1 -361,2 -349,2 -337,1 -325,1 -301,1 -361,2 -349,2 -337,1 -325,2 -313,1 -289,1
-409,1 -349,2 -337,2 -325,1 445,1 421,1 409,1 385,1 -409,1 -385,1 -337,1 445,1 433,1 409,1 397,1
385,1 373,2 361,1 433,2 421,1 409,1 397,1 385,2 373,1 361,1 349,2 337,1 409,1 397,2 385,1 373,2
361,2 349,1 337,2 325,2 385,2 373,2 361,2 349,2 337,2 325,2 313,1 301,1 373,3 361,2 349,2 337,2
325,1 313,2 301,2 289,1 373,3 361,3 349,2 337,2 325,2 313,3 301,1 361,3 349,3 337,2 325,3 313,2
301,2 289,2 349,2 337,4 325,3 313,2 301,3 289,2 277,2 337,4 325,3 313,3 301,2 289,3 277,2 265,1
253,1 337,2 325,4 313,3 301,2 289,3 277,2 265,1 253,3 325,4 313,3 301,3 289,2 277,3 265,1 253,5
325,3 313,3 301,3 289,3 277,2 265,2 253,6 325,2 313,3 301,3 289,3 277,2 265,2 253,8 325,1 313,4
301,3 289,2 277,2 265,2 253,10 313,4 301,3 289,2 277,2 265,3 253,11 313,4 301,2 289,3 277,2
265,2 253,13 -457,1 -469,1 -397,1 -445,1 -409,1 -373,1 -433,1 -409,1 -385,1 -361,1 -409,1 -397,1
-385,1 -373,1 -349,1 -397,1 -385,1 -373,2 -349,1 -337,1 -385,1 -373,2 -361,1 -349,1 -337,1
-325,1 -373,2 -361,2 -349,1 -337,1 -325,1 -313,1 -361,2 -349,3 -337,1 -325,1 -313,1 -301,1
-409,1 -361,1 -349,2 -337,1 -325,1 457,1 421,1 409,1 397,1 -409,1 -385,1 -349,1 457,1 433,1
421,1 409,1 397,1 385,1 373,1 361,1 445,1 433,1 421,1 409,1 397,2 385,1 373,2 361,1 349,2 409,2
397,1 385,2 373,2 361,2 349,1 337,2 325,1 397,1 385,2 373,2 361,2 349,2 337,2 325,1 313,2 385,1
373,2 361,2 349,2 337,2 325,2 313,2 301,2 385,2 373,2 361,3 349,2 337,2 325,2 313,3 361,4 349,3
337,2 325,3 313,2 301,2 289,1 349,4 337,3 325,3 313,2 301,3 289,2 277,1 349,2 337,3 325,3 313,3
301,3 289,2 277,1 265,2 337,4 325,3 313,3 301,2 289,3 277,1 265,2 253,2 337,2 325,3 313,3 301,3
289,3 277,1 265,2 253,4 337,1 325,3 313,3 301,3 289,2 277,3 265,1 253,6 325,3 313,4 301,2 289,3
277,2 265,2 253,7 325,3 313,3 301,3 289,2 277,2 265,2 253,9 325,2 313,3 301,3 289,2 277,3 265,1
253,11 325,1 313,4 301,2 289,3 277,2 265,2 253,12 -469,2 -409,1 -457,1 -409,1 -385,1 -445,1
-409,1 -385,1 -373,1 -421,1 -409,1 -385,1 -373,1 -349,1 -397,2 -385,1 -373,1 -361,1 -337,1
-385,2 -373,2 -361,1 -349,1 -325,1 -385,1 -373,2 -361,1 -349,1 -337,2 -313,1 -373,1 -361,3
-349,1 -337,1 -325,2 -301,1 -421,1 -361,1 -349,3 -337,1 457,1 433,1 421,1 397,1 -421,1 -397,1
-349,1 457,1 433,1 421,1 409,1 397,1 385,2 373,1 445,1 433,1 421,2 409,1 397,1 385,2 373,1 361,2
349,1 421,1 409,2 397,1 385,2 373,2 361,1 349,2 337,2 397,2 385,2 373,2 361,2 349,2 337,1 325,2
313,1 385,2 373,2 361,2 349,2 337,2 325,2 313,2 301,1 385,3 373,2 361,3 349,2 337,2 325,3 313,1
373,2 361,3 349,3 337,2 325,3 313,2 301,2 361,2 349,3 337,3 325,3 313,2 301,3 289,2 349,3 337,3
325,3 313,3 301,3 289,1 277,2 265,1 349,1 337,4 325,3 313,3 301,2 289,2 277,2 265,2 253,1 337,3
325,4 313,3 301,2 289,2 277,2 265,2 253,3 337,2 325,4 313,2 301,3 289,3 277,1 265,2 253,5 337,1
325,4 313,3 301,2 289,3 277,2 265,1 253,7 325,4 313,3 301,3 289,2 277,2 265,2 253,8 325,3 313,3
301,3 289,2 277,2 265,2 253,10 325,2 313,4 301,2 289,3 277,2 265,2 253,11 -481,1 -469,1 -421,1
-457,1 -421,1 -385,1 -445,1 -421,1 -397,1 -373,1 -421,1 -409,1 -397,1 -385,1 -361,1 -409,1
-397,1 -385,1 -373,1 -361,1 -349,1 -397,1 -385,2 -373,1 -361,1 -349,1 -337,1 -385,1 -373,3
-361,1 -349,1 -337,1 -325,1 -373,2 -361,2 -349,2 -337,1 -325,1 -313,1 -421,1 -361,3 -349,1
-337,1 457,1 433,1 421,1 409,1 -421,1 -397,1 -349,1 457,1 445,1 433,1 421,1 409,1 397,1 385,1
373,1 445,2 433,1 421,1 409,2 397,1 385,1 373,2 361,1 349,1 421,2 409,1 397,2 385,2 373,1 361,2
349,2 337,1 409,1 397,2 385,2 373,2 361,2 349,1 337,2 325,2 385,3 373,2 361,2 349,2 337,2 325,2
313,2 397,1 385,3 373,2 361,3 349,2 337,2 325,2 313,1 373,3 361,3 349,3 337,2 325,3 313,2 301,1
361,3 349,3 337,3 325,3 313,3 301,2 289,1 349,4 337,4 325,2 313,3 301,2 289,2 277,2 349,3 337,3
325,3 313,3 301,2 289,2 277,2 265,2 349,1 337,4 325,3 313,3 301,2 289,2 277,2 265,2 253,2 337,3
325,4 313,3 301,2 289,2 277,2 265,2 253,4 337,2 325,4 313,3 301,2 289,3 277,1 265,2 253,6 337,1
325,4 313,3 301,2 289,3 277,2 265,1 253,8 325,4 313,3 301,3 289,2 277,2 265,2 253,9 325,4 313,3
301,2 289,2 277,3 265,1 253,11 325,3 313,3 301,3 289,2 277,2 265,2 253,12 -481,2 -421,1 -469,1
-421,1 -397,1 -457,1 -421,1 -397,1 -385,1 -433,1 -421,1 -397,1 -385,1 -361,1 -409,2 -397,1
-385,1 -373,1 -349,1 -397,2 -385,2 -373,1 -349,1 -337,1 -385,2 -373,2 -361,1 -349,1 -337,1
-325,1 -385,1 -373,2 -361,2 -349,1 -337,1 -325,1 -313,1 -433,1 -373,1 -361,2 -349,2 469,1 445,1
433,1 409,1 -433,1 -409,1 -361,1 469,1 445,1 433,1 421,1 409,1 397,2 385,1 457,1 445,1 433,1
421,2 409,1 397,2 385,1 373,2 361,1 421,2 409,2 397,2 385,1 373,2 361,2 349,1 337,1 409,2 397,2
385,2 373,1 361,2 349,2 337,2 325,1 397,2 385,2 373,2 361,2 349,2 337,2 325,2 313,1 397,2 385,3
373,2 361,3 349,2 337,2 325,2 385,1 373,3 361,3 349,3 337,2 325,3 313,2 361,4 349,4 337,2 325,3
313,3 301,1 289,1 361,2 349,4 337,3 325,2 313,3 301,2 289,2 277,1 349,4 337,3 325,3 313,3 301,2
289,2 277,2 265,1 349,2 337,4 325,3 313,3 301,2 289,2 277,2 265,1 253,2 349,1 337,4 325,3 313,3
301,2 289,2 277,2 265,2 253,3 337,4 325,3 313,3 301,2 289,2 277,2 265,2 253,5 337,3 325,3 313,3
301,2 289,3 277,2 265,1 253,7 337,2 325,3 313,3 301,3 289,2 277,2 265,2 253,8 337,1 325,4 313,3
301,2 289,2 277,2 265,2 253,10 325,4 313,3 301,3 289,2 277,2 265,2 253,11 -481,2 -433,1 -469,1
-433,1 -397,1 -457,1 -433,1 -409,1 -385,1 -433,1 -421,1 -409,1 -385,1 -373,1 -421,1 -409,1
-397,1 -385,1 -373,1 -361,1 -409,1 -397,1 -385,2 -373,1 -361,1 -337,1 -397,1 -385,2 -373,2
-361,1 -349,1 -325,1 -385,2 -373,2 -361,2 -349,1 -337,1 -325,1 -433,1 -373,2 -361,2 -349,1 469,1
445,1 433,1 421,1 -433,1 -409,1 -361,1 469,1 457,1 445,1 433,1 421,1 409,1 397,1 385,1 457,1
445,2 433,1 421,1 409,2 397,1 385,2 373,1 361,1 433,1 421,2 409,2 397,1 385,2 373,2 361,1 349,2
409,2 397,2 385,2 373,2 361,2 349,2 337,2 397,2 385,3 373,2 361,2 349,2 337,2 325,2 397,3 385,3
373,2 361,3 349,2 337,2 325,1 385,2 373,4 361,2 349,3 337,2 325,3 313,1 373,2 361,4 349,3 337,2
325,3 313,2 301,2 361,4 349,3 337,3 325,2 313,3 301,2 289,2 361,2 349,3 337,3 325,3 313,3 301,2
289,2 277,2 349,4 337,3 325,3 313,3 301,2 289,2 277,2 265,1 253,1 349,2 337,4 325,3 313,3 301,2
289,2 277,2 265,1 253,3 349,1 337,4 325,3 313,3 301,2 289,2 277,2 265,2 253,4 337,4 325,3 313,3
301,3 289,2 277,1 265,2 253,6 337,3 325,3 313,3 301,3 289,2 277,2 265,1 253,8 337,2 325,4 313,3
301,2 289,2 277,2 265,2 253,9 337,2 325,3 313,3 301,2 289,3 277,2 265,1 253,11 -481,2 -433,1
-469,1 -433,1 -409,1 -457,1 -433,1 -409,1 -397,1 -433,2 -409,1 -397,1 -373,1 -421,1 -409,2
-397,1 -385,1 -361,1 -409,2 -397,1 -385,1 -373,1 -361,1 -349,1 -397,2 -385,2 -373,1 -361,1
-349,1 -337,1 -397,1 -385,2 -373,2 -361,1 -349,1 -337,1 -325,1 -445,1 -385,1 -373,2 -361,2 469,1
457,1 433,1 421,1 -445,1 -421,1 -373,1 469,1 457,1 445,1 433,1 421,1 409,1 397,2 457,2 445,1
433,2 421,1 409,1 397,2 385,1 373,2 433,2 421,2 409,1 397,2 385,2 373,1 361,2 349,1 421,1 409,2
397,2 385,2 373,2 361,2 349,2 337,1 409,1 397,2 385,2 373,3 361,2 349,1 337,2 325,2 409,1 397,3
385,3 373,2 361,2 349,3 337,2 385,4 373,3 361,2 349,3 337,2 325,3 373,3 361,4 349,3 337,2 325,3
313,2 301,1 373,1 361,4 349,3 337,3 325,3 313,2 301,2 289,1 361,3 349,3 337,3 325,3 313,3 301,2
289,2 277,1 361,1 349,4 337,3 325,3 313,3 301,2 289,2 277,1 265,2 349,4 337,3 325,3 313,2 301,3
289,2 277,2 265,1 253,2 349,2 337,4 325,3 313,3 301,2 289,2 277,2 265,1 253,4 349,1 337,4 325,3
313,3 301,2 289,2 277,2 265,2 253,5 337,4 325,3 313,3 301,3 289,2 277,1 265,2 253,7 337,3 325,4
313,2 301,3 289,2 277,2 265,2 253,8 337,3 325,3 313,3 301,2 289,2 277,2 265,2 253,10 -481,2
-445,1 -469,1 -445,1 -409,1 -469,1 -433,1 -409,1 -397,1 -445,1 -433,1 -409,1 -397,1 -385,1
-433,1 -421,1 -409,1 -397,1 -385,1 -361,1 -409,2 -397,2 -385,1 -373,1 -349,1 -409,1 -397,2
-385,2 -373,1 -361,1 -337,1 -397,2 -385,2 -373,1 -361,2 -349,1 -325,1 -445,1 -385,2 -373,2
-361,1 481,1 457,1 445,1 433,1 -445,1 -421,1 -373,1 469,1 457,1 445,1 433,1 421,2 409,1 397,1
469,1 457,1 445,2 433,1 421,2 409,1 397,1 385,2 373,1 433,2 421,2 409,2 397,2 385,1 373,2 361,2
421,2 409,2 397,2 385,2 373,2 361,2 349,1 337,1 409,2 397,2 385,2 373,2 361,2 349,2 337,2 325,1
409,2 397,3 385,3 373,2 361,2 349,3 337,1 397,1 385,4 373,3 361,2 349,3 337,2 325,2 385,1 373,4
361,3 349,3 337,2 325,3 313,2 373,2 361,4 349,3 337,3 325,3 313,2 301,2 361,4 349,3 337,3 325,3
313,3 301,2 289,1 277,1 361,2 349,4 337,3 325,3 313,3 301,2 289,2 277,1 265,1 361,1 349,4 337,3
325,3 313,3 301,2 289,2 277,1 265,2 253,1 349,4 337,3 325,3 313,3 301,2 289,2 277,2 265,1 253,3
349,3 337,3 325,3 313,3 301,2 289,2 277,2 265,1 253,5 349,2 337,3 325,3 313,3 301,2 289,2 277,2
265,2 253,6 349,1 337,3 325,4 313,2 301,3 289,2 277,2 265,1 253,8 337,4 325,3 313,3 301,2 289,2
277,2 265,2 253,9 -481,2 -445,1 -481,1 -445,1 -421,1 -469,1 -445,1 -421,1 -397,1 -445,1 -433,1
-421,1 -409,1 -385,1 -433,1 -421,1 -409,1 -397,1 -385,1 -373,1 -421,1 -409,2 -397,1 -385,1
-373,1 -361,1 -409,2 -397,2 -385,1 -373,1 -361,1 -349,1 -397,2 -385,2 -373,2 -361,1 -349,1
-337,1 -445,1 -385,3 -373,1 -361,1 481,1 457,1 445,1 433,1 -445,1 -421,1 -373,1 481,1 457,2
445,1 433,1 421,1 409,1 397,1 469,1 457,2 445,1 433,2 421,1 409,2 397,1 385,2 445,1 433,2 421,2
409,2 397,1 385,2 373,2 361,1 421,2 409,2 397,2 385,2 373,2 361,2 349,2 409,2 397,3 385,2 373,2
361,2 349,2 337,2 409,3 397,3 385,2 373,3 361,2 349,2 337,1 397,2 385,4 373,3 361,2 349,2 337,3
325,1 385,2 373,4 361,3 349,3 337,3 325,2 313,1 373,4 361,3 349,3 337,3 325,3 313,2 301,1 373,2
361,3 349,3 337,3 325,3 313,3 301,1 289,2 361,4 349,3 337,3 325,3 313,3 301,1 289,2 277,2 361,2
349,4 337,3 325,3 313,2 301,3 289,1 277,2 265,2 361,1 349,4 337,3 325,3 313,3 301,2 289,2 277,1
265,2 253,2 349,4 337,3 325,3 313,3 301,2 289,2 277,2 265,1 253,4 349,3 337,3 325,3 313,3 301,2
289,2 277,2 265,2 253,5 349,2 337,3 325,3 313,3 301,3 289,1 277,2 265,2 253,7 349,1 337,4 325,3
313,2 301,3 289,2 277,2 265,1 253,9 -481,2 -445,1 -481,1 -445,1 -421,1 -469,1 -445,1 -421,1
-409,1 -445,2 -421,1 -409,1 -385,1 -433,2 -421,1 -409,1 -397,1 -373,1 -421,2 -409,1 -397,1
-385,1 -373,1 -361,1 -409,2 -397,2 -385,1 -373,1 -361,1 -349,1 -409,1 -397,2 -385,2 -373,1
-361,1 -349,1 -337,1 -457,1 -397,1 -385,2 -373,2 481,1 457,1 445,1 433,1 -445,1 -433,1 -385,1
481,1 469,1 457,1 445,1 433,1 421,2 409,1 469,1 457,2 445,1 433,2 421,2 409,1 397,2 385,1 445,2
433,1 421,2 409,2 397,2 385,2 373,1 361,1 433,1 421,2 409,2 397,2 385,2 373,2 361,2 349,1 421,1
409,2 397,2 385,3 373,2 361,2 349,2 337,1 421,1 409,3 397,3 385,2 373,3 361,2 349,2 397,3 385,4
373,2 361,3 349,3 337,2 385,3 373,4 361,3 349,3 337,2 325,3 373,5 361,3 349,3 337,3 325,2 313,2
301,1 373,3 361,3 349,3 337,3 325,3 313,2 301,2 289,1 373,1 361,4 349,3 337,3 325,3 313,2 301,2
289,2 277,1 361,3 349,4 337,3 325,3 313,2 301,2 289,2 277,2 265,1 361,2 349,4 337,3 325,3 313,2
301,2 289,2 277,2 265,2 253,1 361,1 349,4 337,3 325,3 313,3 301,2 289,2 277,1 265,2 253,3 349,4
337,3 325,3 313,3 301,2 289,2 277,2 265,1 253,5 349,3 337,3 325,3 313,3 301,2 289,2 277,2 265,2
253,6 349,2 337,4 325,3 313,3 301,2 289,2 277,1 265,2 253,8 -481,2 -445,1 -481,1 -445,1 -421,1
-469,1 -445,1 -433,1 -409,1 -457,1 -445,1 -421,1 -409,1 -397,1 -433,2 -421,1 -409,1 -397,1
-373,1 -421,2 -409,2 -397,1 -385,1 -361,1 -421,1 -409,2 -397,2 -385,1 -373,1 -349,1 -409,2
-397,2 -385,1 -373,2 -361,1 -349,1 -457,1 -397,2 -385,2 -373,1 481,1 469,1 457,1 445,1 -457,1
-433,1 -385,1 481,1 469,1 457,1 445,1 433,2 421,1 409,1 469,2 457,1 445,2 433,1 421,2 409,2
397,1 385,1 445,2 433,2 421,2 409,2 397,1 385,2 373,2 433,1 421,3 409,2 397,2 385,2 373,2 361,1
349,1 421,1 409,3 397,2 385,2 373,2 361,2 349,3 421,2 409,3 397,3 385,2 373,2 361,3 349,1 409,1
397,3 385,4 373,2 361,3 349,2 337,2 385,4 373,4 361,3 349,2 337,3 325,2 385,2 373,4 361,3 349,3
337,3 325,2 313,2 373,4 361,3 349,3 337,4 325,2 313,2 301,2 373,2 361,4 349,3 337,3 325,3 313,2
301,2 289,2 361,4 349,4 337,3 325,3 313,2 301,2 289,2 277,1 265,1 361,3 349,4 337,3 325,3 313,2
301,2 289,2 277,2 265,1 253,1 361,2 349,4 337,3 325,3 313,2 301,2 289,2 277,2 265,2 253,2 361,1
349,4 337,3 325,3 313,3 301,2 289,2 277,1 265,2 253,4 349,4 337,3 325,3 313,3 301,2 289,2 277,2
265,1 253,6 349,3 337,4 325,3 313,2 301,2 289,2 277,2 265,2 253,7 -481,2 -457,1 -481,1 -457,1
-433,1 -469,1 -445,1 -433,1 -409,1 -457,1 -445,1 -433,1 -409,1 -397,1 -445,1 -433,1 -421,1
-409,1 -397,1 -385,1 -433,1 -421,2 -409,1 -397,1 -385,1 -373,1 -421,1 -409,2 -397,2 -385,1
-373,1 -361,1 -409,2 -397,2 -385,2 -373,1 -361,1 -349,1 -457,1 -397,2 -385,2 -373,1 481,1 469,1
457,1 445,1 -457,1 -433,1 -385,1 481,1 469,1 457,1 445,2 433,1 421,1 409,1 469,2 457,2 445,1
433,2 421,1 409,2 397,2 445,3 433,2 421,1 409,2 397,2 385,2 373,1 433,2 421,2 409,2 397,2 385,2
373,2 361,2 421,2 409,2 397,3 385,2 373,2 361,2 349,2 421,3 409,3 397,2 385,3 373,2 361,2 349,1
409,2 397,3 385,3 373,3 361,3 349,2 337,1 397,2 385,4 373,3 361,3 349,3 337,2 325,1 385,3 373,4
361,3 349,3 337,3 325,2 313,1 385,1 373,4 361,3 349,3 337,3 325,3 313,2 301,1 373,3 361,4 349,3
337,3 325,3 313,2 301,2 289,1 373,2 361,3 349,4 337,3 325,3 313,2 301,2 289,1 277,2 361,4 349,4
337,3 325,3 313,2 301,2 289,2 277,1 265,2 361,3 349,4 337,3 325,3 313,2 301,2 289,2 277,2 265,1
253,2 361,2 349,4 337,3 325,3 313,2 301,2 289,2 277,2 265,2 253,3 361,1 349,4 337,3 325,3 313,3
301,2 289,2 277,1 265,2 253,5 349,4 337,4 325,2 313,3 301,2 289,2 277,2 265,1 253,7 349,4 337,3
325,3 313,2 301,2 289,2 277,2 265,2 253,8 -481,2 -457,1 -481,1 -457,1 -433,1 -469,1 -457,1
-433,1 -421,1 -457,1 -445,1 -433,1 -421,1 -397,1 -445,1 -433,2 -421,1 -397,1 -385,1 -433,2
-421,1 -409,1 -397,1 -385,1 -373,1 -421,2 -409,2 -397,1 -385,1 -373,1 -361,1 -421,1 -409,2
-397,2 -385,1 -373,1 -361,1 -349,1 -457,1 -409,1 -397,2 -385,2 481,1 469,1 457,1 445,1 -457,1
-433,1 -397,1 481,1 469,1 457,2 445,1 433,1 421,2 469,2 457,2 445,2 433,1 421,2 409,1 397,2
457,1 445,2 433,2 421,2 409,2 397,2 385,1 373,1 433,3 421,2 409,2 397,2 385,2 373,2 361,1 421,3
409,2 397,2 385,3 373,2 361,2 349,1 421,4 409,3 397,2 385,2 373,3 361,2 409,3 397,3 385,3 373,3
361,3 349,2 397,3 385,3 373,4 361,2 349,3 337,3 385,4 373,4 361,3 349,3 337,2 325,3 385,2 373,4
361,3 349,3 337,3 325,2 313,2 301,1 373,4 361,4 349,3 337,3 325,2 313,2 301,2 289,1 373,3 361,3
349,4 337,2 325,3 313,2 301,2 289,2 277,1 373,1 361,4 349,3 337,3 325,3 313,3 301,2 289,1 277,2
265,1 361,4 349,3 337,4 325,2 313,3 301,2 289,2 277,1 265,2 253,1 361,3 349,4 337,3 325,3 313,2
301,2 289,2 277,2 265,1 253,3 361,2 349,4 337,3 325,3 313,2 301,2 289,2 277,2 265,2 253,4 361,2
349,3 337,3 325,3 313,3 301,2 289,2 277,1 265,2 253,6 -481,2 -457,1 -481,1 -457,1 -433,1 -481,1
-457,1 -433,1 -421,1 -457,2 -433,1 -421,1 -409,1 -445,2 -433,1 -421,1 -409,1 -385,1 -433,2
-421,2 -409,1 -397,1 -373,1 -421,3 -409,1 -397,1 -385,2 -361,1 -421,1 -409,2 -397,2 -385,1
-373,2 -361,1 -457,1 -409,1 -397,2 -385,2 481,1 469,1 457,1 445,1 -457,1 -445,1 -397,1 481,1
469,1 457,2 445,1 433,2 421,1 469,2 457,2 445,2 433,2 421,1 409,2 397,1 457,1 445,2 433,2 421,2
409,2 397,2 385,2 433,3 421,2 409,2 397,3 385,2 373,1 361,1 421,3 409,3 397,2 385,2 373,2 361,2
349,1 433,1 421,3 409,3 397,3 385,2 373,3 361,1 409,4 397,3 385,3 373,3 361,2 349,2 397,4 385,3
373,3 361,3 349,3 337,2 397,1 385,4 373,4 361,3 349,3 337,2 325,2 385,3 373,4 361,3 349,3 337,3
325,2 313,2 385,1 373,4 361,4 349,3 337,3 325,2 313,2 301,2 373,4 361,3 349,3 337,4 325,2 313,2
301,2 289,2 373,2 361,4 349,3 337,4 325,2 313,2 301,2 289,2 277,2 373,1 361,4 349,3 337,3 325,3
313,2 301,2 289,2 277,2 265,1 253,1 361,4 349,3 337,4 325,2 313,3 301,2 289,2 277,1 265,2 253,2
361,3 349,4 337,3 325,3 313,2 301,2 289,2 277,2 265,1 253,4 361,2 349,4 337,3 325,3 313,2 301,2
289,2 277,2 265,2 253,5 -481,2 -457,1 -481,1 -457,1 -433,1 -481,1 -457,1 -433,1 -421,1 -457,2
-433,1 -421,1 -409,1 -445,2 -433,1 -421,1 -409,1 -397,1 -433,2 -421,2 -409,1 -397,1 -385,1
-433,1 -421,2 -409,2 -397,1 -385,1 -373,1 -421,2 -409,2 -397,2 -385,1 -373,1 -361,1 -457,1
-409,2 -397,2 -385,1 481,1 469,1 457,2 -457,1 -445,1 -397,1 481,1 469,2 457,1 445,2 433,1 421,1
469,3 457,2 445,1 433,2 421,2 409,1 397,1 457,2 445,2 433,2 421,2 409,2 397,2 385,1 445,1 433,3
421,2 409,2 397,2 385,2 373,2 433,1 421,3 409,2 397,3 385,2 373,2 361,2 433,2 421,3 409,3 397,2
385,3 373,2 361,1 421,1 409,4 397,3 385,3 373,2 361,3 349,1 397,5 385,3 373,3 361,3 349,3 337,1
397,2 385,4 373,3 361,3 349,3 337,3 325,1 385,4 373,4 361,3 349,3 337,3 325,2 313,1 385,2 373,4
361,3 349,3 337,3 325,3 313,2 301,1 373,5 361,3 349,3 337,3 325,3 313,2 301,2 289,1 373,3 361,4
349,3 337,3 325,3 313,2 301,2 289,2 277,1 373,2 361,4 349,3 337,3 325,3 313,2 301,2 289,2 277,2
265,1 373,1 361,4 349,3 337,3 325,3 313,2 301,2 289,2 277,2 265,1 253,2 361,4 349,3 337,4 325,2
313,3 301,2 289,1 277,2 265,2 253,3 -481,2 -457,1 -481,1 -457,1 -445,1 -481,1 -457,1 -445,1
-421,1 -457,2 -445,1 -421,1 -409,1 -457,1 -445,1 -433,1 -421,1 -409,1 -397,1 -445,1 -433,2
-421,1 -409,1 -397,1 -385,1 -433,1 -421,2 -409,2 -397,1 -385,1 -373,1 -421,2 -409,2 -397,2
-385,1 -373,1 -361,1 -469,1 -409,2 -397,2 -385,1 481,1 469,1 457,2 -469,1 -445,1 -397,1 481,1
469,2 457,1 445,2 433,1 421,1 481,1 469,2 457,2 445,2 433,1 421,2 409,2 457,2 445,2 433,2 421,2
409,2 397,2 385,1 445,2 433,2 421,2 409,3 397,2 385,2 373,1 433,2 421,2 409,3 397,2 385,2 373,2
361,2 433,3 421,3 409,3 397,2 385,2 373,3 421,2 409,4 397,3 385,2 373,3 361,3 409,2 397,4 385,3
373,3 361,3 349,3 397,3 385,4 373,3 361,4 349,2 337,3 397,1 385,4 373,4 361,3 349,3 337,2 325,2
313,1 385,3 373,4 361,3 349,4 337,2 325,2 313,2 301,1 385,2 373,4 361,3 349,3 337,3 325,2 313,2
301,2 289,1 373,4 361,4 349,3 337,3 325,2 313,3 301,2 289,1 277,1 373,3 361,4 349,3 337,3 325,3
313,2 301,2 289,1 277,2 265,1 373,2 361,4 349,3 337,3 325,3 313,2 301,2 289,2 277,1 265,2 253,1
-481,2 -469,1 -481,1 -457,1 -445,1 -481,1 -457,1 -445,1 -433,1 -469,1 -457,1 -445,1 -433,1
-409,1 -457,1 -445,2 -421,1 -409,1 -397,1 -445,1 -433,2 -421,1 -409,1 -397,1 -385,1 -433,2
-421,2 -409,1 -397,1 -385,1 -373,1 -421,3 -409,2 -397,1 -385,1 -373,1 -361,1 -469,1 -421,1
-409,2 -397,2 481,1 469,2 457,1 -469,1 -445,1 -409,1 481,1 469,2 457,2 445,1 433,2 481,1 469,2
457,2 445,2 433,2 421,2 409,1 457,2 445,3 433,2 421,2 409,2 397,2 445,2 433,3 421,2 409,2 397,2
385,2 373,1 433,2 421,3 409,2 397,3 385,2 373,2 361,1 433,3 421,3 409,3 397,3 385,2 373,2 421,3
409,3 397,3 385,3 373,3 361,2 409,3 397,4 385,3 373,3 361,3 349,2 397,4 385,4 373,3 361,3 349,3
337,2 397,2 385,4 373,3 361,3 349,4 337,2 325,2 385,4 373,4 361,3 349,3 337,3 325,2 313,2 385,3
373,3 361,4 349,3 337,3 325,2 313,2 301,2 385,1 373,4 361,4 349,3 337,3 325,2 313,2 301,2 289,2
373,4 361,4 349,3 337,3 325,2 313,2 301,2 289,2 277,2 373,3 361,4 349,3 337,3 325,2 313,3 301,2
289,1 277,2 265,2 -481,2 -469,1 -481,1 -469,1 -445,1 -481,1 -457,1 -445,1 -433,1 -469,1 -457,1
-445,1 -433,1 -409,1 -457,1 -445,2 -433,1 -421,1 -397,1 -445,2 -433,1 -421,1 -409,2 -385,1
-433,2 -421,2 -409,1 -397,2 -373,1 -433,1 -421,2 -409,2 -397,2 -385,1 -373,1 -469,1 -421,1
-409,2 -397,2 481,1 469,2 457,1 -469,1 -445,1 -409,1 481,1 469,2 457,2 445,1 433,2 481,1 469,2
457,2 445,2 433,2 421,2 409,1 457,3 445,2 433,2 421,2 409,2 397,2 445,2 433,3 421,2 409,3 397,2
385,2 433,3 421,2 409,3 397,2 385,2 373,3 433,4 421,3 409,3 397,2 385,3 373,1 421,4 409,3 397,3
385,3 373,2 361,2 409,4 397,3 385,4 373,3 361,2 349,2 397,5 385,4 373,3 361,3 349,3 337,1 397,3
385,4 373,3 361,3 349,3 337,3 325,1 385,5 373,4 361,3 349,3 337,3 325,2 313,1 385,3 373,4 361,4
349,3 337,2 325,3 313,2 301,1 385,2 373,4 361,3 349,4 337,2 325,3 313,2 301,2 289,1 385,1 373,4
361,3 349,3 337,4 325,2 313,2 301,2 289,2 277,1 -481,2 -469,1 -481,1 -469,1 -445,1 -481,1 -457,1
-445,1 -433,1 -469,1 -457,1 -445,1 -433,1 -421,1 -457,1 -445,2 -433,1 -421,1 -409,1 -445,2
-433,2 -421,1 -409,1 -397,1 -433,3 -421,1 -409,2 -397,1 -385,1 -433,1 -421,3 -409,1 -397,2
-385,1 -373,1 -469,1 -421,2 -409,2 -397,1 481,1 469,2 457,1 -469,1 -445,1 -409,1 481,2 469,1
457,2 445,2 433,1 481,1 469,3 457,2 445,2 433,2 421,1 409,1 457,3 445,2 433,3 421,2 409,2 397,1
445,3 433,2 421,3 409,2 397,2 385,2 433,3 421,3 409,2 397,3 385,2 373,2 445,1 433,4 421,3 409,2
397,3 385,2 373,1 421,4 409,4 397,3 385,2 373,3 361,1 409,4 397,4 385,3 373,3 361,3 349,1 409,2
397,4 385,3 373,3 361,4 349,2 337,1 397,4 385,4 373,3 361,3 349,3 337,2 325,1 397,2 385,4 373,3
361,4 349,3 337,2 325,2 313,1 385,4 373,4 361,3 349,4 337,2 325,2 313,2 301,1 385,3 373,4 361,3
349,4 337,2 325,2 313,2 301,2 289,1 -481,2 -469,1 -481,1 -469,1 -445,1 -481,1 -469,1 -445,1
-433,1 -469,1 -457,1 -445,1 -433,1 -421,1 -457,2 -445,1 -433,1 -421,1 -409,1 -445,2 -433,2
-421,1 -409,1 -397,1 -445,1 -433,2 -421,2 -409,1 -397,1 -385,1 -433,2 -421,2 -409,2 -397,1
-385,1 -373,1 -469,1 -421,2 -409,2 -397,1 481,2 469,1 457,1 -469,1 -457,1 -409,1 481,2 469,2
457,1 445,2 433,1 481,1 469,3 457,2 445,2 433,2 421,2 457,3 445,3 433,2 421,2 409,2 397,1 445,3
433,3 421,2 409,2 397,3 385,1 445,1 433,3 421,2 409,3 397,2 385,2 373,2 445,2 433,3 421,3 409,3
397,2 385,3 433,1 421,4 409,3 397,3 385,3 373,3 409,5 397,4 385,3 373,3 361,3 409,3 397,4 385,3
373,3 361,3 349,3 397,5 385,3 373,4 361,3 349,3 337,2 397,3 385,4 373,3 361,4 349,2 337,3 325,2
397,1 385,4 373,4 361,3 349,3 337,3 325,2 313,2 385,4 373,4 361,3 349,3 337,3 325,2 313,2 301,2
-481,2 -469,1 -481,1 -469,1 -445,1 -481,1 -469,1 -445,1 -433,1 -469,1 -457,1 -445,1 -433,1
-421,1 -457,2 -445,1 -433,1 -421,1 -409,1 -445,2 -433,2 -421,1 -409,1 -397,1 -445,1 -433,2
-421,2 -409,1 -397,1 -385,1 -433,2 -421,2 -409,2 -397,1 -385,1 -373,1 -469,1 -421,2 -409,3 481,2
469,1 457,1 -469,1 -457,1 -409,1 481,2 469,2 457,2 445,1 433,1 481,1 469,3 457,2 445,2 433,2
421,2 469,1 457,3 445,2 433,2 421,2 409,2 397,1 457,1 445,3 433,2 421,3 409,2 397,2 385,1 445,1
433,3 421,3 409,2 397,3 385,2 373,1 445,2 433,4 421,3 409,2 397,3 385,2 433,2 421,4 409,3 397,3
385,3 373,2 421,2 409,4 397,4 385,3 373,3 361,2 409,3 397,4 385,4 373,3 361,3 349,2 409,1 397,4
385,4 373,3 361,4 349,2 337,2 397,4 385,3 373,4 361,3 349,3 337,2 325,2 397,2 385,4 373,4 361,3
349,3 337,2 325,3 313,1 -481,2 -469,1 -481,1 -469,1 -457,1 -481,1 -469,1 -457,1 -433,1 -469,2
-445,1 -433,1 -421,1 -457,2 -445,1 -433,1 -421,1 -409,1 -457,1 -445,2 -433,1 -421,1 -409,1
-397,1 -445,1 -433,3 -421,1 -409,1 -397,1 -385,1 -433,3 -421,2 -409,1 -397,2 -385,1 -469,1
-421,3 -409,2 481,2 469,1 457,1 -469,1 -457,1 -421,1 481,2 469,2 457,2 445,2 481,2 469,2 457,2
445,3 433,2 421,1 469,1 457,3 445,2 433,3 421,2 409,2 457,1 445,3 433,3 421,2 409,2 397,2 385,1
445,2 433,3 421,2 409,3 397,2 385,3 445,3 433,3 421,3 409,3 397,3 385,1 433,2 421,4 409,3 397,3
385,3 373,2 421,3 409,4 397,3 385,3 373,3 361,2 409,4 397,4 385,3 373,4 361,3 349,1 409,2 397,4
385,4 373,3 361,3 349,3 337,1 397,4 385,4 373,4 361,3 349,3 337,2 325,1 397,3 385,4 373,3 361,4
349,3 337,2 325,2 313,1 -481,2 -469,1 -481,1 -469,1 -457,1 -481,1 -469,1 -457,1 -445,1 -469,2
-457,1 -445,1 -421,1 -457,2 -445,1 -433,2 -409,1 -457,1 -445,2 -433,1 -421,2 -397,1 -445,2
-433,2 -421,1 -409,2 -397,1 -433,3 -421,2 -409,2 -397,1 -385,1 -469,1 -433,1 -421,2 -409,2 481,2
469,2 -469,1 -457,1 -421,1 481,2 469,2 457,2 445,2 481,2 469,2 457,3 445,2 433,2 421,1 469,1
457,3 445,3 433,2 421,2 409,2 457,1 445,3 433,3 421,3 409,2 397,2 445,2 433,3 421,3 409,2 397,3
385,2 445,3 433,4 421,3 409,2 397,3 385,1 433,3 421,4 409,3 397,3 385,3 373,1 421,3 409,4 397,4
385,3 373,3 361,1 409,5 397,4 385,3 373,3 361,3 349,1 409,3 397,4 385,3 373,4 361,3 349,2 337,1
397,5 385,4 373,3 361,4 349,2 337,3 -481,2 -469,1 -481,1 -469,1 -457,1 -481,1 -469,1 -457,1
-445,1 -469,2 -457,1 -445,1 -433,1 -457,2 -445,2 -433,1 -421,1 -457,1 -445,2 -433,2 -421,1
-409,1 -445,2 -433,2 -421,2 -409,1 -397,1 -445,1 -433,2 -421,2 -409,2 -397,1 -385,1 -469,1
-433,1 -421,3 -409,1 481,2 469,2 -469,1 -457,1 -421,1 481,2 469,2 457,2 445,2 481,2 469,3 457,2
445,2 433,2 421,1 469,2 457,2 445,3 433,2 421,3 409,1 457,2 445,3 433,2 421,3 409,2 397,2 445,3
433,3 421,2 409,3 397,2 385,2 445,4 433,3 421,3 409,3 397,3 433,4 421,3 409,4 397,3 385,2 373,1
421,4 409,4 397,3 385,4 373,2 361,1 421,1 409,5 397,3 385,4 373,3 361,3 409,3 397,5 385,3 373,4
361,2 349,3 409,1 397,5 385,4 373,3 361,3 349,3 337,2 -481,2 -469,1 -481,1 -469,1 -457,1 -481,1
-469,1 -457,1 -445,1 -469,2 -457,1 -445,1 -433,1 -469,1 -457,2 -445,1 -433,1 -421,1 -457,1
-445,3 -433,1 -421,1 -409,1 -445,3 -433,2 -421,1 -409,1 -397,1 -445,1 -433,3 -421,2 -409,1
-397,1 -385,1 -469,1 -433,2 -421,2 -409,1 481,2 469,2 -469,1 -457,1 -421,1 481,2 469,2 457,2
445,2 481,2 469,3 457,2 445,2 433,3 469,2 457,3 445,2 433,3 421,2 409,1 457,2 445,3 433,3 421,2
409,3 397,1 445,3 433,3 421,3 409,2 397,2 385,2 445,4 433,4 421,3 409,2 397,3 433,4 421,4 409,3
397,3 385,3 421,5 409,4 397,3 385,3 373,3 421,2 409,4 397,4 385,4 373,3 361,2 409,4 397,4 385,4
373,3 361,3 349,2 -481,2 -469,1 -481,1 -469,1 -457,1 -481,1 -469,1 -457,1 -445,1 -469,2 -457,1
-445,1 -433,1 -469,1 -457,2 -445,1 -433,1 -421,1 -457,2 -445,2 -433,1 -421,1 -409,1 -445,3
-433,2 -421,1 -409,1 -397,1 -445,1 -433,3 -421,2 -409,1 -397,1 -385,1 -469,1 -433,2 -421,2
-409,1 481,2 469,2 -469,1 -457,1 -421,1 481,2 469,3 457,2 445,1 481,2 469,3 457,2 445,3 433,2
469,2 457,3 445,3 433,2 421,2 409,1 457,2 445,4 433,2 421,3 409,2 397,1 445,3 433,3 421,3 409,3
397,2 385,1 445,5 433,3 421,3 409,3 397,2 433,5 421,4 409,3 397,3 385,2 421,5 409,4 397,4 385,3
373,2 421,3 409,4 397,4 385,3 373,3 361,2 409,5 397,4 385,3 373,4 361,3 349,1 -481,2 -469,1
-481,1 -469,1 -457,1 -481,1 -469,1 -457,1 -445,1 -469,2 -457,1 -445,1 -433,1 -469,1 -457,2
-445,1 -433,1 -421,1 -457,2 -445,2 -433,1 -421,1 -409,1 -445,3 -433,2 -421,1 -409,1 -397,1
-445,2 -433,2 -421,2 -409,1 -397,2 -469,1 -433,2 -421,3 481,2 469,2 -469,1 -457,1 -421,1 481,2
469,3 457,2 445,1 481,2 469,3 457,3 445,2 433,2 469,2 457,3 445,3 433,2 421,3 457,3 445,3 433,3
421,2 409,2 397,1 445,4 433,3 421,2 409,3 397,3 457,1 445,4 433,4 421,3 409,2 397,2 445,1 433,4
421,4 409,3 397,3 385,2 433,1 421,5 409,4 397,3 385,3 373,2 421,3 409,5 397,3 385,4 373,3 361,1
-1,44 1,1 -1,7 1,3 -1,6 1,5 -1,5 1,7 -1,4 1,9 -1,3 1,11 -1,2 1,13 -1,1 1,440 -1,1 1,11 -1,1 1,10
-1,1 1,10 -1,1 1,8 -1,1 1,7 -1,1 1,7 -1,1 1,6 -1,1 1,6 -1,1 1,5 -1,1 1,4 -1,1 1,4 -1,1 1,24
-209,54 113,1 -209,8 113,1 161,1 177,1 -209,7 129,1 161,1 193,1 209,2 -209,6 145,1 177,1 193,1
209,4 -209,5 161,1 193,1 209,7 -209,4 161,1 193,1 209,9 -209,4 209,12 -209,3 209,14 -209,2
209,16 -209,1 209,18 -209,1 209,262 225,1 209,21 241,1 209,19 273,1 209,18 289,1 209,17 -209,1
209,15 -209,1 209,14 -209,1 209,14 -209,1 225,1 209,12 -257,1 257,1 209,11 -321,1 289,1 209,10
-209,1 209,9 -209,1 209,9 -209,1 241,1 209,7 -241,1 257,1 209,6 -289,1 273,1 209,6 -337,1 289,1
209,5 -257,1 257,1 209,4 -289,1 273,1 209,4 -337,1 289,1 209,4 289,1 209,3 289,1 209,3 305,1
209,3 289,1 209,2 289,1 209,2 289,1 209,2 289,1 209,2 305,1 209,2 289,1 209,1 273,1 209,1 257,1
209,1 241,1 209,1 -209,65 145,1 -209,9 161,1 193,1 209,1 -209,8 161,1 193,1 209,3 -209,7 177,1
209,6 -209,6 193,1 209,8 -209,5 193,1 209,10 -209,4 209,13 -209,3 209,15 -209,3 209,16 -209,2
209,18 -209,2 209,19 -209,1 209,21 -209,1 209,22 -209,1 209,23 257,1 209,24 241,1 209,25 257,1
209,26 257,1 209,27 273,1 209,25 273,1 209,24 289,1 209,22 289,1 225,1 209,19 -209,1 225,1
209,18 -209,1 241,1 209,17 -209,1 241,1 209,16 -209,1 257,1 209,15 -241,1 273,1 209,14 -273,1
289,1 209,13 -305,1 305,1 209,12 -337,1 321,1 209,11 -225,1 273,1 209,9 -241,1 273,1 209,9
-273,1 289,1 209,8 -289,1 305,1 209,8 -321,1 305,1 209,7 -337,1 321,1 209,7 -305,1 305,1 209,5
-321,1 305,1 209,5 -337,1 321,1 209,5 321,1 209,4 321,1 209,4 321,1 209,4 321,1 209,3 321,1
209,3 321,1 209,3 321,1 209,3 321,1 209,2 321,1 209,2 305,1 209,2 305,1 209,2 -209,76 161,1
193,1 -209,9 161,1 193,1 209,2 -209,8 177,1 209,5 -209,7 177,1 209,7 -209,6 193,1 209,9 -209,5
209,12 -209,5 209,13 -209,4 209,15 -209,3 209,17 -209,3 209,18 -209,2 209,20 -209,2 209,21
-209,1 257,1 209,22 -209,1 241,1 209,23 -209,1 241,1 209,24 -209,1 241,1 209,25 -209,1 241,1
209,26 -209,1 241,1 209,26 -209,1 257,1 209,24 -209,1 257,1 209,22 -209,1 257,1 209,21 -209,1
273,1 209,19 -209,1 273,1 209,18 -241,1 273,1 209,17 -257,1 289,1 209,16 -273,1 289,1 225,1
209,14 -289,1 305,1 225,1 209,13 -321,1 321,1 241,1 209,12 -337,1 321,1 241,1 209,11 -257,1
289,1 209,11 -273,1 305,1 225,1 209,9 -289,1 305,1 225,1 209,8 -305,1 321,1 225,1 209,8 -321,1
321,1 241,1 209,7 -337,1 321,1 241,1 209,7 -321,1 321,1 225,1 209,6 -321,1 321,1 241,1 209,5
-337,1 321,1 241,1 209,5 321,1 241,1 209,4 321,1 241,1 209,4 337,1 241,1 209,4 321,1 241,1 209,3
321,1 241,1 209,3 321,1 241,1 209,3 321,1 241,1 209,3 337,1 241,1 209,2 321,1 225,1 209,2 321,1
225,1 209,2 -209,3 -193,1 -209,2 -193,1 -209,38 -193,1 -209,9 -193,1 -209,10 -193,1 -209,10
129,1 -209,10 145,1 193,1 209,1 -209,10 209,4 -209,8 161,1 209,6 -209,8 209,8 -209,7 209,10
-209,6 209,12 -209,5 209,14 -209,4 209,16 -209,3 241,1 209,17 -209,3 209,19 -209,3 209,20 -209,2
241,1 209,21 -209,2 241,1 209,22 -209,2 225,1 209,23 -209,1 273,1 225,1 209,24 -209,1 273,1
225,1 209,25 -209,1 273,1 225,1 209,26 -209,1 273,1 225,1 209,24 -209,1 273,1 225,1 209,23
-225,1 289,1 241,1 209,21 -241,1 289,1 241,1 209,20 -241,1 289,1 241,1 209,19 -273,1 305,1 241,1
209,17 -289,1 305,1 257,1 209,16 -305,1 305,1 257,1 209,15 -305,1 321,1 257,1 209,14 -321,1
321,1 273,1 209,13 -353,1 337,1 273,1 209,13 -289,1 305,1 257,1 209,11 -289,1 321,1 257,1 209,10
-305,1 321,1 257,1 209,9 -321,1 321,1 257,1 209,9 -337,1 321,1 273,1 209,8 -337,1 337,1 273,1
209,8 -321,1 321,1 257,1 209,7 -337,1 337,1 257,1 209,6 -353,1 337,1 273,1 209,6 337,1 273,1
209,5 337,1 273,1 209,5 337,1 273,1 209,5 337,1 273,1 209,4 337,1 273,1 209,4 337,1 273,1 209,4
337,1 273,1 209,4 337,1 273,1 209,3 -209,1 -193,2 -177,1 -193,1 -209,1 -177,1 -193,1 -209,2
-193,2 -209,33 -177,1 -209,9 -177,1 -193,1 -209,9 -161,1 -177,1 -209,10 -177,2 -209,10 193,1
-193,2 -209,9 209,3 -209,10 209,5 -209,9 209,7 -209,8 209,9 -209,7 209,11 -209,6 209,13 -209,5
209,15 -209,4 241,1 209,16 -209,4 209,18 -209,3 241,1 209,19 -209,3 241,1 209,20 -209,2 273,1
225,1 209,21 -209,2 257,1 225,1 209,22 -209,2 257,1 225,1 209,23 -209,2 257,1 225,1 209,24
-209,2 257,1 209,26 -225,1 305,1 257,1 209,26 -241,1 305,1 257,1 225,1 209,23 -241,1 305,1 257,1
225,1 209,22 -257,1 305,1 257,1 225,1 209,20 -273,1 305,1 273,1 225,1 209,19 -289,1 305,1 273,1
225,1 209,18 -305,1 321,1 273,1 225,1 209,17 -305,1 321,1 273,1 225,1 209,15 -321,1 321,1 273,1
225,1 209,15 -337,1 337,1 289,1 241,1 209,14 -353,1 337,1 289,1 241,1 209,13 -305,1 321,1 273,1
225,1 209,11 -305,1 321,1 273,1 225,1 209,10 -321,1 321,1 273,1 225,1 209,10 -337,1 337,1 289,1
225,1 209,9 -337,1 337,1 289,1 225,1 209,8 -353,1 337,1 289,1 225,1 209,8 -337,1 337,1 289,1
225,1 209,7 -337,1 337,1 289,1 225,1 209,6 -353,1 337,1 289,1 225,1 209,6 337,1 289,1 241,1
209,5 337,1 289,1 241,1 209,5 337,1 289,1 241,1 209,5 337,1 289,1 225,1 209,4 337,1 289,1 225,1
209,4 337,1 289,1 225,1 209,4 337,1 289,1 225,1 209,4 -209,1 -193,2 -177,1 -209,2 -177,1 -193,1
-209,2 -193,2 -209,33 -177,1 -209,9 -161,1 -193,1 -209,9 -145,1 -177,1 -209,10 -177,2 -209,10
193,1 -209,11 209,3 -209,10 209,5 -209,9 209,7 -209,8 209,9 -209,7 209,11 -209,6 209,13 -209,5
209,15 -209,4 225,1 209,16 -209,3 257,1 209,18 -209,3 241,1 209,19 -209,2 257,1 225,1 209,20
-209,2 257,1 225,1 209,21 -209,2 257,1 225,1 209,22 -209,1 289,1 241,1 225,1 209,23 -209,1 273,1
241,1 225,1 209,24 -209,1 273,1 241,1 209,26 -225,1 273,1 241,1 209,27 321,1 289,1 257,1 209,25
321,1 289,1 257,1 209,24 321,1 289,1 257,1 225,1 209,21 321,1 289,1 257,1 225,1 209,20 321,1
289,1 257,1 225,1 209,18 337,1 305,1 257,1 225,1 209,17 337,1 305,1 273,1 225,1 209,16 337,1
305,1 273,1 225,1 209,15 353,1 305,1 273,1 225,1 209,14 353,1 321,1 273,1 241,1 209,13 337,1
305,1 257,1 225,1 209,12 337,1 305,1 257,1 225,1 209,11 337,1 305,1 273,1 225,1 209,10 353,1
305,1 273,1 225,1 209,10 353,1 321,1 273,1 225,1 209,9 353,1 321,1 273,1 225,1 209,8 353,1 305,1
273,1 225,1 209,7 353,1 321,1 273,1 225,1 209,7 353,1 321,1 273,1 225,1 209,7 321,1 273,1 241,1
209,6 321,1 273,1 225,1 209,6 321,1 273,1 225,1 209,5 321,1 273,1 225,1 209,5 -209,3 -193,1
-209,2 -193,2 -209,37 -193,1 -209,9 -161,1 -193,1 -209,9 -161,1 -193,1 -209,10 -193,2 -209,10
209,1 -209,11 209,3 -209,10 209,5 -209,8 209,8 -209,7 209,10 -209,6 209,12 -209,5 225,1 209,13
-209,4 225,1 209,15 -209,3 241,1 209,17 -209,3 225,1 209,18 -209,2 257,1 225,1 209,19 -209,1
273,1 241,1 225,1 209,20 -209,1 257,1 241,1 209,22 289,1 257,1 241,1 209,23 289,1 257,1 241,1
209,24 289,1 257,1 241,1 209,25 289,1 257,1 241,1 209,26 289,1 257,1 241,1 209,27 289,1 273,1
241,1 209,26 289,1 273,1 241,1 209,24 289,1 273,1 241,1 209,23 289,1 273,1 241,1 209,21 305,1
273,1 241,1 209,20 305,1 273,1 241,1 209,19 305,1 289,1 257,1 209,18 321,1 289,1 257,1 225,1
209,16 321,1 289,1 257,1 225,1 209,15 321,1 289,1 257,1 225,1 209,14 305,1 289,1 241,1 209,13
321,1 289,1 257,1 209,12 321,1 289,1 257,1 209,12 321,1 289,1 257,1 225,1 209,10 321,1 289,1
257,1 225,1 209,10 321,1 289,1 257,1 225,1 209,9 321,1 289,1 257,1 209,9 321,1 289,1 257,1 225,1
209,7 337,1 289,1 257,1 225,1 209,7 -209,3 -193,1 -209,2 -193,1 -209,38 -193,1 -209,9 -177,1
-209,10 -161,1 -193,1 -209,10 -193,2 -209,10 209,1 -209,11 209,3 -209,9 209,6 -209,8 209,8
-209,7 209,10 -209,5 241,1 209,12 -209,4 241,1 209,14 -209,3 241,1 225,1 209,15 -209,2 257,1
225,1 209,17 -209,2 241,1 225,1 209,18 -209,1 257,1 241,1 209,20 273,1 257,1 225,1 209,21 273,1
257,1 225,1 209,22 257,1 241,1 225,1 209,23 257,1 241,1 225,1 209,24 273,1 257,1 225,1 209,25
273,1 257,1 225,1 209,26 273,1 257,1 225,1 209,27 273,1 257,1 225,1 209,26 273,1 257,1 225,1
209,25 273,1 257,1 225,1 209,23 273,1 257,1 241,1 209,22 289,1 257,1 241,1 209,21 289,1 273,1
241,1 209,19 289,1 273,1 241,1 209,18 289,1 273,1 241,1 209,17 305,1 273,1 241,1 209,16 305,1
273,1 257,1 225,1 209,15 289,1 273,1 241,1 209,14 289,1 273,1 241,1 209,13 305,1 273,1 241,1
209,12 305,1 273,1 241,1 209,12 305,1 273,1 241,1 209,11 305,1 273,1 241,1 209,10 305,1 273,1
241,1 209,9 305,1 273,1 241,1 209,9 305,1 273,1 241,1 209,9 -209,3 -193,1 -209,2 -193,1 -209,38
-193,1 -209,9 -177,1 -209,10 -177,1 -209,23 209,1 -209,10 209,4 -209,9 209,6 -209,7 225,1 209,8
-209,6 225,1 209,10 -209,5 225,1 209,12 -209,4 225,1 209,14 -209,2 257,1 241,1 209,16 -209,1
273,1 241,1 225,1 209,17 273,1 257,1 241,1 209,19 257,1 241,1 225,1 209,20 257,1 241,1 225,1
209,21 257,1 241,1 225,1 209,22 257,1 241,1 225,1 209,23 257,1 241,1 225,1 209,24 257,1 241,1
225,1 209,25 257,1 241,1 225,1 209,26 257,1 241,1 225,1 209,27 257,1 241,1 225,1 209,27 257,1
241,1 225,1 209,26 273,1 241,1 225,1 209,24 273,1 257,1 225,1 209,23 273,1 257,1 225,1 209,21
273,1 257,1 225,1 209,20 273,1 257,1 241,1 209,19 289,1 257,1 241,1 209,18 289,1 273,1 241,1
209,17 289,1 273,1 241,1 209,16 273,1 257,1 225,1 209,14 289,1 257,1 241,1 209,14 289,1 257,1
241,1 209,13 289,1 273,1 241,1 209,12 289,1 273,1 241,1 209,12 289,1 273,1 241,1 209,11 289,1
273,1 241,1 209,10 289,1 273,1 241,1 209,9 -209,3 -193,1 -209,41 -193,1 -209,9 -177,1 -209,10
-177,1 -209,22 209,2 -209,10 209,4 -209,8 225,1 209,6 -209,7 225,1 209,8 -209,5 241,1 209,11
-209,4 241,1 209,13 -209,3 241,1 225,1 209,14 -209,2 241,1 225,1 209,16 273,1 257,1 241,1 225,1
209,17 257,1 241,1 225,1 209,19 257,1 241,1 225,1 209,20 241,2 225,1 209,21 241,2 225,1 209,22
241,2 225,1 209,23 241,2 225,1 209,24 257,1 241,1 225,1 209,25 257,1 241,1 225,1 209,26 257,1
241,1 225,1 209,27 257,1 241,1 225,1 209,28 257,1 241,1 225,1 209,26 257,1 241,1 225,1 209,25
257,1 241,1 225,1 209,23 257,1 241,1 225,1 209,22 273,1 257,1 225,1 209,21 273,1 257,1 225,1
209,20 273,1 257,1 225,1 209,19 273,1 257,1 241,1 209,18 273,1 257,1 241,1 209,17 273,1 257,1
225,1 209,15 273,1 257,1 225,1 209,14 273,1 257,1 225,1 209,13 273,1 257,1 225,1 209,13 289,1
257,1 241,1 209,12 289,1 257,1 241,1 209,12 -209,55 -177,1 -209,10 -193,1 -209,22 209,2 -209,9
241,1 209,4 -209,8 225,1 209,6 -209,6 241,1 209,9 -209,5 225,1 209,11 -209,3 257,1 225,1 209,13
-209,2 257,1 225,2 209,14 273,1 257,1 241,1 225,1 209,16 257,1 241,1 225,1 209,18 241,2 225,1
209,19 241,2 225,1 209,20 241,2 225,1 209,21 241,1 225,2 209,22 241,1 225,2 209,23 241,1 225,1
209,25 241,1 225,1 209,26 241,1 225,1 209,27 241,2 209,28 241,2 225,1 209,28 257,1 241,1 225,1
209,27 257,1 241,1 225,1 209,25 257,1 241,1 225,1 209,24 257,1 241,1 225,1 209,23 257,1 241,1
225,1 209,21 257,1 241,1 225,1 209,20 273,1 241,1 225,1 209,19 273,1 257,1 225,1 209,18 273,1
257,1 225,1 209,17 257,1 241,1 225,1 209,16 273,1 241,1 225,1 209,15 273,1 257,1 225,1 209,14
273,1 257,1 225,1 209,13 273,1 257,1 225,1 209,13 273,1 257,1 225,1 209,12 -209,55 -193,1
-209,10 -193,1 -209,22 209,2 -209,9 225,1 209,4 -209,7 241,1 209,7 -209,6 225,1 209,9 -209,4
241,1 225,1 209,11 -209,2 273,1 241,1 225,1 209,13 -209,1 257,1 241,1 225,1 209,15 257,1 241,1
225,2 209,16 241,2 225,1 209,18 241,2 225,1 209,19 241,1 225,2 209,20 241,1 225,2 209,21 241,1
225,1 209,23 241,1 225,1 209,24 241,1 225,1 209,25 241,1 225,1 209,26 241,1 225,1 209,27 241,1
225,1 209,28 241,1 225,1 209,29 241,1 225,1 209,29 241,2 225,1 209,26 257,1 241,1 225,1 209,25
257,1 241,1 225,1 209,23 257,1 241,1 225,1 209,22 257,1 241,1 225,1 209,21 257,1 241,1 225,1
209,20 257,1 241,1 225,1 209,19 273,1 257,1 225,1 209,18 257,1 241,1 225,1 209,16 257,1 241,1
225,1 209,15 257,1 241,1 225,1 209,15 -209,55 -193,1 -209,32 241,1 209,2 -209,9 225,1 209,4
-209,7 225,1 209,7 -209,5 241,1 225,1 209,9 -209,3 257,1 241,1 225,1 209,11 -209,1 273,1 257,1
241,1 225,1 209,13 257,2 241,1 225,1 209,15 241,2 225,2 209,16 241,2 225,1 209,18 241,1 225,2
209,19 241,1 225,2 209,20 241,1 225,1 209,22 241,1 225,1 209,23 241,1 225,1 209,24 241,1 225,1
209,25 241,1 225,1 209,26 241,1 225,1 209,27 241,1 225,1 209,28 241,1 225,1 209,29 241,1 225,1
209,30 241,1 225,1 209,28 241,2 225,1 209,25 241,2 225,1 209,24 257,1 241,1 225,1 209,23 257,1
241,1 225,1 209,22 257,1 241,1 225,1 209,21 257,1 241,1 225,1 209,20 257,1 241,1 225,1 209,19
257,1 241,1 225,1 209,17 257,1 241,1 225,1 209,16 -209,55 -193,1 -209,32 225,1 209,2 -209,8
241,1 209,5 -209,6 241,1 225,1 209,7 -209,4 257,1 241,1 225,1 209,9 -209,2 273,1 241,1 225,2
209,11 273,1 257,1 241,1 225,2 209,13 257,1 241,1 225,2 209,15 241,2 225,2 209,16 241,1 225,2
209,18 241,1 225,2 209,19 241,1 225,1 209,21 241,1 225,1 209,22 241,1 225,1 209,23 225,2 209,24
241,1 225,1 209,25 241,1 225,1 209,26 241,1 225,1 209,27 241,1 225,1 209,28 241,1 225,1 209,29
241,1 225,1 209,30 241,1 225,1 209,29 241,1 225,1 209,27 241,1 225,2 209,25 241,2 225,1 209,24
257,1 241,1 225,1 209,22 257,1 241,1 225,1 209,21 257,1 241,1 225,1 209,20 257,1 241,1 225,1
209,19 -209,77 257,1 -209,10 225,1 209,2 -209,8 241,1 209,5 -209,5 273,1 241,1 225,1 209,7
-209,3 273,1 241,2 225,1 209,9 -209,1 273,1 257,1 241,1 225,2 209,11 257,2 241,1 225,2 209,13
241,2 225,2 209,15 241,2 225,1 209,17 241,1 225,2 209,18 241,1 225,2 209,19 225,2 209,21 225,2
209,22 225,2 209,23 225,2 209,24 225,2 209,25 241,1 225,1 209,26 241,1 225,1 209,27 241,1 225,1
209,28 241,1 225,1 209,29 241,1 225,1 209,30 241,1 225,1 209,30 241,1 225,1 209,28 241,1 225,2
209,26 241,2 225,1 209,24 241,2 225,1 209,23 257,1 241,1 225,1 209,22 257,1 241,1 225,1 209,21
257,1 241,1 225,1 209,20 -209,77 241,1 -209,9 241,1 225,1 209,2 -209,7 257,1 225,1 209,5 -209,5
257,1 241,1 225,1 209,7 -209,2 289,1 257,1 241,1 225,2 209,9 273,1 257,2 241,1 225,2 209,11
257,1 241,2 225,2 209,13 241,2 225,2 209,15 241,2 225,1 209,17 241,1 225,2 209,18 225,3 209,19
225,2 209,21 225,2 209,22 225,2 209,23 225,2 209,24 225,2 209,25 225,2 209,26 241,1 225,1 209,27
241,1 225,1 209,28 241,1 225,1 209,29 241,1 225,1 209,30 241,1 225,1 209,30 241,1 225,1 209,29
241,1 225,2 209,26 241,1 225,2 209,25 241,2 225,1 209,24 241,2 225,1 209,23 257,1 241,1 225,1
209,22 257,1 241,1 225,1 209,21 -209,55 -225,1 -209,21 241,1 -209,9 241,1 225,1 209,2 -209,6
273,1 241,1 225,2 209,4 -209,4 273,1 257,1 241,1 225,1 209,7 -209,2 273,1 257,1 241,1 225,2
209,9 273,1 257,1 241,2 225,2 209,11 257,1 241,2 225,2 209,13 241,2 225,2 209,15 241,1 225,3
209,16 241,1 225,2 209,18 225,3 209,19 225,3 209,20 225,2 209,22 225,2 209,23 225,2 209,24 225,2
209,25 225,2 209,26 241,1 225,1 209,27 241,1 225,1 209,28 241,1 225,1 209,29 241,1 225,1 209,30
241,1 225,1 209,31 241,1 225,2 209,29 241,1 225,2 209,27 241,1 225,2 209,26 241,2 225,1 209,25
241,2 225,1 209,24 241,2 225,1 209,22 -209,55 -225,1 -209,10 -225,1 -209,9 273,1 241,1 -209,8
273,1 241,1 225,1 209,2 -209,6 257,1 241,1 225,2 209,4 -209,3 289,1 257,1 241,2 225,1 209,7
289,1 273,1 257,2 241,1 225,2 209,9 257,2 241,2 225,2 209,11 257,1 241,2 225,2 209,13 241,2
225,2 209,15 241,1 225,3 209,16 241,1 225,2 209,18 225,3 209,19 225,3 209,20 225,3 209,21 225,2
209,23 225,2 209,24 225,2 209,25 225,2 209,26 241,1 225,1 209,27 241,1 225,1 209,28 241,1 225,1
209,29 241,1 225,1 209,30 241,1 225,2 209,30 241,1 225,2 209,30 241,1 225,2 209,28 241,1 225,2
209,27 241,2 225,1 209,26 241,2 225,1 209,24 -209,55 -241,1 -209,10 -225,1 -209,9 257,1 241,1
-209,8 257,1 241,1 225,1 209,2 -209,5 289,1 257,1 241,2 225,1 209,4 -209,2 305,1 273,1 257,1
241,2 225,2 209,6 273,2 257,2 241,2 225,1 209,9 257,2 241,2 225,2 209,11 257,1 241,2 225,2
209,13 241,2 225,3 209,14 241,2 225,2 209,16 241,1 225,2 209,18 225,3 209,19 225,3 209,20 225,3
209,21 225,3 209,22 225,3 209,23 225,2 209,25 225,2 209,26 241,1 225,1 209,27 241,1 225,2 209,27
241,1 225,2 209,28 241,1 225,2 209,29 241,1 225,2 209,30 241,1 225,2 209,30 241,1 225,2 209,29
241,1 225,2 209,28 241,2 225,1 209,26 -209,3 -225,1 -209,41 -225,1 -209,9 -241,1 -209,10 -225,1
-209,9 257,1 241,1 -209,7 289,1 257,1 241,1 225,1 209,2 -209,5 273,1 257,1 241,2 225,1 209,4
-209,2 289,1 273,1 257,1 241,2 225,2 209,6 273,2 257,2 241,2 225,2 209,8 257,2 241,2 225,3
209,10 257,1 241,2 225,3 209,12 241,2 225,3 209,14 241,2 225,2 209,16 241,1 225,3 209,17 241,1
225,2 209,19 241,1 225,2 209,20 225,3 209,21 225,3 209,22 225,3 209,23 241,1 225,2 209,24 241,1
225,2 209,25 241,1 225,2 209,26 241,1 225,2 209,27 241,1 225,2 209,28 241,1 225,2 209,29 241,1
225,2 209,30 241,1 225,2 209,31 241,1 225,2 209,30 241,2 225,1 209,29 -209,3 -225,1 -209,2
-225,1 -209,38 -225,1 -209,9 -257,1 -209,10 -241,1 -225,1 -209,7 289,1 257,1 241,1 -225,1 -209,6
273,1 257,1 241,2 225,1 209,1 -209,4 289,1 273,1 257,1 241,2 225,1 209,4 305,1 289,1 273,2 257,2
241,1 225,2 209,6 273,2 257,2 241,2 225,2 209,8 257,2 241,3 225,2 209,10 257,1 241,3 225,2
209,12 241,3 225,2 209,14 241,2 225,2 209,16 241,1 225,3 209,17 241,1 225,3 209,18 241,1 225,2
209,20 241,1 225,2 209,21 241,1 225,2 209,22 241,1 225,2 209,23 241,1 225,2 209,24 241,1 225,2
209,25 241,1 225,2 209,26 241,1 225,2 209,27 241,1 225,2 209,28 241,1 225,2 209,29 241,1 225,2
209,30 241,1 225,2 209,31 241,2 225,1 209,31 -209,3 -241,1 -209,2 -225,2 -209,37 -241,1 -209,9
-257,1 -225,1 -209,9 -241,1 -225,1 -209,7 289,1 257,1 241,1 -225,2 -209,4 305,1 273,1 257,1
241,2 225,1 209,1 -209,3 305,1 289,1 273,1 257,1 241,2 225,2 209,3 289,2 273,2 257,2 241,2 225,1
209,6 273,2 257,2 241,2 225,2 209,8 257,2 241,3 225,2 209,10 257,1 241,3 225,2 209,12 241,3
225,2 209,14 241,2 225,3 209,15 241,2 225,2 209,17 241,1 225,3 209,18 241,1 225,3 209,19 241,1
225,2 209,21 241,1 225,2 209,22 241,1 225,2 209,23 241,1 225,2 209,24 241,1 225,2 209,25 241,1
225,2 209,26 241,1 225,2 209,27 241,1 225,2 209,28 241,1 225,2 209,29 241,2 225,1 209,30 241,2
225,1 209,31 -209,3 -257,1 -209,2 -241,1 -225,1 -209,2 -225,2 -209,33 -257,1 -209,9 -273,1
-225,1 -209,9 -241,1 -225,1 -209,7 273,1 257,1 241,1 -225,2 -209,4 289,1 273,1 257,2 241,1 225,1
209,1 -209,2 321,1 289,2 273,1 257,2 241,1 225,2 209,3 289,2 273,2 257,2 241,2 225,2 209,5 273,2
257,2 241,3 225,2 209,7 257,3 241,2 225,3 209,9 257,1 241,3 225,3 209,11 241,3 225,3 209,13
241,3 225,2 209,15 241,2 225,3 209,16 241,2 225,2 209,18 241,1 225,3 209,19 241,1 225,3 209,20
241,1 225,3 209,21 241,1 225,3 209,22 241,1 225,2 209,24 241,1 225,2 209,25 241,1 225,2 209,26
241,1 225,2 209,27 241,2 225,1 209,28 241,2 225,1 209,29 241,2 225,1 209,30 -209,1 -225,2 -257,1
-225,1 -209,1 -241,1 -225,1 -209,2 -225,2 -209,33 -257,1 -209,9 -273,1 -225,1 -209,9 -241,2
-209,6 305,1 273,1 257,1 241,1 -225,3 -209,2 305,1 289,1 273,1 257,2 241,1 225,2 -225,1 321,1
305,1 289,1 273,2 257,2 241,2 225,1 209,3 289,2 273,2 257,2 241,2 225,2 209,5 273,2 257,2 241,3
225,2 209,7 257,3 241,3 225,2 209,9 257,2 241,3 225,2 209,11 241,4 225,2 209,13 241,3 225,3
209,14 241,2 225,3 209,16 241,2 225,3 209,17 241,2 225,2 209,19 241,2 225,2 209,20 241,2 225,2
209,21 241,1 225,3 209,22 241,2 225,2 209,23 241,2 225,2 209,24 241,2 225,2 209,25 241,2 225,2
209,26 241,2 225,2 209,27 241,2 225,2 209,28 -209,1 -225,2 -273,1 -225,1 -209,1 -241,2 -209,2
-225,4 -209,1 -225,2 -209,28 -273,1 -209,9 -273,1 -241,1 -209,9 -257,1 -241,1 -225,1 -209,5
289,1 273,1 257,2 -241,2 -225,1 -209,2 305,1 289,1 273,1 257,2 241,2 225,1 321,1 305,2 289,1
273,2 257,2 241,2 225,2 209,2 289,2 273,2 257,2 241,3 225,2 209,4 273,2 257,3 241,2 225,2 209,7
257,3 241,3 225,2 209,9 257,2 241,3 225,2 209,11 257,1 241,3 225,3 209,12 241,3 225,3 209,14
241,3 225,2 209,16 241,2 225,3 209,17 241,2 225,3 209,18 241,2 225,2 209,20 241,2 225,2 209,21
241,2 225,2 209,22 241,2 225,2 209,23 241,2 225,2 209,24 241,2 225,2 209,25 241,2 225,2 209,26
241,2 225,2 209,27 241,2 225,2 209,28 -209,1 -241,2 -273,1 -225,2 -257,1 -241,1 -225,1 -209,1
-241,2 -225,2 -209,1 -225,4 -209,3 -225,1 -209,22 -273,1 -209,9 -273,1 -241,1 -209,8 305,1
-257,1 -241,1 -225,1 -209,4 321,1 289,1 273,1 257,2 -241,2 -225,1 -209,1 305,2 289,1 273,2 257,1
241,2 225,1 305,2 289,2 273,2 257,2 241,2 225,2 209,2 289,2 273,2 257,3 241,2 225,2 209,4 273,2
257,3 241,3 225,2 209,6 257,4 241,2 225,3 209,8 257,2 241,3 225,3 209,10 257,1 241,3 225,3
209,12 241,4 225,2 209,14 241,3 225,3 209,15 241,3 225,2 209,17 241,2 225,3 209,18 241,2 225,3
209,19 241,2 225,3 209,20 241,2 225,3 209,21 241,2 225,2 209,23 241,2 225,2 209,24 241,2 225,2
209,25 241,2 225,2 209,26 241,2 225,2 209,27 -209,1 -241,2 -289,1 -241,1 -225,1 -257,1 -241,1
-225,1 -209,1 -241,2 -225,2 -209,1 -225,4 -209,2 -225,4 -209,20 -289,1 -209,9 -273,1 -241,1
-209,8 305,1 -257,2 -225,1 -209,4 305,1 289,1 273,2 257,1 -241,3 321,1 305,1 289,2 273,2 257,1
241,2 225,1 305,2 289,2 273,3 257,2 241,2 225,2 209,1 289,2 273,2 257,3 241,2 225,2 209,4 273,3
257,2 241,3 225,2 209,6 257,4 241,3 225,2 209,8 257,3 241,3 225,2 209,10 257,2 241,3 225,2
209,12 257,1 241,3 225,3 209,13 241,4 225,2 209,15 241,3 225,3 209,16 241,3 225,2 209,18 241,3
225,2 209,19 241,3 225,2 209,20 241,2 225,3 209,21 241,2 225,3 209,22 241,2 225,3 209,23 241,2
225,3 209,24 241,2 225,3 209,25 -225,1 -257,1 -241,1 -289,1 -241,1 -225,1 -257,2 -225,1 -209,1
-241,3 -225,1 -209,1 -241,2 -225,3 -209,1 -225,4 -209,3 -225,4 -209,13 -289,1 -209,9 -289,1
-257,1 -209,8 305,1 -273,1 -257,1 -241,1 -209,3 321,1 305,1 289,1 273,2 257,1 -257,1 -241,1
337,1 321,1 305,1 289,2 273,2 257,2 241,2 305,2 289,3 273,2 257,2 241,2 225,2 209,1 289,2 273,3
257,2 241,3 225,2 209,3 273,3 257,3 241,2 225,3 209,5 273,1 257,3 241,3 225,3 209,7 257,3 241,3
225,3 209,9 257,2 241,3 225,3 209,11 257,1 241,4 225,2 209,13 241,4 225,3 209,14 241,4 225,2
209,16 241,3 225,3 209,17 241,3 225,3 209,18 241,3 225,2 209,20 241,3 225,2 209,21 241,3 225,2
209,22 241,3 225,2 209,23 241,3 225,2 209,24 241,3 225,2 209,25 -225,1 -257,2 -289,1 -257,1
-241,1 -273,1 -257,1 -241,1 -225,1 -257,2 -241,2 -209,1 -241,4 -225,1 -209,1 -225,5 -209,2
-225,4 -209,4 -225,3 -209,6 -289,1 -209,9 -289,1 -257,1 -209,7 321,1 305,1 -273,1 -257,1 -241,1
-209,3 321,1 305,1 289,2 273,1 257,1 353,1 337,1 321,2 305,1 289,2 273,2 257,2 241,2 305,2 289,3
273,2 257,3 241,2 225,1 209,1 289,2 273,3 257,3 241,2 225,2 209,3 273,3 257,3 241,3 225,2 209,5
273,2 257,3 241,3 225,2 209,7 257,4 241,3 225,2 209,9 257,3 241,3 225,2 209,11 257,2 241,3 225,3
209,12 257,1 241,4 225,2 209,14 241,4 225,3 209,15 241,4 225,2 209,17 241,3 225,3 209,18 241,3
225,3 209,19 241,3 225,3 209,20 241,3 225,3 209,21 241,3 225,2 209,23 241,3 225,2 209,24 -241,1
-273,1 -257,1 -305,1 -257,1 -241,1 -273,1 -257,1 -241,1 -225,1 -257,2 -241,2 -209,1 -241,4
-225,1 -209,1 -241,4 -225,1 -209,2 -225,5 -209,3 -225,4 -209,5 -289,1 -225,2 -209,7 -289,1
-273,1 -209,7 321,1 305,1 -273,1 -257,1 -241,1 -209,2 337,1 321,1 305,1 289,2 273,1 257,1 337,2
321,1 305,2 289,2 273,3 257,2 241,1 305,2 289,3 273,3 257,2 241,2 225,2 289,3 273,3 257,2 241,3
225,2 209,2 273,4 257,3 241,3 225,2 209,4 273,2 257,3 241,3 225,3 209,6 257,4 241,3 225,3 209,8
257,3 241,3 225,3 209,10 257,2 241,4 225,2 209,12 257,2 241,3 225,3 209,13 257,1 241,4 225,2
209,15 257,1 241,3 225,3 209,16 241,4 225,2 209,18 241,4 225,2 209,19 241,4 225,2 209,20 241,4
225,2 209,21 257,1 241,2 225,3 209,22 257,1 241,2 225,3 209,23 -241,1 -273,1 -257,1 -305,1
-257,1 -241,1 -273,2 -241,1 -225,1 -257,3 -241,1 -225,1 -257,2 -241,2 -225,1 -209,1 -241,4
-225,2 -209,1 -241,2 -225,4 -209,2 -225,5 -209,4 -305,1 -225,3 -209,6 -289,1 -273,1 -225,2
-209,4 337,1 321,1 305,1 -273,2 -257,1 -209,1 353,1 337,1 321,1 305,1 289,2 273,2 337,1 321,2
305,3 289,2 273,2 257,2 241,1 305,3 289,2 273,3 257,2 241,3 225,1 289,3 273,3 257,3 241,2 225,2
209,2 273,4 257,3 241,3 225,2 209,4 273,3 257,3 241,3 225,2 209,6 273,1 257,4 241,3 225,2 209,8
257,4 241,3 225,3 209,9 257,3 241,3 225,3 209,11 257,2 241,4 225,2 209,13 257,2 241,3 225,3
209,14 257,1 241,4 225,2 209,16 257,1 241,3 225,3 209,17 257,1 241,3 225,3 209,18 257,1 241,3
225,2 209,20 257,1 241,3 225,2 209,21 257,1 241,3 225,2 209,22 -241,1 -273,2 -321,1 -273,1
-257,1 -289,1 -273,1 -257,1 -241,1 -273,1 -257,3 -225,1 -257,3 -241,2 -209,1 -241,5 -225,1
-209,1 -241,4 -225,2 -209,2 -241,2 -225,4 -209,3 -305,1 -225,4 -209,5 -305,1 -273,1 -225,3
-209,3 337,1 321,1 305,1 -289,1 -273,1 -257,1 -225,1 337,1 321,2 305,2 289,1 273,2 337,1 321,3
305,2 289,2 273,2 257,2 241,1 305,3 289,3 273,2 257,3 241,2 225,1 289,3 273,4 257,2 241,3 225,2
209,1 289,1 273,4 257,3 241,3 225,2 209,3 273,3 257,4 241,2 225,3 209,5 273,2 257,3 241,3 225,3
209,7 257,4 241,4 225,2 209,9 257,3 241,4 225,2 209,11 257,3 241,3 225,3 209,12 257,2 241,4
225,2 209,14 257,2 241,3 225,3 209,15 257,2 241,3 225,2 209,17 257,2 241,3 225,2 209,18 257,1
241,4 225,2 209,19 257,2 241,2 225,3 209,20 257,2 241,2 225,3 209,21 -257,1 -289,1 -273,1 -321,1
-273,1 -257,1 -289,1 -273,1 -257,1 -241,1 -273,2 -257,2 -225,1 -257,4 -241,1 -209,1 -257,2
-241,3 -225,1 -209,1 -241,5 -225,2 -209,1 -241,4 -225,3 -209,2 -305,1 -241,1 -225,4 -209,4
-305,1 -289,1 -225,4 -209,2 337,1 321,1 305,1 -289,1 -273,1 -257,1 353,1 337,1 321,2 305,2 289,2
273,1 337,1 321,3 305,2 289,3 273,2 257,2 305,3 289,3 273,3 257,2 241,3 289,4 273,3 257,3 241,2
225,2 209,1 289,2 273,3 257,4 241,2 225,2 209,3 273,4 257,3 241,3 225,2 209,5 273,2 257,4 241,3
225,2 209,7 273,1 257,4 241,3 225,3 209,8 257,4 241,3 225,3 209,10 257,3 241,4 225,2 209,12
257,3 241,3 225,3 209,13 257,3 241,3 225,2 209,15 257,2 241,3 225,3 209,16 257,2 241,3 225,3
209,17 257,2 241,3 225,2 209,19 257,2 241,3 225,2 209,20 -257,1 -289,1 -273,1 -321,1 -273,1
-257,1 -289,2 -257,1 -241,1 -273,3 -257,1 -225,1 -273,1 -257,3 -241,1 -225,1 -257,4 -241,2
-209,1 -241,1 -257,1 -241,4 -225,1 -209,1 -241,5 -225,2 -209,2 -321,1 -241,3 -225,3 -209,3
-305,1 -289,1 -241,1 -225,3 -209,1 353,1 337,1 321,1 305,1 -289,2 353,2 337,1 321,2 305,2 289,2
273,1 337,1 321,3 305,3 289,2 273,2 257,2 305,4 289,3 273,3 257,2 241,2 289,5 273,3 257,3 241,2
225,2 289,2 273,4 257,3 241,3 225,2 209,2 273,4 257,4 241,3 225,2 209,4 273,3 257,4 241,3 225,2
209,6 273,2 257,4 241,3 225,2 209,8 273,1 257,4 241,3 225,2 209,10 257,4 241,3 225,3 209,11
257,4 241,3 225,2 209,13 257,3 241,3 225,3 209,14 257,3 241,3 225,2 209,16 257,3 241,3 225,2
209,17 257,3 241,2 225,3 209,18 257,2 241,3 225,3 209,19 -273,1 -305,1 -289,1 -337,1 -289,1
-273,1 -305,1 -289,1 -273,1 -257,1 -289,1 -273,2 -257,1 -241,1 -273,3 -257,2 -225,1 -257,5
-241,1 -225,1 -257,4 -241,2 -225,1 -209,1 -257,1 -241,5 -225,2 -209,1 -321,1 -241,4 -225,3
-209,2 -305,1 -289,1 -241,2 -225,3 353,1 337,1 321,1 305,1 -289,1 369,1 353,2 337,2 321,2 305,2
289,2 337,1 321,3 305,3 289,2 273,3 257,1 305,4 289,3 273,3 257,3 241,1 305,1 289,4 273,3 257,3
241,3 225,1 289,3 273,4 257,3 241,2 225,3 209,1 289,1 273,4 257,3 241,3 225,3 209,3 273,4 257,3
241,3 225,3 209,5 273,3 257,3 241,3 225,3 209,7 273,2 257,3 241,4 225,2 209,9 273,1 257,4 241,3
225,2 209,11 257,4 241,3 225,3 209,12 257,4 241,3 225,2 209,14 257,3 241,3 225,3 209,15 257,3
241,3 225,3 209,16 257,3 241,3 225,2 209,18 257,3 241,3 225,2 209,19 -273,1 -305,1 -289,1 -337,1
-289,1 -273,1 -305,1 -289,1 -273,1 -257,1 -289,2 -273,2 -241,1 -273,4 -257,1 -225,1 -273,2
-257,3 -241,1 -225,1 -257,5 -241,2 -209,1 -257,3 -241,3 -225,2 -209,1 -337,1 -241,5 -225,2
-209,2 -321,1 -289,1 -241,3 -225,1 369,1 353,1 337,1 321,2 369,2 353,2 337,2 321,2 305,2 289,2
337,2 321,3 305,2 289,3 273,2 257,1 321,1 305,4 289,3 273,3 257,2 241,1 305,2 289,4 273,3 257,3
241,2 225,1 289,4 273,3 257,3 241,3 225,2 209,1 289,2 273,4 257,3 241,3 225,2 209,3 273,4 257,4
241,3 225,2 209,5 273,3 257,4 241,3 225,2 209,7 273,2 257,4 241,3 225,3 209,8 273,1 257,4 241,4
225,2 209,10 273,1 257,4 241,3 225,2 209,12 257,4 241,3 225,3 209,13 257,4 241,3 225,3 209,14
257,4 241,3 225,2 209,16 257,4 241,3 225,2 209,17 -289,1 -321,1 -305,1 -337,1 -289,1 -273,1
-305,2 -273,1 -257,1 -289,3 -273,1 -241,1 -273,4 -257,1 -241,1 -273,4 -257,1 -241,1 -225,1
-257,5 -241,2 -225,1 -257,4 -241,3 -225,1 -209,1 -337,1 -257,2 -241,4 -225,2 -209,1 -321,1
-305,1 -241,4 369,1 353,1 337,1 321,2 369,1 353,3 337,2 321,2 305,2 289,2 337,2 321,3 305,3
289,2 273,3 321,2 305,3 289,3 273,3 257,3 305,3 289,3 273,4 257,2 241,3 289,4 273,4 257,3 241,3
225,2 289,3 273,4 257,3 241,3 225,2 209,2 289,1 273,4 257,4 241,3 225,2 209,4 273,4 257,4 241,3
225,2 209,6 273,3 257,4 241,3 225,2 209,8 273,2 257,4 241,3 225,3 209,9 273,2 257,3 241,4 225,2
209,11 273,1 257,4 241,3 225,3 209,12 273,1 257,4 241,3 225,2 209,14 257,4 241,3 225,3 209,15
257,4 241,3 225,2 209,17 -289,1 -321,1 -305,1 -353,1 -305,1 -289,1 -321,1 -305,1 -289,1 -257,1
-305,1 -289,2 -273,1 -257,1 -289,2 -273,2 -257,1 -241,1 -273,4 -257,2 -225,1 -273,3 -257,3
-241,1 -225,1 -257,5 -241,2 -225,1 -209,1 -337,1 -257,3 -241,3 -225,2 385,1 -321,1 -305,1 -257,1
-241,2 385,1 353,2 337,1 321,2 369,1 353,3 337,2 321,3 305,2 289,1 337,2 321,4 305,2 289,3 273,2
321,2 305,4 289,3 273,3 257,2 305,3 289,4 273,3 257,3 241,2 305,1 289,4 273,4 257,3 241,3 225,1
289,3 273,4 257,4 241,2 225,3 209,1 289,2 273,4 257,3 241,3 225,3 209,3 273,5 257,3 241,3 225,3
209,5 273,4 257,4 241,2 225,3 209,7 273,3 257,4 241,3 225,2 209,9 273,2 257,4 241,3 225,3 209,10
273,2 257,4 241,3 225,2 209,12 273,1 257,4 241,3 225,3 209,13 273,1 257,4 241,3 225,2 209,15
273,1 257,4 241,3 225,2 209,16 -305,1 -337,1 -305,1 -353,1 -305,1 -289,1 -321,1 -305,1 -289,1
-273,1 -305,2 -289,2 -257,1 -289,4 -273,1 -241,1 -273,5 -257,1 -241,1 -273,4 -257,2 -241,1
-225,1 -273,2 -257,4 -241,2 -225,1 -353,1 -257,4 -241,3 -225,1 369,1 -337,1 -305,1 -257,2 -241,1
369,1 353,2 337,2 321,1 369,1 353,3 337,3 321,2 305,2 289,1 337,3 321,3 305,3 289,3 273,1 321,3
305,4 289,3 273,2 257,2 305,4 289,4 273,3 257,3 241,1 305,2 289,4 273,3 257,3 241,3 225,1 289,4
273,4 257,3 241,3 225,2 209,1 289,3 273,4 257,3 241,3 225,2 209,3 289,1 273,5 257,3 241,3 225,3
209,4 273,5 257,3 241,3 225,3 209,6 273,4 257,3 241,3 225,3 209,8 273,3 257,4 241,3 225,2 209,10
273,3 257,3 241,3 225,3 209,11 273,2 257,4 241,3 225,2 209,13 273,2 257,4 241,2 225,3 209,14
-305,1 -337,1 -321,1 -353,1 -321,1 -289,1 -321,2 -289,1 -273,1 -305,3 -289,1 -257,1 -289,4
-273,1 -257,1 -289,3 -273,2 -257,1 -241,1 -273,5 -257,2 -225,1 -273,4 -257,3 -241,1 -225,1
-353,1 -273,1 -257,4 -241,2 -225,1 369,1 -337,1 -321,1 -257,2 385,1 369,1 353,2 337,2 321,1
369,1 353,3 337,3 321,2 305,3 337,3 321,4 305,3 289,2 273,1 321,4 305,3 289,3 273,3 257,1 305,5
289,3 273,4 257,2 241,1 305,3 289,4 273,3 257,3 241,3 289,5 273,4 257,3 241,3 225,2 289,3 273,4
257,4 241,2 225,3 209,2 289,2 273,4 257,4 241,3 225,2 209,4 289,1 273,4 257,4 241,3 225,2 209,6
273,5 257,3 241,3 225,3 209,7 273,4 257,4 241,2 225,3 209,9 273,3 257,4 241,3 225,2 209,11 273,3
257,4 241,2 225,3 209,12 273,3 257,3 241,3 225,2 209,14 -305,1 -353,1 -321,1 -369,1 -321,1
-305,1 -337,1 -321,1 -305,1 -273,1 -321,1 -305,2 -289,1 -273,1 -305,2 -289,2 -273,1 -257,1
-289,4 -273,2 -241,1 -289,2 -273,4 -257,1 -241,1 -273,5 -257,2 -241,1 -225,1 -353,1 -273,3
-257,3 -241,1 401,1 369,1 -337,1 -321,1 -257,1 401,1 385,1 369,2 353,1 337,2 321,1 369,1 353,4
337,2 321,3 305,2 337,4 321,3 305,3 289,3 321,4 305,4 289,3 273,3 321,1 305,5 289,3 273,3 257,3
305,4 289,3 273,4 257,3 241,2 305,1 289,5 273,3 257,4 241,2 225,2 289,4 273,4 257,4 241,2 225,3
209,1 289,3 273,4 257,4 241,2 225,3 209,3 289,2 273,4 257,4 241,2 225,3 209,5 289,1 273,4 257,4
241,3 225,2 209,7 273,5 257,3 241,3 225,3 209,8 273,4 257,4 241,2 225,3 209,10 273,4 257,3 241,3
225,3 209,11 273,3 257,4 241,3 225,2 209,13 -321,1 -353,1 -321,1 -369,1 -321,1 -305,1 -337,1
-321,1 -305,1 -289,1 -321,2 -305,2 -273,1 -305,3 -289,2 -257,1 -289,5 -273,1 -257,1 -289,4
-273,2 -257,1 -241,1 -289,1 -273,5 -257,2 -241,1 -353,1 -273,4 -257,3 385,1 369,1 -337,1 -321,1
-273,1 401,1 385,1 369,2 353,2 337,2 369,2 353,3 337,3 321,2 305,2 337,5 321,3 305,3 289,2 321,5
305,4 289,3 273,2 321,2 305,5 289,3 273,3 257,2 305,4 289,4 273,4 257,3 241,1 305,2 289,5 273,3
257,3 241,3 225,1 289,5 273,4 257,3 241,3 225,2 209,1 289,4 273,4 257,3 241,3 225,2 209,3 289,3
273,4 257,3 241,3 225,3 209,4 289,2 273,4 257,4 241,2 225,3 209,6 289,1 273,4 257,4 241,3 225,2
209,8 273,5 257,3 241,3 225,3 209,9 273,4 257,4 241,3 225,2 209,11 273,4 257,3 241,3 225,3
209,12 -321,1 -369,1 -337,1 -385,1 -337,1 -305,1 -337,2 -305,1 -289,1 -321,3 -305,1 -273,1
-305,4 -289,1 -273,1 -305,2 -289,3 -273,1 -257,1 -289,5 -273,1 -257,1 -241,1 -289,3 -273,3
-257,2 -241,1 -369,1 -273,5 -257,2 385,1 369,1 -353,1 -337,1 401,1 385,2 369,2 353,2 337,2 369,2
353,4 337,2 321,3 305,1 353,1 337,4 321,4 305,2 289,2 337,2 321,4 305,3 289,3 273,2 321,3 305,4
289,4 273,3 257,1 305,5 289,4 273,3 257,3 241,1 305,3 289,4 273,4 257,3 241,3 305,2 289,4 273,4
257,3 241,3 225,2 289,5 273,4 257,3 241,3 225,2 209,2 289,4 273,4 257,3 241,3 225,2 209,4 289,3
273,4 257,3 241,3 225,3 209,5 289,2 273,4 257,4 241,2 225,3 209,7 289,1 273,5 257,3 241,3 225,2
209,9 289,1 273,4 257,4 241,2 225,3 209,10 273,5 257,3 241,3 225,2 209,12 -337,1 -385,1 -337,1
-385,1 -337,1 -321,1 -353,1 -337,1 -321,1 -289,1 -337,1 -321,2 -305,1 -289,1 -321,2 -305,2
-289,1 -273,1 -305,4 -289,1 -273,1 -257,1 -305,1 -289,4 -273,2 -257,1 -289,4 -273,3 -257,1
-241,1 -369,1 -289,2 -273,3 -257,1 417,1 385,1 369,1 417,2 401,1 385,2 369,2 353,2 337,2 369,3
353,3 337,3 321,3 353,2 337,4 321,3 305,3 289,1 337,3 321,4 305,3 289,3 273,1 321,4 305,4 289,4
273,2 257,1 321,2 305,4 289,4 273,3 257,3 305,4 289,4 273,4 257,3 241,2 305,3 289,4 273,4 257,3
241,2 225,2 305,1 289,5 273,4 257,3 241,3 225,2 209,1 289,5 273,4 257,3 241,3 225,2 209,3 289,4
273,4 257,3 241,3 225,2 209,5 289,3 273,4 257,3 241,3 225,3 209,6 289,2 273,4 257,4 241,2 225,3
209,8 289,2 273,4 257,3 241,3 225,2 209,10 289,1 273,5 257,3 241,2 225,3 209,11 -337,1 -385,1
-337,1 -385,1 -337,1 -321,1 -353,1 -337,1 -321,1 -305,1 -337,2 -321,1 -305,1 -289,1 -321,3
-305,2 -273,1 -305,4 -289,2 -273,1 -305,3 -289,3 -273,1 -257,1 -289,5 -273,2 -257,1 -241,1
-369,1 -289,3 -273,3 417,1 385,2 417,2 401,1 385,3 369,2 353,2 337,1 369,3 353,4 337,3 321,2
353,3 337,4 321,3 305,3 337,4 321,4 305,3 289,3 321,5 305,4 289,3 273,3 321,3 305,4 289,4 273,3
257,2 305,5 289,4 273,4 257,3 241,1 305,4 289,4 273,3 257,4 241,2 225,1 305,2 289,5 273,3 257,3
241,3 225,2 209,1 289,5 273,4 257,4 241,2 225,3 209,2 289,5 273,4 257,3 241,3 225,2 209,4 289,4
273,4 257,3 241,3 225,2 209,6 289,3 273,4 257,3 241,3 225,3 209,7 289,3 273,4 257,3 241,3 225,2
209,9 289,2 273,4 257,3 241,3 225,3 209,10 -353,1 -385,1 -353,1 -401,1 -353,1 -321,1 -353,2
-321,1 -305,1 -337,2 -321,2 -289,1 -321,4 -305,1 -273,1 -321,2 -305,3 -289,1 -273,1 -305,4
-289,2 -273,1 -257,1 -305,2 -289,4 -273,2 -257,1 -385,1 -289,4 -273,2 401,1 385,2 401,3 385,3
369,2 353,2 337,1 369,4 353,3 337,3 321,2 353,3 337,4 321,4 305,2 337,4 321,4 305,4 289,2 337,1
321,5 305,4 289,3 273,2 321,4 305,4 289,3 273,4 257,1 321,1 305,5 289,4 273,3 257,3 241,1 305,4
289,5 273,3 257,3 241,3 305,3 289,4 273,4 257,3 241,3 225,2 305,2 289,4 273,4 257,4 241,2 225,2
209,2 289,5 273,4 257,3 241,3 225,2 209,4 289,5 273,4 257,3 241,3 225,2 209,5 289,4 273,4 257,3
241,3 225,2 209,7 289,3 273,4 257,4 241,2 225,3 209,8 -353,1 -401,1 -353,1 -401,1 -353,1 -337,1
-369,1 -353,1 -337,1 -305,1 -337,3 -321,1 -305,1 -337,1 -321,3 -305,1 -289,1 -321,3 -305,2
-289,1 -273,1 -305,5 -289,2 -273,1 -305,4 -289,3 -273,1 -257,1 -385,1 -305,1 -289,4 433,1 401,2
385,1 401,4 385,2 369,3 353,2 369,5 353,3 337,3 321,1 353,4 337,4 321,3 305,2 337,5 321,4 305,3
289,2 337,2 321,5 305,4 289,3 273,1 321,5 305,4 289,3 273,4 321,2 305,5 289,4 273,4 257,2 305,5
289,4 273,4 257,3 241,2 305,4 289,4 273,4 257,3 241,2 225,2 305,3 289,4 273,4 257,3 241,3 225,2
209,1 305,2 289,4 273,4 257,3 241,3 225,2 209,3 289,5 273,4 257,3 241,3 225,3 209,4 289,5 273,4
257,3 241,3 225,2 209,6 289,4 273,4 257,3 241,3 225,2 209,8 -369,1 -401,1 -353,1 -401,1 -353,1
-337,1 -369,1 -353,1 -337,1 -321,1 -353,1 -337,2 -321,1 -305,1 -337,2 -321,2 -305,1 -289,1
-321,4 -305,2 -273,1 -321,2 -305,4 -289,1 -273,1 -305,5 -289,2 -273,1 -257,1 -385,1 -305,2
-289,3 417,1 401,2 385,1 401,4 385,3 369,2 353,2 385,1 369,4 353,4 337,2 321,1 353,5 337,4 321,3
305,1 353,1 337,5 321,4 305,3 289,1 337,3 321,5 305,3 289,3 273,1 321,6 305,4 289,3 273,3 321,3
305,5 289,4 273,3 257,2 321,1 305,5 289,4 273,4 257,3 241,1 305,5 289,4 273,4 257,3 241,2 225,1
305,4 289,4 273,4 257,3 241,2 225,2 209,1 305,3 289,4 273,4 257,3 241,3 225,2 209,2 305,2 289,4
273,4 257,3 241,3 225,2 209,4 305,1 289,5 273,3 257,3 241,3 225,3 209,5 289,5 273,4 257,3 241,3
225,2 209,7 -369,1 -417,1 -369,1 -401,1 -369,1 -337,1 -369,2 -337,1 -321,1 -353,2 -337,2 -305,1
-337,3 -321,2 -289,1 -321,5 -305,1 -289,1 -321,4 -305,2 -289,1 -273,1 -321,1 -305,5 -289,2
-273,1 -385,1 -305,4 449,1 417,1 401,2 385,1 417,1 401,3 385,3 369,2 353,2 385,2 369,4 353,3
337,3 369,1 353,5 337,4 321,3 353,2 337,5 321,4 305,3 337,4 321,5 305,3 289,3 337,2 321,5 305,3
289,4 273,2 321,5 305,4 289,4 273,3 257,1 321,3 305,4 289,4 273,4 257,2 241,1 321,1 305,5 289,4
273,3 257,4 241,2 305,5 289,4 273,3 257,4 241,2 225,2 305,4 289,4 273,4 257,3 241,2 225,2 209,2
305,3 289,4 273,4 257,3 241,3 225,2 209,3 305,2 289,5 273,3 257,3 241,3 225,2 209,5 305,1 289,5
273,4 257,3 241,2 225,3 209,6 -385,1 -417,1 -369,1 -417,1 -369,1 -353,1 -385,1 -369,1 -353,1
-321,1 -353,3 -337,1 -305,1 -353,1 -337,3 -321,1 -305,1 -337,3 -321,2 -305,1 -289,1 -321,4
-305,2 -289,1 -273,1 -321,3 -305,3 -289,2 -273,1 -401,1 -305,4 433,1 417,2 401,1 385,1 417,2
401,3 385,3 369,2 353,1 385,3 369,4 353,3 337,2 369,2 353,5 337,3 321,3 353,4 337,4 321,3 305,3
337,5 321,4 305,4 289,2 337,3 321,4 305,4 289,4 273,1 321,6 305,4 289,3 273,4 321,4 305,4 289,4
273,4 257,2 321,2 305,5 289,4 273,4 257,2 241,2 305,6 289,4 273,4 257,2 241,3 225,1 305,5 289,4
273,3 257,4 241,2 225,2 209,1 305,4 289,4 273,4 257,3 241,2 225,2 209,3 305,3 289,4 273,4 257,3
241,3 225,2 209,4 305,2 289,5 273,3 257,4 241,2 225,2 209,6 -385,1 -417,1 -369,1 -417,1 -369,1
-353,1 -385,1 -369,1 -353,1 -337,1 -369,1 -353,2 -337,1 -321,1 -353,2 -337,2 -321,1 -305,1
-337,4 -321,1 -305,1 -289,1 -337,1 -321,4 -305,2 -289,1 -321,4 -305,3 -289,1 -273,1 -401,1
-321,2 -305,1 449,1 433,1 417,2 401,2 417,2 401,3 385,3 369,3 385,4 369,3 353,3 337,2 369,3
353,5 337,3 321,2 353,5 337,4 321,3 305,2 353,1 337,5 321,4 305,4 289,1 337,4 321,4 305,4 289,4
337,1 321,6 305,4 289,4 273,2 321,5 305,4 289,4 273,3 257,2 321,3 305,5 289,4 273,3 257,3 241,1
321,2 305,5 289,4 273,3 257,3 241,2 225,1 305,6 289,4 273,4 257,2 241,3 225,2 305,5 289,4 273,3
257,4 241,2 225,2 209,2 305,4 289,4 273,4 257,3 241,2 225,2 209,4 305,3 289,5 273,3 257,3 241,3
225,2 209,5 -401,1 -433,1 -385,1 -417,1 -385,1 -353,1 -385,2 -353,1 -337,1 -369,2 -353,2 -321,1
-353,3 -337,2 -305,1 -337,4 -321,2 -305,1 -337,3 -321,3 -305,1 -289,1 -321,5 -305,2 -289,1
-273,1 -401,1 -321,3 449,1 433,1 417,2 401,2 417,3 401,3 385,3 369,2 385,5 369,3 353,3 337,1
369,5 353,4 337,3 321,1 353,6 337,4 321,3 305,1 353,3 337,4 321,4 305,4 337,5 321,4 305,4 289,3
337,3 321,5 305,4 289,3 273,2 321,6 305,4 289,4 273,3 257,1 321,4 305,5 289,4 273,3 257,3 321,3
305,5 289,4 273,3 257,3 241,2 321,2 305,5 289,4 273,3 257,3 241,2 225,2 305,6 289,4 273,4 257,2
241,3 225,2 209,1 305,5 289,4 273,3 257,4 241,2 225,2 209,3 305,4 289,4 273,4 257,3 241,2 225,3
209,4 -401,1 -433,1 -385,1 -417,1 -385,1 -369,1 -401,1 -385,1 -369,1 -337,1 -369,3 -353,1 -321,1
-353,4 -337,1 -321,1 -353,2 -337,3 -321,1 -305,1 -337,4 -321,2 -305,1 -289,1 -337,2 -321,4
-305,2 -289,1 -401,1 -321,2 465,1 449,1 433,2 417,1 401,2 417,3 401,4 385,2 369,2 385,6 369,3
353,3 369,6 353,3 337,4 369,2 353,5 337,4 321,3 353,4 337,4 321,4 305,3 337,6 321,4 305,4 289,2
337,4 321,5 305,3 289,4 273,1 337,2 321,5 305,4 289,4 273,3 321,5 305,5 289,4 273,3 257,2 321,4
305,5 289,3 273,4 257,2 241,2 321,3 305,5 289,4 273,3 257,3 241,2 225,1 321,2 305,5 289,4 273,3
257,3 241,2 225,2 209,1 321,1 305,5 289,4 273,4 257,2 241,3 225,2 209,2 305,5 289,4 273,4 257,3
241,2 225,2 209,4 -417,1 -449,1 -385,1 -433,1 -401,1 -369,1 -401,1 -385,1 -369,1 -353,1 -385,1
-369,2 -353,1 -337,1 -369,2 -353,2 -337,1 -321,1 -353,3 -337,2 -321,1 -305,1 -337,5 -321,2
-305,1 -337,4 -321,3 -305,1 -289,1 -417,1 -337,1 -321,1 465,1 449,1 433,2 417,2 401,1 417,4
401,3 385,3 369,1 401,2 385,4 369,4 353,2 385,2 369,5 353,3 337,3 369,3 353,5 337,3 321,3 353,5
337,4 321,4 305,2 353,2 337,5 321,4 305,4 289,1 337,5 321,4 305,4 289,4 337,3 321,5 305,4 289,4
273,2 337,1 321,5 305,5 289,4 273,3 257,1 321,5 305,5 289,4 273,3 257,2 241,1 321,4 305,4 289,4
273,4 257,2 241,3 321,3 305,5 289,4 273,3 257,3 241,2 225,2 321,2 305,5 289,4 273,3 257,3 241,2
225,2 209,2 321,1 305,5 289,4 273,4 257,2 241,3 225,2 209,3 -417,1 -449,1 -401,1 -433,1 -401,1
-369,1 -401,2 -369,1 -353,1 -385,2 -369,1 -353,1 -337,1 -369,3 -353,1 -337,1 -321,1 -353,4
-337,2 -305,1 -353,3 -337,3 -321,1 -305,1 -337,5 -321,2 -305,1 465,1 -417,1 -337,1 465,2 449,1
433,2 417,2 401,1 417,5 401,3 385,3 401,3 385,4 369,3 353,2 385,3 369,5 353,3 337,2 369,4 353,5
337,3 321,2 353,6 337,4 321,4 305,1 353,3 337,5 321,4 305,4 337,6 321,4 305,5 289,2 337,4 321,5
305,4 289,4 273,1 337,2 321,5 305,5 289,4 273,2 257,1 337,1 321,5 305,4 289,5 273,2 257,3 321,5
305,4 289,5 273,3 257,2 241,2 321,4 305,5 289,3 273,4 257,2 241,3 225,1 321,3 305,5 289,4 273,3
257,3 241,2 225,2 209,1 321,2 305,5 289,4 273,3 257,3 241,2 225,3 209,2 -433,1 -449,1 -401,1
-433,1 -401,1 -385,1 -417,1 -401,1 -385,1 -353,1 -385,3 -369,1 -337,1 -369,4 -353,1 -321,1
-369,2 -353,3 -337,1 -321,1 -353,4 -337,2 -321,1 -305,1 -353,1 -337,4 -321,3 465,1 -417,1 481,1
465,2 449,2 433,2 417,2 433,2 417,4 401,2 385,3 401,4 385,4 369,3 353,1 385,4 369,4 353,4 337,1
369,5 353,5 337,3 321,1 369,2 353,5 337,4 321,4 353,5 337,4 321,4 305,3 353,2 337,5 321,4 305,4
289,2 337,5 321,5 305,4 289,3 273,1 337,4 321,4 305,5 289,3 273,3 337,2 321,5 305,4 289,4 273,3
257,2 321,6 305,4 289,4 273,3 257,3 241,1 321,5 305,4 289,5 273,3 257,2 241,2 225,1 321,4 305,5
289,3 273,4 257,2 241,3 225,2 321,3 305,5 289,4 273,3 257,3 241,2 225,2 209,2 -433,1 -465,1
-401,1 -449,1 -417,1 -385,1 -417,1 -401,1 -385,1 -369,1 -401,1 -385,2 -369,1 -353,1 -385,2
-369,2 -353,1 -337,1 -369,3 -353,2 -337,1 -321,1 -353,4 -337,2 -321,1 -305,1 -353,3 -337,3
-321,2 465,1 481,2 465,2 449,2 433,2 417,2 433,3 417,3 401,3 385,2 401,5 385,4 369,3 385,5 369,4
353,4 385,1 369,5 353,5 337,3 369,3 353,5 337,4 321,3 353,6 337,4 321,4 305,2 353,3 337,5 321,4
305,4 289,1 353,1 337,6 321,4 305,4 289,3 337,5 321,5 305,4 289,3 273,2 337,3 321,5 305,4 289,4
273,3 257,1 337,2 321,5 305,4 289,4 273,3 257,3 337,1 321,5 305,4 289,4 273,3 257,3 241,2 321,5
305,5 289,4 273,3 257,2 241,2 225,2 321,4 305,5 289,4 273,3 257,2 241,3 225,2 209,1 -449,1
-465,1 -417,1 -449,1 -417,1 -385,1 -417,2 -385,1 -369,1 -401,2 -385,1 -369,1 -353,1 -385,3
-369,1 -353,1 -337,1 -369,4 -353,2 -321,1 -369,2 -353,3 -337,2 -321,1 -353,4 -337,3 -321,1 465,1
481,2 465,2 449,2 433,2 417,2 433,3 417,4 401,3 385,1 417,1 401,5 385,4 369,2 401,1 385,5 369,4
353,3 385,2 369,6 353,3 337,3 369,5 353,4 337,4 321,2 369,1 353,6 337,4 321,4 305,1 353,5 337,4
321,4 305,4 353,2 337,6 321,4 305,4 289,2 337,6 321,4 305,5 289,3 273,1 337,5 321,4 305,5 289,3
273,3 337,3 321,5 305,4 289,4 273,3 257,2 337,2 321,5 305,4 289,4 273,3 257,2 241,2 337,1 321,5
305,5 289,3 273,3 257,3 241,2 225,1 -449,1 -481,1 -417,1 -449,1 -417,1 -401,1 -433,1 -417,1
-401,1 -369,1 -401,3 -385,1 -353,1 -385,3 -369,2 -337,1 -385,1 -369,4 -353,1 -337,1 -369,3
-353,3 -337,1 -321,1 -369,1 -353,4 -337,2 481,1 465,1 481,2 465,2 449,3 433,2 417,1 433,4 417,4
401,3 417,3 401,4 385,3 369,2 401,3 385,5 369,3 353,2 385,4 369,5 353,3 337,2 369,6 353,4 337,4
321,1 369,3 353,5 337,4 321,4 353,6 337,4 321,5 305,2 353,4 337,5 321,4 305,4 289,1 353,2 337,5
321,5 305,4 289,3 337,6 321,4 305,5 289,3 273,2 337,4 321,5 305,5 289,3 273,3 257,1 337,3 321,5
305,4 289,4 273,3 257,2 241,1 337,2 321,5 305,4 289,4 273,3 257,3 241,2 -465,1 -481,1 -417,1
-465,1 -433,1 -401,1 -433,1 -417,1 -401,1 -385,1 -417,1 -401,2 -385,1 -369,1 -401,1 -385,3
-369,1 -353,1 -385,3 -369,2 -353,1 -337,1 -369,4 -353,2 -337,1 -321,1 -369,2 -353,4 -337,1 481,1
465,1 481,2 465,3 449,2 433,8 417,3 401,3 417,4 401,4 385,3 369,1 401,4 385,5 369,3 353,1 385,5
369,5 353,3 337,1 385,1 369,6 353,4 337,4 369,4 353,5 337,4 321,3 369,1 353,6 337,4 321,4 305,2
353,5 337,5 321,4 305,4 353,3 337,5 321,4 305,5 289,2 353,1 337,6 321,4 305,4 289,4 273,1 337,6
321,4 305,4 289,4 273,2 257,1 337,4 321,5 305,5 289,3 273,3 257,2 -465,1 -481,1 -433,1 -465,1
-433,1 -401,1 -433,2 -401,1 -385,1 -417,2 -401,1 -385,1 -369,1 -401,3 -385,1 -369,1 -353,1
-385,4 -369,1 -353,1 -337,1 -385,1 -369,4 -353,2 -337,1 -369,4 -353,3 481,5 465,2 449,3 433,2
449,2 433,4 417,3 401,2 417,5 401,4 385,3 401,5 385,4 369,4 385,6 369,5 353,3 385,3 369,5 353,4
337,3 369,6 353,4 337,4 321,2 369,3 353,5 337,4 321,4 305,1 353,6 337,5 321,4 305,3 353,4 337,5
321,4 305,4 289,2 353,3 337,5 321,4 305,4 289,3 273,1 353,1 337,6 321,4 305,4 289,3 273,3 337,6
321,4 305,4 289,4 273,2 257,2 -465,1 -481,1 -433,1 -465,1 -433,1 -417,1 -433,2 -417,1 -385,1
-417,2 -401,2 -369,1 -401,3 -385,2 -353,1 -385,4 -369,2 -353,1 -385,3 -369,3 -353,1 -337,1
-369,4 -353,3 481,5 465,3 449,2 433,2 449,3 433,4 417,3 401,1 417,6 401,4 385,2 401,6 385,4
369,3 401,2 385,6 369,3 353,3 385,4 369,5 353,4 337,2 369,7 353,4 337,4 321,1 369,4 353,5 337,4
321,4 369,2 353,5 337,5 321,4 305,2 353,6 337,4 321,5 305,3 289,1 353,4 337,5 321,5 305,3 289,3
353,3 337,5 321,4 305,4 289,3 273,2 -481,2 -433,1 -465,1 -449,1 -417,1 -449,1 -433,1 -417,1
-401,1 -417,3 -401,1 -385,1 -417,1 -401,3 -385,1 -369,1 -401,2 -385,3 -369,1 -353,1 -385,4
-369,2 -353,1 -337,1 -385,2 -369,3 -353,2 481,5 465,3 449,3 433,1 449,4 433,3 417,3 401,1 433,2
417,5 401,3 385,2 417,2 401,5 385,4 369,2 401,4 385,5 369,3 353,2 385,6 369,4 353,4 337,1 385,2
369,6 353,4 337,4 369,5 353,5 337,5 321,2 369,3 353,5 337,5 321,4 305,1 369,1 353,6 337,4 321,5
305,3 353,5 337,5 321,4 305,4 289,2 353,4 337,5 321,4 305,4 289,3 273,1 -481,2 -449,1 -481,1
-449,1 -417,1 -449,1 -433,1 -417,1 -401,1 -433,1 -417,2 -401,1 -385,1 -417,2 -401,2 -385,1
-369,1 -401,3 -385,2 -369,1 -353,1 -385,4 -369,2 -353,1 -337,1 -385,3 -369,3 -353,1 481,6 465,2
449,3 433,1 449,4 433,4 417,3 433,3 417,5 401,3 385,1 417,4 401,4 385,4 369,1 401,5 385,4 369,4
353,1 385,7 369,4 353,4 385,4 369,5 353,4 337,3 369,7 353,4 337,4 321,2 369,4 353,5 337,5 321,4
369,2 353,6 337,4 321,4 305,3 353,6 337,5 321,4 305,4 289,1 353,5 337,5 321,4 305,4 289,3 -481,2
-449,1 -481,1 -449,1 -417,1 -449,2 -417,1 -401,1 -433,2 -417,1 -401,1 -385,1 -417,3 -401,1
-385,1 -369,1 -401,4 -385,2 -353,1 -401,2 -385,3 -369,2 -353,1 -385,4 -369,3 481,6 465,3 449,8
433,4 417,2 433,4 417,4 401,4 417,5 401,4 385,4 401,6 385,4 369,4 401,2 385,6 369,4 353,3 385,5
369,5 353,4 337,2 385,2 369,6 353,4 337,4 321,1 369,6 353,4 337,5 321,3 369,4 353,5 337,4 321,4
305,2 369,2 353,5 337,5 321,4 305,3 289,1 -481,2 -449,1 -481,1 -449,1 -433,1 -449,2 -433,1
-401,1 -433,2 -417,2 -385,1 -417,3 -401,2 -369,1 -401,4 -385,2 -369,1 -401,3 -385,3 -369,1
-353,1 -385,4 -369,3 481,6 465,3 449,9 433,3 417,2 433,5 417,4 401,3 417,6 401,4 385,3 401,7
385,4 369,3 401,3 385,6 369,4 353,2 385,6 369,5 353,4 337,1 385,3 369,6 353,4 337,4 369,7 353,4
337,5 321,2 369,5 353,5 337,4 321,4 305,1 369,3 353,5 337,5 321,4 305,3 -481,2 -449,1 -481,1
-449,1 -433,1 -449,2 -433,1 -417,1 -433,3 -417,1 -401,1 -417,4 -401,1 -385,1 -417,2 -401,3
-385,1 -369,1 -401,3 -385,3 -369,1 -353,1 -401,1 -385,4 -369,2 481,6 465,3 449,3 465,1 449,5
433,4 417,1 433,6 417,4 401,2 417,6 401,5 385,2 417,2 401,6 385,4 369,2 401,4 385,5 369,4 353,2
385,7 369,4 353,5 385,4 369,5 353,5 337,3 385,2 369,6 353,4 337,4 321,2 369,6 353,5 337,4 321,4
-481,2 -449,1 -481,1 -449,1 -433,1 -465,1 -449,1 -433,1 -417,1 -433,3 -417,1 -401,1 -433,1
-417,3 -401,1 -385,1 -417,3 -401,2 -385,1 -369,1 -401,4 -385,2 -369,1 -353,1 -401,2 -385,4
-369,1 481,7 465,3 449,2 465,2 449,5 433,3 417,1 433,7 417,3 401,2 433,1 417,6 401,4 385,2 417,3
401,6 385,3 369,2 401,5 385,5 369,4 353,1 401,2 385,6 369,4 353,4 385,5 369,5 353,5 337,2 385,3
369,5 353,5 337,4 321,1 369,7 353,4 337,5 321,3 -481,2 -465,1 -481,1 -465,1 -433,1 -465,1 -449,1
-433,1 -417,1 -449,1 -433,2 -417,1 -401,1 -433,2 -417,2 -401,1 -385,1 -417,3 -401,2 -385,1
-369,1 -401,5 -385,2 -369,1 -401,3 -385,3 -369,1 481,7 465,3 449,2 465,3 449,4 433,4 449,2 433,5
417,4 401,1 433,3 417,5 401,4 385,1 417,4 401,5 385,4 369,1 401,6 385,5 369,4 401,3 385,6 369,4
353,3 385,6 369,5 353,5 337,1 385,4 369,5 353,5 337,4 385,2 369,6 353,4 337,5 321,2 -481,2
-465,1 -481,1 -465,1 -433,1 -465,1 -449,1 -433,1 -417,1 -449,2 -433,1 -417,1 -401,1 -433,3
-417,1 -401,1 -385,1 -417,4 -401,2 -385,1 -417,2 -401,3 -385,2 -369,1 -401,4 -385,3 481,7 465,3
449,2 465,3 449,5 433,3 449,3 433,5 417,4 433,4 417,5 401,4 417,5 401,5 385,4 417,1 401,6 385,5
369,3 401,4 385,6 369,4 353,2 401,1 385,6 369,5 353,4 337,1 385,5 369,5 353,5 337,3 -481,2
-465,1 -481,1 -465,1 -433,1 -465,1 -449,2 -417,1 -449,2 -433,2 -401,1 -433,3 -417,2 -401,1
-417,4 -401,2 -385,1 -417,3 -401,3 -385,1 -369,1 -401,4 -385,3 481,7 465,4 449,1 465,4 449,4
433,3 449,3 433,5 417,4 433,4 417,5 401,4 417,6 401,5 385,3 417,2 401,6 385,4 369,3 401,5 385,5
369,5 353,1 401,2 385,6 369,5 353,4 385,6 369,5 353,5 337,2 1,497 65,1160 81,1 65,1 81,1 65,1
81,1 65,603 81,1 65,2 97,1 65,2 97,1 65,2 113,1 65,2 113,1 65,2 113,1 65,1 113,1 65,1 113,1
65,607 81,1 65,4 97,1 65,4 113,1 65,4 113,1 65,4 129,1 65,3 145,1 65,3 145,1 65,3 161,1 81,1
65,2 161,1 81,1 65,2 161,1 81,1 65,1 161,1 81,1 65,1 161,1 81,1 65,1 161,1 81,1 65,1 161,1 81,1
65,1 161,1 65,610 81,1 65,5 97,1 65,5 97,1 65,5 113,1 65,5 129,1 65,4 129,1 65,4 145,1 81,1 65,3
145,1 81,1 65,3 161,1 81,1 65,2 161,1 97,1 65,2 161,1 97,1 65,2 161,1 97,1 65,2 161,1 97,1 65,1
161,1 97,1 65,1 161,1 97,1 65,1 161,1 97,1 65,1 161,1 97,1 65,605 81,1 65,7 81,1 65,6 97,1 65,6
97,1 65,6 113,1 65,5 113,1 65,5 129,1 81,1 65,4 129,1 81,1 65,3 145,1 97,1 65,3 145,1 97,1 65,3
161,1 97,1 65,3 161,1 113,1 65,3 161,1 113,1 65,2 161,1 113,1 65,2 161,1 113,1 65,2 161,1 113,1
65,2 161,1 113,1 65,1 161,1 113,1 65,610 81,1 65,7 81,1 65,7 97,1 65,7 113,1 65,6 113,1 65,6
129,1 81,1 65,5 129,1 81,1 65,4 129,1 97,1 65,4 145,1 97,1 65,4 145,1 97,1 65,4 145,1 113,1 65,3
161,1 113,1 65,3 161,1 113,1 65,3 161,1 113,1 65,3 161,1 113,1 65,2 161,1 113,1 65,2 161,1 113,1
65,2 161,1 113,1 65,2 161,1 113,1 65,599 81,1 65,9 81,1 65,8 97,1 65,8 97,1 65,7 113,1 65,7
113,1 81,1 65,6 113,1 81,1 65,5 129,1 81,1 65,5 129,1 97,1 65,5 145,1 97,1 65,5 145,1 113,1 65,4
145,1 113,1 81,1 65,3 161,1 113,1 81,1 65,3 161,1 113,1 81,1 65,3 161,1 129,1 81,1 65,2 161,1
129,1 81,1 65,2 161,1 129,1 81,1 65,2 161,1 129,1 81,1 65,2 161,1 129,1 81,1 65,1 161,1 129,1
81,1 65,1 161,1 129,1 81,1 65,599 81,1 65,10 81,1 65,9 97,1 65,9 97,1 65,8 113,1 81,1 65,7 113,1
81,1 65,7 113,1 81,1 65,6 129,1 97,1 65,6 129,1 97,1 65,6 129,1 97,1 81,1 65,4 145,1 113,1 81,1
65,4 145,1 113,1 81,1 65,4 161,1 113,1 81,1 65,3 161,1 113,1 81,1 65,3 161,1 129,1 97,1 65,3
161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,2 161,1 129,1 97,1 65,2 161,1
129,1 97,1 65,2 161,1 129,1 97,1 65,583 81,1 65,11 81,1 65,11 81,1 65,10 97,1 65,10 97,1 65,9
113,1 81,1 65,8 113,1 81,1 65,7 113,1 97,1 65,7 129,1 97,1 65,7 129,1 97,1 81,1 65,5 129,1 97,1
81,1 65,5 145,1 113,1 81,1 65,5 145,1 113,1 81,1 65,4 145,1 113,1 97,1 65,4 161,1 129,1 97,1
65,4 161,1 129,1 97,1 65,4 161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,3
161,1 129,1 97,1 65,3 161,1 129,1 97,1 65,2 161,1 129,1 97,1 65,2 161,1 129,1 97,1 65,578 81,1
65,12 81,1 65,12 81,1 65,11 97,1 65,11 97,1 81,1 65,9 113,1 81,1 65,9 113,1 81,1 65,8 113,1 97,1
65,8 129,1 97,1 81,1 65,6 129,1 97,1 81,1 65,6 129,1 113,1 81,1 65,6 145,1 113,1 81,1 65,5 145,1
113,1 97,1 65,5 145,1 113,1 97,1 65,5 145,1 129,1 97,1 65,5 161,1 129,1 97,1 65,4 161,1 129,1
97,1 65,4 161,1 129,1 97,1 65,4 161,1 129,1 113,1 65,4 161,1 129,1 113,1 65,3 161,1 129,1 113,1
65,3 161,1 129,1 113,1 65,3 161,1 129,1 113,1 65,558 81,1 65,14 81,1 65,14 81,1 65,13 97,1 65,12
97,1 81,1 65,11 97,1 81,1 65,10 113,1 81,1 65,10 113,1 97,1 65,9 113,1 97,1 81,1 65,8 129,1 97,1
81,1 65,7 129,1 97,1 81,1 65,7 129,1 113,1 81,1 65,7 145,1 113,1 97,1 65,6 145,1 113,1 97,1 65,6
145,1 113,1 97,1 65,6 145,1 129,1 97,1 65,5 161,1 129,1 97,1 81,1 65,4 161,1 129,1 113,1 81,1
65,4 161,1 129,1 113,1 81,1 65,3 161,1 129,1 113,1 81,1 65,3 161,1 145,1 113,1 81,1 65,3 177,1
145,1 113,1 81,1 65,3 177,1 145,1 113,1 81,1 65,3 177,1 145,1 113,1 81,1 65,544 81,1 65,15 81,1
65,15 81,1 65,14 97,1 65,13 97,1 81,1 65,12 97,1 81,1 65,11 113,1 81,1 65,11 113,1 97,1 81,1
65,9 113,1 97,1 81,1 65,9 129,1 97,1 81,1 65,8 129,1 97,1 81,1 65,8 129,1 113,1 97,1 65,7 129,1
113,1 97,1 65,7 145,1 113,1 97,1 65,7 145,1 129,1 97,1 81,1 65,5 145,1 129,1 97,1 81,1 65,5
161,1 129,1 113,1 81,1 65,5 161,1 129,1 113,1 81,1 65,4 161,1 129,1 113,1 81,1 65,4 161,1 145,1
113,1 81,1 65,4 177,1 145,1 113,1 81,1 65,4 177,1 145,1 113,1 81,1 65,3 177,1 145,1 113,1 81,1
65,3 177,1 145,1 113,1 81,1 65,516 81,1 65,18 81,1 65,17 81,1 65,16 81,1 65,15 97,1 81,1 65,14
97,1 81,1 65,13 97,1 81,1 65,12 113,1 97,1 81,1 65,11 113,1 97,1 81,1 65,10 113,1 97,1 81,1
65,10 129,1 97,1 81,1 65,9 129,1 113,1 97,1 65,9 129,1 113,1 97,1 65,8 129,1 113,1 97,1 81,1
65,7 145,1 113,1 97,1 81,1 65,7 145,1 129,1 97,1 81,1 65,6 145,1 129,1 113,1 81,1 65,6 145,1
129,1 113,1 81,1 65,5 161,1 129,1 113,1 81,1 65,5 161,1 129,1 113,1 97,1 65,5 161,1 145,1 113,1
97,1 65,5 161,1 145,1 113,1 97,1 65,4 177,1 145,1 113,1 97,1 65,4 177,1 145,1 129,1 97,1 65,4
177,1 145,1 129,1 97,1 65,500 81,1 65,19 81,1 65,18 81,1 65,17 97,1 81,1 65,16 97,1 81,1 65,15
97,1 81,1 65,14 97,1 81,2 65,12 113,1 97,1 81,1 65,12 113,1 97,1 81,1 65,11 113,1 97,1 81,1
65,11 129,1 97,2 65,10 129,1 113,1 97,1 65,10 129,1 113,1 97,1 81,1 65,8 129,1 113,1 97,1 81,1
65,8 145,1 113,1 97,1 81,1 65,7 145,1 129,1 113,1 81,1 65,7 145,1 129,1 113,1 81,1 65,7 145,1
129,1 113,1 97,1 65,6 161,1 129,1 113,1 97,1 65,6 161,1 129,1 113,1 97,1 65,6 161,1 145,1 113,1
97,1 65,5 177,1 145,1 129,1 97,1 81,1 65,4 177,1 145,1 129,1 97,1 81,1 65,4 177,1 145,1 129,1
97,1 81,1 65,4 177,1 145,1 129,1 97,1 81,1 65,457 81,1 65,22 81,1 65,21 81,1 65,20 81,2 65,18
97,1 81,1 65,17 97,1 81,1 65,16 97,1 81,2 65,14 113,1 97,1 81,1 65,14 113,1 97,1 81,1 65,13
113,1 97,1 81,1 65,12 113,1 97,1 81,1 65,12 129,1 113,1 97,1 81,1 65,10 129,1 113,1 97,1 81,1
65,10 129,1 113,1 97,1 81,1 65,9 129,1 113,1 97,1 81,1 65,9 145,1 113,2 81,1 65,8 145,1 129,1
113,1 81,1 65,8 145,1 129,1 113,1 97,1 65,7 145,1 129,1 113,1 97,1 65,7 161,1 129,1 113,1 97,1
81,1 65,6 161,1 129,1 113,1 97,1 81,1 65,5 161,1 145,1 129,1 97,1 81,1 65,5 161,1 145,1 129,1
97,1 81,1 65,5 177,1 145,1 129,1 97,1 81,1 65,5 177,1 145,1 129,1 113,1 81,1 65,4 177,1 145,1
129,1 113,1 81,1 65,409 81,1 65,25 81,1 65,24 81,1 65,23 81,1 65,21 81,2 65,19 97,1 81,1 65,18
97,1 81,2 65,17 97,1 81,2 65,16 97,2 81,1 65,15 113,1 97,1 81,1 65,14 113,1 97,1 81,1 65,14
113,1 97,2 81,1 65,12 113,2 97,1 81,1 65,11 129,1 113,1 97,1 81,1 65,11 129,1 113,1 97,1 81,1
65,10 129,1 113,1 97,1 81,1 65,10 129,1 113,2 81,1 65,9 145,1 129,1 113,1 97,1 65,9 145,1 129,1
113,1 97,1 65,8 145,1 129,1 113,1 97,1 81,1 65,7 145,1 129,1 113,1 97,1 81,1 65,7 161,1 129,1
113,1 97,1 81,1 65,6 161,1 145,1 129,1 97,1 81,1 65,6 161,1 145,1 129,1 97,1 81,1 65,6 161,1
145,1 129,1 113,1 81,1 65,5 177,1 145,1 129,1 113,1 81,1 65,5 177,1 145,1 129,1 113,1 81,1
65,411 81,1 65,25 81,1 65,24 81,1 65,23 81,1 65,22 81,2 65,20 97,1 81,1 65,19 97,1 81,2 65,17
97,1 81,2 65,16 97,2 81,1 65,15 113,1 97,1 81,1 65,14 113,1 97,1 81,1 65,14 113,1 97,2 81,1
65,12 113,1 97,2 81,1 65,11 129,1 113,1 97,1 81,1 65,11 129,1 113,1 97,1 81,1 65,10 129,1 113,1
97,1 81,1 65,10 129,1 113,1 97,1 81,1 65,9 129,1 113,2 97,1 65,9 145,1 129,1 113,1 97,1 65,9
145,1 129,1 113,1 97,1 81,1 65,7 145,1 129,1 113,1 97,1 81,1 65,7 145,1 129,1 113,1 97,1 81,1
65,6 161,1 129,1 113,1 97,1 81,1 65,6 161,1 145,1 129,1 97,1 81,1 65,6 161,1 145,1 129,1 97,1
81,1 65,5 161,1 145,1 129,1 113,1 81,1 65,411 81,1 65,26 81,1 65,24 81,1 65,23 81,1 65,22 81,2
65,20 97,1 81,1 65,19 97,1 81,2 65,17 97,1 81,2 65,16 97,1 81,2 65,15 113,1 97,1 81,1 65,15
113,1 97,1 81,1 65,14 113,1 97,1 81,2 65,12 113,1 97,2 81,1 65,12 113,2 97,1 81,1 65,11 129,1
113,1 97,1 81,1 65,11 129,1 113,1 97,1 81,1 65,10 129,1 113,1 97,1 81,1 65,10 129,1 113,2 81,1
65,9 129,1 113,2 97,1 65,9 145,1 129,1 113,1 97,1 81,1 65,7 145,1 129,1 113,1 97,1 81,1 65,7
145,1 129,1 113,1 97,1 81,1 65,7 145,1 129,1 113,1 97,1 81,1 65,6 145,1 129,1 113,1 97,1 81,1
65,6 145,1 129,2 97,1 81,1 65,6 81,1 65,405 81,1 65,26 81,1 65,24 81,1 65,23 81,1 65,22 81,2
65,20 97,1 81,1 65,19 97,1 81,2 65,17 97,1 81,2 65,16 97,1 81,2 65,16 97,2 81,1 65,15 113,1 97,1
81,1 65,14 113,1 97,1 81,2 65,13 113,1 97,2 81,1 65,12 113,1 97,2 81,1 65,11 113,2 97,1 81,1
65,11 129,1 113,1 97,1 81,1 65,10 129,1 113,1 97,1 81,1 65,10 129,1 113,1 97,1 81,1 65,9 129,1
113,2 97,1 81,1 65,8 129,2 113,1 97,1 81,1 65,7 145,1 129,1 113,1 97,1 81,1 65,7 145,1 129,1
113,1 97,1 81,1 65,7 145,1 129,1 113,1 97,1 81,1 65,6 145,1 129,1 113,1 97,1 81,1 65,6 81,1 65,4
81,1 65,400 81,1 65,26 81,1 65,25 81,1 65,24 81,2 65,21 81,2 65,20 97,1 81,1 65,19 97,1 81,2
65,18 97,1 81,2 65,17 97,1 81,2 65,16 97,2 81,1 65,15 113,1 97,1 81,1 65,14 113,1 97,1 81,2
65,13 113,1 97,2 81,1 65,12 113,1 97,2 81,1 65,12 113,2 97,1 81,1 65,11 129,1 113,1 97,1 81,1
65,10 129,1 113,1 97,1 81,1 65,10 129,1 113,1 97,1 81,1 65,10 129,1 113,2 97,1 81,1 65,8 129,1
113,2 97,1 81,1 65,8 129,2 113,1 97,1 81,1 65,7 145,1 129,1 113,1 97,1 81,1 65,7 145,1 129,1
113,1 97,1 81,1 65,7 81,1 65,4 81,1 65,400 81,1 65,26 81,1 65,25 81,1 65,24 81,2 65,22 81,2
65,21 97,1 81,2 65,19 97,1 81,2 65,18 97,1 81,2 65,17 97,1 81,2 65,16 97,2 81,1 65,15 113,1 97,1
81,1 65,15 113,1 97,1 81,2 65,13 113,1 97,2 81,1 65,12 113,1 97,2 81,1 65,12 113,2 97,1 81,1
65,11 129,1 113,1 97,1 81,1 65,11 129,1 113,1 97,1 81,1 65,10 129,1 113,1 97,1 81,1 65,10 129,1
113,2 97,1 81,1 65,8 129,1 113,2 97,1 81,1 65,8 129,1 113,2 97,1 81,1 65,8 145,1 129,1 113,1
97,1 81,1 65,7 81,1 65,4 81,1 65,372 81,1 65,27 81,1 65,27 81,1 65,25 81,1 65,24 81,2 65,22 81,2
65,21 97,1 81,2 65,19 97,1 81,2 65,18 97,1 81,2 65,17 97,1 81,2 65,16 97,2 81,1 65,16 97,2 81,2
65,14 113,1 97,1 81,2 65,13 113,1 97,2 81,1 65,13 113,1 97,2 81,1 65,12 113,1 97,2 81,1 65,11
113,2 97,1 81,1 65,11 129,1 113,1 97,1 81,1 65,10 129,1 113,1 97,1 81,2 65,9 129,1 113,1 97,2
81,1 65,9 129,1 113,2 97,1 81,1 65,8 129,1 113,2 97,1 81,1 65,8 81,1 65,4 81,1 65,372 81,1 65,27
81,1 65,27 81,1 65,26 81,1 65,24 81,2 65,22 81,2 65,21 97,1 81,2 65,19 97,1 81,2 65,18 97,1 81,2
65,17 97,1 81,2 65,17 97,2 81,1 65,16 97,2 81,2 65,14 113,1 97,1 81,2 65,13 113,1 97,2 81,1
65,13 113,1 97,2 81,1 65,12 113,1 97,2 81,1 65,12 113,2 97,1 81,1 65,11 113,2 97,1 81,1 65,11
129,1 113,1 97,1 81,2 65,9 129,1 113,1 97,2 81,1 65,9 129,1 113,2 97,1 81,1 65,8 81,1 65,4 81,1
65,372 81,1 65,27 81,1 65,27 81,1 65,26 81,2 65,24 81,2 65,23 81,3 65,20 97,1 81,2 65,19 97,1
81,2 65,19 97,1 81,2 65,18 97,1 81,2 65,17 97,2 81,1 65,16 97,2 81,2 65,14 113,1 97,1 81,2 65,14
113,1 97,2 81,1 65,13 113,1 97,2 81,1 65,13 113,1 97,2 81,1 65,12 113,2 97,1 81,1 65,11 113,2
97,1 81,2 65,10 129,1 113,1 97,1 81,2 65,9 129,1 113,1 97,2 81,1 65,9 81,3 65,2 81,1 65,372 81,1
65,27 81,1 65,28 81,1 65,26 81,2 65,24 81,2 65,23 81,3 65,21 97,1 81,2 65,20 97,1 81,2 65,19
97,1 81,2 65,18 97,1 81,2 65,17 97,2 81,2 65,15 97,2 81,2 65,15 113,1 97,1 81,2 65,14 113,1 97,2
81,1 65,13 113,1 97,2 81,1 65,13 113,1 97,2 81,1 65,12 113,2 97,1 81,1 65,12 113,2 97,1 81,2
65,10 113,2 97,1 81,2 65,10 81,3 65,2 81,1 65,345 81,1 65,26 81,1 65,27 81,1 65,28 81,1 65,27
81,2 65,24 81,2 65,23 81,3 65,21 97,1 81,2 65,20 97,1 81,2 65,19 97,1 81,2 65,18 97,1 81,2 65,17
97,2 81,2 65,16 97,2 81,2 65,15 113,1 97,1 81,2 65,14 113,1 97,2 81,1 65,14 113,1 97,2 81,1
65,13 113,1 97,2 81,1 65,12 113,1 97,2 81,1 65,12 113,2 97,1 81,2 65,10 97,1 81,2 65,2 81,1 65,2
81,1 65,342 81,1 65,26 81,1 65,27 81,1 65,28 81,2 65,26 81,2 65,25 81,3 65,22 81,3 65,21 97,1
81,2 65,20 97,1 81,2 65,19 97,1 81,2 65,19 97,2 81,2 65,17 97,2 81,2 65,16 97,2 81,2 65,15 113,1
97,2 81,1 65,15 113,1 97,2 81,1 65,14 113,1 97,2 81,1 65,13 113,1 97,2 81,1 65,13 113,1 97,2
81,2 65,11 97,1 81,3 65,1 81,1 65,2 81,1 65,316 81,1 65,25 81,1 65,26 81,1 65,27 81,1 65,28 81,2
65,26 81,2 65,25 81,3 65,23 81,3 65,22 97,1 81,2 65,21 97,1 81,2 65,20 97,1 81,2 65,19 97,2 81,2
65,17 97,2 81,2 65,16 97,2 81,2 65,15 113,1 97,2 81,1 65,15 113,1 97,2 81,1 65,14 113,1 97,2
81,1 65,14 113,1 97,2 81,2 65,12 97,1 81,5 65,2 81,2 65,2 81,1 65,312 81,1 65,25 81,1 65,26 81,1
65,27 81,2 65,27 81,2 65,27 81,3 65,24 81,3 65,23 97,1 81,2 65,22 97,1 81,2 65,21 97,1 81,2
65,20 97,1 81,3 65,18 97,2 81,2 65,17 97,2 81,2 65,17 97,2 81,2 65,16 113,1 97,2 81,1 65,15
113,1 97,2 81,1 65,14 113,1 97,2 81,2 65,13 97,1 81,4 97,1 81,1 65,1 81,2 65,2 81,1 65,287 81,1
65,24 81,1 65,25 81,1 65,26 81,2 65,26 81,2 65,27 81,3 65,26 81,3 65,25 81,3 65,23 97,1 81,2
65,22 97,1 81,2 65,21 97,1 81,2 65,20 97,1 81,3 65,18 97,2 81,2 65,18 97,2 81,2 65,17 97,2 81,2
65,16 113,1 97,2 81,1 65,15 113,1 97,2 81,1 65,15 97,1 81,4 97,1 81,4 65,2 81,1 65,263 81,1
65,23 81,1 65,24 81,1 65,25 81,1 65,26 81,2 65,26 81,2 65,27 81,3 65,26 81,3 65,25 81,3 65,24
97,1 81,2 65,23 97,1 81,2 65,22 97,1 81,3 65,20 97,1 81,3 65,19 97,2 81,2 65,18 97,2 81,2 65,17
97,3 81,1 65,16 113,1 97,2 81,1 65,16 97,1 81,4 97,1 81,5 65,1 81,2 65,3 81,1 65,258 81,1 65,23
81,1 65,24 81,1 65,25 81,2 65,25 81,2 65,26 81,3 65,26 81,3 65,27 81,3 65,25 81,3 65,24 97,1
81,2 65,23 97,1 81,3 65,21 97,1 81,3 65,20 97,2 81,2 65,19 97,2 81,2 65,18 97,2 81,2 65,17 97,3
81,1 65,17 113,1 97,2 81,2 65,15 97,2 81,3 97,1 81,5 65,1 81,2 65,3 81,1 65,235 81,1 65,22 81,1
65,23 81,1 65,24 81,1 65,25 81,2 65,25 81,3 65,25 81,3 65,26 81,3 65,27 81,3 65,26 97,1 81,2
65,24 97,1 81,2 65,23 97,1 81,3 65,21 97,1 81,3 65,20 97,2 81,2 65,19 97,2 81,2 65,19 97,2 81,2
65,18 97,3 81,1 65,17 97,3 81,2 97,1 81,8 65,1 81,1 65,1 81,1 65,5 81,1 65,207 81,1 65,21 81,1
65,22 81,1 65,23 81,1 65,24 81,2 65,24 81,2 65,25 81,3 65,25 81,3 65,26 81,3 65,27 81,3 65,26
97,1 81,2 65,25 97,1 81,3 65,23 97,1 81,3 65,22 97,1 81,3 65,21 97,2 81,2 65,20 97,2 81,2 65,19
97,3 81,1 65,18 113,1 97,2 81,2 97,1 81,10 65,1 81,2 65,4 81,1 65,186 81,1 65,20 81,1 65,21 81,1
65,22 81,1 65,23 81,2 65,23 81,2 65,24 81,3 65,24 81,3 65,25 81,3 65,26 81,3 65,27 81,3 65,26
97,1 81,3 65,24 97,1 81,3 65,23 97,1 81,3 65,22 97,2 81,2 65,21 97,2 81,2 65,20 97,2 81,2 65,19
113,1 97,2 81,2 97,1 81,2 97,1 81,10 65,2 81,1 65,1 81,2 65,5 81,1 65,159 81,1 65,19 81,1 65,20
81,1 65,21 81,1 65,22 81,2 65,22 81,3 65,22 81,3 65,23 81,3 65,24 81,3 65,25 81,3 65,26 81,3
65,27 97,1 81,3 65,26 97,1 81,3 65,25 97,1 81,3 65,23 97,1 81,3 65,22 97,2 81,2 65,21 97,2 81,2
65,20 113,1 97,3 81,1 97,1 81,2 97,1 81,11 65,1 81,4 65,3 81,1 65,1 81,1 65,5 81,1 65,1 81,1
65,114 81,1 65,17 81,1 65,18 81,1 65,19 81,1 65,20 81,1 65,21 81,2 65,21 81,3 65,21 81,3 65,22
81,3 65,23 81,3 65,24 81,3 65,25 81,3 65,26 81,4 65,26 97,1 81,3 65,26 97,1 81,3 65,25 97,1 81,3
65,24 97,2 81,2 65,23 97,2 81,2 65,22 113,1 97,5 81,2 97,1 81,11 65,1 81,4 65,3 81,4 65,4 81,1
65,1 81,1 65,6 81,1 65,1 81,1 65,72 81,1 65,15 81,1 65,16 81,1 65,17 81,1 65,18 81,1 65,19 81,2
65,19 81,3 65,19 81,3 65,20 81,3 65,21 81,3 65,22 81,3 65,23 81,3 65,24 81,3 65,25 81,4 65,25
97,1 81,3 65,26 97,1 81,3 65,27 97,1 81,3 65,25 97,1 81,3 65,24 97,2 81,2 65,23 97,2 81,3 65,21
113,1 97,5 81,2 97,2 81,16 65,2 81,4 65,4 81,4 65,5 81,1 65,1 81,1 65,7 81,1 65,1 81,1 65,8 81,1
65,1 81,1 65,9 81,1 65,12 81,1 65,13 81,1 65,14 81,1 65,15 81,1 65,16 81,1 65,17 81,1 65,18 81,3
65,17 81,3 65,18 81,3 65,19 81,3 65,20 81,3 65,21 81,3 65,22 81,3 65,23 81,4 65,23 81,4 65,24
81,4 65,25 97,1 81,3 65,26 97,1 81,3 65,27 97,1 81,3 65,26 97,2 81,2 65,25 97,2 81,3 65,22 113,1
97,6 81,1 97,2 81,2 97,1 81,13 65,2 81,5 65,3 81,4 65,5 81,4 65,6 81,3 65,8 81,1 65,1 81,1 65,9
81,1 65,1 81,1 65,10 81,1 65,1 81,1 65,11 81,1 65,1 81,1 65,12 81,1 65,1 81,1 65,13 81,1 65,1
81,1 65,14 81,3 65,15 81,3 65,16 81,3 65,17 81,3 65,18 81,3 65,19 81,3 65,20 81,3 65,21 81,3
65,22 81,4 65,22 81,4 65,23 81,4 65,24 97,1 81,3 65,25 97,1 81,3 65,26 97,1 81,3 65,27 97,1 81,3
65,26 97,2 81,3 65,24 113,1 97,4 113,1 97,4 81,2 97,1 81,14 65,1 81,5 65,3 81,4 65,5 81,4 65,6
81,4 65,7 81,3 65,9 81,3 65,10 81,3 65,11 81,3 65,12 81,3 65,13 81,3 65,14 81,3 65,15 81,3 65,16
81,3 65,17 81,3 65,18 81,3 65,19 81,3 65,20 81,4 65,20 81,4 65,21 81,4 65,22 81,4 65,23 81,4
65,24 97,1 81,3 65,25 97,1 81,3 65,26 97,1 81,3 65,27 97,2 81,3 65,26 113,1 97,4 113,1 97,5 81,1
97,2 81,13 65,1 81,5 65,3 81,5 65,4 81,4 65,6 81,4 65,7 81,4 65,8 81,4 65,9 81,3 65,11 81,3
65,12 81,3 65,13 81,3 65,14 81,3 65,15 81,3 65,16 81,3 65,17 81,3 65,18 81,3 65,19 81,4 65,19
81,4 65,20 81,4 65,21 81,4 65,22 81,4 65,23 97,1 81,3 65,24 97,1 81,3 65,25 97,1 81,4 65,25 97,1
81,4 65,26 97,2 81,3 65,26 129,1 113,2 97,2 113,1 97,5 81,1 97,2 81,3 97,1 81,9 65,1 81,6 65,2
81,5 65,4 81,5 65,5 81,4 65,7 81,4 65,8 81,4 65,9 81,4 65,10 81,4 65,11 81,3 65,13 81,3 65,14
81,3 65,15 81,4 65,15 81,4 65,16 81,4 65,17 81,4 65,18 81,4 65,19 81,4 65,20 81,4 65,21 81,4
65,22 81,4 65,23 97,1 81,3 65,24 97,1 81,4 65,24 97,1 81,4 65,25 97,2 81,3 65,26 129,1 113,2
97,2 113,1 97,10 81,1 97,1 81,16 65,2 81,6 65,3 81,5 65,5 81,5 65,6 81,4 65,8 81,4 65,9 81,4
65,10 81,4 65,11 81,4 65,12 81,4 65,13 81,4 65,14 81,4 65,15 81,4 65,16 81,4 65,17 81,4 65,18
81,4 65,19 81,4 65,20 81,4 65,21 81,4 65,22 97,1 81,4 65,22 97,1 81,4 65,23 97,1 81,4 65,24 97,2
81,3 65,25 129,1 113,2 97,2 113,1 97,13 81,4 97,1 81,11 65,1 81,6 65,3 81,6 65,4 81,5 65,6 81,5
65,7 81,5 65,8 81,4 65,10 81,4 65,11 81,4 65,12 81,4 65,13 81,4 65,14 81,4 65,15 81,4 65,16 81,4
65,17 81,4 65,18 81,4 65,19 81,4 65,20 81,5 65,20 97,1 81,4 65,21 97,1 81,4 65,22 97,1 81,4
65,23 97,2 81,3 65,24 129,1 113,2 97,2 113,1 97,13 81,2 97,1 81,1 97,1 81,6 97,1 81,4 65,1 81,7
65,2 81,6 65,4 81,6 65,5 81,5 65,7 81,5 65,8 81,5 65,9 81,5 65,10 81,5 65,11 81,5 65,12 81,4
65,14 81,5 65,14 81,5 65,15 81,5 65,16 81,5 65,17 81,5 65,18 81,5 65,19 97,1 81,4 65,20 97,1
81,4 65,21 97,1 81,4 65,22 97,1 81,4 65,23 97,2 81,3 65,24 129,1 113,5 97,2 113,1 97,11 81,1
97,4 81,3 97,1 81,1 97,1 81,4 65,1 81,7 65,2 81,6 65,4 81,6 65,5 81,6 65,6 81,5 65,8 81,5 65,9
81,5 65,10 81,5 65,11 81,5 65,12 81,5 65,13 81,5 65,14 81,5 65,15 81,5 65,16 81,5 65,17 81,5
65,18 97,1 81,4 65,19 97,1 81,4 65,20 97,1 81,4 65,21 97,1 81,4 65,22 97,2 81,3 65,23 129,1
113,5 97,2 113,1 97,11 81,1 97,4 81,3 97,1 81,1 97,2 81,4 97,1 81,1 97,1 81,4 65,2 81,7 65,3
81,6 65,5 81,6 65,6 81,6 65,7 81,6 65,8 81,5 65,10 81,5 65,11 81,5 65,12 81,5 65,13 81,5 65,14
81,5 65,15 81,5 65,16 81,5 65,17 97,1 81,4 65,18 97,1 81,4 65,19 97,1 81,4 65,20 97,1 81,4 65,21
97,2 81,4 65,21 97,3 81,3 65,22 129,1 113,5 97,2 113,2 97,16 81,2 97,4 81,4 97,1 81,1 97,1 81,5
65,1 97,1 81,1 97,1 81,4 65,3 81,7 65,4 81,6 65,6 81,6 65,7 81,6 65,8 81,6 65,9 81,6 65,10 81,6
65,11 81,5 65,13 81,5 65,14 81,5 65,15 81,5 65,16 97,1 81,4 65,17 97,1 81,5 65,17 97,1 81,5
65,18 97,1 81,5 65,19 97,2 81,4 65,20 97,3 81,3 65,21 129,1 113,6 97,1 113,2 97,2 113,1 97,13
81,2 97,4 81,4 97,4 81,4 65,1 97,1 81,1 97,1 81,5 65,2 97,1 81,1 97,1 81,4 65,4 81,7 65,5 81,7
65,6 81,6 65,8 81,6 65,9 81,6 65,10 81,6 65,11 81,6 65,12 81,6 65,13 97,1 81,5 65,14 97,1 81,5
65,15 97,1 81,5 65,16 97,1 81,5 65,17 97,1 81,5 65,18 97,2 81,4 65,19 97,3 81,3 65,20 129,1
113,9 97,2 113,1 97,14 81,1 97,5 81,3 97,4 81,4 65,1 97,3 81,5 65,2 97,1 81,1 97,1 81,5 65,3
97,1 81,1 97,1 81,4 65,5 97,1 81,6 65,6 97,1 81,6 65,7 81,6 65,9 97,1 81,5 65,10 97,1 81,5 65,11
97,1 81,5 65,12 97,1 81,5 65,13 97,1 81,5 65,14 97,1 81,5 65,15 97,1 81,5 65,16 97,2 81,4 65,17
97,2 81,4 65,18 97,3 81,3 65,19 97,3 81,3 65,20 145,1 129,2 113,2 129,1 113,5 97,1 113,2 97,13
81,1 97,5 81,3 97,5 81,4 97,4 81,4 65,2 97,4 81,4 65,3 97,3 81,5 65,4 97,1 81,1 97,1 81,4 65,6
97,1 81,1 97,1 81,4 65,7 97,1 81,6 65,8 97,1 81,6 65,9 97,1 81,6 65,10 97,1 81,5 65,12 97,1 81,5
65,13 97,1 81,5 65,14 97,2 81,4 65,15 97,3 81,3 65,16 97,3 81,3 65,17 97,3 81,3 65,18 97,3 81,3
65,19 145,1 129,2 113,2 129,1 113,8 97,3 113,1 97,9 81,1 97,6 81,2 97,5 81,4 97,4 81,5 65,1 97,4
81,4 65,3 97,4 81,4 65,4 97,3 81,5 65,5 97,3 81,4 65,7 97,3 81,4 65,8 97,3 81,4 65,9 97,3 81,4
65,10 97,3 81,4 65,11 97,3 81,4 65,12 97,3 81,4 65,13 97,3 81,4 65,14 97,3 81,4 65,15 97,3 81,4
65,16 97,3 81,4 65,17 97,3 81,4 65,18 145,1 129,2 113,2 129,1 113,10 97,1 113,1 97,16 81,2 97,6
81,3 97,5 81,4 65,1 97,4 81,5 65,2 97,4 81,4 65,4 97,4 81,4 65,5 97,3 81,5 65,6 97,3 81,5 65,7
97,3 81,4 65,9 97,3 81,4 65,10 97,3 81,4 65,11 97,3 81,4 65,12 97,3 81,4 65,13 97,3 81,4 65,14
97,3 81,4 65,15 97,3 81,4 65,16 97,3 81,4 65,17 145,1 129,2 113,2 129,1 113,13 97,4 113,1 97,11
81,1 97,6 81,3 97,5 81,5 97,5 81,4 65,2 97,4 81,5 65,3 97,4 81,4 65,5 97,4 81,4 65,6 97,4 81,4
65,7 97,4 81,4 65,8 97,3 81,5 65,9 97,3 81,4 65,11 97,3 81,4 65,12 97,3 81,4 65,13 97,3 81,4
65,14 97,3 81,4 65,15 97,4 81,3 65,16 97,4 81,3 65,17 145,1 129,3 113,1 129,1 113,13 97,2 113,1
97,1 113,1 97,11 81,1 97,6 81,3 97,6 81,4 97,5 81,4 65,2 97,5 81,4 65,3 97,5 81,4 65,4 97,4 81,5
65,5 97,4 81,4 65,7 97,4 81,4 65,8 97,4 81,4 65,9 97,4 81,4 65,10 97,4 81,4 65,11 97,4 81,4
65,12 97,4 81,4 65,13 97,4 81,4 65,14 97,4 81,4 65,15 145,1 129,5 113,2 129,1 113,11 97,1 113,4
97,5 113,1 97,4 81,1 97,7 81,2 97,6 81,4 97,6 81,4 65,1 97,5 81,4 65,3 97,5 81,4 65,4 97,5 81,4
65,5 97,4 81,5 65,6 97,4 81,4 65,8 97,4 81,4 65,9 97,4 81,4 65,10 97,4 81,4 65,11 97,4 81,4
65,12 97,4 81,4 65,13 97,4 81,4 65,14 97,4 81,4 65,15 145,1 129,5 113,2 129,1 113,11 97,1 113,4
97,3 113,1 97,1 113,1 97,12 81,2 97,7 81,3 97,6 81,4 65,1 97,6 81,4 65,2 97,5 81,5 65,3 97,5
81,4 65,5 97,5 81,4 65,6 97,5 81,4 65,7 97,5 81,4 65,8 97,4 81,4 65,10 97,4 81,4 65,11 97,4 81,4
65,12 97,4 81,4 65,13 97,4 81,4 65,14 161,1 129,6 113,1 129,2 113,16 97,2 113,4 97,4 113,1 97,1
113,1 97,5 81,1 97,7 81,3 97,7 81,4 97,6 81,4 65,2 97,6 81,4 65,3 97,5 81,5 65,4 97,5 81,4 65,6
97,5 81,4 65,7 97,5 81,4 65,8 97,5 81,4 65,9 97,5 81,4 65,10 97,5 81,4 65,11 97,5 81,3 65,13
97,5 81,3 65,14 161,1 145,1 129,8 113,2 129,1 113,13 97,2 113,4 97,4 113,3 97,5 81,1 113,1 97,1
113,1 97,4 81,3 97,7 81,4 97,7 81,4 65,1 97,6 81,4 65,3 97,6 81,4 65,4 97,6 81,4 65,5 97,5 81,4
65,7 97,5 81,4 65,8 97,5 81,4 65,9 97,5 81,4 65,10 97,5 81,4 65,11 97,5 81,4 65,12 161,1 145,2
129,2 145,1 129,4 113,2 129,1 113,14 97,1 113,5 97,3 113,4 97,5 113,3 97,5 81,2 113,1 97,1 113,1
97,4 81,4 97,7 81,4 65,1 97,7 81,4 65,2 97,6 81,4 65,4 97,6 81,4 65,5 97,6 81,4 65,6 97,6 81,4
65,7 97,6 81,4 65,8 97,6 81,3 65,10 97,5 81,4 65,11 97,5 81,4 65,12 161,1 145,2 129,2 145,1
129,5 113,1 129,2 113,13 97,1 113,5 97,3 113,4 97,5 113,4 97,4 81,2 113,3 97,5 81,3 113,1 97,1
113,1 97,4 81,4 65,1 113,1 97,6 81,4 65,2 97,7 81,4 65,3 97,7 81,3 65,5 97,6 81,4 65,6 97,6 81,4
65,7 97,6 81,4 65,8 97,6 81,4 65,9 97,6 81,4 65,10 161,1 145,2 129,2 145,1 129,8 113,3 129,1
113,16 97,2 113,5 97,4 113,4 97,5 81,1 113,4 97,4 81,3 113,3 97,5 81,4 113,1 97,1 113,1 97,5
81,3 65,2 113,1 97,6 81,4 65,3 113,1 97,6 81,4 65,4 113,1 97,6 81,4 65,5 97,7 81,3 65,7 97,6
81,4 65,8 97,6 81,4 65,9 113,1 97,5 81,4 65,10 161,1 145,2 129,2 145,1 129,10 113,1 129,1 113,16
97,2 113,5 97,4 113,5 97,4 81,1 113,4 97,5 81,2 113,4 97,4 81,4 113,3 97,5 81,4 65,1 113,1 97,1
113,1 97,5 81,3 65,3 113,1 97,6 81,4 65,4 113,1 97,6 81,4 65,5 113,1 97,6 81,4 65,6 113,1 97,6
81,4 65,7 113,1 97,6 81,3 65,9 113,1 97,6 81,3 65,10 161,1 145,3 129,1 145,1 129,13 113,16 97,1
113,6 97,3 113,5 97,5 113,5 97,4 81,2 113,4 97,5 81,3 113,4 97,4 81,4 65,1 113,3 97,5 81,4 65,2
113,3 97,5 81,4 65,3 113,3 97,4 81,4 65,5 113,1 97,1 113,1 97,4 81,4 65,6 113,1 97,6 81,4 65,7
113,1 97,6 81,4 65,8 161,1 145,5 129,2 145,1 129,10 113,2 129,1 113,1 129,1 113,11 97,1 113,6
97,3 113,6 97,4 113,5 97,4 81,2 113,4 97,5 81,3 113,4 97,5 81,4 113,4 97,4 81,4 65,2 113,3 97,5
81,4 65,3 113,3 97,5 81,4 65,4 113,3 97,5 81,3 65,6 113,3 97,4 81,4 65,7 113,3 97,4 81,4 65,8
177,1 145,5 129,2 145,1 129,11 113,1 129,1 113,1 129,1 113,11 97,1 113,7 97,2 113,6 97,4 113,5
97,5 81,1 113,5 97,4 81,3 113,4 97,5 81,4 113,4 97,5 81,4 65,1 113,4 97,4 81,4 65,3 113,4 97,4
81,4 65,4 113,3 97,5 81,4 65,5 113,3 97,5 81,4 65,6 177,1 145,6 129,1 145,2 129,10 113,1 129,4
113,3 129,1 113,1 129,1 113,12 97,2 113,6 97,4 113,6 97,4 81,1 113,5 97,5 81,2 113,5 97,4 81,4
113,5 97,4 81,4 65,1 113,4 97,5 81,4 65,2 113,4 97,5 81,3 65,4 113,4 97,4 81,4 65,5 113,4 97,4
81,4 65,6 177,1 161,2 145,7 129,16 113,2 129,4 113,6 129,1 113,5 97,1 113,7 97,3 113,6 97,5
113,6 97,4 81,2 113,5 97,5 81,3 113,5 97,5 81,3 65,1 113,5 97,4 81,4 65,2 113,4 97,5 81,4 65,3
113,4 97,5 81,4 65,4 113,4 97,5 81,3 65,6 193,1 161,2 145,2 161,1 145,4 129,2 145,1 129,13 113,2
129,4 113,4 129,3 113,5 97,1 129,1 113,7 97,2 113,7 97,4 113,6 97,5 81,1 113,6 97,4 81,3 113,6
97,4 81,4 113,5 97,5 81,3 65,2 113,5 97,4 81,4 65,3 113,5 97,4 81,4 65,4 481,1 225,1 257,1 177,1
161,1 177,1 161,4 145,2 161,1 145,7 129,1 145,4 129,10 113,1 129,6 113,3 129,5 113,5 129,5 113,4
97,2 129,4 113,4 97,4 129,3 113,5 97,4 81,1 129,3 113,5 97,4 81,2 129,1 113,1 129,1 113,4 97,4
81,4 129,1 113,6 97,4 81,4 65,1 129,1 113,6 97,4 81,3 65,3 129,1 113,5 97,5 81,3 65,4 1,552
"""

FLOORS = {
    69: (
        4111091108, 4111091108, 4111091108, 4111091108, 4111091108, 4111091108, 4111091108,
        4111091108, 4111091108, 4111091108, 4111091108, 4111091108, 4111091108, 4111091108,
        4111091108, 4111091108, 4111091108, 4111091108, 4111091108, 4111091108, 4111091108,
        4111091108, 4111091108, 4111091108, 4111091108, 4111091108, 4111090499, 4111090499,
        4111090499, 4110678679, 4109885954, 4109043160, 4108415833, 4107573038, 4106730243,
        4105887449, 4105044654, 4104201859, 4103359064, 4102516270, 4101673475, 4100830680,
        4099987885, 4099145091, 4098302296, 4097459501, 4096616706, 4095352514, 4094109267,
        4093083504, 4092240710, 4090976518, 4089290928, 4087594115, 4085908525, 4084374724,
        4082689134, 4080112296, 4078426707, 4076490044, 4074804455, 4071344345, 4069658755,
        4066357917, 4064672327, 4060321352, 4058635763, 4054932043, 4053246454, 4048005844,
        4046320254, 4041236123, 4039550533, 4033410127, 4031724538, 4026232644, 4024547054,
        4017507916, 4015822326, 4008936645, 4007251055, 3999302755, 3997617165, 3990318596,
        3988633006, 3979775273, 3978089684, 3969610729, 3967925139, 3960132973, 3958447383,
        3950244355, 3948558765, 3939944874, 3938259284, 3929234530, 3927548941, 3918113325,
        3916427735, 3906581257, 3904895667, 3894638326, 3892952736, 3882284533, 3880598943,
        3869519877, 3867834288, 3856344359, 3854658770, 3842757979, 3841072389, 3828760736,
        3827075147, 3814352631, 3812667041, 3799533663, 3797848074, 3784303833, 3782618243,
        3768818520, 3766977551, 3753089863, 3750925996, 3736950343, 3734463578, 3720399961,
        3717590298, 3703438716, 3700306156, 3686066609, 3683127363
    ),
    68: (
        4345596844, 4336777485, 4328022902, 4319023303, 4309458734, 4300338258, 4290735505,
        4281132753, 4271530001, 4261927248, 4252169787, 4241991052, 4231975176, 4221395383,
        4210898757, 4200210587, 4189330873, 4178466365, 4167637730, 4156430989, 4145054998,
        4133547870, 4121703424, 4109376911, 4097673174, 4085271110, 4073229234, 4060847200,
        4048460827, 4035579102, 4023415517, 4010017403, 3997130743, 3983611435, 3970317776,
        3956666275, 3943555961, 3929688656, 3916804537, 3902626229, 3888926252, 3875027887,
        3861812330, 3847683321, 3834332121, 3820259660, 3806663188, 3792448769, 3778819248,
        3764534538, 3750829555, 3736663546, 3723057628, 3708915882, 3695446948, 3681400963,
        3667986465, 3654105613, 3640972989, 3627809648, 3614937873, 3602066099, 3589194324,
        3576322550, 3563240077, 3549448890, 3535083070
    ),
    67: (
        4451149428, 4438804425, 4426691130, 4414830296, 4402944228, 4391244985, 4379553352,
        4368582127, 4359553537, 4351143502, 4342996533, 4334965909, 4327115330, 4319299443,
        4311339883, 4302931658, 4294162933, 4285394208, 4276625483, 4267643391, 4257900364,
        4248157336, 4238414308, 4228671281, 4218089701, 4207372370, 4196655040, 4185937709,
        4174682627, 4163118076, 4151426443, 4139734809, 4128043176, 4116351543, 4103736901,
        4091070965, 4078405030, 4065739094, 4052995210, 4039354972, 4025714733, 4012074494,
        3998434256, 3984324022, 3970683783, 3956758160, 3942143619, 3927529077, 3912914536,
        3897967385, 3882378541, 3866789697, 3851200853, 3835444626, 3819666001, 3803102854,
        3786539707, 3769976560, 3753288108, 3735750658, 3718213209, 3700675759, 3682713097,
        3664201344, 3645689592, 3626953132, 3607467077, 3587372082
    ),
    66: (
        4628125907, 4608568212, 4589434664, 4561636701, 4540868559, 4521233141, 4502596815,
        4486016809, 4470424922, 4455849387, 4441123232, 4425741995, 4409263697, 4392033179,
        4374145276, 4355574868, 4335695175, 4315768385, 4295270416, 4274020228, 4251673998,
        4228916457, 4220120177, 4197339568, 4173920038, 4149933261, 4125194266, 4099495587,
        4073445364, 4046300835, 4073446972, 4049076250, 4023953309, 4017788742, 3992943519,
        3967911775, 3942487246, 3916849114, 3922156563, 3896613162, 3871031232, 3844703565,
        3817852577, 3790463410, 3762631305, 3734046982, 3705377850, 3676041307, 3646102379,
        3616013617, 3585924855, 3555836093, 3525747331, 3525847331, 3525847331, 3659626323,
        3633298656, 3606237058, 3579157172, 3551325067, 3523348725, 3494764401, 3465853865,
        3436517322, 3406651494, 3376562732, 3346473971, 3316385209, 3286296447
    ),
    65: (
        4636000000, 4622891897, 4606343078, 4588889479, 4570672936, 4551662938, 4532355983,
        4511959939, 4497051752, 4483188362, 4468714895, 4452942665, 4437020696, 4419719657,
        4401907205, 4382817034, 4363384708, 4343767974, 4323168635, 4302813487, 4281133047,
        4259381379, 4276330963, 4254164008, 4231244834, 4231450974, 4209091769, 4186088362,
        4162380820, 4138409714, 4113686390, 4141252525, 4118066957, 4094748167, 4070677157,
        4046606148, 4021861091, 3996858193, 3971282745, 3945030854, 3918701012, 3891621126,
        3864127053, 3836156057, 3807571733, 3778712553, 3749376107, 3719991817, 3689903055,
        3659814293, 3629725532, 3599636770, 3569548008, 3539459246, 3509370484, 3479281722,
        3449192960, 3419104199, 3389015437, 3358926675, 3328837913, 3298749151, 3268660389,
        3238571628, 3208482866, 3178394104, 3148305342, 3118216580, 3088127818, 3058039056
    ),
    64: (
        4636000000, 4612406943, 4592043419, 4571583061, 4550495715, 4529061054, 4516766484,
        4507242869, 4497499842, 4487056123, 4476338793, 4465129884, 4453801741, 4442110108,
        4430418475, 4417806870, 4405140934, 4391648681, 4378008443, 4363610852, 4348996310,
        4333882917, 4318294073, 4302532450, 4286781729, 4270282141, 4253718994, 4236974771,
        4219437322, 4201899872, 4183856157, 4165344405, 4146648729, 4127162674, 4107676618,
        4087919223, 4067458865, 4046998507, 4026053739, 4004619078, 3983184417, 3960868417,
        3938459453, 3915671308, 3892288042, 3868902781, 3845471929, 3821134466, 3796776896,
        3771849922, 3746518050, 3721186178, 3694933105, 3668626931, 3642005349, 3614724872,
        3587444394, 3559309896, 3531055115, 3502429000, 3473199917, 3443970834, 3414741751,
        3385512668, 3356283585, 3327054502, 3297825419, 3268596336, 3239367253, 3210138170,
        3180909087
    ),
    63: (
        4636000000, 4603301551, 4586723235, 4576236187, 4558493050, 4549298926, 4540104801,
        4530910676, 4521716551, 4512522427, 4503328302, 4494133455, 4484019918, 4474578632,
        4464465094, 4454499314, 4444385777, 4434860874, 4431183224, 4427505574, 4423310109,
        4418713046, 4414115984, 4409518922, 4404921859, 4400324797, 4395727735, 4391130672,
        4385666834, 4380150359, 4374633884, 4369117410, 4363600935, 4358084460, 4352567985,
        4347051510, 4340988479, 4334552591, 4328116704, 4321680817, 4315244930, 4308809042,
        4302373155, 4295937268, 4289459121, 4282103821, 4274748521, 4267393222, 4260037922,
        4252682622, 4245327322, 4237972023, 4230616723, 4222397923, 4214123211, 4205848499,
        4197573786, 4189299074, 4181024362, 4172749650, 4164157854, 4154963729, 4145769604,
        4136575480, 4127381355, 4118187230, 4108993106, 4099798981, 4090553553, 4080440016,
        4070326479, 4059465919
    ),
}


def prices_to_try():
    for item in PLAN.split():
        code, count = map(int, item.split(","))
        assert code and count > 0
        for _ in range(count):
            yield code


schedule = prices_to_try()


def sharp(p, m, e, f, free, width, scores, floor):
    # Include the case of at most one positive direction.
    best = max(ordered(p, m, 0)[e], floor)
    s0, s1, s2 = map(max, scores)
    pair = e * weight(p, 2)
    # Base 100 digits from low to high: outgoing numerator,
    # incoming numerator, lower bound on forbidden endpoints.
    rate = 0
    if p == 64:
        rate = boost(e)
    if p == 65:
        rate = boost(f) * 100 + up(e) + 10000 * (f if boost(f) > 32 else 0)
    if p == 66:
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
            p, m, e, width + 10 * (p == 65 and not rough and not (f <= 21 and e > 37)),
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
    if f and not 63 <= p <= 69:
        return general(p)
    width = (5 if p == 69 else 3) if f else 1
    best = 0
    if p in FLOORS and f < len(FLOORS[p]):
        best = FLOORS[p][f] * comb(N, 67) * factorial(m) // 10**11
    for e in [0, *range(min(m, comb(m, 2) - f), 0, -1)]:
        pairs = e * weight(p, 2)
        if m == 3:
            best = max(best, pairs)
            continue
        free = general(p + 1, e if p <= 67 else e + f)
        scores = [[adjmax(p, m, g, j) if g or j else free for j in range(width)] for g in range(3)]
        value = pairs + allocation(m, e, f, False, scores)
        if value > best and 62 <= p <= 69 and e >= 3:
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
    assert tuple(TRANSFER) == tuple(range(62, 68))
    assert all(0 < x <= 32 for x in TRANSFER.values())
    assert all(32 <= boost(e) <= 64 and 25 <= up(e) <= 64 for e in range(N + 1))
    for p in TRANSFER:
        assert all(weight(p + 2, s) % 32 == 0 for s in range(2, N - p - 2))
    endpoints()
    # Compute each retained layer once. Release its auxiliary tables before
    # entering the next layer. No general child returns to a smaller depth.
    for p in reversed(range(63, 70)):
        top = N - p if p < 69 else 2 * (N - p)
        for f in range(top + 1):
            general(p, f)
            if p in (65, 66) and f in (8, 16, 24, 32, 40, 48, 58):
                ranked.cache_clear()
                charge_at.cache_clear()
        for fn in (by_degree, ranked, charge_at, limited, score_grid):
            fn.cache_clear()
    total = general(0)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )


    assert next(schedule, None) is None
    assert total * 125 == 8682609682152185271611071243095281697297 * factorial(N)
    assert cases == (
        69460877457217482172888569944762253578,
        30041895453010026810257832263995892678,
        17092494209990840695737636524296617511,
    )
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 305 * 10**21 <= lo == 317530874742690931015680 <= hi
    assert lo**24 > 15120**N
    sperner = comb(N, N // 2)
    assert sperner == 1498293301493043187508381577755872596600
    assert 46359999999 * sperner < 10**12 * hi < 46360000000 * sperner
    assert 2000 * hi < 93 * sperner
    print(json.dumps({"interval": [str(lo), str(hi)]}))
