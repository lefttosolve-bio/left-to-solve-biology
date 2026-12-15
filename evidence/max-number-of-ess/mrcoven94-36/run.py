"""Exact finite ESS bounds for 35 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from itertools import combinations
from math import comb, factorial

N = 35
M = 1000000
COLUMNS = (7, 7, 7, 11, 11, 13, 13, 14, 14, 15, 15)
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


def assignments(masks):
    # Bits mark the masks already used in earlier labelled columns.
    assert len(set(masks)) == 7 and len(masks) == 11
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
    # Each row has two distinguishable copies of its singleton.
    result, rem = divmod(dp.get(2047, 0), 2**4)
    assert rem == 0
    return result


def expand(tree, seen):
    # Split the columns into two groups. Match partial assignments by
    # multiplicities, treating the two copies of each singleton alike.
    masks = BITS + tree
    choices = []
    for c, allowed in enumerate(COLUMNS):
        rows = [b for b in BITS if b & allowed]
        offset = sum(mask.bit_count() for mask in COLUMNS[:c])
        options = []
        for i, mask in enumerate(masks):
            if mask & allowed == mask:
                bits = sum(1 << (offset + j) for j, b in enumerate(rows) if b & mask)
                options.append((i, bits))
        choices.append(options)
    target = [2] * 4 + [1] * 3

    def parts(c, end, left, bits):
        if c == end:
            yield tuple(left), bits
            return
        for i, add in choices[c]:
            if left[i]:
                left[i] -= 1
                yield from parts(c + 1, end, left, bits | add)
                left[i] += 1

    prefixes = {}
    for need, bits in parts(0, 5, target.copy(), 0):
        prefixes.setdefault(need, []).append(bits)
    start = len(seen)
    for left, suffix in parts(5, 11, target.copy(), 0):
        used = tuple(x - y for x, y in zip(target, left))
        for prefix in prefixes.get(used, ()):
            support = prefix | suffix
            assert 0 < support < (1 << N) and support.bit_count() == 14
            seen.add(support)
    return len(seen) - start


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
    # A uniform-margin comparison distribution in units of 1/264.
    y = (
        ((8, 8, 8, 0),) * 3
        + ((7, 7, 0, 10),) * 2
        + ((7, 0, 7, 10),) * 2
        + ((0, 7, 7, 10),) * 2
        + ((7, 7, 7, 3),) * 2
    )
    assert tuple(sum(b for b, x in zip(BITS, col) if x) for col in y) == COLUMNS
    assert all(sum(col) == 24 and min(col) >= 0 for col in y)
    assert all(sum(row) == 66 for row in zip(*y))
    for c in range(10):
        perm = [i + 4 * ((i // 4 == c) - (i // 4 == c + 1)) for i in range(44)]
        assert sorted(perm) == list(range(44))
        assert all(
            full[i][j] == full[perm[i]][perm[j]] for i in range(44) for j in range(44)
        )
    seen = set()
    counts = []
    for tree in trees():
        masks = BITS + BITS + tree
        verify(full, masks)
        counts.append(assignments(masks))
        assert expand(tree, seen) == counts[-1]
    assert sorted(counts) == [54984] + [75468] * 6 + [84492] * 3 + [90966] * 6
    assert sum(counts) == len(seen) == 1307064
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
            # The first large member can charge all its subsets to first
            # occurrences or unused slots. Reverse for the last member.
            excess = min(
                sum(t * units(s, 0, r) for r, t in cost.items()) - 2 * weight(p, s)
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
def sharp(p, m, e, f):
    # At most one positive direction gives an order immediately.
    best = ordered(p, m, 0)[e]
    z = weight(p + 1, 2)
    J = range(min(f, 2) + 1)
    rows = [[ordered(p + 1, m - 1 - g - j, g) for j in J] for g in range(3)]
    X = [max(general(p + 1, m - 1 - j, max(0, max(e, f) - 2 * j))) for j in J]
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
            bids.append((t, u, v, x, 2 * f * w))
    for a, b, c, limit in limits(m, e):
        val = min(t * limit + a * u + b * v + c * x - cost for t, u, v, x, cost in bids)
        best = max(best, e * weight(p, 2) + val)
    return best


@cache
def general(p, m, f=0):
    if m < 2 or p >= N - 2:
        return (0,)
    if f and p not in (15, 16, 17):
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
        if 14 <= p <= 18 and m == N - p and e >= 3:
            best = min(best, sharp(p, m, e, f) - pairs)
        out.append(pairs + best)
    return tuple(out) or (0,)


def upper():
    total = max(general(0, N))
    assert 2470 * total == 2061651875913 * factorial(N)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert cases == (834676872, 82669303, 49180304)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 1300000 < lo <= hi and comb(N, 17) == 4537567650
    assert 1000 * hi <= 184 * comb(N, 17)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
