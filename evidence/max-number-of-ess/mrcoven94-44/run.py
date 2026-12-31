"""Exact finite ESS bounds for 43 strategies."""

if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from itertools import combinations
from math import comb, factorial

N = 43
M = 1400000
COLUMNS = (7, 7) + (11,) * 3 + (13,) * 3 + (14,) * 5 + (15,)
BITS = (1, 2, 4, 8)


def matrix(cells):
    return tuple(
        tuple(
            int(i == j)
            - M * ((i % 4 == j % 4) + (i // 4 == j // 4))
            + (M // 14) * ((i % 4 >= 1) + (j % 4 >= 1))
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


def assignments(tree):
    # Each state is a tuple of counts still to place.
    masks = BITS + tree
    assert len(set(masks)) == 7
    dp = {(2, 3, 3, 3, 1, 1, 1): 1}
    for col in COLUMNS:
        nxt = {}
        for i, mask in enumerate(masks):
            if col & mask != mask:
                continue
            for left, count in dp.items():
                if left[i]:
                    key = left[:i] + (left[i] - 1,) + left[i + 1:]
                    nxt[key] = nxt.get(key, 0) + count
        dp = nxt
    return dp.get((0,) * 7, 0)


def lower():
    keep = [i for i in range(56) if COLUMNS[i // 4] & BITS[i % 4]]
    A = matrix(keep)
    full = matrix(range(56))
    assert len(keep) == len(set(keep)) == N
    assert len(A) == N and A == tuple(zip(*A))
    assert all(type(x) is int for row in A for x in row)
    assert all(
        A[i][j] == full[u][v] for i, u in enumerate(keep) for j, v in enumerate(keep)
    )
    assert M % 14 == 0 and M >= 1100**2 and 18 * 56 < 1100
    assert all((d + 1) * (4400 - 56) > 1100 * (4 * d + 3) + 56 for d in (2, 3))
    # Comparison distribution in units of 1/168.
    y = (
        ((4, 4, 4, 0),) * 2
        + ((4, 4, 0, 4),) * 3
        + ((4, 0, 4, 4),) * 3
        + ((0, 4, 4, 4),) * 5
        + ((1, 5, 5, 1),)
    )
    assert len(y) == len(COLUMNS) == 14 and all(len(col) == 4 for col in y)
    assert tuple(sum(b for b, x in zip(BITS, col) if x) for col in y) == COLUMNS
    assert all(sum(col) == 12 and min(col) >= 0 for col in y)
    assert tuple(map(sum, zip(*y))) == (33, 45, 45, 45)
    for c in range(13):
        perm = [i + 4 * ((i // 4 == c) - (i // 4 == c + 1)) for i in range(56)]
        assert sorted(perm) == list(range(56))
        assert all(
            full[i][j] == full[perm[i]][perm[j]] for i in range(56) for j in range(56)
        )
    counts = {}
    for tree in trees():
        masks = BITS + BITS + (2, 4, 8) + tree
        verify(full, masks)
        assert tree not in counts
        counts[tree] = assignments(tree)
    assert len(counts) == 16
    assert sorted(counts.values()) == sorted(
        [1641780, 1701360, 1928400, 1983540, 2155380, 2442000, 2540820] * 2
        + [1140300, 2756760]
    )
    assert sum(counts.values()) == 32683620
    return sum(counts.values())


def verify(A, masks):
    n = len(A)
    s = [i for i in range(n) if masks[i // 4] & BITS[i % 4]]
    assert len(s) == 17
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
    low = max(0, 2 * e - m)
    high = e - int(e > 0 and (forest or e <= 2))
    if not f:
        a, b, c = (row[0] for row in scores)
        slope = a - 2 * b + c
        return (m - 2 * e) * a + 2 * e * b + max(low * slope, high * slope)
    # Each rational slope gives an independent incidence bound.
    prices = {(0, 1)}
    for row in scores:
        for i, j in combinations(range(len(row)), 2):
            prices.add((row[j] - row[i], j - i))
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
                # Complementary binomial coefficients make the
                # most balanced split cheapest at every subset size.
                a = s // 2
                c = units(s, a, r)
                v = 2 * weight(p, s) - sum(
                    y * units(s, a, i) for i, y in cost.items()
                )
                t = max(t, (v + c - 1) // c)
        assert t >= 0
        cost[r] = t
    for s in range(3, cap + 1):
        assert sum(t * units(s, s // 2, i) for i, t in cost.items()) >= 2 * weight(p, s)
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
def profiles(m, e, a):
    # a leaves, b vertices of degree two, c isolates.
    b = e - a // 2
    c = m - a - b
    out = set()
    for h in range(a + b + 1):
        pos = a + b - h
        if min(2 * pos, pos + b) < e:
            continue
        # A tight prefix of length k >= a exhausts the degrees of
        # its neighbors and uses all leaves. No two can be consecutive.
        first = max(2, a)
        allowed = (1 << max(0, h - first + 1)) - 1
        excluded = pos - 1 + a // 2 - first
        if excluded >= 0:
            allowed &= ~(1 << excluded)
        for mask in range(allowed + 1):
            if mask & ~allowed or mask & (mask >> 1):
                continue
            # Adding another allowed tight prefix can only raise caps.
            if allowed & ~(mask | (mask >> 1) | (mask << 1)):
                continue
            needs = []
            for k in range(1, h + 1):
                if k < first:
                    n = 2 if not a else (k + 1) // 2
                else:
                    tight = (mask >> (k - first)) & 1
                    n = k - a // 2 + 1 - tight
                needs.append(n)
            if needs and needs[-1] > pos:
                continue
            caps = [max(0, m - 2 - n) for n in needs]
            caps += [
                max(0, c - 1 + sum(n < r for n in needs))
                for r in range(1, pos + 1)
            ]
            assert len(caps) == a + b and 0 <= min(caps) <= max(caps) < m
            out.add(tuple(sorted(caps)))
    assert out
    return tuple(out)


@cache
def rank_scores(p, m, width, leaves):
    z = weight(p + 1, 2)
    rows = [[ordered(p + 1, m - 1 - g - j, g) for j in range(width)] for g in (1, 2)]
    out = []
    for i in ((12, 14, 10, 16, 11, 13, 15, 17, 18) if width > 1 else (0,)):
        w = i * z // 20
        t = 3 * z // 5 if leaves else z
        v = []
        for group in rows:
            # Maximize over j at fixed pair count k, then over k at each cap.
            by_count = [0] * m
            for j, row in enumerate(group):
                for k, value in enumerate(row):
                    by_count[k] = max(by_count[k], value + j * w)
            for r in range(m - 2, -1, -1):
                by_count[r] = max(by_count[r], by_count[r + 1] - t)
            for r in range(1, m):
                by_count[r] = max(by_count[r], by_count[r - 1])
            v.append(by_count)
        out.append((v[1], [x - y for x, y in zip(*v)], w, t))
    return out


@cache
def charges(p, m, e, a, width, idx):
    # Allow the a leaves to occupy whichever ranks are most expensive.
    v, delta, w, t = rank_scores(p, m, width, a > 0)[idx]
    best = 0
    for cap in profiles(m, e, a):
        val = sum(v[k] for k in cap)
        if a:
            val += sum(sorted((delta[k] for k in cap), reverse=True)[:a])
        best = max(best, val)
    return best + 3 * a * t, w, t


@cache
def sharp(p, m, e, f):
    best = ordered(p, m, 0)[e]
    J = range(min(f, 2) + 1)
    X = [general(p + 1, m - 1 - j, max(0, max(e, f) - 2 * j)) for j in J]
    Y = [max(ordered(p + 1, m - 1 - j, 0)) for j in J]
    # Relax the degree sum to skip cases that cannot raise this bound.
    plain = [max(max(ordered(p + 1, m - 1 - g - j, g)) for j in J) for g in (1, 2)]
    for a in range(0, 2 * min(e, m - e) + 1, 2):
        c = m - e - a // 2
        loose = a * plain[0] + (e - a // 2) * plain[1] + c * max(X)
        if e * weight(p, 2) + loose <= best:
            continue
        val = loose
        for idx in range(len(rank_scores(p, m, len(X), a > 0))):
            charge, w, t = charges(p, m, e, a, len(X), idx)
            isolate = max(w * j + max(X[j], Y[j] + 4 * t) for j in J)
            val = min(val, charge + c * isolate - 2 * f * w)
            if e * weight(p, 2) + val <= best:
                break
        best = max(best, e * weight(p, 2) + val)
    return best


@cache
def general(p, m, f=0):
    if m < 2 or p >= N - 2:
        return 0
    if f and p not in (19, 20, 21):
        return general(p, m)
    best = 0
    for e in reversed(range(min(m, comb(m, 2) - f) + 1)):
        pairs = e * weight(p, 2)
        if m < 3 or (m == 3 and e + f) or p == N - 3:
            best = max(best, pairs)
            continue
        scores = []
        for g in range(3):
            row = []
            for j in range(min(f, 2, m - 1 - g) + 1):
                a = m - 1 - g - j
                if g:
                    child = max(ordered(p + 1, a, g))
                else:
                    keep = max(0, max(e, f) - 2 * j)
                    child = general(p + 1, a, keep)
                row.append(child)
            scores.append(row)
        bound = pairs + allocation(m, e, f, False, scores)
        if bound > best and 18 <= p <= 22 and m >= N - p - 2 and e >= 3:
            bound = min(bound, sharp(p, m, e, f))
        best = max(best, bound)
    return best


def upper():
    total = general(0, N)
    cases = (total // factorial(N),) + tuple(
        j + max(ordered(0, N - j, j)) // factorial(N) for j in (1, 2)
    )
    assert 205931880 * total == 32571053268316195217 * factorial(N)
    assert cases == (158164210749, 5827506580, 3776521037)
    return max(1, *cases)


if __name__ == "__main__":
    lo, hi = lower(), upper()
    assert 32000000 <= lo <= hi and lo**24 > 15120**N
    assert comb(N, 21) == 1052049481860
    assert 1000000 * hi <= 150340 * comb(N, 21)
    print(json.dumps({"interval": [str(lo), str(hi)]}))
