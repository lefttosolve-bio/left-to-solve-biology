"""Finite certificate for the maximum ESS count at order 27."""

if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from itertools import (
    combinations,
    combinations_with_replacement,
    pairwise,
    permutations,
)
from math import comb, factorial, gcd

N = 27


def payoff(i, j):
    if i == j:
        return 0
    if i // 4 == j // 4 or i % 4 == j % 4:
        return 49
    return 100


A = tuple(tuple(payoff(i, j) for j in range(N)) for i in range(N))


def representatives():
    # Six complete columns and the last column with row 3 removed.
    # All columns are nonempty and at most three edges are extra.
    singles = (1, 2, 4, 8)
    multiple = tuple(v for v in range(1, 16) if v.bit_count() >= 2)
    for last in range(1, 8):
        for count in range(5 - last.bit_count()):
            for multi in combinations_with_replacement(multiple, count):
                if sum(v.bit_count() - 1 for v in multi) > 4 - last.bit_count():
                    continue
                for rest in combinations_with_replacement(singles, 6 - count):
                    columns = rest + multi + (last,)
                    union = 0
                    for v in columns:
                        union |= v
                    if union == 15:
                        yield columns


def lower():
    assert len(A) == N and all(len(r) == N for r in A)
    assert all(type(v) is int for r in A for v in r)
    assert A == tuple(zip(*A))
    # Additional symmetry permutes rows 0,1,2 and fixes row 3.
    maps = [
        tuple(sum(1 << perm[i] for i in range(4) if v & (1 << i)) for v in range(16))
        for order in permutations(range(3))
        for perm in (order + (3,),)
    ]
    tested = {}
    solves = 0
    seen = set()
    cases = 0
    good = 0
    for columns in representatives():
        cases += 1
        mask = sum(v << (4 * i) for i, v in enumerate(columns))
        # Remember the result for every row relabeling and column multiset.
        key = (columns[-1], tuple(sorted(columns[:-1])))
        if key not in tested:
            solves += 1
            passed = verify(mask)
            for perm in maps:
                image = (
                    perm[columns[-1]],
                    tuple(sorted(perm[v] for v in columns[:-1])),
                )
                tested[image] = passed
        if tested[key]:
            assert mask.bit_count() == 10
            good += 1
            orbit = {
                sum(v << (4 * i) for i, v in enumerate(order + (columns[-1],)))
                for order in permutations(columns[:-1])
            }
            assert seen.isdisjoint(orbit)
            seen.update(orbit)
    assert (cases, good, len(seen)) == (10565, 72, 51840)
    assert len(tested) == cases
    assert solves == 1898
    return len(seen)


def verify(mask):
    assert 0 < mask < (1 << N)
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
        if pivot <= 0:
            return False  # Curvature fails on this face.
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
    if any(z[j] <= 0 for j in s) or z[b] <= 0:
        return False
    assert all((z[i] > 0) == bool(mask & (1 << i)) for i in range(N))
    s.append(b)
    pay = [sum(row[j] * z[j] for j in s) for row in A]
    for i, value in enumerate(pay):
        if z[i]:
            assert value == pay[b]
        elif value > pay[b]:
            return False
    # No remaining candidate has an inactive tie.
    assert all(z[i] or value < pay[b] for i, value in enumerate(pay))
    return True


@cache
def weight(p, s):
    assert 0 < s < N - p
    return factorial(N) // factorial(p + s) * factorial(s)


def allocation(m, e, f, forest, scores):
    # Common price per forbidden incidence. Only candidate chord slopes
    # of the three rows are needed for the bound we use.
    prices = {(0, 1)}
    for row in scores:
        hull = []
        for j, y in enumerate(row):
            while len(hull) >= 2:
                a, b = hull[-2:]
                if (row[b] - row[a]) * (j - b) > (y - row[b]) * (b - a):
                    break
                hull.pop()
            hull.append(j)
        for a, b in pairwise(hull):
            prices.add((row[b] - row[a], b - a))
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
def path_limit(p, f):
    # A spanning path on eight vertices has just five independent four-sets.
    choices = [
        q for q in combinations(range(8), 4) if all(i + 1 < j for i, j in pairwise(q))
    ]
    assert len(choices) == 5
    free = 21 - f
    assert 5 <= free <= 13
    assert all(
        len({pair for s in sets for pair in combinations(s, 2)}) > free
        for sets in combinations(choices, 4)
    )
    # One four-set already consumes more than the available remainder.
    assert 14 - free > (2 * free - 8) % 3
    assert 3 * weight(p, 4) < weight(p, 3)
    return ((2 * free - 8) // 3) * weight(p, 3)


@cache
def thirteen(f):
    # G is a path. The union has total degree 44, 46 or 48, maximum four
    # and minimum one. Track neighbor deficits and triples jointly.
    deficit = 28 - 2 * f
    assert deficit in (4, 6, 8)
    rows = {}
    for d in (1, 2, 3, 4):
        a = 12 - d
        data = []
        for saved in range(deficit + 1):
            left = 12 + f - 4 * d + saved
            if left > 2 * a:
                break
            row = by_edges(13, a, left, 4, True)
            other = by_edges(13, a, 12 - 2 * d, 2, True)
            for k, value in enumerate(map(min, row, other)):
                data.append((saved, k, value))
        rows[d] = data

    @cache
    def combine(degrees):
        if not degrees:
            return {(0, 0): 0}
        out = {}
        for (s, t), v in combine(degrees[1:]).items():
            for saved, k, extra in rows[degrees[0]]:
                pair = s + saved, (t + k) % 3
                if pair[0] <= 3 * deficit and v + extra > out.get(pair, -1):
                    out[pair] = v + extra
        return out

    best = 0
    for small in combinations_with_replacement((1, 2, 3, 4), 8):
        if sum(4 - d for d in small) != deficit:
            continue
        degrees = small + (4,) * (13 - len(small))
        target = sum(d * (4 - d) for d in degrees)
        for (s, t), v in combine(degrees).items():
            if s == target and t == 0:
                best = max(best, v)
    return best


@cache
def by_edges(p, m, f=0, D=2, forest=False):
    if m < 2 or p >= N - 2:
        return (0,)
    if f and (m >= 17 or not 11 <= p <= 15 or (D == 4 and p not in (13, 15))):
        return by_edges(p, m, 0, 2, forest)
    # Each entry includes the weight of its e pairs. F is disjoint
    # from the pairs and has degree at most D.
    bounds = []
    cap = min(D + 2 if f else 2, m - 1)
    for e in range(min(m - forest, comb(m, 2) - f, cap * m // 2 - f) + 1):
        alpha = min(
            N - 1 - p,
            m - (e + 1) // 2,
            m - (f + D - 1) // D,
            m - (e + f + cap - 1) // cap,
        )
        if alpha < 3:
            bounds.append(e * weight(p, 2))
            continue
        # Link bounds indexed by union degree. A positive pair degree
        # forces the next pair graph to be a forest.
        normal, forced = [], []
        for d in range(cap + 1):
            a = m - 1 - d
            keep = max(0, e - 2 * d, f - 2 * d if D == 2 else 0)
            both = e + f - cap * d
            for force, row in ((False, normal), (True, forced)):
                u = max(by_edges(p + 1, a, keep, 2, force))
                if both > keep and a <= 10 and cap <= 4:
                    u = min(u, max(by_edges(p + 1, a, both, cap, force)))
                row.append(u)
        h = min(f, D) + 1
        scores = (normal[:h], forced[1 : 1 + h], forced[2 : 2 + h])
        best = allocation(m, e, f, forest, scores)
        if (
            m == 8
            and e == 7
            and forest
            and D == 4
            and 8 <= f <= 16
            and 10 <= p <= N - 5
        ):
            best = min(best, path_limit(p, f))
        if (p, m, e, D, forest) == (12, 13, 12, 2, True) and f in (10, 11, 12):
            best = min(best, thirteen(f))
        step = gcd(*(weight(p, s) for s in range(3, alpha + 1)))
        bounds.append(e * weight(p, 2) + best - best % step)
    if f and bounds:
        return tuple(map(min, bounds, by_edges(p, m, 0, 2, forest)))
    return tuple(bounds) or (0,)


def upper():
    cases = tuple(
        j + max(by_edges(0, N - j, 0, 2, j > 0)) // factorial(N) for j in range(3)
    )
    assert cases == (6358547, 3346757, 1828998)
    return max(1, *cases)


def main():
    lo = lower()
    hi = upper()
    assert lo**24 > 15120**27
    assert lo <= hi < comb(27, 13)
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
