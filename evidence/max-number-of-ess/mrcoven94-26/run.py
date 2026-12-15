"""Exact count certificate for 10 strategies and a universal upper bound."""

if not __debug__:
    raise SystemExit(1)

from functools import cache
from math import comb, factorial
import json

N = 10


# Bomze, Schachinger and Ullrich, Table 1. Index by cyclic distance.
ROW = (0, 13, 19, 25, 7, 5)
A = tuple(tuple(ROW[min(abs(i-j), N-abs(i-j))] for j in range(N))
          for i in range(N))


def verify(mask):
    assert 0 < mask < (1 << N)
    s = [j for j in range(N) if mask & (1 << j)]
    b = s.pop()
    # Tangent coordinates relative to e_b. Augment -E' A E by E' A e_b.
    rows = [[A[i][b] - A[b][b] + A[b][j] - A[i][j] for j in s]
            + [A[i][b] - A[b][b]] for i in s]
    size = len(s)
    # Bareiss elimination. The current diagonal pivot is a leading minor.
    det = 1
    for k, pivot_row in enumerate(rows):
        pivot = pivot_row[k]
        if pivot <= 0:
            return False  # Curvature fails on this face.
        # Symmetry supplies the multiplier from the upper triangle.
        # Update that triangle and the augmented column only.
        for i in range(k+1, size):
            row = rows[i]
            factor = pivot_row[i]
            for j in range(i, size+1):
                row[j], rem = divmod(pivot * row[j] - factor * pivot_row[j], det)
                assert rem == 0
        det = pivot

    # Recover det times the stationary distribution.
    z = [0] * N
    for k in reversed(range(size)):
        row = rows[k]
        rhs = det * row[-1] - sum(row[j] * z[s[j]] for j in range(k+1, size))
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
def weight(p, size):
    assert 0 < size < N-p
    return (factorial(N) // factorial(p+size)) * factorial(size)


@cache
def degree_lists(m, total, cap, budget):
    # Nonincreasing, with sum(max(0,d-2)) <= budget.
    if m == 0:
        return ((),) if total == 0 else ()
    return tuple((d,)+tail
                 for d in range((total+m-1)//m, min(cap, total, budget+2)+1)
                 for tail in degree_lists(m-1, total-d, d, budget-max(0, d-2)))


def combine(tables):
    # For each sum of indices, maximize the sum of corresponding entries.
    sums = [0]
    for table in tables:
        nxt = [0] * (len(sums)+len(table)-1)
        for j, y in enumerate(table):
            for i, x in enumerate(sums):
                if x+y > nxt[i+j]:
                    nxt[i+j] = x+y
        sums = nxt
    return sums


@cache
def by_edges(p, m, f=0):
    if m < 2 or p >= N-2:
        return (0,)
    if f and (m >= 9 or p < 2):
        return by_edges(p, m)
    bounds = []
    cap = min(4 if f else 2, m-1)
    for e in range(min(m, m*(m-1)//2-f, cap*m//2-f)+1):
        total = 2*(e+f)
        capacity = m*(m-1)-total
        # Every independent set misses a vertex cover of each graph.
        alpha = min(N-1-p, m-(e+1)//2, m-(f+1)//2,
                    m-(e+f+cap-1)//cap)
        if alpha < 3:
            bounds.append(e*weight(p, 2))
            continue

        options = []
        for d in range(cap+1):
            a = m-1-d
            keep = max(0, e-2*d, f-2*d)
            row = by_edges(p+1, a, keep)
            # A pair here gives a singleton in this vertex link.
            # Its pair graph must be a forest, even on a subset.
            if not f and d:
                row = row[:max(1, a)]
            options.append(row)
        scores = list(map(max, options))

        budget = 2*min(e, f)
        best = 0
        for degrees in degree_lists(m, total, cap, budget):
            if degrees[0] > e+f or comb(m-degrees.count(0), 2) < e+f:
                continue
            score = sum(scores[d] for d in degrees)
            if score <= best:
                continue
            if f or m < 6:
                best = score
                continue
            # Three links per triple, and a single missing incidence
            # would give two vertices with odd missing degree.
            sums = combine(options[d] for d in degrees)
            for t in range(0, len(sums), 3):
                if capacity - t == 1:
                    continue
                b = sums[t]
                if alpha == 4:
                    b -= (b - t//3 * weight(p, 3)) % weight(p, 4)
                best = max(best, b)
        bounds.append(e*weight(p, 2) + best)
    if f and bounds:
        return tuple(map(min, bounds, by_edges(p, m)))
    return tuple(bounds) or (0,)


def upper():
    unit = factorial(N)
    single = max(j+max(by_edges(0, N-j))//unit for j in (1, 2))
    pair = max(by_edges(0, N)[1:])//unit
    links = by_edges(1, 9)
    many = max(combine([links]*N)[15::3])//unit
    few = []
    for c in (3, 4):
        few.append(max(sum(links[d] for d in ds)//unit
                       for ds in degree_lists(N, 3*c, c, 3*c)
                       if ds[0]+ds[1] <= c+2))
    assert max(single, pair, many, *few) <= 116

    # Five-set links restricted to members of size >= 7. With a
    # singleton in the original link the pair graph is a forest.
    for m in range(2, 6):
        row = by_edges(5, m)
        assert 21*factorial(5)*max(row) <= m*unit
        if m <= 4:
            assert 28*factorial(5)*max(row[:m]) <= m*unit

    # c triples, a fours, t fives. Test whether q+r >= left.
    for c in range(3):
        for a in range(61):
            d = a + 7*c - comb(c, 2)
            b = 4*a + max((0, 4, 4)[c], (0, 21-a, 27-a)[c])
            for t in range(85):
                left = 117-c-a-t
                f = 252-b-t
                # u counts four-sets lying in exactly one five-set member.
                # 2K = k-u and M = base-2u+min(j, 16u+extra).
                k = 420-5*t
                base = 4*(1260-5*(t+b))-10*t
                j = 5*b-6*d
                extra = 3*(b-4*a)
                # Upper limits on u from the decreasing branches.
                cap = min(5*t, k-2*d, k-2*left,
                          (11*(base+j)+90*k-840*left)//112,
                          (12*(base+j)+300*f-1260*left)//24)
                if cap < 0 or f < 0:
                    continue
                u = cap - (cap-t) % 2
                if u < 0:
                    continue
                # The other two necessary inequalities increase with u.
                rising = base+extra+14*u
                assert (11*rising+90*(k-u) < 840*left or
                        12*rising+300*f < 1260*left)
    return 116


def main():
    assert len(A) == N and all(len(row) == N for row in A)
    assert all(type(a) is int for row in A for a in row)
    assert A == tuple(zip(*A))
    supports = [m for m in range(1, 1 << N) if verify(m)]
    lo = len(supports)
    assert lo == len(set(supports)) == 50
    assert all(m.bit_count() == 4 for m in supports)
    hi = upper()
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
