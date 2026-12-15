"""Exact count certificate for 25 strategies and a universal upper bound."""

if not __debug__:
    raise SystemExit(1)

from functools import cache, lru_cache
from itertools import combinations, permutations
from math import factorial, gcd
import json

N = 25


# Blocks for equal and different ordinary columns, ordinary/special,
# and special/special. Rows and columns are numbered from zero.
SAME = ((-544410, -373576, -391126), (-373576, -531097, -402420), (-391126, -402420, -517634))
OTHER = ((-49120, 126177, 106943), (126177, -27736, 99690), (106943, 99690, -17649))
CROSS = ((196477, -27687, 91644, -55631), (16728, -47657, 23578, 225651), (-66025, 238027, 51934, -31311))
SPECIAL = ((-532575, -76061, -369440, -270057), (-76061, -775427, -365002, -114907), (-369440, -365002, -393975, -293301), (-270057, -114907, -293301, -658143))


def entry(i, j):
    if i >= 21:
        return SPECIAL[i-21][j-21] if j >= 21 else CROSS[j%3][i-21]
    if j >= 21:
        return CROSS[i%3][j-21]
    block = SAME if i//3 == j//3 else OTHER
    return block[i%3][j%3]


A = tuple(tuple(entry(i, j) for j in range(N)) for i in range(N))
REPS = (
    8004681, 12198985, 20587593, 4072521, 3843145, 3814473,
    24257673, 30549129, 20325513, 26616969, 20587657, 26879113,
    7484553, 11678857, 26358921, 3552393, 24265865, 30557321,
    7750793, 14042249, 10372233, 10142857, 7489161, 13780617,
    10110601, 8013961, 14305417, 22164625, 18232465, 18494609,
    22430865, 18531473, 22169233, 9848465, 22431889, 5654737,
    5916881, 5949713,
)


def masks():
    seen = set()
    for rep in REPS:
        cells = tuple((rep >> (3*i)) & 7 for i in range(7))
        special = (rep >> 21) << 21
        orbit = {special + sum(x << (3*i) for i, x in enumerate(order))
                 for order in set(permutations(cells))}
        assert seen.isdisjoint(orbit)
        seen.update(orbit)
    return sorted(seen)


def verify(mask):
    assert 0 < mask < (1 << N) and mask.bit_count() == 10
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
        assert pivot > 0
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
    assert sum(z) == det and min(z) >= 0
    assert all((z[i] > 0) == bool(mask & (1 << i)) for i in range(N))
    s.append(b)
    pay = [sum(row[j] * z[j] for j in s) for row in A]
    for i, value in enumerate(pay):
        if z[i]:
            assert value == pay[b]
        else:
            assert value < pay[b]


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


@cache
def repeat(table, count):
    if count == 1:
        return table
    a = repeat(table, count//2)
    b = a if count % 2 == 0 else repeat(table, count//2+1)
    return tuple(combine((a,b)))


@lru_cache(maxsize=4096)
def prefix(tables):
    if len(tables) == 1:
        return tables[0]
    return tuple(combine((prefix(tables[:-1]), tables[-1])))


def merged(rows, degrees):
    tables = tuple(tuple(rows[d]) for d in degrees)
    return combine((prefix(tables[:-2]), *tables[-2:]))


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
def by_edges(p, m, f=0, degree=2):
    # Discard some forbidden edges to limit the number of states.
    if f and (m >= 16 or p < 10):
        return by_edges(p, m)
    if m < 2 or p >= N-2:
        return (0,)
    bounds = []
    cap = min(degree+2 if f else 2, m-1)
    for e in range(min(m, m*(m-1)//2-f, cap*m//2-f)+1):
        total = 2*(e+f)
        capacity = m*(m-1)-total
        # Every independent set misses a vertex cover of each graph.
        alpha = min(N-1-p, m-(e+1)//2, m-(f+degree-1)//degree,
                    m-(e+f+cap-1)//cap)
        if alpha < 3:
            bounds.append(e*weight(p, 2))
            continue

        options = []
        for d in range(cap+1):
            a = m-1-d
            keep = max(0, e-2*d, f-2*d if degree == 2 else 0)
            row = by_edges(p+1, a, keep)
            both = e+f-cap*d
            if both > keep and a <= 9 and p >= 11:
                other = by_edges(p+1, a, both, cap)
                row = tuple(map(min, row, other))
            options.append(row)
        scores = list(map(max, options))

        # At this level track the leaf neighbors of each vertex too.
        leaves = m == 10 and not f and e >= 5
        if leaves:
            saved = [[max(by_edges(p+1, 9-d, e-2*d+j)) for j in range(d+1)]
                     for d in range(3)]

        budget = 2*f if degree > 2 else 2*min(e, f)
        best = 0
        for degrees in degree_lists(m, total, cap, budget):
            score = sum(scores[d] for d in degrees)
            if score <= best:
                continue
            if p == 12 and m == 13 and f == 0:
                value = thirteen(e, degrees, options)
                best = max(best, value)
                continue
            # Other lists use the sum of independent maxima.
            refine = (
                (p >= 10 and degrees[0] == degrees[-1])
                or (degree == 2 and m == 10 and not f)
                or (degree == 2 and p == 11 and m == 12 and e >= 11 and f >= 10)
                or (degree == 4 and 7 <= m <= 9 and p == 12
                    and 4*m-21 <= f <= 4*m-18 and e >= m-1)
            )
            if not refine:
                best = score
                continue
            # Sum of link edge counts is three times the triple count.
            loss = sum(max(0, 9-m+d) for d in degrees[-5:])
            four_loss = sum(max(0, 7-m+d) for d in degrees[-4:])
            if degrees[0] == degrees[-1]:
                sums = repeat(options[degrees[0]], m)
            else:
                sums = merged(options, degrees)
            value = 0
            for t in range((len(sums)-1)//3*3, -1, -3):
                if sums[t] <= max(value, best):
                    continue
                deficit = capacity-t
                if deficit == 1:
                    continue
                b = sums[t]
                if m == 12 and p == 11 and e >= 10 and f >= 8 and degree == 2 and deficit < 10:
                    # No vertex can take more than half the deficit.
                    short = [options[d][max(0, m-1-d-deficit//2):] for d in degrees]
                    if not all(short):
                        continue
                    offset = sum(len(options[d])-len(row) for d, row in zip(degrees,short))
                    if t < offset:
                        continue
                    b = combine(short)[t-offset]
                if alpha == 3 or deficit < four_loss:
                    b = min(b, t//3 * weight(p, 3))
                elif alpha == 4 or (alpha >= 5 and deficit < loss):
                    # No five-set. After triples only four-sets remain.
                    triple = t//3 * weight(p, 3)
                    b -= (b - triple) % weight(p, 4)
                    if deficit == 0 and sum(d <= m-7 for d in degrees) == 4:
                        b = min(b, triple + weight(p, 4))
                if (p, m, f, degree, e, t) == (11, 12, 11, 2, 12, 84):
                    b = min(b, 28*weight(11, 3) + 9*weight(11, 4))
                value = max(value, b)
            if leaves:
                # Each leaf contributes once at its sole neighbor.
                saved_sums = merged(saved, degrees)
                value = min(value, saved_sums[degrees.count(1)])
            best = max(best, value)
        step = gcd(*(weight(p, s) for s in range(3, alpha+1)))
        bounds.append(e*weight(p, 2) + best - best%step)
    return tuple(bounds) or (0,)


@cache
def constants():
    rest = [24 * max(k*weight(16, 1) + max(by_edges(16, j-k))
                     for k in range(min(2, j)+1)) for j in range(10)]
    base = rest[3]
    assert max(rest[:4]) == base and max(rest) == rest[9] < weight(12, 4)
    cost = max((rest[j]-base+2*j-7)//(2*j-6) for j in range(4, 10))
    assert 6*cost*4 <= 3*base
    return base, cost, rest[9]


def thirteen(e, degrees, options):
    p = 12
    base, cost, top = constants()
    u = degrees.count(2)
    a = 286 - 11*e + u
    b = 715 - 55*e + 9*u + e*(e-1)//2
    rows = [options[d] for d in degrees]
    totals = combine(rows)
    best = 0
    for t in range((156-2*e)//3+1):
        if 3*t >= len(totals):
            break
        q = (a-t)//2
        free = b - 10*t + min(22*e-2*u, 3*t*degrees[0]) + 3*t//2 - q
        extra = (156-2*e-3*t)*55 + 3*t
        known = t*weight(p, 3) + q*weight(p, 4)
        limit = known + free*base + cost*extra
        bound = min(totals[3*t], known + free*top, limit)
        best = max(best, bound)
    return best


def check_twelve():
    # In the critical 12-vertex state (12 pairs, 11 forbidden edges,
    # 28 triples) the deficit is two. See the double triangle proof.
    # A 2-regular simple graph on seven vertices has two possible types.
    edges = set(combinations(range(7), 2))
    for cycles in (((0, 1, 2, 3, 4, 5, 6),), ((0, 1, 2), (3, 4, 5, 6))):
        pairs = {tuple(sorted((v, cycle[i-1])))
                 for cycle in cycles for i, v in enumerate(cycle)}
        free = edges - pairs
        triangles = [set(combinations(t, 2)) for t in combinations(range(7), 3)]
        choices = [t for t in triangles if t <= free]
        for x, y, z in combinations(choices, 3):
            left = free - (x | y | z)
            if len(left) >= 7:
                assert len(left) == 7
                assert sum(t <= left for t in triangles) >= 2

    # For degree d and deficit h at a vertex, bound the number of
    # four-sets through it by 11-2*d+h, with deductions for saved edges.
    for d in (2, 3, 4):
        a = 11-d
        for h in (0, 1):
            k = a-h
            for saved in range(4):
                row = by_edges(12, a, 23-4*d+saved, 4)
                bound = (row[k] - k*weight(12, 2)) // weight(12, 3)
                if d == 4 and h == 0 and saved:
                    bound = min(bound, 2)  # Seven-vertex test above.
                loss = 2 if saved == 3 else int(saved > 0 and (d < 4 or not h))
                assert bound <= 11-2*d+h-loss


def upper():
    return max(t + max(by_edges(0, N-t)) // factorial(N) for t in range(3))


def main():
    assert len(A) == N and all(len(row) == N for row in A)
    assert all(type(a) is int for row in A for a in row)
    assert A == tuple(zip(*A))
    supports = masks()
    lo = len(supports)
    assert lo == len(set(supports)) == 22680
    for mask in supports:
        verify(mask)
    assert lo**24 > 15120**25
    check_twelve()
    hi = max(1, upper())
    assert lo <= hi == 1800920
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
