"""Exact count certificate for 12 strategies and a universal upper bound."""

if not __debug__:
    raise SystemExit(1)

from functools import cache
from math import comb, factorial, gcd
from itertools import combinations
import json

N = 12


A = (
    (-81056901111, -21389547078, -36560262857, -44957674381, 29701343175, 8616295856, 14922753205, -8479830710, 52550877175, 23239696329, 44748420888, 14732408547),
    (-21389547078, -76728096123, -43217573934, 11726969112, -6197529592, 45655845128, 12470624448, 54103885635, 46587469042, -18154421391, -25142230673, 9644403527),
    (-36560262857, -43217573934, -60602913060, 15647486951, 24716905386, 24846548901, -30909811108, 23125640872, 20472893998, -1799251402, 18292096521, 50351851590),
    (-44957674381, 11726969112, 15647486951, -55616650033, -379018807, -18183166382, 38967410868, -18932343734, 38501385698, 29198783197, 20191885830, -26520257246),
    (29701343175, -6197529592, 24716905386, -379018807, -54902438815, -37062963094, 7033577199, 38691617221, 18876407338, 26202136160, -50361670261, -13904881094),
    (8616295856, 45655845128, 24846548901, -18183166382, -37062963094, -86981729549, -28207889206, 1376686685, 2740447147, 67463620021, -6183705411, 17392286564),
    (14922753205, 12470624448, -30909811108, 38967410868, 7033577199, -28207889206, -73423479388, 8242088265, -30766447970, 17887088677, 10338442875, 65631052428),
    (-8479830710, 54103885635, 23125640872, -18932343734, 38691617221, 1376686685, 8242088265, -65950736475, -36585137645, -10551083706, 47659008968, -17069568098),
    (52550877175, 46587469042, 20472893998, 38501385698, 18876407338, 2740447147, -30766447970, -36585137645, -74624461065, -30301217802, 9422365006, 4020625203),
    (23239696329, -18154421391, -1799251402, 29198783197, 26202136160, 67463620021, 17887088677, -10551083706, -30301217802, -65936043263, -3074937009, -22494171648),
    (44748420888, -25142230673, 18292096521, 20191885830, -50361670261, -6183705411, 10338442875, 47659008968, 9422365006, -3074937009, -61918853967, -18489951602),
    (14732408547, 9644403527, 50351851590, -26520257246, -13904881094, 17392286564, 65631052428, -17069568098, 4020625203, -22494171648, -18489951602, -71595386423),
)

MASKS = (
    211, 214, 218, 242, 283, 286, 299, 302, 346, 362,
    403, 406, 426, 434, 555, 558, 563, 565, 572, 601,
    602, 604, 618, 625, 661, 662, 668, 675, 678, 721,
    738, 787, 789, 796, 849, 930, 1173, 1174, 1180, 1189,
    1190, 1196, 1219, 1221, 1226, 1228, 1250, 1293, 1294, 1305,
    1321, 1353, 1354, 1420, 1425, 1441, 1442, 1473, 1571, 1573,
    1580, 1624, 1633, 1640, 1729, 1736, 1804, 1809, 1825, 1864,
    2123, 2126, 2131, 2133, 2140, 2147, 2149, 2156, 2250, 2260,
    2274, 2276, 2323, 2325, 2332, 2339, 2342, 2356, 2378, 2404,
    2452, 2466, 2595, 2597, 2604, 2634, 2641, 2708, 2724, 2852,
    3139, 3141, 3148, 3220, 3236, 3340, 3345, 3361, 3364, 3393,
    3649, 3656,
)


def verify(mask):
    assert 0 < mask < (1 << N) and mask.bit_count() == 5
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
    if m < 2 or p >= N-2:
        return (0,)
    if f and (m >= 9 or p < 3):
        return by_edges(p, m)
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
            if both > keep and a <= 5 and degree == 2:
                other = by_edges(p+1, a, both, cap)
                row = tuple(map(min, row, other))
            options.append(row)
        scores = list(map(max, options))

        # At this level track the leaf neighbors of each vertex too.
        leaves = m == 9 and not f and e >= 5
        if leaves:
            saved = [[max(by_edges(p+1, m-1-d, e-2*d+j)) for j in range(d+1)]
                     for d in range(3)]

        budget = 2*f if degree > 2 else 2*min(e, f)
        best = 0
        for degrees in degree_lists(m, total, cap, budget):
            if degrees[0] > e+f or comb(m-degrees.count(0), 2) < e+f:
                continue
            score = sum(scores[d] for d in degrees)
            if score <= best:
                continue
            refine = (p, m) == (3, 9) or (p == 4 and not f and m <= 8)
            if not refine:
                best = score
                continue
            # Sum of link edge counts is three times the triple count.
            loss = sum(max(0, 9-m+d) for d in degrees[-5:])
            sums = combine(options[d] for d in degrees)
            four_loss = sum(max(0, 7-m+d) for d in degrees[-4:])
            value = 0
            for t in range((len(sums)-1)//3*3, -1, -3):
                if sums[t] <= max(value, best):
                    continue
                deficit = capacity-t
                if deficit == 1:
                    continue
                b = sums[t]
                if alpha == 3 or deficit < four_loss:
                    b = min(b, t//3 * weight(p, 3))
                elif alpha == 4 or (alpha >= 5 and deficit < loss):
                    # No five-set. After triples only four-sets remain.
                    b -= (b - t//3 * weight(p, 3)) % weight(p, 4)
                    if p == 3 and m == 9 and not f and e in (6, 7, 8):
                        q = four_sets(degrees, options, t, e == 8 and deficit == 2)
                        b = min(b, t//3 * weight(p, 3) + q*weight(p, 4))
                if (p, m) == (3, 9):
                    b = nine(e, degrees, t//3, b)
                value = max(value, b)
            if leaves:
                # Each leaf contributes once at its sole neighbor.
                saved_sums = combine(saved[d] for d in degrees)
                value = min(value, saved_sums[degrees.count(1)])
            best = max(best, value)
        step = gcd(*(weight(p, s) for s in range(3, alpha+1)))
        bounds.append(e*weight(p, 2) + best - best%step)
    if f and bounds:
        return tuple(map(min, bounds, by_edges(p, m)))
    return tuple(bounds) or (0,)


def four_sets(degrees, options, t, test_four):
    # At p=3,m=9 when nothing larger than four is possible.
    rows = [[(x-k*weight(4, 2))//weight(4, 3)
             for k, x in enumerate(options[d])] for d in degrees]
    bound = combine(rows)[t]//4

    # Count incidences just at vertices of degree two.
    high = [row if d == 2 else [0]*len(row) for d, row in zip(degrees, rows)]
    incidences = combine(high)[t]
    low = len(degrees) - degrees.count(2)
    for j in range(1, 5):
        shortage = sum((j-i)*comb(low, 4-i)*comb(9-low, i) for i in range(j))
        bound = min(bound, (incidences + shortage)//j)

    if test_four:
        # Four selected sets need 16 incidences. Each vertex misses
        # at most one unit of link capacity when the deficit is two.
        clipped = [[min(4, x) if k >= 7-d else 0 for k, x in enumerate(row)]
                   for d, row in zip(degrees, rows)]
        if combine(clipped)[t] < 16:
            bound = min(bound, 3)
    return bound



def nine(e, degrees, h, bound):
    # h triple members. Count independent triples and four-sets
    # containing no member smaller than four.
    u = degrees.count(2)
    triangle = int(e == u == 3)
    triples = 84 - 7*e + u - triangle - h
    q = triples//2
    free = 126 - 21*e + 5*u + comb(e, 2) - 6*triangle
    correction = 2*u if e == 4 and u in (3, 4) else 0
    free -= 6*h - min(14*e - 2*u - correction, 3*h*degrees[0])
    free += 3*h//2 - h%2
    if e == u == 4:
        free -= 3

    # Near-saturation exclusions proved in README.
    if h == 20 and (e, u) in ((0, 0), (2, 1)):
        q -= 1
    if e == 0 and h == 21:
        q = min(q, 29)

    unit = weight(3, 4)
    rest = bound - h*weight(3, 3)
    top = min(free, q, rest//unit)*unit
    # z distinct four-subsets of members of size at least five.
    # Beyond 13 the piecewise linear maximum is at 14 or free-q.
    for z in (5, 9, 12, max(14, free-q)):
        if z > free:
            continue
        extra = unit*z//3
        if z < 14:
            extra = (1 + (z >= 9) + (z >= 12))*weight(3, 5)
        top = max(top, min(free-z, q)*unit + extra)
    return h*weight(3, 3) + min(rest, top)


def double_cover(edges, choices):
    # Each edge needs one or two more triangles. Branch on a
    # least-flexible edge and remove every triangle through it.
    if not edges:
        return True
    groups = {e: [] for e in edges}
    for t in choices:
        for e in t:
            groups[e].append(t)
    key = min(groups, key=lambda e: len(groups[e]) - edges[e])
    through = groups[key]
    for chosen in combinations(through, edges[key]):
        rem = edges.copy()
        for t in chosen:
            for e in t:
                rem[e] -= 1
        if min(rem.values()) < 0:
            continue
        left = {e: k for e, k in rem.items() if k}
        if double_cover(left, [t for t in choices if t <= left.keys()]):
            return True
    return False


def check_links():
    pairs = set(combinations(range(8), 2))
    triangles = [set(combinations(t, 2)) for t in combinations(range(8), 3)]

    def covered(blocked):
        free = pairs - blocked
        return double_cover(dict.fromkeys(free, 2),
                            [t for t in triangles if t <= free])

    def cycle_edges(start, lengths):
        edges = set()
        for size in lengths:
            edges.add((start, start+size-1))
            edges.update((i, i+1) for i in range(start, start+size-1))
            start += size
        assert start == 8
        return edges

    # Seven edges of degree at most two. One path (possibly
    # isolated), plus cycles. Only a seven-cycle can work.
    for cycles in ((), (3,), (4,), (5,), (6,), (7,), (3, 3), (3, 4)):
        path = 8-sum(cycles)
        graph = {(i, i+1) for i in range(path-1)} | cycle_edges(path, cycles)
        assert covered(graph) == (cycles == (7,))

    # Add two incident edges, neither already in the cycles.
    for cycles in ((8,), (3, 5), (4, 4)):
        graph = cycle_edges(0, cycles)
        for i in range(8):
            incident = [e for e in pairs-graph if i in e]
            for x, y in combinations(incident, 2):
                assert not covered(graph | {x, y})

    # Weight charged to one four-set by all strictly larger members.
    for k in range(3):
        assert 24*(k*weight(7, 1) + max(by_edges(7, 5-k)))*3 <= weight(3, 4)


def upper():
    return max(t + max(by_edges(0, N-t)) // factorial(N) for t in range(3))


def main():
    assert len(A) == N and all(len(row) == N for row in A)
    assert all(type(a) is int for row in A for a in row)
    assert A == tuple(zip(*A))
    assert len(MASKS) == len(set(MASKS)) == 112
    for mask in MASKS:
        assert type(mask) is int
        verify(mask)
    lo = len(MASKS)
    check_links()
    hi = max(1, upper())
    assert lo <= hi == 418
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
