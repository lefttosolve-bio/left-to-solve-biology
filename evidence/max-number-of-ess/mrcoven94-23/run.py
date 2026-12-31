"""Exact count certificate for 13 strategies and a universal upper bound."""

if not __debug__:
    raise SystemExit(1)

from functools import cache
from math import comb, factorial, gcd
import json

N = 13


A = (
    (-45524427543, -6442777122, -15717218390, -22471515985, 14421048301, 9518510095, 24427034744, -8694550426, 15441707097, 23813904037, 35365318467, 2944828545, -14522047344),
    (-6442777122, -42278983453, -15304758058, 11031038695, -3055075092, 21804417786, 26246629486, 33823694862, 25260563312, -4205774113, -19021221112, -2146945654, -12042175026),
    (-15717218390, -15304758058, -30550885015, 16632881228, 11735879684, 9981107567, -3124780173, 13637425172, 1370512567, 2665638794, 12838992861, 27862443775, -32090266855),
    (-22471515985, 11031038695, 16632881228, -39949656525, -9169672322, -15826333069, 14728541168, -13815088708, 19465162031, 29816867710, 15059290711, -18298205018, 17431878153),
    (14421048301, -3055075092, 11735879684, -9169672322, -28508468968, -26841467520, -11856930232, 20247485528, 20424332385, 17419680811, -23081869142, -1233091690, 9929539822),
    (9518510095, 21804417786, 9981107567, -15826333069, -26841467520, -46620271102, -35113098685, 4650945151, 9120522488, 31183509840, -3013555323, 14868302337, 4319917831),
    (24427034744, 26246629486, -3124780173, 14728541168, -11856930232, -35113098685, -52829709453, 1420068420, -18090078596, 6339941622, -2452500160, 32522534310, -10237196923),
    (-8694550426, 33823694862, 13637425172, -13815088708, 20247485528, 4650945151, 1420068420, -44691868490, -27480993596, -7175921422, 29281268979, -13092234042, 14313456637),
    (15441707097, 25260563312, 1370512567, 19465162031, 20424332385, 9120522488, -18090078596, -27480993596, -40339426562, -27727630182, 10895797784, 5322738973, 348351343),
    (23813904037, -4205774113, 2665638794, 29816867710, 17419680811, 31183509840, 6339941622, -7175921422, -27727630182, -44704863059, -14706076151, -11464250608, 5837435484),
    (35365318467, -19021221112, 12838992861, 15059290711, -23081869142, -3013555323, -2452500160, 29281268979, 10895797784, -14706076151, -46244035252, -11499093127, 14015217421),
    (2944828545, -2146945654, 27862443775, -18298205018, -1233091690, 14868302337, 32522534310, -13092234042, 5322738973, -11464250608, -11499093127, -42896212992, 33483571530),
    (-14522047344, -12042175026, -32090266855, 17431878153, 9929539822, 4319917831, -10237196923, 14313456637, 348351343, 5837435484, 14015217421, 33483571530, -34745032240),
)

MASKS = (
    211, 214, 218, 242, 283, 286, 299, 302, 346, 362, 403, 406,
    426, 434, 555, 558, 563, 565, 572, 587, 590, 601, 604, 625,
    661, 662, 668, 675, 678, 714, 721, 738, 787, 789, 796, 842,
    849, 930, 1173, 1174, 1180, 1189, 1190, 1196, 1219, 1221, 1226, 1228,
    1250, 1293, 1294, 1299, 1301, 1321, 1329, 1353, 1354, 1361, 1420, 1441,
    1442, 1473, 1571, 1573, 1580, 1609, 1612, 1633, 1729, 1804, 1825, 2119,
    2126, 2133, 2140, 2149, 2156, 2243, 2250, 2260, 2274, 2276, 2323, 2325,
    2332, 2339, 2342, 2356, 2371, 2378, 2404, 2452, 2466, 2595, 2597, 2604,
    2627, 2641, 2708, 2724, 2852, 3141, 3148, 3220, 3236, 3340, 3361, 3364,
    3393, 3649, 4306, 4378, 4394, 4498, 4650, 4657, 4664, 4682, 4696, 4753,
    4754, 4760, 4770, 4881, 4888, 5257, 5258, 5260, 5265, 5266, 5281, 5282,
    5313, 5385, 5386, 5393, 5665, 5672, 5704, 5768, 5896, 6211, 6218, 6225,
    6232, 6241, 6248, 6352, 6368, 6417, 6424, 6434, 6448, 6496, 6544, 6689,
    6696, 6800, 6816, 6944, 7233, 7240, 7304, 7312, 7328, 7432, 7456,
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
    if f and (m >= 10 or p < 4):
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
            if both > keep and a <= 8:
                other = by_edges(p+1, a, both, cap)
                row = tuple(map(min, row, other))
            options.append(row)
        scores = list(map(max, options))

        # At this level track the leaf neighbors of each vertex too.
        leaves = m in (9,10) and not f and e >= 5
        if leaves:
            saved = [[max(by_edges(p+1, m-1-d, e-2*d+j)) for j in range(d+1)]
                     for d in range(3)]

        budget = 2*f if degree > 2 else 2*min(e, f)
        best = 0
        for degrees in degree_lists(m, total, cap, budget):
            if sum(scores[d] for d in degrees) <= best:
                continue
            refine = (degrees[0] == degrees[-1] or
                      (degree == 2 and m <= 10 and (not f or (m, p) == (6, 5))))
            if not refine:
                best = sum(scores[d] for d in degrees)
                continue
            # Sum of link edge counts is three times the triple count.
            loss = sum(max(0, 9-m+d) for d in degrees[-5:])
            sums = combine(options[d] for d in degrees)
            four_loss = sum(max(0, 7-m+d) for d in degrees[-4:])
            value = 0
            for t in range(0, len(sums), 3):
                deficit = capacity-t
                if deficit == 1:
                    continue
                b = sums[t]
                if alpha == 3 or deficit < four_loss:
                    b = min(b, t//3 * weight(p, 3))
                elif alpha == 4 or (alpha >= 5 and deficit < loss):
                    # No five-set. After triples only four-sets remain.
                    b -= (b - t//3 * weight(p, 3)) % weight(p, 4)
                    if p == 4 and m == 9 and not f and e in (6, 7, 8):
                        q = four_sets(degrees, options, t, e == 8 and deficit == 2)
                        b = min(b, t//3 * weight(p, 3) + q*weight(p, 4))
                value = max(value, b)
            if leaves:
                # Each leaf contributes once at its sole neighbor.
                saved_sums = combine(saved[d] for d in degrees)
                value = min(value, saved_sums[degrees.count(1)])
            best = max(best, value)
        if p == 2 and m == 11 and not (e or f):
            best = min(best, eleven())
        step = gcd(*(weight(p, s) for s in range(3, alpha+1)))
        bounds.append(e*weight(p, 2) + best - best%step)
    return tuple(bounds) or (0,)


def four_sets(degrees, options, t, test_four):
    # At p=4,m=9 when nothing larger than four is possible.
    rows = [[(x-k*weight(5, 2))//weight(5, 3)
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


def eleven():
    # Pair-free, p=2. Large means size at least six.
    ten = by_edges(3, 10)
    nine = by_edges(4, 9)
    top = max(nine)
    ordinary = max(nine[:9])
    pair, triple, four = (weight(4, k) for k in (2, 3, 4))

    # Nine pairs and a four-set force at most sixteen triples.
    assert all(x <= k*weight(5, 2) + (6-k)*weight(5, 3)
               for k, x in enumerate(by_edges(5, 6, 5)))
    active9 = max(9*pair + t*triple + (54-3*t)//4*four for t in range(17))
    active = max(ordinary, active9)
    assert active <= top and ten[0] == 10*top

    # At most one large member and at most one triple.
    best = max(h*weight(2, 3) + q*weight(2, 4)
               + (2*(330-8*h-q)//5)*weight(2, 5) + weight(2, 6)
               for h in (0, 1) for q in range(81))

    # Two triples meeting in i vertices.
    full, once, twice = ten[0], max(ten[1:]), max(ten[2:])
    assert twice <= once <= full
    for i in range(3):
        best = max(best, i*twice + (6-2*i)*once + (5+i)*full)

    # A vertex of degree d in the union of the large cliques.
    def narrow(limit):
        # At most 'limit' members of size >= 4 in the pair link.
        return max(min(nine[e] if e < 9 else active9,
                       e*pair + (72-2*e)//3*triple + limit*four)
                   for e in range(10))

    single, small = narrow(1), narrow(5)
    vertex = max(5*single + 5*top, 6*small + 4*top, 7*active + 3*top)
    assert once <= vertex <= full and single <= small <= active
    assert 5*single + 5*top <= 6*small + 4*top
    # Two large members cover at least seven vertices. With seven,
    # the maximum degree is six. With eight or more, use vertex.
    best = max(best, 3*once + 4*(6*small + 4*top) + 4*full,
               3*once + 5*vertex + 3*full, 9*vertex + 2*full)

    # No triples, with seven or eight vertices in large members.
    eight = max(active9, nine[7], nine[8],
                max(e*pair + (72-2*e)//3*triple + 10*four for e in range(6)),
                6*pair + 20*triple + 8*four)
    assert small <= eight <= top
    return max(best, 2*(20*small + 35*top), 2*(24*eight + 31*top))


def upper():
    return max(t + max(by_edges(0, N-t)) // factorial(N) for t in range(3))


def main():
    assert len(A) == N and all(len(row) == N for row in A)
    assert all(type(a) is int for row in A for a in row)
    assert A == tuple(zip(*A))
    assert len(MASKS) == len(set(MASKS)) == 167
    for mask in MASKS:
        assert type(mask) is int
        verify(mask)
    lo = len(MASKS)
    hi = max(1, upper())
    assert lo <= hi == 790
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
