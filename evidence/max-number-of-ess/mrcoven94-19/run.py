"""Exact count certificate for 14 strategies and a universal upper bound."""

if not __debug__:
    raise SystemExit(1)

from functools import cache
from math import factorial, gcd
import json

N = 14
A = (
    (-48043150, -23960066, -28795389, -2059730, 23845604, 10279295, -2098095, 24378094, 17735800, 12878130, 11155488, 28462487, -11623602, -8022381),
    (-23960066, -49427522, -30669096, 24266340, 674255, 10433808, 23680816, 625722, 17657581, -635352, 17060293, -9558553, -806581, 29544371),
    (-28795389, -30669096, -37723971, 17668119, 17697224, 2937055, 10221478, 10430559, 2955358, 16193032, -1025862, 6868200, 28611686, 6342840),
    (-2059730, 24266340, 17668119, -47942303, -23926504, -28763128, -2002095, 23794179, 10235907, 12883145, 11347895, 28426937, -11609417, -8241099),
    (23845604, 674255, 17697224, -23926504, -49547046, -30687658, 24386852, 607842, 10357473, -675359, 17207987, -9666439, -776925, 29297149),
    (10279295, 10433808, 2937055, -28763128, -30687658, -37773622, 17688765, 17626855, 2818218, 16276004, -845761, 6896778, 28722608, 6161230),
    (-2098095, 23680816, 10221478, -2002095, 24386852, 17688765, -48019082, -23918569, -28745398, 12865522, 11311085, 28458584, -11679604, -8211308),
    (24378094, 625722, 10430559, 23794179, 607842, 17626855, -23918569, -49517735, -30673616, -705728, 17158177, -9667969, -828440, 29339211),
    (17735800, 17657581, 2955358, 10235907, 10357473, 2818218, -28745398, -30673616, -37772121, 16227164, -888251, 6862054, 28677055, 6155618),
    (12878130, -635352, 16193032, 12883145, -675359, 16276004, 12865522, -705728, 16227164, -34856167, -13680911, -31684629, -32050956, -11278984),
    (11155488, 17060293, -1025862, 11347895, 17207987, -845761, 11311085, 17158177, -888251, -13680911, -48694116, -23250386, 26884181, -39976490),
    (28462487, -9558553, 6868200, 28426937, -9666439, 6896778, 28458584, -9667969, 6862054, -31684629, -23250386, -51194359, 3806029, 3462708),
    (-11623602, -806581, 28611686, -11609417, -776925, 28722608, -11679604, -828440, 28677055, -32050956, 26884181, 3806029, -92486263, -4473538),
    (-8022381, 29544371, 6342840, -8241099, 29297149, 6161230, -8211308, 29339211, 6155618, -11278984, -39976490, 3462708, -4473538, -58726970),
)

MASKS = (
    629, 630, 636, 741, 742, 748, 783, 797, 811, 819, 821, 846,
    860, 867, 870, 910, 924, 937, 940, 945, 993, 1619, 1621, 1626,
    1628, 1635, 1638, 1642, 1675, 1677, 1689, 1705, 1738, 1740, 1745, 1761,
    1803, 1817, 1841, 1866, 1873, 1932, 2127, 2141, 2155, 2169, 2253, 2281,
    2379, 2393, 2505, 2638, 2652, 2659, 2662, 2673, 2764, 2785, 2827, 2841,
    2865, 2953, 2956, 3150, 3155, 3157, 3162, 3178, 3185, 3211, 3213, 3225,
    3241, 3274, 3281, 3402, 3409, 3465, 4724, 4836, 4878, 4892, 4899, 4901,
    4908, 4964, 5025, 5203, 5206, 5210, 5234, 5259, 5262, 5273, 5276, 5283,
    5285, 5292, 5297, 5322, 5329, 5332, 5346, 5348, 5395, 5397, 5402, 5404,
    5411, 5414, 5418, 5428, 5460, 5474, 5514, 5521, 5540, 5716, 5730, 5772,
    5793, 5898, 5905, 5924, 6222, 6236, 6243, 6245, 6252, 6257, 6348, 6369,
    6411, 6413, 6425, 6441, 6476, 6497, 6537, 6756, 6924, 6945, 7252, 7266,
    7268, 7308, 7329, 7434, 7436, 7441, 7457, 7460, 8343, 8350, 8371, 8378,
    8406, 8434, 8595, 8602, 8658, 8820, 8853, 8860, 8867, 8869, 8874, 8876,
    8916, 8930, 8974, 8979, 8981, 8986, 9002, 9042, 9044, 9058, 9121, 9299,
    9302, 9306, 9330, 9355, 9358, 9365, 9369, 9386, 9393, 9418, 9425, 9554,
    9610, 9617, 9812, 9826, 9868, 9889, 9994, 10001, 10318, 10325, 10326, 10346,
    10353, 10354, 10381, 10382, 10389, 10409, 10410, 10417, 10570, 10577, 10578, 10633,
    10634, 10641, 10836, 10850, 10892, 10913, 11018, 11025, 12437, 12444, 12451, 12454,
    12458, 12468, 12500, 12514, 12563, 12566, 12570, 12594, 12626, 12692, 12706, 12964,
    13076, 13090, 13092, 13476, 13588, 13602, 14420, 14434, 14436, 14476, 14497, 14500,
    14602, 14604, 14609, 14612, 14625, 14626, 14628,
)


def verify(mask):
    assert 0 < mask < (1 << N) and mask.bit_count() == 6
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
        for row in rows[k+1:]:
            for j in range(k+1, size+1):
                row[j], rem = divmod(pivot * row[j] - row[k] * pivot_row[j], det)
                assert rem == 0
            row[k] = 0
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
    assert all(10**6 * v > 4755 * det for v in z if v)
    pay = [sum(a * u for a, u in zip(row, z)) for row in A]
    for i, value in enumerate(pay):
        if z[i]:
            assert value == pay[b]
        else:
            assert 1000 * (pay[b] - value) > 2742 * det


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
def by_edges(p, m, f=0, degree=2, used=None):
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
            if both > keep and a <= 8:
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
            if used is not None and m-degrees.count(0) > used:
                continue
            if sum(scores[d] for d in degrees) <= best:
                continue
            if degrees[0] != degrees[-1] and (degree != 2 or m > 10):
                best = sum(scores[d] for d in degrees)
                continue
            # Sum of link edge counts is three times the triple count.
            loss = sum(max(0, 9-m+d) for d in degrees[-5:])
            sums = combine(options[d] for d in degrees)
            value = 0
            for t in range(0, len(sums), 3):
                deficit = capacity-t
                if deficit == 1:
                    continue
                b = sums[t]
                if alpha == 4 or (alpha >= 5 and deficit < loss):
                    # No five-set. After triples only four-sets remain.
                    b -= (b - t//3 * weight(p, 3)) % weight(p, 4)
                value = max(value, b)
            if leaves:
                # Each leaf contributes once at its sole neighbor.
                saved_sums = combine(saved[d] for d in degrees)
                value = min(value, saved_sums[degrees.count(1)])
            best = max(best, value)
        if p == 3 and m == 11 and not (e or f):
            best = min(best, eleven())
        step = gcd(*(weight(p, s) for s in range(3, alpha+1)))
        bounds.append(e*weight(p, 2) + best - best%step)
    return tuple(bounds) or (0,)


def eleven():
    # No pairs. Mark the vertices of triples and of members of size >= 6.
    links = by_edges(4, 10)
    nine = by_edges(5, 9)
    # For nine pairs on nine vertices, a four-set forces <= 16 triples.
    table = combine([by_edges(6, 6, 5)]*9)
    large9 = 9*weight(5, 2) + max(
        x - (x - t//3 * weight(5, 3)) % weight(5, 4)
        for t, x in enumerate(table)
        if t % 3 == 0 and x >= t//3 * weight(5, 3) + weight(5, 4))
    big = 5*max(max(nine[:9]), large9) + 5*max(nine)
    marked = max(big, *links[1:])
    assert marked <= links[0]
    best = 7*marked + 4*links[0]

    # At most six marked vertices. A large member, if present, is unique.
    def small(triples, limit):
        blocked = 8*triples - triples*(triples-1)//2
        return max(triples*weight(3, 3) + q*weight(3, 4)
                   + (2*(330-blocked-q)//5)*weight(3, 5)
                   for q in range(limit+1))

    best = max(best, small(0, 80) + weight(3, 6), 3*links[1]+8*links[0])
    for t in (2, 3, 4):
        best = max(best, small(t, (330-2*t)//4))
    for u in (5, 6):
        active = by_edges(4, 10, used=u-1)
        best = max(best, u*max(active[1:]) + (11-u)*links[0])
    return best


def upper():
    return max(t + max(by_edges(0, N-t)) // factorial(N) for t in range(3))


def main():
    assert len(A) == N and all(len(row) == N for row in A)
    assert all(type(a) is int for row in A for a in row)
    assert A == tuple(zip(*A))
    assert all(type(m) is int for m in MASKS)
    assert len(set(MASKS)) == len(MASKS) == 259
    # All supports have size six, so distinct masks are incomparable.
    for mask in MASKS:
        verify(mask)

    # A full support excludes every other support.
    hi = max(1, upper())
    lo = len(MASKS)
    assert lo <= hi and hi == 1492
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
