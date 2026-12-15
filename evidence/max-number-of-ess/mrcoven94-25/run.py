"""Exact count certificate for 11 strategies and a universal upper bound."""

if not __debug__:
    raise SystemExit(1)

from functools import cache
from math import comb, factorial
from itertools import combinations
import json

N = 11


A = (
    (-4514528, -1794727, -1744225, -1438217, 1765568, 1933153, 3421743, 2154670, -862630, 7593, 2015302),
    (-1794727, -4758920, -1856449, 1179563, -1117502, 3299755, -518933, 2490358, 3143596, 1486438, -746760),
    (-1744225, -1856449, -5420758, 2322855, 2383892, 650831, -360268, -2304643, 200197, 3177425, 2257717),
    (-1438217, 1179563, 2322855, -4186590, -1778498, -2067628, 2837153, 2515496, -65020, 24712, 2200020),
    (1765568, -1117502, 2383892, -1778498, -4832508, -1519539, -1243173, 2389183, 3814576, 1724469, -259234),
    (1933153, 3299755, 650831, -2067628, -1519539, -5000030, -119582, -1903320, -139663, 2152778, 2771835),
    (3421743, -518933, -360268, 2837153, -1243173, -119582, -3820900, -1919016, 1875855, 990503, -2110838),
    (2154670, 2490358, -2304643, 2515496, 2389183, -1903320, -1919016, -4843161, -1894610, 889230, 559009),
    (-862630, 3143596, 200197, -65020, 3814576, -139663, 1875855, -1894610, -4488954, -2842769, 256612),
    (7593, 1486438, 3177425, 24712, 1724469, 2152778, 990503, 889230, -2842769, -4968269, -3068850),
    (2015302, -746760, 2257717, 2200020, -259234, 2771835, -2110838, 559009, 256612, -3068850, -4515006),
)

MASKS = (
    331, 334, 341, 342, 345, 362, 369, 370, 403, 406,
    410, 434, 458, 465, 565, 566, 572, 589, 590, 604,
    611, 614, 617, 625, 659, 661, 666, 668, 675, 678,
    682, 713, 714, 721, 820, 841, 852, 866, 916, 930,
    1063, 1069, 1077, 1125, 1163, 1166, 1177, 1180, 1187, 1196,
    1201, 1225, 1228, 1249, 1301, 1302, 1308, 1315, 1322, 1324,
    1330, 1353, 1356, 1377, 1418, 1425, 1574, 1580, 1612, 1633,
    1674, 1681, 1812, 1826,
)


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
            if (p, m, f) != (3, 8, 0):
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


def upper():
    unit = factorial(N)
    # A singleton, a pair, or at least six triples.
    small = max(j + max(by_edges(0, N-j))//unit for j in (1, 2))
    pairs = max(by_edges(0, N)[1:])//unit
    sums = combine([by_edges(1, 10)]*11)
    many = max(sums[18::3])//unit
    assert (small, pairs, many) == (133, 216, 217)

    # Distribute members of size >= 7 over their six-subsets.
    for j in range(3):
        assert 28*factorial(6)*(j*weight(6, 1) + max(by_edges(6, 5-j))) <= 11*unit

    # c triples, a fours, b blocked fives. See the shadow argument.
    cases = []
    for c in range(6):
        triple_bound = 28*c - comb(c, 2) - 6*min(comb(c, 2), 3*c//2)
        if c == 4:
            triple_bound = max(triple_bound, 76)
        for a in range(83):
            b = max(triple_bound, 5*a, 7*a-comb(a, 2))
            penalty = 5*b - 19*(a+c)
            assert penalty >= 0
            if penalty >= 17:
                continue
            # A family of 218 would have no members larger than six.
            for t in range(133):
                q = 218-a-c-t
                if q >= 0 and 7*t+2*q <= 924 and t+3*q+b <= 462:
                    cases.append((a, c, t, q))
    assert cases == [(0, 0, 96, 122), (0, 0, 97, 121), (1, 0, 98, 119)]

    # In a pair link with <= 4 unused slots the triple count h
    # cannot exceed 20. In a saturated link it cannot exceed 16
    # by the seven-cycle argument in the accompanying proof.
    for h in range(21, 25):
        free = 126 - 6*h + 3*h//2 - h%2
        assert 4*free < 2*(84-h)-4
    for a, c, t, q in cases:
        unused = 2*(462-t-7*a)-6*q
        assert unused in (0, 4)
        if a:
            assert not unused
            # One common vertex with the blocked four-set gives
            # odd h <= 20. Two give all k_i divisible by three.
            one = max(h for h in range(21) if (83-h) % 2 == 0)
            two = max(h for h in range(25) if (77-h) % 2 == 0
                      and 3*h <= 9*(8//3*3))
            assert 10*t > 21*16 + 28*one + 6*two
        else:
            exceptional = 10*(unused//2)
            assert 10*t > 16*(55-exceptional) + 20*exceptional
    return max(small, pairs, many, 218-1)


def main():
    assert len(A) == N and all(len(row) == N for row in A)
    assert all(type(a) is int for row in A for a in row)
    assert A == tuple(zip(*A))
    assert len(MASKS) == len(set(MASKS)) == 74
    assert all(type(m) is int and m.bit_count() == 5 for m in MASKS)
    found = tuple(m for m in range(1, 1 << N) if verify(m))
    assert found == MASKS
    lo = len(found)
    check_links()
    hi = max(1, upper())
    assert lo <= hi == 217
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
