"""Exact count certificate for 15 strategies and a universal upper bound."""

if not __debug__:
    raise SystemExit(1)

from functools import cache
from math import factorial, gcd
import json

N = 15
A = (
    (-1315702673650, -668709511246, -866068854646, 20107949013, 359101031470, 447640433077, -264538831820, 476756861896, 411630587816, -243898821197, 492628717976, 385662527263, -194963254633, 517813089668, 382459011392),
    (-668709511246, -1512663291126, -664549078725, 358719418678, -722047727602, 347452503249, 477697910974, -213740594868, 494871686808, 482644594234, -146493433442, 439542709073, 504148008613, -148594319968, 470964971901),
    (-866068854646, -664549078725, -1269176635738, 447454538425, 346015630622, 22860116312, 377314734678, 480603441831, -203314604567, 360613554324, 464094087380, -286993240314, 421633467809, 500225020222, -241206793425),
    (20107949013, 358719418678, 447454538425, -1315838750197, -668646385241, -866672792642, -265193600301, 475765379467, 411855707716, -244566270318, 492719910776, 385406593525, -193928876722, 518206721791, 383437901601),
    (359101031470, -722047727602, 346015630622, -668646385241, -1512319899710, -663374343238, 477124605172, -214748050243, 494645109109, 482586373258, -146128218412, 439735862252, 504384817458, -148880798376, 471116138871),
    (447640433077, 347452503249, 22860116312, -866672792642, -663374343238, -1269742194315, 375739932317, 480044954754, -203754552755, 359460749558, 464932733080, -287333697110, 421666871648, 500981692878, -240802035191),
    (-264538831820, 477697910974, 377314734678, -265193600301, 477124605172, 375739932317, -1523521613383, -706960080548, -603210037687, -212964155243, 380182316535, 512276380458, -265672827825, 584594335535, 865091626845),
    (476756861896, -213740594868, 480603441831, 475765379467, -214748050243, 480044954754, -706960080548, -1450695050616, -768402220149, 582987577649, -314337021270, 381254110671, 348924161589, -276771043002, 607444747473),
    (411630587816, 494871686808, -203314604567, 411855707716, 494645109109, -203754552755, -603210037687, -768402220149, -1609343070439, 895821289405, 524011668318, -231410675282, 421843267295, 359431344805, -238058565802),
    (-243898821197, 482644594234, 360613554324, -244566270318, 482586373258, 359460749558, -212964155243, 582987577649, 895821289405, -1548252226893, -722766853352, -594685369710, -206886151385, 352926533021, 493246417230),
    (492628717976, -146493433442, 464094087380, 492719910776, -146128218412, 464932733080, 380182316535, -314337021270, 524011668318, -722766853352, -1368831196767, -751536794678, 513585706509, -335402477956, 385673941670),
    (385662527263, 439542709073, -286993240314, 385406593525, 439735862252, -287333697110, 512276380458, 381254110671, -231410675282, -594685369710, -751536794678, -1647335547146, 958272780284, 584073789808, -161560740084),
    (-194963254633, 504148008613, 421633467809, -193928876722, 504384817458, 421666871648, -265672827825, 348924161589, 421843267295, -206886151385, 513585706509, 958272780284, -1528601128405, -771151427286, -613167491412),
    (517813089668, -148594319968, 500225020222, 518206721791, -148880798376, 500981692878, 584594335535, -276771043002, 359431344805, 352926533021, -335402477956, 584073789808, -771151427286, -1465140550273, -763397735516),
    (382459011392, 470964971901, -241206793425, 383437901601, 471116138871, -240802035191, 865091626845, 607444747473, -238058565802, 493246417230, 385673941670, -161560740084, -613167491412, -763397735516, -1564356511613),
)

MASKS = (
    5349, 5350, 5356, 5364, 5405, 5406, 5419, 5422, 5427, 5429, 5468, 5475, 5478, 5492,
    5532, 5539, 5541, 5548, 5797, 5798, 5804, 5812, 5916, 5923, 5926, 5940, 6301, 6302,
    6315, 6318, 6323, 6325, 6357, 6358, 6378, 6386, 6483, 6486, 6490, 6514, 6547, 6549,
    6554, 6570, 6812, 6819, 6822, 6836, 6868, 6882, 6931, 6934, 6938, 6962, 7060, 7074,
    7324, 7331, 7333, 7340, 7380, 7394, 7435, 7438, 7449, 7473, 7498, 7505, 7508, 7522,
    7562, 7569, 7946, 7953, 7956, 7970, 8933, 8934, 8940, 8948, 8989, 8990, 9003, 9006,
    9011, 9013, 9052, 9059, 9062, 9076, 9116, 9123, 9125, 9132, 9829, 9830, 9836, 9844,
    9997, 9998, 10025, 10033, 10060, 10081, 10124, 10145, 10333, 10334, 10347, 10350,
    10355, 10357, 10445, 10446, 10473, 10481, 10571, 10574, 10585, 10609, 10635, 10637,
    10649, 10665, 10844, 10851, 10854, 10868, 10956, 10977, 11019, 11022, 11033, 11057,
    11148, 11169, 11356, 11363, 11365, 11372, 11468, 11489, 11531, 11533, 11545, 11561,
    11596, 11617, 12965, 12966, 12972, 12980, 13077, 13078, 13098, 13106, 13140, 13154,
    13204, 13218, 13413, 13414, 13420, 13428, 13581, 13582, 13609, 13617, 13644, 13665,
    13708, 13729, 14100, 14114, 14428, 14435, 14438, 14452, 14477, 14478, 14505, 14513,
    14548, 14562, 14666, 14673, 14676, 14690, 14730, 14737, 14988, 15009, 15114, 15121,
    15500, 15521, 17053, 17054, 17067, 17070, 17075, 17077, 17116, 17123, 17126, 17140,
    17235, 17238, 17242, 17266, 17291, 17294, 17305, 17329, 17354, 17361, 17364, 17378,
    17501, 17502, 17515, 17518, 17523, 17525, 17613, 17614, 17641, 17649, 17739, 17742,
    17753, 17777, 17803, 17805, 17817, 17833, 18005, 18006, 18026, 18034, 18061, 18062,
    18089, 18097, 18132, 18146, 18250, 18257, 19083, 19086, 19097, 19121, 19146, 19153,
    19154, 19156, 19170, 19282, 19539, 19541, 19546, 19562, 19595, 19597, 19609, 19625,
    19658, 19665, 19786, 19793, 20050, 21148, 21155, 21158, 21172, 21267, 21270, 21274,
    21298, 21386, 21393, 21396, 21410, 21596, 21603, 21606, 21620, 21708, 21729, 21771,
    21774, 21785, 21809, 21900, 21921, 22100, 22114, 22156, 22177, 22282, 22289, 22292,
    22306, 22611, 22614, 22618, 22642, 22667, 22670, 22681, 22705, 22730, 22737, 22922,
    22929, 23122, 23636, 23650, 23692, 23713, 25244, 25251, 25253, 25260, 25363, 25365,
    25370, 25386, 25428, 25442, 25482, 25489, 25692, 25699, 25701, 25708, 25804, 25825,
    25867, 25869, 25881, 25897, 25932, 25953, 26196, 26210, 26252, 26273, 26378, 26385,
    26699, 26702, 26713, 26737, 26825, 27017, 27210, 27217, 27218, 27220, 27234, 27273,
    27276, 27297, 27402, 27409, 27722, 27729, 27785, 30794, 30801, 30804, 30818, 30857,
)


def verify(mask):
    assert 0 < mask < (1 << N) and mask.bit_count() == 7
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
    assert all(10**6 * v > 2218 * det for v in z if v)
    pay = [sum(a * u for a, u in zip(row, z)) for row in A]
    for i, value in enumerate(pay):
        if z[i]:
            assert value == pay[b]
        else:
            assert pay[b] - value > 902 * det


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
        leaves = p == 5 and m == 10 and not f and e >= 5
        if leaves:
            saved = [[max(by_edges(6, 9-d, e-2*d+j)) for j in range(d+1)]
                     for d in range(3)]

        budget = 2*f if degree > 2 else 2*min(e, f)
        best = 0
        for degrees in degree_lists(m, total, cap, budget):
            if sum(scores[d] for d in degrees) <= best:
                continue
            if degrees[0] != degrees[-1] and not (
                    degree == 2 and (p == 6 or leaves)):
                best = sum(scores[d] for d in degrees)
                continue
            # Sum of link edge counts is three times the triple count.
            sums = combine(options[d] for d in degrees)
            value = 0
            for t in range(0, len(sums), 3):
                deficit = capacity-t
                if deficit == 1:
                    continue
                b = sums[t]
                if leaves and e == 10 and deficit < 5:
                    # No five-set. After triples only four-sets remain.
                    b -= (b - t//3 * weight(p, 3)) % weight(p, 4)
                value = max(value, b)
            if leaves:
                # Each leaf contributes once at its sole neighbor.
                saved_sums = combine(saved[d] for d in degrees)
                value = min(value, saved_sums[degrees.count(1)])
            best = max(best, value)
        step = gcd(*(weight(p, s) for s in range(3, alpha+1)))
        bounds.append(e*weight(p, 2) + best - best%step)
    return tuple(bounds) or (0,)


def upper():
    return max(t + max(by_edges(0, N-t)) // factorial(N) for t in range(3))


def main():
    assert len(A) == N and all(len(row) == N for row in A)
    assert all(type(a) is int for row in A for a in row)
    assert A == tuple(zip(*A))
    assert all(type(m) is int for m in MASKS)
    assert len(set(MASKS)) == len(MASKS) == 374
    # All supports have size seven, so distinct masks are incomparable.
    for mask in MASKS:
        verify(mask)

    # A full support excludes every other support.
    hi = max(1, upper())
    lo = len(MASKS)
    assert lo <= hi and hi == 2822
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
