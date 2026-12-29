"""Exact count certificate for 16 strategies and a universal upper bound."""

if not __debug__:
    raise SystemExit(1)

from functools import cache, lru_cache
from math import factorial, gcd
import json

N = 16
A = (
    (-389498552565, -231433551631, -211415427977, -37642275125, 123756208085, 107699373495, -37642275125, 123756208085, 107699373495, -19723147336, 130003775913, 110815692054, 201540268388, 99890705501, -51435816056, -10063877707),
    (-231433551631, -387530036850, -205926429509, 123756208085, -28992125714, 116203387875, 123756208085, -28992125714, 116203387875, 117260012530, -37312285208, 120658210458, 8640118868, -33110117453, 57011414847, 219388103795),
    (-211415427977, -205926429509, -356125057388, 107699373495, 116203387875, -66723926158, 107699373495, 116203387875, -66723926158, 113198766909, 94965848097, -67533381354, -36411811421, 138301397449, 187293381825, -36837986167),
    (-37642275125, 123756208085, 107699373495, -389498552565, -231433551631, -211415427977, -37642275125, 123756208085, 107699373495, -19723147336, 130003775913, 110815692054, 201540268388, 99890705501, -51435816056, -10063877707),
    (123756208085, -28992125714, 116203387875, -231433551631, -387530036850, -205926429509, 123756208085, -28992125714, 116203387875, 117260012530, -37312285208, 120658210458, 8640118868, -33110117453, 57011414847, 219388103795),
    (107699373495, 116203387875, -66723926158, -211415427977, -205926429509, -356125057388, 107699373495, 116203387875, -66723926158, 113198766909, 94965848097, -67533381354, -36411811421, 138301397449, 187293381825, -36837986167),
    (-37642275125, 123756208085, 107699373495, -37642275125, 123756208085, 107699373495, -389498552565, -231433551631, -211415427977, -19723147336, 130003775913, 110815692054, 201540268388, 99890705501, -51435816056, -10063877707),
    (123756208085, -28992125714, 116203387875, 123756208085, -28992125714, 116203387875, -231433551631, -387530036850, -205926429509, 117260012530, -37312285208, 120658210458, 8640118868, -33110117453, 57011414847, 219388103795),
    (107699373495, 116203387875, -66723926158, 107699373495, 116203387875, -66723926158, -211415427977, -205926429509, -356125057388, 113198766909, 94965848097, -67533381354, -36411811421, 138301397449, 187293381825, -36837986167),
    (-19723147336, 117260012530, 113198766909, -19723147336, 117260012530, 113198766909, -19723147336, 117260012530, 113198766909, -405210956821, -232658732714, -220735961907, 212040049691, 90462842316, -64697343079, 11272652845),
    (130003775913, -37312285208, 94965848097, 130003775913, -37312285208, 94965848097, 130003775913, -37312285208, 94965848097, -232658732714, -360672481194, -198069624640, 14362352027, -25965060171, 61324628234, 225072146855),
    (110815692054, 120658210458, -67533381354, 110815692054, 120658210458, -67533381354, 110815692054, 120658210458, -67533381354, -220735961907, -198069624640, -351846503300, -28502288832, 129844010882, 161477447760, -49653619442),
    (201540268388, 8640118868, -36411811421, 201540268388, 8640118868, -36411811421, 201540268388, 8640118868, -36411811421, 212040049691, 14362352027, -28502288832, -406469612789, -219950535803, 2527443039, -145402258346),
    (99890705501, -33110117453, 138301397449, 99890705501, -33110117453, 138301397449, 99890705501, -33110117453, 138301397449, 90462842316, -25965060171, 129844010882, -219950535803, -295432361287, -204311982336, -46607647531),
    (-51435816056, 57011414847, 187293381825, -51435816056, 57011414847, 187293381825, -51435816056, 57011414847, 187293381825, -64697343079, 61324628234, 161477447760, 2527443039, -204311982336, -330787943084, -151354655442),
    (-10063877707, 219388103795, -36837986167, -10063877707, 219388103795, -36837986167, -10063877707, 219388103795, -36837986167, 11272652845, 225072146855, -49653619442, -145402258346, -46607647531, -151354655442, -453134034732),
)

MASKS = (
    4701, 4702, 4715, 4718, 4723, 4725, 4813, 4814, 4841, 4849,
    4939, 4942, 4953, 4977, 5003, 5005, 5017, 5033, 5709, 5710,
    5737, 5745, 5961, 6025, 6739, 6741, 6746, 6762, 6795, 6797,
    6809, 6825, 6858, 6865, 6986, 6993, 7243, 7245, 7257, 7273,
    7369, 7497, 7754, 7761, 7817, 8933, 8934, 8940, 8948, 8989,
    8990, 9003, 9006, 9011, 9013, 9052, 9059, 9062, 9076, 9116,
    9123, 9125, 9132, 9829, 9830, 9836, 9844, 9997, 9998, 10025,
    10033, 10060, 10081, 10124, 10145, 10333, 10334, 10347, 10350, 10355,
    10357, 10445, 10446, 10473, 10481, 10571, 10574, 10585, 10609, 10635,
    10637, 10649, 10665, 10844, 10851, 10854, 10868, 10956, 10977, 11019,
    11022, 11033, 11057, 11148, 11169, 11356, 11363, 11365, 11372, 11468,
    11489, 11531, 11533, 11545, 11561, 11596, 11617, 12892, 12899, 12902,
    12916, 13004, 13025, 13067, 13070, 13081, 13105, 13196, 13217, 13900,
    13921, 14089, 14411, 14414, 14425, 14449, 14537, 14729, 14922, 14929,
    14985, 15436, 15457, 15625, 17703, 17710, 17717, 17724, 17766, 17780,
    17829, 17836, 17892, 18214, 18228, 18340, 18599, 18606, 18613, 18620,
    18662, 18676, 18711, 18718, 18739, 18746, 18774, 18802, 18837, 18844,
    18851, 18858, 18900, 18914, 19110, 19124, 19222, 19250, 19348, 19362,
    19621, 19628, 19684, 19733, 19740, 19747, 19754, 19796, 19810, 20132,
    20244, 20258, 21077, 21078, 21098, 21106, 21133, 21134, 21148, 21155,
    21158, 21161, 21169, 21172, 21204, 21218, 21267, 21270, 21274, 21298,
    21322, 21329, 21386, 21393, 21396, 21410, 21581, 21582, 21596, 21603,
    21606, 21609, 21617, 21620, 21708, 21729, 21732, 21771, 21774, 21785,
    21788, 21795, 21809, 21833, 21897, 21900, 21921, 22100, 22114, 22156,
    22177, 22180, 22282, 22289, 22292, 22306, 22611, 22614, 22618, 22642,
    22667, 22670, 22681, 22684, 22691, 22705, 22730, 22737, 22740, 22754,
    22803, 22810, 22922, 22929, 23626, 23633, 23636, 23650, 23689, 23692,
    23713, 23818, 23825, 25253, 25254, 25260, 25268, 25365, 25366, 25386,
    25394, 25428, 25442, 25492, 25506, 25701, 25702, 25708, 25716, 25828,
    25869, 25870, 25884, 25891, 25897, 25905, 25932, 25953, 25996, 26017,
    26276, 26388, 26402, 26709, 26710, 26730, 26738, 26765, 26766, 26780,
    26787, 26793, 26801, 26836, 26850, 26899, 26906, 26954, 26961, 27018,
    27025, 27220, 27234, 27276, 27297, 27402, 27409, 27732, 27746, 27788,
    27809, 27914, 27921, 29268, 29282, 29324, 29345, 29450, 29457, 29772,
    29793, 29961, 30794, 30801, 30857, 33949, 33950, 33963, 33966, 33971,
    33973, 34005, 34006, 34026, 34034, 34131, 34134, 34138, 34162, 34195,
    34197, 34202, 34218, 34453, 34454, 34474, 34482, 34642, 34706, 35475,
    35478, 35482, 35506, 35538, 35730, 35987, 35989, 35994, 36010, 36050,
    36178, 37461, 37462, 37482, 37490, 37517, 37518, 37525, 37526, 37545,
    37546, 37553, 37554, 37706, 37713, 37714, 37770, 37777, 37778, 37965,
    37966, 37973, 37974, 37993, 37994, 38001, 38002, 38029, 38030, 38057,
    38065, 38217, 38218, 38225, 38281, 38282, 38289, 39506, 39562, 39569,
    40010, 40017, 40018, 40073, 40074, 40081, 41621, 41622, 41628, 41635,
    41637, 41642, 41644, 41650, 41684, 41698, 41747, 41749, 41754, 41770,
    41810, 41812, 41826, 41874, 42069, 42070, 42076, 42083, 42085, 42090,
    42092, 42098, 42125, 42126, 42153, 42161, 42188, 42209, 42251, 42253,
    42265, 42281, 42314, 42316, 42321, 42337, 42378, 42385, 42580, 42594,
    42636, 42657, 42762, 42769, 43091, 43093, 43098, 43114, 43147, 43149,
    43161, 43177, 43210, 43217, 43338, 43345, 43602, 43604, 43618, 43658,
    43660, 43665, 43681, 43786, 43793, 44114, 44170, 44177, 45652, 45666,
    45708, 45729, 45834, 45841, 46156, 46177, 46345, 47178, 47185, 47241,
    50332, 50339, 50341, 50348, 50388, 50402, 50404, 50451, 50453, 50458,
    50460, 50467, 50474, 50516, 50530, 50836, 50850, 50852, 50962, 50964,
    50978, 51347, 51349, 51354, 51356, 51363, 51370, 51410, 51412, 51426,
    51475, 51482, 51538, 51860, 51874, 51986, 53908, 53922, 54034, 54356,
    54370, 54412, 54433, 54538, 54545, 55378, 55434, 55441, 58004, 58018,
    58130, 58452, 58466, 58508, 58529, 58634, 58641, 59474, 59530, 59537,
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
    pay = [sum(a * u for a, u in zip(row, z)) for row in A]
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
def unrestricted(p, m, forbidden=0):
    if m == 0 or p >= N-1:
        return 0
    return max(t * weight(p, 1) + no_singles(p, m-t, max(0, forbidden-2*t))
               for t in range(min(m, 2)+1))


@lru_cache(maxsize=30000)
def allocate(score, m, left, top, budget):
    # Pick degrees in nonincreasing order. Budget limits total excess
    # over degree two. A negative result means infeasibility.
    if top <= 2:
        if left > m*top:
            return -1
        # With degrees at most two, the value is affine in the
        # number of twos. Choose the better endpoint.
        twos = max(0, left-m)
        if top == 2 and score[0]+score[2] >= 2*score[1]:
            twos = left//2
        ones = left-2*twos
        return (m-ones-twos)*score[0]+ones*score[1]+twos*score[2]
    if left == 0:
        return m*score[0]
    if m == 0 or left > m*top:
        return -1
    best = -1
    for d in range((left+m-1)//m, min(left, top, budget+2)+1):
        tail = allocate(score, m-1, left-d, d, budget-max(0, d-2))
        if tail >= 0:
            best = max(best, tail + score[d])
    return best


@cache
def no_singles(p, m, forbidden=0, degree=2):
    if m < 2 or p >= N-2:
        return 0
    return max(by_edges(p, m, forbidden, degree))


@cache
def by_edges(p, m, forbidden, degree):
    bounds = []
    cap = min(degree+2 if forbidden else 2, m-1)
    for edges in range(min(m, m*(m-1)//2 - forbidden)+1):
        total = 2*(edges+forbidden)
        if total > cap*m:
            break
        score = []
        penalty = 0
        slope = None
        reg_slope = 0
        for d in range(cap+1):
            a = m-1-d
            # Retain either graph separately or their union.
            keep = max(0, edges-2*d)
            if degree == 2:
                keep = max(keep, forbidden-2*d)
            if a < 2 or p+1 >= N-2:
                options = (0,)
            else:
                options = by_edges(p+1, a, keep, 2)
                both = edges+forbidden-cap*d
                if both > keep and a <= 8:
                    other = by_edges(p+1, a, both, cap)
                    options = tuple(map(min, options, other)) or (0,)
            v = max(options)
            # Each missing link edge below the cap a costs at least loss.
            loss = min(((v-w)//(a-k) for k,w in enumerate(options) if k < a),
                       default=None)
            if loss is not None:
                slope = loss if slope is None else min(loss,slope)
            # In a regular union, a common optimal link count k
            # is impossible if m*k is not divisible by three.
            if total == m*d:
                reg_slope = loss or 0
                k = options.index(v)
                if m*k % 3:
                    penalty = v - max(options[:k] + options[k+1:], default=0)
            score.append(v)
        # Above degree 2, the excess must come from the incoming graph.
        # When both degree caps are 2 the same holds with roles reversed.
        budget = 2*forbidden if degree > 2 else 2*min(edges, forbidden)
        # Pad the degree-one case for the affine calculation.
        value = allocate(tuple(score+[0]), m, total, cap, budget)
        # The sum of (a_i - k_i) is capacity minus three per triple.
        # It cannot be one: the missing pair incidences have even
        # degree at each vertex. Use the least possible residue lift.
        deficit = (0, 4, 2)[(m*(m-1)-total) % 3]
        deduction = deficit*(slope or 0)
        if value >= 0:
            value = max(0,value-deduction)
        penalty = max(penalty, deficit*reg_slope)
        if penalty > deduction and value >= 0:
            # Compare regular lists with nonregular lists, whose
            # maximum degree strictly exceeds the integral average.
            avg = total//m
            value = m*score[avg]-penalty
            for d in range(avg+1, min(cap, total, budget+2)+1):
                tail = allocate(tuple(score+[0]), m-1, total-d, d,
                                budget-max(0, d-2))
                if tail >= 0:
                    value = max(value, score[d]+tail-deduction)
        # Upper bound for the size of an independent set.
        alpha = min(N-1-p, m-(edges+1)//2, m-(forbidden+degree-1)//degree,
                    m-(edges+forbidden+cap-1)//cap)
        if value > 0:
            if alpha < 3:
                value = 0
            else:
                # The sum for sizes three and up is a multiple of step.
                step = gcd(*(weight(p, s) for s in range(3, alpha+1)))
                value -= value%step
        bounds.append(edges*weight(p, 2)+value if value >= 0 else 0)
    return tuple(bounds) or (0,)


def main():
    assert len(A) == N and all(len(row) == N for row in A)
    assert all(type(a) is int for row in A for a in row)
    assert A == tuple(zip(*A))
    assert all(type(m) is int for m in MASKS)
    assert len(set(MASKS)) == len(MASKS) == 570
    # All supports have size seven, so distinct masks are incomparable.
    for mask in MASKS:
        verify(mask)

    # A full support excludes every other support.
    hi = max(1, unrestricted(0, N) // factorial(N))
    lo = len(MASKS)
    assert lo <= hi and hi == 5356
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
