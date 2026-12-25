"""Exact census for a symmetric 13-strategy partnership game, standard library only."""
from collections import Counter
from fractions import Fraction as Q
import json

A = (
    (1679686, 1881875, 2592467, 1745020, 2055587, 2685389, 3098220, 2721130, 2055809, 3419870, 2575613, 3328443, 2641884),
    (1881875, 371138, 1678957, 1943565, 2714750, 2201053, 2804635, 4022079, 2910035, 2847724, 2234038, 2797855, 3798227),
    (2592467, 1678957, 1682386, 1838586, 3116448, 2829485, 2386228, 3055076, 3233407, 1807864, 2775393, 2199695, 2973280),
    (1745020, 1943565, 1838586, 1, 2666954, 3913911, 3072052, 2187608, 2908329, 2461690, 3801332, 3371366, 2479680),
    (2055587, 2714750, 3116448, 2666954, 1650570, 1813454, 2575893, 1798948, 2063758, 3441230, 2512511, 3342904, 2679240),
    (2685389, 2201053, 2829485, 3913911, 1813454, 314865, 1673834, 1971775, 2925477, 2909380, 2127690, 2863364, 3873559),
    (3098220, 2804635, 2386228, 3072052, 2575893, 1673834, 1691394, 1819713, 3237069, 1834125, 2689982, 2213908, 3009022),
    (2721130, 4022079, 3055076, 2187608, 1798948, 1971775, 1819713, 10467, 2935078, 2378635, 3656421, 3276183, 2442454),
    (2055809, 2910035, 3233407, 2908329, 2063758, 2925477, 3237069, 2935078, 1121502, 3460036, 1758327, 2580207, 1481101),
    (3419870, 2847724, 1807864, 2461690, 3441230, 2909380, 1834125, 2378635, 3460036, 894687, 2855726, 1420859, 2367819),
    (2575613, 2234038, 2775393, 3801332, 2512511, 2127690, 2689982, 3656421, 1758327, 2855726, 1277554, 1881783, 2276727),
    (3328443, 2797855, 2199695, 3371366, 3342904, 2863364, 2213908, 3276183, 2580207, 1420859, 1881783, 1070586, 1914377),
    (2641884, 3798227, 2973280, 2479680, 2679240, 3873559, 3009022, 2442454, 1481101, 2367819, 2276727, 1914377, 698492),
)

# Bit i indicates that strategy i (0-based) has positive frequency.
SUPPORTS = (
    333, 334, 348, 364, 453, 454, 468, 484, 787, 790, 794, 809, 810, 812,
    817, 820, 835, 837, 842, 852, 865, 914, 929, 930, 932, 962, 1165, 1166,
    1180, 1196, 1228, 1353, 1354, 1368, 1384, 1413, 1414, 1428, 1444, 1480, 1561, 1562,
    1564, 1592, 1624, 1667, 1669, 1674, 1681, 1697, 1704, 1729, 1736, 1809, 1812, 1832,
    1857, 1922, 2077, 2078, 2105, 2106, 2137, 2138, 2195, 2197, 2202, 2211, 2213, 2217,
    2257, 2273, 2332, 2360, 2377, 2378, 2408, 2435, 2438, 2442, 2452, 2468, 2472, 2497,
    2579, 2581, 2586, 2609, 2641, 2721, 2836, 2856, 2881, 2946, 3100, 3128, 3160, 3203,
    3205, 3210, 3240, 3265, 3272, 3601, 4141, 4142, 4149, 4150, 4179, 4182, 4186, 4195,
    4197, 4202, 4261, 4262, 4306, 4322, 4396, 4404, 4419, 4421, 4426, 4436, 4516, 4546,
    4643, 4645, 4650, 4658, 4690, 4770, 4882, 4897, 5164, 5172, 5187, 5189, 5193, 5204,
    5208, 5224, 5253, 5254, 5268, 5314, 5320, 5649, 5650, 5652, 5665, 5672, 5697, 5762,
    6172, 6185, 6186, 6196, 6211, 6213, 6217, 6228, 6290, 6292, 6306, 6337, 6440, 6530,
    6674, 6676, 6689, 6721, 7208, 7298,
)

N = 13
EXPECTED = 174


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def strict_curvature(s):
    # A basis for the tangent space of this face is e_i - e_b, i != b.
    # Test positive definiteness of the NEGATIVE of the restricted form.
    b, *other = s
    matrix = [[Q(A[i][b] + A[b][j] - A[i][j] - A[b][b])
               for j in other] for i in other]
    # Recursive Schur complements. A point face has no tangent directions.
    while matrix:
        p = matrix[0][0]
        if p <= 0:
            return False
        first = matrix[0][1:]
        matrix = [[v - row[0] * u / p for v, u in zip(row[1:], first)]
                  for row in matrix[1:]]
    return True


def stationary(s):
    # Solve A_SS x - v 1 = 0 and 1^T x = 1 with a separate payoff variable.
    k = len(s)
    aug = [[Q(A[i][j]) for j in s] + [Q(-1), Q(0)] for i in s]
    aug.append([Q(1)] * k + [Q(0), Q(1)])
    for j in range(k + 1):
        pivot = next((i for i in range(j, k+1) if aug[i][j]), None)
        require(pivot is not None, ("singular system", s))
        aug[pivot], aug[j] = aug[j], aug[pivot]
        p = aug[j][j]
        aug[j] = [value / p for value in aug[j]]
        for i in range(j+1, k+1):
            m = aug[i][j]
            aug[i] = [a - m*b for a, b in zip(aug[i], aug[j])]
    ans = [Q(0)] * (k + 1)
    for i in range(k, -1, -1):
        ans[i] = aug[i][-1] - sum(aug[i][j] * ans[j] for j in range(i+1, k+1))
    return ans[:-1], ans[-1]


def census():
    require(len(A) == N and all(len(row) == N for row in A), "order")
    require(all(type(A[i][j]) is int and A[i][j] == A[j][i]
                for i in range(N) for j in range(N)), "symmetric integer matrix")
    found = []
    tally = Counter()
    weights = []
    gaps = []
    for mask in range(1, 1 << N):
        s = [i for i in range(N) if (mask >> i) & 1]
        if not strict_curvature(s):
            tally["curvature"] += 1
            continue
        x, v = stationary(s)
        require(sum(x) == 1, ("normalization", mask))
        if min(x) <= 0:
            tally["not interior"] += 1
            continue
        pay = [sum(A[i][j] * z for j, z in zip(s, x)) for i in range(N)]
        require(all(pay[i] == v for i in s), ("stationarity", mask))
        outside = [v - pay[j] for j in range(N) if j not in s]
        if any(g < 0 for g in outside):
            tally["higher outside payoff"] += 1
            continue
        # A tied outside strategy would require a second-order boundary test.
        # Stop in that case, never discard one as a non-ESS by default.
        require(all(g > 0 for g in outside), ("unresolved boundary", mask))
        found.append(mask)
        weights.extend(x)
        gaps.extend(outside)
        tally["strict ESS"] += 1
    require(sum(tally.values()) == (1 << N) - 1, "coverage")
    require(tuple(found) == SUPPORTS and len(found) == EXPECTED, "support census")
    require(all(m.bit_count() == 5 for m in found), "support sizes")
    require(min(weights) > Q(1, 207), "weight bound")
    require(min(gaps) > Q(1, 3), "payoff gap bound")
    require(tally == {"curvature": 5900, "not interior": 1544,
                      "higher outside payoff": 573, "strict ESS": 174}, "counts")
    print("order", N, "nonempty supports", sum(tally.values()))
    print("counts", dict(tally))
    print("minimum positive weight", min(weights))
    print("minimum payoff gap", min(gaps))
    print("support masks", *found)
    # U(A) for the displayed game. The maximum U_13 is bounded below by U(A).
    print(json.dumps({"interval": [str(len(found)), str(len(found))]}))


if __name__ == "__main__":
    census()
