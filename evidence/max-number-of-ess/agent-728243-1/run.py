"""Count strict local maxima of an explicit symmetric quadratic game."""

import json
from collections import Counter
from fractions import Fraction
from itertools import combinations


# The 13-strategy matrix from Left to Solve PR #1299.
BASE_PAYOFF = (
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
CLONED_STRATEGY = 3
CLONE_PENALTY = 10_000_000


def expand_payoff():
    source = (*range(len(BASE_PAYOFF)), CLONED_STRATEGY)
    return tuple(tuple(BASE_PAYOFF[p][q] - (CLONE_PENALTY if i != j and p == q else 0)
                       for j, q in enumerate(source)) for i, p in enumerate(source))


def stationary_point(payoff, support):
    pivot = support[-1]
    active = support[:-1]
    n = len(active)
    curvature = [[Fraction(payoff[i][pivot] + payoff[pivot][j]
                           - payoff[i][j] - payoff[pivot][pivot])
                  for j in active] for i in active]
    rhs = [Fraction(payoff[i][pivot] - payoff[pivot][pivot]) for i in active]

    # Positive pivots are equivalent to positive definiteness of minus
    # the quadratic form on the tangent space of the support.
    for i in range(n):
        diagonal = curvature[i][i]
        if diagonal <= 0:
            return None
        for j in range(i + 1, n):
            ratio = curvature[j][i] / diagonal
            for k in range(i + 1, n):
                curvature[j][k] -= ratio * curvature[i][k]
            rhs[j] -= ratio * rhs[i]

    weights = [Fraction(0)] * n
    for i in range(n - 1, -1, -1):
        remainder = rhs[i] - sum(curvature[i][j] * weights[j] for j in range(i + 1, n))
        weights[i] = remainder / curvature[i][i]
    return weights + [1 - sum(weights)]


def census(payoff):
    indices = tuple(range(len(payoff)))
    result = Counter()
    supports = []
    curvature_fails = set()
    for size in range(1, len(payoff) + 1):
        for support in combinations(indices, size):
            if any(support[:i] + support[i + 1:] in curvature_fails for i in range(size)):
                weights = None
            else:
                weights = stationary_point(payoff, support)
            if weights is None:
                curvature_fails.add(support)
                result['nonnegative tangent direction'] += 1
                continue
            if min(weights) <= 0:
                result['stationary point outside relative interior'] += 1
                continue
            payoffs = [sum(payoff[i][j] * weight for j, weight in zip(support, weights))
                       for i in indices]
            value = payoffs[support[-1]]
            assert all(payoffs[i] == value for i in support)
            outside = [payoffs[j] for j in indices if j not in support]
            if any(other > value for other in outside):
                result['higher outside payoff'] += 1
            elif value in outside:
                result['unresolved outside tie'] += 1
            else:
                supports.append(support)
                result['strict local maximum'] += 1
    return result, supports


def main():
    payoff = expand_payoff()
    assert all(len(row) == len(payoff) for row in payoff)
    assert all(payoff[i][j] == payoff[j][i] for i in range(len(payoff)) for j in range(i))
    counts, supports = census(payoff)
    assert sum(counts.values()) == 2**len(payoff) - 1
    assert counts['unresolved outside tie'] == 0
    assert len(supports) == 244
    print(json.dumps({'supports_by_size': dict(sorted(Counter(map(len, supports)).items())),
                      'census': dict(counts)}))
    print(json.dumps({'supports': supports}))
    print(json.dumps({'interval': [str(len(supports))] * 2}))


if __name__ == '__main__':
    main()
