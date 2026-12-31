"""Finite-dimensional lower bound for symmetric games on the simplex."""

from fractions import Fraction
from math import comb
import json


BASE = (
    (-3383431796, -1017173980, -1833181193, -773017681, 1548908816, 718296102, 913221642, -392522529, 1150398599, 1722330120, 2978306934, 769682752),
    (-1017173980, -2743957469, -1301916526, 1207561467, 367672164, 1802728645, 1532678616, 1854981479, 1207237928, -401126682, -342123755, -146200059),
    (-1833181193, -1301916526, -2872634672, 1657418082, 1422684623, 874748369, -827179744, 853578713, 100892132, 472078505, 1963126412, 2275500268),
    (-773017681, 1207561467, 1657418082, -2907315013, -874885791, -1455828417, 844191308, -1062465739, 1222977734, 1834399026, 210082159, -1300933074),
    (1548908816, 367672164, 1422684623, -874885791, -2693533326, -2034443449, -543658436, 1757777627, 1578769737, 1104201748, -2917662418, -440683233),
    (718296102, 1802728645, 874748369, -1455828417, -2034443449, -2974152896, -1836869803, 487251728, 989913742, 2114846607, -1071076206, 754961213),
    (913221642, 1532678616, -827179744, 844191308, -543658436, -1836869803, -3045082748, 337808780, -747484873, 688662338, 20725159, 2342032936),
    (-392522529, 1854981479, 853578713, -1062465739, 1757777627, 487251728, 337808780, -3360405248, -2038109655, -782517869, 2317988903, -785542188),
    (1150398599, 1207237928, 100892132, 1222977734, 1578769737, 989913742, -747484873, -2038109655, -2875065800, -2236350211, 1024024279, 143754599),
    (1722330120, -401126682, 472078505, 1834399026, 1104201748, 2114846607, 688662338, -782517869, -2236350211, -3223601377, -592751091, -1024717983),
    (2978306934, -342123755, 1963126412, 210082159, -2917662418, -1071076206, 20725159, 2317988903, 1024024279, -592751091, -4440408989, -1278659921),
    (769682752, -146200059, 2275500268, -1300933074, -440683233, 754961213, 2342032936, -785542188, 143754599, -1024717983, -1278659921, -2849526920),
)
# Bit i denotes strategy i in the twelve-strategy game.
MASKS = (
    211, 214, 218, 242, 283, 286, 299, 302, 346, 362,
    403, 406, 426, 434, 555, 558, 563, 565, 572, 587,
    590, 601, 604, 625, 661, 662, 668, 675, 678, 714,
    721, 738, 787, 789, 796, 842, 849, 930, 1165, 1166,
    1173, 1174, 1189, 1190, 1219, 1221, 1226, 1250, 1293, 1294,
    1299, 1301, 1321, 1329, 1353, 1354, 1361, 1441, 1442, 1473,
    1571, 1573, 1580, 1609, 1612, 1633, 1676, 1729, 1804, 1825,
    2119, 2126, 2133, 2140, 2149, 2156, 2243, 2250, 2260, 2274,
    2276, 2323, 2325, 2332, 2339, 2342, 2356, 2371, 2378, 2404,
    2452, 2466, 2595, 2597, 2604, 2627, 2641, 2708, 2724, 2852,
    3141, 3148, 3212, 3220, 3236, 3340, 3361, 3364, 3393, 3649,
)
PARENT = 2


def require(condition):
    if not condition:
        raise ValueError("Certificate failed")


def stationary(A, S):
    """Solve in the basis e_i - e_b and verify strict concavity on this face."""
    b = S[-1]
    indices = S[:-1]
    k = len(indices)
    H = [[Fraction(A[i][b] + A[b][j] - A[i][j] - A[b][b])
          for j in indices] for i in indices]
    f = [Fraction(A[i][b] - A[b][b]) for i in indices]
    # Exact LDL^T elimination, applying the same row operations to f.
    for j in range(k):
        require(H[j][j] > 0)
        for i in range(j + 1, k):
            t = H[i][j] / H[j][j]
            for q in range(j, k):
                H[i][q] -= t * H[j][q]
            f[i] -= t * f[j]

    x = [Fraction(0)] * len(A)
    for j in reversed(range(k)):
        rest = sum(H[j][q] * x[indices[q]] for q in range(j + 1, k))
        x[indices[j]] = (f[j] - rest) / H[j][j]
    x[b] = 1 - sum(x)
    require(all(x[i] > 0 for i in S))
    require(sum(x) == 1)
    u = [sum(row[j] * x[j] for j in S) for row in A]
    require(all(u[i] == u[b] for i in S))
    require(all(u[i] < u[b] for i in range(len(A)) if i not in S))


def verify(A, masks):
    n = len(A)
    require(all(len(row) == n for row in A))
    require(all(A[i][j] == A[j][i] for i in range(n) for j in range(n)))
    require(len(set(masks)) == len(masks))
    for mask in masks:
        require(0 < mask < 1 << n and mask.bit_count() == 5)
        stationary(A, [i for i in range(n) if mask >> i & 1])


def main():
    require(len(BASE) == 12 and len(MASKS) == 110)
    verify(BASE, MASKS)
    indices = list(range(12)) + [PARENT]
    A = [[BASE[i][j] for j in indices] for i in indices]
    A[PARENT][12] -= 1
    A[12][PARENT] -= 1
    bit = 1 << PARENT
    extra = tuple((m ^ bit) | (1 << 12) for m in MASKS if m & bit)
    require(len(extra) == 56)
    supports = MASKS + extra
    verify(A, supports)
    print(json.dumps({"interval": [str(len(supports)), str(comb(13, 6))]}))


if __name__ == "__main__":
    main()
