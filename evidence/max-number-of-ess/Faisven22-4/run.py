#!/usr/bin/env python3
"""Certified lower bound for max-number-of-ess (n = 12): U_12 >= 112.

Exhibits an explicit 12 x 12 symmetric positive-integer payoff matrix A
(entries in [1, 14146549365]) with EXACTLY 112 evolutionarily stable strategies
(strict local maximizers of x^T A x on the simplex Delta_12), strictly beating
the published per-dimension lower bound U_12 >= 105 (Bomze, Schachinger and
Ullrich 2018) by +7 (+6.7%).

Construction:
  Obtained from the 11 x 11 symmetric integer matrix of PR #1467
  (heitorefernandes-2, U_11 >= 76) by shifting all entries by a constant
  offset = 9999900002 (so every entry is >= 2, preserving x^T A x + offset and
  all ESSs identically on the simplex) and cloning strategy k = 8 (which lies
  in 36 of the 76 ESS supports) into index 11, with cross-payoff
  A[8][11] = A[11][8] = 1 < A[8][8] = 9602472470.
  This yields 76 + 36 = 112 pairwise distinct ESS supports, verified completely
  from scratch below without relying on PR #1467.

Exact verification (100% pure Python 3.12 stdlib, zero floats):
  1. Checks A is a 12 x 12 symmetric integer matrix.
  2. Sets B = c*J - A with c = max(A) + 1 (minimizing x^T B x on Delta_12 is
     identical to maximizing x^T A x).
  3. Runs a complete fraction-free Sylvester/Schur-complement census over all
     2^12 - 1 = 4,095 nonempty subsets of {0..11}, pruning only prefixes whose
     Schur pivot is <= 0.
  4. For every surviving positive-definite principal submatrix B_SS, solves
     B_SS w = det * 1 in exact integers, checks every w_i > 0, checks
     (B w)_j > det strictly for all j not in S (strict complementarity), and
     independently verifies the exact simplex-tangent LDL^T decomposition of
     -B_tan^T A_SS B_tan using Python fractions.Fraction.
  5. Prints {"interval": ["112", "112"]} (single-key format required by
     tools/biology_claim.py).
"""
from fractions import Fraction
import json


A = (
    (8722478319, 10216759475, 10237713821, 8459432142, 9874041652, 10109739926, 8969477068, 9176524806, 10594420844, 11485348602, 10268151475, 10594420844),
    (10216759475, 9219882862, 10247373015, 11510974770, 9285770267, 10602671486, 9636733600, 10594553300, 10144305607, 9265012385, 9979521416, 10144305607),
    (10237713821, 10247373015, 8619536277, 8871656567, 12009589290, 8523128947, 9256907106, 11772369406, 10005380489, 8966482458, 10886168048, 10005380489),
    (8459432142, 11510974770, 8871656567, 2, 10171698662, 12592098139, 11861812511, 12363241032, 10599032430, 10829852967, 7806436163, 10599032430),
    (9874041652, 9285770267, 12009589290, 10171698662, 5983214265, 14146549365, 12223674916, 9014617454, 10063369916, 10543343166, 7415889195, 10063369916),
    (10109739926, 10602671486, 8523128947, 12592098139, 14146549365, 4587127519, 6855424871, 9184161391, 9841891598, 10215002445, 13546517969, 9841891598),
    (8969477068, 9636733600, 9256907106, 11861812511, 12223674916, 6855424871, 5946308711, 9755350008, 10776996239, 10574681690, 12955091169, 10776996239),
    (9176524806, 10594553300, 11772369406, 12363241032, 9014617454, 9184161391, 9755350008, 5134764217, 9854014605, 13181647651, 10420819314, 9854014605),
    (10594420844, 10144305607, 10005380489, 10599032430, 10063369916, 9841891598, 10776996239, 9854014605, 9602472470, 9657188196, 9783963348, 1),
    (11485348602, 9265012385, 8966482458, 10829852967, 10543343166, 10215002445, 10574681690, 13181647651, 9657188196, 7023026204, 9801533588, 9657188196),
    (10268151475, 9979521416, 10886168048, 7806436163, 7415889195, 13546517969, 12955091169, 10420819314, 9783963348, 9801533588, 7299798695, 9783963348),
    (10594420844, 10144305607, 10005380489, 10599032430, 10063369916, 9841891598, 10776996239, 9854014605, 1, 9657188196, 9783963348, 9602472470),
)


def require(cond, msg):
    if not cond:
        raise ArithmeticError(msg)


def quotient(a, b):
    q, r = divmod(a, b)
    require(r == 0, "non-exact integer division")
    return q


def verify_tangent_ldlt_and_kkt(A, S):
    """Independent exact Fraction verification of ESS sufficient conditions (1)-(3)."""
    k = len(S)
    n = len(A)
    b = S[-1]
    m = k - 1
    M = [
        [Fraction(A[S[r]][b] + A[b][S[c]] - A[S[r]][S[c]] - A[b][b]) for c in range(m)]
        for r in range(m)
    ]
    L = [[Fraction(0)] * m for _ in range(m)]
    D = [Fraction(0)] * m
    for i in range(m):
        L[i][i] = Fraction(1)
        s = M[i][i] - sum(L[i][p] * L[i][p] * D[p] for p in range(i))
        require(s > 0, f"non-positive tangent LDL^T pivot at support {S}")
        D[i] = s
        for j in range(i + 1, m):
            num = M[j][i] - sum(L[j][p] * L[i][p] * D[p] for p in range(i))
            L[j][i] = num / D[i]

    rhs = [Fraction(A[S[r]][b] - A[b][b]) for r in range(m)]
    z = [Fraction(0)] * m
    for i in range(m):
        z[i] = rhs[i] - sum(L[i][p] * z[p] for p in range(i))
    y = [Fraction(0)] * m
    for i in range(m - 1, -1, -1):
        y[i] = z[i] / D[i] - sum(L[p][i] * y[p] for p in range(i + 1, m))

    x = [Fraction(0)] * n
    for r in range(m):
        require(y[r] > 0, f"non-positive active weight at support {S}")
        x[S[r]] = y[r]
    xb = Fraction(1) - sum(y)
    require(xb > 0, f"non-positive anchor weight at support {S}")
    x[b] = xb
    require(sum(x) == 1, "simplex normalization failed")

    v = sum(A[b][S[r]] * x[S[r]] for r in range(k))
    s_set = set(S)
    for j in range(n):
        axj = sum(A[j][S[r]] * x[S[r]] for r in range(k))
        if j in s_set:
            require(axj == v, f"active payoff mismatch at {j} for {S}")
        else:
            require(axj < v, f"strict complementarity failed at {j} for {S}")


def exact_census(A):
    n = len(A)
    require(n == 12, "expected n=12")
    require(all(len(row) == n for row in A), "non-square matrix")
    require(all(type(x) is int and x == A[j][i]
                for i, row in enumerate(A) for j, x in enumerate(row)), "not symmetric int")

    c = max(map(max, A)) + 1
    B = [[c - a for a in row] for row in A]
    found = []
    covered = 0

    def inspect(S, equations, det):
        w = {}
        for i, row in zip(reversed(S), reversed(equations)):
            rhs = det * row[n] - sum(row[j] * v for j, v in w.items())
            val = quotient(rhs, row[i])
            if val <= 0:
                return
            w[i] = val
        gaps = [sum(row[j] * v for j, v in w.items()) - det for row in B]
        require(all(gaps[i] == 0 for i in S), "active payoff mismatch")
        if any(gaps[i] <= 0 for i in range(n) if i not in w):
            require(all(gaps[i] != 0 for i in range(n) if i not in w), "boundary tie")
            return
        found.append(S)

    def visit(S, equations, rows, previous):
        nonlocal covered
        start = S[-1] + 1 if S else 0
        for j in range(start, n):
            row = rows[j]
            pivot = row[j]
            if pivot <= 0:
                covered += 1 << (n - 1 - j)
                continue
            covered += 1
            support = S + (j,)
            upper = equations + (row,)
            inspect(support, upper, pivot)
            if j + 1 == n:
                continue
            tail = {}
            for i in range(j + 1, n):
                old = rows[i]
                factor = old[j]
                tail[i] = [0] * (j + 1) + [
                    quotient(pivot * old[k] - factor * row[k], previous)
                    for k in range(j + 1, n + 1)
                ]
            visit(support, upper, tail, pivot)

    visit((), (), [row + [1] for row in B], 1)
    require(covered == (1 << n) - 1, "incomplete census")
    return found


def main():
    supports = exact_census(A)
    require(len(supports) == len(set(supports)), "duplicate supports")
    for S in supports:
        verify_tangent_ldlt_and_kkt(A, S)
    count = len(supports)
    require(count == 112, f"expected 112 ESSs, got {count}")
    sizes = {}
    for S in supports:
        sizes[len(S)] = sizes.get(len(S), 0) + 1
    print(f"n=12 exact census verified: {count} ESSs (support sizes: {sizes})")
    print(f"Independent exact Fraction tangent-space LDL^T + KKT passed for all {count} supports.")
    print(json.dumps({"interval": [str(count), str(count)]}))


if __name__ == "__main__":
    main()
