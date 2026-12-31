#!/usr/bin/env python3
"""Certified lower bound for max-number-of-ess (n = 18): U_18 >= 1256.

Exhibits an explicit 18 x 18 symmetric integer payoff matrix A
(entries in [-100079767717, 50237028]) with EXACTLY 1256 evolutionarily stable
strategies (strict local maximizers of x^T A x on the simplex Delta_18),
strictly beating the published per-dimension lower bound U_18 >= 1164
(Bomze, Schachinger and Ullrich 2018) by +92 (+7.9%) and improving our
previous PR #1528 bound (1226) by +30.

Construction:
  Obtained from the 17 x 17 symmetric integer matrix A17 of PR #1132
  (0thomas-2, U_17 >= 884, where strategy 0 appears in 372 ESS supports) by
  cloning strategy k = 0 into index 17, copying row/column 0 and diagonal
  A[17][17] = A[0][0] = -79767717, and setting the cross-payoff
  A[0][17] = A[17][0] = A[0][0] - 10^11 = -100079767717.
  Since (e_0 - e_17)^T A (e_0 - e_17) = 2 * 10^11 > 0, no ESS can contain
  both copies, and every ESS containing strategy 0 splits into two distinct
  ESSs (884 + 372 = 1256). All 1256 ESSs are verified completely from scratch
  below without referencing PR #1132.

Exact verification (100% pure Python 3.12 stdlib, zero floats):
  1. Checks A is an 18 x 18 symmetric integer matrix.
  2. Sets B = c*J - A with c = max(A) + 1 (minimizing x^T B x on Delta_18 is
     identical to maximizing x^T A x).
  3. Runs a complete fraction-free Sylvester/Schur-complement census over all
     2^18 - 1 nonempty subsets of {0..17}, pruning only prefixes whose Schur
     pivot is <= 0 (so no superset can be positive definite).
  4. For every surviving positive-definite principal submatrix B_SS, solves
     B_SS w = det * 1 in exact integers, checks every w_i > 0, checks
     (B w)_j > det strictly for all j not in S (strict complementarity), and
     independently verifies the exact simplex-tangent LDL^T decomposition of
     -B_tan^T A_SS B_tan using Python fractions.Fraction.
  5. Prints {"interval": ["1256", "1256"]} (single-key format required by
     tools/biology_claim.py).
"""
from fractions import Fraction
import json


A = (
    (-79767717, -35013592, -63264591, -21095002, 18019877, 149780, -21095002, 18019877, 149780, -21095002, 18019877, 149780, 19878526, -3203513, 13258213, -3872085, -21744056, -100079767717),
    (-35013592, -65215082, -52937127, 18019877, -17286324, 4378648, 18019877, -17286324, 4378648, 18019877, -17286324, 4378648, -21273034, 1858453, -983676, -17374009, 24753502, -35013592),
    (-63264591, -52937127, -74358781, 149780, 4378648, -5827064, 149780, 4378648, -5827064, 149780, 4378648, -5827064, 8186442, 85148, -22101093, 16174499, 11563960, -63264591),
    (-21095002, 18019877, 149780, -79767717, -35013592, -63264591, -21095002, 18019877, 149780, -21095002, 18019877, 149780, 19878526, -3203513, 13258213, -3872085, -21744056, -21095002),
    (18019877, -17286324, 4378648, -35013592, -65215082, -52937127, 18019877, -17286324, 4378648, 18019877, -17286324, 4378648, -21273034, 1858453, -983676, -17374009, 24753502, 18019877),
    (149780, 4378648, -5827064, -63264591, -52937127, -74358781, 149780, 4378648, -5827064, 149780, 4378648, -5827064, 8186442, 85148, -22101093, 16174499, 11563960, 149780),
    (-21095002, 18019877, 149780, -21095002, 18019877, 149780, -79767717, -35013592, -63264591, -21095002, 18019877, 149780, 19878526, -3203513, 13258213, -3872085, -21744056, -21095002),
    (18019877, -17286324, 4378648, 18019877, -17286324, 4378648, -35013592, -65215082, -52937127, 18019877, -17286324, 4378648, -21273034, 1858453, -983676, -17374009, 24753502, 18019877),
    (149780, 4378648, -5827064, 149780, 4378648, -5827064, -63264591, -52937127, -74358781, 149780, 4378648, -5827064, 8186442, 85148, -22101093, 16174499, 11563960, 149780),
    (-21095002, 18019877, 149780, -21095002, 18019877, 149780, -21095002, 18019877, 149780, -79767717, -35013592, -63264591, 19878526, -3203513, 13258213, -3872085, -21744056, -21095002),
    (18019877, -17286324, 4378648, 18019877, -17286324, 4378648, 18019877, -17286324, 4378648, -35013592, -65215082, -52937127, -21273034, 1858453, -983676, -17374009, 24753502, 18019877),
    (149780, 4378648, -5827064, 149780, 4378648, -5827064, 149780, 4378648, -5827064, -63264591, -52937127, -74358781, 8186442, 85148, -22101093, 16174499, 11563960, 149780),
    (19878526, -21273034, 8186442, 19878526, -21273034, 8186442, 19878526, -21273034, 8186442, 19878526, -21273034, 8186442, -56807539, -29960312, -27174651, -38788805, -26017125, 19878526),
    (-3203513, 1858453, 85148, -3203513, 1858453, 85148, -3203513, 1858453, 85148, -3203513, 1858453, 85148, -29960312, -36150421, -40028685, -15396388, -53465460, -3203513),
    (13258213, -983676, -22101093, 13258213, -983676, -22101093, 13258213, -983676, -22101093, 13258213, -983676, -22101093, -27174651, -40028685, -130339695, 50237028, -22100472, 13258213),
    (-3872085, -17374009, 16174499, -3872085, -17374009, 16174499, -3872085, -17374009, 16174499, -3872085, -17374009, 16174499, -38788805, -15396388, 50237028, -75619498, -35447416, -3872085),
    (-21744056, 24753502, 11563960, -21744056, 24753502, 11563960, -21744056, 24753502, 11563960, -21744056, 24753502, 11563960, -26017125, -53465460, -22100472, -35447416, -111298933, -21744056),
    (-100079767717, -35013592, -63264591, -21095002, 18019877, 149780, -21095002, 18019877, 149780, -21095002, 18019877, 149780, 19878526, -3203513, 13258213, -3872085, -21744056, -79767717),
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
    require(n == 18, "expected n=18")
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
    require(count == 1256, f"expected 1256 ESSs, got {count}")
    sizes = {}
    for S in supports:
        sizes[len(S)] = sizes.get(len(S), 0) + 1
    print(f"n=18 exact census verified: {count} ESSs (support sizes: {sizes})")
    print(f"Independent exact Fraction tangent-space LDL^T + KKT passed for all {count} supports.")
    print(json.dumps({"interval": [str(count), str(count)]}))


if __name__ == "__main__":
    main()
