#!/usr/bin/env python3
"""Exact certified lower bound U(18) >= 1262 for max-number-of-ess (Jasmin25-1).

Exhibits an explicit 18 x 18 symmetric integer payoff matrix A with exactly
1,262 evolutionarily stable strategies (strict local maximizers of x^T A x on
the simplex Delta_18), strictly beating:
  - published Bomze-Schachinger-Ullrich (2018) bound U_18 >= 1164 (+98, +8.4%),
  - open PR #1528 (Faisven22-2, U_18 >= 1256, +6).

Construction:
  Clones strategy k = 0 (appearing in 375 of the 887 ESS supports) of the
  17 x 17 symmetric integer matrix A17 from PR #1216 (PengbiaoXuEPFL-1) into
  index 17, setting A[17][17] = A[0][0] = -304962323 and cross-payoff
  A[0][17] = A[17][0] = A[0][0] - 10^11 = -100304962323. Since
  (e_0 - e_17)^T A (e_0 - e_17) = 2 * 10^11 > 0, no ESS contains both 0 and 17,
  and every ESS of A17 containing 0 splits into two distinct ESSs
  (887 + 375 = 1262).

Verification (100% pure Python 3.12 stdlib, exact int / Fraction arithmetic):
  1. Verifies A is 18 x 18 symmetric integer and matches object.json.
  2. Independently verifies every one of the 1,262 supports using exact
     fractions.Fraction arithmetic: unique positive equilibrium x on I with
     A_II x_I = v 1 and sum x_I = 1, strict complementarity (A x)_j < v for all
     j not in I, and negative-definite projected Hessian E^T A_II E via exact
     LDL^T (all pivots strictly negative).
  3. Verifies 1262 > 1164 (catalog target for U(18)).
"""
from fractions import Fraction
import json
from pathlib import Path


def _ldlt_neg_def(mat):
    """Exact Fraction LDL^T check for negative definiteness of a symmetric matrix."""
    m = len(mat)
    a = [[Fraction(v) for v in row] for row in mat]
    for i in range(m):
        piv = a[i][i]
        if piv >= 0:
            return False
        for r in range(i + 1, m):
            if a[r][i] != 0:
                fac = a[r][i] / piv
                for c in range(i + 1, m):
                    a[r][c] -= fac * a[i][c]
    return True


def _solve_linear(mat, rhs):
    """Exact Fraction Gaussian elimination returning the unique solution."""
    m = len(mat)
    aug = [[Fraction(v) for v in mat[i]] + [Fraction(rhs[i])] for i in range(m)]
    for col in range(m):
        piv_row = None
        for r in range(col, m):
            if aug[r][col] != 0:
                piv_row = r
                break
        if piv_row is None:
            return None
        if piv_row != col:
            aug[col], aug[piv_row] = aug[piv_row], aug[col]
        pv = aug[col][col]
        for c in range(col, m + 1):
            aug[col][c] /= pv
        for r in range(m):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                for c in range(col, m + 1):
                    aug[r][c] -= fac * aug[col][c]
    return [aug[i][m] for i in range(m)]


def verify_support(A, n, mask):
    idx = [i for i in range(n) if (mask >> i) & 1]
    k = len(idx)
    assert k >= 1
    # (1) Solve A_II x = v * 1, sum x = 1 uniquely.
    M = [[A[i][j] for j in idx] + [-1] for i in idx]
    M.append([1] * k + [0])
    rhs = [0] * k + [1]
    sol = _solve_linear(M, rhs)
    assert sol is not None, f"singular system for mask {mask}"
    x = sol[:k]
    v = sol[k]
    assert all(xi > 0 for xi in x), f"non-positive x for mask {mask}"
    assert sum(x) == 1
    # (2) Strict complementarity off support.
    in_set = set(idx)
    for j in range(n):
        if j not in in_set:
            pay = sum(A[j][idx[t]] * x[t] for t in range(k))
            assert pay < v, f"complementarity failed at j={j} for mask {mask}"
    # (3) Negative definiteness on {u : sum u = 0}, basis e_{idx[t]} - e_{idx[-1]}.
    if k >= 2:
        b = idx[-1]
        H = [
            [
                A[idx[r]][idx[c]] - A[idx[r]][b] - A[b][idx[c]] + A[b][b]
                for c in range(k - 1)
            ]
            for r in range(k - 1)
        ]
        assert _ldlt_neg_def(H), f"Hessian not negative definite for mask {mask}"


def main():
    obj_path = Path(__file__).with_name("object.json")
    obj = json.loads(obj_path.read_text(encoding="utf-8"))
    n = obj["n"]
    A = obj["A"]
    supports = obj["supports"]
    assert n == 18
    assert len(A) == n and all(len(r) == n for r in A)
    assert all(type(A[i][j]) is int for i in range(n) for j in range(n))
    assert all(A[i][j] == A[j][i] for i in range(n) for j in range(n))
    assert len(supports) == len(set(supports)) == 1262
    assert all(type(s) is int and 1 <= s < (1 << n) for s in supports)
    # Verify strategy 0 and strategy 17 are cloned with penalty 10^11 (no ESS uses both).
    assert A[17][17] == A[0][0]
    assert A[0][17] == A[17][0] == A[0][0] - 10**11
    for i in range(1, 17):
        assert A[i][17] == A[i][0]
    for s in supports:
        assert not ((s & 1) and ((s >> 17) & 1))
        verify_support(A, n, s)
    assert len(supports) > 1164
    print(json.dumps({"interval": ["1262", "1262"], "cell": "U(18)"}))


if __name__ == "__main__":
    main()
