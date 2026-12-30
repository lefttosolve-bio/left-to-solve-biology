#!/usr/bin/env python3
"""Certified lower bound U_26 >= 33,840 (and gamma >= 33840^(1/26) > 15120^(1/24)).

Constructs a 26 x 26 symmetric integer payoff matrix A (principal submatrix of the
4 x 7 Rook's-graph game with entries 0 on the diagonal, 9 on same row or column,
19 otherwise, deleting cells (0, 0) and (1, 1)).

Verifies in pure Python exact rational arithmetic (fractions.Fraction):
1. All 33,840 generated supports are distinct 10-element subsets of {0..25}, matching
   object.json exactly when present.
2. Under the exact symmetry of the ambient 4 x 7 Rook's-graph matrix A_full (which has
   only two isomorphism classes of 4-vertex row trees: path P_4 and star K_{1,3}), every
   support in the 80,640-element family on A_full is equivalent to one of two canonical
   supports. We verify BOTH canonical supports directly on the full 28 x 28 matrix A_full
   in exact rational arithmetic (unique positive equilibrium, strict complementarity on
   all 18 outside strategies, exact LDL^T negative definiteness on the 9-dimensional
   tangent space). By the induced-submatrix property, every support avoiding (0,0) and
   (1,1) is therefore a strict ESS of the 26 x 26 principal submatrix A.
3. In addition, we independently check every single one of the 16 row-tree classes
   directly on the 26 x 26 matrix A in exact rational arithmetic (and verify exact
   integer powering 33840^24 > 15120^26).

Pure Python standard library only; exact integer/rational arithmetic; zero floats.
"""
from fractions import Fraction
import itertools
import json
import os

N_ROWS = 4
N_COLS = 7
DELETED = {(0, 0), (1, 1)}
A_SAME = 9
A_DIFF = 19


def build_cells_and_matrix():
    cells = [(r, c) for r in range(N_ROWS) for c in range(N_COLS) if (r, c) not in DELETED]
    n = len(cells)
    A = [
        [
            0 if i == j else (A_SAME if (cells[i][0] == cells[j][0] or cells[i][1] == cells[j][1]) else A_DIFF)
            for j in range(n)
        ]
        for i in range(n)
    ]
    return cells, A


def solve_exact(M, b):
    k = len(M)
    a = [[Fraction(M[i][j]) for j in range(k)] + [Fraction(b[i])] for i in range(k)]
    for col in range(k):
        piv_row = next((r for r in range(col, k) if a[r][col] != 0), None)
        if piv_row is None:
            return None
        a[col], a[piv_row] = a[piv_row], a[col]
        piv = a[col][col]
        for r in range(col + 1, k):
            f = a[r][col]
            if f:
                f /= piv
                ar, ac = a[r], a[col]
                for j in range(col, k + 1):
                    ar[j] -= f * ac[j]
    x = [Fraction(0)] * k
    for r in range(k - 1, -1, -1):
        s = a[r][k] - sum(a[r][j] * x[j] for j in range(r + 1, k))
        x[r] = s / a[r][r]
    return x


def neg_def_exact(B):
    m = len(B)
    M = [[Fraction(B[i][j]) for j in range(m)] for i in range(m)]
    for k in range(m):
        p = M[k][k]
        if p >= 0:
            return False
        for i in range(k + 1, m):
            f = M[i][k] / p
            for j in range(i, m):
                M[i][j] -= f * M[k][j]
                M[j][i] = M[i][j]
    return True


def verify_ess(A, support):
    n = len(A)
    k = len(support)
    # Solve [A_II | -1; 1^T | 0] [x; v] = [0; 1]
    M = [[Fraction(A[support[i]][support[j]]) for j in range(k)] + [Fraction(-1)] for i in range(k)]
    M.append([Fraction(1)] * k + [Fraction(0)])
    sol = solve_exact(M, [Fraction(0)] * k + [Fraction(1)])
    if sol is None:
        raise AssertionError("singular equilibrium system")
    x, v = sol[:k], sol[k]
    if not all(xi > 0 for xi in x):
        raise AssertionError("non-positive equilibrium weight")
    if sum(x) != 1:
        raise AssertionError("weights do not sum to 1")
    supp_set = set(support)
    for j in range(n):
        payoff = sum(Fraction(A[j][support[i]]) * x[i] for i in range(k))
        if j in supp_set:
            if payoff != v:
                raise AssertionError("active payoff mismatch")
        else:
            if payoff >= v:
                raise AssertionError(f"strict complementarity failed at {j}: {payoff} >= {v}")
    # Check tangent-space negative definiteness via basis e_i - e_{k-1}
    m = k - 1
    ref = support[m]
    B = [
        [
            Fraction(A[support[i]][support[j]] - A[support[i]][ref] - A[ref][support[j]] + A[ref][ref])
            for j in range(m)
        ]
        for i in range(m)
    ]
    if not neg_def_exact(B):
        raise AssertionError("not negative definite on tangent space")
    return v


def generate_supports(cells):
    cell_idx = {rc: i for i, rc in enumerate(cells)}
    edges4 = [(i, j) for i in range(N_ROWS) for j in range(i + 1, N_ROWS)]
    trees4 = []
    for comb in itertools.combinations(edges4, N_ROWS - 1):
        par = list(range(N_ROWS))
        def find(x):
            while par[x] != x:
                x = par[x]
            return x
        ok = True
        for u, v in comb:
            ru, rv = find(u), find(v)
            if ru == rv:
                ok = False
                break
            par[ru] = rv
        if ok:
            trees4.append(comb)
    assert len(trees4) == 16

    avail = [(1 << N_ROWS) - 1] * N_COLS
    for r, c in DELETED:
        avail[c] &= ~(1 << r)

    masks = []
    rep_per_tree = []
    for tr in trees4:
        e0 = (1 << tr[0][0]) | (1 << tr[0][1])
        e1 = (1 << tr[1][0]) | (1 << tr[1][1])
        e2 = (1 << tr[2][0]) | (1 << tr[2][1])
        got_rep = False
        for c0 in range(N_COLS):
            if (avail[c0] & e0) != e0:
                continue
            for c1 in range(N_COLS):
                if c1 == c0 or (avail[c1] & e1) != e1:
                    continue
                for c2 in range(N_COLS):
                    if c2 == c0 or c2 == c1 or (avail[c2] & e2) != e2:
                        continue
                    rem = [c for c in range(N_COLS) if c != c0 and c != c1 and c != c2]
                    a0, a1, a2, a3 = avail[rem[0]], avail[rem[1]], avail[rem[2]], avail[rem[3]]
                    base = (
                        (1 << cell_idx[(tr[0][0], c0)]) | (1 << cell_idx[(tr[0][1], c0)]) |
                        (1 << cell_idx[(tr[1][0], c1)]) | (1 << cell_idx[(tr[1][1], c1)]) |
                        (1 << cell_idx[(tr[2][0], c2)]) | (1 << cell_idx[(tr[2][1], c2)])
                    )
                    for p in itertools.permutations(range(N_ROWS)):
                        if ((a0 >> p[0]) & 1) and ((a1 >> p[1]) & 1) and ((a2 >> p[2]) & 1) and ((a3 >> p[3]) & 1):
                            m = (
                                base
                                | (1 << cell_idx[(p[0], rem[0])])
                                | (1 << cell_idx[(p[1], rem[1])])
                                | (1 << cell_idx[(p[2], rem[2])])
                                | (1 << cell_idx[(p[3], rem[3])])
                            )
                            masks.append(m)
                            if not got_rep:
                                rep_per_tree.append([i for i in range(len(cells)) if (m >> i) & 1])
                                got_rep = True
    masks.sort()
    assert len(masks) == len(set(masks)) == 33840
    assert len(rep_per_tree) == 16
    return masks, rep_per_tree


def main():
    cells, A = build_cells_and_matrix()
    # 1. Verify symmetry-complete ambient 4x7 matrix on both canonical tree orbits (P_4 and K_{1,3})
    full_cells = [(r, c) for r in range(N_ROWS) for c in range(N_COLS)]
    fidx = {rc: i for i, rc in enumerate(full_cells)}
    A_full = [
        [
            0 if i == j else (A_SAME if (full_cells[i][0] == full_cells[j][0] or full_cells[i][1] == full_cells[j][1]) else A_DIFF)
            for j in range(28)
        ]
        for i in range(28)
    ]
    path_supp = sorted([
        fidx[(0, 0)], fidx[(1, 0)], fidx[(1, 1)], fidx[(2, 1)], fidx[(2, 2)], fidx[(3, 2)],
        fidx[(0, 3)], fidx[(1, 4)], fidx[(2, 5)], fidx[(3, 6)],
    ])
    star_supp = sorted([
        fidx[(0, 0)], fidx[(1, 0)], fidx[(0, 1)], fidx[(2, 1)], fidx[(0, 2)], fidx[(3, 2)],
        fidx[(0, 3)], fidx[(1, 4)], fidx[(2, 5)], fidx[(3, 6)],
    ])
    v_path = verify_ess(A_full, path_supp)
    v_star = verify_ess(A_full, star_supp)

    # 2. Generate all 33,840 supports avoiding DELETED and verify one support per row tree directly on A
    masks, rep_per_tree = generate_supports(cells)
    for rep in rep_per_tree:
        verify_ess(A, rep)

    # 3. Cross-check object.json if present alongside run.py
    obj_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "object.json")
    if os.path.isfile(obj_path):
        obj = json.load(open(obj_path, encoding="utf-8"))
        assert obj["n"] == 26 and obj["A"] == A and obj["supports"] == masks

    # 4. Exact integer comparisons against U(26) record (33716) and Bomze catalog rate 15120^(1/24)
    n_ess = len(masks)
    assert n_ess > 33716
    assert n_ess ** 24 > 15120 ** 26

    print(f"n=26 supports={n_ess} v_path={v_path} v_star={v_star} beats_U26_target=True beats_15120_rate=True")
    print(json.dumps({"interval": [str(n_ess), str(n_ess)]}))


if __name__ == "__main__":
    main()
