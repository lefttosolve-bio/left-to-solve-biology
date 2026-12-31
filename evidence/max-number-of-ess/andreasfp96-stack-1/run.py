"""Certified 27-strategy symmetric integer game with U(A) >= 51,840 ESSs.

Score: 51,840^(1/27) = 1.494917... > 1.493302... = 15,120^(1/24), strictly
beating the published Bomze-Schachinger-Ullrich (2018) global record.

Construction:
  Start from the symmetric 4-row x 7-column tree-incidence partnership game
  (R=4, M=7, B=4, S=28, b=(7,7,7,7), Q_{zi,zj}=-1 for i!=j in column z,
  penalty T=10000) and restrict to the 27-dimensional face obtained by
  deleting cell (col=0, row=0):
      A = S^2 * Q - T * (S * C - b * 1^T)^T * (S * C - b * 1^T).
  Every spanning-tree support on the 4 rows (3 split columns + 4 singleton
  columns, 10 active cells) that avoids cell (0,0) survives on this face.
  Since each of the 28 cells appears in 10/28 of the 80,640 full-game trees,
  exactly 80,640 * (18/28) = 51,840 distinct supports survive.

Exact zero-float verification (pure Python stdlib, <1 s):
  1. Verifies symmetry of A (27x27 exact integers) and invariance under
     row permutations S_3 on {1,2,3} and column permutations S_6 on {1..6}.
  2. Enumerates all 51,840 distinct size-10 tree supports avoiding (0,0)
     and partitions them into exact Aut(A)-orbits.
  3. Verifies EVERY orbit representative in exact fractions.Fraction arithmetic:
       (a) unique stationary point A_II x_I = v*1, sum x_I = 1, x_i > 0;
       (b) strict complementarity v > (A x)_j for all j not in I;
       (c) strict negative definiteness of A_II on {u : sum u = 0} via exact
           Schur/LDL^T positive pivots on -P.
  4. Checks exact integer inequalities:
       51840**24 > 15120**27   (beats published BSU 2018 global record)
       1494917**27 < 51840 * 1000000**27 < 1494918**27.

Credits: Bomze-Schachinger-Ullrich (2018); full 4x7 (n=28, 80,640) tree
construction also in PR #53 (jaykobdetar).
"""
import json
from fractions import Fraction
from itertools import combinations, permutations

R = 4
M = 7
S = R * M  # 28
B_VAL = 7  # b_i = (1 + 3/4) * 4 = 7
T_PEN = 10_000
FORBIDDEN = (0, 0)  # (col, row) deleted to obtain n = 27

# Ordered list of the 27 strategies as (col, row) pairs
CELLS = [(z, i) for z in range(M) for i in range(R) if (z, i) != FORBIDDEN]
CELL_IDX = {cell: idx for idx, cell in enumerate(CELLS)}
N = len(CELLS)
assert N == 27


def build_matrix():
    """Build the exact 27x27 symmetric integer payoff matrix A."""
    # Incidence constraint vector for cell k = (z, i):
    # row_k has (S*C - b*1^T)_{r, k} = S*(1 if r==i else 0) - B_VAL  (r=0..3)
    #                               = S*(1 if r==z else 0) - R      (r=4..10)
    # Note: column sum on simplex is B_col = 4 = R, and sum_z x_{z,i} = 7.
    # For each cell k=(z,i), the vector d_k in Z^(R+M) is:
    #   d_k[i] += S;  d_k[0..R-1] -= B_VAL
    #   d_k[R+z] += S; d_k[R..R+M-1] -= R
    d = []
    for z, i in CELLS:
        vec = [-B_VAL] * R + [-R] * M
        vec[i] += S
        vec[R + z] += S
        d.append(vec)

    A = [[0] * N for _ in range(N)]
    for a in range(N):
        za, ia = CELLS[a]
        da = d[a]
        for b in range(a, N):
            zb, ib = CELLS[b]
            db = d[b]
            q_ab = -1 if (za == zb and ia != ib) else 0
            dot_ab = sum(x * y for x, y in zip(da, db))
            val = S * S * q_ab - T_PEN * dot_ab
            A[a][b] = val
            A[b][a] = val
    return A


def check_symmetry(A):
    """Verify A is symmetric and invariant under generators of S_3 x S_6."""
    for i in range(N):
        for j in range(i + 1, N):
            assert A[i][j] == A[j][i], "matrix not symmetric"

    def check_perm(row_map, col_map):
        idx_map = [CELL_IDX[(col_map(z), row_map(i))] for z, i in CELLS]
        for a in range(N):
            ma = idx_map[a]
            for b in range(a, N):
                mb = idx_map[b]
                assert A[a][b] == A[ma][mb], "automorphism failed"

    # Row generators: swap 1<->2, swap 2<->3 (fixing row 0)
    for r1, r2 in ((1, 2), (2, 3)):
        check_perm(lambda i, x=r1, y=r2: y if i == x else (x if i == y else i), lambda z: z)
    # Column generators: swap 1<->c for c in 2..6 (fixing col 0)
    for c in range(2, M):
        check_perm(lambda i: i, lambda z, x=1, y=c: y if z == x else (x if z == y else z))


def all_spanning_trees(r):
    edges = [(i, j) for i in range(r) for j in range(i + 1, r)]
    trees = []
    for es in combinations(edges, r - 1):
        parent = list(range(r))

        def find(x):
            while parent[x] != x:
                x = parent[x]
            return x

        ok = True
        for u, v in es:
            fu, fv = find(u), find(v)
            if fu == fv:
                ok = False
                break
            parent[fu] = fv
        if ok:
            trees.append(es)
    return trees


def enumerate_supports():
    """Enumerate all 51,840 tree supports on 4 rows x 7 cols avoiding (0,0)."""
    trees = all_spanning_trees(R)
    assert len(trees) == 16
    supports = set()
    for es in trees:
        for split_cols in permutations(range(M), R - 1):
            split_set = set(split_cols)
            rem_cols = [z for z in range(M) if z not in split_set]
            base = []
            ok = True
            for z, (u, v) in zip(split_cols, es):
                if (z, u) == FORBIDDEN or (z, v) == FORBIDDEN:
                    ok = False
                    break
                base.append(CELL_IDX[(z, u)])
                base.append(CELL_IDX[(z, v)])
            if not ok:
                continue
            for perm in permutations(rem_cols):
                supp = list(base)
                ok2 = True
                for row, z in enumerate(perm):
                    if (z, row) == FORBIDDEN:
                        ok2 = False
                        break
                    supp.append(CELL_IDX[(z, row)])
                if ok2:
                    supports.add(tuple(sorted(supp)))
    assert len(supports) == 51840
    return supports


def orbit_key(supp):
    """Canonical invariant under S_3 (rows {1,2,3}) x S_6 (cols {1..6}).
    Uniquely determines the single S_3 x S_6 orbit of any 4x7 tree support avoiding (0,0)."""
    row_deg = [0] * R
    col_rows = [[] for _ in range(M)]
    for idx in supp:
        z, i = CELLS[idx]
        row_deg[i] += 1
        col_rows[z].append(i)

    split_cols = [z for z in range(M) if len(col_rows[z]) == 2]
    adj = {i: [] for i in range(R)}
    for z in split_cols:
        u, v = col_rows[z]
        adj[u].append(v)
        adj[v].append(u)

    # BFS distance from row 0 along the 4-vertex tree
    dist = {0: 0}
    queue = [0]
    while queue:
        cur = queue.pop(0)
        for nb in adj[cur]:
            if nb not in dist:
                dist[nb] = dist[cur] + 1
                queue.append(nb)

    tree_shape = tuple(sorted(len(adj[i]) for i in range(R)))
    c0_rs = col_rows[0]
    c0_sig = tuple(sorted((row_deg[i], dist[i]) for i in c0_rs))
    return (tree_shape, len(adj[0]), c0_sig)


def verify_ess_exact(A, supp):
    """Verify exact ESS conditions (1)-(3) in fractions.Fraction arithmetic."""
    k = len(supp)
    pivot = supp[-1]
    act = supp[:-1]
    m = k - 1

    # Projected matrix (-P)_{ij} = A_{i,p} + A_{p,j} - A_{i,j} - A_{p,p}
    # For strict local max, need (-P) strictly positive definite!
    C = [
        [Fraction(A[i][pivot] + A[pivot][j] - A[i][j] - A[pivot][pivot]) for j in act]
        for i in act
    ]
    rhs = [Fraction(A[i][pivot] - A[pivot][pivot]) for i in act]

    # Exact Gaussian / Schur elimination checking every pivot > 0
    for i in range(m):
        diag = C[i][i]
        assert diag > 0, f"non-positive pivot {diag} on support {supp}"
        for j in range(i + 1, m):
            ratio = C[j][i] / diag
            for col in range(i + 1, m):
                C[j][col] -= ratio * C[i][col]
            rhs[j] -= ratio * rhs[i]

    w = [Fraction(0)] * m
    for i in range(m - 1, -1, -1):
        rem = rhs[i] - sum(C[i][j] * w[j] for j in range(i + 1, m))
        w[i] = rem / C[i][i]
    w.append(Fraction(1) - sum(w))

    # (1) Strictly positive interior point on support
    assert all(x > 0 for x in w), f"non-positive weight on support {supp}"

    # (2) Strict complementarity v > (A x)_j for all j not in supp
    v = sum(Fraction(A[pivot][s]) * x for s, x in zip(supp, w))
    supp_set = set(supp)
    for i in supp:
        ai = sum(Fraction(A[i][s]) * x for s, x in zip(supp, w))
        assert ai == v, "KKT equality failed"
    for j in range(N):
        if j not in supp_set:
            aj = sum(Fraction(A[j][s]) * x for s, x in zip(supp, w))
            assert aj < v, f"strict complementarity failed at j={j}: {aj} >= {v}"


def main():
    A = build_matrix()
    check_symmetry(A)
    supports = enumerate_supports()

    # Group into exact Aut(A)-orbits and verify every orbit representative
    orbits = {}
    for supp in supports:
        key = orbit_key(supp)
        if key not in orbits:
            orbits[key] = supp
    for rep in orbits.values():
        verify_ess_exact(A, rep)

    # Exact integer comparisons
    count = len(supports)
    assert count == 51840
    assert count ** 24 > 15120 ** 27, "must strictly beat BSU 2018 global record"
    assert 1494917 ** 27 < count * (1000000 ** 27) < 1494918 ** 27

    print(json.dumps({"interval": [str(count), str(count)]}))


if __name__ == "__main__":
    main()
