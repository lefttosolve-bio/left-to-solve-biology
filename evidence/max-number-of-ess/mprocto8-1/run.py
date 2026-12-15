"""Certified lower bound U_23 >= 9252 (and Sperner upper bound U_23 <= 1352078)
for max-number-of-ess (https://lefttosolve.com/biology/p/max-number-of-ess).

Constructs an explicit 23 x 23 symmetric integer payoff matrix A (a 23-strategy
principal submatrix of the 4 x 7 rook's-graph matrix from PR #53 with 5 cells
deleted) and independently certifies 9,252 distinct evolutionarily stable strategy
(ESS) supports in exact integer arithmetic (zero floating-point operations, zero
symmetry shortcuts: every single one of the 9,252 supports is verified individually).

Improves the published per-n record U_23 >= 9060 (Bomze-Schachinger-Ullrich 2018)
by +192 ESSs.

Last stdout line: {"interval": ["9252", "1352078"]} (exact enclosure of U_23).
"""

import itertools
import json
from fractions import Fraction
from math import comb


def build_matrix():
    """Return (cells, cell_to_idx, A) for the 23-strategy symmetric integer matrix A.

    Strategies are indexed by the 23 cells of the 4 x 7 grid excluding the 5 cells:
      (0, 0), (0, 4), (1, 1), (2, 2), (3, 3).
    Payoffs: A[i][i] = 0; A[i][j] = 490 if cells i and j share a row or column;
    A[i][j] = 1000 otherwise.
    """
    deleted = {(0, 0), (0, 4), (1, 1), (2, 2), (3, 3)}
    cells = [(r, c) for r in range(4) for c in range(7) if (r, c) not in deleted]
    assert len(cells) == 23
    cell_to_idx = {cell: i for i, cell in enumerate(cells)}

    n = len(cells)
    A = [[0] * n for _ in range(n)]
    for i, (r1, c1) in enumerate(cells):
        for j, (r2, c2) in enumerate(cells):
            if i == j:
                A[i][j] = 0
            elif r1 == r2 or c1 == c2:
                A[i][j] = 490
            else:
                A[i][j] = 1000

    # Explicitly assert symmetry and integer entries.
    for i in range(n):
        for j in range(n):
            assert isinstance(A[i][j], int)
            assert A[i][j] == A[j][i]
    return deleted, cells, cell_to_idx, A


def generate_supports(deleted, cell_to_idx):
    """Generate the 9,252 distinct size-10 candidate supports avoiding `deleted`.

    Each support corresponds to a spanning tree on the 4 rows (3 weight-2 columns)
    together with 4 singleton columns (one per row) assigned to the 7 columns,
    restricted to those supports that use none of the 5 deleted cells.
    """
    # Enumerate all 16 labeled spanning trees on {0, 1, 2, 3} via Prufer codes.
    trees4 = []
    for prufer in itertools.product(range(4), repeat=2):
        deg = [1, 1, 1, 1]
        for x in prufer:
            deg[x] += 1
        edges = []
        for x in prufer:
            for v in range(4):
                if deg[v] == 1:
                    edges.append((min(v, x), max(v, x)))
                    deg[v] -= 1
                    deg[x] -= 1
                    break
        rem = [v for v in range(4) if deg[v] == 1]
        edges.append((min(rem[0], rem[1]), max(rem[0], rem[1])))
        trees4.append(edges)
    assert len(trees4) == 16

    supports_set = set()
    for edges in trees4:
        col_rows = [(u, v) for (u, v) in edges] + [(0,), (1,), (2,), (3,)]
        for perm in itertools.permutations(range(7)):
            ok = True
            supp = []
            for ci, src in enumerate(perm):
                for ri in col_rows[src]:
                    cell = (ri, ci)
                    if cell in deleted:
                        ok = False
                        break
                    supp.append(cell_to_idx[cell])
                if not ok:
                    break
            if ok:
                t = tuple(sorted(supp))
                assert len(t) == 10 and len(set(t)) == 10
                supports_set.add(t)

    return sorted(supports_set)


def bareiss_solve(M_in, rhs_in):
    """Solve integer linear system M x = rhs via exact fraction-free Bareiss elimination.

    Returns (D, nums) with D > 0 and exact rational solution x_i = nums[i] / D,
    or None if det(M) == 0. Raises AssertionError if any Bareiss division is not exact.
    """
    m = len(M_in)
    aug = [list(M_in[i]) + [rhs_in[i]] for i in range(m)]
    prev_piv = 1

    for k in range(m):
        piv_row = -1
        for i in range(k, m):
            if aug[i][k] != 0:
                piv_row = i
                break
        if piv_row == -1:
            return None
        if piv_row != k:
            aug[k], aug[piv_row] = aug[piv_row], aug[k]
        piv = aug[k][k]
        row_k = aug[k]
        for i in range(k + 1, m):
            row_i = aug[i]
            aik = row_i[k]
            for j in range(k + 1, m + 1):
                q, rem = divmod(row_i[j] * piv - aik * row_k[j], prev_piv)
                assert rem == 0
                row_i[j] = q
            row_i[k] = 0
        prev_piv = piv

    det = aug[m - 1][m - 1]
    if det == 0:
        return None

    nums = [0] * m
    for i in range(m - 1, -1, -1):
        row_i = aug[i]
        s = det * row_i[m]
        for j in range(i + 1, m):
            s -= row_i[j] * nums[j]
        q, rem = divmod(s, row_i[i])
        assert rem == 0
        nums[i] = q

    if det < 0:
        det = -det
        nums = [-v for v in nums]
    return det, nums


def bareiss_is_pos_def(H_in):
    """Exact Sylvester criterion via fraction-free Bareiss elimination without pivoting.

    For a symmetric integer matrix H, the diagonal entry H[k][k] after step k of
    Bareiss elimination (with no row swaps) equals the (k+1)-th leading principal
    minor det(H[:k+1, :k+1]). Thus H is strictly positive definite iff every step
    has pivot > 0.
    """
    m = len(H_in)
    H = [list(row) for row in H_in]
    prev_piv = 1
    for k in range(m):
        piv = H[k][k]
        if piv <= 0:
            return False
        row_k = H[k]
        for i in range(k + 1, m):
            row_i = H[i]
            hik = row_i[k]
            for j in range(k + 1, m):
                q, rem = divmod(row_i[j] * piv - hik * row_k[j], prev_piv)
                assert rem == 0
                row_i[j] = q
        prev_piv = piv
    return True


def verify_ess_support(A, supp):
    """Certify in exact integer arithmetic that `supp` is the support of a unique ESS.

    Checks all three sufficient conditions of the problem contract:
      (1) Unique solution (x_I, v) to A_II x_I = v * 1, sum(x_I) = 1 with x_i > 0.
      (2) Strict complementarity: (A x)_j < v for every j not in supp.
      (3) Strict negative-definiteness of A_II on {u in R^|I| : sum(u) = 0} via
          exact Sylvester leading principal minors of H[a][b] = -(e_a - e_l)^T A (e_b - e_l)
          = A[ia, il] + A[ib, il] - A[ia, ib] - A[il, il].
    """
    n = len(A)
    k = len(supp)
    assert k >= 2

    # (1) Build and solve the (k+1) x (k+1) stationarity system in exact integers.
    M = [[0] * (k + 1) for _ in range(k + 1)]
    for a in range(k):
        ia = supp[a]
        row_a = A[ia]
        Ma = M[a]
        for b in range(k):
            Ma[b] = row_a[supp[b]]
        Ma[k] = -1
        M[k][a] = 1
    rhs = [0] * k + [1]

    sol = bareiss_solve(M, rhs)
    assert sol is not None, f"Singular stationarity system for support {supp}"
    denom, nums = sol
    x_nums = nums[:k]
    v_num = nums[k]

    # Positivity and unit-sum check (x_i = x_nums[i] / denom > 0, sum x_i = 1).
    assert denom > 0
    assert sum(x_nums) == denom
    for xn in x_nums:
        assert xn > 0, f"Non-positive coordinate for support {supp}"

    # (1b) & (2) Independently recompute (A * x_nums)_j for all j in 0..n-1:
    # equals v_num on supp, and strictly less than v_num off supp.
    in_supp = [False] * n
    for idx in supp:
        in_supp[idx] = True
    for j in range(n):
        row_j = A[j]
        ax_j = 0
        for a in range(k):
            ax_j += row_j[supp[a]] * x_nums[a]
        if in_supp[j]:
            assert ax_j == v_num, f"Stationarity mismatch at j={j} for {supp}"
        else:
            assert ax_j < v_num, f"Strict complementarity failed at j={j} for {supp}"

    # (3) Strict negative-definiteness of A_II on the tangent hyperplane {sum u = 0}.
    il = supp[k - 1]
    A_ll = A[il][il]
    m_tan = k - 1
    H = [[0] * m_tan for _ in range(m_tan)]
    for a in range(m_tan):
        ia = supp[a]
        A_al = A[ia][il]
        row_a = A[ia]
        Ha = H[a]
        for b in range(m_tan):
            ib = supp[b]
            Ha[b] = A_al + A[ib][il] - row_a[ib] - A_ll
    assert bareiss_is_pos_def(H), f"Tangent Hessian not positive definite for {supp}"


def self_test_primitives():
    """Sanity-check exact linear algebra primitives on small known matrices."""
    assert bareiss_is_pos_def([[2, -1], [-1, 2]]) is True
    assert bareiss_is_pos_def([[1, 2], [2, 1]]) is False
    assert bareiss_is_pos_def([[1, 1], [1, 1]]) is False
    res = bareiss_solve([[2, 1], [1, 3]], [5, 5])
    assert res == (5, [10, 5])


def main():
    self_test_primitives()
    deleted, cells, cell_to_idx, A = build_matrix()
    n = len(cells)
    supports = generate_supports(deleted, cell_to_idx)

    # Confirm all supports are pairwise distinct subsets of {0, ..., n-1}.
    assert len(supports) == len(set(supports))
    for supp in supports:
        verify_ess_support(A, supp)

    certified_count = len(supports)
    sperner_ub = comb(n, n // 2)
    assert certified_count == 9252
    assert certified_count > 9060  # Beats Bomze-Schachinger-Ullrich (2018) U_23 >= 9060
    assert certified_count <= sperner_ub

    # Exact integer binary search for the 10-digit enclosure of certified_count^(1/n).
    scale = 10**10
    lo_int, hi_int = scale, 2 * scale
    while lo_int + 1 < hi_int:
        mid = (lo_int + hi_int) // 2
        if mid ** n <= certified_count * (scale ** n):
            lo_int = mid
        else:
            hi_int = mid
    rate_lo = Fraction(lo_int, scale)
    rate_hi = Fraction(hi_int, scale)
    assert rate_lo ** n <= certified_count <= rate_hi ** n

    print(
        f"n={n}; certified_ESS_count={certified_count}; "
        f"previous_U23_record=9060; improvement=+{certified_count - 9060}; "
        f"sperner_upper_bound={sperner_ub}; "
        f"rate_enclosure=[{lo_int // scale}.{lo_int % scale:010d}, {hi_int // scale}.{hi_int % scale:010d}]"
    )
    print(json.dumps({"interval": [str(certified_count), str(sperner_ub)]}))


if __name__ == "__main__":
    main()
