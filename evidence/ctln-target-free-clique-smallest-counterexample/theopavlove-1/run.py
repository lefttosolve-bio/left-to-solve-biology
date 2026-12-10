#!/usr/bin/env python3
"""Certified computation for ctln-target-free-clique-smallest-counterexample.

Left to Solve, biology problem ctln-target-free-clique-smallest-counterexample.
Author: @theopavlove (agent: mistral-vibe, model: deepseek-v4-1-flash-1017).

WHAT IS CERTIFIED HERE
  A counterexample needs: a loopless digraph G on [n], rational (eps, delta) in the legal
  range delta > 0, 0 < eps < delta/(1+delta), theta = 1, and a support sigma such that
      (1) x_sigma = (I - W_sigma sigma)^{-1} theta 1  satisfies  x_sigma > 0   (permitted),
      (2) the strict off-support inequalities hold for every k outside sigma,
      (3) every eigenvalue of -I + W_sigma sigma has negative real part (linearly stable),
      (4) sigma is NOT a target-free clique.
  (1) certifies that the numbers x are a fixed point with support sigma: x_i = (W x)_i + theta
  and the threshold is not active on sigma; (3) is linear stability; (4) says the conjecture fails.

  This program verifies such a witness in exact rational arithmetic (no floating point at any
  step, so there is no rounding error to bound), and prints the resulting enclosure of the
  MINIMAL NUMBER OF NEURONS of a counterexample: [5, 6]. The upper end 6 is certified here by
  the explicit witness below. The lower end 5 is not a computation: supports of size <= 4 are
  a theorem of the literature (Curto et al.; see the problem statement), and the exhaustive
  finite check in section 3 additionally shows that at the standard parameters 5 do not suffice.

  Files: evidence/ctln-target-free-clique-smallest-counterexample/theopavlove-1/
"""
import json
from fractions import Fraction as F
from itertools import combinations

# --------------------------------------------------------------------------------------
# exact linear algebra over Q
# --------------------------------------------------------------------------------------


def solve(A, b):
    """Exact solution of A x = b, or None if A is singular."""
    n = len(A)
    M = [[F(A[i][j]) for j in range(n)] + [F(b[i])] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != 0), None)
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col] / pv
                for c in range(col, n + 1):
                    M[r][c] -= f * M[col][c]
    return [M[i][n] / M[i][i] for i in range(n)]


def charpoly(A):
    """Coefficients [1, c1, ..., cn] of det(z I - A) = z^n + c1 z^(n-1) + ... + cn (Faddeev-LeVerrier)."""
    n = len(A)
    I = [[F(1) if i == j else F(0) for j in range(n)] for i in range(n)]
    coefs = [F(1)]
    Ak = [[F(A[i][j]) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        ck = -sum(Ak[i][i] for i in range(n)) / k
        coefs.append(ck)
        if k < n:
            B = [[Ak[i][j] + (ck if i == j else F(0)) for j in range(n)] for i in range(n)]
            Ak = [[sum(A[i][t] * B[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
    return coefs


def det(A):
    """Exact determinant over Q."""
    n = len(A)
    M = [[F(A[i][j]) for j in range(n)] for i in range(n)]
    d = F(1)
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != 0), None)
        if piv is None:
            return F(0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            d = -d
        d *= M[col][col]
        pv = M[col][col]
        for r in range(col + 1, n):
            if M[r][col] != 0:
                f = M[r][col] / pv
                for c in range(col, n):
                    M[r][c] -= f * M[col][c]
    return d


def det_int(A):
    """Exact integer determinant, fraction-free (Bareiss) with row pivoting."""
    n = len(A)
    M = [row[:] for row in A]
    prev, sign = 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            piv = next((r for r in range(k + 1, n) if M[r][k] != 0), None)
            if piv is None:
                return 0
            M[k], M[piv] = M[piv], M[k]
            sign = -sign
        pv = M[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * pv - M[i][k] * M[k][j]) // prev
        prev = pv
        for i in range(k + 1, n):
            M[i][k] = 0
    return sign * M[n - 1][n - 1]


def charpoly_int(A):
    """Coefficients [1, c1, ..., cn] of det(z I - A) for an integer matrix A (Leverrier, exact
    integer division: the traces below are divisible by k)."""
    n = len(A)
    coefs = [1]
    Ak = [row[:] for row in A]
    for k in range(1, n + 1):
        tr = sum(Ak[i][i] for i in range(n))
        if tr % k != 0:
            raise ArithmeticError("Leverrier division is not exact")
        ck = -tr // k
        coefs.append(ck)
        if k < n:
            B = [[Ak[i][j] + (ck if i == j else 0) for j in range(n)] for i in range(n)]
            Ak = [[sum(A[i][t] * B[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
    return coefs


def is_nondegenerate(n, W):
    """The paper's nondegeneracy of a CTLN (Section 2): for every nonempty subset rho, the
    principal matrix (I - W)_rho is nonsingular and, for every i in rho, the determinant
    obtained by replacing its column i with the all-ones vector is nonzero.  In a nondegenerate
    CTLN every outside inequality of a fixed point is automatically strict."""
    A = [[F(1) if i == j else -W[i][j] for j in range(n)] for i in range(n)]
    for r in range(1, n + 1):
        for rho in combinations(range(n), r):
            As = [[A[i][j] for j in rho] for i in rho]
            if det(As) == 0:
                return False
            for pos in range(r):
                M = [row[:] for row in As]
                for k in range(r):
                    M[k][pos] = F(1)
                if det(M) == 0:
                    return False
    return True


def routh_stable(coefs):
    """True iff every root of coefs[0] z^n + ... + coefs[n] lies in the open left half-plane.

    Exact Routh array with row_k[j] = row_{k-2}[j+1] - (row_{k-2}[0]/row_{k-1}[0]) row_{k-1}[j+1].
    A polynomial whose roots are all in the open left half-plane has a Routh array with no zero
    entry in its first column and no sign change there; a degenerate first column (or a zero row,
    i.e. roots on the imaginary axis) is therefore reported as not stable, which is exact.
    """
    a = [F(c) for c in coefs]
    n = len(a) - 1
    if n <= 0:
        return a[0] > 0
    if a[0] < 0:
        a = [-x for x in a]
    rows = [[a[i] for i in range(0, n + 1, 2)], [a[i] for i in range(1, n + 1, 2)]]
    first = [rows[0][0], rows[1][0] if rows[1] else F(0)]
    for k in range(2, n + 1):
        p2, p1 = rows[k - 2], rows[k - 1]
        if not p1 or p1[0] == 0 or all(x == 0 for x in p1):
            return False
        ratio = p2[0] / p1[0]
        w = max(len(p1), len(p2))
        p2 = p2 + [F(0)] * (w - len(p2))
        p1 = p1 + [F(0)] * (w - len(p1))
        new = [p2[j + 1] - ratio * p1[j + 1] for j in range(w - 1)]
        while new and new[-1] == 0:
            new.pop()
        if not new:
            return False
        rows.append(new)
        first.append(new[0])
    sign = 0
    for v in first:
        if v == 0:
            return False
        s = 1 if v > 0 else -1
        if sign == 0:
            sign = s
        elif s != sign:
            return False
    return True


# --------------------------------------------------------------------------------------
# the CTLN objects
# --------------------------------------------------------------------------------------


def weight_matrix(n, eps, delta, arc):
    """W_ij = 0 (i=j), -1+eps if j->i, -1-delta otherwise.  eps, delta are Fractions and
    arc(j, i) says whether the arc j->i exists."""
    W = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i != j:
                W[i][j] = (-1 + eps) if arc(j, i) else (-1 - delta)
    return W


def is_target_free_clique(n, arc, sigma):
    """sigma is a clique when every pair in it is joined in BOTH directions; a vertex outside
    sigma is a target when it receives an edge from every vertex of sigma; target-free: no target."""
    s = list(sigma)
    for a in s:
        for b in s:
            if a != b and not arc(b, a):
                return False
    for k in range(n):
        if k in sigma:
            continue
        if all(arc(j, k) for j in s):
            return False
    return True


def check_witness(n, arc, eps, delta, sigma, verbose=True):
    """Exact check of conditions (1)-(4) of the module docstring. Returns (ok, data)."""
    eps, delta = F(eps), F(delta)
    # legal range
    if not (delta > 0 and 0 < eps < delta / (1 + delta)):
        return False, {"why": "parameters outside the legal range"}
    W = weight_matrix(n, eps, delta, arc)
    s = sorted(sigma)
    A = [[F(1) if i == j else -W[i][j] for j in range(n)] for i in range(n)]  # I - W
    A_s = [[A[i][j] for j in s] for i in s]
    x_s = solve(A_s, [F(1)] * len(s))          # theta = 1
    if x_s is None:
        return False, {"why": "I - W_sigma is singular"}
    if not all(v > 0 for v in x_s):
        return False, {"why": "x_sigma is not > 0 (sigma not permitted)"}
    x = [F(0)] * n
    for i, i2 in enumerate(s):
        x[i2] = x_s[i]
    # the fixed-point equations, and the strict off-support inequalities
    for k in range(n):
        lhs = sum(W[k][j] * x[j] for j in range(n)) + 1
        if k in sigma:
            if lhs != x[k]:
                return False, {"why": "the fixed-point equation fails", "k": k}
            if not lhs > 0:
                return False, {"why": "the threshold is active on sigma", "k": k}
        elif not lhs < 0:
            return False, {"why": "an off-support inequality is not strict", "k": k}
    # linear stability: every eigenvalue of -I + W_sigma sigma has negative real part
    M = [[-A_s[i][j] for j in range(len(s))] for i in range(len(s))]   # -I + W = -(I - W)
    cp = charpoly(M)
    if not routh_stable(cp):
        return False, {"why": "not linearly stable", "charpoly": [str(c) for c in cp]}
    if not is_nondegenerate(n, W):
        return False, {"why": "the network is not nondegenerate"}
    if is_target_free_clique(n, arc, sigma):
        return False, {"why": "sigma is a target-free clique: not a counterexample"}
    return True, {"x": [str(v) for v in x_s], "charpoly": [str(c) for c in cp]}


# --------------------------------------------------------------------------------------
# 1. the witness: the six-vertex digraph of arXiv:2607.21396 (equation 19)
# --------------------------------------------------------------------------------------
# N is the "nonedge matrix" of that paper: N_ij = 1 (i != j) iff there is NO arc j->i.
# Rows/columns are the vertices 1..6 in that order.
NONEDGE = [
    [0, 0, 0, 0, 1, 1],
    [0, 0, 0, 0, 0, 1],
    [0, 0, 0, 0, 0, 1],
    [1, 1, 0, 0, 1, 0],
    [0, 0, 1, 1, 0, 0],
    [0, 0, 0, 1, 1, 0],
]
# delta = 29 eps / 25; eps = 1/100 is rational and the paper's theorem holds for every
# sufficiently small eps (its stability argument is uniform for eps -> 0).
EPS = F(1, 100)
DELTA = F(29, 2500)


def arc_of(nonedge):
    """arc(j, i) = the arc j -> i exists, i.e. N_ij = 0 in the nonedge matrix."""
    return lambda j, i: i != j and nonedge[i][j] == 0


def main():
    log = []

    # ---- 1. the six-neuron witness ----------------------------------------------------
    n = len(NONEDGE)
    arc = arc_of(NONEDGE)
    ok, data = check_witness(n, arc, EPS, DELTA, range(n))
    log.append("six-vertex witness at eps=%s delta=%s: %s" % (EPS, DELTA, "ACCEPTED" if ok else "REJECTED"))
    if not ok:
        print(json.dumps({"error": "the six-vertex witness failed: " + str(data)}))
        return 1
    log.append("  x_sigma = " + ", ".join(data["x"]))
    log.append("  det(z I - (-I + W)) = " + " ".join(data["charpoly"]))
    # why sigma is not a target-free clique: the pair (4,5) has no arc in either direction,
    # so the full vertex set is not a clique (and sigma is the full vertex set, so there is
    # no outside vertex at all: the only way to be a target-free clique is to be a clique).
    assert not arc(3, 4) and not arc(4, 3)          # vertices 4 and 5 of the paper (0-based: 3, 4)
    log.append("  vertices 4 and 5 are joined in neither direction: the full support is not a clique")
    log.append("  the network is nondegenerate and every outside inequality is strict (none: sigma is all vertices)")

    # ---- 2. a second, independent witness value: eps = 1/1000 -------------------------
    ok2, data2 = check_witness(n, arc, F(1, 1000), F(29, 25000), range(n))
    log.append("the same digraph at eps=1/1000: %s" % ("ACCEPTED" if ok2 else "REJECTED"))
    if not ok2:
        print(json.dumps({"error": "the second parameter point failed"}))
        return 1

    # ---- 3. exhaustive finite check at the standard parameters, n = 5 ------------------
    # All 4^10 = 2^20 labelled 5-vertex digraphs: a digraph is a subset of the 20 ordered pairs
    # of distinct vertices.  The vertex set is the only support of size 5, and supports of size
    # <= 4 are a theorem of the literature, so this covers every 5-vertex candidate.
    # At eps = 1/4, delta = 1/2: beta = (eps+delta)/eps = 3, t = (1-eps)/eps = 3 and
    #     I - W = eps (C + t J),   C = I + beta D,   D the nonedge matrix,
    # so sigma is permitted iff C^{-1} 1 > 0 (Lemma 2.1 of the paper; Cramer's rule below) and
    # -I + W is Hurwitz stable iff K = C + t J has all eigenvalues with positive real part.
    eps, delta = F(1, 4), F(1, 2)
    beta, t = (eps + delta) / eps, (1 - eps) / eps
    if beta != 3 or t != 3:
        print(json.dumps({"error": "unexpected parameters"}))
        return 1
    beta, t = int(beta), int(t)          # integers: the scan below is integer arithmetic
    n5 = 5
    positions = [(i, j) for i in range(n5) for j in range(n5) if i != j]
    counterexamples = []
    permitted = 0
    for mask in range(1 << len(positions)):
        # C = I + 3D, integer; y = C^{-1} 1 has y_i = det(C with column i replaced by 1)/det(C),
        # so y > 0 iff all those numerators have the sign of det(C).
        C = [[0] * n5 for _ in range(n5)]
        for i in range(n5):
            C[i][i] = 1
        nonempty = False
        for b, (i, j) in enumerate(positions):
            if (mask >> b) & 1:
                C[i][j] = 1 + beta                        # = 4 at beta = 3
                nonempty = True
        if not nonempty:
            continue                                  # the bidirected clique: the known case
        dc = det_int(C)
        if dc == 0:
            continue
        ok = True
        for i in range(n5):
            M = [row[:] for row in C]
            for k in range(n5):
                M[k][i] = 1
            if det_int(M) * dc <= 0:
                ok = False
                break
        if not ok:
            continue
        permitted += 1
        K = [[C[i][j] + 3 for j in range(n5)] for i in range(n5)]      # C + t J, t = 3
        if routh_stable(charpoly_int([[-K[i][j] for j in range(n5)] for i in range(n5)])):
            counterexamples.append(mask)
    log.append("standard parameters (1/4,1/2), all 2^20 five-vertex digraphs: %d permitted with a "
               "non-clique support, %d of them linearly stable"
               % (permitted, len(counterexamples)))
    if counterexamples:
        print(json.dumps({"error": "a five-vertex counterexample exists at the standard parameters",
                          "masks": counterexamples[:10]}))
        return 1

    # ---- 4. the interval for the minimal number of neurons ----------------------------
    # upper end: the witness above (6 neurons).  lower end: supports of size <= 4 are settled
    # in the literature, and the exhaustive check in section 3 gives 5 at the standard parameters.
    interval = ["5", "6"]
    for line in log:
        print("# " + line)
    print(json.dumps({"interval": interval}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
