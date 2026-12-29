"""Trusted checker for ctln-target-free-clique-smallest-counterexample (tools/biology_verify.py): re-derives, in exact
rational arithmetic, that a submitted CTLN has a nondegenerate stable fixed point whose support is not a target-free
clique, and returns the number of neurons n.

object.json: {"n": n, "edges": [[j, i], ...], "eps": "p/q", "delta": "p/q", "theta": "p/q" (optional, default 1),
              "support": [i, ...]}
  vertices 0..n-1; [j, i] is the edge j -> i (no loops, no repeats). Legal range: delta > 0, 0 < eps < delta/(1+delta),
  theta > 0. W_ii = 0, W_ij = -1+eps if j -> i, else -1-delta.
Checks: x_sigma solves (I - W_sigma,sigma) x = theta 1 exactly (nonsingular), every x_i > 0, every k outside sigma has
  sum_j W_kj x_j + theta < 0 (strict), the characteristic polynomial of -I + W_sigma,sigma (Faddeev-LeVerrier, exact)
  passes the Routh test with every first-column entry > 0 (a zero entry is refused, not certified), and sigma is not a
  target-free clique (some pair of sigma lacks an edge in either direction, or some k outside sigma receives an edge
  from every vertex of sigma).
Cell: none; value: n.
"""
from fractions import Fraction
import re

OBJECT = '{"n", "edges": [[j, i] for j -> i], "eps", "delta", "theta" (optional), "support"}'
MAX_N = 16
RAT = re.compile(r"-?[0-9]{1,40}(/[0-9]{1,40})?")


SIDE = "upper"   # a counterexample with n neurons bounds the minimum from above


class Refused(Exception):
    pass


class Beyond(Refused):
    """Not decided here: larger than this checker takes, or past its search budget. A maintainer decides (exit 3, never red)."""


LONG_RAT = re.compile(r"-?[0-9]+(/[0-9]+)?")


def rat(v, what):
    if isinstance(v, str) and not RAT.fullmatch(v) and LONG_RAT.fullmatch(v):
        raise Beyond(f'"{what}" has more than 40 digits: this checker takes at most 40 (not decided here)')
    if isinstance(v, bool) or not isinstance(v, (int, str)) or (isinstance(v, str) and not RAT.fullmatch(v)):
        raise Refused(f'"{what}" must be an exact rational written as "p/q" or an integer')
    try:
        return Fraction(v)
    except ZeroDivisionError:
        raise Refused(f'"{what}" has a zero denominator')


def solve(A, b):
    """Exact Gaussian elimination; None if A is singular."""
    m = len(A)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for c in range(m):
        p = next((r for r in range(c, m) if M[r][c] != 0), None)
        if p is None:
            return None
        M[c], M[p] = M[p], M[c]
        for r in range(m):
            if r != c and M[r][c] != 0:
                f = M[r][c] / M[c][c]
                M[r] = [a - f * e for a, e in zip(M[r], M[c])]
    return [M[i][m] / M[i][i] for i in range(m)]


def charpoly(A):
    """Coefficients [1, c1, ..., cm] of det(tI - A), Faddeev-LeVerrier over the rationals."""
    m = len(A)
    I = [[Fraction(int(i == j)) for j in range(m)] for i in range(m)]
    Mk, coeffs = [[Fraction(0)] * m for _ in range(m)], [Fraction(1)]
    for k in range(1, m + 1):
        Mk = [[sum(A[i][l] * Mk[l][j] for l in range(m)) + coeffs[-1] * I[i][j] for j in range(m)] for i in range(m)]
        AM = [[sum(A[i][l] * Mk[l][j] for l in range(m)) for j in range(m)] for i in range(m)]
        coeffs.append(-sum(AM[i][i] for i in range(m)) / k)
    return coeffs


def hurwitz(p):
    """Routh test for a monic real polynomial: True iff every first-column entry is > 0; False on a sign change.
    Raises Refused on a zero first-column entry (the test is then inconclusive here)."""
    r0, r1 = p[0::2], p[1::2]
    if not r1:
        return True
    rows = [r0, r1]
    while len(rows) < len(p):
        a, b = rows[-2], rows[-1]
        if b[0] == 0:
            raise Beyond("the Routh array has a zero in its first column: stability is not certified")
        nxt = [(b[0] * (a[i + 1] if i + 1 < len(a) else 0) - a[0] * (b[i + 1] if i + 1 < len(b) else 0)) / b[0]
               for i in range(max(len(a), len(b)) - 1)]
        rows.append(nxt or [Fraction(0)])
    for row in rows:
        if row[0] == 0:
            raise Beyond("the Routh array has a zero in its first column: stability is not certified")
    return all(row[0] > 0 for row in rows)


def derive(o):
    if not isinstance(o, dict) or not {"n", "edges", "eps", "delta", "support"} <= set(o) <= {"n", "edges", "eps", "delta", "theta", "support"}:
        raise Refused("expected the keys n, edges, eps, delta, support (and optionally theta)")
    n = o["n"]
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise Refused(f'"n" must be an integer from 1 to {MAX_N}')
    if n > MAX_N:
        raise Beyond(f'"n" must be an integer from 1 to {MAX_N}' + " (not decided here: a maintainer decides)")
    eps, delta = rat(o["eps"], "eps"), rat(o["delta"], "delta")
    theta = rat(o.get("theta", 1), "theta")
    if not (delta > 0 and 0 < eps < delta / (1 + delta)):
        raise Refused("illegal parameters: need delta > 0 and 0 < eps < delta/(1+delta)")
    if theta <= 0:
        raise Refused('"theta" must be > 0')
    E = o["edges"]
    if not isinstance(E, list):
        raise Refused('"edges" must be a list of [j, i] pairs')
    edge = set()
    for e in E:
        if not (isinstance(e, list) and len(e) == 2 and all(isinstance(v, int) and not isinstance(v, bool) and 0 <= v < n for v in e)):
            raise Refused(f"every edge is [j, i] with vertices 0..{n - 1}: one edge (a {type(e).__name__}) is not")
        if e[0] == e[1] or tuple(e) in edge:
            raise Refused(f"loop or repeated edge {e}")
        edge.add(tuple(e))
    S = o["support"]
    if not (isinstance(S, list) and S and all(isinstance(v, int) and not isinstance(v, bool) and 0 <= v < n for v in S) and len(set(S)) == len(S)):
        raise Refused(f'"support" must be a nonempty list of distinct vertices 0..{n - 1}')
    S = sorted(S)
    W = [[Fraction(0) if i == j else (-1 + eps if (j, i) in edge else -1 - delta) for j in range(n)] for i in range(n)]
    A = [[Fraction(int(a == b)) - W[a][b] for b in S] for a in S]
    x = solve(A, [theta] * len(S))
    if x is None:
        raise Refused("I - W restricted to the support is singular: no isolated fixed point")
    if any(v <= 0 for v in x):
        raise Refused("the fixed point is not positive on the whole support")
    for k in range(n):
        if k not in S and sum(W[k][j] * xj for j, xj in zip(S, x)) + theta >= 0:
            raise Refused(f"off-support inequality fails (not strict) at vertex {k}")
    J = [[-Fraction(int(a == b)) + W[a][b] for b in S] for a in S]
    if not hurwitz(charpoly(J)):
        raise Refused("-I + W on the support has an eigenvalue with nonnegative real part: not stable")
    clique = all((a, b) in edge and (b, a) in edge for a in S for b in S if a != b)
    target = any(all((j, k) in edge for j in S) for k in range(n) if k not in S)
    if clique and not target:
        raise Refused("the support is a target-free clique: this agrees with the conjecture")
    return None, n
