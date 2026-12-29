"""Trusted checker for max-number-of-ess (tools/biology_verify.py): re-derives U(A), the number of ESSs certified for a
symmetric rational matrix A, from A and the claimed supports alone, in exact rational arithmetic.

object.json: {"n": n, "A": [[a11, ..., a1n], ...], "supports": [s1, s2, ...]}
  a_ij: integers, or exact rationals as strings ("p/q" or a decimal); A must be symmetric.
  each support s: a list of distinct 0-based indices, or an integer bit mask (bit i = index i); supports distinct.
For each support I the checker requires (as the problem's verify_note):
  (1) A_II x = v 1, sum x = 1 has a unique solution, with x_i > 0 on I;
  (2) strict complementarity: (A x)_j < v for every j not in I;
  (3) A_II negative definite on {u : sum u = 0} (all pivots of the projected matrix negative).
These make x a strict local maximizer of x'Ax on the simplex (an ESS of the partnership game); distinct supports are
distinct ESSs. Cell: "U(n)"; value: the number of supports.
"""
from fractions import Fraction
import re

OBJECT = '{"n": n, "A": [[symmetric rational entries]], "supports": [index lists or bit masks]}'
MAX_N, MAX_SUPPORTS = 48, 40000
EXACT = re.compile(r"[+-]?(\d+(\.\d*)?|\.\d+)(/\d+)?")


SIDE = "lower"   # the object shows the quantity is at least its value


class Refused(Exception):
    pass


class Beyond(Refused):
    """Not decided here: larger than this checker takes, or past its search budget. A maintainer decides (exit 3, never red)."""


def entry(v):
    if isinstance(v, int) and not isinstance(v, bool) and abs(v) < 10 ** 30:
        return Fraction(v)
    if isinstance(v, int) and not isinstance(v, bool):
        raise Beyond(f"matrix entry with {len(str(abs(v)))} digits: this checker takes entries below 10^30 (not decided here)")
    if isinstance(v, str) and len(v) <= 60 and EXACT.fullmatch(v.strip()):
        return Fraction(v.strip())
    if isinstance(v, str) and EXACT.fullmatch(v.strip()):
        raise Beyond(f"matrix entry of {len(v)} characters: this checker takes at most 60 (not decided here)")
    raise Refused(f"a matrix entry (a {type(v).__name__}) is not an integer or an exact rational string")


def indices(s, n):
    if isinstance(s, int) and not isinstance(s, bool):
        if not 0 < s < (1 << n):
            raise Refused(f"support mask {s} is not a non-empty subset of the {n} strategies")
        return [i for i in range(n) if s >> i & 1]
    if isinstance(s, list) and s and all(isinstance(i, int) and not isinstance(i, bool) and 0 <= i < n for i in s) and len(set(s)) == len(s):
        return sorted(s)
    raise Refused(f"a support (a {type(s).__name__}) is neither a list of distinct indices 0..{n - 1} nor a bit mask")


def solve(M, b):
    """Exact Gaussian elimination; None when M is singular."""
    k = len(M)
    a = [row[:] + [b[i]] for i, row in enumerate(M)]
    for c in range(k):
        p = next((r for r in range(c, k) if a[r][c] != 0), None)
        if p is None:
            return None
        a[c], a[p] = a[p], a[c]
        piv = a[c][c]
        for r in range(c + 1, k):
            f = a[r][c]
            if f:
                f /= piv
                ar, ac = a[r], a[c]
                for j in range(c, k + 1):
                    ar[j] -= f * ac[j]
    x = [Fraction(0)] * k
    for r in range(k - 1, -1, -1):
        s = a[r][k] - sum(a[r][j] * x[j] for j in range(r + 1, k))
        x[r] = s / a[r][r]
    return x


def negative_definite(B):
    """All pivots of the symmetric B negative (LDL' without pivoting): B negative definite."""
    k = len(B)
    a = [row[:] for row in B]
    for c in range(k):
        if a[c][c] >= 0:
            return False
        for r in range(c + 1, k):
            f = a[r][c] / a[c][c]
            if f:
                for j in range(c, k):
                    a[r][j] -= f * a[c][j]
    return True


def derive(o):
    if not isinstance(o, dict) or set(o) != {"n", "A", "supports"}:
        raise Refused("expected exactly the keys n, A, supports")
    n = o["n"]
    if not isinstance(n, int) or isinstance(n, bool) or n < 2:
        raise Refused(f'"n" must be an integer from 2 to {MAX_N}')
    if n > MAX_N:
        raise Beyond(f'"n" must be an integer from 2 to {MAX_N}' + " (not decided here: a maintainer decides)")
    A = o["A"]
    if not (isinstance(A, list) and len(A) == n and all(isinstance(r, list) and len(r) == n for r in A)):
        raise Refused(f'"A" must be an {n} x {n} matrix (a list of {n} rows)')
    A = [[entry(v) for v in r] for r in A]
    if any(A[i][j] != A[j][i] for i in range(n) for j in range(i)):
        raise Refused("A is not symmetric")
    sup = o["supports"]
    if not isinstance(sup, list) or not sup:
        raise Refused(f'"supports" must list 1 to {MAX_SUPPORTS} supports')
    if len(sup) > MAX_SUPPORTS:
        raise Beyond(f'"supports" must list 1 to {MAX_SUPPORTS} supports' + " (not decided here: a maintainer decides)")
    seen = set()
    for s in sup:
        I = indices(s, n)
        key = sum(1 << i for i in I)
        if key in seen:
            raise Refused(f"support {I} is listed twice")
        seen.add(key)
        k = len(I)
        # (1) [A_II  -1; 1' 0] [x; v] = [0; 1]
        M = [[A[i][j] for j in I] + [Fraction(-1)] for i in I] + [[Fraction(1)] * k + [Fraction(0)]]
        sol = solve(M, [Fraction(0)] * k + [Fraction(1)])
        if sol is None:
            raise Refused(f"support {I}: the equilibrium equations have no unique solution")
        x, v = sol[:k], sol[k]
        if any(xi <= 0 for xi in x):
            raise Refused(f"support {I}: the equilibrium is not positive on its support")
        # (2) strict complementarity
        inside = set(I)
        for j in range(n):
            if j not in inside and sum(A[j][i] * x[t] for t, i in enumerate(I)) >= v:
                raise Refused(f"support {I}: strategy {j} earns at least the equilibrium payoff (no strict complementarity)")
        # (3) negative definite on sum u = 0: basis e_i - e_last
        last = I[-1]
        rest = I[:-1]
        B = [[A[i][j] - A[i][last] - A[last][j] + A[last][last] for j in rest] for i in rest]
        if rest and not negative_definite(B):
            raise Refused(f"support {I}: A is not negative definite on the support's tangent space")
    return f"U({n})", len(sup)
