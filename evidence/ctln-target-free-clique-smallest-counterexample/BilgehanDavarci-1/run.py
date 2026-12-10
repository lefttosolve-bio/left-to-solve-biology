"""Minimal number of neurons of a counterexample to the CTLN target-free clique conjecture.

Standard library only, exact integer / rational arithmetic only, no floats.

NOTATION.  N is the non-edge matrix of a loopless digraph: N[i][j] = 1 iff i != j and
j does NOT point to i.  With theta = 1,
    I - W = eps * K,   K = I + beta*N + tau*J,   beta = 1 + delta/eps,   tau = (1-eps)/eps.
The legal range  delta > 0, 0 < eps < delta/(1+delta)  is exactly
    beta = 2 + w,   tau = (1 + r)/w,   w > 0, r > 0          (a bijection onto the quadrant).

LOWER BOUND.  For every non-complete digraph on n = 2..5 vertices (up to isomorphism) we show
that no (w, r) in the open positive quadrant satisfies a list of conditions each of which is
NECESSARY for a stable fixed point with full support.
UPPER BOUND.  One 6-vertex digraph (Geneson, arXiv:2607.21396) is checked exactly at rational
eps, delta.
ALSO.  A 10-vertex counterexample at the standard parameters (1/4, 1/2) is checked exactly.
"""
import itertools
import json
from fractions import Fraction
from math import comb, lcm


# ---------------------------------------------------------------- digraphs up to isomorphism
def digraphs(n):
    """One non-edge matrix N per isomorphism class (all 2^(n(n-1)) labelled ones are marked)."""
    pairs = [(i, j) for i in range(n) for j in range(n) if i != j]
    index = {p: k for k, p in enumerate(pairs)}
    maps = [[index[(p[i], p[j])] for i, j in pairs] for p in itertools.permutations(range(n))]
    seen = bytearray(1 << len(pairs))
    for mask in range(1 << len(pairs)):
        if seen[mask]:
            continue
        bits = [k for k in range(len(pairs)) if mask >> k & 1]
        for relabel in maps:
            image = 0
            for k in bits:
                image |= 1 << relabel[k]
            seen[image] = 1
        N = [[0] * n for _ in range(n)]
        for k in bits:
            i, j = pairs[k]
            N[i][j] = 1
        yield N


# ---------------------------------------------------------------- determinants
def signed_permutations(m):
    out = []
    for p in itertools.permutations(range(m)):
        inversions = sum(p[i] > p[j] for i in range(m) for j in range(i + 1, m))
        out.append((p, -1 if inversions % 2 else 1))
    return out


PERMS = {m: signed_permutations(m) for m in range(7)}


def det_beta(N, S, ones_column=None):
    """det of the principal submatrix S of C = I + beta*N, as coefficients in beta.
    If ones_column is given, that column is first replaced by all ones (Cramer / adjugate)."""
    m = len(S)
    result = [0] * (m + 1)
    for p, sign in PERMS[m]:
        degree = 0
        for i in range(m):
            j = p[i]
            if j == ones_column or j == i:   # entry equals 1
                continue
            if not N[S[i]][S[j]]:            # entry equals 0
                break
            degree += 1                      # entry equals beta
        else:
            result[degree] += sign
    return result


# ---------------------------------------------------------------- polynomials in (w, r)
def add(a, b, s=1):
    out = dict(a)
    for key, v in b.items():
        out[key] = out.get(key, 0) + s * v
    return out


def mul(a, b):
    out = {}
    for (i, j), u in a.items():
        for (k, l), v in b.items():
            key = (i + k, j + l)
            out[key] = out.get(key, 0) + u * v
    return out


def det_poly(M):
    total = {}
    for p, sign in PERMS[len(M)]:
        term = {(0, 0): sign}
        for i, j in enumerate(p):
            term = mul(term, M[i][j])
            if not term:
                break
        total = add(total, term)
    return total


def shift_by_2(c):
    """p(beta) -> p(w + 2)."""
    out = [0] * len(c)
    for d, a in enumerate(c):
        for k in range(d + 1):
            out[k] += a * comb(d, k) * 2 ** (d - k)
    return out


def necessary_conditions(N):
    """Polynomials in (w, r) that must ALL be > 0 at a stable fixed point with full support.

    (1) x_i > 0.  K^{-1} 1 = adj(C) 1 / det K  (adj(C + tau J) 1 = adj(C) 1), C = I + beta N.
        Stability forces det K > 0, so we need u_i = (adj C 1)_i = det(C with column i := 1) > 0.
    (2) Stability.  The Jacobian is -eps K, so  z^n + a_1 z^(n-1) + ... + a_n = det(zI + K)
        must be Hurwitz.  a_k = sum of the k x k principal minors of K
        = sum over |S| = k of [det C_S + tau * 1' adj(C_S) 1].  Then  P_k := w a_k  is a polynomial.
        Necessary: a_k > 0 and every Hurwitz determinant D_m > 0.  w^m D_m is the determinant of
        the Hurwitz matrix with a_k replaced by P_k (and a_0 = 1 by P_0 = w).
    (3) n = 5 only: a_3^2 - 4 a_1 a_5 > 0.  With d = a_1 a_2 - a_3 and f = a_1 a_4 - a_5 one has
        the identity  a_1 D_4 = -(a_5 d^2 - a_3 d f + a_1 f^2).  Since a_1 > 0, a_5 > 0 and
        D_4 > 0, that quadratic form in (d, f) takes a negative value, so its discriminant is > 0.
        (Without (3) two digraphs have a single point where D_2 = D_4 = 0, which box
        subdivision cannot separate.)
    """
    n = len(N)
    full = list(range(n))
    conditions = []
    for i in range(n):
        u = shift_by_2(det_beta(N, full, i))
        conditions.append({(d, 0): v for d, v in enumerate(u) if v})

    P = [{(1, 0): 1}]                                   # P_0 = w
    for k in range(1, n + 1):
        c = [0] * (n + 1)                               # sum det C_S
        d = [0] * (n + 1)                               # sum 1' adj(C_S) 1
        for S in itertools.combinations(range(n), k):
            for t, v in enumerate(det_beta(N, S)):
                c[t] += v
            for column in range(k):
                for t, v in enumerate(det_beta(N, S, column)):
                    d[t] += v
        poly = {}                                       # w a_k = w c(w+2) + (1+r) d(w+2)
        for t, v in enumerate(shift_by_2(c)):
            poly = add(poly, {(t + 1, 0): v})
        for t, v in enumerate(shift_by_2(d)):
            poly = add(poly, {(t, 0): v, (t, 1): v})
        P.append({key: v for key, v in poly.items() if v})

    conditions += P[1:]
    for m in range(2, n):                               # D_1 = a_1, D_n = a_n D_(n-1)
        H = [[P[2 * j - i + 1] if 0 <= 2 * j - i + 1 <= n else {} for j in range(m)]
             for i in range(m)]
        conditions.append(det_poly(H))
    if n == 5:
        conditions.append(add(mul(P[3], P[3]), mul(P[1], P[5]), -4))
    return conditions


# ---------------------------------------------------------------- Bernstein subdivision
def bernstein(p):
    """Bernstein coefficients on [0,1]^2 (times a positive integer) of
    (1-x)^dx (1-y)^dy p(x/(1-x), y/(1-y)), i.e. p_ij / (C(dx,i) C(dy,j))."""
    p = {key: v for key, v in p.items() if v}
    if not p:
        return [[0]]
    dx = max(i for i, _ in p)
    dy = max(j for _, j in p)
    lx = lcm(*[comb(dx, i) for i in range(dx + 1)])
    ly = lcm(*[comb(dy, j) for j in range(dy + 1)])
    return [[p.get((i, j), 0) * (lx // comb(dx, i)) * (ly // comb(dy, j))
             for j in range(dy + 1)] for i in range(dx + 1)]


def halve(v):
    """de Casteljau at 1/2, scaled by 2^degree so that it stays in the integers."""
    degree = len(v) - 1
    left = [0] * (degree + 1)
    right = [0] * (degree + 1)
    current = v
    for level in range(degree + 1):
        left[level] = current[0] << (degree - level)
        right[degree - level] = current[-1] << (degree - level)
        current = [a + b for a, b in zip(current, current[1:])]
    return left, right


def halve_x(B):
    columns = [halve(list(c)) for c in zip(*B)]
    return ([list(row) for row in zip(*[c[0] for c in columns])],
            [list(row) for row in zip(*[c[1] for c in columns])])


def halve_y(B):
    rows = [halve(row) for row in B]
    return [r[0] for r in rows], [r[1] for r in rows]


def solve_system(conditions, max_depth=40, max_boxes=4000):
    """Is {all conditions > 0, w > 0, r > 0} empty?  Returns (status, boxes).
    'EMPTY'    proved: on every box of a cover of [0,1]^2 some condition has all Bernstein
               coefficients <= 0, hence is <= 0 on the whole box.
    'FEASIBLE' proved non-empty: on some box every coefficient of every condition is > 0.
    'UNKNOWN'  neither within the limits (never counted as a proof of anything)."""
    stack = [([bernstein(c) for c in conditions], 0)]
    boxes = 0
    while stack:
        forms, depth = stack.pop()
        boxes += 1
        if any(all(v <= 0 for row in B for v in row) for B in forms):
            continue
        if all(v > 0 for B in forms for row in B for v in row):
            return "FEASIBLE", boxes
        if depth >= max_depth or boxes > max_boxes:
            return "UNKNOWN", boxes
        parts = [(halve_x if depth % 2 == 0 else halve_y)(B) for B in forms]
        for side in (0, 1):
            stack.append(([p[side] for p in parts], depth + 1))
    return "EMPTY", boxes


# ---------------------------------------------------------------- the 6-neuron example
GENESON_N = [[0, 0, 0, 0, 1, 1],
             [0, 0, 0, 0, 0, 1],
             [0, 0, 0, 0, 0, 1],
             [1, 1, 0, 0, 1, 0],
             [0, 0, 1, 1, 0, 0],
             [0, 0, 0, 1, 1, 0]]
EPS = Fraction(1, 100)
DELTA = Fraction(29, 25) * EPS


# ---------------------------------------------------------------- question (b): standard parameters
# 10 neurons, stable full support, not a clique, at (eps, delta) = (1/4, 1/2).  Found by local search.
STANDARD_N = [[0, 0, 0, 1, 0, 0, 0, 0, 0, 0],
              [1, 0, 1, 0, 0, 0, 0, 0, 0, 1],
              [1, 0, 0, 0, 0, 1, 0, 1, 0, 1],
              [0, 1, 0, 0, 0, 0, 0, 0, 0, 0],
              [0, 1, 0, 0, 0, 1, 0, 0, 0, 0],
              [1, 1, 0, 0, 0, 0, 0, 0, 0, 0],
              [0, 1, 1, 0, 0, 0, 0, 0, 0, 0],
              [0, 0, 0, 1, 0, 0, 0, 0, 0, 0],
              [0, 0, 1, 0, 1, 0, 0, 0, 0, 0],
              [0, 0, 0, 1, 0, 0, 0, 0, 0, 0]]


def solve_linear(A, b):
    n = len(A)
    M = [list(row) + [b[i]] for i, row in enumerate(A)]
    for c in range(n):
        pivot = next(r for r in range(c, n) if M[r][c])
        M[c], M[pivot] = M[pivot], M[c]
        for r in range(n):
            if r != c and M[r][c]:
                factor = M[r][c] / M[c][c]
                M[r] = [a - factor * v for a, v in zip(M[r], M[c])]
    return [M[i][n] / M[i][i] for i in range(n)]


def characteristic_polynomial(A):
    """Faddeev-LeVerrier, exact."""
    n = len(A)
    coefficients = [Fraction(1)]
    M = [[Fraction(0)] * n for _ in range(n)]
    for k in range(1, n + 1):
        for i in range(n):
            M[i][i] += coefficients[-1]
        M = [[sum(A[i][l] * M[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        coefficients.append(-sum(M[i][i] for i in range(n)) / k)
    return coefficients


def hurwitz_stable(c):
    """All leading Hurwitz determinants of the monic polynomial c are positive (exact)."""
    n = len(c) - 1
    for m in range(1, n + 1):
        H = [[c[2 * j - i + 1] if 0 <= 2 * j - i + 1 <= n else Fraction(0) for j in range(m)]
             for i in range(m)]
        det = Fraction(1)
        for k in range(m):
            pivot = next((r for r in range(k, m) if H[r][k]), None)
            if pivot is None:
                return False
            if pivot != k:
                H[k], H[pivot] = H[pivot], H[k]
                det = -det
            det *= H[k][k]
            for r in range(k + 1, m):
                factor = H[r][k] / H[k][k]
                H[r] = [a - factor * v for a, v in zip(H[r], H[k])]
        if det <= 0:
            return False
    return True


def check_example(N, eps, delta):
    n = len(N)
    assert delta > 0 and 0 < eps < delta / (1 + delta), "illegal parameters"
    W = [[Fraction(0) if i == j else (-1 - delta if N[i][j] else -1 + eps) for j in range(n)]
         for i in range(n)]
    A = [[Fraction(int(i == j)) - W[i][j] for j in range(n)] for i in range(n)]    # I - W
    x = solve_linear(A, [Fraction(1)] * n)
    assert all(sum(A[i][j] * x[j] for j in range(n)) == 1 for i in range(n))
    assert all(v > 0 for v in x), "support not positive"
    assert hurwitz_stable(characteristic_polynomial([[-a for a in row] for row in A])), "unstable"
    assert any(N[i][j] for i in range(n) for j in range(n)), "support is a clique"
    return x


# ---------------------------------------------------------------- main
def main():
    lower = 6
    expected = {2: 2, 3: 15, 4: 217, 5: 9607}            # OEIS A000273 minus the complete graph
    for n in (2, 3, 4, 5):                                # n = 1: the only graph is a clique
        graphs = bad = total = largest = 0
        for N in digraphs(n):
            if not any(map(any, N)):
                continue                                  # complete graph: a clique
            graphs += 1
            status, boxes = solve_system(necessary_conditions(N))
            total += boxes
            largest = max(largest, boxes)
            if status != "EMPTY":
                bad += 1
                print("not excluded:", n, N, status)
        assert graphs == expected[n]
        print(f"n={n}: {graphs} non-complete digraphs, {graphs - bad} excluded, "
              f"{total} boxes (largest {largest})", flush=True)
        if bad:
            lower = min(lower, n)

    # Positive control: the same code must NOT exclude the known counterexample.
    x = check_example(GENESON_N, EPS, DELTA)
    conditions = necessary_conditions(GENESON_N)
    w = DELTA / EPS - 1                                   # beta - 2
    r = (1 - EPS) / EPS * w - 1                           # tau * w - 1
    assert w > 0 and r > 0
    assert all(sum(v * w ** i * r ** j for (i, j), v in c.items()) > 0 for c in conditions), \
        "a necessary condition fails at a true counterexample: bug"
    status, boxes = solve_system(conditions)
    assert status != "EMPTY", "the exclusion test rejects a true counterexample: bug"
    print(f"control: all {len(conditions)} conditions of the 6-neuron graph are > 0 at "
          f"w={w}, r={r}; subdivision does not exclude it ({status})")

    print(f"6-neuron counterexample verified at eps={EPS}, delta={DELTA}; x =",
          [str(v) for v in x])
    x = check_example(STANDARD_N, Fraction(1, 4), Fraction(1, 2))
    print(f"standard parameters (1/4, 1/2): {len(STANDARD_N)}-neuron counterexample verified; x =",
          [str(v) for v in x])
    print(json.dumps({"interval": [str(lower), "6"]}))


if __name__ == "__main__":
    main()
