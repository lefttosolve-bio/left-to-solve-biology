"""Exact CTLN certificates for the instability bound and stable state count.
Python 3.12, standard library only. Proof, sources and conventions in README.md."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, lcm
from fractions import Fraction
from functools import cache


def require(ok, data):
    if not ok:
        raise ArithmeticError(data)


def characteristic(A):
    """det(zI+A) in descending order, then adj(A) times the vector of ones."""
    n = len(A)
    I = range(n)
    B = [[int(i == j) for j in I] for i in I]
    p = [1]
    for k in range(1, n + 1):
        AB = [[sum(a * b for a, b in zip(row, col)) for col in zip(*B)] for row in A]
        ck, rem = divmod(sum(AB[i][i] for i in I), k)
        require(rem == 0, A)
        p.append(ck)
        if k < n:
            B = [[ck * (i == j) - AB[i][j] for j in I] for i in I]
    return p, list(map(sum, B))


def multiply(p, q):
    z = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            z[i + j] += a * b
    return z


def subtract(p, q):
    return [a - b for a, b in zip(p, q, strict=True)]


def obstruction(R):
    n = len(R)
    # Identical rows give identical coordinates. Count sources by their row.
    L = [Counter(R[j] for j in r) for r in R]
    if any(p >= q + Counter([r]) for r, q in zip(R, L) for p in L):
        return "rows"

    # Coefficients in z are affine in b. Lists in b use ascending order.
    def at(b):
        return characteristic(
            [[int(i == j) + 2 * (j in r) + b for j in range(n)] for i, r in enumerate(R)]
        )[0]

    T = [[x, y - x] for x, y in zip(at(0), at(1))]
    for k in range(2, n + 1):
        if max(T[k]) <= 0:
            return "c" + str(k)
    if n >= 3:
        a, b, d, e, f = (T[1:] + [[0, 0], [0, 0]])[:5]
        h2 = subtract(multiply(a, b), d + [0])
        if max(h2) <= 0:
            return "H2"
    if n >= 4:
        q = subtract(multiply(a, e), f + [0])
        h3 = subtract(multiply(d, h2), multiply(a, q))
        if max(h3) <= 0:
            return "H3"
    if n == 5:
        h4 = subtract(multiply(e, h3), multiply(f, subtract(multiply(b, h2), q + [0])))
        if max(h4) <= 0:
            return "H4"
    raise ArithmeticError(("unresolved", R))


def certify(n):
    I = range(n)
    rows = [[list(combinations([j for j in I if j != i], d)) for d in I] for i in I]
    counts = Counter()
    for degrees in combinations_with_replacement(I, n):
        if degrees[-1] == 0:
            continue
        for R in product(*(rows[i][d] for i, d in enumerate(degrees))):
            counts[obstruction(R)] += 1
    print(n, "active vertices, sorted degrees:", sum(counts.values()), dict(sorted(counts.items())))


def witness(masks, D, E, F):
    """epsilon=E/D, delta=F/D. Test A = D(I-W) over the integers."""
    n = len(masks)
    I = range(n)
    require(0 < E < D and F > 0 and E * (D + F) < D * F, "legality")
    require(
        any(masks) and all(0 <= r < 2 ** n and not (r >> i & 1) for i, r in enumerate(masks)),
        "graph",
    )
    A = [[E * (i == j) + D - E + (E + F) * (r >> j & 1) for j in I] for i, r in enumerate(masks)]
    require(all(A[i][j] % 3 == (i == j) for i in I for j in I), "mod 3")
    p, y = characteristic(A)
    require(min(y) > 0 and p[-1] > 0, "positivity")
    require(all(sum(a * b for a, b in zip(row, y)) == p[-1] for row in A), "residual")
    H = [[p[k] if 0 <= (k := 2 * j + 1 - i) <= n else 0 for j in I] for i in I]
    # Positive pivots certify all leading minors. Eliminate with positive scalings.
    while H:
        pivot = H[0][0]
        require(pivot > 0, "Hurwitz")
        H = [[pivot * a - row[0] * b for a, b in zip(row[1:], H[0][1:])] for row in H[1:]]
    print(n, "active vertices, x =", [D * v for v in y], "/", p[-1], "stable")


# Missing-arc masks. Orders 9--14 are relabelled from #54 and #253.
CORE = [66, 24, 10, 64, 132, 66, 144, 10, 22]
START = [6, 128, 256, 256, 256, 256, 260]
BLOCK = [0, 4, 66, 262]
SMALL = {
    9: ([6, 32, 80, 33, 3, 68, 3], [40, 73]),
    10: ([64, 24, 10, 64, 132, 66, 144, 3], [35, 96]),
    11: ([66, 260, 160, 64, 66, 258, 132, 258, 64], [25, 32]),
    12: ([66, 24, 10, 64, 132, 66, 144, 10, 64], [64, 41, 256]),
    13: (CORE, [0, 297, 4, 64]),
    14: (CORE, [0, 297, 4, 64, 132]),
    15: (CORE, [0, 297, 4, 64, 66, 256]),
}


def det(M):
    """Bareiss elimination."""
    M = [list(row) for row in M]
    sign = old = 1
    for i in range(len(M) - 1):
        if not M[i][i]:
            j = next((j for j in range(i + 1, len(M)) if M[j][i]), None)
            if j is None:
                return 0
            M[i], M[j] = M[j], M[i]
            sign = -sign
        for j in range(i + 1, len(M)):
            for k in range(i + 1, len(M)):
                v = M[j][k] * M[i][i] - M[j][i] * M[i][k]
                M[j][k], rem = divmod(v, old)
                require(rem == 0, "division")
        old = M[i][i]
    return sign * M[-1][-1]


def cramer(M):
    return [
        det([[1 if j == k else v for j, v in enumerate(row)] for row in M]) for k in range(len(M))
    ]


@cache
def classify(rows):
    n = len(rows)
    C = {7: 14, 8: 57}.get(n)
    if n == 9:
        C = {260: 285, 24: 313 if rows[-1] == 64 else 57}[rows[1]]
    require(all((not (C >> i & 1)) == bool(C & r) for i, r in enumerate(rows)), "target-free")
    full = (1 << n) - 1
    for mask in range(1, full):
        if mask == C:
            continue
        S = [j for j in range(n) if mask >> j & 1]
        vals = []
        for k in range(len(S) + 1):
            c = 2987 + 26 * k
            B = [[1000 * (i == j) + c * (rows[i] >> j & 1) for j in S] for i in S]
            d = det(B)
            p = cramer(B)
            vals.append(
                [
                    d,
                    *p,
                    *[
                        c * sum(x for j, x in zip(S, p) if r >> j & 1) - d
                        for i, r in enumerate(rows)
                        if not mask >> i & 1
                    ],
                ]
            )
        require(any(positive([-x for x in v]) for v in zip(*vals)), ("exclude", mask))
    print("Core size", n, "eliminated", full - 2, "other nonempty core supports")
    return C


def differences(a):
    out = []
    while a:
        out.append(a[0])
        a = [x - y for x, y in zip(a[1:], a)]
    return out


def positive(values):
    """Given p(0),...,p(d) and deg p<=d, certify p>0 on [0,1].
    Compute d! p in the power basis and substitute x=y/(1+y).
    """
    n = len(values) - 1
    p = [0] * (n + 1)
    b = [1]
    for j, v in enumerate(differences(values)):
        for i, w in enumerate(b):
            p[i] += v * w * (factorial(n) // factorial(j))
        b = [x - j * y for x, y in zip([0] + b, b + [0])]
    return all(sum(p[j] * comb(n - j, i - j) for j in range(i + 1)) > 0 for i in range(n + 1))


def feasibility(core, extra):
    # c in [2987/1000,3013/1000]. Cramer's rule for B y = 1.
    n = len(core)
    vals = []
    for k in range(n + 1):
        c = 2987 + 26 * k
        B = [[1000 * (i == j) + c * (r >> j & 1) for j in range(n)] for i, r in enumerate(core)]
        d = det(B)
        p = cramer(B)
        vals.append(
            [d, *p, *[d - c * sum(x for j, x in enumerate(p) if r >> j & 1) for r in extra]]
        )
    require(all(positive(list(v)) for v in zip(*vals)), "feasibility")


def hurwitz(A):
    n = len(A)
    p, _ = characteristic(A)
    H = [[p[k] if 0 <= (k := 2 * j + 1 - i) <= n else 0 for j in range(n)] for i in range(n)]
    return [det([r[:h] for r in H[:h]]) for h in range(1, n + 1)]


def spectral(core, extra, step, cmax, lo, hi):
    # At c=cmax, s'=lo+(hi-lo)x. Tail count varies by whole blocks.
    q = lcm(cmax.denominator, lo.denominator, hi.denominator)
    c = int(q * cmax)
    n = len(core)
    K = n + 1
    grid = []
    for b in range(K + 1 if step else 1):
        tail = extra + b * step
        counts = [sum(r >> j & 1 for r in tail) for j in range(n)]
        ev = []
        for x in range(K + 1):
            s = int(q * (lo + (hi - lo) * x))
            A = [
                [q * (i == j) + s + c * (row >> j & 1) for j in range(n)] + [s]
                for i, row in enumerate(core)
            ]
            A.append([s * len(tail) + c * m for m in counts] + [q + s * len(tail)])
            ev.append(hurwitz(A))
        grid.append(ev)
    for h in range(1, K + 1):
        coeffs = [differences([grid[b][x][h - 1] for b in range(len(grid))]) for x in range(h + 1)]
        for k, v in enumerate(zip(*coeffs)):
            if k and not any(v):
                continue
            require(k <= h and positive(list(v)), ("Hurwitz", h, k, lo, hi))


def solve(m):
    """m=9,...,15 are individual sizes. m=16,...,19 covers m+4k for all k>=0."""
    core, tail = SMALL[m] if m < 16 else (CORE, START + BLOCK[: m - 16])
    step = [] if m < 16 else BLOCK
    require(len(core) + len(tail) == m and any(core), "size")
    require(
        all(0 <= r < 2 ** len(core) and not (r >> i & 1) for i, r in enumerate(core + tail + step)),
        "mask",
    )
    C = classify(tuple(core))
    loss = len(core) - C.bit_count() + sum(bool(r & C) for r in tail)
    require(loss == (5 if m == 11 or m >= 16 else 6) and not any(C & r for r in step), "deficit")
    feasibility(core, sorted(set(tail + step)))
    # Prove the parameter enclosures used by the polynomial tests.
    r = Fraction(3, 1000) if m == 9 else Fraction(32, 10000)
    eps_max, delta_min = (1 + r) / 4, (1 - r) / 2
    require(eps_max * (1 + delta_min) < delta_min, "whole square legal")
    cmin, cmax = 1 + 2 * (1 - r) / (1 + r), 1 + 2 * (1 + r) / (1 - r)
    require(Fraction(2987, 1000) <= cmin <= cmax <= Fraction(3013, 1000), "c bounds")
    if m == 9:
        for j in range(16):
            u0, u1 = -r + 2 * r * j / 16, -r + 2 * r * (j + 1) / 16
            T = 1 + 2 * (1 + r) / (1 + u0)
            lower = T * (3 - u1) / (3 + u1 + 2 * r)
            upper = T * (3 - u0) / (3 + u0 - 2 * r)
            spectral(core, tail, step, T, lower, upper)
    else:
        T, lo, hi = Fraction(3013, 1000), Fraction(2987, 1000), Fraction(304, 100)
        require(lo <= T * (3 - r) / (3 + 3 * r) <= T * (3 + r) / (3 - 3 * r) <= hi, "s bounds")
        spectral(core, tail, step, T, lo, hi)
    print("m =", m, "+ 4k" if step else "", " core clique mask", C, "deficit", loss, "passed")


if __name__ == "__main__":
    for size in range(2, 6):
        certify(size)
    # Geneson (arXiv:2607.21396), weights as in Left to Solve Biology #5.
    witness([48, 32, 32, 19, 12, 24], 2500, 25, 29)
    # jaykobdetar, Left to Solve Biology #54.
    witness([160, 24, 290, 128, 320, 130, 10, 272, 10], 4, 1, 2)

    for m in range(9, 20):
        solve(m)
    print("Independent relative perturbations through 0.30% for m=9, 0.32% for m>=10.")
    print("For every n>=25, this family has M(n) stable noncliques and 3^(m-d) stable cliques.")
    print('{"interval":["6","6"]}')
