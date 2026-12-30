"""Exact census of strict local maxima for one partnership game."""
import json


A = (
    (3720718, 5449107, 4913506, 7742594, 9198590, 8596806, 7742594, 9198590, 8596806, 8091372, 9414055, 8690476, 9730365, 8417482, 7184527, 6991801),
    (5449107, 2845657, 5885741, 9218554, 6879639, 9398078, 9218554, 6879639, 9398078, 9055355, 6645879, 9430573, 8141974, 7308846, 9037167, 9947554),
    (4913506, 5885741, 4244953, 8628133, 9329045, 7461697, 8628133, 9329045, 7461697, 8443026, 9078719, 7149369, 7295701, 8447420, 9637315, 6862002),
    (7742594, 9218554, 8628133, 3972281, 5725484, 4700058, 7916478, 8927038, 8942458, 7927948, 9056089, 8683964, 9864880, 8357431, 7024697, 7251422),
    (9198590, 6879639, 9329045, 5725484, 4073791, 5770047, 8927038, 6665506, 9209964, 8972212, 6800885, 9401576, 8110355, 7302519, 8616964, 9722630),
    (8596806, 9398078, 7461697, 4700058, 5770047, 3129366, 8942458, 9209964, 7679683, 8800664, 9198844, 7376519, 7268380, 8493580, 9936886, 7028169),
    (7742594, 9218554, 8628133, 7916478, 8927038, 8942458, 3972281, 5725484, 4700058, 7927948, 9056089, 8683964, 9864880, 8357431, 7024697, 7251422),
    (9198590, 6879639, 9329045, 8927038, 6665506, 9209964, 5725484, 4073791, 5770047, 8972212, 6800885, 9401576, 8110355, 7302519, 8616964, 9722630),
    (8596806, 9398078, 7461697, 8942458, 9209964, 7679683, 4700058, 5770047, 3129366, 8800664, 9198844, 7376519, 7268380, 8493580, 9936886, 7028169),
    (8091372, 9055355, 8443026, 7927948, 8972212, 8800664, 7927948, 8972212, 8800664, 3868771, 5449702, 4674147, 9786859, 8355120, 6994827, 7476393),
    (9414055, 6645879, 9078719, 9056089, 6800885, 9198844, 9056089, 6800885, 9198844, 5449702, 3672652, 5909873, 8145255, 7354942, 8719326, 9957127),
    (8690476, 9430573, 7149369, 8683964, 9401576, 7376519, 8683964, 9401576, 7376519, 4674147, 5909873, 3374458, 7302863, 8553725, 9579616, 6928130),
    (9730365, 8141974, 7295701, 9864880, 8110355, 7268380, 9864880, 8110355, 7268380, 9786859, 8145255, 7302863, 1, 5607927, 7394091, 6541641),
    (8417482, 7308846, 8447420, 8357431, 7302519, 8493580, 8357431, 7302519, 8493580, 8355120, 7354942, 8553725, 5607927, 6493812, 6141404, 7897811),
    (7184527, 9037167, 9637315, 7024697, 8616964, 9936886, 7024697, 8616964, 9936886, 6994827, 8719326, 9579616, 7394091, 6141404, 615487, 6007599),
    (6991801, 9947554, 6862002, 7251422, 9722630, 7028169, 7251422, 9722630, 7028169, 7476393, 9957127, 6928130, 6541641, 7897811, 6007599, 4986777),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def quotient(a, b):
    q, r = divmod(a, b)
    require(r == 0, "non-exact division")
    return q


def census(A):
    """Visit each nonempty principal submatrix of B, pruning failed pivots."""
    n = len(A)
    require(all(len(row) == n for row in A), "shape")
    require(all(type(x) is int and x == A[j][i]
                for i, row in enumerate(A) for j, x in enumerate(row)), "matrix")
    c = max(map(max, A)) + 1
    B = [[c - a for a in row] for row in A]
    witnesses = {}
    covered = 0

    def inspect(S, equations, det):
        # The triangular equations have original column numbers. Solve
        # B_SS w = det * 1 by back substitution. Stop at any nonpositive w.
        w = {}
        for i, row in zip(reversed(S), reversed(equations)):
            rhs = det * row[n] - sum(row[j] * v for j, v in w.items())
            v = quotient(rhs, row[i])
            if v <= 0:
                return
            w[i] = v
        gaps = [sum(row[j] * v for j, v in w.items()) - det for row in B]
        require(all(gaps[i] == 0 for i in S), "active payoff")
        if min(gaps) < 0:
            return
        outside = [gaps[i] for i in range(n) if i not in w]
        require(all(g > 0 for g in outside), "unresolved inactive tie")
        mask = sum(1 << i for i in S)
        require(mask not in witnesses, "duplicate")
        check_margins(B, S, w, gaps)
        witnesses[mask] = tuple(w[i] for i in S)

    def visit(S, equations, rows, previous):
        nonlocal covered
        for j in range(S[-1] + 1 if S else 0, n):
            row = rows[j]
            pivot = row[j]
            if pivot <= 0:
                # No superset of this prefix can be positive definite.
                covered += 1 << (n - 1 - j)
                continue
            covered += 1
            support = S + (j,)
            upper = equations + (row,)
            inspect(support, upper, pivot)
            if j + 1 == n:
                continue
            # Fraction-free Schur update, including the right-hand side.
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
    return witnesses


def scaled_inverse(H):
    """Compute an integer matrix Y with H Y = d I for a positive d."""
    n = len(H)
    unit = [[int(i == j) for j in range(n)] for i in range(n)]
    rows = [list(row) + v for row, v in zip(H, unit)]
    d = 1
    for i in range(n):
        pivot = rows[i][i]
        require(pivot > 0, "tangent curvature")
        for j in range(n):
            if j != i:
                a = rows[j][i]
                rows[j] = [quotient(pivot * x - a * y, d)
                           for x, y in zip(rows[j], rows[i])]
        d = pivot
    Y = [row[n:] for row in rows]
    for i in range(n):
        for j in range(n):
            require(sum(H[i][h] * Y[h][j] for h in range(n)) == d * unit[i][j],
                    "inverse identity")
    return Y, d


def check_margins(B, S, w, gaps):
    """Certify that all these supports persist under entrywise changes <= 1."""
    k = len(S)
    require(k == 7, "support size")
    total = sum(w.values())
    require(10000 * min(w.values()) > 29 * total, "active weight bound")
    b = S[-1]
    H = [[B[i][j] - B[i][b] - B[b][j] + B[b][b] for j in S[:-1]]
         for i in S[:-1]]
    Y, d = scaled_inverse(H)
    # q/d is the inverse on the tangent space, in the original face coordinates.
    q = [row + [-sum(row)] for row in Y]
    q.append([-sum(col) for col in zip(*q)])
    for i, row in zip(S, q):
        norm = sum(map(abs, row))
        require(k * norm < d, "regularity under perturbation")
        require(total * norm < w[i] * d, "positive perturbed weight")
    for j, gap in enumerate(gaps):
        if j in w:
            continue
        require(4 * gap > 11 * total, "outside payoff bound")
        # Common denominator total*d for the row x^T + B[j,S] q/d.
        row = [d * w[i] + total * sum(B[j][h] * q[r][t] for r, h in enumerate(S))
               for t, i in enumerate(S)]
        require(d * gap > total * d + sum(map(abs, row)), "perturbed outside payoff")


if __name__ == "__main__":
    require(len(A) == 16, "order")
    supports = census(A)
    count = str(len(supports))
    print(json.dumps({"interval": [count, count]}))
