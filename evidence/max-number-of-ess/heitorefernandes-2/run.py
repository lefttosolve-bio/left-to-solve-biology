"""Exact ESS census of explicit symmetric games (https://lefttosolve.com/biology/p/max-number-of-ess).

Integers only: no floating point, no files, no network. The last line printed is
{"interval": [N, N]}, where N is the exact number of ESSs of the game of order 11 below.
"""
import json
import sys

# order n -> (number of ESSs claimed, symmetric integer payoff matrix)
GAMES = {
    11: (76, [
        [-1277421683, 216859473, 237813819, -1540467860, -125858350, 109839924, -1030422934, -823375196, 594520842, 1485448600, 268251473],
        [216859473, -780017140, 247473013, 1511074768, -714129735, 602771484, -363166402, 594653298, 144405605, -734887617, -20378586],
        [237813819, 247473013, -1380363725, -1128243435, 2009689288, -1476771055, -742992896, 1772469404, 5480487, -1033417544, 886268046],
        [-1540467860, 1511074768, -1128243435, -9999900000, 171798660, 2592198137, 1861912509, 2363341030, 599132428, 829952965, -2193463839],
        [-125858350, -714129735, 2009689288, 171798660, -4016685737, 4146649363, 2223774914, -985282548, 63469914, 543443164, -2584010807],
        [109839924, 602771484, -1476771055, 2592198137, 4146649363, -5412772483, -3144475131, -815738611, -158008404, 215102443, 3546617967],
        [-1030422934, -363166402, -742992896, 1861912509, 2223774914, -3144475131, -4053591291, -244549994, 777096237, 574781688, 2955191167],
        [-823375196, 594653298, 1772469404, 2363341030, -985282548, -815738611, -244549994, -4865135785, -145885397, 3181747649, 420919312],
        [594520842, 144405605, 5480487, 599132428, 63469914, -158008404, 777096237, -145885397, -397427532, -342711806, -215936654],
        [1485448600, -734887617, -1033417544, 829952965, 543443164, 215102443, 574781688, 3181747649, -342711806, -2976873798, -198366414],
        [268251473, -20378586, 886268046, -2193463839, -2584010807, 3546617967, 2955191167, 420919312, -215936654, -198366414, -2700101307],
    ]),
}


def classify(A, S):
    """Decide the face with vertex set S (increasing tuple) in exact integer arithmetic.

    'curved'   the form x^T A x is not strictly negative on {u : supp u in S, sum u = 0}
    'outside'  it is, but the stationary point of the face is not interior to the face
    'invaded'  it is interior, but some pure strategy outside S earns more
    'tie'      no outside strategy earns more, but one earns exactly the same (undecided here)
    'ess'      every outside strategy earns strictly less
    """
    n, b, I = len(A), S[-1], S[:-1]
    k = len(I)
    # x = e_b + sum_i u_i (e_i - e_b): stationarity is H u = c with H = -(A restricted to the tangent space)
    M = [[A[i][b] + A[b][j] - A[i][j] - A[b][b] for j in I] + [A[i][b] - A[b][b]] for i in I]
    det = 1
    for c in range(k):  # Bareiss elimination without pivoting: the pivots are the leading principal minors of H
        piv = M[c][c]
        if piv <= 0:
            return "curved"
        for i in range(c + 1, k):
            f = M[i][c]
            for j in range(c + 1, k + 1):
                q, r = divmod(M[i][j] * piv - f * M[c][j], det)
                assert r == 0
                M[i][j] = q
        det = piv
    u = [0] * k  # u = det * (true solution), integral by Cramer's rule
    for i in range(k - 1, -1, -1):
        q, r = divmod(M[i][k] * det - sum(M[i][j] * u[j] for j in range(i + 1, k)), M[i][i])
        assert r == 0
        u[i] = q
    x = u + [det - sum(u)]
    if min(x) <= 0:
        return "outside"
    pay = [sum(row[i] * y for i, y in zip(S, x)) for row in A]
    v = pay[b]
    assert sum(x) == det > 0 and all(pay[i] == v for i in S)
    rest = max((pay[j] for j in range(n) if j not in S), default=v - 1)
    return "ess" if rest < v else "tie" if rest == v else "invaded"


def census(A):
    """Return {verdict: number of faces} over ALL nonempty supports, and the list of ESS supports.

    If S is 'curved', so is every superset of S, so its extensions are skipped and only counted.
    """
    n = len(A)
    count = dict.fromkeys(("curved", "outside", "invaded", "tie", "ess"), 0)
    found, stack = [], [(i,) for i in range(n)]
    while stack:
        S = stack.pop()
        t = classify(A, S)
        if t == "curved":
            count[t] += 1 << (n - 1 - S[-1])  # S and all its extensions by larger indices
            continue
        count[t] += 1
        if t == "ess":
            found.append(S)
        stack.extend(S + (j,) for j in range(S[-1] + 1, n))
    assert sum(count.values()) == (1 << n) - 1
    return count, found


def selftest():
    """The checker must reproduce small cases that are known by hand."""
    ident = [[int(i == j) for j in range(4)] for i in range(4)]
    assert census(ident)[0]["ess"] == 4  # coordination game: the four pure strategies
    assert census([[1 - v for v in r] for r in ident])[1] == [(0, 1, 2, 3)]  # -I + J: only the centre
    moon = [[int(i // 3 != j // 3) for j in range(6)] for i in range(6)]  # K_{3,3}, clique game with 1/2 on the diagonal
    moon = [[2 * v + (i == j) for j, v in enumerate(r)] for i, r in enumerate(moon)]
    assert sorted(census(moon)[1]) == [(i, j) for i in range(3) for j in range(3, 6)]  # its 9 maximal cliques
    assert census([[0, 0], [0, 0]])[0] == {"curved": 1, "outside": 0, "invaded": 0, "tie": 2, "ess": 0}


def main():
    if not __debug__:
        sys.exit("run without -O: the checks are assertions")
    selftest()
    for n, (claimed, A) in GAMES.items():
        assert len(A) == n and all(len(r) == n and all(type(v) is int for v in r) for r in A)
        assert all(A[i][j] == A[j][i] for i in range(n) for j in range(n))
        count, found = census(A)
        assert count["tie"] == 0 and len(set(found)) == count["ess"] == claimed
        sizes = sorted({len(S) for S in found})
        print(f"n={n}: exactly {claimed} ESSs, support sizes {sizes}; all {2**n - 1} supports: {count}", flush=True)
    N = str(GAMES[11][0])
    print(json.dumps({"interval": [N, N]}))


main()
