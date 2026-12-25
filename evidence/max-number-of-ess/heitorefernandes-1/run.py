"""Exact ESS census of explicit symmetric games (https://lefttosolve.com/biology/p/max-number-of-ess).

Integers only: no floating point, no files, no network. The last line printed is
{"interval": [N, N]}, where N is the exact number of ESSs of the game of order 15 below.
"""
import json
import sys

# order n -> (number of ESSs claimed, symmetric integer payoff matrix)
GAMES = {
    15: (380, [
        [-912105, -277289, 666768, 300018, 282487, 62849, -404771, -203999, 236400, -408648, -206571, 237984, 300212, 284126, 62539],
        [-277289, -484526, -244943, 284098, 49644, -222198, -207776, 185035, 414713, -208028, 186884, 416288, 282284, 50136, -223439],
        [666768, -244943, -993354, 63262, -222878, -366592, 233435, 410929, 153253, 237072, 415607, 153416, 60886, -223692, -367979],
        [300018, 284098, 63262, -914024, -274995, 665099, 298332, 281060, 62183, -404890, -206567, 234238, -406156, -207346, 237698],
        [282487, 49644, -222878, -274995, -479460, -242794, 282076, 50224, -221253, -205250, 184646, 410751, -204059, 184591, 412531],
        [62849, -222198, -366592, 665099, -242794, -983636, 64028, -218938, -363956, 233846, 411168, 151867, 236031, 412035, 150311],
        [-404771, -207776, 233435, 298332, 282076, 64028, -908064, -271412, 666857, 297439, 283461, 65313, -403822, -207616, 235089],
        [-203999, 185035, 410929, 281060, 50224, -218938, -271412, -476562, -243342, 281483, 47988, -223014, -203321, 184158, 411315],
        [236400, 414713, 153253, 62183, -221253, -363956, 666857, -243342, -990418, 63633, -224953, -369930, 235895, 413508, 151771],
        [-408648, -208028, 237072, -404890, -205250, 233846, 297439, 281483, 63633, -914862, -276260, 668831, 300796, 285222, 63183],
        [-206571, 186884, 415607, -206567, 184646, 411168, 283461, 47988, -224953, -276260, -484461, -245753, 282728, 51723, -222423],
        [237984, 416288, 153416, 234238, 410751, 151867, 65313, -223014, -369930, 668831, -245753, -994044, 60946, -222395, -366817],
        [300212, 282284, 60886, -406156, -204059, 236031, -403822, -203321, 235895, 300796, 282728, 60946, -907732, -278141, 666769],
        [284126, 50136, -223692, -207346, 184591, 412035, -207616, 184158, 413508, 285222, 51723, -222395, -278141, -485174, -244614],
        [62539, -223439, -367979, 237698, 412531, 150311, 235089, 411315, 151771, 63183, -222423, -366817, 666769, -244614, -999019],
    ]),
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
    N = str(GAMES[15][0])
    print(json.dumps({"interval": [N, N]}))


main()
