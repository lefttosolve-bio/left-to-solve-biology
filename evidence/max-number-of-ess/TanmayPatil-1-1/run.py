"""Exact certificate for a symmetric 54-strategy game. Python 3.12, no dependencies."""

import json
from functools import cache
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("Run without -O")

# Layout and starting sign pattern from gh-solve-agent (#1278).
# Shifted margins follow PengbiaoXuEPFL (#1257). New joint fit below.
L = 10**13
T = 10**60
DELTAS = [491, 59, -363, -239, 59]
Q0 = [2, 3, 3, 3, 3]
# Mask, column shift, u, p
DATA = [
    (7, 0, [36911, 37047, 37047], [-30275, -22739, -21995]),
    (7, 0, [36911, 37047, 31441], [-30275, -28595, -27851]),
    (11, 0, [0, 323, 37047], [-29339, -22755, -21543]),
    (11, 0, [0, -405, 31349], [-29475, -27483, -28023]),
    (13, 0, [-30514, -36802, 0], [-31467, -31659, -31599]),
    (14, 0, [7059, 0, 37047], [-36363, -37047, -37047]),
    (14, 0, [6973, 0, 37047], [-35931, -36615, -37047]),
    (21, 0, [-14756, 0, -14315], [-8937, -30639, -8229]),
    (21, 0, [-37047, 22582, -36605], [35835, -30639, 37047]),
    (22, 0, [0, -6973, 0], [-35931, -36511, -35827]),
    (22, 0, [42, -6931, 0], [-35931, -36303, -35619]),
    (25, 7, [-30917, 0, -31340], [-29607, -31563, -30147]),
    (26, 0, [0, 30055, -18], [-36519, -36891, -36519]),
    (26, 0, [18, 30073, 0], [-36519, -36891, -36519]),
    (26, 0, [18, 30073, 0], [-36519, -36891, -36519]),
    (28, 0, [-37047, 0, -30073], [-37047, -35835, -36519]),
    (28, 0, [-37047, 0, -30073], [-37047, -35835, -36519]),
    (28, 0, [-6974, 30073, 0], [-37047, -35835, -36519]),
]
COUNT = 3041998489

R = range(5)
W = range(18)
MASK = tuple(d[0] for d in DATA)
SHIFT = tuple(d[1] for d in DATA)
B = tuple(L + s for s in SHIFT)
S = sum(B)
DEMAND = tuple(q * L + 4 * L // 5 + d for q, d in zip(Q0, DELTAS))
ROWS = {m: tuple(i for i in R if m & (1 << i)) for m in set(MASK)}
CELLS = [(z, i) for z in W for i in ROWS[MASK[z]]]
U, P = {}, {}
for z, (mask, _, rewards, offsets) in enumerate(DATA):
    assert len(ROWS[mask]) == len(rewards) == len(offsets) == 3
    for i, reward in zip(ROWS[mask], rewards):
        U[z, i] = reward
    for (i, j), offset in zip(combinations(ROWS[mask], 2), offsets):
        P[z, i, j] = P[z, j, i] = L + offset

COVER = {(i, j): [z for z in W if {i, j} <= set(ROWS[MASK[z]])]
         for i, j in permutations(R, 2)}


def matrix():
    """Expand the penalty square, with strategies ordered by column then row."""
    square = sum(x*x for x in DEMAND + B)

    def entry(a, b):
        z, i = a
        t, j = b
        q = -P[z, i, j] if z == t and i != j else 0
        norm = (S*S*((z == t) + (i == j)) + square
                - S*(DEMAND[i] + DEMAND[j] + B[z] + B[t]))
        return S*S*q + S*L*(U[a] + U[b]) - T*norm

    return [[entry(a, b) for b in CELLS] for a in CELLS]


def bounds():
    assert len(CELLS) == 54 and len(DATA) == 18 and sum(Q0) == 14
    assert sum(DEMAND) == S and L % 5 == 0
    assert max(map(abs, DELTAS)) + sum(map(abs, SHIFT)) < 10**5
    assert max(map(abs, U.values())) < 10**5
    assert max(abs(p - L) for p in P.values()) < 10**5
    beta = T // (22 * 23) - 3 * L
    assert 4*L*S*S + 2*L*L*S < T
    assert 100*L*L < beta and 5*3*L*100*L*L < beta


def exceptional_tests():
    """Only the missing centroid on the second edge of a long branch can tie
    at leading order. Bound its exact reduced payoff over singleton placements.
    """
    failed = set()
    margins = []
    for m in W:
        for c, i, j in permutations(ROWS[MASK[m]]):
            for b in COVER[c, i]:
                if b == m:
                    continue

                def gap(si, sj):
                    # Masses at the child ends of the two split columns.
                    y = 3*L//5 + DELTAS[i] + DELTAS[j] - SHIFT[m] - si - sj
                    w = 4*L//5 + DELTAS[j] - sj
                    v = L*(U[b, c] - U[b, i]) + P[b, c, i]*(B[b] - 2*y)
                    return (L*(U[m, c] - U[m, i]) - v
                            - P[m, c, i]*(B[m] - w) + (P[m, i, j] - P[m, c, j])*w)

                # The gap is affine. Each other shift contributes as a singleton
                # at i, at j, or neither. Relax the quota and tree constraints.
                lo = hi = g = gap(0, 0)
                for z, s in enumerate(SHIFT):
                    if not s or z in (b, m):
                        continue
                    options = [0]
                    if i in ROWS[MASK[z]]:
                        options.append(gap(s, 0) - g)
                    if j in ROWS[MASK[z]]:
                        options.append(gap(0, s) - g)
                    lo += min(options)
                    hi += max(options)
                assert hi < 0 or lo > 0
                margins.append(min(abs(lo), abs(hi)))
                if lo > 0:
                    failed.add((c, i, j, b, m))
    print("Branch tests, positive gaps, minimum absolute margin:",
          len(margins), len(failed), min(margins))
    assert len(margins) == 512
    return failed


def branches(remaining):
    """Partition the noncentral rows into ordered paths of one or two rows."""
    if not remaining:
        yield ()
        return
    a, *tail = remaining
    for rest in branches(tail):
        yield ((a,),) + rest
    for b in tail:
        for rest in branches([t for t in tail if t != b]):
            yield ((a, b),) + rest
            yield ((b, a),) + rest


@cache
def coefficient(free, quotas):
    if not free:
        return int(not any(quotas))
    total = 0
    for i in ROWS[free[-1]]:
        if quotas[i]:
            child = list(quotas)
            child[i] -= 1
            total += coefficient(free[:-1], tuple(child))
    return total


def singles(free, q):
    """Lazily expand a counted class to labelled singleton assignments."""
    if not free:
        assert not any(q)
        yield ()
        return
    z = free[-1]
    for i in ROWS[MASK[z]]:
        if q[i]:
            child = q.copy()
            child[i] -= 1
            for rest in singles(free[:-1], child):
                yield rest + ((z, i),)


def placements(c, paths):
    edges = []
    long = []
    for path in paths:
        if len(path) == 2:
            long.append((len(edges), *path))
        edges.extend(zip((c,) + path, path))
    for labels in product(*(COVER[e] for e in edges)):
        if len(set(labels)) == 4:
            tests = [(c, i, j, labels[k], labels[k+1]) for k, i, j in long]
            free = [z for z in W if z not in labels]
            split = tuple((z, i) for z, e in zip(labels, edges) for i in e)
            yield tests, free, split


def support_list():
    """Yield all passing supports in zero-based matrix indices, without duplicates."""
    failed = exceptional_tests()
    for c in R:
        for paths in branches([i for i in R if i != c]):
            for tests, free, split in placements(c, paths):
                if failed.isdisjoint(tests):
                    for rest in singles(free, Q0):
                        yield tuple(sorted(CELLS.index(x) for x in split + rest))


def direct(A, cells):
    """Check a support on the expanded matrix, without any tree assumptions."""
    I = [CELLS.index(a) for a in cells]
    assert len(I) == len(set(I)) == 22
    k = I.pop()
    # Basis columns e_i - e_k. Solve -(J' A J)t = J' A e_k by Bareiss.
    H = [[A[i][k] + A[k][j] - A[i][j] - A[k][k] for j in I]
         + [A[i][k] - A[k][k]] for i in I]
    n = len(I)
    det = 1
    for j in range(n):
        pivot = H[j][j]
        assert pivot > 0  # next leading principal minor
        for i in range(j + 1, n):
            for h in range(j + 1, n + 1):
                value = pivot*H[i][h] - H[i][j]*H[j][h]
                H[i][h], rem = divmod(value, det)
                assert rem == 0
        det = pivot
    t = [0]*n
    for i in reversed(range(n)):
        value = det*H[i][n] - sum(H[i][j]*t[j] for j in range(i+1, n))
        t[i], rem = divmod(value, H[i][i])
        assert rem == 0
    I.append(k)
    t.append(det - sum(t))
    assert min(t) > 0 and sum(t) == det
    pay = [sum(row[i]*v for i, v in zip(I, t)) for row in A]
    assert all(pay[i] == pay[k] if i in I else pay[i] < pay[k] for i in range(54))


def census():
    bounds()
    A = matrix()
    assert A == list(map(list, zip(*A)))
    failed = exceptional_tests()
    total = passed = checked = 0
    for c in R:
        subtotal = 0
        for paths in branches([i for i in R if i != c]):
            sampled = False
            for tests, free, split in placements(c, paths):
                ways = coefficient(tuple(sorted(MASK[z] for z in free)), tuple(Q0))
                total += ways
                if ways and failed.isdisjoint(tests):
                    subtotal += ways
                    if not sampled:
                        direct(A, split + next(singles(free, Q0)))
                        checked += 1
                        sampled = True
            assert sampled
        print("Centroid", c, "passing supports", subtotal)
        passed += subtotal
    print("Candidates, passed, direct checks:", total, passed, checked)
    assert checked == 125 and total == 3146862188 and passed == COUNT
    assert passed > 3035843831 and passed**24 > 15120**54
    d = 10**12
    lo, hi = d, 2*d
    while hi > lo + 1:
        mid = (lo + hi)//2
        if mid**54 < passed*d**54:
            lo = mid
        else:
            hi = mid
    assert lo**54 < passed*d**54 < hi**54
    print("Strict endpoints for the 54th root, denominator", d, ":", lo, hi)
    return passed


if __name__ == "__main__":
    value = str(census())
    print(json.dumps({"interval": [value, value]}))
