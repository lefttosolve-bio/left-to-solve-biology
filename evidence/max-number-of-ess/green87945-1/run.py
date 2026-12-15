# SPDX-License-Identifier: Apache-2.0
"""Exact certificates for four dimension-specific ESS lower bounds."""
import json
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions for verification")

# Each template lists one three-bit row mask per ordinary column,
# followed by a mask on the extra strategies. The low bit means row 0.
SMALL = (
    ("12456", 0), ("12346", 0), ("12345", 0),
    ("11246", 1), ("11245", 1), ("11445", 1), ("11344", 1),
)
LARGE = (
    ("122456", 1), ("123446", 1), ("122447", 1), ("223445", 1),
    ("112345", 2), ("112346", 2), ("112456", 2),
    ("112446", 3), ("112344", 3), ("122445", 3),
)


def cost(m, split):
    """The payoff matrix is A = -Q. Strategy indices start at zero."""
    if m == 5:
        row, col = 64, 47
        C = [(-22, 107, 7)]
        D = [(173,)]
    else:
        assert m == 6
        row, col = 17, 76
        C = [(11, -3, -5), (-7, 9, 4)]
        D = [(99, 78), (78, 88)]
    k = 3*m
    n = k + len(C)

    def entry(i, j):
        if i < j:
            i, j = j, i
        if i < k:
            return row*(i % 3 == j % 3) + col*(i // 3 == j // 3) - (i == j)
        if j < k:
            return C[i-k][j % 3]
        return D[i-k][j-k]

    parent = list(range(n)) + list(split)
    assert all(0 <= i < n for i in split)
    Q = [[entry(i, j) + (i == j and a != b) for b, j in enumerate(parent)]
         for a, i in enumerate(parent)]
    assert Q == list(map(list, zip(*Q)))
    return Q, [[a for a, j in enumerate(parent) if j == i] for i in range(n)]


def supports(m, families):
    """Generate every labelled support, deduplicating column permutations."""
    result = set()
    for pattern, extra in (SMALL if m == 5 else LARGE):
        assert len(pattern) == m and 0 <= extra < 2**(len(families)-3*m)
        tail = [i for i in range(3*m, len(families)) if extra >> (i-3*m) & 1]
        for masks in sorted(set(permutations(map(int, pattern)))):
            grid = [3*j+r for j, mask in enumerate(masks)
                    for r in range(3) if mask >> r & 1]
            for choice in product(*(families[i] for i in grid + tail)):
                result.add(tuple(sorted(choice)))
    return result


def classify(Q, S):
    """Return False on a failed necessary condition. Certify strictness otherwise."""
    n = len(S)
    assert n > 0 and tuple(sorted(set(S))) == S and 0 <= S[0] <= S[-1] < len(Q)
    M = [[Q[i][j] for j in S] + [1] for i in S]
    prev = 1
    for k in range(n):
        pivot = M[k][k]
        if pivot <= 0:
            return False
        for i in range(k+1, n):
            for j in range(k+1, n+1):
                v = pivot*M[i][j] - M[i][k]*M[k][j]
                M[i][j], rem = divmod(v, prev)
                assert rem == 0
        prev = pivot

    # z = det(Q_SS) y for Q_SS y = 1. Cramer's rule gives integrality.
    z = [0]*n
    for i in reversed(range(n)):
        rhs = M[i][n]*prev - sum(M[i][j]*z[j] for j in range(i+1, n))
        z[i], rem = divmod(rhs, M[i][i])
        assert rem == 0
        if z[i] <= 0:
            return False
    outside = []
    for i, row in enumerate(Q):
        q = sum(row[j]*t for j, t in zip(S, z))
        if i in S:
            assert q == prev
        else:
            outside.append(q)
    if any(q < prev for q in outside):
        return False
    # A tie with no strict violation would need further analysis. Fail closed.
    assert all(q > prev for q in outside)
    return True


def exhaust(m):
    """One representative per orbit of ALL nonempty supports of a base game."""
    Q, _ = cost(m, ())
    found = set()
    for masks in combinations_with_replacement(range(8), m):
        grid = [3*j+r for j, mask in enumerate(masks) for r in range(3) if mask >> r & 1]
        for tail in product((0, 1), repeat=len(Q)-3*m):
            S = grid + [3*m+i for i, bit in enumerate(tail) if bit]
            if S and classify(Q, tuple(S)):
                found.add(("".join(map(str, masks)), sum(b << i for i, b in enumerate(tail))))
    assert found == set(SMALL if m == 5 else LARGE)
    print("columns =", m, "complete support orbit count =", len(found))


def best_split(n, base, k):
    """Optimize over all ways to add k copies, allowing repeated parents."""
    containing = Counter()
    for S in base:
        for h in range(k+1):
            containing.update(combinations(S, h))

    def total(extra):
        # Expand the product of (1 + number of copies) over each support.
        # Two copies from the same family cannot both be used.
        return sum(containing[chosen] for h in range(k+1)
                   for chosen in combinations(extra, h))

    return max(total(extra) for extra in combinations_with_replacement(range(n), k))


def verify(m, split, expected):
    Q, families = cost(m, split)
    sets = supports(m, families)
    assert len(sets) == expected
    for S in sorted(sets):
        assert classify(Q, S)
    print("n =", len(Q), "verified supports =", len(sets))
    if split:
        base = supports(m, cost(m, ())[1])
        assert len(sets) == best_split(len(Q)-len(split), base, len(split))
    return len(sets)


if __name__ == "__main__":
    exhaust(5)
    exhaust(6)
    verify(5, (), 540)
    verify(5, (0,), 804)
    verify(6, (), 2700)
    verify(6, (18, 19), 6480)
    N = verify(6, (18, 19, 2), 9360)
    print(json.dumps({"interval": [str(N), str(comb(23, 11))]}))
