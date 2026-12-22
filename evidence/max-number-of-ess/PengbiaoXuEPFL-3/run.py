"""Exact ESS counts of two explicit symmetric integer games on 54 and 57 strategies.

All labels, column indices, and strategy indices start at zero.
Run this verifier with assertions enabled.
"""
from collections import Counter, namedtuple
from functools import lru_cache
from itertools import combinations, product

if not __debug__:
    raise SystemExit(1)

Certificate = namedtuple("Certificate", "matrix support_list audit verify")
PARAMETERS = {
    54: dict(
        masks=(7, 7, 13, 13, 14, 14, 14, 21, 21, 22, 22, 25, 25, 26, 26, 26, 26, 28),
        quota=(2, 3, 3, 3, 3),
        d=(-1112, 162, 596, 598, -252),
        shifts=(0, 8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
        data=(
            (-21663, 6739, 8861, -37282, -37282, 37282),
            (-25103, -22117, -23395, 32178, 21970, -37282),
            (-27253, -17250, -16818, 37282, -37282, 3414),
            (-27253, -26517, -26085, 37282, -37282, -37282),
            (-33627, -33621, -35737, 36182, -33270, -37282),
            (-33627, -33621, -35737, 36182, -33270, -37282),
            (-33627, -33621, -35737, 36182, -33270, -37282),
            (-11137, -23371, -9373, -14330, -37282, -17338),
            (-22149, -24335, -21349, 32178, -37282, 28206),
            (-33627, -35303, -34869, 32170, -37282, 35102),
            (-33627, -35303, -34869, 34350, -35102, 37282),
            (7609, -24359, 8403, -33286, 37282, -37282),
            (-21429, -23611, -21359, 35114, -37282, 30418),
            (-33621, -35301, -34863, 36182, -37282, 37282),
            (-33621, -35301, -34863, 36182, -37282, 37282),
            (-33621, -35301, -34863, 36182, -37282, 37282),
            (-33621, -35301, -34863, 36182, -37282, 37282),
            (-34661, -37282, -36306, -34346, -37282, 37282),
        ),
        L=10**13,
        T=10**70,
    ),
    57: dict(
        masks=(7, 13, 14, 14, 19, 21, 22, 22, 25, 25, 25, 25, 26, 26, 26, 7, 13, 14, 21),
        quota=(3, 3, 3, 3, 3),
        d=(-573, -3060, -5557, 4435, 4746),
        shifts=(0, 0, 0, 0, 9, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
        data=(
            (41700, 32393, 42791, -122925, -28057, -106051),
            (-34441, -14859, -15464, -302, -13315, -122925),
            (-61008, -31032, -38216, 48112, 36423, -122925),
            (-61008, -31032, -38216, 48112, 36423, -122925),
            (-45086, -37281, -31927, -122925, -85190, -116018),
            (-47454, -32755, -29634, -122925, -122925, -122925),
            (-62871, -31963, -40079, -92098, -105649, -122925),
            (-62871, -31963, -40079, -92098, -105649, -122925),
            (-87246, -86314, -99402, 72086, -122925, 18527),
            (-87246, -86314, -99402, 72086, -122925, 18527),
            (-87246, -86314, -99402, 72086, -122925, 18527),
            (-87246, -86314, -99402, 122925, -72086, 69366),
            (-92223, -91912, -99402, 109303, -122925, 18527),
            (-92223, -91912, -99402, 109303, -122925, 18527),
            (-92223, -91912, -99402, 109303, -122925, 18527),
            (122925, -66942, -122925, -3806, -122925, -49320),
            (-44660, -31824, -26840, 16664, 25047, -122925),
            (-49320, 57021, 55681, -122925, -122925, 122925),
            (-34814, -16411, -16085, -110284, -122925, -93940),
        ),
        L=10**13,
        T=10**70,
    ),
}


def build(masks, quota, d, data, L, T, shifts):
    """Return a matrix constructor, a lazy ordered list, and an exact verifier."""
    ROWS = tuple(range(5))
    MASKS, QUOTA, D, DATA = tuple(masks), tuple(quota), tuple(d), tuple(data)
    assert all(type(i) is int for i in (*MASKS, *D, *QUOTA, L, T))
    assert all(len(line) == 6 and all(type(a) is int for a in line) for line in DATA)
    assert all(0 < m < 32 for m in MASKS)
    assert all(q >= 0 for q in QUOTA)
    assert L > 0 and T > 0
    W = len(MASKS)
    assert len(shifts) == W and all(type(s) is int for s in shifts)
    changed, = (c for c, s in enumerate(shifts) if s)
    CAP = tuple(L + 4*s for s in shifts)
    assert min(CAP) * 100 >= 99*L and max(CAP) * 100 <= 101*L
    COLS = tuple(range(W))
    MASS = sum(CAP)
    RANK = W + 4
    CELLS = tuple(tuple(i for i in ROWS if m >> i & 1) for m in MASKS)
    KEYS = tuple((i, c) for c in COLS for i in CELLS[c])
    INDEX = {p: j for j, p in enumerate(KEYS)}
    DEMAND = tuple(q * L + 4 * L // 5 - 4 * d for q, d in zip(QUOTA, D))
    PAIR = tuple(dict(zip(combinations(rows, 2), data[:3])) for rows, data in zip(CELLS, DATA))
    FIELD = tuple(dict(zip(rows, data[3:])) for rows, data in zip(CELLS, DATA))

    def weight(c, i, j):
        return 0 if i == j else L + 5 * PAIR[c][tuple(sorted((i, j)))]

    def matrix():
        """All entries of A, using the Gram expansion of the margin penalty."""
        total = sum(a*a for a in CAP) + sum(x*x for x in DEMAND)

        def entry(p, q):
            i, c = p
            j, e = q
            gram = MASS**2 * (int(i == j) + int(c == e))
            gram -= MASS * (DEMAND[i] + DEMAND[j] + CAP[c] + CAP[e])
            gram += total
            reward = -weight(c, i, j) if c == e else 0
            return MASS**2 * reward + MASS * L * (FIELD[c][i] + FIELD[e][j]) - T * gram

        A = tuple(tuple(entry(p, q) for q in KEYS) for p in KEYS)
        assert len(A) == len(INDEX) == 3*W
        assert A == tuple(zip(*A))
        return A

    def uniform_bounds():
        assert len(DATA) == W and len(QUOTA) == len(D) == 5
        assert L % 5 == sum(D) + sum(shifts) == 0 and sum(DEMAND) == MASS
        assert sum(QUOTA) == W - 4
        assert all(len(rows) == 3 for rows in CELLS)
        assert max(abs(t) for line in DATA for t in line) * 100 <= L
        assert all(99*L <= 100*weight(c, i, j) <= 101*L
                   for c in COLS for i, j in combinations(CELLS[c], 2))
        # The margin error is < 1 at any local maximum.
        assert T > 4*L*MASS**2 + 2*L**2*MASS
        assert min(DEMAND) > 1
        assert W+5 <= 24
        assert 24 + 4*(sum(map(abs, D))+sum(map(abs, shifts))) < L//5
        assert all((q+1)*(min(CAP)-1) > target+1 for q, target in zip(QUOTA, DEMAND))
        # For a tree, the negative restricted quadratic form dominates beta I.
        divisor = RANK * (RANK+1)
        beta = T // divisor - 4*L
        assert beta > 0 and 4*L*MASS + RANK*L**2 <= 105*L**2
        # The correction norm is <= 105 L^2 / beta.
        assert 5*4*L*105*L**2 < beta and L//10 > 1

    def first_order():
        """Calculate the linear tests on two-edge branches of the row tree."""
        def h(t, i, j):
            return PAIR[t][tuple(sorted((i, j)))]

        sign = {}
        for m in COLS:
            for c in CELLS[m]:
                for i in CELLS[m]:
                    if i == c:
                        continue
                    j = sum(CELLS[m])-c-i
                    for b in COLS:
                        if b == m or c not in CELLS[b] or i not in CELLS[b]:
                            continue
                        g = FIELD[b][i]-FIELD[b][c]+FIELD[m][c]-FIELD[m][i]
                        g += h(b, i, c)+4*h(m, i, j)-h(m, i, c)-4*h(m, j, c)
                        g -= 8*D[i]+12*D[j]+4*shifts[b]+12*shifts[m]
                        cases = [g]
                        if changed not in (b, m):
                            if i in CELLS[changed]:
                                cases.append(g-8*shifts[changed])
                            if j in CELLS[changed]:
                                cases.append(g-12*shifts[changed])
                        assert min(cases) > 0 or max(cases) < 0
                        sign[c, i, j, b, m] = g > 0
        return sign

    def rooted_trees():
        """Prüfer decoding, with edges directed away from the centroid."""
        for word in product(ROWS, repeat=3):
            active = set(ROWS)
            adj = [[] for _ in ROWS]
            for p, i in enumerate(word):
                j = min(active.difference(word[p:]))
                active.remove(j)
                adj[j].append(i)
                adj[i].append(j)
            i, j = sorted(active)
            adj[j].append(i)
            adj[i].append(j)
            centers = [t for t in ROWS if max(len(adj[z]) for z in adj[t]) <= 2
                       and sum(len(adj[z]) for z in adj[t]) == 4]
            assert len(centers) == 1
            c = centers[0]
            edges = []
            for i in adj[c]:
                branch = (i,) + tuple(j for j in adj[i] if j != c)
                edges.append((c, i, branch))
                if len(branch) == 2:
                    edges.append((i, branch[1], branch[1:]))
            assert len(edges) == 4
            yield tuple(edges)

    @lru_cache(maxsize=None)
    def completions(masks, q):
        """Coefficient of X^q in the product of the remaining labeled column sums."""
        if not masks:
            return int(not any(q))
        return sum(completions(masks[:-1], q[:i] + (q[i]-1,) + q[i+1:])
                   for i in ROWS if q[i] and masks[-1] >> i & 1)

    @lru_cache(maxsize=None)
    def multiplicity(split):
        remaining = tuple(MASKS[c] for c in COLS if c not in split and c != changed)
        if changed in split:
            return ((None, QUOTA, completions(remaining, QUOTA)),)
        groups = []
        for i in CELLS[changed]:
            if QUOTA[i]:
                q = QUOTA[:i] + (QUOTA[i]-1,) + QUOTA[i+1:]
                groups.append((i, q, completions(remaining, q)))
        return tuple(groups)

    @lru_cache(maxsize=None)
    def flow(edge, c, inside):
        i, j, side = edge
        b = L - len(side)*(L//5) - 4*sum(D[t] for t in side)
        if inside:
            b -= 4*shifts[changed]
        a = CAP[c]-b
        assert min(a, b) > L//10
        k = sum(CELLS[c])-i-j
        f = FIELD[c]
        step = L*(f[i]-f[j]) + weight(c, i, j)*(a-b)
        gap = L*(f[k]-f[i]) + weight(c, i, j)*b - weight(c, k, i)*a - weight(c, k, j)*b
        return i, j, k, step, gap

    signs = first_order()

    def placements(edges):
        center = edges[0][0]
        options = [tuple(c for c in COLS if i in CELLS[c] and j in CELLS[c])
                   for i, j, _ in edges]
        for split in product(*options):
            if len(set(split)) != 4:
                continue
            linear = []
            for e, (i, j, _) in enumerate(edges):
                m = split[e]
                if i == center or center not in CELLS[m]:
                    linear.append(False)
                else:
                    b = next(t for (_, v, _), t in zip(edges, split) if v == i)
                    linear.append(signs[center, i, j, b, m])
            groups = multiplicity(tuple(sorted(split)))
            for row, quota, n in groups:
                if not n:
                    continue
                # The parent endpoint lies in H exactly for internal split edges.
                locus = row if row is not None else edges[split.index(changed)][0]
                records = [flow(e, c, locus in e[2]) for e, c in zip(edges, split)]
                v = [0]*5
                for i, j, _, step, _ in records:
                    v[j] = v[i]+step
                assert 10*(max(v)-min(v)) < 9*L**2
                gaps = [v[k]-v[i]+g for i, _, k, _, g in records]
                assert all(abs(g) >= 1 for g in gaps)
                assert [g > 0 for g in gaps] == linear
                yield split, row, quota, n, sum(g > 0 for g in gaps)

    def expand(edges, split, row, quota):
        """All labeled completions, with the changed column already fixed."""
        left = tuple(c for c in COLS if c not in split and c != changed)
        fixed = tuple(INDEX[u, c] for (i, j, _), c in zip(edges, split) for u in (i, j))
        if row is not None:
            fixed += (INDEX[row, changed],)

        def visit(t, q, cells):
            if not t:
                assert not any(q)
                yield tuple(sorted(cells))
                return
            c = left[t-1]
            for i in CELLS[c]:
                if not q[i]:
                    continue
                new = q[:i] + (q[i]-1,) + q[i+1:]
                if completions(tuple(MASKS[x] for x in left[:t-1]), new):
                    yield from visit(t-1, new, cells+(INDEX[i, c],))

        yield from visit(len(left), quota, fixed)

    def support_list():
        for edges in rooted_trees():
            for split, row, quota, _, positive in placements(edges):
                if not positive:
                    yield from expand(edges, split, row, quota)

    def direct(A, I):
        """Bareiss on the negative projected Hessian, followed by scaled back substitution."""
        assert len(I) == len(set(I)) == RANK
        assert all(type(i) is int and 0 <= i < len(A) for i in I)
        last = I[-1]
        n = len(I)-1
        rows = [[A[i][last]+A[j][last]-A[i][j]-A[last][last] for j in I[:-1]]
                + [A[i][last]-A[last][last]] for i in I[:-1]]
        prev = 1
        for c in range(n):
            pivot = rows[c][c]
            assert pivot > 0
            for i in range(c+1, n):
                for j in range(c+1, n+1):
                    value = pivot*rows[i][j]-rows[i][c]*rows[c][j]
                    rows[i][j], rem = divmod(value, prev)
                    assert rem == 0
            prev = pivot
        numer = [0]*n
        for i in range(n-1, -1, -1):
            rhs = prev*rows[i][n]-sum(rows[i][j]*numer[j] for j in range(i+1, n))
            numer[i], rem = divmod(rhs, rows[i][i])
            assert rem == 0
        numer.append(prev-sum(numer))
        assert min(numer) > 0
        values = [sum(row[j]*t for j, t in zip(I, numer)) for row in A]
        assert all(values[i] == values[last] if i in I else values[i] < values[last]
                   for i in range(len(A)))
        return tuple(numer), prev

    def audit():
        uniform_bounds()
        assert (len(signs), sum(signs.values())) == {18: (524, 50), 19: (568, 61)}[W]
        A = matrix()
        states = Counter()
        supports = Counter()
        seen = set()
        for edges in rooted_trees():
            seen.add(frozenset(tuple(sorted((i, j))) for i, j, _ in edges))
            tested = False
            for split, row, quota, n, positive in placements(edges):
                states[positive] += 1
                supports[positive] += n
                if not positive and not tested:
                    direct(A, next(expand(edges, split, row, quota)))
                    tested = True
            assert tested
        assert len(seen) == 125
        return dict(states), dict(supports)


    return Certificate(matrix, support_list, audit, direct)


def main():
    expected = {
        54: ((188561, 6291, 40), (3028564896, 104443564, 597924), 1498229902868, 3002782560),
        57: ((251135, 11593, 128), (10179293108, 447419960, 4908628), 1498214491003, 10167803988),
    }
    values = {}
    for n, (patterns, counts, low, old) in expected.items():
        cert = build(**PARAMETERS[n])
        assert 3*len(PARAMETERS[n]["masks"]) == n
        states, supports = cert.audit()
        assert states == dict(enumerate(patterns))
        assert supports == dict(enumerate(counts))
        N = values[n] = supports[0]
        assert N > old
        assert N**24 > 15120**n
        assert N**57 > 10167803988**n
        assert low**n < N*10**(12*n) < (low+1)**n
    assert values[54]**57 > values[57]**54
    N = values[54]
    print('{"interval": ["%d", "%d"]}' % (N, N))


if __name__ == '__main__':
    main()
