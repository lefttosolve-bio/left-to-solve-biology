"""Exact HSPR diameters on 14 and 15 leaves."""

import json
from collections import Counter, deque
from functools import cache
from itertools import combinations, permutations, product

import numpy as np


def histories(n):
    # Internal vertex i has index n+i-1, children occupy two parent slots.
    p = [0] * (2 * n - 2)

    def visit(i):
        if i == n:
            yield bytes(p)
            return
        active = [j for j in range(n + i - 1) if not p[j]]
        for a, b in combinations(active, 2):
            p[a] = p[b] = i
            yield from visit(i + 1)
            p[a] = p[b] = 0

    yield from visit(1)


def neighbors(n, s):
    p = bytearray(s)
    for i in range(1, n - 1):
        v = n + i - 1
        for a in range(v):
            if s[a] != i:
                continue
            for b in range(v):
                if s[b] > i:
                    p[a], p[v], p[b] = s[v], s[b], i
                    yield bytes(p)
                    p[a], p[v], p[b] = s[a], s[v], s[b]


def census(n):
    trees = list(histories(n))
    index = {s: i for i, s in enumerate(trees)}
    size = len(trees)
    degree = (n - 1) * (n - 2)
    edges = np.fromiter(
        (index[t] for s in trees for t in neighbors(n, s)), dtype=np.int32
    ).reshape(size, degree)
    assert len(index) == size and (np.diff(np.sort(edges, axis=1), axis=1) > 0).all()
    # Store the suffix of internal parents and the sorted joint leaf parents.
    # Use n-r hereafter, so that contraction does not renumber retained ranks.
    labels = np.array([[n - r for r in s[:n]] for s in trees], dtype=np.uint8)
    shapes = [bytes(n - r for r in s[n:]) for s in trees]
    table = {}
    diameter = 0
    nreps = 0
    for root, s in enumerate(trees):
        if s[:n] != bytes(sorted(s[:n])):
            continue
        nreps += 1
        dist = np.full(size, -1, dtype=np.int32)
        frontier = np.array([root])
        depth = 0
        while frontier.size:
            dist[frontier] = depth
            out = edges[frontier].ravel()
            frontier = np.unique(out[dist[out] < 0])
            depth += 1
        assert dist.min() == 0
        diameter = max(diameter, depth - 1)
        if n == 7:
            pairs = (
                np.sort(labels[root] * 16 + labels, axis=1).view("S7").ravel().tolist()
            )
            for q, m, d in zip(shapes, pairs, dist.tolist()):
                old = table.setdefault((shapes[root], q, m), d)
                assert old == d
    print("Census", n, size, nreps, diameter, flush=True)
    return diameter, table


def extensions(previous, n):
    # n leaves after contraction. The new cherry has code n.
    triples = list(permutations(range(n), 3))
    result = set()
    for p, q, m in previous:
        for i, j, k in triples:
            h, a = divmod(m[i], 16)
            b, c = divmod(m[j], 16)
            d, l = divmod(m[k], 16)
            # Select one of four contractions by sorting each new cherry's
            # other parent codes. Ties may generate the same pair again.
            if a > c or d > b:
                continue
            free = [v for t, v in enumerate(m) if t != i and t != j and t != k]

            def has(x, y, z, p=p, q=q, free=free):
                return (p, q, bytes(sorted(free + [x, y, z]))) in previous

            if not has(m[i], 16 * d + c, 16 * b + l):
                continue
            if not has(16 * h + c, 16 * b + a, m[k]):
                continue
            if not has(16 * h + c, 16 * d + a, 16 * b + l):
                continue
            large = bytes(
                sorted(free + [16 * n + a, 16 * n + c, 16 * b + n, 16 * d + n])
            )
            result.add((bytes([h]) + p, bytes([l]) + q, large))
    return result


def contractions(p, q, m):
    r = len(m) - 1
    h, k = p[0], q[0]
    free = []
    left = []
    right = []
    for v in m:
        x, y = divmod(v, 16)
        if x == r:
            if y != r:
                left.append(y)
        elif y == r:
            right.append(x)
        else:
            free.append(v)

    def join(*extra):
        return bytes(sorted(free + list(extra)))

    if not left:
        yield 0, join(16 * h + k)
    elif len(left) == 1:
        a = left[0]
        b = right[0]
        yield 1, join(16 * h + a, 16 * b + k)
        yield 2, join(16 * h + k, 16 * b + a)
    else:
        choices = list(product(permutations(left), permutations(right)))
        for (a, c), (b, d) in choices:
            yield 2, join(16 * h + a, 16 * b + c, 16 * d + k)
        for j, v in enumerate(free):
            u, w = divmod(v, 16)
            rest = free[:j] + free[j + 1 :]
            for (a, c), (b, d) in choices:
                yield (
                    3,
                    bytes(
                        sorted(rest + [16 * h + a, 16 * u + c, 16 * b + w, 16 * d + k])
                    ),
                )


def upper(table):
    @cache
    def short(p, q, m, budget):
        if len(m) == 7:
            return table[p, q, m] <= budget
        if budget >= 2 * len(m) - 7:
            return True
        if budget < 0:
            return False
        return any(
            short(p[1:], q[1:], z, budget - cost) for cost, z in contractions(p, q, m)
        )

    pairs = {x for x, d in table.items() if d == 7}
    print("Seven-leaf extremal pairs", len(pairs), flush=True)
    for n in range(8, 12):
        large = extensions(pairs, n - 1)
        pairs = {(p, q, m) for p, q, m in large if not short(p, q, m, 2 * n - 8)}
        print("Upper", n, len(large), len(pairs), flush=True)
    assert not pairs
    return 14


SOURCE14 = (
    0x0003, 0x000C, 0x0030, 0x00C0, 0x0300, 0x0C00, 0x1030,
    0x0303, 0x2C00, 0x03C3, 0x03CF, 0x2FCF, 0x3FFF,
)
TARGET14 = (
    0x00C0, 0x0C00, 0x1004, 0x1014, 0x0003, 0x2100, 0x0C08,
    0x10D4, 0x0203, 0x0C28, 0x2303, 0x1CFC, 0x3FFF,
)
PATH14 = (
    (14, 0, 7), (14, 1, 6), (15, 2, 11), (15, 3, 10),
    (16, 4, 2), (16, 5, 12), (17, 1, 16), (17, 14, 4),
    (18, 9, 0), (18, 8, 1), (19, 3, 8), (19, 15, 13),
    (20, 14, 3), (20, 17, 15), (25, 22, 14), (24, 5, 22),
    (23, 18, 5), (22, 19, 18), (21, 20, 17), (21, 9, 14),
)

SOURCE15 = (
    0x0003, 0x000C, 0x0030, 0x00C0, 0x0300, 0x0C00, 0x1030,
    0x20C0, 0x0C0C, 0x1033, 0x0F0C, 0x60C0, 0x70F3, 0x7FFF,
)
TARGET15 = (
    0x0C00, 0x0300, 0x5000, 0x7000, 0x7040, 0x000C, 0x0003,
    0x0030, 0x7340, 0x734C, 0x00B0, 0x734F, 0x0CB0, 0x7FFF,
)
PATH15 = (
    (15, 0, 11), (15, 1, 10), (16, 2, 9), (16, 3, 8),
    (17, 5, 12), (17, 4, 14), (18, 7, 13), (18, 6, 17),
    (19, 3, 6), (19, 16, 18), (20, 15, 2), (20, 1, 3),
    (21, 5, 0), (21, 4, 1), (22, 7, 5), (22, 16, 4),
    (26, 19, 25), (25, 23, 7), (25, 20, 24), (24, 22, 20),
    (23, 21, 19), (23, 15, 16),
)

ORDER14 = (
    14, 7, 6, 17, 4, 23, 5, 16, 12, 2, 20, 3, 15, 11,
    10, 26, 24, 19, 13, 8, 22, 9, 25, 18, 1, 0, 21,
)

ORDERS15 = (
    (28, 17, 26, 21, 15, 24, 20, 23, 16, 19, 27, 25, 18, 22),
    (28, 17, 26, 21, 24, 27, 15, 20, 23, 16, 19, 25, 18, 22),
)


def parents(masks):
    n = len(masks) + 1
    active = {1 << j: j for j in range(n)}
    p = [None] * (2 * n - 2)
    for v, z in enumerate(masks, n):
        a, b = [x for x in active if x & z]
        assert a | b == z
        p[active.pop(a)] = p[active.pop(b)] = v
        active[z] = v
    assert active == {(1 << n) - 1: 2 * n - 2}
    assert None not in p
    return tuple(p)


def moved(p, r, x, y):
    assert x < r and y < r and p[x] == r < p[y]
    u = list(p)
    u[x], u[r], u[y] = p[r], p[y], r
    return tuple(u)


def replay(source, target, path):
    p, q = parents(source), parents(target)
    u = p
    for r, x, y in path:
        assert len(source) < r < len(u) and min(x, y) >= 0
        u = moved(u, r, x, y)
    assert u == q
    return p, q


def fourteen():
    p, q = replay(SOURCE14, TARGET14, PATH14)
    assert sorted(ORDER14) == list(range(27))
    z = {x: i for i, x in enumerate(ORDER14)}
    gap = sum((z[i] < z[p[i]]) - (z[i] < z[q[i]]) for i in range(len(p)))
    r = 14
    assert gap == 19 and z[r] == 0
    assert {x for x in range(r) if p[x] == r} == {0, 1}
    assert {x for x in range(r) if q[x] == r} == {6, 7}
    assert z[p[r]] == len(p)
    print("Fourteen-leaf score gap", gap, "blocked parent", p[r])
    assert gap + 1 == len(PATH14) == 20


def fifteen():
    p, q = replay(SOURCE15, TARGET15, PATH15)
    n, root = 15, len(p)
    positions = []
    for order in ORDERS15:
        assert sorted(order) == list(range(n, root + 1))
        positions.append({x: i for i, x in enumerate(order)})

    def bound(r, u, z):
        # Below r an unmatched pointer belongs to an active leaf. Place it
        # immediately after its target parent in this auxiliary order.
        return sum(z[q[x]] < z[u[x]] for x in range(r)) + sum(
            (z[x] < z[u[x]]) - (z[x] < z[q[x]]) for x in range(r, root)
        )

    seen = set()
    counts = Counter()
    queue = deque([(n, p, 0)])
    cap = len(PATH15) - 1
    while queue:
        r, u, cost = queue.popleft()
        if (r, u) in seen:
            continue
        assert all(u[x] == q[x] or min(u[x], q[x]) >= r for x in range(r))
        if any(bound(r, u, z) > cap - cost for z in positions):
            continue
        seen.add((r, u))
        counts[r - n + 1] += 1
        assert r < n + 2, "An affordable start at rank three requires further search."
        if all((u[x] == r) == (q[x] == r) for x in range(r)):
            queue.appendleft((r + 1, u, cost))
        if cost == cap:
            continue
        for x in range(r):
            if u[x] == r:
                for y in range(r):
                    if u[y] > r:
                        queue.append((r, moved(u, r, x, y), cost + 1))
    print("Affordable labelled states by rank", dict(counts))
    assert counts == {1: 26255, 2: 972}
    return cap + 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks.")
    fourteen()
    lo = fifteen()
    for n, expected in enumerate((0, 1, 3, 4, 6, 7), 2):
        diameter, table = census(n)
        assert diameter == expected
    hi = upper(table) + 8
    assert lo == hi == 22
    print(json.dumps({"interval": [str(lo), str(hi)]}))
