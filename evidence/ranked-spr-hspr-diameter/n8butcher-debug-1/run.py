"""Exact HSPR and RSPR distances for a nine-leaf counterexample.

IDs 0,...,n-1 are leaves labelled 1,...,n. ID n-1+r is internal rank r.
A tree is a tuple of parent IDs in vertex order, omitting the root.
All comparisons and costs are integers. No input files are required.
"""
from collections import Counter, deque
from itertools import combinations
from json import dumps
from math import factorial


def horizontal(p, v):
    # The other child of v is pruned and regrafted. Promote x instead.
    for x in range(v):
        if p[x] == v:
            for y in range(v):
                if p[y] > v:
                    q = list(p)
                    q[x], q[v], q[y] = p[v], p[y], v
                    yield tuple(q)


def swap(p, v):
    w = v + 1
    assert w < len(p) and p[v] != w
    q = [w if a == v else v if a == w else a for a in p]
    q[v], q[w] = q[w], q[v]
    return tuple(q)


def neighbors(p, both=False):
    n = len(p) // 2 + 1
    for v in range(n, len(p)):
        yield from horizontal(p, v)
        if both and v + 1 < len(p) and p[v] != v + 1:
            yield swap(p, v)


def h_distance(s, t):
    # The state is (phase, full labelled tree). Use 0-1 BFS.
    n = len(s) // 2 + 1
    root = len(s)
    goal = {v: tuple(i for i, a in enumerate(t) if a == v)
            for v in range(n, root)}
    queue = deque([(0, n, s)])
    settled = set()
    while queue:
        d, v, p = queue.popleft()
        if (v, p) in settled:
            continue
        settled.add((v, p))
        if v == root:
            assert p == t
            print("HSPR phase states settled", len(settled))
            return d
        x, y = goal[v]
        if p[x] == p[y] == v:
            queue.appendleft((d, v + 1, p))
        # Even an aligned rank may still move during its phase.
        for q in horizontal(p, v):
            if (v, q) not in settled:
                queue.append((d + 1, v, q))
    raise ArithmeticError("Unreachable target")


def ball(s, radius):
    seen = frontier = {s}
    for _ in range(radius):
        frontier = {q for p in frontier for q in neighbors(p, True)} - seen
        seen = seen | frontier
    return seen


def trees(n):
    root = 2*n - 2
    p = [0] * root

    def merge(v, active):
        for x, y in combinations(active, 2):
            p[x] = p[y] = v
            if v == root:
                yield tuple(p)
            else:
                rest = tuple(z for z in active if z != x and z != y)
                yield from merge(v + 1, rest + (v,))

    yield from merge(n, tuple(range(n)))


def diameter(n):
    # One bit per source representative. Simultaneous BFS to every target.
    index = {p: i for i, p in enumerate(trees(n))}
    assert len(index) == factorial(n)*factorial(n-1) // 2**(n-1)
    graph, masks = [], []
    full = 0
    for p in index:
        adj = tuple(index[q] for q in neighbors(p))
        assert len(adj) == len(set(adj)) == (n-1)*(n-2)
        graph.append(adj)
        if p[:n] == tuple(sorted(p[:n])):
            masks.append(full + 1)
            full = 2*full + 1
        else:
            masks.append(0)
    d = 0
    while min(masks) != full:
        new = masks.copy()
        for i, row in enumerate(graph):
            bits = masks[i]
            if bits != full:
                for j in row:
                    bits |= masks[j]
                new[i] = bits
        assert new != masks
        masks = new
        d += 1
    print("n, trees, sources, HSPR diameter", n, len(index), full.bit_count(), d)
    assert d == 3*(n-2)//2


def odd_prefix_table():
    """Generate a candidate lower bound by searching parent maps."""
    NAMES = "123BBCCAAXX"
    RANKS = (1, 2, 3, 4, 5, 7)
    GOAL = (1, 1, 2, 2, 3, 3)
    START = (1, (7, 4, 4, 2, 2, 3, 3, 1, 1, 5, 5))


    def successors(v, p):
        if v < 3 and p[3:3+2*v] == GOAL[:2*v]:
            yield 0, (v + 1, p)
        # Index -1 stands for any anonymous leaf.
        promote = [i for i, h in enumerate(p) if h == v]
        if len(promote) < 2:
            promote.append(-1)
        graft = [(j, i) for i, j in enumerate(p)
                 if j > v and (i >= 3 or i + 1 < v)]
        graft += [(j, -1) for j in RANKS if j > v and p.count(j) < 2]
        graft.append((8, -1))
        for x in promote:
            for j, y in graft:
                t = list(p)
                t[v - 1] = j
                if x != -1:
                    t[x] = p[v - 1]
                if y != -1:
                    t[y] = v
                for i in (3, 5, 7, 9):
                    if t[i] > t[i + 1]:
                        t[i], t[i + 1] = t[i + 1], t[i]
                free = (y >= 9 and j == 5) or (y == -1 and j >= 7)
                yield int(not free), (v, tuple(t))


    def remaining(p):
        return sum(j > g for j, g in zip(p[3:9], GOAL))


    def slots(p):
        return ''.join(''.join(sorted(NAMES[i] for i, h in enumerate(p)
                                      if h == j)).rjust(2, '.') for j in RANKS)


    def generate():
        # Find least discounted costs with a deque. After adding the potential,
        # paths that cost more than six can never reveal a violation.
        best = {START: 0}
        todo = deque([START])
        while todo:
            state = todo.popleft()
            for weight, nxt in successors(*state):
                d = best[state] + weight
                if d < best.get(nxt, 7) and d + remaining(nxt[1]) <= 6:
                    best[nxt] = d
                    if weight:
                        todo.append(nxt)
                    else:
                        todo.appendleft(nxt)
        return sorted((v, slots(p), d + remaining(p) - 4)
                      for (v, p), d in best.items())

    return generate()


def verify_odd_prefix(rows):
    """Independently check the lower bound using child positions."""
    # Six pairs of child slots at 1, 2, 3, 4, 5 and 7, followed by an implicit
    # pool at ranks 6 and above 7. A dot is an anonymous outside leaf.
    RANKS = (1, 2, 3, 4, 5, 7)
    AVAILABLE = Counter('123AABBCCXX')
    TARGET = 'BBCCAA'
    START = (1, 'AABBCC23XX.1')


    def require(condition, *context):
        if not condition:
            raise ValueError(context)


    def canonical(s):
        return ''.join(''.join(sorted(s[i:i+2])) for i in range(0, 12, 2))


    def phi(s):
        return 6 - s[:6].count('A') - s[:2].count('B') - s[:4].count('C')


    def moves(v, s):
        # The old parent slot of v is implicit if v is in the pool.
        old = s.find(str(v))
        sites = [(i, y, RANKS[i // 2]) for i, y in enumerate(s)]
        sites += [(-1, y, 8) for y in (AVAILABLE - Counter(s))]
        sites += [(-1, '.', 8)]
        for x in (2*v-2, 2*v-1):
            for new, y, j in sites:
                if j <= v or (y.isdigit() and int(y) >= v):
                    continue
                t = list(s)
                if old >= 0:
                    t[old] = s[x]
                t[x] = y
                if new >= 0:
                    t[new] = str(v)
                free = (j, y) in {(5, 'X'), (7, '.'), (8, '.')}
                yield canonical(t), int(not free)

    table = {}
    for row in rows:
        v, s, d = row
        require(v in (1, 2, 3) and 0 <= d < 3, row)
        require(len(s) == 12 and s == canonical(s), row)
        require(not (Counter(s.replace('.', '')) - AVAILABLE), row)
        require((v, s) not in table, row)
        table[v, s] = d
    require(table.get(START) == 0, 'initial value')
    moves_checked = advances = 0
    terminals = Counter()
    for (v, s), d in table.items():
        for t, weight in moves(v, s):
            charge = weight + phi(t) - phi(s)
            require(charge >= 0 and table.get((v, t), 3) <= d + charge,
                    'move', v, s, t, d, charge)
            moves_checked += 1
        if s[:2*v] != TARGET[:2*v]:
            continue
        if v < 3:
            require(table.get((v+1, s), 3) <= d, 'phase change', v, s)
            advances += 1
        else:
            z = int('3' not in s[10:])
            early = int(s[6:10] == 'XX12')
            require(d >= 1 + z + early, 'endpoint', s, d)
            terminals[z, early, d] += 1
    print(len(table), 'rows,', moves_checked, 'move checks,', advances, 'phase changes')
    print('Endpoint counts grouped by (z, L1, value)')
    for key in sorted(terminals):
        print(key, terminals[key])
    print('PASS')


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for n in range(2, 8):
        diameter(n)

    verify_odd_prefix(odd_prefix_table())

    # Parent ranks of leaves 1..9, then parent ranks of internal ranks 1..7.
    # Leaves in order are A1,A2,B1,B2,C1,C2,X1a,X1b,Z.
    source = (1,1,2,2,3,3,5,5,7, 7,4,4,6,6,8,8)
    target = (3,3,1,1,2,2,4,4,6, 5,5,6,7,7,8,8)
    print("n = 9. Parent ranks for leaves 1..9 then ranks 1..7")
    print("S", source)
    print("T", target)
    s, t = [tuple(8+r for r in a) for a in (source, target)]
    for p in (s, t):
        assert all(i < a for i, a in enumerate(p))
        assert all(p.count(v) == 2 for v in range(9, 17))

    swaps = (1, 2, 4, 6)
    p = s
    for r in swaps:
        p = swap(p, 8+r)
    assert p == t
    a, b = ball(s, 2), ball(t, 1)
    assert a.isdisjoint(b)
    print("Swap ranks", swaps, "disjoint RSPR balls of radii 2, 1", len(a), len(b))
    r = len(swaps)
    h = h_distance(s, t)
    assert h == 11 and r == 4
    print("HSPR", h, "RSPR", r, "saving", h-r, "conjectured diameter", 3*7//2)
    print(dumps({"interval": [str(h), str(h)]}, separators=(",", ":")))


if __name__ == "__main__":
    main()
