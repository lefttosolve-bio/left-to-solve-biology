"""Exact RSPR diameter on 14 labelled leaves. Python 3.12 and NumPy."""

import json
from collections import deque
from functools import cache
from itertools import permutations, product

import numpy as np

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def graph_neighbors(p):
    """All legal RSPR neighbours in reverse rank codes."""
    n = len(p) // 2
    for v in range(2, n):
        for x in range(v + 1, 2 * n):
            if p[x] == v:
                for y in range(v + 1, 2 * n):
                    if p[y] < v:
                        a = bytearray(p)
                        a[x], a[v], a[y] = p[v], p[y], v
                        yield bytes(a)
        if p[v] != v - 1:
            a = bytearray(p)
            a[v], a[v - 1] = a[v - 1], a[v]
            for i in range(v + 1, 2 * n):
                if a[i] in (v - 1, v):
                    a[i] = 2 * v - 1 - a[i]
            yield bytes(a)


def small_table():
    """Simultaneous BFS from all 61 source shapes, one bit per shape."""
    n = 7
    root = bytes([0, 0] + list(range(1, n - 1)) + list(range(1, n)) + [n - 1])
    trees = [root]
    index = {root: 0}
    graph = []
    source = []
    for j, p in enumerate(trees):
        if list(p[n:]) == sorted(p[n:]):
            source.append(j)
        row = []
        for neighbor in graph_neighbors(p):
            if neighbor not in index:
                index[neighbor] = len(trees)
                trees.append(neighbor)
            row.append(index[neighbor])
        assert len(set(row)) == len(row) == 30 + sum(p[v] != v - 1 for v in range(2, n))
        graph.append(row + [j] * (35 - len(row)))
    assert len(trees) == 56700 and len(source) == 61
    e = np.asarray(graph, dtype=np.int32)
    hit = np.zeros(len(trees), dtype=np.uint64)
    for bit, pos in enumerate(source):
        hit[pos] = 1 << bit
    layers = [hit]
    for radius in range(1, 8):
        previous = hit
        hit = np.bitwise_or.reduce(previous[e], axis=1)
        hit |= previous
        layers.append(hit)
    assert np.all(hit == (1 << len(source)) - 1)
    hard = set()
    base = {}
    for bit, pos in enumerate(source):
        p = trees[pos]
        for k, layer in enumerate(layers):
            if k == 0:
                fresh = (layer & (1 << bit)) != 0
            else:
                fresh = ((layer ^ layers[k - 1]) & (1 << bit)) != 0
            for j in np.flatnonzero(fresh):
                q = trees[j]
                code = (
                    p[2:n]
                    + q[2:n]
                    + bytes(sorted(16 * a + b for a, b in zip(p[n:], q[n:])))
                )
                original = base.setdefault(code, k)
                assert original == k
        for j in np.flatnonzero((previous & (1 << bit)) == 0):
            q = trees[j]
            key = (p[2:n], q[2:n], tuple(sorted(zip(p[n:], q[n:]))))
            hard.add(key)
    return hard, base


def lift_hard(old):
    """Keep all pairs that could attain 2n-7 after adding a new youngest merge."""
    result = set()
    for A, B, M in old:
        r = len(M)
        for i, j, k in permutations(range(r), 3):
            h, a = M[i]
            b, c = M[j]
            d, z = M[k]
            if a > c or d > b:
                continue
            R = [e for l, e in enumerate(M) if l not in (i, j, k)]

            def kept(a1, c1, b1, d1):
                return (A, B, tuple(sorted(R + [(h, a1), (b1, c1), (d1, z)]))) in old

            if kept(c, a, b, d) and kept(a, c, d, b) and kept(c, a, d, b):
                result.add(
                    (
                        A + bytes([h]),
                        B + bytes([z]),
                        tuple(sorted(R + [(r, a), (r, c), (b, r), (d, r)])),
                    )
                )
    return result


def possible_extremes():
    hard, base = small_table()
    assert len(base) == 821904
    print("size", 7, "possible extremes", len(hard), flush=True)
    for n in range(8, 11):
        hard = lift_hard(hard)
        print("size", n, "possible extremes", len(hard), flush=True)
    return hard, base


def eliminate(hard, base):
    """Produce upper bounds using cherry alignments, detours and optional swaps."""

    @cache
    def short(A, B, M, cap, swap_ok):
        n = len(M)
        if cap >= 2 * n - 7:
            return True
        if n == 7:
            code = A + B + bytes(16 * x + y for x, y in M)
            return base[code] <= cap
        if cap < 0:
            return False
        h, z = A[-1], B[-1]
        r = n - 1
        a1 = [y for x, y in M if x == r and y != r]
        b1 = [x for x, y in M if y == r and x != r]
        R = [(x, y) for x, y in M if max(x, y) < r]
        assert len(a1) == len(b1)

        def try_set(records, cost):
            return short(A[:-1], B[:-1], tuple(sorted(records)), cap - cost, swap_ok)

        if not a1:
            if try_set(R + [(h, z)], 0):
                return True
        elif len(a1) == 1:
            if try_set(R + [(h, a1[0]), (b1[0], z)], 1) or try_set(
                R + [(h, z), (b1[0], a1[0])], 2
            ):
                return True
        else:
            orders = list(
                product(sorted(set(permutations(a1))), sorted(set(permutations(b1))))
            )
            for (a, c), (b, d) in orders:
                if try_set(R + [(h, a), (b, c), (d, z)], 2):
                    return True
            for (a, c), (b, d) in orders:
                for i, (u, w) in enumerate(R):
                    if try_set(
                        R[:i] + R[i + 1 :] + [(h, a), (u, c), (b, w), (d, z)], 3
                    ):
                        return True
        if swap_ok:
            for v in range(r, 2, -1):

                def ex(i):
                    return 2 * v - 1 - i if i in (v - 1, v) else i

                def renamed(t):
                    return bytes(ex(t[ex(i) - 2]) for i in range(2, r + 1))

                if A[v - 2] != v - 1:
                    m = tuple(sorted((ex(x), y) for x, y in M))
                    if short(renamed(A), B, m, cap - 1, swap_ok - 1):
                        return True
                if B[v - 2] != v - 1:
                    m = tuple(sorted((x, ex(y)) for x, y in M))
                    if short(A, renamed(B), m, cap - 1, swap_ok - 1):
                        return True
        return False

    rest = set()
    for i, (A, B, M) in enumerate(sorted(hard)):
        if not short(A, B, M, 12, 1):
            rest.add((A, B, M))
        if i % 64 == 63:
            short.cache_clear()
    short.cache_clear()
    print("after one optional swap", len(rest), flush=True)
    return {key for key in sorted(rest) if not short(*key, 12, 2)}


N = 14
SHAPES = ("1134423595b6", "1223567885bc")
RECORDS = "276d767d84849aa1a3bac9c9dbdc"
UPPER = (
    (13, 15, 26),
    (13, 17, 27),
    (12, 13, 24),
    (12, 15, 25),
    (11, 13, 12),
    (11, 17, 23),
    (10, 11, 21),
    (10, 20, 22),
    (9, 15, 10),
    (9, 17, 20),
    (8, 11, 18),
    (8, 15, 19),
    (7, 11, 16),
    (7, 14, 17),
    (6, 11, 13),
    (6, 14, 15),
    (5, 14, 9),
    (4, 8, 5),
    (3, 7, 8),
    (3, 14, 4),
)


def parents(shape, leaves):
    p = bytes([0, 0] + [int(c, 16) for c in shape + leaves])
    assert len(p) == 2 * N
    assert all(1 <= p[x] < min(N, x) for x in range(2, 2 * N))
    assert all(p.count(v) == 2 for v in range(1, N))
    return p


Q = parents(SHAPES[0], RECORDS[::2])
P = parents(SHAPES[1], RECORDS[1::2])


def upper_path():
    p = bytearray(P)
    for v, x, y in UPPER:
        assert 1 < v < N and v < x < 2 * N and v < y < 2 * N
        assert p[x] == v > p[y]
        p[x], p[v], p[y] = p[v], p[y], v
    assert p == Q


def rankings():
    # BFS of permutations of the original internal vertex labels.
    # Order is from root to youngest. Neighbouring incomparable vertices may swap.
    first = tuple(range(1, N))
    dist = {first: 0}
    todo = deque([first])
    while todo:
        o = todo.popleft()
        new = {x: i for i, x in enumerate(o, 1)}
        p = bytes(
            [0, 0] + [new[P[x]] for x in o[1:]] + [new[P[x]] for x in range(N, 2 * N)]
        )
        yield p, dist[o]
        for i in range(1, len(o) - 1):
            if P[o[i + 1]] != o[i]:
                a = o[:i] + (o[i + 1], o[i]) + o[i + 2 :]
                if a not in dist:
                    dist[a] = dist[o] + 1
                    todo.append(a)


def create_orders(starts):
    # One order per ranking, by subset optimization. Order quality affects speed only.
    m = N - 2
    size = 1 << m
    k = len(starts)
    matrix = np.zeros((m, m, k), dtype=np.int8)
    for j, (p, _) in enumerate(starts):
        for i in range(2, N):
            if p[i] > 1:
                matrix[i - 2, p[i] - 2, j] += 1
            if Q[i] > 1:
                matrix[i - 2, Q[i] - 2, j] -= 1
        for i in range(N, 2 * N):
            if p[i] > 1 and Q[i] > 1 and p[i] != Q[i]:
                matrix[Q[i] - 2, p[i] - 2, j] += 1
    row = np.zeros((size, m, k), dtype=np.int8)
    for bit in range(m):
        step = 1 << bit
        row[step : 2 * step] = row[:step] + matrix[:, bit, :]
    dp = np.zeros((size, k), dtype=np.int8)
    pick = np.zeros((size, k), dtype=np.int8)
    for s in range(1, size):
        ids = np.array([j for j in range(m) if s & (1 << j)])
        values = row[s, ids] + dp[s ^ (1 << ids)]
        dp[s] = values.max(axis=0)
        pick[s] = ids[values.argmax(axis=0)]
    result = []
    for j in range(k):
        s = size - 1
        o = [1]
        while s:
            b = int(pick[s, j])
            o.append(b + 2)
            s ^= 1 << b
        assert sorted(o) == list(range(1, N))
        result.append(tuple(o))
    active = set()
    for j, ((p, d), o) in enumerate(zip(starts, result)):
        if d + basic_gap(p, o) > 19:
            continue
        pending = [(size - 1, (1,))]
        count = 0
        while pending and count < 32:
            mask, base = pending.pop()
            if not mask:
                active.add(base)
                count += 1
                continue
            for b in range(m):
                if (
                    mask & (1 << b)
                    and dp[mask, j] == row[mask, b, j] + dp[mask ^ (1 << b), j]
                ):
                    pending.append((mask ^ (1 << b), base + (b + 2,)))
    return result, sorted(active)


def basic_gap(p, o):
    z = {x: i for i, x in enumerate(o)}
    return sum((z[x] < z[p[x]]) - (z[x] < z[Q[x]]) for x in range(2, N)) + sum(
        z[Q[x]] < z[p[x]] for x in range(N, 2 * N)
    )


def packed_weights(orders):
    """Score fields for all auxiliary orders, with a +1 bias per internal edge."""
    # Seven bits per order, no carry across fields.
    positions = [{x: i for i, x in enumerate(o)} for o in orders]
    assert all(len(o) == N - 1 and sorted(o) == list(range(1, N)) for o in orders)

    def pack(fn):
        return sum(fn(z) << (7 * i) for i, z in enumerate(positions))

    unit = pack(lambda z: 1)
    before = [[0] * N for _ in range(N)]
    for a in range(1, N):
        for b in range(1, N):
            before[a][b] = pack(lambda z: z[a] < z[b])
    edge = [[0] * N for _ in range(N)]
    pair = [0] * 256
    for x in range(2, N):
        for h in range(1, x):
            edge[x][h] = unit + before[x][h] - before[x][Q[x]]
    for u in range(1, N):
        for t in range(1, N):
            pair[16 * u + t] = before[t][u]
    return unit, edge, pair


def prove_pair():
    upper_path()
    assert len(UPPER) == 20
    starts = list(rankings())
    assert len(starts) == 1232 and sum(d <= 19 for p, d in starts) == 1166
    print("rankings", len(starts), "at most 19 swaps", sum(d <= 19 for p, d in starts))
    best, orders = create_orders(starts)
    unit, edge, pair = packed_weights(orders)
    print("orders retained for the search", len(orders), flush=True)
    limit = 19
    assert orders
    start = [set() for _ in range(limit + 1)]
    for (p, cost), o in zip(starts, best):
        if cost + basic_gap(p, o) > limit:
            continue
        r = bytes(sorted(16 * p[i] + Q[i] for i in range(N, 2 * N)))
        # Compare every initial packed field against a scalar evaluation.
        encoded = sum(edge[x][p[x]] for x in range(2, N)) + sum(pair[t] for t in r)
        for j, order in enumerate(orders):
            assert ((encoded >> (7 * j)) & 127) == basic_gap(p, order) + N - 2
        start[cost].add((p[2:N], r))
    print("rankings not excluded immediately", sum(map(len, start)), flush=True)
    assert sum(map(len, start)) == 35
    for v in range(N - 1, 1, -1):
        # States reached at a larger budget dominate the same state reached later.
        following = [set() for _ in range(limit + 1)]
        seen = set()
        visits = advance = 0
        top = unit << 6
        # Adding 63 - remaining - bias sets the 64 bit iff a score exceeds the cap.
        for cost in range(limit + 1):
            remaining = limit - cost
            threshold = unit * (63 - remaining - v + 1)
            next_threshold = threshold + unit
            bucket = start[cost]
            for state in bucket:
                if state in seen:
                    continue
                seen.add(state)
                h, R = state
                assert len(h) == v - 1 and len(R) == v + 1
                score = sum(edge[x][a] for x, a in enumerate(h, 2)) + sum(
                    pair[t] for t in R
                )
                if (score + threshold) & top:
                    continue
                visits += 1
                if R[-2] == 17 * v:
                    assert R[-1] == 17 * v
                    nxt = bytes(sorted(R[:-2] + bytes([16 * h[-1] + Q[v]])))
                    following[cost].add((h[:-1], nxt))
                    advance += 1
                if not remaining:
                    continue
                assert R[-2] // 16 == R[-1] // 16 == v and len(R) == v + 1
                for i in (-1, -2):
                    if i == -2 and R[-1] == R[-2]:
                        continue
                    old = R[i]
                    new = 16 * h[-1] + old % 16
                    # Remove the old edges of the promoted child and pivot.
                    base = (
                        score + next_threshold - pair[old] + pair[new] - edge[v][h[-1]]
                    )
                    for j in range(v - 1):
                        y = R[j]
                        if j and R[j - 1] == y:
                            continue
                        a = y // 16
                        graft = 16 * v + y % 16
                        if (base + edge[v][a] + pair[graft] - pair[y]) & top:
                            continue
                        z = bytearray(R)
                        z[i], z[j] = new, graft
                        t = h[:-1] + bytes([a]), bytes(sorted(z))
                        if t not in seen:
                            start[cost + 1].add(t)
            bucket.clear()
        print(
            "code",
            v,
            "visited",
            visits,
            "advances",
            advance,
            "next",
            sum(map(len, following)),
            flush=True,
        )
        if not any(following):
            return
        start = following
    raise AssertionError("affordable completion found")


def diameter_upper():
    extreme, table = possible_extremes()
    assert len(extreme) == 1656
    remaining = eliminate(extreme, table)
    print("ten-leaf exceptions after two optional swaps", len(remaining), flush=True)
    assert not remaining
    # Every additional leaf increases the diameter by at most two.
    return 12 + 2 * (N - 10)


# Caterpillar endpoints
BASE = 7


def cat(n):
    # Vertices 1,...,n-1 have ranks n-1,...,1. Leaves n,...,2n-1 have rank zero.
    return bytes([0, 0] + list(range(1, n-1)) + list(range(1, n)) + [n-1])


def neighbors(p):
    n = len(p) // 2
    for r in range(2, n):
        for x in range(r+1, 2*n):
            if p[x] != r:
                continue
            for y in range(r+1, 2*n):
                if p[y] < r:
                    m = bytearray(p)
                    m[x], m[r], m[y] = p[r], p[y], r
                    yield bytes(m)


def bfs(n):
    s = cat(n)
    q = deque([s])
    dist = {s: 0}
    while q:
        p = q.popleft()
        adj = list(neighbors(p))
        assert len(adj) == len(set(adj)) == (n-1)*(n-2)
        for t in adj:
            if t not in dist:
                dist[t] = dist[p]+1
                q.append(t)
    size = 1
    for i in range(2, n+1):
        size *= i*(i-1)//2
    assert len(dist) == size
    return dist


def table(d):
    # Joint records (source parent, target parent). Source internal shape is fixed.
    s = cat(BASE)
    result = {}
    for p, value in d.items():
        key = (p[2:BASE], tuple(sorted(zip(s[BASE:], p[BASE:]))))
        previous = result.setdefault(key, value)
        assert previous == value
    return result


def extend(old):
    # A pair is retained at level n only if it might still need B(n)=2n-8 moves.
    # The value 1 means B(n)+1 has not been excluded, 0 means at most B(n).
    possible = {}
    for (shape, records), high in old.items():
        n = len(records)
        h = n-1
        r = n
        for i, (x, a) in enumerate(records):
            if x != h:
                continue
            for j, (b, c) in enumerate(records):
                if i == j:
                    continue
                def except_ij():
                    return [v for m,v in enumerate(records) if m != i and m != j]
                if high:
                    # Inverse of a one-move alignment with a shared leaf.
                    e = except_ij() + [(r,a), (b,r), (r,r)]
                    key = shape + bytes([c]), tuple(sorted(e))
                    possible[key] = 0
                if a > c:
                    continue
                for k, (d, z) in enumerate(records):
                    if k in (i,j) or d > b:
                        continue
                    # Disjoint cherries. Every two-move alignment is necessary.
                    rest = [v for m,v in enumerate(records) if m not in (i,j,k)]
                    flags = []
                    for (a1,c1), (b1,d1) in product(((a,c),(c,a)), ((b,d),(d,b))):
                        contracted = rest + [(h,a1),(b1,c1),(d1,z)]
                        flag = old.get((shape,tuple(sorted(contracted))))
                        if flag is None:
                            break
                        flags.append(flag)
                    else:
                        e = rest + [(r,a),(r,c),(b,r),(d,r)]
                        key = shape + bytes([z]), tuple(sorted(e))
                        previous = possible.setdefault(key, min(flags))
                        assert previous == min(flags)
    return possible


def filter_paths(possible, base):
    # Upper bounds only. A failed search leaves the input in the superset.
    @cache
    def short(shape, records, cap):
        n = len(records)
        if cap >= 2*n-7:
            return True
        if n == BASE:
            return base[shape, records] <= cap
        r, h, z = n-1, n-2, shape[-1]
        A = [y for x,y in records if x == r and y != r]
        B = [x for x,y in records if y == r and x != r]
        R = [(x,y) for x,y in records if x != r and y != r]
        assert len(A) == len(B)
        def route(items, paid):
            return short(shape[:-1], tuple(sorted(items)), cap-paid)
        if not A:
            return route(R+[(h,z)], 0)
        if len(A) == 1:
            return (route(R+[(h,A[0]),(B[0],z)], 1)
                    or route(R+[(h,z),(B[0],A[0])], 2))
        options = tuple(product(sorted(set(permutations(A))), sorted(set(permutations(B)))))
        for (a,c),(b,d) in options:
            if route(R+[(h,a),(b,c),(d,z)], 2):
                return True
        if cap >= 2*n-11:
            for (a,c),(b,d) in options:
                for i,(u,w) in enumerate(R):
                    if route(R[:i]+R[i+1:]+[(h,a),(u,c),(b,w),(d,z)], 3):
                        return True
        return False
    kept = {}
    for key, flag in sorted(possible.items()):
        n = len(key[1])
        if not short(*key, 2*n-9):
            kept[key] = int(flag and not short(*key, 2*n-8))
    short.cache_clear()
    return kept


def witness(n):
    # Explicit order and pair from the ordered internal-tree construction
    # of lucasfreund2-cmd (LTS desk #4346); all scores are checked directly.
    m,w = (3,2) if n == 8 else (4,2) if n <= 12 else (4,3)
    heights = {2:1, 3:3}
    ht, parent = [], []
    def add(h, p):
        i = len(ht)
        ht.append(h)
        parent.append(p)
        return i
    def branch(h, j, p):
        if not h or not j:
            return None
        x=add(h,p)
        branch(h-1,j-1,x)
        branch(h-1,j,x)
        return x
    detached = {j:branch(heights[j],j-1,None) for j in range(2,w+1)}
    last, j = None, w
    for h in range(m,0,-1):
        last = add(h,last)
        if j>=2 and h==heights[j]:
            parent[detached[j]]=last
            j-=1
        else:
            branch(h-1,j-1,last)
    keep = list(range(len(ht)))
    while len(keep)>n-1:
        leaf = next(i for i in reversed(keep) if all(parent[x]!=i for x in keep))
        keep.remove(leaf)
    assert len(keep)==n-1
    rank_order = sorted(keep, key=lambda i:(-ht[i],-i))
    idx = {x:i+1 for i,x in enumerate(rank_order)}
    order = [idx[i] for i in keep]
    T = [0,0] + [idx[parent[i]] for i in rank_order[1:]]
    src = cat(n)
    source = sorted(range(n,2*n), key=lambda x:-order.index(src[x]))
    slots = [v for v in reversed(order) for _ in range(2-T.count(v))]
    assert len(slots)==n
    def score(tree,z):
        return sum(z.index(i)<z.index(tree[i]) for i in range(2,2*n))
    z = []
    for v in order:
        z.extend(i for i in source if src[i]==v)
        z.append(v)
    assert sorted(z)==list(range(1,2*n))
    for offset in range(n):
        t = T+[0]*n
        for i,x in enumerate(source):
            t[x]=slots[(i+offset)%n]
        assert all(1<=t[i]<min(i,n) for i in range(2,2*n))
        assert all(t.count(v)==2 for v in range(1,n))
        gap=score(src,z)-score(t,z)
        if gap==2*n-2-m-w:
            return t[2:], z, gap
    raise AssertionError('no attaining witness')


def check_caterpillars():
    ecc={}
    for n in range(2,BASE+1):
        d=bfs(n)
        ecc[n]=max(d.values())
        print(n,len(d),ecc[n])
    assert ecc[7]==7
    base=table(d)
    current={key:cost-6 for key,cost in base.items() if cost>=6}
    print('n, proposed, retained, high')
    print(BASE,len(base),len(current),sum(current.values()))
    for n in range(BASE+1,14):
        proposed=extend(current)
        current=filter_paths(proposed,base)
        print(n,len(proposed),len(current),sum(current.values()),flush=True)
        if n==9:
            assert not any(current.values())
    assert not current
    for n in range(8,20):
        bound=2*n-(7 if n<9 else 8 if n<13 else 9)
        t,z,gap=witness(n)
        assert gap==bound
        ecc[n]=gap
        print(f'n={n} lower={gap} target={t} order={z}')
    print('eccentricities, HSPR and RSPR:',ecc)
    assert ecc[19] == 29


def small_census():
    import math
    moves = {"H": neighbors, "R": graph_neighbors}
    for n in range(2,8):
        for metric, adjacent in moves.items():
            first = bytes([0,0] + list(range(1,n-1)) + list(range(1,n)) + [n-1])
            all_trees = [first]
            index = {first:0}
            graph = []
            bits = []
            sources = 0
            for tree in all_trees:
                edges = []
                for q in adjacent(tree):
                    if q not in index:
                        index[q] = len(all_trees)
                        all_trees.append(q)
                    edges.append(index[q])
                graph.append(edges)
                if list(tree[n:]) == sorted(tree[n:]):
                    bits.append(1 << sources)
                    sources += 1
                else:
                    bits.append(0)
            assert len(graph) == math.factorial(n)*math.factorial(n-1) // (2**(n-1))
            diameter = 0
            while min(bits) != (1 << sources)-1:
                out = bits.copy()
                for v, arcs in enumerate(graph):
                    for w in arcs:
                        out[v] |= bits[w]
                assert out != bits
                bits = out
                diameter += 1
            print(f"metric={metric} n={n} labelled={len(graph)} shapes={sources} diameter={diameter}")
            expected = (0,1,3,4,6,7) if metric == 'H' else (0,1,2,4,5,7)
            assert diameter == expected[n-2]


# Twenty-leaf pair
# Each order gives the positions of identifiers 1 through 19 in base 20.
# Header triples record the swap cost, proposed score and number of orders.
CERTIFICATE = """
1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 5 1 2 3 4 6 7 8 9 10 11 12 13 14 15 16 17 18 18 19 19
1 1 2 2 3 3 4 4 5 5 6 6 7 8 8 9 10 12 16 19 15 18 14 15 17 18 11 19 13 14 7 16 17 9 10 11 12 13
0 31 1
192ea53hfcb764jigd8
1 28 64
132d764heba985jigcf
132d864heba975jigcf
132d964heba875jigcf
132ba64hedc875jig9f
132da64hecb875jig9f
142d763hfba985jigce
142d863hfba975jigce
142d963hfba875jigce
142ca63hedb875jig9f
142ea63hfcb875jig9d
152e763hfba984jigdc
152e863hfba974jigdc
152e963hfba874jigdc
152ca63hfdb874jig9e
162d753heba984jigcf
162d853heba974jigcf
162d953hfba874jigce
162ba53hfdc874jig9e
162da53hfcb874jig9e
1d2e653hfa9874jigcb
172e853hfba964jigdc
172e953hfba864jigdc
172ca53hfdb864jig9e
1d2e753hfa9864jigbc
182e953hfba764jigcd
182ca53hedb764jig9f
182ea53hfcb764jig9d
1c2ed53hf98764jigab
192ba53hfdc764jig8e
192da53hfcb764jig8e
1a2db53hfec764jig89
192db53hfec764jiga8
143e875ifcba962jhdg
143e975ifcba862jhdg
143ea75ifcb9862jhdg
143cb75ifed9862jhag
143eb75ifdc9862jhag
153e874igcba962jhdf
153e974igcba862jhdf
153ea74igcb9862jhdf
153db74ifec9862jhag
153fb74igdc9862jhae
163f874igcba952jhed
163f974igcba852jhed
163fa74igcb9852jhed
163db74igec9852jhaf
173e864ifcba952jhdg
173e964ifcba852jhdg
173ea64igcb9852jhdf
173cb64iged9852jhaf
173eb64igdc9852jhaf
1e3f764igba9852jhdc
183f964igcba752jhed
183fa64igcb9752jhed
183db64igec9752jhaf
1e3f864igba9752jhcd
193fa64igcb8752jhde
193db64ifec8752jhag
193fb64igdc8752jhae
1d3fe64iga98752jhbc
1a3cb64iged8752jh9f
1a3eb64igdc8752jh9f
1b3ec64igfd8752jh9a
1a3ec64igfd8752jhb9
2 27 64
132e764hfba985jigdc
132e864hfba975jigdc
132e964hfba875jigdc
132fa64hgcb875ji9ed
142e763hfba985jigdc
142e863hfba975jigdc
142e963hfba875jigdc
142fa63hgcb875ji9ed
152e763hfba984jigdc
152e863hfba974jigdc
152e963hfba874jigdc
152fa63hgcb874ji9ed
162e753hfba984jigdc
162e853hfba974jigdc
162e953hfba874jigdc
162fa53hgcb874ji9ed
1d2e653hfa9874jigcb
172e853hfba964jigdc
172e953hfba864jigdc
172fa53hgcb864ji9ed
1c2e753hfa9864jigdb
1d2e753hfa9864jigcb
182e953hfba764jigdc
182fa53hgcb764ji9ed
1c2e853hfa9764jigdb
1d2e853hfa9764jigcb
192fa53hgcb764ji8ed
1d2f953hgba764ji8ec
1e2f953hgba764ji8dc
1a2fb53hgdc764ji8e9
192ea53hfcb764jigd8
192fb53hgdc764jiae8
143f875igcba962jhed
143f975igcba862jhed
143fa75igcb9862jhed
143gb75ihdc9862jafe
153f874igcba962jhed
153f974igcba862jhed
153fa74igcb9862jhed
153gb74ihdc9862jafe
163f874igcba952jhed
163f974igcba852jhed
163fa74igcb9852jhed
163gb74ihdc9852jafe
173f864igcba952jhed
173f964igcba852jhed
173fa64igcb9852jhed
173gb64ihdc9852jafe
1e3f764igba9852jhdc
183f964igcba752jhed
183fa64igcb9752jhed
183gb64ihdc9752jafe
1d3f864igba9752jhec
1e3f864igba9752jhdc
193fa64igcb8752jhed
193gb64ihdc8752jafe
1d3f964igba8752jhec
1e3f964igba8752jhdc
1a3gb64ihdc8752j9fe
1e3ga64ihcb8752j9fd
1f3ga64ihcb8752j9ed
1b3gc64ihed8752j9fa
1a3fb64igdc8752jhe9
1a3gc64ihed8752jbf9
3 26 64
1283fb964hgdca7e5ji
12c73fda854hgebj96i
132e764hfba985jigdc
132fa64igcb875j9hed
142e963hfba875jigdc
152e763hfba984jigdc
152fa63igcb874j9hed
162e953hfba874jigdc
1d2e653hfa9874jigcb
172fa53igcb864j9hed
1d2e753hfa9864jigcb
1c2e853hfa9764jigdb
1d2f953igba764j8hec
192ea53hfcb764jigd8
1872fb953hgdca6e4ji
1a72fb853hgdc96e4ji
1d72fa853hgcb96e4ji
1j72ea853gfcb96d4ih
1f72ga853ihcb96e4jd
1jb62ec9743gfdai85h
17d82geb943ihfcja65
1fc72gda843ihebj965
1ic72fda843hgebj965
164hc852ieda973bjgf
194hc752ieda863bjgf
1b4hc752ied9863ajgf
1c4hd752ife9863ajgb
176jea842gfcb95d3ih
1a6je9742gfcb85d3ih
1d6je9742gfba85c3ih
1i6jd9742feba85c3hg
1e6jf9742hgba85d3ic
1h94ica752jedb8g63f
1ba5iec862jgfd9h743
1ea5idb862jgfc9h743
1ga5idb862jfec9h743
1ha5jdb8632fec9i74g
16c7jfda832hgebi954
1eb6jfc9732hgdai854
1hb6jec9732gfdai854
143f875igcba962jhed
143gb75jhdc9862aife
153fa74igcb9862jhed
163f974igcba852jhed
173f864igcba952jhed
173fa64igcb9852jhed
1e3f764igba9852jhdc
183gb64jhdc9752aife
193fa64igcb8752jhed
1e3f964igba8752jhdc
1e3ga64jhcb87529ifd
1a3fb64igdc8752jhe9
165id973jfeba84c2hg
195id863jfeba74c2hg
1c5id863jfea974b2hg
1h5ic863jeda974b2gf
1d5ie863jgfa974c2hb
1a83gc964ihedb7f52j
1d83gb964iheca7f52j
1j83fb964hgdca7e52i
1f83hb964jidca7g52e
13a5hdb86jifec9g742
1b94hda75jifec8g632
1e94hca75jifdb8g632
4 25 64
132e764hfba985ijgdc
132e764hfba985jigdc
132e864hfba975ijgdc
132e864hfba975jigdc
132e964hfba875ijgdc
132fa64igcb8759jhed
142e763hfba985ijgdc
142e763hfba985jigdc
142e863hfba975ijgdc
142e863hfba975jigdc
142e963hfba875jigdc
142fa63igcb8759jhed
152e763hfba984ijgdc
152e763hfba984jigdc
152e863hfba974jigdc
152e963hfba874ijgdc
152e963hfba874jigdc
152fa63igcb8749jhed
162e753hfba984ijgdc
162e853hfba974ijgdc
162e853hfba974jigdc
162e953hfba874ijgdc
162e953hfba874jigdc
1c2e653hfa9874ijgdb
1c2e653hfa9874jigdb
1d2e653hfa9874ijgcb
1d2e653hfa9874jigcb
172e853hfba964ijgdc
172e953hfba864ijgdc
172e953hfba864jigdc
172fa53igcb8649jhed
1c2e753hfa9864ijgdb
1d2e753hfa9864ijgcb
1d2e753hfa9864jigcb
182e953hfba764ijgdc
182e953hfba764jigdc
182fa53igcb7649jhed
1c2e853hfa9764jigdb
1d2e853hfa9764ijgcb
1d2e853hfa9764jigcb
192fa53igcb7648jhed
1d2f953igba7648jhec
1a2fb53igdc7648jhe9
192ea53hfcb764ijgd8
192ea53hfcb764jigd8
192fb53igdc764ajhe8
143f875igcba962jhed
143f975igcba862jhed
143fa75igcb9862jhed
153f874igcba962jhed
153f974igcba862jhed
163f874igcba952jhed
163f974igcba852jhed
163fa74igcb9852jhed
173f864igcba952jhed
173fa64igcb9852jhed
1d3f764igba9852jhec
1e3f764igba9852jhdc
183f964igcba752jhed
183fa64igcb9752jhed
1e3f864igba9752jhdc
193fa64igcb8752jhed
1d3f964igba8752jhec
1e3f964igba8752jhdc
5 24 64
132e954hfba768jigdc
132e764hfba985jigdc
132e864hfba975jigdc
132e964hfba875jigdc
142e953hfba768jigdc
142e763hfba985jigdc
142e863hfba975jigdc
142e963hfba875jigdc
152e943hfba768jigdc
162e943hfba758jigdc
172e943hfba658jigdc
182e943hfba657jigdc
1c2e843hfa9657jigdb
1d2e843hfa9657jigcb
192ea43hfcb657jigd8
182ea43hfcb659jigd7
192ea43hfcb658jigd7
152e763hfba984jigdc
152e863hfba974jigdc
152e963hfba874jigdc
162e753hfba984jigdc
162e853hfba974jigdc
162e953hfba874jigdc
1c2e653hfa9874jigdb
1d2e653hfa9874jigcb
172e853hfba964jigdc
172e953hfba864jigdc
1c2e753hfa9864jigdb
1d2e753hfa9864jigcb
182e953hfba764jigdc
1c2e853hfa9764jigdb
1d2e853hfa9764jigcb
143fa65igcb8792jhed
143f875igcba962jhed
143f975igcba862jhed
143fa75igcb9862jhed
153fa64igcb8792jhed
153f874igcba962jhed
153f974igcba862jhed
153fa74igcb9862jhed
163fa54igcb8792jhed
173fa54igcb8692jhed
183fa54igcb7692jhed
193fa54igcb7682jhed
1d3f954igba7682jhec
1e3f954igba7682jhdc
1a3fb54igdc7682jhe9
193fb54igdc76a2jhe8
1a3fb54igdc7692jhe8
163f874igcba952jhed
163f974igcba852jhed
163fa74igcb9852jhed
173f864igcba952jhed
173f964igcba852jhed
173fa64igcb9852jhed
1d3f764igba9852jhec
1e3f764igba9852jhdc
183f964igcba752jhed
183fa64igcb9752jhed
1d3f864igba9752jhec
1e3f864igba9752jhdc
193fa64igcb8752jhed
1d3f964igba8752jhec
1e3f964igba8752jhdc
6 23 54
132e964hfba785jigdc
132e864hfba975jigdc
132e964hfba875jigdc
142e963hfba785jigdc
142e863hfba975jigdc
142e963hfba875jigdc
152e963hfba784jigdc
152e863hfba974jigdc
152e963hfba874jigdc
162e953hfba784jigdc
162e853hfba974jigdc
162e953hfba874jigdc
172e953hfba684jigdc
182e953hfba674jigdc
1c2e853hfa9674jigdb
1d2e853hfa9674jigcb
192ea53hfcb674jigd8
182ea53hfcb694jigd7
192ea53hfcb684jigd7
172e853hfba964jigdc
172e953hfba864jigdc
1c2e753hfa9864jigdb
1d2e753hfa9864jigcb
182e953hfba764jigdc
1c2e853hfa9764jigdb
1d2e853hfa9764jigcb
192ea53hfcb764jigd8
143fa75igcb8962jhed
143f975igcba862jhed
143fa75igcb9862jhed
153fa74igcb8962jhed
153f974igcba862jhed
153fa74igcb9862jhed
163fa74igcb8952jhed
163f974igcba852jhed
163fa74igcb9852jhed
173fa64igcb8952jhed
173f964igcba852jhed
173fa64igcb9852jhed
183fa64igcb7952jhed
193fa64igcb7852jhed
1d3f964igba7852jhec
1e3f964igba7852jhdc
1a3fb64igdc7852jhe9
193fb64igdc7a52jhe8
1a3fb64igdc7952jhe8
183f964igcba752jhed
183fa64igcb9752jhed
1d3f864igba9752jhec
1e3f864igba9752jhdc
193fa64igcb8752jhed
1d3f964igba8752jhec
1e3f964igba8752jhdc
1a3fb64igdc8752jhe9
7 23 18
132e964hfba875jigdc
142e963hfba875jigdc
152e963hfba874jigdc
162e953hfba874jigdc
172e953hfba864jigdc
182e953hfba764jigdc
1c2e853hfa9764jigdb
1d2e853hfa9764jigcb
192ea53hfcb764jigd8
143fa75igcb9862jhed
153fa74igcb9862jhed
163fa74igcb9852jhed
173fa64igcb9852jhed
183fa64igcb9752jhed
193fa64igcb8752jhed
1d3f964igba8752jhec
1e3f964igba8752jhdc
1a3fb64igdc8752jhe9
8 23 1
132e764hfba985jigdc
9 22 1
132e764hfab985jigdc
10 22 1
132fa64h9cb875jiged
11 20 1
1243b75aedc986jihgf
12 20 1
1329847dcba65jihgfe
13 18 1
132654ba987jihgfedc
"""


def check_twenty():
    def standard_path(source, target):
        @cache
        def ordinary(p, v, budget):
            if v < 2:
                return () if p == target else None
            old = [x for x in range(v + 1, len(p)) if p[x] == v != target[x]]
            new = [x for x in range(v + 1, len(p)) if p[x] != v == target[x]]
            assert len(old) == len(new)
            if budget < len(old):
                return None
            for aa in permutations(old):
                for bb in permutations(new):
                    t = bytearray(p)
                    moves = []
                    for a, b in zip(aa, bb):
                        assert t[a] == v > t[b] and min(a, b) > v
                        t[a], t[b], t[v] = t[v], v, t[b]
                        moves.append((v, a, b))
                    route = ordinary(bytes(t), v - 1, budget - len(old))
                    if route is not None:
                        return tuple(moves) + route

        path = ordinary(source, n - 1, 2 * n - 9)
        ordinary.cache_clear()
        return path


    def rankings(p):
        seen = {p: 0}
        work = [p]
        for t in work:
            for v in range(n - 1, 2, -1):
                if t[v] == v - 1:
                    continue

                def flip(x, v=v):
                    if x == v:
                        return v - 1
                    if x == v - 1:
                        return v
                    return x

                q = bytes(flip(t[flip(i)]) for i in range(2 * n))
                if q not in seen:
                    work.append(q)
                    seen[q] = seen[t] + 1
        return seen


    def gap(t, v, z, q):
        return sum((z[x] < z[t[x]]) - (z[x] < z[q[x]]) for x in range(2, v + 1)) + sum(
            z[q[x]] < z[t[x]] for x in range(v + 1, 2 * n)
        )


    def lower(p, q, orders, budget):
        stack = [(p, n - 1, budget)]
        seen = {}
        total = 0
        while stack:
            t, v, left = stack.pop()
            if seen.get((t, v), -1) >= left:
                continue
            if any(gap(t, v, z, q) > left for z in orders):
                continue
            total += 1
            seen[t, v] = left
            assert v >= 2 and t != q
            x = [i for i in range(v + 1, 2 * n) if t[i] == v]
            assert len(x) == 2
            if all(q[a] == v for a in x):
                stack.append((t, v - 1, left))
            if not left:
                continue
            for a in x:
                for b in range(v + 1, 2 * n):
                    if t[b] < v:
                        u = bytearray(t)
                        u[a], u[b], u[v] = t[v], v, t[b]
                        stack.append((bytes(u), v, left - 1))
        return total


    rows = iter(CERTIFICATE.strip().splitlines())
    p = bytes([0, 0] + list(map(int, next(rows).split())))
    q = bytes([0, 0] + list(map(int, next(rows).split())))
    n = len(p) // 2
    for t in (p, q):
        assert len(t) == 2 * n
        assert all(1 <= t[x] < min(n, x) for x in range(2, 2 * n))
        assert all(t.count(x) == 2 for x in range(1, n))
    path = standard_path(p, q)
    print("upper", path, flush=True)
    assert path is not None and len(path) == 2 * n - 9
    print("source parents", list(p[2:]))
    print("target parents", list(q[2:]))
    starts = rankings(p)
    assert len(starts) == 14
    for t, k in starts.items():
        h, val, count = map(int, next(rows).split())
        assert k == h
        orders = []
        for i in range(count):
            z = [0] + [int(x, 20) for x in next(rows)]
            assert sorted(z) == list(range(n))
            assert gap(t, n - 1, z, q) == val
            orders.append(z)
        states = lower(t, q, orders, 2 * n - 10 - k)
        print("swaps", k, "gap", val, "accepted", states, flush=True)
    assert not any(x.strip() for x in rows)
    assert n == 20


if __name__ == "__main__":
    small_census()
    check_caterpillars()
    check_twenty()
    print("Main computation: fourteen leaves", flush=True)
    upper = diameter_upper()
    assert upper == 20
    prove_pair()
    print("source parents", list(P[2:]))
    print("target parents", list(Q[2:]))
    print("twenty-step path", UPPER)
    print(json.dumps({"interval": [str(len(UPPER)), str(upper)]}))
