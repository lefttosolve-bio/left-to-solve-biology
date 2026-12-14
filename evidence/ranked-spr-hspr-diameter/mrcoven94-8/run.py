"""Ranked SPR. A straight-line tree grammar, a cycle packing and exact bounds.
See README.md for the induction, the path lifting and the swap proof.
"""
if not __debug__:
    raise SystemExit(1)

import argparse
import json
from functools import cache
from math import comb

H, D, L, START = 22, 28, 16, 128
DEFAULT = 512


def fibs(limit):
    f = [0, 1]
    while len(f) <= limit:
        f.append(f[-1] + f[-2])
    return f


def widths(j, b):
    if b == 2:
        return range(j - 1, j + 1)
    assert b >= 4 and b % 2 == 0
    return range(j - b, j)


# Small grammar. r leading ones, from the highest row down.
# A record gives the leaf count and the child exit states in order.
@cache
def flags(k):
    # -2 is on the final chain, -1 is its side child, 5 means ordinary.
    if k == -2:
        return -1, -2
    if k == -1:
        return 5, 5
    return min(5, 2*k), min(5, 2*k+1)


@cache
def small(h, j, r, k=5):
    assert 0 <= r <= min(j, h)
    best = {r: (1, ())}
    if h == 0:
        return best
    lower = max(0, r - 1)
    cash = j - lower
    if cash == 0:
        return best
    for b in (2, *range(4, min(14, cash) + 1, 2)):
        if k != 5 and b > 2:
            continue
        opts = {lower: (0, ())}
        for i, tag in zip(widths(j, b), flags(k) if b == 2 else [5]*b):
            nxt = {}
            for s, (n, trace) in opts.items():
                for u, (val, _) in small(h - 1, i, s, tag).items():
                    if u not in nxt or n + val > nxt[u][0]:
                        nxt[u] = n + val, trace + (u,)
            opts = nxt
        for u, record in opts.items():
            if b == 2 and u != 0 or b > 2 and u >= 7:
                continue
            v = u + (b > 2)
            if v not in best or record[0] > best[v][0]:
                best[v] = record
    return best


def mask(h, r):
    assert 0 <= r <= h
    return ((1 << r) - 1) << (h - r)


@cache
def verify_small(h, j, r, out, k=5):
    # Independently evaluate only the chosen productions, using bitsets.
    n, trace = small(h, j, r, k)[out]
    bits = mask(h, r)
    cash = j - bits.bit_count()
    assert cash >= 0
    if not trace:
        assert out == r and n == 1 and (h == 0 or k == 5)
        return 1
    top = 1 << (h - 1)
    b = len(trace)
    assert b >= 2 and b % 2 == 0
    cash -= (1 if b == 2 else b) - bool(bits & top)
    assert cash >= 0
    bits &= top - 1
    count = b - 1
    assert k == 5 or b == 2
    for u, tag in zip(trace, flags(k) if b == 2 else [5]*b):
        s = bits.bit_count()
        assert bits == mask(h - 1, s)
        start = cash + s
        count += verify_small(h - 1, start, s, u, tag) - 1
        bits = mask(h - 1, u)
        cash = start + 1 - bits.bit_count()
        assert cash >= 0
    if b > 2:
        bits |= top
    assert bits == mask(h, out) and cash + bits.bit_count() == j + 1
    assert count == n - 1
    return n


def terminal(d):
    j = H + d
    options = small(H, j, H)
    return max(options, key=lambda u: options[u][0])


def levels(m, sample=False):
    # A[h][d] uses j=h+d. An empty branch always counts as one leaf.
    low = 0 if sample else H
    limit = max(m + 1, START + 200)
    a = {low: [1] * (limit - low + 1)}
    if not sample:
        for d in range(D + 1):
            a[H][d] = verify_small(H, H + d, H, terminal(d))
    for h in range(low + 1, m + 1):
        row = []
        prev = a[h - 1]
        prefix = 0
        for d in range(len(prev) - 1):
            prefix += prev[d]
            val = prev[d] + prev[d + 1]
            if d >= 3:
                b = (d + 1) & ~1
                first = d + 1 - b
                assert first in (0, 1) and h + d - b >= h - 1
                val = max(val, prefix - first * prev[0])
            row.append(val)
        a[h] = row
    return a


def fanout(a, h, d):
    prev = a[h - 1]
    return 2 if a[h][d] == prev[d] + prev[d + 1] else (d + 1) & ~1


def counts(depth):
    multiplicity = [comb(depth, i) for i in range(depth + 1)]
    for k in (*range(10), (1 << depth) - 2, (1 << depth) - 1):
        multiplicity[k.bit_count()] -= 1
    assert min(multiplicity) >= 0 and sum(multiplicity) + 12 == 1 << depth
    return multiplicity


def leaves(a, h, parity, depth=L):
    return 12 * (h + 1) + sum(c * a[h][i + parity]
                              for i, c in enumerate(counts(depth)))


@cache
def bridge(t):
    # At the 16 positions under four binary levels, propagate the
    # bottom h bits across successive calls. End with those bits clear.
    m, e = divmod(t, 2)
    h = m - 4
    opts = {0: (0, ())}
    for i, k in enumerate((*range(5), *([5]*9), -1, -2)):
        j = h + e + i.bit_count()
        nxt = {}
        for r, (total, seq) in opts.items():
            for u, (n, _) in small(h, j, r, k).items():
                if u not in nxt or total + n > nxt[u][0]:
                    nxt[u] = total + n, seq + ((h, j, r, u, k),)
        opts = nxt
    n, seq = opts[0]
    assert sum(verify_small(*item) for item in seq) == n
    return n, seq


def induction(a, f):
    # Check the comparison at height 128, then the geometric error bounds.
    h = START
    for d in range(201):
        assert 10000 * (a[h][d] + (1 << (h + d))) >= 5291 * f[2*h + d + 1]
    d = 200
    assert (1 << (h + d)) >= f[2*h + d + 1]
    # For h >= 129 both normalized errors are <= 2 (7/8)^h.
    assert 8**2 < 5**2 + 8*5
    assert 4 * 5**5 * 8**2 <= 7**2 * 8**5
    assert 5 * 8**2 <= 8 * 7**2
    assert 40000 * 7**129 < 8**129 and 7 * 10 < 9 * 8
    # Excluded positions and total absolute error in the full binary cap.
    for e in (0, 1):
        t = 2 * (h + L) + e
        mass = sum(c * f[2*h + i + e + 1] for i, c in enumerate(counts(L)))
        assert 1000 * mass >= 999 * f[t + 1]
        assert 100000 * (1 << (h + e)) * 3**L <= f[t + 1]
    assert 5286 * 999 - 100 >= 5280 * 1000
    # Finite bridge and F_{t+1} >= (125/173) phi^t.
    for t in range(38, 2 * (H + L)):
        assert 1000 * bridge(t)[0] >= 519 * f[t + 1]
    for t in range(2 * (H + L), 2 * (START + L)):
        n = leaves(a, t // 2 - L, t % 2)
        assert 1000 * n >= 528 * f[t + 1]
    for t in (38, 39):
        # phi^t = F_t phi + F_{t-1}. Compare after isolating sqrt(5).
        x = 2 * 173 * f[t + 1] - 125 * (f[t] + 2 * f[t - 1])
        assert x > 0 and x*x >= 5 * (125 * f[t])**2
    assert 8 * 519 * 125 == 3 * 1000 * 173


def check_dag(a, m, e):
    # Traverse each reachable production just once. Propagate the most
    # conservative input mask at every call above the small grammar.
    active = {i + e for i, c in enumerate(counts(L)) if c}
    types = set()
    for h in range(m - L, H, -1):
        below = set()
        for d in active:
            b = fanout(a, h, d)
            types.add(b)
            need = 1 if b == 2 else b
            assert h + d - need >= h - 1
            # The top row is held out until all children have returned.
            j = h + d - need
            n = b - 1
            for _ in range(b):
                assert j >= h - 1
                u = j - (h - 1)
                n += a[h - 1][u] - 1
                below.add(u)
                j += 1
            assert n + 1 == a[h][d] and j + (b > 2) == h + d + 1
        active = below
    for d in active:
        if d > D:
            assert a[H][d] == 1
        else:
            assert verify_small(H, H+d, H, terminal(d)) == a[H][d]
    return types


# Optional expansion in target traversal order. An event gives the height
# and arity of a block. A zero arity denotes a single target leaf slot.
def events(a, m, e, depth=L, sample=False):
    finite = not sample and 2*m+e < 76
    if finite:
        depth = 4

    def base(h, j, r, u, k=5):
        _, trace = small(h, j, r, k)[u]
        yield h, len(trace)
        if trace:
            s = max(0, r - 1)
            tags = flags(k) if len(trace) == 2 else [5]*len(trace)
            for i, v, tag in zip(widths(j, len(trace)), trace, tags):
                yield from base(h - 1, i, s, v, tag)
                s = v

    def normal(h, d):
        if h == (0 if sample else H):
            if sample or d > D:
                yield h, 0
            else:
                yield from base(h, h + d, H, terminal(d))
            return
        b = fanout(a, h, d)
        yield h, b
        for j in widths(h + d, b):
            yield from normal(h - 1, j - h + 1)

    def cap(h, k):
        if h > m - depth:
            yield h, 2
            yield from cap(h - 1, 2*k)
            yield from cap(h - 1, 2*k + 1)
        elif finite:
            yield from base(*bridge(2*m+e)[1][k])
        elif k < 10 or k >= (1 << depth) - 2:
            while h:
                yield h, 2
                h -= 1
                yield h, 0
            yield 0, 0
        else:
            yield from normal(h, e + k.bit_count())

    yield from cap(m, 0)


def route(b, pending, take, P):
    """Local wiring. Return new side wire, target child wires, cross wires,
    and side-to-spine wires. The ordinary spine wire passes unchanged."""
    if b == 2:
        q = take(0) if pending is None else pending
        return None, [q, P], {0: q}, {}
    d = b // 2 - 1
    assert d >= 1 and b == 2*d + 2
    cross = {2*d: take(2*d) if pending is None else pending,
             2*d-1: take(2*d-1)}
    side = {}
    for i in range(0, 2*d, 2):
        side[i] = take(i)
        cross[i] = take(i)
        if i:
            cross[i-1] = side[i]
    # v1 sends P to x1. Each v sends its cross wire down the v-chain.
    # For i>1 the other child x_i receives the wire from v_{i-1}.
    kids = [cross[2*d], cross[2*d-2]]
    for i in range(2*d-1, 0, -2):
        kids.extend((cross[i], cross[i-3] if i > 1 else P))
    return side[0], kids, cross, side


def check_routes(arities):
    for b in arities | {2, 4, 6, 8, 10, 12, 14}:
        for bit in (0, 1):
            demands = []
            def take(i):
                demands.append(i)
                return len(demands)
            new, kids, cross, side = route(b, -1 if bit else None, take, 0)
            assert len(kids) == b and kids[-1] == 0
            assert len(demands) + bit == (1 if b == 2 else b)
            assert set(cross) == set(range(b-1))
            assert set(side) == set(range(0, b-2, 2))
            used = kids + ([new] if b > 2 else [])
            assert sorted(used) == list(range(-bit, 1 + len(demands)))
            for i in range(b-1):
                assert demands.count(i) == (2 if i in side else
                    (1-bit if i == b-2 else int(i == b-3)))


def expand(a, m, e, depth, sample):
    """Literal decoder for small instances. Parent maps use indices 0..N-1
    and leaf identifiers N..2N. Also emit the routing on the closed graph."""
    size = [0] * (m + 1)
    for h, b in events(a, m, e, depth, sample):
        if b:
            size[h] += b - 1
    end = size[:]
    for h in range(m-1, 0, -1):
        end[h] += end[h+1]
    N = end[1]
    expected = (bridge(2*m+e)[0] if not sample and 2*m+e < 76
                else leaves(a, m-depth, e, depth))
    assert N + 1 == expected
    w = m + e
    S, T = ([-1] * (2*N+1) for _ in range(2))
    sc, tc = ([-1] * (2*N+1) for _ in range(2))
    cross = [-1] * N
    order = []
    sides = set()
    bits = {}
    pool = {i: None for i in range(w)}
    wrap = {}
    tape = iter(events(a, m, e, depth, sample))
    label = N
    def put(c, p):
        assert c not in pool
        pool[c] = p

    def visit(h, parent, P, final=False):
        nonlocal label
        row, b = next(tape)
        assert row == h
        if not b:
            put(P, parent)
            return
        end[h] -= b - 1
        v = end[h]
        R = w + h - 1
        T[v], tc[v] = parent, P

        def take(i, c=None):
            nonlocal label
            if c is None:
                c = next(iter(pool))
            p = pool.pop(c)
            S[label], sc[label], tc[label] = v + i, c, c
            if p is None:
                wrap[c] = label
            else:
                T[label] = p
            label += 1
            return c

        if v == N-1:
            put(w, None)
            take(0, w)
        pending = bits.pop(h, None)
        if final:
            assert b == 2 and pending is None
            if v:
                sc[v] = take(0, R + 1)
                cross[v] = R
                children = [R, P]
            else:
                children = [R, take(0)]
        else:
            if b > 2:
                assert len(wrap) == w+1
            new, children, bridge, extra = route(b, pending, take, P)
            if new is not None:
                bits[h] = new
            for i in range(b-1):
                cross[v+i] = bridge[i]
                sc[v+i] = extra.get(i, R)
        if b == 2:
            tips = [v]
        else:
            for i in range(0, b-2, 2):
                sides.add(v+i)
                order.append(v+i)
                T[v+i+2] = T[v+i+1] = v+i
                tc[v+i+2] = cross[v+i]
                tc[v+i+1] = cross[v+i-2] if i else P
            tips = [v+b-2, *range(v+b-3, v, -2)]
        for i, u in enumerate(tips):
            order.append(u)
            for k in (2*i, 2*i+1):
                visit(h-1, u, children[k], final and k == 1)
        if not final:
            assert P in pool

    visit(m, -1, -1, True)
    assert next(tape, None) is None and label == 2*N+1
    assert not bits and set(wrap) == set(pool) == set(range(w+1))
    for c, x in wrap.items():
        T[x] = pool[c]
    for i in range(1, N):
        S[i] = i - 1 - (i-1 in sides)
    return S, T, sc, tc, cross, order, sides, size


def audit(data, t):
    S, T, sc, tc, cross, order, sides, size = data
    N = len(order)
    assert sorted(order) == list(range(N))
    z = [0] * (2*N+1)
    for i, x in enumerate(order):
        z[x] = 2*i
    for i in range(N, 2*N+1):
        z[i] = z[T[i]] + 1
    assert sides
    end = 0
    for length in reversed(size[1:]):
        assert end not in sides and end+1 not in sides
        end += length
        if end < N:
            assert z[end-1] < z[end]
            assert all(i not in sides for i in range(end-5, end))
    for p in (S, T):
        assert p[0] == -1
        counts_ = [0] * N
        for i in range(1, 2*N+1):
            assert 0 <= p[i] < min(i, N)
            counts_[p[i]] += 1
        assert set(counts_) == {2}
    assert sum((z[i] < z[S[i]]) - (z[i] < z[T[i]])
               for i in range(1, 2*N+1)) == 2*N-t
    # Independently check incidence balance and connectivity
    # of each color. S and T copies are numbered i and i+N.
    paths = [{} for _ in range(t)]
    def arc(c, x, y):
        assert 0 <= c < t and x not in paths[c]
        paths[c][x] = y
    for v in range(1, N):
        arc(sc[v], v, S[v])
        arc(tc[v], N+T[v], N+v)
        arc(cross[v], v, N+v)
    for v in range(N, 2*N+1):
        assert sc[v] == tc[v]
        arc(sc[v], N+T[v], S[v])
    # Join the split root copies for the two root colors.
    for path in paths:
        if 0 in path.values():
            arc_root = path.pop(N)
            path[0] = arc_root
        u = start = next(iter(path))
        while path:
            u = path.pop(u)
        assert u == start


def replay(data, t):
    """Directly replay the moves on expanded pairs, retaining every rank."""
    S, T, sc, tc, cross, order, _, _ = data
    N = len(order)
    p, color = S[:], sc[:]
    ch = [set() for _ in order]
    goal = [set() for _ in order]
    for x in range(1, len(S)):
        ch[S[x]].add(x)
        goal[T[x]].add(x)
    moves = 0
    closed = set()
    for v in range(N-1, 0, -1):
        assert p[v] == S[v]
        assert {color[x] for x in ch[v]} == {sc[v], cross[v]}
        assert {tc[x] for x in goal[v]} == {tc[v], cross[v]}
        assert sc[v] != cross[v] != tc[v]
        common = ch[v] & goal[v]
        if common:
            assert len(common) == 1
            x = next(iter(common))
            assert color[x] == tc[x] == cross[v] and cross[v] not in closed
            closed.add(cross[v])
        # Promote the spine/parent color first, request the parent color last.
        give = sorted(ch[v] - common, key=lambda x: color[x] != sc[v])
        need = sorted(goal[v] - common, key=lambda y: tc[y] == tc[v])
        for x, y in zip(give, need, strict=True):
            h, k = p[v], p[y]
            assert 0 <= h < v < min(x, y) and 0 <= k < v and p[x] == v
            ch[h].remove(v)
            ch[k].remove(y)
            ch[v].remove(x)
            ch[h].add(x)
            ch[k].add(v)
            ch[v].add(y)
            p[x], p[v], p[y] = h, k, v
            moves += 1
        assert ch[v] == goal[v]
        color[v] = tc[v]
    assert len(closed) == t - 2 and moves == 2*N - t and p == T


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--deficit', type=int, default=DEFAULT, choices=range(38, 513), metavar="38..512")
    parser.add_argument('--sample', action='store_true')
    args = parser.parse_args()
    t = args.deficit
    m, e = divmod(t, 2)
    a = levels(max(START, m))
    f = fibs(max(2*START+202, t+2))
    induction(a, f)
    types = check_dag(a, m, e) if t >= 76 else set()
    check_routes(types)
    n = leaves(a, m-L, e) if t >= 76 else bridge(t)[0]
    assert (528 if t >= 76 else 519)*f[t+1] <= 1000*n <= 1000*f[t+1]
    for test in (20, 21):
        pair = expand(a, test//2, test%2, 4, False)
        audit(pair, test)
        replay(pair, test)
    for parity in (0, 1):
        toy = expand(levels(10, True), 10, parity, 5, True)
        audit(toy, 20 + parity)
        replay(toy, 20 + parity)
        if args.sample:
            print(json.dumps(dict(deficit=20+parity, source=toy[0], target=toy[1])))
    # m-1 spine cuts and w+1 leaf cuts. Exactly two colors use the root.
    w = m + e
    lower = 2*(n-1) - ((m-1) + (w+1))
    upper = 2*(n-2) - (m+w-2)
    assert upper == lower == 2*n-2-t > 3*(n-2)//2
    print("deficit", t, "leaves", n, "closed trails away from root", t-2)
    print(json.dumps({"interval": [str(lower), str(upper)]}))


if __name__ == '__main__':
    main()
