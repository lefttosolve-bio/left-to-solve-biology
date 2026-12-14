"""Exact distances in both ranked SPR graphs. No external data.
The proofs of the grammar, reranking and routing invariants are in README.md.
"""
if not __debug__:
    raise SystemExit(1)

import argparse
import json
from collections import Counter
from functools import cache, lru_cache
from math import comb

H, D, L, START = 28, 40, 20, 128
BIG = 2*(H+L)
DEFAULT = 1915


def fibs(limit):
    f = [0, 1]
    while len(f) <= limit:
        f.append(f[-1]+f[-2])
    return f


def widths(j, b):
    assert b >= 2 and b % 2 == 0
    return range(j-1, j+1) if b == 2 else range(j-b, j)


# Tables map an exit state to (leaf count, child exit states).
@lru_cache(12000)
def steps(h, i, r, b):
    if b == 1:
        return {v: (n, (v,)) for v, (n, _) in small(h, i, r).items() if v <= 6}
    out = {}
    for s, (n, _) in small(h, i, r).items():
        for u, (val, trace) in steps(h, i+1, s, b-1).items():
            if u not in out or n+val > out[u][0]:
                out[u] = n+val, (s,)+trace
    return out


@cache
def small(h, j, r):
    assert 0 <= r <= min(h, j)
    best = {r: (1, ())}
    if not h:
        return best
    lower = max(r-1, 0)
    cash = j-lower
    if not cash:
        return best
    for b in (2, *range(4, min(18, cash)+1, 2)):
        for u, (v, tr) in steps(h-1, widths(j, b).start, lower, b).items():
            if b == 2 and u:
                continue
            key = u+(b > 2)
            if key not in best or v > best[key][0]:
                best[key] = v, tr
    return best


def mask(h, r):
    assert 0 <= r <= h
    return ((1 << r)-1) << (h-r)


@cache
def verify_small(h, j, r, out):
    n, trace = small(h, j, r)[out]
    bits = mask(h, r)
    cash = j-bits.bit_count()
    assert cash >= 0
    if not trace:
        assert r == out and n == 1
        return n
    b = len(trace)
    top = 1 << (h-1)
    cash -= (1 if b == 2 else b)-bool(bits & top)
    assert cash >= 0
    bits &= top-1
    count = b-1
    for i, u in zip(widths(j, b), trace, strict=True):
        s = bits.bit_count()
        assert bits == mask(h-1, s) and i == cash+s
        count += verify_small(h-1, i, s, u)-1
        bits = mask(h-1, u)
        cash = i+1-u
        assert cash >= 0
    if b > 2:
        bits |= top
    assert bits == mask(h, out) and cash+out == j+1 and count+1 == n
    return n


def terminal(d):
    opts = small(H, H+d, H)
    return max(opts, key=lambda v: opts[v][0])


def levels(height):
    # Check every production by induction. Prefix sums account for all
    # children of a comb, including arities outside the small grammar.
    limit = max(START+200, height+L+1)
    a = {H: [1]*(limit-H+1)}
    for d in range(D+1):
        a[H][d] = verify_small(H, H+d, H, terminal(d))
    for h in range(H+1, height+1):
        prev = a[h-1]
        row = []
        prefix = 0
        for d in range(len(prev)-1):
            prefix += prev[d]
            v = prev[d]+prev[d+1]
            if d >= 3:
                b = (d+1) & ~1
                first = d+1-b
                assert b >= 4 and first in (0, 1)
                assert h+d-b >= h-1 and d-first+1 == b
                v = max(v, prefix-first*prev[0])
            row.append(v)
        a[h] = row
    return a


def counts(depth):
    c = [comb(depth, i) for i in range(depth+1)]
    for k in (0, 1, 2, 3, 4, (1 << depth)-2, (1 << depth)-1):
        c[k.bit_count()] -= 1
    assert min(c) >= 0 and sum(c)+7 == 1 << depth
    return c


def large(a, h, e):
    return 7*(h+1)+sum(v*a[h][e+i] for i, v in enumerate(counts(L)))


def config(t):
    if t >= BIG:
        return t//2, L
    l = min((t-1)//3, 14)
    return min((t+l-1)//2, l+35), l


# Compressed composition on a binary cap. Drop p initial and q final
# positions. A node with no remaining positions is the identity.
@cache
def segment(h, j, l, p, q, r):
    if p+q == 1 << l:
        return {r: (0, None)}
    if l == 0:
        if j < r:
            return {}
        return {v: (n, None) for v, (n, _) in small(h, j, r).items()}
    x, y = split(h, j, l, p, q)
    ans = {}
    for s, (n, _) in segment(*x, r).items():
        for u, (w, _) in segment(*y, s).items():
            if u not in ans or n+w > ans[u][0]:
                ans[u] = n+w, s
    return ans


def split(h, j, l, p, q):
    half = 1 << (l-1)
    return ((h, j, l-1, min(p, half), max(q-half, 0)),
            (h, j+1, l-1, max(p-half, 0), min(q, half)))


@cache
def certify(h, j, l, p, q, r, u):
    n, s = segment(h, j, l, p, q, r)[u]
    if p+q == 1 << l:
        assert n == 0 and u == r
    elif l == 0:
        assert p == q == 0 and n == verify_small(h, j, r, u)
    else:
        x, y = split(h, j, l, p, q)
        assert n == certify(*x, r, s)+certify(*y, s, u)
    return n


def finite(t):
    m, l = config(t)
    h = m-l
    args = h, t-m-l, l, 5, 2, 0
    opts = segment(*args)
    u = max(opts, key=lambda v: opts[v][0])
    return 7*(h+1)+certify(*args, u), (*args, u)


def binary(m, w):
    return sum(comb(m, i) for i in range(min(m, w)+1))


def caterpillar(t):
    return max((binary(m, t-m), m) for m in range((t+1)//2, t))


def scaffold(h, l):
    return 2+7*h+sum(2+(4 >> k) for k in range(1, l))


def induction(a, f):
    for t in range(2, 2*(START+L)):
        if t < 24:
            n, m = caterpillar(t)
        else:
            m, l = config(t)
            w, h = t-m, m-l
            assert l >= 4 and h >= 2 and w > l and w-1 >= h and w <= m+h
            n = finite(t)[0] if t < BIG else large(a, h, t%2)
            assert t <= scaffold(h, l) <= binary(max(m, w), min(m, w)) and n >= scaffold(h, l)
        assert 10000*n >= 5335*f[t+1]
        if t < 14:
            x = 1000*n-193*(f[t]+2*f[t-1])
            assert x > 0 and x*x >= 5*(193*f[t])**2
        if t in (14, 15):
            x = 2*5335*f[t+1]-3860*(f[t]+2*f[t-1])
            assert x > 0 and x*x >= 5*(3860*f[t])**2
        if 24 <= t < BIG:
            segment.cache_clear()
            certify.cache_clear()
    h = START
    for d in range(201):
        assert 10000*(a[h][d]+(1 << (h+d))) >= 5342*f[2*h+d+1]
    assert 1 << (h+200) >= f[2*h+201]
    assert 8**2 < 5**2+8*5
    assert 4*5**5*8**2 <= 7**2*8**5 and 5*8**2 <= 8*7**2
    assert 200000*7**129 < 8**129 and 7*10 < 9*8
    for e in (0, 1):
        t = 2*(h+L)+e
        mass = sum(c*f[2*h+i+e+1] for i, c in enumerate(counts(L)))
        assert 1000*mass >= 999*f[t+1]
        assert 100000*(1 << (h+e))*3**L <= f[t+1]
    assert 5341*999-100 >= 5335*1000


# Ordinary nodes are tuples (h, j, r, u) for a small production,
# or (h, j) for a large one. Cap nodes are (h, j, l, p, q[, r, u]).
# The cap weight excludes its fixed binary levels and seven chains.
def weight(a, x):
    h, j, *tail = x
    if len(x) == 2:
        return a[h][j-h]-1
    if len(x) == 4:
        return verify_small(*x)-1
    l, p, q, *states = tail
    if p+q == 1 << l:
        return 0
    # In addition to interior roots count the removable cap nodes:
    # these are the aligned binary intervals wholly inside the interior.
    extra = sum(((1 << l)-q)//(1 << k) - ((p+(1 << k)-1) >> k)
                for k in range(1, l+1)
                if ((1 << l)-q)//(1 << k) > (p+(1 << k)-1) >> k)
    if states:
        return extra+certify(*x)-((1 << l)-p-q)
    total = sum(comb(l, i)*(a[h][j-h+i]-1) for i in range(l+1))
    for k in (*range(p), *range((1 << l)-q, 1 << l)):
        total -= a[h][j-h+k.bit_count()]-1
    return total+extra


def children(a, x):
    h, j, *tail = x
    if len(x) >= 5:
        l, p, q, *states = tail
        assert p+q < 1 << l
        if not l:
            return 0, [(h, j, *states)]
        left, right = split(h, j, l, p, q)
        if states:
            r, u = states
            s = segment(*x[:-1])[u][1]
            left, right = (*left, r, s), (*right, s, u)
        return 2 if p == q == 0 else 0, [left, right]
    if len(x) == 2:
        d = j-h
        if h == H:
            if d > D:
                return 0, []
            return 0, [(H, j, H, terminal(d))]
        prev = a[h-1]
        b = 2 if a[h][d] == prev[d]+prev[d+1] else (d+1) & ~1
        return b, [(h-1, i) for i in widths(j, b)]
    r, u = tail
    trace = small(h, j, r)[u][1]
    if not trace:
        return 0, []
    s = max(0, r-1)
    kids = []
    for i, v in zip(widths(j, len(trace)), trace, strict=True):
        kids.append((h-1, i, s, v))
        s = v
    return len(trace), kids


def cut(a, x, need):
    # Locate the last partial block, checking all counts along the
    # descent. A single missing internal vertex goes on the closing chain.
    taken = 0
    while True:
        n = weight(a, x)
        assert 0 <= need <= n
        if need in (0, n):
            return taken+need, 0
        b, kids = children(a, x)
        cost = max(b-1, 0)
        sizes = [weight(a, y) for y in kids]
        assert cost+sum(sizes) == n and min(sizes) >= 0
        if need < cost:
            use = need if need % 2 else need-1
            assert use >= 1 and widths(x[1], use+1).start >= widths(x[1], b).start
            return taken+use, need-use
        taken += cost
        need -= cost
        for y, size in zip(kids, sizes, strict=True):
            if need < size:
                x = y
                break
            taken += size
            need -= size
        else:
            raise AssertionError


def make(a, t, requested=None):
    if t < 24:
        top, m = caterpillar(t)
        l = 0
    else:
        m, l = config(t)
        h = m-l
        if t >= BIG:
            top = large(a, h, t%2)
            root = h, t%2+h, l, 5, 2
        else:
            top, root = finite(t)
        assert weight(a, root)+scaffold(h, l) == top
    n = top if requested is None else requested
    if not t <= n <= top:
        raise ValueError((t, n, top))
    w = t-m
    if not l or n <= scaffold(h, l):
        if m < w:
            m, w = w, m
        assert m >= w >= 1 and n <= binary(m, w)
        return n, m, w, None, n-t, 0
    need = n-scaffold(h, l)
    used, pad = cut(a, root, need)
    assert used+pad == need and pad in (0, 1)
    return n, m, w, root, used, pad


def events(a, plan):
    # Stream the full grammar for literal expansion, without recursion.
    n, m, w, root, left, pad = plan
    if root is None:
        stack = [(m, w, True, True)]
        while stack:
            h, j, first, last = stack.pop()
            if not h or not j or not (first or last or left):
                yield h, 0
                continue
            left -= int(not (first or last))
            yield h, 2
            stack.extend(((h-1, j, False, last), (h-1, j-1, first, False)))
    else:
        def chain(h, extra):
            while h:
                yield h, 2
                if extra:
                    assert h >= 2
                    yield h-1, 2
                    yield h-2, 0
                    yield h-2, 0
                    extra = False
                else:
                    yield h-1, 0
                h -= 1
            yield 0, 0

        stack = [root]
        while stack:
            x = stack.pop()
            h = x[0]
            if len(x) >= 5:
                l, p, q = x[2:5]
                if p+q == 1 << l:
                    # Expand each excluded position in left-to-right order.
                    for k in range(1 << l):
                        for level in range(l, 0, -1):
                            if k % (1 << level) == 0:
                                yield h+level, 2
                        yield from chain(h, pad and q-k == 2)
                    continue
                if l and (p or q):
                    yield h+l, 2
                if p == q == 0 and not left:
                    yield h+l, 0
                    continue
            elif not left:
                yield h, 0
                continue
            b, kids = children(a, x)
            if b:
                if left < b-1:
                    assert left % 2 == 1
                    b = left+1
                    yield h, b
                    for _ in range(b):
                        yield h-1, 0
                    left = 0
                    continue
                yield (h+x[2] if len(x) >= 5 else h), b
                left -= b-1
            elif not kids:
                yield h, 0
            stack.extend(reversed(kids))
    assert not left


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
            frequency = Counter(demands)
            for i in range(b-1):
                assert frequency[i] == (2 if i in side else
                    (1-bit if i == b-2 else int(i == b-3)))


def expand(a, plan):
    """Literal decoder for small instances. Parent maps use indices 0..N-1
    and leaf identifiers N..2N. Also emit the routing on the closed graph."""
    expected, m, w, root, _, _ = plan
    size = [0] * (m + 1)
    for h, b in events(a, plan):
        if b:
            size[h] += b - 1
    end = size[:]
    for h in range(m-1, 0, -1):
        end[h] += end[h+1]
    N = end[1]
    assert N + 1 == expected
    S, T = ([-1] * (2*N+1) for _ in range(2))
    sc, tc = ([-1] * (2*N+1) for _ in range(2))
    cross = [-1] * N
    order = []
    sides = set()
    bits = {}
    pool = {i: None for i in range(w)}
    wrap = {}
    tape = iter(events(a, plan))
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
    end = 0
    for length in reversed(size[1:]):
        assert end not in sides and end+1 not in sides
        end += length
        if end < N:
            assert z[end-1] < z[end]
            assert not sides or all(i not in sides for i in range(end-5, end))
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
    parser.add_argument('--deficit', type=int, choices=range(2, DEFAULT+1),
                        metavar='2..1915')
    parser.add_argument('--leaves', type=int)
    parser.add_argument('--sample', action='store_true')
    args = parser.parse_args()
    t = args.deficit or DEFAULT
    requested = args.leaves
    if t == DEFAULT and requested is None:
        requested = 5*10**399+958
    f = fibs(max(600, t+2))
    a = levels(max(START, t//2-L))
    induction(a, f)
    steps.cache_clear()
    check_routes(set(range(2, max(20, t//2+4), 2)))
    plan = make(a, t, requested)
    n, m, w, _, _, _ = plan
    assert m+w == t and n <= f[t+1]
    lower = 2*(n-1) - ((m-1)+(w+1))
    upper = 2*(n-2) - (m+w-2)
    assert lower == upper == 2*n-2-t
    if upper >= 10**400:
        parser.error('distance exceeds 400 digits')
    if t == DEFAULT and args.leaves is None:
        assert lower == 10**400-1 and lower > 3*(n-2)//2
    for test, size in ((2, 2), (10, 10), (14, None), (24, 589),
                       (25, 1418), (24, 5000), (112, 4000)):
        sample = make(a, test, size)
        pair = expand(a, sample)
        audit(pair, test)
        replay(pair, test)
        if test >= 24:
            assert pair[6]
        if size in (589, 1418):
            assert sample[-1] == 1
        if args.sample and size == 589:
            print(json.dumps(dict(deficit=test, source=pair[0], target=pair[1])))
    print('deficit', t, 'leaves', n, 'cycles away from root', t-2)
    print(json.dumps({"interval": [str(lower), str(upper)]}))


if __name__ == '__main__':
    main()
