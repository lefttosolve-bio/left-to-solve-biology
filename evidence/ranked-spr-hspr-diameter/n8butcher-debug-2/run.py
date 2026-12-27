"""Circular reranking certificate. All ranks hereafter are reverse ranks.
The root is 0. Other internal indices are 1 through n-2. Leaves start at n-1.
"""
import json
from itertools import combinations, permutations

if not __debug__:
    raise RuntimeError("Assertions required")


class Build:
    def __init__(self):
        self.s = [None, 0, 0]
        self.t = [None, 0, 0]
        self.circle = [0, 1, 2]
        self.blocks = []

    def block(self, specs):
        # Each specification is (point to insert after, target slot, source slot).
        q = len(specs)
        assert q >= 2
        start = len(self.s)
        u = list(reversed(range(start, start+q)))
        self.blocks.append(u)
        self.s.extend([None]*q)
        self.t.extend([None]*q)
        new = {}
        for i, (point, a, b) in enumerate(specs):
            self.t[u[i]] = a
            self.s[u[(i+1) % q]] = b
            new.setdefault(point, []).append(u[i])
        self.circle = [v for a in self.circle for v in [a, *new.get(a, ())]]
        pos = {v:i for i,v in enumerate(self.circle)}
        size = len(pos)
        for i, (_, a, b) in enumerate(specs):
            x, y = u[i], u[(i+1) % q]
            assert ((pos[x]-pos[a]) % size + (pos[y]-pos[x]) % size +
                    (pos[b]-pos[y]) % size == ((pos[b]-pos[a]) % size or size))
        return u

    def finish(self, leftover):
        n = len(leftover)
        assert len(self.s) == n-1
        groups = [[] for _ in self.s]
        for a,b in leftover:
            groups[b].append(len(self.s))
            self.s.append(b)
            self.t.append(a)
        self.circle = [x for v in self.circle for x in [*groups[v],v]]
        assert sorted(self.circle) == list(range(2*n-1))


def assemble(n):
    assert n >= 6
    a = Build()
    z = [1,2]
    while n > 6*len(z):
        twice = [(x,x,z[(i+2)%len(z)]) for i,x in enumerate(z)]
        u = a.block(twice)
        w = a.block([(v,s,t) for v,(_,s,t) in zip(u,twice)])
        z = [x for pair in zip(u,w) for x in pair]
    d = len(z)
    assert 3*d <= n <= 6*d
    rest = []
    last = []
    if n <= 4*d:
        for i,x in enumerate(z):
            y = z[(i+2)%d]
            copies = 1 + int(i < n-3*d)
            last.extend([(x,x,y)]*copies)
            rest.extend([(x,y)]*(2-copies))
    else:
        v = a.block([(x,x,z[(i+2)%d]) for i,x in enumerate(z)])
        for i,x in enumerate(z):
            last.append((x,x,z[(i+2)%d]))
            copies = min(2, max(0,n-4*d-2*i))
            y = v[(i+1)%d]
            last.extend([(v[i],v[i],y)]*copies)
            rest.extend([(v[i],y)]*(2-copies))
    w = a.block(last)
    for i,x in enumerate(w):
        rest.extend([(x,w[(i+1)%len(w)])]*2)
    a.finish(rest)
    return a


def children(p, n):
    assert len(p) == 2*n-1 and p[0] is None
    out = [set() for _ in range(n-1)]
    for i in range(1,len(p)):
        assert 0 <= p[i] < min(i,n-1)
        out[p[i]].add(i)
    assert all(len(row) == 2 for row in out)
    return out


def replay(a,n,swaps):
    p = a.s.copy()
    c = children(p,n)
    def step(r,x,y):
        h,j = p[r],p[y]
        assert p[x] == r and x > r and y > r > j
        c[r].remove(x)
        c[r].add(y)
        c[h].remove(r)
        c[j].remove(y)
        c[h].add(x)
        c[j].add(r)
        p[x],p[r],p[y] = h,j,r
    count = 0
    for u in reversed(a.blocks):
        if swaps:
            for x,y in zip(u,u[1:]):
                assert x == y+1 and p[x] < y and p[y] < y
                h,j = p[x],p[y]
                c[h].remove(x)
                c[j].remove(y)
                c[h].add(y)
                c[j].add(x)
                p[x],p[y] = j,h
                c[x],c[y] = c[y],c[x]
                for r in (x,y):
                    for f in c[r]:
                        p[f] = r
                count += 1
        else:
            f,b = sorted(c[u[0]])
            for i,(x,y) in enumerate(zip(u,u[1:])):
                j,k = sorted(c[y])
                step(x,u[i-1] if i else f,j)
                step(x,b,k)
                count += 2
            step(u[-1],u[-2],f)
            count += 1
    assert p == a.t and c == children(a.t,n)
    return count


def prove(n):
    a = assemble(n)
    assert children(a.s,n)[0] == children(a.t,n)[0] == {1,2}
    pos = {x:i for i,x in enumerate(a.circle)}
    def score(p):
        return sum(pos[x] < pos[p[x]] for x in range(1,len(p)))
    h = replay(a,n,False)
    r = replay(a,n,True)
    assert h == score(a.s)-score(a.t) == 2*n-8-len(a.blocks)
    assert r == h-(n-4)
    if n >= 19:
        assert h > 3*(n-2)//2
    return a,h,r


def histories(n):
    p = [None]*(2*n-1)
    def visit(r, active):
        if r < 0:
            yield tuple(p)
            return
        for x,y in combinations(active,2):
            p[x] = p[y] = r
            yield from visit(r-1, (active-{x,y}) | {r})
    yield from visit(n-2,set(range(n-1,2*n-1)))


def census(n):
    trees = list(histories(n))
    index = {p:i for i,p in enumerate(trees)}
    sources = [i for i,p in enumerate(trees)
               if p[n-1:] == tuple(sorted(p[n-1:]))]
    edges = []
    for p in trees:
        neighbours = []
        c = children(p,n)
        q = list(p)
        for v in range(1,n-1):
            for x in c[v]:
                for y in range(v+1,2*n-1):
                    if p[y] < v:
                        q[x],q[v],q[y] = p[v],p[y],v
                        neighbours.append(index[tuple(q)])
                        q[x],q[v],q[y] = v,p[v],p[y]
        edges.append(neighbours)
    reached = [0]*len(trees)
    for bit,i in enumerate(sources):
        reached[i] = 1 << bit
    full = (1 << len(sources))-1
    diameter = 0
    while min(reached) != full:
        nxt = reached.copy()
        for i,row in enumerate(edges):
            mask = reached[i]
            for j in row:
                mask |= reached[j]
            nxt[i] = mask
        assert nxt != reached
        reached = nxt
        diameter += 1
    assert diameter == 3*(n-2)//2
    return [trees[i] for i in sources]


def check_permutations(n, sources):
    # For fixed internal order the best leaf positions for a score gap
    # are immediately before their source parents. Enumerate every gap
    # for the root, taking the least drop. Use the transposition length.
    labels = list(range(1,n-1))
    checked = 0
    for p in sources:
        if p[1:n-1].count(0) != 2:
            continue
        for pi0 in permutations(labels):
            pi = (0,)+pi0
            s = 0
            seen = set()
            for i in labels:
                if i not in seen:
                    seen.add(i)
                    j = pi[i]
                    while j != i:
                        s += 1
                        seen.add(j)
                        j = pi[j]
            for order in permutations(labels):
                pos = {x:i for i,x in enumerate(order)}
                drop = sum(pos[pi[y]] < pos[y] for y in p[n-1:])
                change = [0]*(n-2)
                for x in labels:
                    y = p[x]
                    if y == 0:
                        change[pos[x]] += 1
                        change[pos[pi[x]]] -= 1
                    else:
                        drop += (pos[x] < pos[y]) - (pos[pi[x]] < pos[pi[y]])
                best = drop
                for a in change:
                    drop += a
                    best = min(best,drop)
                assert best <= n-4+s
                checked += 1
    print(n,'permutation checks',checked)


if __name__ == "__main__":
    for n in range(2,8):
        reps = census(n)
        if n >= 5:
            check_permutations(n,reps)
    for n in range(6,513):
        prove(n)
    for n in (1536,4096,10000,1024):
        a,h,r = prove(n)
        print(n,'leaves',len(a.blocks),'blocks',h,'HSPR',r,'RSPR')
    assert (h,r) == (2025,1005)
    print(json.dumps(dict(source=a.s, target=a.t, order=a.circle)))
    print(json.dumps({'interval':[str(h),str(h)]}))
