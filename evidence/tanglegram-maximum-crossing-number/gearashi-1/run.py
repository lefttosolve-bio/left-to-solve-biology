"""Exact crossing minima for two matched pairs of rooted binary trees."""
from itertools import combinations
from math import comb
import json

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")

# Tree data from brownjasonlee-2 (PR 1354, 35500cf107d265e5e0fa932877537464008d3a37).
TOP = "012..34.56...789..ab.cd...."
GRAFTS = """
3a.0c.67...1b.48..2d.59....
6b.0c.37...1a.58..2d.49....
4d.0a.67...1c.38..2b.59....
5d.0b.37...1c.68..2a.49....
4a.0c.57...1b.39..2d.68....
5b.0c.47...1a.69..2d.38....
3d.0a.57...1c.49..2b.68....
6d.0b.47...1c.59..2a.38....
4a.0c.68...1b.37..2d.59....
5b.0d.38...1a.49..2c.67....
4d.0a.58...1c.67..2b.39....
5c.0b.48...1d.69..2a.37....
3a.0d.68...1b.47..2c.59....
6b.0c.38...1a.57..2d.49....
3d.0a.69...1c.47..2b.58....
6c.0b.39...1d.57..2a.48....
4b.0c.59...1a.38..2d.67....
5a.0d.49...1b.68..2c.37....
4c.0a.69...1d.38..2b.57....
5d.0b.39...1c.68..2a.47....
3b.1c.57...0a.68..2d.49....
5a.1c.47...0b.69..2d.38....
4c.1b.67...0d.38..2a.59....
5d.1a.37...0c.49..2b.68....
4a.1d.67...0b.38..2c.59....
6b.1d.37...0a.58..2c.49....
3c.1a.58...0b.47..2d.69....
6d.1b.38...0a.57..2c.49....
3a.1d.68...0c.47..2b.59....
6b.1c.38...0d.57..2a.49....
4d.1a.68...0b.37..2c.59....
5c.1a.48...0b.67..2d.39....
3b.1d.58...0c.47..2a.69....
6b.1c.48...0d.57..2a.39....
4c.1a.69...0b.37..2d.58....
5c.1a.49...0b.67..2d.38....
3b.1d.69...0c.47..2a.58....
6b.1d.49...0c.57..2a.38....
3c.1b.59...0a.48..2d.67....
5d.1b.49...0a.68..2c.37....
4a.1d.59...0c.38..2b.67....
5a.1c.39...0d.68..2b.47....
3c.2a.67...0d.48..1b.59....
5d.2b.47...0c.68..1a.39....
3a.2d.57...0b.49..1c.68....
5b.2c.37...0a.69..1d.48....
4c.2b.67...0d.39..1a.58....
6d.2a.47...09.5c..18.3b....
3a.28.5c...09.4b..17.6d....
5b.28.4d...09.6a..17.3c....
4d.28.6a...09.3c..17.5b....
5d.28.3b...09.6c..17.4a....
3a.28.6c...09.4b..17.5d....
6b.28.4c...09.5a..17.3d....
4d.28.5a...09.3c..17.6b....
5c.28.4b...09.6d..17.3a....
3b.29.5c...08.4a..17.6d....
6b.29.4d...08.5a..17.3c....
3c.29.6a...08.4d..17.5b....
5c.29.3a...08.6d..17.4b....
4a.29.6c...08.3b..17.5d....
6b.29.3d...08.5a..17.4c....
3d.29.6a...08.4c..17.5b....
5d.29.4b...08.6c..17.3a....
""".split()
OLD = [0,234,12,166,134,48,26,158,76,204,192,240,162,154,
       254,38,86,82,168,74,118,208,60,100,106,252,148,56] * 2
# New panel and new complement, found by searching the cube of sign words.
PANEL = [3,6,12,9,17,34,20,40,19,38,28,41,22,44,25,35,51,54,60,57,
         65,66,68,72,67,70,76,73,87,110,93,107,91,103,94,109,113,114,
         116,120,21,42,26,37,31,47,90,101,95,111,117,122,0,15,63,112]
OMIT = {42,108,41,50,63,67,65,37,24,15,92,113,122,127,102,20}
# Order-64 row set of PengbiaoXuEPFL-2, PR 1215.
CHAR = [0,1,2,4,8,16,32,7,3,29,50,59,46,11,19,52]


def walsh(i, j):
    return 1 - 2*((i & j).bit_count() % 2)


def words(rows, columns):
    return [sum((walsh(i,j) < 0) << k for k,j in enumerate(columns))
            for i in rows]


def eight_score(board):
    assert all(0 <= m < 256 for m in board)
    return max(sum(abs(8 - 2*(x ^ m).bit_count()) for m in board)
               for x in range(256))


def panels(q, control):
    # At scale s, each of the 14 rows has q/(2s) nodes with s-bit masks.
    p = {1: [0]*(7*q), 2: [0,2]*(7*q//4), 4: list(range(0,16,2))*(7*q//32)}
    if q == 64:
        # Both other nontrivial panels are those of PR 1354.
        p[8] = OLD if control else PANEL
        p[16] = words(range(4,32), [4,16,9,18,25,15,10,28,22,2,24,31,27,13,23,21])
        p[32] = words([0,1,2,3,4,5,6,7,8,9,10,12,16,24], range(32))
    else:
        assert q == 128 and not control
        p[8] = sorted(set(range(128)) - OMIT)
        p[16] = words(range(8,64), CHAR)
        p[32] = words([i for i in range(32) if i not in {0,1,2,4}], range(32))
        p[64] = words(CHAR[:14], range(64))
    for s, block in p.items():
        assert len(block) * s == 7*q and all(0 <= m < 1 << s for m in block)
    return {s: iter(block) for s,block in p.items()}


def join(code, values):
    stack = []
    for ch in code:
        if ch == '.':
            a, b = stack[-2:]
            stack[-2:] = [(a, b)]
        else:
            stack.append(values[int(ch, 16)])
    assert len(stack) == 1
    return stack[0]


def construct(q, control):
    blocks = panels(q, control)

    def inside(labels):
        if len(labels) == 1:
            return labels[0]
        s = len(labels)//2
        word = next(blocks[s])
        a, b = [], []
        for k in range(s):
            j = 2*k
            t = (word >> k) & 1
            a.append(labels[j+t])
            b.append(labels[j+1-t])
        return inside(a), inside(b)

    left = join(TOP, [inside(list(range(i*q, (i+1)*q))) for i in range(14)])
    assert all(next(it, None) is None for it in blocks.values())
    level = [join(GRAFTS[j%64], [i*q+j for i in range(14)]) for j in range(q)]
    while len(level) > 1:
        level = list(zip(level[::2], level[1::2]))
    return left, level[0]


def encode(tree, n, offset):
    # Internal vertices are numbered in preorder. A path records the
    # ancestor at each depth, followed by a unique negative leaf ID.
    paths, displayed, children = {}, [], {}

    def walk(t, path):
        if isinstance(t, int):
            assert t not in paths
            paths[t] = path + (-1-t,)
            displayed.append(t)
            return str(t), -(t+1)
        u = offset + len(children)
        children[u] = None
        a, l = walk(t[0], path+(u,))
        b, r = walk(t[1], path+(u,))
        children[u] = (l,r)
        return '('+a+','+b+')', u

    raw, root = walk(tree, ())
    assert sorted(displayed) == list(range(n)) and len(children) == n-1

    def order(signs):
        def gen(v):
            if v < 0:
                yield -1-v
            else:
                for child in children[v][::signs[v]]:
                    yield from gen(child)
        return list(gen(root))

    return raw+';', paths, displayed, order


def lca(a, b):
    k = 1
    while a[k] == b[k]:
        k += 1
    return a[k-1]


def matrix(lp, rp, left, right):
    pos = {x:i for i,x in enumerate(right)}
    # Use every pair of matching edges, including those that cancel.
    counts = {}
    for a,b in combinations(left, 2):
        uv = lca(lp[a],lp[b]), lca(rp[a],rp[b])
        counts[uv] = counts.get(uv, 0) + (1 if pos[a] < pos[b] else -1)
    adj = {}
    for (u,v), c in counts.items():
        if c:
            adj.setdefault(u, {})[v] = c
            adj.setdefault(v, {})[u] = c
    return adj


def pieces(adj, boundary):
    unseen = set(adj)
    while unseen:
        pending, vs = [unseen.pop()], []
        while pending:
            u = pending.pop()
            vs.append(u)
            for v in adj[u]:
                if v in unseen:
                    unseen.remove(v)
                    pending.append(v)
        a = sorted(v for v in vs if v < boundary)
        b = sorted(v for v in vs if v >= boundary)
        if len(a) > len(b):
            a,b = b,a
        yield a,b,[[adj[u].get(v,0) for v in b] for u in a]


def restricted_walsh(deleted, block=None):
    rows = sorted(set(range(32)) - set(deleted))
    W = [[walsh(i,j) for j in range(32)] for i in rows]
    if block is not None:
        assert block == W
    # A global reversal and a column translation normalize the first
    # affine basis of six retained rows. Check all 64 patterns occur.
    basis, span, free = [], {0}, []
    for k,i in enumerate(rows):
        if (32+i) in span:
            free.append(k)
        else:
            basis.append(k)
            span |= {v ^ (32+i) for v in span}
    assert len(basis) == 6 and len(free) == 22
    assert len({tuple(s*W[i][j] for i in basis)
                for s in (-1,1) for j in range(32)}) == 64

    # Byte j holds 32 + the jth signed sum (always in [4,60]).
    # No carries or borrows can leave a byte. Translate each byte to
    # its absolute deviation from 32 and sum over the 32 columns.
    def pack(row):
        return sum(x << (8*j) for j,x in enumerate(row))
    z = pack([32]*32) + sum(map(pack,W))
    steps = [2*pack(W[i]) for i in free]
    table = bytes(abs(i-32) for i in range(256))
    best, arg, ties = -1, 0, 0
    for k in range(1<<22):
        mask = k ^ (k>>1)
        if k:
            bit = k & -k
            change = steps[bit.bit_length()-1]
            z += -change if mask & bit else change
        score = sum(z.to_bytes(32, 'little').translate(table))
        if score > best:
            best, arg, ties = score, mask, 1
        elif score == best:
            ties += 1
    x = [1]*28
    for j,i in enumerate(free):
        if (arg>>j)&1:
            x[i] = -1
    assert sum(abs(sum(a*b for a,b in zip(x,c))) for c in zip(*W)) == best
    print(json.dumps(dict(omitted_rows=deleted, normalized_count=1<<22,
                          maximizers=ties, signed_maximum=best)))
    return best, x


def solve(A):
    if len(A) > 16:
        return restricted_walsh([0,1,2,4], A)
    # Global sign reversal fixes the last row positive.
    totals = list(map(sum, zip(*A)))
    best, arg = -1, 0
    for k in range(1 << (len(A)-1)):
        mask = k ^ (k>>1)
        if k:
            bit = k & -k
            delta = -2 if mask & bit else 2
            row = A[bit.bit_length()-1]
            for j,c in enumerate(row):
                totals[j] += delta*c
        score = sum(map(abs, totals))
        if score > best:
            best,arg = score,mask
    return best, [1-2*((arg>>i)&1) for i in range(len(A))]


def check(q, expected, control=False):
    n = 14*q
    l,r = construct(q, control)
    L,lp,x,layout_l = encode(l,n,0)
    R,rp,y,layout_r = encode(r,n,n-1)
    graph = matrix(lp,rp,x,y)
    signs = [1]*(2*n-2)
    parts = []
    for a,b,A in pieces(graph,n-1):
        value, sx = solve(A)
        sums = [sum(u*v for u,v in zip(sx,c)) for c in zip(*A)]
        assert sum(map(abs,sums)) == value
        sy = [1 if s>=0 else -1 for s in sums]
        for v,sign in zip(a+b,sx+sy):
            signs[v] = sign
        parts.append((len(a),len(b),value))
    score = sum(c for _,_,c in parts)
    left, right = layout_l(signs), layout_r(signs)
    rank = {v:i for i,v in enumerate(right)}
    inv = sum(rank[a]>rank[b] for a,b in combinations(left,2))
    assert 2*inv + score == comb(n,2) and inv == expected, (inv,score,parts)
    out = dict(n=n, control=control, parts=sorted(parts), score=score, crossings=inv)
    if not control:
        out.update(left=L, right=R, matching=list(range(n)), orderL=left, orderR=right)
    print(json.dumps(out, separators=(',',':')))
    return inv


if __name__ == '__main__':
    assert eight_score(OLD) == 128 and eight_score(PANEL) == 126
    assert eight_score(set(range(128))-OMIT) == 250
    check(64,199372,control=True)
    main = check(64,199373)
    check(128,800079)
    assert restricted_walsh([0,1,2,3])[0] == 160
    print(json.dumps({"interval":[str(main),str(main)]}))
