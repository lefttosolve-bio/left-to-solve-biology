"""Square-lattice S100b exact search in Python 3.12 and NumPy.

Runs the entire calculation locally without auxiliary files. All positions
including ordinary P are required in a successful final placement. The final
interval is the maximum number of contacts. A normal exit is required.
The original benchmark walk is credited to mrcoven94 in the Left to Solve
biology repository, PRs #472 and #564.
"""
import itertools
import json
import time
from functools import cache
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

S100B = "PPPHHPPHHHHPPHHHPHHPHHPHHHHPPPPPPPPHHHHHHPPHHHHHHPPPPPPPPPHPHHPHHHHHHHHHHHPPHHHPHHPHPPHPHHHPPPPPPHHH"
WALK50 = "URRRDRUULLLURRRULLLURURDRUUURRRRDLDDDLUUULDDDDDDDDLDDRRUURRULLURRULLURRUUURDDDRUURDRDLDLDDDDDLUUUUU"

def walk(s, steps):
    assert len(s) == 100 and len(steps) == 99
    pos = [0j]
    for c in steps:
        pos.append(pos[-1]+dict(U=1j, D=-1j, L=-1, R=1)[c])
    assert len(set(pos)) == 100
    h = [i for i in range(100) if s[i] == 'H']
    return sum(j > i+1 and pos[j]-pos[i] in {1, -1, 1j, -1j}
               for i, j in itertools.combinations(h, 2))


def splits(s):
    # Entries of a summary count H, singleton P (Q), and H requiring P.
    def summary(ids):
        return (sum(s[i]=='H' for i in ids), sum(s[i]=='P' for i in ids),
                sum(s[i]=='H' and 'P' in s[max(0,i-1):i+2] for i in ids))
    def marked(i):
        return s[i]=='H' or 0<i<99 and s[i-1:i+2]=='HPH'
    blocks = [list(g) for k, g in itertools.groupby(range(100), marked) if k]
    assert min(map(len, blocks))==2 and 'HPHPH' not in s
    assert sum(map(len,blocks)) == 64
    whole = summary(list(itertools.chain(*blocks)))
    pairs = set()
    for k in range(1,len(blocks)):
        for subset in itertools.combinations(blocks,k):
            first = summary(list(itertools.chain(*subset)))
            pairs.add((first, tuple(a-b for a,b in zip(whole,first))))
    return pairs

def strip(width, budget):
    # A frontier holds the last H row x and a single pending mask t.
    # Track minimal additional interiors for each demand 0..9, using 64 as infinity.
    cap = 1 << width
    by_size = [[0] * (budget+1) for _ in range(width+1)]
    for k, col in enumerate(by_size):
        for d in range(budget+1):
            col[d] = max(j*min(width,k+d-j) for j in range(d+1))
    rev = [int(bin(x+cap)[3:][::-1], 2) for x in range(cap)]
    @cache
    def outgoing(x):
        choices = []
        for y in range(0 if x else 1,cap):
            cost = (y & ~(y>>1)).bit_count() + (y & ~x).bit_count()
            l, r = (y*2) % cap, y//2
            now = ~y & ((l&r) | (x&(l|r)))
            later = (x&y&l&r) | (~(y|now) & (l|r|x))
            choices.append((cost,y,y.bit_count(),now.bit_count(),later))
        return sorted(choices)

    @cache
    def feasible(x,n,d):
        out = []
        for delta,y,m,ready,later in outgoing(x):
            if delta>d or width+by_size[width][d-delta]<n:
                break
            if m<=n and n-m<=by_size[m][d-delta]:
                out.append((y,later,n-m,d-delta,ready))
        return out

    def row(x,t,n,d):
        if rev[x]<x:
            return costs(rev[x],rev[t],n,d)
        return costs(x,t,n,d)

    @cache
    def costs(x,t,n,d):
        if n==0:
            return (0,)+(64,)*9
        best = [64]*10
        for y,u,m,b,z in feasible(x,n,d):
            rest = row(y,u,m,b)
            add = (x&t&y).bit_count()
            got = z + (t&y&~x).bit_count()
            for i in range(10):
                v = add + rest[max(0,i-got)]
                if v<best[i]:
                    best[i]=v
        return tuple(best)

    @cache
    def branches(x,t,n,d,need,allow):
        out = []
        for y,u,m,b,z in feasible(x,n,d):
            a = allow - (x&t&y).bit_count()
            q = max(0,need-z-(t&y&~x).bit_count())
            if row(y,u,m,b)[q] <= a:
                out.append((y,u,m,b,q,a))
        return out

    def layouts(n,q,allow):
        # Two unused columns separate rows. Only H and its candidate sites
        # (all inside the strip) may be the centers of a local test.
        def visit(state,h,shift):
            if state[2] == 0:
                yield h
            else:
                for child in branches(*state):
                    yield from visit(child,h|(child[0]<<shift),shift+width+2)
        yield from visit((0,0,n,budget,q,allow),0,0)

    def clear():
        for f in (outgoing,feasible,costs,branches):
            f.cache_clear()
    return row,layouts,clear

def neighborhood(h, stride):
    left,right,above,below=h*2,h//2,h<<stride,h>>stride
    opp,vert=left&right,above&below
    x,y=left|right,above|below
    return opp|vert|(x&y),(opp&y)|(vert&x),opp&vert

def recheck(layouts, width, n, q, b):
    seen = conflicts = triple = 0
    for h in layouts(n,q,n-b):
        seen += 1
        two,three,four=neighborhood(h,width+2)
        x=two&~h
        force=x&~three
        assert h.bit_count()==n and x.bit_count()>=q and (h&four).bit_count()<=n-b
        if (neighborhood(force,width+2)[0]&h).bit_count()>2*(x.bit_count()-q):
            conflicts+=1
            continue
        # Each H with exactly three H neighbors has one non-H neighbor.
        # Three of these H cannot all have chain bonds to the same cell.
        # Count a fourth such H as one additional forced exception.
        r=h&three&~four
        _,three_r,four_r=neighborhood(r,width+2)
        needed=(three_r&~h).bit_count()+(four_r&~h).bit_count()
        if needed+(h&four).bit_count()>n-b:
            triple+=1
            continue
        raise AssertionError(('unexcluded layout',h))
    return (seen,conflicts,triple)


def check_disconnected():
    # p(H)=73-C. For a 51-contact improvement the budget is at most 22.
    s = S100B
    assert s.count('H')==56 and sum(s[i:i+2]=='HH' for i in range(99))==39
    assert walk(s, WALK50)==50
    print("S100b witness", WALK50, "contacts 50", flush=True)
    pairs = splits(s)
    residual = {}
    total = 0
    for d in range(3, 12):
        t = 22-d
        cases = [(a,b) for a,b in sorted(pairs)
                 if sum(a[:2])<=d*d//4 and sum(b[:2])<=t*t//4]
        if not cases:
            continue
        total += len(cases)
        row,layouts,clear=strip(t//2,t)
        for small,(n,q,b) in cases:
            if row(0,0,n,t)[q] <= n-b:
                counts=recheck(layouts,t//2,n,q,b)
                residual[t,n,q,b]=counts
        clear()
    assert residual == {(19,54,8,28):(288,288,0)}
    print("S100b disconnected cases", total, residual, flush=True)


def _make_square_boards():
    import numpy as np


    def square_boards(batch=16384):
        """Generate the S100b square cases as (17,B) uint16 row batches, B <= batch.

        Column zero is the low bit. Rows 11 through 16 are zero padding for the
        common narrow-board filters. Exhaust the generator to run the count checks.
        """
        assert batch > 0

        def interval(l, r):
            return (2 << r) - (1 << l)

        def delta(x):
            return (x & 0x555).bit_count() - (x & 0xaaa).bit_count()

        def grid():
            # Profile = [l,r], flags for left and right sides already reached,
            # and current H with H neighbors above, left and right.
            index, states, edges = {}, [], []

            def add(l, r, sides, above):
                row = interval(l, r)
                sides |= int(l == 0) | 2 * int(r == 10)
                profile = (l, r, sides, above & row & (row << 1) & (row >> 1))
                i = index.setdefault(profile, len(states))
                if i == len(states):
                    states.append(profile)
                return i

            for l in range(11):
                for r in range(l, 11):
                    add(l, r, 0, 0)
            # Iterating the growing list reaches every successor of every seed.
            for i, (l, r, sides, p) in enumerate(states):
                left = range(l, r + 1) if sides & 1 else range(l + 1)
                for L in left:
                    right = range(max(l, L), r + 1) if sides & 2 else range(r, 11)
                    for R in right:
                        y = interval(L, R)
                        a = add(L, R, sides, interval(l, r))
                        # Newly exposed X corners, relative to the old row's parity.
                        xe = (l % 2 if L < l else 1 - L % 2 if L > l else 0)
                        xe += (r % 2 if R > r else 1 - R % 2 if R < r else 0)
                        xo = int(L != l) + int(R != r) - xe
                        edges.append((i, a, y.bit_count(), delta(y),
                                      (p & y & 0x555).bit_count(),
                                      (p & y & 0xaaa).bit_count(), xe, xo))
            assert len(states) == 956 and len(edges) == 21309
            seeds = {10: [], 9: [], 8: []}

            def seed(rows, sides=0, xe=4, xo=4):
                x = rows[-1]
                l, r = (x & -x).bit_length() - 1, x.bit_length() - 1
                i = index[l, r, sides | (x & 1) | 2 * (x >> 10), 0]
                n = 56 - sum(v.bit_count() for v in rows)
                d = sum(delta(v) * (-1)**j for j, v in enumerate(rows[::-1]))
                seeds[11 - len(rows)].append(((i, n, d, 13, 13, xe, xo), rows))

            # Connected H, corner-isolated H, then straight-bridge isolated H.
            for r in range(11):
                for l in range(min(r, 10 - r) + 1):
                    seed([interval(l, r)])
            for r in range(1, 11):
                seed([1, interval(1, r)], 1, 2, 4)
            for x in range(6):
                for l in range(x + 1):
                    for r in range(x, 11):
                        seed([1 << x, 0, interval(l, r)], 0, 4 - x % 2, 3 + x % 2)
            return np.array(states, np.int32).T.copy(), np.array(edges, np.int32).T.copy(), seeds

        def expand(start, count):
            # Flatten adjacent index ranges. Also return the originating range.
            ends = np.cumsum(count, dtype=np.int32)
            p = np.repeat(np.arange(count.size, dtype=np.int32), count)
            q = np.arange(p.size, dtype=np.int32) + (start + count - ends)[p]
            return p, q

        def pack(s, n, d, ie, io, xe, xo):
            # 10 profile bits, then 6,5,4,4,3,3 bits. Each height is separate.
            return ((np.int64(s) << 25) | (n << 19) | ((d + 11) << 14)
                    | (ie << 10) | (io << 6) | (xe << 3) | xo)

        def unpack(keys):
            low = keys.astype(np.int32)
            return ((keys >> 25).astype(np.int32), (low >> 19) & 63,
                    ((low >> 14) & 31) - 11, (low >> 10) & 15,
                    (low >> 6) & 15, (low >> 3) & 7, low & 7)

        def dag():
            st, edges, seeds = grid()
            s, a, k, change, ie, io, xe, xo = edges
            first = np.flatnonzero(np.r_[True, np.diff(s) != 0]).astype(np.int32)
            degree = np.diff(first, append=s.size).astype(np.int32)
            assert first.size == st.shape[1]
            # Minimum additional interiors for each height, profile, number of
            # outstanding X sites and H population. Column 57 is unreachable.
            q = np.maximum(np.arange(9, dtype=np.int32)[None, :] - (xe + xo)[:, None], 0)
            offset = 58 * (9 * a[:, None] + q)
            remaining = np.arange(57, dtype=np.int32)[None, :] - k[:, None]
            idx = offset[:, :, None] + np.where(remaining < 0, 57, remaining)[:, None, :]
            cost = np.full((11, first.size, 9, 58), 63, np.uint8)
            cost[0, st[2] == 3, 0, 0] = 0
            for h in range(1, 11):
                cp = cost[h - 1].reshape(-1)[idx]
                cp += (ie + io)[:, None, None].astype(np.uint8)
                np.minimum.reduceat(cp, first, axis=0, out=cost[h, :, :, :57])
                np.minimum(cost[h], 63, out=cost[h])
            del idx, cp

            # Merge identical continuation states at each height. The color
            # difference and the two pairs of quotas switch reference each row.
            arcs, child = {}, np.array([], np.int64)
            for h in range(10, 0, -1):
                starts = seeds.get(h, [])
                initial = np.array([pack(*t) for t, rows in starts], np.int64)
                level, ix = np.unique(np.concatenate((initial, child)), return_inverse=True)
                if starts:
                    seeds[h] = [(int(j), rows) for j, (_, rows) in zip(ix, starts)]
                if h < 10:
                    arcs[h + 1][1] = ix[len(starts):].astype(np.int32)
                profile, n, d, I, J, X, Y = unpack(level)
                ff, cc = first[profile], degree[profile]
                parents, children = [], []
                for lo in range(0, len(level), 30000):
                    j, u = expand(ff[lo:lo+30000], cc[lo:lo+30000])
                    j += lo
                    v = a[u]
                    n1, d1 = n[j] - k[u], change[u] - d[j]
                    i1, j1 = J[j] - io[u], I[j] - ie[u]
                    x1, y1 = np.maximum(Y[j] - xo[u], 0), np.maximum(X[j] - xe[u], 0)
                    ok = ((np.abs(d1) < h) & (n1 >= h - 1) & (i1 >= 0) & (j1 >= 0)
                          & (cost[h-1, v, x1+y1, np.maximum(0, n1)] <= i1 + j1))
                    parents.append(j[ok])
                    children.append(pack(v[ok], n1[ok], d1[ok], i1[ok], j1[ok], x1[ok], y1[ok]))
                child = np.concatenate(children)
                arcs[h] = [np.concatenate(parents), None, level]
            v, n, d, _, _, x, y = unpack(child)
            assert np.all((n == 0) & (d == 0) & (x + y == 0) & (st[2, v] == 3))
            # Every edge into height zero succeeds. Keep its final row separately.
            arcs[1][1] = np.zeros(child.size, np.int32)
            masks = interval(st[0], st[1]).astype(np.uint16)
            row = {0: masks[v]}
            sides, live = {}, np.ones(1, np.bool_)
            for h in range(1, 11):
                j, k, level = arcs[h]
                p = level >> 25
                row[h] = masks[p]
                sides[h] = st[2, p].astype(np.uint8)
                good = live[k]
                c = np.bincount(j[good], minlength=len(level)).astype(np.int32)
                arcs[h] = (np.cumsum(c, dtype=np.int32) - c, c, k[good])
                live = c > 0
            return seeds, arcs, row, sides

        seeds, arcs, row, sides = dag()
        rev = np.array([int(format(i, '011b')[::-1], 2) for i in range(2048)], np.uint16)
        limit = np.minimum(np.arange(2048, dtype=np.uint16), rev)
        bits = np.array([i.bit_length() - 1 for i in range(2048)], np.int8)

        def continuations():
            # Concatenate the final four rows for each source state once.
            # These rows are shared by all prefixes reaching that state.
            b, c, _ = arcs[1]
            suffix = [row[0]]
            for h in range(2, 5):
                offset, _, k = arcs[h]
                starts, count = b[k], c[k]
                b = np.r_[np.int32(0), np.cumsum(count, dtype=np.int32)][offset]
                c = np.diff(b, append=count.sum()).astype(np.int32)
                _, q = expand(starts, count)
                suffix = [np.repeat(row[h-1][k], count)] + [v[q] for v in suffix]
                del q, _
            assert int(c.sum()) == 16826934
            left = np.zeros(c.sum(), np.uint16)
            right = left.copy()
            for j, y in enumerate(suffix, 7):
                left |= (y & 1) << j
                right |= (y >> 10) << j
            return suffix, b, c, left, right, limit[suffix[-1]]

        suffix, b, c, left, right, bottom = continuations()

        def products(prefix, state, orient):
            # Take every prefix with every suffix in its continuation list.
            start, count = b[state], c[state]
            ends = count.cumsum()
            cuts = np.unique(np.r_[0, np.searchsorted(ends, np.arange(100000, ends[-1], 100000)), len(ends)])
            if orient:
                pl = np.zeros(len(state), np.uint16)
                pr = pl.copy()
                for j, y in enumerate(prefix):
                    pl |= (y & 1) << j
                    pr |= (y >> 10) << j
            for i, j in zip(cuts, cuts[1:]):
                p, q = expand(start[i:j], count[i:j])
                p += i
                if orient:
                    # The top row must be minimal over the eight square images.
                    t = prefix[0][p]
                    ok = ((t <= bottom[q]) & (t <= limit[pl[p] | left[q]])
                          & (t <= limit[pr[p] | right[q]]))
                    p, q = p[ok], q[ok]
                for lo in range(0, len(p), batch):
                    P, Q = p[lo:lo+batch], q[lo:lo+batch]
                    z = np.zeros((17, len(P)), np.uint16)
                    for k, x in enumerate(prefix):
                        z[k] = x[P]
                    for k, x in enumerate(suffix, 7):
                        z[k] = x[Q]
                    yield z

        def visit(h, prefix, state, orient):
            if orient:
                # If the top row ends in column r, each extreme column must
                # begin by row 10-r and have its final set bit no earlier than r.
                r, y, f = bits[prefix[0]], prefix[-1], sides[h][state]
                ok = (((h > r) | (f == 3))
                      & ((h < 10-r) | (((f & 1 == 0) | (y & 1 != 0))
                                        & ((f & 2 == 0) | (y >> 10 != 0)))))
                state = state[ok]
                prefix = [x[ok] for x in prefix]
            if not state.size:
                return
            if h == 4:
                yield from products(prefix, state, orient)
                return
            first, degree, dest = arcs[h]
            p, ix = expand(first[state], degree[state])
            child = dest[ix]
            rows = row[h-1][child]
            for lo in range(0, len(p), 100000):
                v = slice(lo, lo + 100000)
                yield from visit(h-1, [x[p[v]] for x in prefix] + [rows[v]], child[v], orient)

        for h, expected in ((10, 203065455), (9, 1580472), (8, 14376600)):
            initial, seed_rows = zip(*seeds[h])
            count = 0
            for z in visit(h, list(np.array(seed_rows, np.uint16).T), np.array(initial, np.int32), h == 10):
                count += z.shape[1]
                yield z
            assert count == expected
    return square_boards

square_boards = _make_square_boards()


def _make_preliminary():
    import numpy as np
    _E=np.array([0x5555,0xaaaa]*10,np.uint16)[:,None]
    def _near(x):
        y=(x<<1)|(x>>1)
        y[1:]|=x[:-1]
        y[:-1]|=x[1:]
        return y
    def _ct(a):
        return np.bitwise_count(a).sum(axis=0,dtype=np.int8)
    def _deg(h):
        r=np.empty((len(h)+2,h.shape[1]),np.uint16)
        r[1:-1]=h;r[0]=r[-1]=0
        a,b,c,d=h<<1,h>>1,r[2:],r[:-2]
        z,t=a&b,c&d
        s,u=a|b,c|d
        return z|t|(s&u),(z&u)|(t&s),z&t
    def _two(h):
        r=np.empty((len(h)+2,h.shape[1]),np.uint16)
        r[1:-1]=h;r[0]=r[-1]=0
        a,b,c,d=h<<1,h>>1,r[2:],r[:-2]
        return (a&b)|(c&d)|((a|b)&(c|d))
    def _tr(h):
        r=np.empty((len(h)+2,h.shape[1]),np.uint16)
        r[1:-1]=h;r[0]=r[-1]=0
        a,b,c,d=h<<1,h>>1,r[2:],r[:-2]
        z,t=a&b,c&d
        return (z&(c|d))|(t&(a|b)),z&t
    def fast(h):
        x,y,i=_deg(h)
        x&=~h;i&=h
        v=h&~(i|_near(i|x))
        nv=_near(v)
        tr,quad=_tr(y&h&~nv)
        zz=(v&~nv)|(quad&~h)
        e=_E[:len(h)]
        s=27-_ct(i|(tr&~h))
        return np.flatnonzero((_ct((v&e)|zz)<=s)&(_ct((v&~e)|zz)<=s))
    def small(h):
        e=_E[:len(h)]
        x,y,i=_deg(h);x&=~h;i&=h
        n=h&_near(x)
        d=n&_near(n)
        ok=(_ct(x&_near(d))>=7)
        q=h&_two(x&~y)
        ok&=(_ct(q&~e)<=2*(_ct(x&e)-4))&(_ct(q&e)<=2*(_ct(x&~e)-4))
        tr,quad=_tr(y&h);tr&=~h;quad&=~h
        ok&=(_ct((i&e)|(tr&~e))+_ct(quad&~e)<=13)&(_ct((i&~e)|(tr&e))+_ct(quad&e)<=13)
        return np.flatnonzero(ok)
    def sqfast(h):
        r=np.empty((len(h)+2,h.shape[1]),np.uint16)
        r[1:-1]=h;r[0]=r[-1]=0
        a,b,c,d=h<<1,h>>1,r[2:],r[:-2]
        z,t=a&b,c&d
        x=(z|t|((a|b)&(c|d)))&~h
        i=z&t&h
        v=h&~(i|_near(i|x))
        zz=v&~_near(v)
        e=_E[:len(h)]
        s=27-_ct(i)
        return np.flatnonzero((_ct((v&e)|zz)<=s)&(_ct((v&~e)|zz)<=s))
    def preliminary(rows):
        if len(rows)==11:
            idx=sqfast(rows)
            if idx.size:idx=idx[small(np.take(rows,idx,axis=1))]
            return idx
        if rows.shape[1]>8192:return np.concatenate([j+small_check(rows[:,j:j+8192]) for j in range(0,rows.shape[1],8192)])
        return small_check(rows)
    def small_check(rows):
        tail=rows.shape[0]
        while tail>11 and not rows[tail-1].any():tail-=1
        rows=rows[:tail]
        idx=fast(rows)
        if idx.size:idx=idx[small(np.take(rows,idx,axis=1))]
        return idx
    return preliminary

preliminary = _make_preliminary()

def _make_late():
    """Necessary conditions for a walk on an S100b board. Input is a 17 by B uint16 matrix."""
    import numpy as np

    def _lf_up(a):
        z = np.empty_like(a)
        z[1:] = a[:-1]
        z[0] = a[-1]
        return z

    def _lf_down(a):
        z = np.empty_like(a)
        z[:-1] = a[1:]
        z[-1] = a[0]
        return z

    def _lf_near(a):
        y=(a<<1)|(a>>1)
        y[1:] |= a[:-1]
        y[:-1] |= a[1:]
        y[0] |= a[-1]
        y[-1] |= a[0]
        return y

    def _lf_two(a):
        u, d, l, r = _lf_up(a), _lf_down(a), a << 1, a >> 1
        return (u & d) | (l & r) | ((u | d) & (l | r))

    def _lf_degree(a):
        u, d, l, r = _lf_up(a), _lf_down(a), a << 1, a >> 1
        ud, lr, U, L = u & d, l & r, u | d, l | r
        return ud | lr | (U & L), (ud & L) | (lr & U), ud & lr

    def _lf_pair(a, b):
        return _lf_near(a) & _lf_near(b) & _lf_two(a | b)

    def _lf_step(a, b):
        near = _lf_near
        return near(b & near(b & near(a)))

    def _lf_count(a):
        return np.bitwise_count(a).sum(axis=0, dtype=np.int16)

    def _lf_any(a):
        return np.bitwise_or.reduce(a, axis=0) != 0

    def _lf_compress(keep, *a):
        k = np.flatnonzero(keep)
        return tuple(np.take(x, k, axis=1) for x in a)

    def _lf_roles(rows):
        near, two, step, pair = _lf_near, _lf_two, _lf_step, _lf_pair
        any1 = _lf_any
        def count(x):return np.bitwise_count(x).sum(0,dtype=np.int8)
        H = np.zeros((len(rows)+2+(len(rows)&1), rows.shape[1]), dtype=np.uint16)
        H[:len(rows)] = rows << 2
        E = np.array([0x5555, 0xaaaa]*(len(H)//2), np.uint16)[:, None]
        X, Y, I = _lf_degree(H)
        X &= ~H
        I &= H
        B = H & ~I
        R = B & Y
        se, so = 13 - count(I & E), 13 - count(I & ~E)
        twice, triple, quad = _lf_degree(R)
        triple &= ~H
        quad &= ~H
        de = se - count(triple & ~E) - count(quad & ~E)
        do = so - count(triple & E) - count(quad & E)
        ae, ao = count(X & E), count(X & ~E)
        ok = (de >= 0) & (do >= 0) & (ae >= 4) & (ao >= 4)
        sat = ((de == 0) * ~E) | ((do == 0) * E)

        # Independent V plus remote rigid groups. If this bound is tight,
        # every remote group consumes its minimum number of plain H.
        nI=near(I)
        v=B&~near(I|X)
        nV=near(v)
        iso=v&~nV
        distant=R&~(v|nV)
        far2,far3,far4=_lf_degree(distant)
        far3&=~H;far4&=~H
        slack=1+se+so-np.maximum(count((v&E)|iso),count((v&~E)|iso))-count(far3)-count(far4)
        bound=(slack==0)
        ok &= slack>=0
        qs = ((twice & sat) | (far2&(np.uint16(65535)*bound)))&~H

        req = X & (((ae == 4) * E) | ((ao == 4) * ~E))
        cf=H&two(X&~Y)
        tight=((count(cf&~E)>2*(ae-5))*E)|((count(cf&E)>2*(ao-5))*~E)
        req |= qs|(X&tight&~(near(cf)&~Y))
        must = H & near(req & ~Y)
        free = ~(req | H)
        prep = free & near(free)
        lo = prep & ~((sat & near(R))|(bound*near(distant)))
        Q = X & ~qs
        N = H & ((Y & near(X)) | near(Q))
        nN=near(N)
        D = N & nN
        dn=near(D)
        A = X & dn
        nlo=near(lo)
        U = N & ~Y & nlo
        G = U & near(A & Q)
        M = X & two(D)
        plain = (I | (H & (((de > 0) * E) | ((do > 0) * ~E))) | (R & near(triple))) & ~must
        plain &= I|v|nV|(distant&near(far3))|(np.uint16(65535)*(slack>0))
        P = B & ~must & near(prep) & (Y | nlo)
        nP=near(P)
        mid = plain & nP & nN & two(P|N)
        plain2=plain&near(plain)
        np2=near(plain2);nm=near(mid)
        RU=P&np2
        PP, PM = P & nP, P & nm
        L, J = N & np2, N & nm
        jn=near(J)
        q17=X&dn&jn&two(D|J)
        q23=X&dn&near(L)&two(D|L)
        q60=Q&dn&near(G)&two(G|D)
        q88=Q&near(U)&jn&two(U|J)
        bi,ui=G&near(q60),U&near(q88)
        t=lo&near(bi);s=lo&near(ui)
        bi &= near(t&near(s))
        ui &= near(s&near(t))
        q83=q60&near(bi)
        q88 &= near(ui)
        df=D&near(q17|q23)
        uw=M&two(D&near(df))
        def triple(a):
            return near(D&near(D&near(a)))
        support=triple(uw)
        q80=q17&triple(q83)
        q63=q23&triple(q60)
        q17a=q17&support
        q23a=q23&support
        q60a=q60&triple(q63)
        q83 &= triple(q80)
        qodd = q17a | q23a | q63 | q83
        qeven = uw | q60a | q80 | q88
        a = (count(qodd & E)>=4)&(count(qeven & ~E)>=4)
        b = (count(qodd & ~E)>=4)&(count(qeven & E)>=4)
        odd = (a * E) | (b * ~E)
        even = (b * E) | (a * ~E)
        qq = (qodd&odd) | (qeven&even)
        cf = H & two(qq & ~Y)
        ok &= (count(cf & E) <= 2*(count(qq & ~E)-4)) & (count(cf & ~E) <= 2*(count(qq & E)-4))
        ok &= ~any1(req & ~qq)
        bi &= even&near(q83)
        ui &= odd
        ok &= any1(bi)
        q17 = (q17a&odd)|(q80&even)
        q23 = (q23a|q63)&odd
        q60 = q60a&even
        q83 &= odd
        q88 &= even
        uw &= even
        ok &= any1(uw) & any1(q60) & any1(q88)

        # Quick impossibility of empty roles
        n2 = D & near((qodd&odd)|((uw|q60a|q80)&even))
        D = n2 & near(n2)
        J &= near((q17a&odd)|((q80|q88)&even))
        L &= near(q23)
        G &= near(q60)
        N = J|D|L|G|bi|ui
        ok &= ~any1(H & ~(N|RU|PM|PP|plain2|mid))
        ok &= ~any1(must & ~N)
        ok &= (count((G|ui)&odd)>=2)&(count(J&odd)>=2)&(count(L&even)>=2)
        # At least one site for H4 and H5 with an adjacent ordinary partner
        ok &= any1(PP)
        needA = (count(q17&odd)>=1) & (count(q17&even)>=1) & (count(q23)>=2)
        ok &= needA
        # V may include K whose plain partner touches another plain.
        v2=B&~(D|J|G|bi|ui|nI)
        iso2=v2&~near(v2)
        ok &= (count((v2&E)|iso2)<=1+se+so) & (count((v2&~E)|iso2)<=1+se+so)

        masks = _lf_compress(ok, H, req, PP, RU, PM, J, L, D, G, bi, ui, q17, uw, q23, q60, q83, q88, mid, plain, prep, free)
        return np.flatnonzero(ok), masks

    def _lf_domains(masks):
        H, req, PP, RU, PM, J, L, D, G, bi, ui, q17, uw, q23, q60, q83, q88, mid, plain, prep, free = masks
        dom = [None] * 101
        for i in (4, 5): dom[i] = PP
        for i in (8, 11, 27, 36, 41, 44, 49, 74, 98): dom[i] = RU
        for i in (14, 77, 91): dom[i] = PM
        for i in (16, 79, 89): dom[i] = J
        for i in (24, 64): dom[i] = L
        for i in (18, 19, 21, 22, 61, 62, 81, 82): dom[i] = D
        dom[59], dom[84], dom[87] = G, bi, ui
        dom[17], dom[20], dom[23], dom[60], dom[63], dom[80], dom[83], dom[88] = q17, uw, q23, q60, q23, q17, q83, q88
        dom[15] = dom[78] = dom[90] = mid
        for i in (9, 10, 25, 26, 37, 38, 39, 40, 45, 46, 47, 48, 65, 66, 67, 68, 69, 70, 71, 72, 73, 99, 100): dom[i] = plain
        for i in (6, 7, 12, 13, 42, 43, 75, 76, 85, 86): dom[i] = prep
        for i in (*range(28, 36), *range(50, 59), *range(92, 98)): dom[i] = free
        return dom

    def _lf_sweep(dom, start, stop):
        x=l=r=u=d=dom[start]
        step = 1 if start < stop else -1
        for i in range(start+step,stop+step,step):
            y=dom[i]
            # Forget the incoming direction over long P gaps and their upper endpoint.
            if (28<=i<=36) or (50<=i<=59) or (92<=i<=98):
                dom[i]=x=l=r=u=d=_lf_near(x)&y
            else:
                v=l|r
                w=u|d
                a,b=((l|w)<<1)&y,((r|w)>>1)&y
                c,e=_lf_up(u|v)&y,_lf_down(d|v)&y
                l,r,u,d=a,b,c,e
                dom[i]=x=a|b|c|e

    def _lf_union(dom, idx):
        res = dom[idx[0]].copy()
        for i in idx[1:]:
            res |= dom[i]
        return res

    def _lf_bundles(dom):
        # All positions tested here lie in the core or on its one-cell fringe.
        # Subsets of indices cannot share a smaller union of candidates.
        q = (17, 20, 23, 60, 63, 80, 83, 88)
        d = (18, 19, 21, 22, 61, 62, 81, 82)
        n = d + (16, 24, 59, 64, 79, 84, 87, 89)
        p = (4, 5, 8, 11, 14, 27, 36, 41, 44, 49, 74, 77, 91, 98)
        plain = (9, 10, 15, 25, 26, 37, 38, 39, 40, 45, 46, 47, 48, 65, 66, 67, 68, 69, 70, 71, 72, 73, 78, 90, 99, 100)
        ok = np.ones(dom[4].shape[1], bool)
        for group in (q, d, n, p, plain, p+n):
            for parity in range(2):
                at = tuple(i for i in group if i%2 == parity)
                ok &= _lf_count(_lf_union(dom, at)) >= len(at)
        return ok

    def _lf_unique(dom, H, req, initial=False, last=False):
        # Every H and every required Q must occur exactly once. If a site has
        # just one possible index, that index can belong only to that site.
        checked = (*range(4,28), *range(36,50), *range(59,92), *range(98,101))
        if initial:
            checked = (*range(4,28), *range(59,65), *range(74,92))
            # Other H masks repeat on their color. P42 and P43 cannot
            # occupy required H or Q sites. Skip their singleton tests for now.
            twice = dom[36]|dom[37]|dom[38]|dom[41]|dom[42]|dom[43]
            used = twice.copy()
        else:
            used = np.zeros_like(H)
            twice = np.zeros_like(H)
        for i in checked:
            x = dom[i]
            twice |= used & x
            used |= x
        ok = ~_lf_any((H | req) & ~used)
        forced = (H | req) & ~twice
        single = np.zeros_like(H)
        unique = []
        for i in checked:
            x = dom[i]
            s = x & forced
            want = _lf_any(s)
            x = s | (x * ~want)
            cnt = _lf_count(x)
            once = cnt == 1
            z = x * once
            ok &= (cnt > 0) & (~want | once) & ~_lf_any(single & z)
            single |= z
            unique.append(once)
            dom[i] = x
        if last:return ok
        for i, done in zip(checked, unique):
            dom[i] = dom[i]&~(single * ~done)
        if initial:
            for i in (*range(36,50),*range(65,74),98,99,100):
                dom[i] = dom[i]&~single
        return ok

    def _lf_probe(masks):
        # Start with two stretches carrying six out of eight Q and the
        # shorter QHHQ region. In these stretches all points lie on H or
        # Q or on the one-site fringe. A reversal is never needed.
        dom = _lf_domains(masks)
        for i, end in ((91,74), (27,4), (74,91), (4,27), (64,59), (59,64)):
            step = 1 if i < end else -1
            x=dom[i]
            # Track directions only at internal positions with neighbors of like type.
            reverse=(9,10,15,17,20,23,25,26,60,63,78,80,83,84,87,88,90)
            for j in range(i+step,end+step,step):
                y=dom[j]
                if j-step in reverse and j-step!=i:
                    v=l|r
                    w=u|d
                    a=((l|w)<<1)&y
                    b=((r|w)>>1)&y
                    c=_lf_up(u|v)&y
                    e=_lf_down(d|v)&y
                    l,r,u,d=a,b,c,e
                    dom[j]=x=a|b|c|e
                elif j in reverse and j!=end:
                    l=(x<<1)&y
                    r=(x>>1)&y
                    u=_lf_up(x)&y
                    d=_lf_down(x)&y
                    dom[j]=x=l|r|u|d
                else:
                    dom[j]=x=_lf_near(x)&y
        E = np.array([0x5555, 0xaaaa]*(len(masks[0])//2), np.uint16)[:, None]
        low, high = _lf_any(dom[91] & ~E), _lf_any(dom[91] & E)
        low &= _lf_any(dom[27] & ~E) & _lf_any(dom[64] & E)
        high &= _lf_any(dom[27] & E) & _lf_any(dom[64] & ~E)
        H,req=masks[:2]
        qe=_lf_union(dom,(20,60,80,88))
        qo=_lf_union(dom,(17,23,63,83))
        low &= ~_lf_any(req & ~((qe&E)|(qo&~E)))
        high &= ~_lf_any(req & ~((qo&E)|(qe&~E)))
        low &= (_lf_count(qe&E)>=4)&(_lf_count(qo&~E)>=4)
        high &= (_lf_count(qo&E)>=4)&(_lf_count(qe&~E)>=4)
        ne=_lf_union(dom,(16,18,22,24,62,64,82,84))
        no=_lf_union(dom,(19,21,59,61,79,81,87,89))
        low &= (_lf_count(ne&E)>=8)&(_lf_count(no&~E)>=8)
        high &= (_lf_count(no&E)>=8)&(_lf_count(ne&~E)>=8)
        # Plain and RU masks not restricted in short sweeps remain possible
        # for both colors via H36, H37, H38, H41.
        anyplain=dom[36]|dom[37]
        he=ne|anyplain|_lf_union(dom,(4,14,78,90))
        ho=no|anyplain|_lf_union(dom,(5,15,77,91))
        low &= ~_lf_any(H & ~((he&E)|(ho&~E)))
        high &= ~_lf_any(H & ~((ho&E)|(he&~E)))
        k = np.concatenate((np.flatnonzero(low), np.flatnonzero(high)))
        even = np.where(np.arange(k.size) < low.sum(), E, ~E)
        return k, even, dom

    def _lf_arc(masks):
        H, req = masks[:2]
        ids, even, dom = _lf_probe(masks)
        if not ids.size:
            return ids
        H, req = H.take(ids, axis=1), req.take(ids, axis=1)
        odd=~even
        # Unprobed positions with identical role and parity share a mask.
        for i in (*range(4,28),*range(59,65),*range(74,92),28,29,36,37,38,41,42,43):
            dom[i] = dom[i].take(ids, axis=1) & (odd if i%2 else even)
        for i in (*range(30,36),*range(50,59),*range(92,98)):
            dom[i]=dom[28+(i%2)]
        dom[44]=dom[36]
        dom[49]=dom[41]
        dom[98]=dom[36]
        for i in (*range(39,41),*range(45,49),*range(65,74),99,100):
            dom[i]=dom[38-(i%2)]

        for iteration in range(3):
            if iteration:
                _lf_sweep(dom, 4, 100)
                _lf_sweep(dom, 100, 4)
            ok = _lf_unique(dom, H, req, iteration==0, iteration==2)
            k = np.flatnonzero(ok)
            ids = ids[k]
            if not k.size:
                break
            if iteration < 2:
                H, req = H.take(k, axis=1), req.take(k, axis=1)
                if iteration==0:
                    for i in (*range(4,28),*range(59,65),*range(74,92),28,29,36,37,38,41,42,43):
                        dom[i] = dom[i].take(k, axis=1)
                    for i in (*range(30,36),*range(50,59),*range(92,98)):
                        dom[i]=dom[28+(i%2)]
                    dom[44]=dom[36]
                    dom[49]=dom[41]
                    dom[98]=dom[36]
                    for i in (*range(39,41),*range(45,49),*range(65,74),99,100):
                        dom[i]=dom[38-(i%2)]
                else:
                    for i in range(4, 101):
                        dom[i] = dom[i].take(k, axis=1)
        return np.unique(ids)

    def _lf_blocks(rows):
        """Indices of boards requiring further checking. One height group at a time."""
        kept = []
        for start in range(0, rows.shape[1], 65536):
            indices, batches = [], []
            for j in range(start, min(rows.shape[1], start+65536), 8192):
                ids, masks = _lf_roles(rows[:, j:j+8192])
                if ids.size:
                    indices.append(j+ids)
                    batches.append(masks)
            if indices:
                positions = np.concatenate(indices)
                block = tuple(np.concatenate(x, axis=1) for x in zip(*batches))
                for j in range(0, len(positions), 8192):
                    part = tuple(x[:, j:j+8192] for x in block)
                    keep = _lf_arc(part)
                    kept.append(positions[j+keep])
        return np.concatenate(kept) if kept else np.empty(0, dtype=np.intp)

    def late(rows):
        """Use even-height rectangles and three extra rows for projecting ordinary P."""
        result=[]
        test=np.ones(rows.shape[1],bool)
        for h in (11,13,17):
            shorter=np.bitwise_or.reduce(rows[h:],axis=0)==0
            ids=np.flatnonzero(test&shorter)
            if len(ids):
                keep=_lf_blocks(np.take(rows[:h],ids,axis=1))
                result.append(ids[keep])
            test&=~shorter
        return np.sort(np.concatenate(result)) if result else np.empty(0,np.intp)
    return late

late = _make_late()

def _make_place():
    """Exact S100b placement on a fixed set of H cells. Python 3.10+, stdlib only.

    place(rows) returns 99 unit steps or None. Rows are unshifted integer masks
    with bit zero on the left. The board has at most 17 rows by 11 columns.
    A positive result covers the given H cells up to translation. Use this final search on the boards
    remaining after the faster necessary conditions.
    """
    from operator import index

    SEQUENCE = "PPPHHPPHHHHPPHHHPHHPHHPHHHHPPPPPPPPHHHHHHPPHHHHHHPPPPPPPPPHPHHPHHHHHHHHHHHPPHHHPHHPHPPHPHHHPPPPPPHHH"
    _S = " " + SEQUENCE + " "
    _Q = tuple(i for i in range(2, 100) if _S[i-1:i+2] == "HPH")
    _H = tuple(i for i in range(1, 101) if _S[i] == "H")
    _PLAIN = tuple(i for i in _H if _S[i-1] != "P" and _S[i+1] != "P")
    assert len(_S) == 102 and len(_H) == 56 and len(_Q) == 8 and len(_PLAIN) == 26

    # Six blank rows and columns on each side. With both endpoints fixed, a
    # nine-P run is within five steps of some endpoint. The free tail has 3 P.
    _D = 23
    _N = 29 * _D
    _OFFSET = 6 * _D + 6
    _E = ((1 << (_N + 1)) - 1) // 3
    _O = _E << 1
    _DIR = {1: 'R', -1: 'L', _D: 'U', -_D: 'D'}
    _BIT = tuple(1 << i for i in range(_N))
    _NEAR = tuple(sum(1 << (j + delta) for delta in _DIR
                      if 0 <= j + delta < _N and
                      (abs(delta) == _D or j // _D == (j + delta) // _D))
                  for j in range(_N))


    # A diamond restricted to the required parity. Used for two-ended gaps.
    def _ball(r):
        return sum(1 << ((r + y) * _D + r + x) for y in range(-r, r + 1)
                   for x in range(abs(y) - r, r - abs(y) + 1, 2))

    def _table(r):
        m, offset = _ball(r), r * (_D + 1)
        return tuple(m << (j - offset) if j >= offset else m >> (offset - j)
                     for j in range(_N))


    _BALL = tuple(_table(r) for r in range(11))


    def _near(a):
        return (a << 1) | (a >> 1) | (a << _D) | (a >> _D)


    def _two(a):
        l, r, u, d = a << 1, a >> 1, a << _D, a >> _D
        return (l & r) | (u & d) | ((l | r) & (u | d))


    def _order():
        # Start at the Q-H-H-Q clusters and join up the short P bridges.
        order = (84, 83, 82, 81, 80, 79, 85, 86, 87, 88, 89, 90, 91, 78, 77, 76, 75, 74,
                 59, 60, 61, 62, 63, 64, 20, 19, 18, 17, 16, 21, 22, 23, 24,
                 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 25, 26, 27,
                 73, 72, 71, 70, 69, 68, 67, 66, 65, 98, 99, 100,
                 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49)
        seen = set()
        plan = []
        for i in order:
            assert i not in seen
            prev = i - 1 if i - 1 in seen else i + 1 if i + 1 in seen else 0
            other = min((a for a in seen if not prev or (a-i)*(prev-i)<0),
                        key=lambda a: abs(i-a), default=0)
            if abs(i-other)>10:
                other = 0
            plan.append((i, prev, other, _BALL[abs(i-other)] if other else None,
                         i in _PLAIN))
            seen.add(i)
        assert len(seen) == 74 and seen.issuperset(_H + _Q)
        gaps = ((98, 91), (49, 59), (36, 27), (4, 0))
        for a, b in gaps:
            assert a in seen and (not b or b in seen)
            for i in range(min(a, b)+1, max(a, b)):
                assert i not in seen and _S[i] == 'P'
                seen.add(i)
        assert len(seen) == 100
        return tuple(plan), gaps


    _PLAN, _GAPS = _order()


    def _finish(at, used):
        # Complete the long gaps exactly, in order of least slack in distance.
        todo = []
        for a, b in _GAPS:
            start = at[a]
            if b:
                end = at[b]
                dist = abs(start % _D - end % _D) + abs(start // _D - end // _D)
                if dist > abs(a-b):
                    return False
                todo.append((abs(a-b)-dist, a, b))
            else:
                todo.append((20, a, b))
        todo.sort()
        plan = []
        for _, a, b in todo:
            step = 1 if b>a else -1
            for i in range(a+step, b, step):
                plan.append((i, i-step, _BALL[abs(i-b)][at[b]] if b else -1))

        def fill(k, used):
            if k == len(plan):
                return True
            i, prev, limit = plan[k]
            options = _NEAR[at[prev]] & limit & ~used
            while options:
                bit = options & -options
                options ^= bit
                at[i] = bit.bit_length()-1
                if fill(k+1, used | bit):
                    return True
            return False

        return fill(0, used)


    def _check(at, H):
        if len(set(at[1:])) != 100 or sum(_BIT[at[i]] for i in _H) != H:
            raise AssertionError("inconsistent placement")
        if any(not (_NEAR[at[i-1]] & _BIT[at[i]]) for i in range(2, 101)):
            raise AssertionError("disconnected placement")
        return ''.join(_DIR[at[i]-at[i-1]] for i in range(2, 101))


    def place(rows):
        """Return an exact S100b walk on the prescribed H sites or None."""
        H = 0
        for y, row in enumerate(rows):
            x = index(row)
            if not 0 <= x < 2048 or y >= 17:
                raise ValueError('rows must fit within 17 rows and 11 columns')
            H |= x << (_OFFSET + y*_D)
        if H.bit_count() != 56 or (H & _E).bit_count() != 28:
            return None
        l, r, u, d = H << 1, H >> 1, H << _D, H >> _D
        two = (l & r) | (u & d) | ((l | r) & (u | d))
        three = (l & r & (u | d)) | (u & d & (l | r))
        interior = l & r & u & d & H
        X = two & ~H
        xe, xo = (X & _E).bit_count(), (X & _O).bit_count()
        se, so = 13-(interior & _E).bit_count(), 13-(interior & _O).bit_count()
        if xe < 4 or xo < 4 or se < 0 or so < 0:
            return None
        req = X & ((_E if xe == 4 else 0) | (_O if xo == 4 else 0))
        forced = req & ~three
        if H & _two(forced):
            return None
        # Both H neighbors of every required degree-two Q have to bond to it.
        # No H in this sequence bonds to two Q.
        locked = H & _near(forced)
        plain = H & ~locked & (interior | (_E if se else 0) | (_O if so else 0))
        regular = H & ~locked & ~interior
        # H adjacent to a Q along the walk. Those also touching a second
        # P (positions 59, 84, 87) need two distinct open neighbors.
        edge = H & _near(X)
        solo = edge & ~three
        # A Q is a singleton P between two H. In QHHQ the H must be
        # neighbors in edge. Only Q88 is absent from every QHHQ.
        pair = edge & _near(edge)
        qpair = X & _near(pair)
        middle = X & _two(pair)
        if not middle or solo.bit_count() < 3 or qpair.bit_count() < 7:
            return None
        # Every two-P bridge cell is adjacent to H and to its partner.
        free = ~H & ~req
        bridge = free & (l | r | u | d) & _near(free)
        # A pair of ordinary P can only occupy bridge cells. Each H
        # next to a longer ordinary run still needs one such cell at its end.
        regular &= _near(bridge)
        solo &= _near(bridge)
        # A plain H next to another plain H, next to both a regular
        # and a Q-adjacent H, or next to two distinct plain H.
        double = plain & _near(plain)
        mixed = plain & _near(edge) & _near(regular) & _two(edge|regular)
        along = double & _two(plain)
        flank = edge & _near(mixed)
        outer = edge & _near(double)
        entry = regular & _near(mixed)
        side = regular & _near(double)
        tail = regular & _near(regular)
        # The two P between 84 and 87 each touch a solo H.
        bridge_s = bridge & _near(solo)
        short = solo & _near(bridge_s & _near(bridge_s))
        dom = [0]*101
        dom[4] = dom[5] = tail
        for i in (8, 11, 27, 36, 41, 44, 49, 74, 98):
            dom[i] = side
        for i in (9, 10, 25, 26, 37, 40, 45, 48, 65, 73, 99, 100):
            dom[i] = double
        for i in (38, 39, 46, 47, 66, 67, 68, 69, 70, 71, 72):
            dom[i] = along
        dom[14] = dom[77] = dom[91] = entry
        dom[15] = dom[78] = dom[90] = mixed
        dom[16] = dom[79] = dom[89] = flank
        dom[24] = dom[64] = outer
        for i in (18, 19, 21, 22, 61, 62, 81, 82):
            dom[i] = pair
        dom[59] = solo
        dom[84] = dom[87] = short
        dom[17] = dom[80] = qpair & _near(flank) & _two(pair|flank)
        dom[20] = middle
        dom[23] = dom[63] = qpair & _near(outer) & _two(pair|outer)
        dom[60] = qpair & _near(solo) & _two(pair|solo)
        dom[83] = qpair & _near(short) & _two(pair|short)
        dom[88] = X & _near(short) & _near(flank) & _two(short|flank)
        for i in (6, 7, 12, 13, 42, 43, 75, 76, 85, 86):
            dom[i] = bridge
        # All sites are distinct. A color has exactly 13 H without a P
        # neighbor along the chain. Interior H use that quota first.
        at = [0]*101
        slip = [se, so]

        def dfs(k, used):
            if k == 24:
                if not dom[20]&colors[0]&~used:return False
                rem=H&~used
                if rem&~(_near(rem)|_NEAR[at[64]]|_NEAR[at[74]]):return False
            if k == 33:
                rem=H&~used
                if rem&~(plain|regular):return False
                av=rem|_BIT[at[16]]|_BIT[at[24]]|_BIT[at[64]]|_BIT[at[74]]
                if rem&~_near(av):return False
                end=rem&~_two(av)&~regular
                if end and (end&(end-1) or not end&colors[0]):return False
            if k == 48:
                rem=H&~used
                if rem&~(side|double):return False
                av=rem|_BIT[at[64]]|_BIT[at[74]]
                if rem&~_near(av):return False
                end=rem&~_two(av)&~side
                if end and (end&(end-1) or not end&colors[0]):return False
            if k == 74:
                return _finish(at, used)
            i, prev, other, limit, charge = _PLAN[k]
            opts = dom[i] & ~used
            if prev:
                opts &= _NEAR[at[prev]]
            else:
                opts &= colors[i&1]
            if other:
                opts &= limit[at[other]]
            while opts:
                bit = opts & -opts
                opts ^= bit
                site = at[i] = bit.bit_length()-1
                if charge and not bit & interior:
                    c = site & 1
                    if not slip[c]:
                        continue
                    slip[c] -= 1
                    if dfs(k+1, used|bit):
                        return True
                    slip[c] += 1
                elif dfs(k+1, used|bit):
                    return True
            return False

        # A fixed parity phase must have room for the four Q of each color.
        qe = dom[20] | dom[60] | dom[80] | dom[88]
        qo = dom[17] | dom[23] | dom[63] | dom[83]
        for colors in ((_E, _O), (_O, _E)):
            even, odd = colors
            if not (dom[20] & even and dom[60] & even and dom[80] & even and
                    dom[88] & even and dom[17] & odd and dom[83] & odd):
                continue
            if (qe & even).bit_count() < 4 or (qo & odd).bit_count() < 4:
                continue
            if (dom[23] & odd).bit_count() < 2 or req & ~((qe & even) | (qo & odd)):
                continue
            if dfs(0, 0):
                return _check(at, H)
        return None
    return place

place = _make_place()


def check_walk():
    x = y = 0
    sites=[]
    for i,letter in enumerate(S100B):
        if letter=='H':
            sites.append((x,y))
        if i < 99:
            c = WALK50[i]
            x += (c=='R')-(c=='L')
            y += (c=='U')-(c=='D')
    for t in range(8):
        board=np.zeros((17,1),np.uint16)
        a,b=zip(*[(u*(1-2*(t&1)),v*(1-(t&2))) for u,v in sites])
        if t&4:a,b=b,a
        for x,y in zip(a,b):
            board[y-min(b),0]|=1<<(x-min(a))
        assert preliminary(board).tolist()==[0]
        assert late(board).tolist()==[0]
        answer=place(board[:,0].tolist())
        assert answer and walk(S100B,answer)==50
    print('Witness passed all eight orientations',flush=True)

def check_boards(boards,label,expected):
    start=time.process_time()
    seen=intermediate=final=queued=0
    pending=[]
    def finish():
        nonlocal queued,final
        z=np.ascontiguousarray(np.concatenate(pending,axis=1))
        pending.clear()
        queued=0
        ids=late(z)
        for k in ids:
            board=z[:,k].tolist()
            result=place(board)
            if result:
                raise AssertionError(('Possible counterexample',board,result,walk(S100B,result)))
        final+=len(ids)
    for block,b in enumerate(boards):
        seen+=b.shape[1]
        ids=preliminary(b[:11] if label=='square' else b)
        if len(ids):
            pending.append(np.take(b,ids,axis=1))
            intermediate+=len(ids)
            queued+=len(ids)
            if queued>=262144:
                finish()
        if block%5000==0:
            print(label,seen,intermediate,final,'cpu',round(time.process_time()-start,3),flush=True)
    if pending:
        finish()
    if expected is not None:
        assert seen==expected,(seen,expected)
    print(label,'done',seen,intermediate,final,'cpu',round(time.process_time()-start,3),flush=True)
    return seen,intermediate,final

def _build_seams(store):
    W=10
    M=1<<W
    N=56
    MAXA=55
    P=22
    Q=8
    options=lens=even=odd=ix=None
    a=np.arange(M,dtype=np.int32)
    rev=np.asarray([int(format(int(i),f'0{W}b')[::-1],2)for i in a],dtype=np.int32)
    pc=np.asarray([int(i).bit_count()for i in a],np.uint8)

    # x is the preceding row, y the new row. Read rows with the low bit on the left.
    # t tracks uncertain sites in y. For H, these have three known H neighbors.
    # For non-H, these have one known H neighbor. Exactly known candidates are ready.
    # A pair (y,t) and its reflection share a state. The low bit of Z records the flip.

    def setup():
        x=a[:,None];y=a[None,:]
        l=(y<<1)&(M-1);r=y>>1
        ready=~y&((l&r)|(x&(l|r)))
        t=(x&y&l&r)|(~y&(l|r|x)&~ready)
        k=y*M+t;r=rev[y]*M+rev[t]
        both=np.minimum(k,r)
        cost=pc[y&~x]+pc[y&~(y<<1)]
        states,where=np.unique(both,return_inverse=True)
        z=where.reshape((M,M)).astype(np.int32)*2+(r<k)
        cost[0,0]=77
        area=np.zeros((W+1,P+1),np.uint8)
        for k in range(W+1):
            for d in range(P+1):area[k,d]=max(j*min(W,k+d-j)for j in range(d+1))
        md=np.asarray([[np.searchsorted(area[k],n)for n in range(N+1)]for k in range(W+1)],np.uint8)
        return states//M,states%M,z.ravel(),ready.astype(np.int32).ravel(),cost,md
    X,T,Z,R,C,D=setup();S=len(X);F=int(np.argmax(X>0))


    # Pre-sort new rows by feasibility threshold, for each x. If j more nonempty
    # rows follow y, the remaining budget d permits at most d-j new vertical runs.
    # D[k,m] is a lower bound on d when k sites in y must accommodate m future H.

    def order(n):
        art=np.where(pc<=n,D[pc,n-pc.astype(np.int32)],77).astype(np.uint8)
        cost=C+art
        idx=np.argsort(cost,kind='stable').astype(np.int32)
        count=np.bincount((a[:,None]*256+cost).ravel(),minlength=M*256).reshape(M,256)[:,:P+1]
        return (idx+a[:,None]*M).ravel(),np.cumsum(count.T,axis=0,dtype=np.int32)

    def arcs(v,idx,L):
        L=L[X[v]]
        v=v[L>0];L=L[L>0]
        if len(v)==0:return
        for k in range(0,len(v),4096):
            b=v[k:k+4096];l=L[k:k+4096]
            offset=l.cumsum(dtype=np.int32)-l
            row=np.repeat(np.arange(len(b),dtype=np.int32),l)
            j=idx[np.arange(len(row),dtype=np.int32)+(X[b]*M-offset)[row]]
            d=C.ravel()[j]
            y=j&(M-1)
            yield b,row,j,d,y,offset

    # Reachability is acyclic. A nonempty y decreases the residual population n.
    # An empty y preserves n but forces the next y to be nonempty. Within each
    # (n,d) bucket, x!=0 is therefore processed first in forward order.

    def reach():
        V=np.zeros((N+1,P+1,S),np.bool_)
        V[N,P,0]=True

        for n in range(N,0,-1):
            ds=np.nonzero(V[n].any(axis=1))[0]
            if len(ds)==0:continue
            oi,ns=order(n)
            for d in ds:
                u=V[n,d]
                for f,t in ((F,S),(0,F)):
                    v=np.flatnonzero(u[f:t]).astype(np.int32)+f
                    for b,row,j,c,y,o in arcs(v,oi,ns[d]):
                        V[n-pc[y].astype(np.int32),d-c.astype(np.int32),Z[j]//2]=True



        return V

    # Uncolored lower bound. Column j gives the minimum number of future H
    # interiors subject to j additional possible Q sites. Values >=63 mean
    # impossible, and 63 + 56 < 256 leaves an exact uint8 bound at every step.

    def costs(V):
        idx=np.zeros(V.shape,np.int32)
        idx[V]=np.arange(V.sum(),dtype=np.int32)+1
        U=np.full((int(V.sum())+1,Q+1),63,np.uint8);U[idx[0][V[0]],0]=0
        qrange=np.arange(Q+1,dtype=np.int32)[None,:]
        for n in range(1,N+1):
            ds=np.nonzero(V[n].any(axis=1))[0]
            if len(ds)==0:continue
            oi,ns=order(n)
            for d in ds:
                u=V[n,d]
                for f,t in ((0,F),(F,S)):
                    v=np.flatnonzero(u[f:t]).astype(np.int32)+f
                    for b,row,j,c,y,o in arcs(v,oi,ns[d]):
                        assert o[-1]<len(row)
                        ch=idx[n-pc[y].astype(np.int32),d-c.astype(np.int32),Z[j]//2]
                        x=j>>W;t0=T[b][row]&y
                        dc=pc[R[j]]+pc[t0&~x];di=pc[t0&x]
                        ru=U[ch[:,None],np.maximum(0,qrange-dc[:,None])]+di[:,None]
                        U[idx[n,d,b]]=np.minimum.reduceat(ru,o,axis=0)


        return idx,U

    def buildtables():
        nonlocal options,lens,even,odd,ix
        area=np.zeros((W+1,23),np.int16)
        for b in range(23):
            for j in range(b+1):area[:,b]=np.maximum(area[:,b],j*np.minimum(W,np.arange(W+1)+b-j))
        area=area[pc]
        c=pc[a]+pc[a&~(a<<1)]
        y=a[None,:]
        C16=C.astype(np.int16)
        options=np.empty((18,M,M),np.int32)
        lens=np.empty((18,M,57),np.uint16)
        for p in range(18):
            need=56-pc.astype(np.int16)-area[y,np.maximum(22-p-C16,0)]
            need[2*(p+C16)>22+c]=57
            need=np.maximum(need,0)
            options[p]=np.argsort(need,kind='stable').astype(np.int32)+a[:,None]*M
            lens[p]=np.bincount((need+a[:,None]*64).ravel(),minlength=M*64).reshape(M,64)[:,:57].cumsum(1)
        options=options.ravel();lens=lens.reshape(-1,57)
        even=pc[a&0x555];odd=pc[a&0xaaa]
        ix=np.arange(180_000,dtype=np.int32)


    def children(b,idx,U,start=False):
        # x is previous row at column 7, a and e counts. Orientation is physical.
        A,E,p,q,r,i,j,x=b[:8]
        k=p.astype(np.int32)*M+x
        L=lens[k,A]
        n=L.cumsum(dtype=np.int32)
        if not n[-1]:return
        h=0
        while h<len(n):
            base=0 if h==0 else n[h-1]
            z=np.searchsorted(n,base+len(ix),'right')
            assert z>h
            row=np.repeat(np.arange(h,z,dtype=np.int32),L[h:z])
            args=ix[:len(row)]+(k[row]*M-(n[row]-L[row]-base))
            h=z
            t=options[args]
            y=t&(M-1);x0=x[row]
            a0=A[row];aa=a0+pc[y];ee=a0-E[row]+even[y]
            pp=p[row]+C.ravel()[t]
            prev=b[8,row]
            l=(x0<<1)&(M-1); rr=x0>>1
            f=x0&l&rr&prev&y
            g=~x0&(l^rr^prev)&~(l&rr&prev)&y
            yq=R[t]
            qi=r[row]+even[yq]+odd[g]
            ri=q[row]+odd[yq]+even[g]
            ii=j[row]+odd[f];ji=i[row]+even[f]
            id0=idx[56-np.minimum(aa,56),22-pp,Z[t]>>1]
            qneed=(4-np.minimum(qi,4))+(4-np.minimum(ri,4))
            keep=(aa<=MAXA)&(ee<=28)&(aa-ee<=28)&(ii<=13)&(ji<=13)&(U[id0,qneed]+ii+ji<=26)
            if start:keep&=y<=rev[y]
            ids=np.flatnonzero(keep)
            if not len(ids):continue
            out=np.empty((len(b)+1,len(ids)),np.uint16)
            for u,v in enumerate((aa,ee,pp,qi,ri,ii,ji,y)):out[u]=v[ids]
            out[8:]=b[7:,row[ids]]
            yield out

    def add(n,b):
        assert 1<=n<=10 and len(b)==8+n
        # A D=22 row is a center row. Vertical orientation assigns it to
        # the side which has the larger remaining H population.
        x=b[7]
        d=2*b[2]-pc[x]-pc[x&~(x<<1)]
        keep=(d<22)|(2*b[0]>=56+pc[x])
        if not keep.any():return
        b=b[:,keep]
        key=(b[0]<<5)|b[1]
        order=np.argsort(key,kind="stable")
        key=key[order]
        rows=b[7:7+n]
        code=rows[min(n,6)-1].astype(np.uint64)
        for j in range(min(n,6)-2,-1,-1):
            code=(code<<10)|rows[j]
        code=code[order]
        tail=rows[6:,order] if n>6 else None
        # The leading outer row is at index n-1. If it is palindromic
        # both orientations remain in the traversal, so do not mirror again.
        extra=(rows[-1]!=rev[rows[-1]])[order]
        starts=np.r_[0,np.flatnonzero(key[1:]!=key[:-1])+1,len(key)]
        amounts=np.add.reduceat(extra,starts[:-1],dtype=np.int32)
        for lo,hi,ex in zip(starts,starts[1:],amounts):
            k=int(key[lo]);a,e=k>>5,k&31
            dst=store.part.setdefault((a,e,n),[])
            dst.append((code[lo:hi],tail[:,lo:hi] if tail is not None else None))
            store.num[a,e,0]+=hi-lo
            store.num[a,a-e,1]+=ex

    def visit(n,b):
        add(n,b)
        for child in children(b,idx,U):
            visit(n+1,child)

    assert __debug__ and S<65536 and X[0]==T[0]==0
    V=reach()
    idx,U=costs(V)
    del V
    buildtables()
    store.rev=rev.astype(np.uint16)
    # The extra zero row at the far end represents the empty exterior.
    for child in children(np.zeros((9,1),np.uint16),idx,U,True):
        visit(1,child[:-1])
    del visit  # release the recursive closure and its dynamic-programming tables


class SeamStore:
    """Store halves by (population, seam-local even count).

    load(A,E,top) returns fresh uint16 rows [A,E,p,X0,X1,I0,I1,
    h0,h1,...,h9]. The first board row h0 is adjacent to the join.
    All trailing board rows beyond the outermost occupied row are zero.
    E, X0 and I0 count sites where (row index + bit position) is even.
    With top=True, retain only halves with the reflected outer row no smaller.
    In this variant the outer-row restriction is placed on the lower half.
    """
    def __init__(self):
        self.part={}
        self.num=np.zeros((57,29,2),np.int64)
        _build_seams(self)


    def keys(self):
        a,e=np.nonzero(self.num.sum(2))
        return [(int(x),int(y)) for x,y in zip(a,e)]

    @staticmethod
    def _unpack(rows,out,A,E):
        n=len(rows)
        # A reflected half gets its own parity labels here.
        p=np.zeros(rows.shape[1],np.uint16)
        counts=np.zeros((4,rows.shape[1]),np.uint16)
        for k,x in enumerate(rows):
            above=np.uint16(0) if not k else rows[k-1]
            below=np.uint16(0) if k+1==n else rows[k+1]
            l=x<<1
            r=x>>1
            p+=np.bitwise_count(x&~l)+np.bitwise_count(x&~above)
            q=~x&((l&r)|(above&below)|((l|r)&(above|below)))
            i=x&l&r&above&below
            counts[k&1]+=np.bitwise_count(q&0x155)
            counts[1-(k&1)]+=np.bitwise_count(q&0x2aa)
            counts[2+(k&1)]+=np.bitwise_count(i&0x155)
            counts[3-(k&1)]+=np.bitwise_count(i&0x2aa)
        out[:,0]=A
        out[:,1]=E
        out[:,2]=p
        out[:,3:7]=counts.T
        out[:,7:7+n]=rows.T
        out[:,7+n:]=0

    def load(self,A,E,top=False):
        if not (0<=A<=56 and 0<=E<=28 and 0<=A-E<=28):
            return np.empty((0,17),np.uint16)
        size=int(self.num[A,E,0])+(0 if top else int(self.num[A,E,1]))
        out=np.empty((size,17),np.uint16)
        pos=0
        for mirror in range(1 if top else 2):
            e=A-E if mirror else E
            for n in range(1,11):
                parts=self.part.get((A,e,n))
                if not parts:continue
                code=np.concatenate([p[0] for p in parts])
                tail=np.concatenate([p[1] for p in parts],axis=1) if n>6 else None
                for lo in range(0,len(code),131072):
                    hi=min(len(code),lo+131072)
                    rows=np.empty((n,hi-lo),np.uint16)
                    chunk=code[lo:hi]
                    for k in range(min(n,6)):
                        rows[k]=(chunk>>(10*k))&1023
                    if n>6:rows[6:]=tail[:,lo:hi]
                    if mirror:
                        select=rows[-1]!=self.rev[rows[-1]]
                        rows=self.rev[rows[:,select]].T.copy().T
                    end=pos+rows.shape[1]
                    self._unpack(rows,out[pos:end],A,E)
                    pos=end
        assert pos==size
        return out



# Select one vertical orientation by population, require column zero,
# and compute exact occupancy unions and demands within the relaxation.
pc=np.bitwise_count
def expand(l):
    assert l.min(initial=0)>=0 and l.sum(dtype=np.int64)<2**31
    ends=l.cumsum(dtype=np.int32)
    rows=np.repeat(np.arange(len(l),dtype=np.int32),l)
    sub=np.arange(len(rows),dtype=np.int32)-(ends-l)[rows]
    return rows,sub
def prepare(b,top):
    p,q,r,i,j,x,a=b[:,2:9].T
    l=(x<<1)&1023; u=x>>1
    t=(a&l&u&x)|(~x&(a^l^u)&~(a&l&u))
    reached=np.bitwise_or.reduce(b[:,7:],axis=1)&1
    sig=(p.astype(np.uint64)<<1)|reached
    for bits,v in ((10,x),(10,t),(5,q),(5,r),(5,i),(5,j)):
        sig<<=bits;sig|=v
    order=np.argsort(sig,kind='stable').astype(np.int32)
    s=sig[order];del sig
    o=np.r_[0,np.flatnonzero(s[1:]!=s[:-1])+1].astype(np.int32)
    k=np.diff(o,append=len(order)).astype(np.int32)
    s=s[o]
    group,pos,ln=np.unique(s>>30,return_index=True,return_counts=True)
    px=group.astype(np.int32)
    x=px&1023
    p=px>>11;left=(px>>10)&1
    v=s.astype(np.int32)
    t=(v>>20)&1023
    q=(v>>15)&31
    r=(v>>10)&31
    i=(v>>5)&31
    j=v&31
    if not top:q,r,i,j=r,q,j,i
    val=q+(r<<8)+((13-i)<<16)+((13-j)<<24)
    return x,p,pos.astype(np.int32),ln.astype(np.int32),t,val,k,o,order,left
def project(a,b,A,B,parity):
    x,p,o,k,t,v=A[:6]
    row,off=expand(k[a])
    index=o[a[row]]+off
    after=B[0][b[row]]&t[index]
    xx=x[a[row]]
    g=after&~xx;h=after&xx
    val=v[index]+pc(g&parity).astype(np.int32)+(pc(g&(1023-parity)).astype(np.int32)<<8)-(pc(h&parity).astype(np.int32)<<16)-(pc(h&(1023-parity)).astype(np.int32)<<24)
    pos=(val.view(np.uint32)&np.uint32(0x80808080))==0
    lengths=np.bincount(row[pos],minlength=len(a)).astype(np.int32)
    return lengths,index[pos],val[pos]
# Partition each adjusted subgroup by the zero pattern of full unused X
# and interior allowances. Both partners store this key in upper colors.
SLOTS=4
class Hist:
    def __init__(self,g):
        n=len(g[5])*SLOTS
        assert n<2**31
        self.masks=np.zeros(n,np.uint64)
        self.slack=np.zeros((4,n),np.uint8)
    def record(self,side,opp,bins,partners,slack,slot,left):
        # entries are (adjusted group, slack class)
        assert SLOTS*len(side[1])<2**31
        key=bins*SLOTS+slot
        width=SLOTS*len(side[1])
        seen=np.zeros(width,np.uint64)
        np.bitwise_or.at(seen,key,opp[6][partners])
        live=np.flatnonzero(seen).astype(np.int32)
        # All signature members of a live adjusted subgroup participate.
        lengths=np.bincount(side[4],minlength=len(side[1])).astype(np.int32)
        base=lengths.cumsum(dtype=np.int32)-lengths
        parent=live//SLOTS
        row,within=expand(lengths[parent])
        sig=side[3][base[parent][row]+within]*SLOTS+(live%SLOTS)[row]
        np.bitwise_or.at(self.masks,sig,seen[live][row])
        for j in range(4):
            cap=np.zeros(width,np.uint8)
            np.maximum.at(cap,key,((slack>>(8*j))&255).astype(np.uint8))
            np.maximum.at(self.slack[j if left else (j^1)],sig,cap[live][row])
        rename=np.empty(width,np.int32)
        rename[live]=np.arange(len(live),dtype=np.int32)
        return sig,row,len(live),rename[key]

def proj(a,b,A,B,parity):
    lens,index,v=project(a,b,A,B,parity)
    row=np.repeat(np.arange(len(a),dtype=np.int32),lens)
    if len(row)==0:return None
    k=(row.astype(np.uint64)<<32)|v.astype(np.uint32)
    order=np.argsort(k,kind='stable').astype(np.int32)
    k=k[order]
    start=np.r_[0,np.flatnonzero(k[1:]!=k[:-1])+1].astype(np.int32)
    u=k[start]
    groups=np.bincount((u>>32).astype(np.int32),minlength=len(a)).astype(np.int32)
    length=np.diff(start,append=len(k)).astype(np.int32)
    inv=np.repeat(np.arange(len(start),dtype=np.int32),length)
    idx=index[order]
    wt=np.add.reduceat(A[6][idx],start,dtype=np.int64)
    actual=a[row[order]]
    facing=B[0][b[row[order]]]
    x=A[0][actual].astype(np.uint64)
    t=A[4][idx].astype(np.uint64)
    add=facing.astype(np.uint64)&t
    interior=x&add
    possible=~x&(add|((~t)&((x<<1)|(x>>1))))&1023
    fields=x|((1023-x)<<10)|(possible<<20)|(interior<<30)
    flags=np.bitwise_or.reduceat(fields,start)
    return groups,u.astype(np.int32),wt,idx,inv,None,flags
def census(L,R,A,saved=None):
    x,p,o,k,t,v,m=L[:7]
    y,h,u,z,w,j,n=R[:7]
    e=2*p-pc(x)-pc(x&~(x<<1))
    f=2*h-pc(y)-pc(y&~(y<<1))
    G=Hist(L);H=Hist(R)
    work=np.zeros(7,np.int64)
    for offset in range(0,len(x),500):
        cost=p[offset:offset+500,None]+h[None,:]-pc(x[offset:offset+500,None]&y[None,:])
        tt=slice(offset,offset+500)
        ok=(cost<=22)&(e[tt,None]<=cost)&(f[None,:]<cost)
        ok&=(e[tt,None]<cost)|(2*A>=56+pc(x[tt,None]))
        ok&=((L[9][tt,None]|R[9][None,:])!=0)
        a,b=np.where(ok)
        a=a.astype(np.int32)+offset;b=b.astype(np.int32)
        bound=(k[a].astype(np.int64)*z[b]).cumsum()
        stop=0
        while stop<len(a):
            lo=stop
            stop=max(lo+1,int(np.searchsorted(bound,(bound[lo-1] if lo else 0)+1350000,side='right')))
            ar=a[lo:stop];br=b[lo:stop]
            g=proj(ar,br,L,R,0x155);h0=proj(br,ar,R,L,0x2aa)
            if g is None or h0 is None:continue
            l1,b1,w1=g[:3]
            l2,b2,w2=h0[:3]
            products=l1.astype(np.int64)*l2
            assert products.sum() < 2**31 and products.max(initial=0) < 2**31
            row,off=expand(products.astype(np.int32))
            if not len(row):continue
            ia=(l1.cumsum(dtype=np.int32)-l1)[row]+off//l2[row]
            ib=(l2.cumsum(dtype=np.int32)-l2)[row]+off%l2[row]
            total=b1[ia]+b2[ib]
            keep=((total.view(np.uint32)+np.uint32(0x73737c7c))&np.uint32(0x80808080))==np.uint32(0x80808080)
            ga=ia[keep];gb=ib[keep]
            a0=np.bincount(ga,minlength=len(b1))>0;b0=np.bincount(gb,minlength=len(b2))>0
            if not len(ga):
                work[1]+=len(keep)
                continue
            slack=total[keep]-np.int32(0x0d0d0404)
            slot=((slack&255)>0).astype(np.int32)+2*((slack&0xff00)>0)
            sg=G.record(g,h0,ga,gb,slack,slot,True)
            sh=H.record(h0,g,gb,ga,slack,slot,False)
            saved.append((sg,sh,slack))
            work += [len(ga),len(keep),w1[ga]@w2[gb],w1[ga].sum(),w2[gb].sum(),w1[a0].sum(),w2[b0].sum()]
    return G,H,work


def buckets(a=None,e=None):
    """Yield (A,E,upper,lower) in canonical groups. Rows are [:,7:] nearest to seam first."""
    d=SeamStore()
    assert int(d.num.sum())==77585146
    for n,k in d.keys():
        if n<28 or a is not None and n!=a or e is not None and k!=e:continue
        lower=d.load(56-n,28+k-n,True)
        if not len(lower):continue
        x=lower[:,7];p=lower[:,2]
        ok=2*p-pc(x)-pc(x&~(x<<1))<22
        if not ok.any():continue
        lower=lower[ok]
        del x,p,ok
        upper=d.load(n,k,False)
        if len(upper):yield n,k,upper,lower
        del upper,lower

def _groups(S,F,b,score,pre):
    # A signature may occur in more than one class but is scored only
    # once within any class. Row ids reunite each selected occurrence
    # with its original half. Empty groups have zero eligible length.
    keys=np.flatnonzero(F.masks).astype(np.int32)
    if not len(keys):return None
    row,within=expand(S[6][keys//SLOTS])
    source=S[8][(S[7][keys//SLOTS])[row]+within]
    keys=keys[row]
    del row,within
    ids=np.empty(len(keys),np.int32)
    accepted=np.empty(len(keys),np.int32)
    charges=None
    pos=0
    for start in range(0,len(keys),16384):
        i=source[start:start+16384];ss=keys[start:start+16384]
        word=F.masks[ss]
        up,empty,x0,i0=(((word>>j)&1023).astype(np.uint16) for j in (0,10,20,30))
        h=b[i,7:].T.copy()
        ok,c=score(h,1023-empty,up,x0,i0,F.slack[:,ss].astype(np.int8),pre)
        assert ok.dtype==np.bool_ and ok.shape==(len(i),)
        assert c.dtype==np.int8 and c.ndim==2 and c.shape[1]==len(i)
        if charges is None:charges=np.empty((len(keys),len(c)),np.int8)
        take=np.flatnonzero(ok)
        hi=pos+len(take)
        ids[pos:hi]=i[take]
        charges[pos:hi]=c.T[take]
        accepted[pos:hi]=ss[take]
        pos=hi
    if not pos:return None
    lengths=np.bincount(accepted[:pos],minlength=len(F.masks)).astype(np.int32)
    return lengths.cumsum(dtype=np.int32)-lengths,lengths,ids[:pos],charges[:pos]

def _members(s,meta):
    idx,inv,m,ar=s
    off,cnt,ids,charges=meta
    n=cnt[idx]
    total=np.bincount(inv,weights=n,minlength=m).astype(np.int32)
    return total[ar],total.cumsum(dtype=np.int32)[ar]-total[ar],off[idx],n



def n(mask):
    return np.bitwise_count(mask).sum(0,dtype=np.int8)
def paircount(mask,e):
    return n(mask&e),n(mask&~e)
def neigh(h,opp=0):
    z=(h<<1)|(h>>1)
    z[1:]|=h[:-1];z[:-1]|=h[1:];z[0]|=opp
    return z
def degree(h,opp=0):
    l,r=h<<1,h>>1
    u=np.empty_like(h);d=np.empty_like(h)
    u[0]=opp;u[1:]=h[:-1]
    d[-1]=0;d[:-1]=h[1:]
    a,b=l&r,u&d
    e,f=l|r,u|d
    return a|b|(e&f),(a&f)|(b&e),a&b
def two(h,opp=0):
    l,r=h<<1,h>>1
    u=np.empty_like(h);d=np.empty_like(h)
    u[0]=opp;u[1:]=h[:-1]
    d[-1]=0;d[:-1]=h[1:]
    return (l&r)|(u&d)|((l|r)&(u|d))
def select(e,a,b):
    return a*e|b*~e

def score(h,lo,up,x0,i0,slack,pre):
    # local color zero is the parity of the low bit of the seam row
    h=h<<2
    lo=lo<<2; up=up<<2; x0=x0<<2; i0=i0<<2
    e=np.array([0x5555,0xaaaa]*10,np.uint16)[:len(h),None]
    qe,qo,se,so=slack.astype(np.int8,copy=False)
    xl,y,il=degree(h,lo)
    xl&=~h;il&=h
    x=xl.copy();hi=il.copy();yh=y.copy()
    r=h[0];l=r<<1;v=r>>1;d=h[1];u=up
    x[0]=~r&((l&v)|(d&u)|((l|v)&(d|u)))
    hi[0]=r&l&v&d&u
    yh[0]=(l&v&(d|u))|(d&u&(l|v))
    rigid=h&y&~hi
    tr2,tr,qq=degree(rigid)
    tr&=~h;qq&=~h
    ne,no=paircount(tr,e)
    ce,co=paircount(qq,e)
    be,bo=no+co,ne+ce
    de=se-be;do=so-bo
    v=h&~(hi|neigh(hi|x,i0|x0))
    z=v&~neigh(v,up)
    ok=(de>=0)&(do>=0)&(n((v&e)|z)<=1+se+so)&(n((v&~e)|z)<=1+se+so)
    conflict=h&two(xl&~yh)
    cf,cg=paircount(conflict,e)
    ok&=(cg<=2*qe)&(cf<=2*qo)
    idx=np.flatnonzero(ok)
    if not len(idx):
        return ok,np.zeros((10,len(ok)),np.int8)
    qe,qo,se,so,be,bo,de,do,up,lo,x0,i0=(a.take(idx)for a in (qe,qo,se,so,be,bo,de,do,up,lo,x0,i0))
    h,x,y,xl,hi,yh,il,tr2,tr,rigid=(a.take(idx,axis=1)for a in (h,x,y,xl,hi,yh,il,tr2,tr,rigid))
    sat=select(e,do<=0,de<=0)
    qs=tr2&~h&sat
    req=(xl&select(e,qe<=0,qo<=0))|qs
    must=h&neigh(req&~yh)
    b=h&~il
    pl=hi|(h&select(e,de>0,do>0))|(rigid&neigh(tr,~lo))
    pl&=~must
    nh=lambda a:neigh(a,up)
    nq=lambda a:neigh(a,x0)
    def nf(a):
        z=neigh(a,~lo);z[-1]=65535
        return z
    free=~(h|req)
    prep=free&nf(free)
    safe=prep&~(sat&neigh(rigid))
    Q=x&~qs
    N=b&((yh&nq(x))|nq(Q))
    d=N&nh(N)
    ns=nf(safe)
    s=N&~y&ns
    P=b&~must&nf(prep)&(yh|ns)
    def pair(a,b):
        return nh(a)&nh(b)&two(a|b,up)
    mid=pl&pair(P,N)
    j=N&nh(mid)
    k=N&nh(pl&nh(pl))
    nd=nh(d);nj=nh(j);ns=nh(s)
    q17=x&nd&nj&two(d|j,up)
    q20=x&two(d,up)
    q23=x&nd&nh(k)&two(d|k,up)
    q60=Q&ns&nd&two(s|d,up)
    q88=Q&ns&nj&two(s|j,up)
    bi=s&nq(q60); ui=s&nq(q88)
    t=safe&nh(bi); r=safe&nh(ui)
    t[-1]|=safe[-1];r[-1]|=safe[-1]
    bi&=nf(t&nf(r))
    ui&=nf(r&nf(t))
    q83=q60&nh(bi)
    q88&=nh(ui)
    df=d&nq(q17|q23)
    q20&=two(d&nh(df),up)
    def triple(a):
        return nh(d&nh(d&nq(a)))
    support=triple(q20)
    q80=q17&triple(q83)
    q63=q23&triple(q60)
    q17&=support
    q23&=support
    q60&=triple(q63)
    q83&=triple(q80)
    qa=q17|q20|q23|q60|q80|q63|q83
    q=qa|q88
    d&=nq(qa);d&=nh(d)
    s&=nq(q60|q83|q88)
    j&=nq(q17|q80|q88)
    k&=nq(q23|q63)
    possible=d|s|j|k
    dt=two(d,up)
    qa&=pair(d,j|k|s)|dt
    q20&=dt
    q&=qa|pair(ui,j)
    q&=~(~yh&neigh(h&~possible))
    denied=xl&~q
    conflict=h&two(q&xl&~yh)
    cf,cg=paircount(conflict,e)
    ce,co=paircount(denied,e)
    xe=ce+((cg+1)>>1);xo=co+((cf+1)>>1)
    w=h&~(hi|neigh(hi,i0)|d|s)
    we,wo=paircount(w,e)
    v=w&~j
    z=v&~nh(v)
    ve=n((v&e)|z);vo=n((v&~e)|z)
    pp=P&nh(P)
    bad=h&~(pl|nh(pl)|d|s|pp)
    valid=(np.bitwise_or.reduce(bad|(must&~possible)|(req&~q),axis=0)==0)
    valid&=(qe>=xe)&(qo>=xo)&(de>=0)&(do>=0)&(ve<=1+se+so)&(vo<=1+se+so)
    valid&=(we<=1+se+2*so)&(wo<=1+so+2*se)
    a=n(qa&q);m=n(q20&q)
    result=np.zeros((10,len(ok)),np.int8)
    result[:,idx]=np.stack((xe,xo,be,bo,we,wo,ve,vo,a,m))
    ok[idx]=valid
    return ok,result

def pack10(ch):
    v=ch[-1].astype(np.uint64)
    for k in range(len(ch)-2,-1,-1):
        v<<=6;v|=ch[k].astype(np.uint64)
    return v
def setup_side(group,lower):
    off,count,ids,c=group
    v=c[:10].copy(order='C')
    v[8]=7-np.minimum(v[8],7)
    v[9]=1-np.minimum(v[9],1)
    np.minimum(v,16,out=v)
    if lower:v=v[[1,0,3,2,5,4,7,6,8,9]]
    assert v.min()>=0
    return pack10(v)
def raw_pairs(top,bot,slack,stats,mirror=None):
    a,b=top[:2];g,h=bot[:2]
    xe,xo,se,so=slack
    assert (slack>=0).all() and (se+so<=7).all() and np.max(slack)<=7
    base=np.stack((xe,xo,se,so,1+se+2*so,1+so+2*se,1+se+so,1+se+so,np.full_like(xe,7),np.ones_like(xe)))
    budgets=pack10(32+base)
    mask=np.uint64(sum(32<<(6*i) for i in range(10)))
    packed=top[3].ndim==1
    if not packed:A=setup_side(top,False);B=setup_side(bot,True)
    else:A=top[3];B=bot[3]
    if mirror is not None:
        # Additional four-bit lane rejects an impossible lower reflection.
        budgets|=np.uint64(13<<60)
        mask|=np.uint64(8<<60)
        if not packed:
            A|=mirror[0][top[2]].astype(np.uint64)<<60
            B|=mirror[1][bot[2]].astype(np.uint64)<<60
    # Each family has a separate product of ragged slices.
    assert not packed or mirror is not None
    k=np.floor(np.log(b)*4).astype(np.int64)
    order=np.argsort((k<<32)-h)
    bins=np.bincount(k)
    ends=bins.cumsum()
    high=np.repeat(ends,bins)
    a,b,g,h,budgets=(x[order] for x in (a,b,g,h,budgets))
    if stats is not None:
        stats[0]+=len(b); stats[1]+=int(b.astype(np.int64)@h)
    mw=210000
    room=np.arange(int(max(b.max(),h.max())),dtype=np.int32)[None,:]
    # Last element is the padding sentinel for all ragged ranges.
    A=np.append(A,np.uint64(16));B=np.append(B,np.uint64(16))
    lo=0
    while lo<len(b):
        # Within a bin of upper lengths the lower lengths are nonincreasing.
        # This changes the grouping only and keeps all products.
        hi=int(high[lo])
        hi=min(hi,lo+max(1,mw//(int(b[lo:hi].max())*int(h[lo]))))
        def rect(start,length,v):
            n=length[lo:hi]
            off=room[:,:n.max()]
            ok=off<n[:,None]
            ids=start[lo:hi,None]+off
            return np.take(v,np.where(ok,ids,len(v)-1))
        left=rect(a,b,A);right=rect(g,h,B)
        step=max(1,mw//((hi-lo)*right.shape[1]))
        for j in range(0,left.shape[1],step):
            y=(budgets[lo:hi,None]-left[:,j:j+step])[:,:,None]-right[:,None,:]
            y&=mask
            v=np.flatnonzero(y==mask).astype(np.int32)
            if not len(v):continue
            q=v//y.shape[2];r=v-q*y.shape[2]
            z=q//y.shape[1];t=q-z*y.shape[1];z+=lo

            assert np.all((t+j<np.take(b,z))&(r<np.take(h,z)))
            i=np.take(a,z)+t+j;l=np.take(g,z)+r
            if stats is not None: stats[2]+=len(z)
            yield np.take(top[2],i),np.take(bot[2],l)
        lo=hi
def testpairs(upper,lower,score,families,stats,mirror):
    def mark(*w):
        stats[3]+=w[2]
        stats[5:]+=w
    for p,s,slack in families(upper,lower,score,mark,mirror):
        yield from raw_pairs(p,s,slack,stats,mirror)



def _emit(v,meta,keep):
    count,offset,o,n=v
    row,off=expand(n)
    ix=o[row]+off
    return offset[keep],count[keep],np.take(meta[2],ix),np.take(meta[3],ix) if meta[3].ndim==1 else meta[3][ix].T

def families(upper,lower,score,log=None,mirror=None):
    """Yield (gt,gb,slack). For each k in range(slack.shape[1]) the
    eligible subgroups on each side have offsets[k],counts[k] into ids and
    charges, where ids refers to rows in upper/lower. Charges are (C,N)
    int8 in local colors, or packed uint64 per index with a mirror table. Slack is (4,K) int8 in upper colors.
    """
    L=prepare(upper,True);R=prepare(lower,False)
    saved=[]
    G,H,work=census(L,R,int(upper[0,0]),saved)
    if log is not None:log(*work)
    if not work[0]:return
    gt=_groups(L,G,upper,score,True)
    if gt is None:return
    gb=_groups(R,H,lower,score,False)
    if gb is None:return
    del L,R,G,H
    if mirror is not None:
        def pack(gr,side):
            v=setup_side((*gr[:3],gr[3].T),side)
            v|=mirror[side][gr[2]].astype(np.uint64)<<60
            return (*gr[:3],v)
        gt=pack(gt,0)
        gb=pack(gb,1)
    for top,bot,sl in saved:
        a=_members(top,gt);b=_members(bot,gb)
        keep=(a[0]>0)&(b[0]>0)
        if not keep.any():continue
        slack=sl[keep].view(np.uint8).reshape(-1,4).T.view(np.int8) if np.little_endian else np.stack([(sl[keep]>>k)&255 for k in (0,8,16,24)]).astype(np.int8)
        yield _emit(a,gt,keep),_emit(b,gb,keep),slack






bw=np.array([k.bit_length() for k in range(1024)],np.uint16)
rev10=np.array([int(f'{k:010b}'[::-1],2)for k in range(1024)],np.uint16)
def moments(a,lower):
    # Coordinates y=-1-j for upper rows, y=j for lower rows.
    j=np.arange(10,dtype=np.int32)
    y=j if lower else -1-j
    bits=(np.arange(1024,dtype=np.int32)[:,None]>>j)&1
    x1=bits@j;x2=bits@(j*j)
    x=np.zeros(len(a),np.int32)
    z=np.zeros(len(a),np.int32)
    q=np.zeros(len(a),np.int32)
    for i,t in zip(y,a[:,7:].T):
        n=np.bitwise_count(t).astype(np.int32)
        x+=x1[t];z+=i*n
        q+=i*i*n-x2[t]
    return x,z,56*q

def diagonal(ok,state,ii,jj,mu,mv):
    # Swapping horizontal and vertical axes preserves a square H box.
    t=np.flatnonzero(ok&(state==2))
    if len(t):
        a=ii[t];b=jj[t]
        x,z,q=(u[a]+v[b] for u,v in zip(mu,mv))
        ok[t]=q+x*x<=z*z
    return ok


def _orientation_tables():
    # Threshold for each outer mask. 11 denotes that no width is admissible.
    r=np.arange(1024)
    minimum=np.sum(r>(rev10[None,:]>>np.arange(10)[::-1,None]),axis=0,dtype=np.int32)+1
    tie=(minimum<=10)&(r==(rev10>>np.maximum(10-minimum,0)))
    # For each side, group its dimensions and outer row comparison threshold.
    # width w, height h, and threshold m are all stored as one less.
    la=np.arange(1100,dtype=np.uint16)[:,None]
    lb=np.arange(2200,dtype=np.uint16)[None,:]
    width=np.maximum((la//11)%10,(lb//22)%10)
    height=la//110+lb//220+1
    ok=(height>=width)&(height+width<=20)&(lb%22//2<=width)
    ok&=(lb%2==0)|(lb%22//2!=width)|(la%11<=width)
    return minimum-1,2*(minimum-1)+tie, np.where(ok,1+(height==width),0).astype(np.uint8).ravel()
_threshold1,_threshold2,_accept=_orientation_tables()

def board_data(a,lower):
    x=a[:,7:]
    col=np.bitwise_or.reduce(x,axis=1)
    l=np.zeros(len(x),np.uint16)
    for k,r in enumerate(x.T):l[r!=0]=k+1
    assert np.all(l>0)
    end=x[np.arange(len(x)),l-1]
    width=bw[col]
    ix=(l.astype(np.int32)-1)*10+width-1
    ix=ix*22+_threshold2[end] if lower else (ix*11+_threshold1[end])*2200
    compact=x.copy()
    return compact,width,l,end,moments(a,lower),int(a[0,0]),a[:,2],ix
def assemble(u,v,ii,jj):
    x,w,h,top,mu,A,cu,aidx=u; y,r,k,bot,mv,_,cv,bidx=v
    state=np.take(_accept,np.take(aidx,ii)+np.take(bidx,jj))
    ok=state>0
    # Resolve a tie in the vertical cut by the centroid of all H.
    if 28<=A<=33:
        if A==28:
            tie=np.flatnonzero(ok)
        else:
            row=x[ii,0]
            cand=np.flatnonzero(ok&(np.bitwise_count(row)==2*A-56))
            a=ii[cand];b=jj[cand]
            t=row[cand]
            d=2*cu[a]-np.bitwise_count(t)-np.bitwise_count(t&~(t<<1))
            tie=cand[d==cu[a]+cv[b]-np.bitwise_count(t&y[b,0])]
        if len(tie):
            a=ii[tie];b=jj[tie]
            ok[tie]=(mu[1][a]+mv[1][b])<=28*(k[b].astype(np.int32)-h[a]-1)
    ok=diagonal(ok,state,ii,jj,mu,mv)
    sel=np.flatnonzero(ok)
    a=ii[sel];b=jj[sel]
    if len(a)==0:return None
    assert (h[a]+k[b]<=17).all()
    z=np.empty((len(a),26),np.uint16);z[:,20:]=0
    z[:,9::-1]=x.take(a,axis=0)
    z[:,10:20]=y.take(b,axis=0)
    win=np.lib.stride_tricks.sliding_window_view(z,17,axis=1)
    # Six trailing empty rows accommodate the shortest upper prefixes.
    off=10-h[a]
    return win[np.arange(len(a)),off].T.copy()
def boards(upper,lower,score,families,stats):
    u=board_data(upper,False);v=board_data(lower,True)
    w=v[1];t=v[3]
    r=rev10[t]
    assert np.all(t<=r)
    need=np.zeros_like(t)
    for m in range(5,10):
        need+=t>(r>>(10-m))
    mirror=np.minimum(5,10-u[1]),np.where(t<=(r>>(10-w)),0,need)
    A=[];B=[];size=0
    def finish():
        return assemble(u,v,np.concatenate(A),np.concatenate(B))
    for i,j in testpairs(upper,lower,score,families,stats,mirror):
        A.append(i);B.append(j);size+=len(i);stats[4]+=len(i)
        if size>=24576:
            t=finish();size=0;A=[];B=[]
            if t is not None:yield t
    if size>0:
        t=finish()
        if t is not None:yield t

def narrow_boards():
    # Count before placing any walk. The first five cumulative counts are
    # group pairs after side selection, scalar comparisons represented,
    # packed passes, raw pairs, and submissions to full geometry.
    stats=np.zeros(12,np.int64)
    for a,e,u,v in buckets():
        yield from boards(u,v,score,families,stats)
        print('cut',a,e,*stats[:5],'cpu',round(time.process_time(),3),flush=True)
        del u,v
    print('perimeter totals',*stats,flush=True)
    assert stats[2]==stats[4] and stats[3]==29174466991
    assert stats[5:10].tolist()==[36049787,453382505,29174466991,1776200743,619603873]


def main():
    start=time.process_time()
    check_disconnected()
    check_walk()
    check_boards(square_boards(8192),'square',219022527)
    print("elapsed CPU seconds",round(time.process_time()-start,3),flush=True)
    check_boards(narrow_boards(),'narrow',None)
    print("elapsed CPU seconds",round(time.process_time()-start,3),flush=True)
    print(json.dumps({"interval":["50","50"]}))

if __name__=="__main__":
    main()
