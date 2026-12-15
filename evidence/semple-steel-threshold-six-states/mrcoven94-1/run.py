"""Finite certificate of optimal six-state families. See README.md for the proof."""
if not __debug__:
    raise SystemExit(1)

import base64
from functools import cache
from itertools import permutations, product
import json
import sys
import zlib

END = 10000


def palette(n):
    return (n + 1) // 5


# A profile has one byte per colour: 4 * load + on_path + 2 * is_stem.
# A rule (i,j,m,p,e) uses child choices i,j, maps B's colours into A's
# by m, uses colour p at the fork and exposes the tip of child e.
def check_rule(a, b, m, p, e):
    k = len(a)
    assert len(b) == k and sorted(m) == list(range(k))
    assert 0 <= p < k and e in (0, 1)
    y = [0]*k
    for i, v in zip(m, b):
        y[i] = v
    assert not ((a[p] | y[p]) & 1)
    # At least one order of fully opening the two children works.
    assert (not any(u & 2 and v & 1 for u, v in zip(a, y)) or
            not any(v & 2 and u & 1 for u, v in zip(a, y)))
    raw = [4*(u//4 + v//4) + (7 if i == p else (u, v)[e] & 1)
           for i, (u, v) in enumerate(zip(a, y))]
    assert max(raw) < 24
    order = sorted(range(k), key=raw.__getitem__)
    inverse = [0]*k
    for i, c in enumerate(order):
        inverse[c] = i
    return bytes(raw[c] for c in order), inverse


@cache
def small_pairs(a, b):
    k = len(a)
    ans = {}
    for m in permutations(range(k)):
        y = [0]*k
        for i, v in zip(m, b):
            y[i] = v
        if (any(u & 2 and v & 1 for u, v in zip(a, y)) and
                any(v & 2 and u & 1 for u, v in zip(a, y))):
            continue
        loads = [u//4 + v//4 for u, v in zip(a, y)]
        for p in range(k):
            if (a[p] | y[p]) & 1:
                continue
            loads[p] += 1
            if max(loads) <= 5 and max(loads)-min(loads) <= 6-k:
                for e, side in enumerate((a, y)):
                    c = bytes(sorted(4*v + (3 if i == p else side[i] & 1)
                                     for i, v in enumerate(loads)))
                    ans.setdefault(c, (m, p, e))
            loads[p] -= 1
    return ans


def minimal(options):
    keep = []
    for a in sorted(options, key=lambda a: (sum(v & 1 for v in a), a)):
        if not any(all(u == v or (v % 4 == 1 and u == v-1)
                       for u, v in zip(b, a)) for b in keep):
            keep.append(a)
    return sorted(keep)


def medium_pair(a, b):
    # Reserve an unmarked pair for p and a clear partner for one stem.
    # Match remaining loads in opposite order, trying two tie orders.
    k = len(a)
    lo, rem = divmod(1 + sum(v//4 for v in a+b), k)
    hi = lo + bool(rem)
    best = None
    for x, y, rev in ((a, b, False), (b, a, True)):
        for i, val in enumerate(x):
            if val & 1 or (i and val == x[i-1]):
                continue
            for j, w in enumerate(y):
                if w & 1 or (j and w == y[j-1]):
                    continue
                if not lo <= val//4 + w//4 + 1 <= hi:
                    continue
                left = [t for t in range(k) if t != i]
                right = [t for t in range(k) if t != j]
                u = next((r for r in left if x[r] & 2), left[0])
                seen = set()
                for v in right:
                    if y[v] in seen or (y[v] & 1 and x[u] & 2):
                        continue
                    seen.add(y[v])
                    if not lo <= x[u]//4 + y[v]//4 <= hi:
                        continue
                    for d in (0, 1):
                        ls = sorted((t for t in left if t != u),
                                    key=lambda t: (x[t]//4, -(x[t]&1)*d))
                        rs = sorted((t for t in right if t != v),
                                    key=lambda t: (- (y[t]//4), (y[t]&1)*(1-d)))
                        if not all(lo <= x[r]//4+y[s]//4 <= hi for r, s in zip(ls, rs)):
                            continue
                        l, r = [i,u]+ls, [j,v]+rs
                        if rev:
                            l, r = r, l
                        m = [0]*k
                        for t, z in zip(l, r):
                            m[z] = t
                        for e in (0, 1):
                            c = bytes(sorted(4*(a[t]//4 + b[z]//4) +
                                             (7 if t == l[0] else (a[t], b[z])[e]&1)
                                             for t, z in zip(l, r)))
                            key = (sum(v & 1 for v in c), c)
                            if best is None or key < best[0]:
                                best = key, (0, 0, tuple(m), l[0], e)
    assert best
    return {best[0][1]: best[1]}


class Tables:
    """Each menu lists realizable profiles. Store literal transitions for decoding."""
    def __init__(self, k):
        self.k = k
        self.menus = [(bytes(k),)]
        self.ids = {self.menus[0]: 0}
        self.table = {}
        self.rows = bytearray()

    def add(self, x, y, rules):
        A, B = self.menus[x], self.menus[y]
        out = tuple(check_rule(A[i], B[j], m, p, e)[0] for i,j,m,p,e in rules)
        if out not in self.ids:
            self.ids[out] = len(self.menus)
            self.menus.append(out)
        z = self.ids[out]
        self.table[x,y] = (z, rules)
        return z

    def join(self, x, y):
        if (x,y) in self.table:
            return self.table[x,y][0]
        A, B = self.menus[x], self.menus[y]
        if self.k < 6:
            opt = {}
            for i, a in enumerate(A):
                for j, b in enumerate(B):
                    for c, rule in small_pairs(a, b).items():
                        opt.setdefault(c, (i,j,*rule))
            chosen = minimal(opt)
        else:
            assert len(A) == len(B) == 1
            opt = medium_pair(A[0], B[0])
            chosen = sorted(opt)
        rules = tuple(opt[c] for c in chosen)
        z = self.add(x, y, rules)
        assert self.menus[z] == tuple(chosen)
        self.rows.extend(x.to_bytes(2,'little') + y.to_bytes(2,'little'))
        self.rows.append(len(rules))
        for i,j,m,p,e in rules:
            self.rows.extend((i,j,*m,p,e))
        return z

    def read(self, data):
        t = 0
        while t < len(data):
            x = int.from_bytes(data[t:t+2],'little')
            y = int.from_bytes(data[t+2:t+4],'little')
            count = data[t+4]
            t += 5
            rules = []
            for _ in range(count):
                end = t+self.k+4
                rules.append((data[t],data[t+1],data[t+2:end-2],data[end-2],data[end-1]))
                t = end
            self.add(x,y,rules)
        assert t == len(data)


def four():
    table = Tables(4)
    levels = [[],[0]]
    nodes, menus = [()], [0]
    for size in range(2,12):
        layer = []
        for i in range(1,size//2+1):
            for a,b in product(levels[i],levels[size-i]):
                if a <= b:
                    layer.append(len(nodes))
                    nodes.append((a,b))
                    menus.append(table.join(menus[a],menus[b]))
        levels.append(layer)

    def seek(x, outside, addr):
        if not x or not table.menus[outside]:
            return 0
        a,b = nodes[x]
        if b == 0:
            return addr
        return ((a and seek(a,table.join(menus[b],outside),addr*2))
                or seek(b,table.join(menus[a],outside),addr*2+1))

    addresses = bytearray()
    for n in range(19,24):
        count = 0
        def emit(a,b,c):
            for d,(x,y,z) in enumerate(((a,b,c),(b,a,c),(c,a,b))):
                if x:
                    path = seek(x,table.join(menus[y],menus[z]),4+d)
                    if path:
                        addresses.extend(path.to_bytes(2,'little'))
                        return
            raise AssertionError((a,b,c))
        for i,j,h in triples(n):
            for a,b,c in product(levels[i],levels[j],levels[h]):
                if a <= b <= c:
                    emit(a,b,c)
                    count += 1
        if n%2 == 0:
            for a in levels[n//2]:
                for b in levels[n//2]:
                    if a <= b:
                        emit(*nodes[a],b)
                        count += 1
        assert count == shapes(n)
    small_pairs.cache_clear()
    return table, addresses


def medium(k):
    t = Tables(k)
    levels = [set(), {0}]
    for s in range(2,5*k+2):
        layer = set()
        for i in range(1,s//2+1):
            # Equal-size children are ordered by shape rank, not by menu.
            for a,b in product(sorted(levels[i]),sorted(levels[s-i])):
                z = t.join(a,b)
                assert t.menus[z]
                layer.add(z)
        levels.append(layer)
    small_pairs.cache_clear()
    return t


# Large palettes. H is the set of colours of higher load. Keep a shortest
# path with d marks, <= max(0,2*d-|H|) of them low. The stem is high if H
# is nonempty. See verify_large for the all-splits check.
def split_slots(a):
    k = len(a)
    h = sum(v//4 for v in a) % k
    return list(range(k-h)), list(range(k-h,k))


def large_pair(a,b,moves):
    k = len(a)
    da,db = (sum(v&1 for v in side) for side in (a,b))
    if da > db:
        m,p,_ = large_pair(b,a,moves)
        inverse = [0]*k
        for i,j in enumerate(m):
            inverse[j] = i
        return inverse,inverse[p],1
    al,ah = split_slots(a)
    bl,bh = split_slots(b)
    # Pairs are listed with the new stem first.
    if len(ah)+len(bh) < k:
        p,q = al.pop(0),bl.pop(0)
        pairs = [(p,q)]
        if bh:
            # B stem maps to a second unmarked low. Use remaining B highs
            # to promote as many marked A lows as possible.
            pairs.append((al.pop(0),bh.pop()))
            for j in bh:
                pairs.append((al.pop(),j))
        else:
            # B stem (if present) is the last low. Avoid the exposed path.
            free = next(i for i in al+ah if not a[i]&1)
            (al if free in al else ah).remove(free)
            pairs.append((free,bl.pop()))
        assert len(al+ah) == len(bl)
        pairs.extend(zip(al+ah,bl))
    else:
        reverse = len(ah)<len(bh)
        xl,xh,yl,yh = (bl,bh,al,ah) if reverse else (al,ah,bl,bh)
        h = len(xh)+len(yh)+1-k
        pairs = [(xh.pop(0),yl.pop(0))]
        # Reserve a clear X partner for the Y stem.
        extra, high_partner = divmod(moves[h-1],2)
        pairs.append(((xh if high_partner else xl).pop(0), yh.pop()))
        for _ in range(extra):
            pairs.append((xh.pop(),yh.pop()))
        assert len(xl)==len(yh) and len(yl)==len(xh)
        pairs.extend(zip(xl,yh))
        pairs.extend(zip(xh,yl))
        if reverse:
            pairs = [(j,i) for i,j in pairs]
    m = [None]*k
    for i,j in pairs:
        m[j] = i
    return m,pairs[0][0],0


def verify_large(k):
    # All branch sizes <= 5*k+1. A shortest downward path of length d
    # requires >= 2**d leaves. Compute the maximal mark budget D.
    D = (5*k+1).bit_length()-1
    assert k >= 2*D+4
    assert (k+1)//2-D >= 2  # larger high set on overflow
    assert k-D >= 2       # p and a second clear colour
    # For each possible number of high slots, even a longest allowed path
    # leaves the required low slots free. At least two unless just one low.
    for t in range(k):
        assert k-t-min(D,max(0,2*D-t)) >= min(2,k-t)
    moves = []
    for h in range(1,k):
        high_partner = int(h >= 2)
        extra = h-1-high_partner
        assert extra == max(0,h-2)
        # Remove the stem pair, the Y stem pair and extra HH pairs.
        # Write u,v for the initial X,Y high counts. u+v=k+h-1.
        # Remaining X highs equal remaining Y lows, and vice versa.
        assert (k+h-1) - 1 - high_partner - extra == k-1
        assert (k+h-1) - 1 - extra == k-(1-high_partner)
        moves.append(2*extra+high_partner)
    for a in range(D):
        # a is the shorter child's depth. d=a+1. Saturate high counts
        # above 2*d+2: larger counts only reduce the residual low bounds.
        d = a+1
        cap = 2*d+2
        for x in range(min(k,cap+1)):
            la = min(a,max(0,2*a-x))
            for y in range(min(k,cap+1)):
                s = x+y+1
                if s < k:
                    # p high. All but at most one of the y highs
                    # can promote marked lows of the exposed child.
                    assert max(0,la-max(0,y-1)) <= max(0,2*d-s)
        # s == k resets to all low. On overflow h <= both child
        # high counts. Up to two slots are reserved before matching
        # marked highs to other highs.
        assert d <= 2*d
        for h in range(1,min(k,cap+1)):
            la = min(a,max(0,2*a-h))
            assert max(la,a-max(0,h-2)) <= max(0,2*d-h)
    return D,moves


# Independent address space: unordered rooted pairs, then a vertex
# centroid or a balanced edge. Equal ranks are allowed for repeated parts.
def triples(n):
    for a in range(1,n//3+1):
        for b in range(max(a,n-a-(n-1)//2),(n-a)//2+1):
            yield a,b,n-a-b


def multi(c,r):
    if r == 1:
        return c
    if r == 2:
        return c*(c+1)//2
    assert r == 3
    return c*(c+1)*(c+2)//6


def groups(sizes):
    i = 0
    while i < len(sizes):
        j = i+1
        while j < len(sizes) and sizes[j] == sizes[i]:
            j += 1
        yield sizes[i],j-i
        i = j


roots = [0,1]


def rooted(n):
    while len(roots) <= n:
        s = len(roots)
        count = sum(roots[i]*roots[s-i] for i in range(1,(s+1)//2))
        if s%2 == 0:
            count += multi(roots[s//2],2)
        roots.append(count)
    return roots[n]


def volume(sizes):
    v = 1
    for s,r in groups(sizes):
        v *= multi(rooted(s),r)
    return v


def centres(n):
    yield from triples(n)
    if n%2 == 0:
        yield n//2,n//2


def shapes(n):
    return sum(map(volume,centres(n)))


def ungroup(c,r,t):
    start = 0
    while r:
        total = multi(c-start,r)
        lo,hi = start,c
        while hi-lo>1:
            j = (lo+hi)//2
            if total-multi(c-j,r) <= t:
                lo = j
            else:
                hi = j
        t -= total-multi(c-lo,r)
        yield lo
        start = lo
        r -= 1
    assert t == 0


def unpack_sizes(sizes,t):
    result = []
    for s,r in reversed(list(groups(sizes))):
        t,local = divmod(t,multi(rooted(s),r))
        result[:0] = [branch(s,j) for j in ungroup(rooted(s),r,local)]
    assert t == 0
    return tuple(result)


def branch(n,t):
    if t == 0:
        out = ()
        for _ in range(n-1):
            out = ((),out)
        return out
    if n == 1:
        assert t == 0
        return ()
    for i in range(1,n//2+1):
        pair = i,n-i
        count = volume(pair)
        if t < count:
            return unpack_sizes(pair,t)
        t -= count
    raise ValueError('rooted rank')


def unrank(n,t):
    assert t >= 0
    if not t:
        return tuple(branch(s,0) for s in next(triples(n)))
    for sizes in centres(n):
        count = volume(sizes)
        if t < count:
            parts = unpack_sizes(sizes,t)
            if len(parts) == 2:
                return (*parts[0],parts[1])
            return parts
        t -= count
    raise ValueError('shape rank')


def reroot(parts,address):
    if address:
        bits = bin(address)[2:]
        d = int(bits[:3],2)-4
        path = iter(map(int,bits[3:]))
    else:
        d = next(i for i,x in enumerate(parts) if x)
    x = parts[d]
    out = tuple(v for i,v in enumerate(parts) if i != d)
    while x != ((),()):
        i = next(path) if address else int(not x[0])
        x,out = x[i],(x[1-i],out)
    if address:
        assert next(path,None) is None
    return out


def construct(tree,k,t):
    # Preserve the tree order even if a transition uses the smaller side first.
    if not tree:
        return 1,0,[(bytes(k),())]
    a = construct(tree[0],k,t)
    b = construct(tree[1],k,t)
    flip = k >= 5 and a[0]>b[0]
    if flip:
        a,b = b,a
    sa,x,A = a
    sb,y,B = b
    if k >= 16:
        z = 0
        rules = [(0,0,*large_pair(A[0][0],B[0][0],t))]
    else:
        z,rules = t.table[x,y]
    words = []
    for i,j,m,p,e in rules:
        u,wa = A[i]
        v,wb = B[j]
        c,inv = check_rule(u,v,m,p,e)
        left = tuple(inv[r] for r in wa)
        right = tuple(inv[m[r]] for r in wb)
        words.append((c,(inv[p],) + (right+left if flip else left+right)))
    return sa+sb,z,words


def witness(n,rank,t,addresses,depth):
    k = palette(n)
    parts = unrank(n,rank)
    address = 0
    if k == 4:
        offset = 2*(sum(shapes(i) for i in range(19,n)) + rank)
        address = int.from_bytes(addresses[offset:offset+2],'little')
        assert address
    elif k>=16:
        assert depth[k-16] == (5*k+1).bit_length()-1
    tree = reroot(parts,address)
    size,_,choices = construct(tree,k,t)
    profile,word = choices[0]
    assert size == n-2 and len(word) == n-3
    # Reconstruct the leaf partitions independently from the word.
    edge = iter(word)
    nodes = [0]
    clades = [[] for _ in range(k)]
    edges = []
    def visit(x,parent,previous):
        v = len(nodes)
        nodes.append(v)
        if not x:
            edges.append((parent,v,None))
            return 1 << (v-1)
        c = next(edge)
        assert c != previous
        edges.append((parent,v,c))
        left = visit(x[0],v,c)
        second = len(edges)
        right = visit(x[1],v,c)
        if all(x):
            assert edges[second][2] != edges[v][2]
        clades[c].append(left|right)
        return left|right
    visit((),0,None)
    visit((),0,None)
    visit(tree,0,None)
    leaves = [v for _,v,c in edges if c is None]
    full = sum(1 << (v-1) for v in leaves)
    assert len(leaves)==n
    # For a large decoded row use explicit component cuts instead of
    # repeating the leaf labels k times. The third edge field names the
    # character deleting that edge. One list per colour names child IDs.
    if n*k > 100000:
        cuts = [[] for _ in range(k)]
        for _,v,c in edges:
            if c is not None:
                cuts[c].append(v)
        assert all(1 <= len(row) == profile[i]//4 <= 5 for i,row in enumerate(cuts))
        return dict(n=n,rank=str(rank),edges=edges,cut_children=cuts)
    parts = []
    for i,row in enumerate(clades):
        assert 1 <= len(row) == profile[i]//4 <= 5
        blocks = [full]
        for cut in row:
            blocks = [s for b in blocks for s in (b & cut,b & ~cut) if s]
        assert len(blocks) == len(row)+1
        parts.append([sorted(indices(s)) for s in blocks])
    return dict(n=n,rank=str(rank),edges=edges,characters=parts)


def indices(mask):
    while mask:
        yield (mask & -mask).bit_length()
        mask &= mask-1


def pack(data):
    return base64.b64encode(zlib.compress(data,9)).decode('ascii')


def unpack(data):
    return base64.b64decode(data)


def emit(obj):
    print(json.dumps(obj,separators=(',',':')))


def certify():
    t,addr = four()
    codes = [pack(t.rows)]
    for k in range(5,16):
        t = medium(k)
        codes.append(pack(t.rows))
    depths = bytearray()
    moves = bytearray()
    for k in range(16,palette(END)+1):
        D,program = verify_large(k)
        depths.append(D)
        moves.extend(b''.join(v.to_bytes(2,'little') for v in program))
    # Enumerate ordered branch shapes in blocks by their leaf count.
    # At each s, the disjoint union of products B_i x B_(s-i) is B_s.
    # Its cardinality is Catalan(s-1); see the recurrence in the README.
    count = 1
    for s in range(2,END-1):
        count,r = divmod(count*(4*s-6),s)
        assert r == 0 and count > 0
        n = s+2
        if n >= 19:
            k = palette(n)
            assert 5*(k-1) < s-1 <= 5*k
            if k>=16:
                assert (1 << depths[k-16]) <= 5*k+1 < (2 << depths[k-16])
    certificate = dict(start=19,end=END,cherries=pack(addr),tables=codes,depths=pack(depths),moves=pack(moves))
    line = json.dumps(certificate,separators=(',',':'))
    last = json.dumps(dict(interval=[str(END),str(END)]))
    assert len(line)+len(last)+2 < 950000
    print(line)
    print(last)


def main():
    if len(sys.argv)==1:
        certify()
        return
    mode,n,rank = sys.argv[1:]
    n = int(n)
    assert 19 <= n <= END
    k = palette(n)
    sys.setrecursionlimit(5*n+200)
    sys.set_int_max_str_digits(0)
    rank = int(rank)
    addr = b''
    t = None
    if mode == '--decode':
        doc = json.loads(sys.stdin.readline())
        addr = zlib.decompress(unpack(doc['cherries']))
        depths = zlib.decompress(unpack(doc['depths']))
        if k < 16:
            t = Tables(k)
            t.read(zlib.decompress(unpack(doc['tables'][k-4])))
        else:
            data = zlib.decompress(unpack(doc['moves']))
            offset = (k-16)*(k+13)
            t = [int.from_bytes(data[i:i+2],'little')
                 for i in range(offset,offset+2*(k-1),2)]
    else:
        assert mode == '--shape'
        depths = [0]*max(0,k-15)
        if k == 4:
            t,addr = four()
        elif k < 16:
            t = medium(k)
        else:
            depths[k-16],t = verify_large(k)
    emit(witness(n,rank,t,addr,depths))


if __name__ == '__main__':
    main()
