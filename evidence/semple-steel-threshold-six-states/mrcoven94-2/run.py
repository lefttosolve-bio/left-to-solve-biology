"""Finite certificate of optimal six-state families. See README.md for the proof."""
if not __debug__:
    raise SystemExit(1)

import base64
from functools import cache
from itertools import permutations, product
import json
import sys
import zlib

END = 5_000_003
DIRECT = 14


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
def arrangements(b):
    unique = {}
    for m in permutations(range(len(b))):
        y = [0]*len(b)
        for i, v in zip(m, b):
            y[i] = v
        unique.setdefault(bytes(y),m)
    return [(m,y) for y,m in unique.items()]


@cache
def small_pairs(a, b):
    k = len(a)
    ans = {}
    for m,y in arrangements(b):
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
    # Translating either load vector by a constant preserves the search
    # for a balanced permutation. Check the original loads in Tables.add.
    u,v = a[0]&~3, b[0]&~3
    opt = balanced(bytes(i-u for i in a), bytes(i-v for i in b))
    return {bytes(i+u+v for i in c): rule for c,rule in opt.items()}


@cache
def balanced(a, b):
    # Reserve an unmarked pair for p and a clear partner for one stem.
    # Match remaining loads in opposite order, trying two tie orders.
    k = len(a)
    lo, rem = divmod(1 + sum(v//4 for v in a+b), k)
    hi = lo + bool(rem)
    best = None
    minmarks = 1 + min(sum(v&1 for v in a), sum(v&1 for v in b))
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
                            if (key[0] == minmarks and (not rem or c[-1]&2) and
                                    sum(v&1 for v in c[:k-rem]) == max(0,minmarks-rem)):
                                return {c: (0, 0, tuple(m), l[0], e)}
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
    balanced.cache_clear()
    return t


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


def witness(n,rank,t,addresses):
    k = palette(n)
    parts = unrank(n,rank)
    address = 0
    if k == 4:
        offset = 2*(sum(shapes(i) for i in range(19,n)) + rank)
        address = int.from_bytes(addresses[offset:offset+2],'little')
        assert address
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
    row = json.dumps(obj,separators=(',',':'))
    assert len(row)+1 < 950000
    print(row)


# The large certificate uses low/high loads and one marked tip per branch.
# A slot is a tuple of postorder positions, the cuts of a single colour.
# Only positive loads occupy storage. The last mark is always the stem.
class Branch:
    __slots__ = 'm', 'clear', 'marks'

    def __init__(self):
        self.m = 0
        self.clear = [[] for _ in range(6)]
        self.marks = []

    def take(self, load):
        return self.clear[load].pop() if load else ()


def combine(A, B, pos, k, flags):
    if A.m > B.m:
        A, B = B, A
    m = A.m + B.m + 1
    q, x = divmod(A.m, k)
    r, y = divmod(B.m, k)
    base, t = divmod(m, k)
    a = len(A.marks)
    h = x+y+1-k
    # Keep A's path. First take p and a pair making one child openable.
    marked = []
    free = []
    extra = 0
    if h <= 0:
        stem = A.take(q) + B.take(r) + (pos,)
        if B.m:
            # With no B highs, any remaining clear A colour works.
            high = not y and k-x == 1
            free.append(A.take(q+high) + B.marks.pop())
    else:
        high = flags[h-1]
        extra = h-1-high
        if x >= y:
            stem = A.take(q+1) + B.take(r) + (pos,)
            free.append(A.take(q+high) + B.marks.pop())
        else:
            stem = B.take(r+1) + A.take(q) + (pos,)
            marked.append(A.marks.pop() + B.take(r+high))

    # B's other marks no longer matter. Its clear lists now include them.
    for slot in B.marks:
        B.clear[len(slot)].append(slot)
    # In the non-overflow case, use B highs to promote marked A lows.
    # On overflow, spend the remaining HH pairs on marked A highs first.
    for slot in A.marks:
        if len(slot) == q:
            use_high = h > 0 or bool(B.clear[r+1])
        else:
            use_high = extra > 0
            extra -= use_high
        marked.append(slot + B.take(r+use_high))
    while extra:
        free.append(A.take(q+1) + B.take(r+1))
        extra -= 1
    for slot in A.clear[q+1]:
        free.append(slot + B.take(r))
    if q:
        for slot in A.clear[q]:
            free.append(slot + B.take(r+bool(B.clear[r+1])))
        assert not any(B.clear)
    # When q=0, all untouched B slots pair with empty A slots in bulk.
    for slot in free:
        B.clear[len(slot)].append(slot)
    marked.append(stem)
    B.m, B.marks = m, marked
    assert len(marked) == a+1 and 1 << len(marked) <= m+1
    assert len(stem) == base+bool(t)
    assert all(base <= len(v) <= base+bool(t) for v in marked)
    assert sum(len(v)==base for v in marked) <= max(0,2*len(marked)-t)
    assert all(not row or base <= i <= base+bool(t)
               for i,row in enumerate(B.clear))
    assert len(B.clear[base+1] if base < 5 else ()) + sum(
        len(v)>base for v in marked) == t
    if base:
        assert sum(map(len,B.clear)) + len(marked) == k
    return B


def decode_large(n, word, flags, heights=None):
    k = palette(n)
    assert len(word) == 2*n-5 and len(flags) >= k-1
    stack = []
    for pos,bit in enumerate(word):
        if bit == 48:
            stack.append(None)
        else:
            assert bit == 49 and len(stack) >= 2
            right = stack.pop()
            left = stack.pop()
            stack.append(combine(left or Branch(),right or Branch(),pos,k,flags))
    root, = stack
    stack.clear()
    assert root.m == n-3
    for slot in root.marks:
        root.clear[len(slot)].append(slot)
    cuts = [slot for row in root.clear for slot in row]
    assert len(cuts) == k
    # Independent check of every cut and both path conditions on the word.
    from array import array
    colour = array('i', [-1])*len(word)
    for c,slot in enumerate(cuts):
        assert 1 <= len(slot) <= 5
        for i in slot:
            assert word[i] == 49 and colour[i] == -1
            colour[i] = c
    leaf = (0,())
    for i,bit in enumerate(word):
        if bit == 48:
            stack.append(leaf)
        else:
            b,v = stack.pop()
            a,u = stack.pop()
            p = colour[i]
            assert p >= 0 and p not in u and p not in v
            assert not u or not v or u[-1] not in v or v[-1] not in u
            path = (u if a <= b else v)+(p,)
            if heights is not None:
                assert len(path) <= heights[a+b+1]
            stack.append((a+b+1,path))
    assert len(stack) == 1 and stack[0][0] == n-3
    return cuts


def move_table(K, D):
    # Column h is shared by every palette k > h. The same index also
    # checks S=h without overflow. D bounds all path lengths in the run.
    result = bytearray()
    for h in range(1,K):
        high = int(h >= 2)
        extra = h-1-high
        assert extra == max(0,h-2)
        assert 1+high+extra <= h and 1+extra <= h
        # For S=h <= k, one LL stem, y LH, x HL and k-h
        # further LL pairs. Cancel k in the low-slot balances:
        # y+1-h=-x and x+1-h=-y. Both sides are affine in x.
        for x in (0,h-1):
            y = h-1-x
            assert y+1-h == -x and x+1-h == -y
            assert x+y+1 == h and 0 <= x < h and 0 <= y < h
        # X,Y high counts u+v=k+h-1. After the two reservations and
        # extra HH pairs, X highs = Y lows and X lows = Y highs.
        # Cancel k from both sides of each identity.
        assert h-1-1-high-extra == -1
        assert h-1-1-extra == -(1-high)
        result.append(high)
        if h > 2*D+2:
            # On overflow x>=h, so no marked A low and enough HH.
            # Without overflow x+y=h-1: use y-1=h-2-x below.
            assert h > 2*D and extra >= D
            # If x < 2a, potential low marks <= 2a-x <= h-2-x.
            assert h-2 >= 2*D
            continue
        for a in range(D):
            d = a+1
            bound = max(0,2*d-h)
            # No overflow, S=h: every decomposition x+y=h-1.
            for x in range(h):
                y = h-1-x
                L = min(a,max(0,2*a-x))
                assert max(0,L-max(0,y-1)) <= bound
            # Overflow: x>=h, so take the worst possible low count.
            L = min(a,max(0,2*a-h))
            assert max(L,a-extra) <= bound
            # A reset S=k cannot violate the bound for t=0.
            assert d <= 2*d
    return result


@cache
def min_supply(D):
    # At k0 = 2D+2. Larger k only adds clear slots for fixed t.
    k0 = 2*D+2
    for t in range(k0):
        L = min(D,max(0,2*D-t))
        assert k0-t-L >= min(2,k0-t)
        if k0-t < 2:
            assert L == 0
    # For all further t the invariant forces zero low marks.
    assert 2*D-k0 <= 0
    return k0


def grammar(M):
    # W[0] = {0}. Each row m>0 represents ALL products
    # W[i] W[m-1-i] 1, 0 <= i < m. The two runs pass up the left
    # and right tips respectively. Store run lengths as first differences.
    height = bytearray([0])
    runs = bytearray()
    prev_l = prev_r = products = 0
    for m in range(1,M+1):
        last = (m-1)//2
        left, right = last+1, m-last-1
        assert 2*last <= m-1 < 2*left
        assert left + right == m and 0 <= last < m
        # The smaller child in either run has at most 'last' forks.
        d = 1+height[last]
        assert height[-1] <= d and 1 << d <= m+1 < 2 << d
        height.append(d)
        runs.append(left-prev_l)
        runs.append(right-prev_r)
        prev_l, prev_r = left, right
        products += left+right
        assert products == m*(m+1)//2
    return height, runs


def large_certificate(end):
    K = palette(end)
    height, runs = grammar(5*K)
    flags = move_table(K,height[-1])
    depths = bytearray()
    roots_checked = 5*DIRECT-2
    splits = 0
    for k in range(DIRECT,K+1):
        M = 5*k
        D = height[M]
        assert (1<<D) <= M+1 < (2<<D)
        assert k >= min_supply(D) and k-D >= 2
        # h=1 only needs one clear high, h>=2 needs two.
        assert (k+1)//2-D >= 1 and (k+2)//2-D >= 2
        # S=k has the same LL balances, without any further LL.
        # If y=0 and x=k-1 a second clear A colour must be high.
        assert k-1-D >= 1
        assert len(flags) >= k-1
        depths.append(D)
        # All ordered child edge counts i,j >= 0 with i+j+1<=M.
        # For q+r=0..3 take complete k by k squares of residues.
        # For q+r=4 only the lower triangle is admissible.
        lower = k*(k-1)//2     # S<k
        reset = k              # S=k
        upper = (k-1)*k//2     # S>k
        assert lower+reset+upper == k*k
        pairs = 10*(lower+reset+upper) + 5*(lower+reset)
        assert pairs == M*(M+1)//2
        splits += pairs
        # The base after carrying is q+r+[S>=k]. A further unit is
        # present precisely for nonzero residue. Check each terminal size.
        for m in range(M-4,min(M,end-3)+1):
            n = m+3
            assert n == roots_checked+1 and palette(n) == k
            base,t = divmod(m,k)
            assert 1 <= base <= base+bool(t) <= 5
            assert (k-t)*base + t*(base+1) == m and 5*(k-1) < m
            roots_checked = n
    assert roots_checked == end
    return dict(first=5*DIRECT-1,last=roots_checked,depths=pack(depths),
                grammar=pack(runs),heights=pack(height),
                high_partner=pack(flags),ordered_size_splits=str(splits))


def certify():
    t,addr = four()
    assert len(addr) == 2*sum(shapes(n) for n in range(19,24))
    codes = [pack(t.rows)]
    for k in range(5,DIRECT):
        t = medium(k)
        codes.append(pack(t.rows))
    large = large_certificate(END)
    cert = dict(start=19,end=END,cherries=pack(addr),tables=codes,large=large)
    line = json.dumps(cert,separators=(',',':'))
    last = json.dumps(dict(interval=[str(END),str(END)]))
    assert len(line)+len(last)+2 < 950000
    print(line)
    print(last)


def main():
    if len(sys.argv) == 1:
        certify()
        return
    mode,size,key,*page = sys.argv[1:]
    n = int(size)
    assert 19 <= n <= END and mode == '--decode'
    doc = json.loads(sys.stdin.buffer.readline())
    assert doc['start'] <= n <= doc['end']
    k = palette(n)
    if k < DIRECT:
        t = Tables(k)
        t.read(zlib.decompress(unpack(doc['tables'][k-4])))
        addr = zlib.decompress(unpack(doc['cherries']))
        emit(witness(n,int(key),t,addr))
    else:
        big = doc['large']
        assert big['first'] <= n <= big['last']
        assert zlib.decompress(unpack(big['depths']))[k-DIRECT] == (5*k+1).bit_length()-1
        flags = zlib.decompress(unpack(big['high_partner']))
        if key == 'comb':
            word = b'0'+b'01'*(n-3)
        else:
            assert key == 'word'
            sys.stdin.buffer.readline()  # interval line
            word = sys.stdin.buffer.readline().strip()
        cuts = decode_large(n,word,flags,zlib.decompress(unpack(big['heights'])))
        # Bound diagnostic output too. All cuts are checked on every page.
        start = int(page[0]) if page else 0
        assert 0 <= start < k
        emit(dict(n=n,total=k,first=start,cut_positions=cuts[start:start+10000]))


if __name__ == '__main__':
    main()
