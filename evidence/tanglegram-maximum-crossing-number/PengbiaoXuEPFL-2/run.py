"""Full crossing certificates for 512, 1024 and 2048 leaves. Standard-library integers only."""
import json
from itertools import combinations
from math import comb

ROWS = {32: (0,1,2,4,8,16,6,12,30,25,15,13,9,26,31,5),
        64: (0,1,2,4,8,16,32,7,3,29,50,59,46,11,19,52)}


def parity(n):
    return n.bit_count() % 2


def entry(r, c, i, j, baseline):
    if r > c:
        return entry(c, r, j, i, baseline)
    if r <= 4 or (r == 8 and c == 128):
        return (2*j >> i) & 1
    if r == 8 and c == 32:
        return parity(i & j) ^ int(i == 0 and j % 16 >= 8)
    if r == c == 16:
        if baseline:
            return parity(i & j)
        cube = (0, 1, 3, 4, 5, 6, 7, 2)
        if i < 8:
            return parity(i & j)
        return parity((i % 8) & cube[j % 8]) ^ (j >> 3)
    if r == 8 and c == 64:
        return parity(i & j) ^ (((j >> 3) << 1) >> i & 1)
    if r == 16:
        if baseline:
            assert c == 32
            return parity(i & j) ^ ((j >> 4) & (6 >> i))
        return parity(ROWS[c][i] & j)
    assert r == c == 32
    return parity(i & j)


def draw(tree_size, signs=None, v=1):
    if v >= tree_size:
        return str(v - tree_size) if signs is None else [v-tree_size]
    w = 2*v
    if signs is None:
        return '(' + draw(tree_size, None, w) + ',' + draw(tree_size, None, w+1) + ')'
    w += int(signs[v] == -1)
    return draw(tree_size, signs, w) + draw(tree_size, signs, w ^ 1)


def build(h, control):
    n = 1 << h
    mate = []
    for x in range(n):
        y = 0
        for t in range(h):
            i = x >> (t + 1)
            f = entry(n >> (t+1), 1 << t, i, y, control)
            y = 2*y + (((x >> t) & 1) ^ f)
        mate.append(y)
    assert sorted(mate) == list(range(n))
    return mate


def recover(mate):
    n = len(mate)
    a = [[0]*n for _ in range(n)]
    for x, y in combinations(range(n), 2):
        i, j = mate[x], mate[y]
        u = (x+n) >> (x^y).bit_length()
        v = (i+n) >> (i^j).bit_length()
        a[u][v] += 1 if i < j else -1
    count = 0
    for u, row in enumerate(a):
        for v, val in enumerate(row):
            if val:
                assert (1 << (u.bit_length() + v.bit_length() - 1)) == n
                count += 1
    assert count == (n.bit_length() - 1)*n//2
    return a


def sign(x):
    return 1 if x >= 0 else -1


def finish(a, x):
    sums = [sum(s*t for s,t in zip(x, col)) for col in zip(*a)]
    return sum(abs(v) for v in sums), x, [sign(v) for v in sums]


def solve_rect(a):
    r, c = len(a), len(a[0])
    if r > c:
        value, y, x = solve_rect(list(zip(*a)))
        return value, x, y
    assert r <= 16
    masks = [sum((val < 0) << i for i,val in enumerate(col)) for col in zip(*a)]
    values = [abs(r - 2*i.bit_count()) for i in range(1 << r)]
    best, choice = max((sum(values[m^s] for m in masks), s) for s in range(1 << (r-1)))
    res = finish(a, [1-2*((choice >> i) & 1) for i in range(r)])
    assert res[0] == best
    return res


def orbits():
    # Each permutation is invertible and affine on four-bit row indices.
    gens = [[i^1 for i in range(16)],
            [(i>>1) + 8*(i&1) for i in range(16)],
            [i ^ ((i&1)<<1) for i in range(16)]]
    maps = []
    for p in gens:
        assert sorted(p) == list(range(16))
        step = [0]
        for j in p:
            step.extend([s+(1<<j) for s in step])
        maps.append(step)
    seen = set()
    for m in range(1 << 16):
        if m in seen:
            continue
        work = [m]
        seen.add(m)
        for x in work:
            for p in maps:
                y = p[x]
                if y not in seen:
                    seen.add(y)
                    work.append(y)
        yield m
    assert len(seen) == 1 << 16


def solve_middle(a):
    assert a == [[1 - 2*parity(i&j) for j in range(32)] for i in range(32)]
    # F(S) is the largest l1 norm of H z for z in {0,+1,-1}^16
    # with support S. Maximize first over the signs of z by duality.
    h = [row[:16] for row in a[:16]]
    masks = [sum((v < 0) << j for j,v in enumerate(row)) for row in h]
    spec = {tuple(16-2*(m^w).bit_count() for m in masks) for w in range(1 << 15)}

    def extremal(s):
        idx = [i for i in range(16) if s & (1 << i)]
        val, t = max((sum(abs(v[i]) for i in idx), v) for v in spec)
        return val, [sign(t[i]) if i in idx else 0 for i in range(16)]

    best = -1
    for s in orbits():
        f, p = extremal(s)
        g, q = extremal(s ^ 65535)
        if 2*(f+g) > best:
            best = 2*(f+g)
            x = [u+v for u,v in zip(p,q)] + [u-v for u,v in zip(p,q)]
    assert all(abs(v)==1 for v in x)
    res = finish(a, x)
    assert res[0] == best
    return res


def certify(h, control, expected):
    n = 1 << h
    m = build(h, control)
    a = recover(m)
    ls, rs = [0]*n, [0]*n
    scores = []
    for k in range(h):
        r = 1 << k
        c = n // (2*r)
        block = [row[c:2*c] for row in a[r:2*r]]
        assert block == [[1-2*entry(r,c,i,j,control) for j in range(c)] for i in range(r)]
        opt, x, y = solve_middle(block) if r == c == 32 else solve_rect(block)
        scores.append(opt)
        ls[r:2*r] = x
        rs[c:2*c] = y
    assert all(abs(s) == 1 for s in ls[1:]+rs[1:])
    left = draw(n, ls)
    right = draw(n, rs)
    rank = {x:i for i,x in enumerate(right)}
    order = [rank[m[x]] for x in left]
    crt = sum(x>y for x,y in combinations(order, 2))
    assert 2*crt == comb(n,2) - sum(scores)
    assert crt == expected
    tree = draw(n) + ';'
    print(json.dumps(dict(n=n, left=tree, right=tree, matching=m, left_order=left,
                          right_order=right, block_maxima=scores, minimum=crt,
                          control=control),separators=(',',':')))
    return crt


def prove_rectangular_optimum():
    # Represent the six affinely independent points by the singletons.
    # Every other point corresponds uniquely to an odd subset of size 3 or 5.
    labels = [i for i in range(64) if i.bit_count() in (3, 5)]
    assert len(labels) == 26
    image = [0, 1, 2, 4, 8, 16]
    def value(t):
        v = 0
        for j in range(6):
            if t >> j & 1:
                v ^= image[j]
        return v
    lab = list(map(value,labels))
    assert sorted(lab + image) == list(range(32))

    def action(fn):
        p = [labels.index(fn(i)) for i in labels]
        assert sorted(p) == list(range(26))
        tables = []
        for part in (p[:13], p[13:]):
            a = [0]
            for b in part:
                a += [v | 1 << b for v in a]
            tables.append(a)
        return tables
    # A cyclic permutation of the basis and the transposition of its first two points.
    a,b = action(lambda i: (i >> 1) + ((i & 1)<<5))
    c,d = action(lambda i: i ^ (3 if (i ^ (i>>1))&1 else 0))
    seen = bytearray(1 << 26)
    visited = reps = 0
    dist = [2*j.bit_count() for j in range(1024)]
    offset = [16-2*j.bit_count() for j in range(32)]
    m = 1023
    while m < (1 << 26):
        if not seen[m]:
            q = [m]
            reps += 1
            seen[m] = 1
            for v in q:
                l,r = v & 8191, v >> 13
                for u in (a[l]+b[r], c[l]+d[r]):
                    if not seen[u]:
                        q.append(u)
                        seen[u] = 1
            visited += len(q)
            rows = [v for i,v in enumerate(lab) if (m >> i)&1]
            assert len(rows) == 10
            masks = [sum(((x&j).bit_count() & 1) << i for i,x in enumerate(rows))
                     for j in range(32)]
            cols = tuple(zip(offset, masks))
            # Exhibit just one row signing reaching 108. No exhaustive
            # maximization is needed for this direction.
            assert any(sum(abs(o-dist[u^s]) for o,u in cols) >= 108
                       for s in range(1024))
        # Next 10-subset in order of its integer bitmask.
        lo = m & -m
        hi = m + lo
        m = hi | (((hi^m) // lo) >> 2)
    assert visited == 5311735 and reps == 8658
    return reps,visited


def grid_proof():
    """Verify the finite parts of the complete-grid bounds. See the complete-grid section in README.md."""
    from collections import Counter
    from fractions import Fraction
    from functools import cache
    from itertools import combinations_with_replacement as multisets, product
    from math import comb, gcd

    if not __debug__:
        raise RuntimeError("Assertions required")

    # A uniform lower bound for the mean contribution of a graft.
    def walk(n):
        return Fraction(sum(comb(n, j)*abs(n-2*j) for j in range(n+1)), 1 << n)

    f = [0, 0]
    gaps = {}
    for n in range(2, 17):
        candidates = [f[a]+f[n-a]+walk(n-gcd(n, a)) for a in range(1, n//2+1)]
        f.append(min(candidates))
        gaps[n] = [z-f[n] for z in candidates]
    assert [f[n] for n in [4, 6, 8, 12, 16]] == [
        3, Fraction(11, 2), Fraction(15, 2), Fraction(203, 16), Fraction(275, 16)]
    for n in [4, 8, 16]:
        assert gaps[n][-1] == 0 and min(gaps[n][:-1]) >= Fraction(1, 2)
    assert [i for i, g in enumerate(gaps[12], 1) if g <= Fraction(3, 16)] == [4, 6]
    assert gaps[12][3] == 0 and gaps[12][5] == Fraction(3, 16)

    # All unordered two-colorings of the leaves of a perfect top tree.
    # The tuple records first-color size and nonzero determinant magnitudes.
    def colorings(n):
        if n == 1:
            return [(0, ()), (1, ())]
        m = n // 2
        return [(a+b, u+v+((m*abs(a-b),) if a != b else ()))
                for (a, u), (b, v) in multisets(colorings(m), 2)]

    def values(coefficients):
        out = [0]
        for t in coefficients:
            if t:
                out = [z+y for z in out for y in (t, -t)]
        return out

    defects = []
    for a, v in colorings(16):
        if 0 < a < 16 and v != (1,)*8:
            z = values(v)
            defects.append(f[a]+f[16-a]+Fraction(sum(map(abs, z)), len(z))-f[16])
    assert min(defects) == Fraction(15, 8)

    # Six-coordinate absolute sum has no zero Walsh coefficient on even sets.
    for d in [2, 4, 6]:
        assert sum(abs(6-2*i.bit_count())*(-1)**((i & ((1 << d)-1)).bit_count())
                   for i in range(64)) != 0

    # Exclude an 8 by q board whose every signed sum is at most cap.
    def exclude(q, cap):
        # mean[d][t] / 2^(8-d) conditions on d row signs, t entries negative.
        mean = [[sum(comb(8-d, j)*abs(8-2*(j+t)) for j in range(9-d))
                 for t in range(d+1)] for d in range(9)]
        good = {w for w in range(q+1)
                if max(w*mean[2][0]+(q-w)*mean[2][1],
                       w*mean[2][1]+(q-w)*mean[2][0]) <= 64*cap}
        assert 0 not in good
        visited = [0]*9

        def possible(rows):
            d = len(rows)
            table = mean[d]
            cols = [sum(((x >> j) & 1) << i for i, x in enumerate(rows))
                    for j in range(q)]
            return all(sum(table[(v ^ s).bit_count()] for v in cols) <= cap << (8-d)
                       for s in range(1 << (d-1)))

        def visit(rows, cells):
            d = len(rows)
            visited[d] += 1
            assert d < 8
            # Equal column prefixes occupy contiguous cells. Pack all minus
            # bits of the next row into the least significant places of each.
            masks = [[((1 << k)-1) << start for k in range(size+1)]
                     for start, size in cells]
            for group in product(*masks):
                x = sum(group)
                if x.bit_count()*2 > q:
                    continue
                if (x.bit_count(), x) <= (rows[-1].bit_count(), rows[-1]):
                    continue
                if any((x ^ r).bit_count() not in good for r in rows):
                    continue
                if possible(rows+[x]):
                    new = []
                    for (start, size), mask in zip(cells, group):
                        k = mask.bit_count()
                        if k:
                            new.append((start, k))
                        if k < size:
                            new.append((start+k, size-k))
                    visit(rows+[x], new)
        visit([0], [(0, q)])
        return visited[1:]

    count8 = exclude(8, 18)
    count12 = exclude(12, 28)
    assert count8 == [1, 1, 1, 3, 8, 24, 32, 0]
    assert count12 == [1, 3, 10, 60, 81, 235, 529, 0]

    # The remaining twelve-label top is a balanced tree on four triples.
    # Each triple has one cherry. Its root flip is r, its cherry flip is s.
    # Average over the other three top flips. Hold the last r sign positive.
    cuts = ([(1 << i, 2 << i) for i in range(0, 12, 3)] +
            [(7, 56), (448, 3584), (63, 4032)] +
            [(3 << i, 4 << i) for i in range(0, 12, 3)])
    weights = (19, 14, 14, 9, 14, 9, 9, 14)
    limit = 206*128
    full = (1 << 12)-1

    def coefficients(a, b):
        return tuple((a & x).bit_count()*(b & y).bit_count()
                     - (a & y).bit_count()*(b & x).bit_count() for x, y in cuts)

    @cache
    def split_cost(random, fixed):
        # Scale by 128. Zero coefficients may be dropped from the random part.
        z = values(random)
        terms = []
        for r in range(8):
            v = sum((-x if (r >> i) & 1 else x) for i, x in enumerate(fixed))
            terms.append(sum(abs(v+t) for t in z)*(128//len(z)))
        return sum(x*y for x, y in zip(terms, weights))

    def splits(n):
        a = (n-1) & n
        while a > (n ^ a):
            b = n ^ a
            v = coefficients(a, b)
            # Reordering r is legitimate only in this weighted average.
            cost = split_cost(tuple(sorted(map(abs, v[:7]))), tuple(sorted(v[7:])))
            yield a, b, cost
            a = (a-1) & n

    best = [0]*(full+1)
    for n in range(1, full+1):
        if n.bit_count() > 1:
            best[n] = min(best[a]+best[b]+c for a, b, c in splits(n))
    slack = limit*sum(weights)-16*best[full]
    assert best[full] == 167488 and slack == 9728

    def split_profile(v):
        # For each r,s store the sum over the eight remaining sign choices.
        z = values(v[4:7])
        out = []
        for r in range(8):
            for s in range(16):
                h = s + (r << 4)
                t = sum((-x if (h >> i) & 1 else x)
                        for i, x in enumerate(v[:4]+v[7:]))
                out.append(sum(abs(t+y) for y in z)*(8//len(z)))
        return tuple(out)

    @cache
    def profiles(n):
        if n.bit_count() == 1:
            return {((0,)*128, 0)}
        out = set()
        for a, b, c in splits(n):
            if best[a]+best[b]+c > best[n]+slack:
                continue
            w = split_profile(coefficients(a, b))
            for x, cx in profiles(a):
                for y, cy in profiles(b):
                    if cx+cy+c <= best[n]+slack:
                        out.add((tuple(i+j+k for i, j, k in zip(w, x, y)), cx+cy+c))
        return out

    # Group first by the eight conditional means, then by the three sums
    # over r-classes of Hamming weights {0}, {1,3} and {2}, respectively.
    direction = {}
    for v, cost in profiles(full):
        mean = tuple(sum(v[j:j+16]) for j in range(0, 128, 16))
        assert sum(m*w for m, w in zip(mean, weights)) == cost
        slopes = []
        for i in range(4):
            y = tuple(sum((-1 if (s >> i) & 1 else 1)*v[16*r+s] for s in range(16))
                      for r in range(8))
            slopes.append(max(y, tuple(-k for k in y)))
        assert direction.setdefault(mean, slopes) == slopes
    assert len(profiles(full)) == 576 and len(direction) == 36
    basis = sorted(direction)
    groups = {}
    for i, m in enumerate(basis):
        key = (m[0], m[1]+m[2]+m[4]+m[7], m[3]+m[5]+m[6])
        groups.setdefault(key, []).append(i)
    assert len(groups) == 7
    big = max(groups, key=lambda z: len(groups[z]))

    @cache
    def choices(group, k):
        return [(idx, tuple(sum(basis[i][j] for i in idx) for j in range(8)))
                for idx in multisets(groups[group], k)]

    @cache
    def lookup(k):
        # Bit j of each threshold set selects choice j of the largest class.
        data = choices(big, k)
        buckets = [{} for _ in range(8)]
        for j, (_, scores) in enumerate(data):
            for i, val in enumerate(scores):
                b = buckets[i]
                b[val] = b.get(val, 0) | (1 << j)

        @cache
        def at_most(i, cap):
            return sum(mask for val, mask in buckets[i].items() if val <= cap)
        return at_most

    @cache
    def signs_exist(vectors, bound):
        # Equal vectors can be combined by their total signed multiplicity.
        cnt = Counter(vectors)
        options = [range(-k, k+1, 2) for k in cnt.values()]
        cols = list(zip(*cnt))
        for signs in product(*options):
            if all(abs(sum(x*y for x, y in zip(signs, col))) <= cap
                   for col, cap in zip(cols, bound)):
                return True
        return False

    histograms = survivors = 0
    for kinds in multisets(groups, 16):
        if any(sum(z) > count*limit for z, count in zip(zip(*kinds), (1, 4, 3))):
            continue
        histograms += 1
        k = kinds.count(big)
        others = [choices(g, t) for g, t in Counter(kinds).items() if g != big]
        index = lookup(k)
        data = choices(big, k)
        for part in product(*others):
            left = tuple(limit-sum(row[1][i] for row in part) for i in range(8))
            mask = (1 << len(data))-1
            for i, cap in enumerate(left):
                mask &= index(i, cap)
                if not mask:
                    break
            while mask:
                ids, row = data[(mask & -mask).bit_length()-1]
                mask &= mask-1
                survivors += 1
                ids += tuple(i for jj, _ in part for i in jj)
                bound = tuple(x-y for x, y in zip(left, row))
                assert min(bound) >= 0 and len(ids) == 16
                assert any(not signs_exist(tuple(sorted(direction[basis[j]][i]
                                                       for j in ids)), bound)
                           for i in range(4))
    assert (histograms, survivors) == (8, 6228)

    # Attaining constructions, checked at the level of independent boards.
    def board(h, words):
        assert all(0 <= x < (1 << h) for x in words)
        return max(sum(abs(h-2*(x ^ y).bit_count()) for x in words)
                   for y in range(1 << h))

    def walsh(h):
        return [sum(((i & j).bit_count() % 2) << j for j in range(h)) for i in range(8)]

    def dyadic(n, k):
        if n == 1:
            return 0
        h = n//2
        if h == 8:
            words = (walsh(8) if k == 8 else
                     [37, 107, 62, 78, 63, 12, 18, 116, 120, 25, 87, 34])
        else:
            words = [(2*i) % (1 << h) for i in range(k)]
        assert len(words) == k
        return board(h, words)+dyadic(h, 2*k)

    b8 = dyadic(8, 16)
    b16a, b16b = dyadic(16, 8), dyadic(16, 12)
    b12 = board(6, walsh(6)*2)+board(3, [0, 2, 4, 6]*8)+4*32
    assert (b8, b16a, b16b, b12) == (120, 140, 210, 208)
    assert comb(128, 2)-b8-b16a == 2*3934
    assert comb(192, 2)-b12-b16b == 2*8959
    return {"grid_maxima": {"8x16": 3934, "12x16": 8959},
            "prefix_counts": [count8, count12], "histograms": histograms,
            "conditional_multisets_excluded": survivors}



def top(n):
    if n == 1:
        return 0
    if n == 3:
        return ((0,1),2)
    return map_leaves(top(n//2),lambda k:(2*k,2*k+1))


def map_leaves(t, f):
    if isinstance(t, int):
        return f(t)
    return tuple(map_leaves(c,f) for c in t)


def grafts(p, k):
    if p == 1:
        return [0]*k
    if p == 3:
        return [((0,2),1),((1,2),0)]*(k//2)
    h=p//2
    if h==8 and k==12:
        patterns = [37,107,62,78,63,12,18,116,120,25,87,34]
    elif h in [6,8]:
        patterns = [sum((((j%8)&i).bit_count() % 2)<<i for i in range(h)) for j in range(k)]
    else:
        patterns = [2*j for j in range(k)]
    def split(t,word,side):
        return map_leaves(t,lambda i:2*i+(((word>>i)&1)^side))
    g=grafts(h,2*k)
    return [(split(g[2*i],w,0),split(g[2*i+1],w,1)) for i,w in enumerate(patterns)]


def orders(t):
    if isinstance(t,int):
        return [[t]]
    return [z for a in orders(t[0]) for b in orders(t[1]) for z in (a+b,b+a)]


def all_cuts(t,out):
    if isinstance(t,int):
        return [t]
    a,b=(all_cuts(child,out) for child in t)
    out.append((a,b))
    return a+b


def best(t,rank):
    if isinstance(t,int):
        return [t]
    x,y=(best(child,rank) for child in t)
    return x+y if 2*sum(rank[i]>rank[j]for i in x for j in y)<=len(x)*len(y) else y+x


def scan(p,g):
    t=top(p)
    # Inversion masks in row-major triangular coordinates, with the natural order as reference.
    bit={(i,j):1<<(j*(j-1)//2+i) for j in range(p) for i in range(j)}
    pairs=[]
    for u in g:
        assert sorted(all_cuts(u,pairs))==list(range(p))
    masks=[]
    for a,b in pairs:
        if len(a)*len(b)>1:
            masks.append((sum(bit[min(i,j),max(i,j)] for i in a for j in b),
                          sum(bit[j,i] for i in a for j in b if i>j),len(a)*len(b)))
    minimum = 10**9
    n=0
    for seq in orders(t):
        n+=1
        if seq[0]>seq[-1]:
            continue
        mask=sum(bit[y,x]for i,x in enumerate(seq) for y in seq[i+1:] if x>y)
        cost=0
        for m,rev,num in masks:
            k=((mask^rev)&m).bit_count()
            cost+=min(k,num-k)
        if cost<minimum:
            minimum=cost
            layout=seq
    assert n==2**(p-1)
    return minimum,layout,[best(u,{x:i for i,x in enumerate(layout)})for u in g]


def newick(t):
    return str(t) if isinstance(t,int) else '('+newick(t[0])+','+newick(t[1])+')'


def make(p,q):
    cols=grafts(p,q)
    rows=grafts(q,p)
    a,x,co=scan(p,cols)
    b,y,ro=scan(q,rows)
    left=map_leaves(top(p),lambda i:map_leaves(rows[i],lambda j:i*q+j))
    right=map_leaves(top(q),lambda j:map_leaves(cols[j],lambda i:i*q+j))
    lo=[i*q+j for i in x for j in ro[i]]
    right_order=[i*q+j for j in y for i in co[j]]
    rank={v:j for j,v in enumerate(right_order)}
    inv=sum(rank[i]>rank[j] for u,i in enumerate(lo) for j in lo[u+1:])
    assert inv==a+b+p*(p-1)*q*(q-1)//4
    score=([20,24,32,64,24,32,64] if p==8 else [30,36,48,96,32,48,128])
    assert 2*inv + sum(score) == comb(p*q, 2)
    out=dict(n=p*q,left=newick(left)+';',right=newick(right)+';',matching=list(range(p*q)),
             left_order=lo,right_order=right_order,minimum=inv,
             axis_minima=[a,b],block_maxima=score)
    print(json.dumps(out,separators=(',',':')))
    return inv


def solve16():
    from fractions import Fraction
    from functools import cache
    from itertools import product
    from math import comb

    if not __debug__:
        raise RuntimeError("Run without -O.")
    # Every board permits a pair of rows of the same product.
    # These distributions force a score strictly above 52 without conditioning
    # the other fourteen rows on their products.
    even = {
        (16, 0): [((2,0),30), ((3,0),70)],
        (14, 2): [((3,0),3), ((3,1),3), ((3,2),1)],
        (12, 4): [((2,1),4), ((2,2),23), ((2,3),4), ((3,2),46), ((6,0),24)],
        (10, 6): [((2,2),14), ((2,3),38), ((2,4),34), ((5,0),14)],
        (8, 8): [((1,4),17), ((2,4),48), ((4,1),35)],
    }
    # For odd minority size, one distribution per anchor class.
    odd = {
        (15, 1): [
            ((2, 0), 875000),
            ((1, 1), 125000),
        ],
        (13, 3): [
            ((2, 2), 750000),
            ((2, 0), 250000),
        ],
        (11, 5): [
            ((5, 5), 227202),
            ((2, 2), 772798),
        ],
        (9, 7): [
            ((4, 0), 210526),
            ((1, 3), 789474),
        ],
        (16, 0): [
            ((2, 0), 1000000),
        ],
        (14, 2): [
            ((3, 1), 333333),
            ((2, 2), 593939),
            ((2, 0), 72727),
        ],
        (12, 4): [
            ((6, 0), 295775),
            ((2, 2), 704225),
        ],
        (7, 3, 3, 3): [
            ((2, 2, 3, 3), 18437),
            ((2, 3, 2, 3), 18437),
            ((2, 3, 0, 1), 18437),
            ((2, 0, 3, 1), 18437),
            ((2, 2, 0, 0), 18437),
            ((2, 0, 2, 0), 18437),
            ((1, 3, 3, 3), 14999),
            ((0, 3, 1, 2), 39728),
            ((0, 2, 2, 2), 24604),
            ((0, 1, 3, 2), 39728),
            ((1, 1, 1, 3), 172517),
            ((1, 3, 0, 0), 14999),
            ((1, 0, 3, 0), 14999),
            ((0, 2, 1, 1), 24604),
            ((0, 1, 2, 1), 24604),
            ((1, 1, 0, 2), 172517),
            ((1, 0, 1, 2), 172517),
            ((0, 1, 1, 0), 39728),
            ((0, 1, 1, 2), 133830),
        ],
        (6, 4, 4, 2): [
            ((1, 3, 4, 2), 43726),
            ((1, 4, 3, 2), 34046),
            ((2, 0, 3, 1), 6597),
            ((2, 0, 2, 0), 13671),
            ((1, 1, 1, 1), 155201),
            ((0, 2, 2, 2), 69557),
            ((1, 3, 0, 0), 87631),
            ((1, 0, 3, 0), 81214),
            ((0, 2, 1, 1), 149261),
            ((0, 1, 2, 1), 143637),
            ((1, 1, 0, 2), 80766),
            ((1, 0, 1, 2), 77941),
            ((0, 1, 1, 2), 56752),
        ],
        (5, 5, 5, 1): [
            ((0, 5, 5, 0), 10793),
            ((1, 4, 1, 0), 77369),
            ((1, 1, 4, 0), 83946),
            ((0, 2, 3, 1), 123522),
            ((1, 1, 1, 1), 196282),
            ((0, 5, 5, 1), 25610),
            ((2, 0, 4, 0), 212436),
            ((1, 3, 0, 0), 218223),
            ((0, 1, 2, 1), 51819),
        ],
        (5, 5, 3, 3): [
            ((1, 3, 3, 3), 62158),
            ((2, 4, 0, 0), 62158),
            ((0, 5, 1, 0), 2360),
            ((0, 5, 3, 2), 2360),
            ((2, 5, 1, 2), 46766),
            ((0, 2, 2, 2), 107838),
            ((1, 1, 1, 3), 31546),
            ((1, 1, 2, 0), 123278),
            ((0, 2, 1, 1), 107838),
            ((1, 1, 0, 2), 154824),
            ((0, 1, 3, 0), 17368),
            ((1, 0, 2, 1), 208549),
            ((0, 1, 1, 2), 72957),
        ],
        (4, 4, 4, 4): [
            ((1, 3, 3, 3), 178931),
            ((1, 3, 1, 1), 177778),
            ((1, 1, 3, 1), 37127),
            ((1, 1, 1, 3), 35186),
            ((1, 2, 3, 4), 7549),
            ((1, 4, 1, 0), 18629),
            ((1, 1, 4, 0), 43165),
            ((0, 3, 4, 3), 17750),
            ((2, 1, 4, 3), 5312),
            ((2, 0, 3, 1), 186174),
            ((0, 1, 4, 1), 789),
            ((0, 2, 1, 3), 180242),
            ((0, 1, 2, 3), 6066),
            ((1, 1, 0, 4), 45850),
            ((2, 1, 1, 0), 27946),
            ((1, 2, 0, 1), 31505),
        ],
    }

    @cache
    def cell(n, u, k):
        # A group of n columns with u negatives in the target row.
        # A uniform k-subset is negated. Store exact outcome multiplicities.
        return [(u+k-2*j, comb(u,j)*comb(n-u,k-j))
                for j in range(max(0,u+k-n), min(k,u)+1)]

    def expectation(n, terms, u):
        num = 0
        for k, weight in terms:
            assert len(n) == len(k) == len(u) and weight > 0
            count = score = 0
            for outcome in product(*(cell(*v) for v in zip(n,u,k))):
                neg = 0
                ways = 1
                for v, w in outcome:
                    neg += v
                    ways *= w
                count += ways
                score += ways*abs(16-2*neg)
            assert count > 0
            num += weight*Fraction(score, count)
        return num/sum(w for k,w in terms)

    def certify(n, terms, h):
        # Anchor 0 is positive. The binary group index specifies the
        # negative entries of the other anchors.
        a = 2 if len(n) == 2 else 3
        anchors = [(0,)*len(n)] + [
            tuple(v if (i >> j) & 1 else 0 for i,v in enumerate(n))
            for j in range(a-1)]
        base = sum(expectation(n, terms, u) for u in anchors)
        bound = [17,17]
        for u in product(*(range(t+1) for t in n)):
            p = sum(u) % 2
            bound[p] = min(bound[p], expectation(n, terms, u))
        if h is None:
            ans = base + (16-a)*min(bound)
            assert ans > 52
        else:
            m = sum(sum(u) % 2 == 0 for u in anchors)
            assert m <= h and a-m <= 16-h
            ans = base + (h-m)*bound[0] + (16-h-a+m)*bound[1]
            assert ans > 54, (n,h,base,bound,ans)
        return ans

    equal = min(certify(n, terms, None) for n,terms in even.items())
    one = min(certify((16-d,d), odd[16-d,d], 1) for d in range(1,9,2))
    triples = []
    for n in product(range(17), repeat=4):
        if sum(n) != 16 or tuple(sorted(n, reverse=True)) != n:
            continue
        if n[0]+n[1] <= 10 and len({t%2 for t in n}) == 1:
            triples.append(n)
    assert len(triples) == 5
    cases = [(16-d,d) for d in (0,2,4)] + triples
    more = min(certify(n, odd[n], h) for h in (3,5,7) for n in cases)
    # Upper witness via the field-cubing Hadamard twist.
    p = (0,1,3,4,5,6,7,2)
    H = [sum(((i&j).bit_count() % 2) << j for j in range(8)) for i in range(8)]
    K = [sum(((i&p[j]).bit_count() % 2) << j for j in range(8)) for i in range(8)]
    M = [v + (v << 8) for v in H] + [v + ((255 ^ v) << 8) for v in K]
    peak = max(sum(abs(16-2*(x ^ y).bit_count()) for y in M)
               for x in range(1 << 15))
    assert peak == 56
    return dict(G16=56, R16=100, even=str(equal), odd_one=str(one), odd_more=str(more))


def prefix_through_512():
    from fractions import Fraction
    from math import comb

    if not __debug__:
        raise RuntimeError("Run without -O.")

    def value(p, columns):
        return max(sum(abs(p - 2*(x ^ c).bit_count()) for c in columns)
                   for x in range(1 << p))

    def coeff(p, d):
        return Fraction(sum(abs(p-2*x.bit_count())*(-1)**((x & ((1 << d)-1)).bit_count())
                            for x in range(1 << p)), 1 << p)

    def optimal(p, q):
        if p > q:
            return optimal(q, p)
        assert p*q <= 256
        if p == 16:
            assert q == 16
            return 56  # See the separate proof and checker solve16().
        if p == 1:
            return q
        w = coeff(p, 0)
        avg = w*q
        # With one representative for each antipodal class the mean is exact.
        if q % (1 << (p-1)) == 0:
            cols = [j % (1 << (p-1)) for j in range(q)]
            v = value(p, cols)
            assert v == avg
            return v
        assert (p,q) in {(4,4), (8,8), (8,16), (8,32)}
        # Constant absolute sum would require equal antipodal multiplicities.
        assert all(coeff(p,d) != 0 for d in range(2,p+1,2))
        smallest_even_above = 2*(avg//2 + 1)
        if (p,q) == (8,8):
            assert avg + 2*coeff(8,2) > 18
            smallest_even_above = 20
        cols = [sum((((j % p) & i).bit_count() % 2) << i for i in range(p))
                ^ ((j//p) % 2) for j in range(q)]
        assert value(p, cols) == smallest_even_above
        return smallest_even_above

    table = {}
    for k in range(10):
        n = 1 << k
        b = [optimal(1 << i, 1 << (k-1-i)) for i in range(k)]
        twice = comb(n, 2)-sum(b)
        assert twice % 2 == 0
        table[n] = twice//2
    assert list(table.values()) == [0, 0, 1, 9, 48, 220, 948, 3934, 16044, 64828]
    return table


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that assertions are enabled.")
    certify(9, True, 64824)
    first = certify(9, False, 64828)
    certify(10, True, 260672)
    certify(10, False, 260676)
    certify(11, False, 1045572)
    exact = solve16()
    assert exact["G16"] == 56 and exact["R16"] == 100
    table = prefix_through_512()
    assert table[512] == first
    print(json.dumps({"switching": exact, "prefix_maxima": table}))
    reps, total = prove_rectangular_optimum()
    print(json.dumps({"orbits": reps, "normalized_character_sets": total}))
    assert make(8,16) == 3934
    assert make(12,16) == 8959
    print(json.dumps(grid_proof()))
    print(json.dumps({"interval": [str(first), str(first)]}))


if __name__ == '__main__':
    main()
