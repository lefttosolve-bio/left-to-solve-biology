"""Exact minimum over all layouts for an explicit height-19 tanglegram."""
import base64
import json
import zlib
from itertools import product
from math import comb


# GF(4) represented by a+b*X -> a+2*b, X^2=X+1.
MUL = ((0,0,0,0), (0,1,2,3), (0,2,3,1), (0,3,1,2))
P = [(0,0,1),(0,1,0),(0,1,1),(1,0,0),
     (1,0,1),(1,2,0),(1,2,3),(1,3,1)]
V = list(product(range(4), repeat=3))


def dot(a,b):
    return MUL[a[0]][b[0]] ^ MUL[a[1]][b[1]] ^ MUL[a[2]][b[2]]


def entry(r,c):
    i,j = divmod(r,4)
    t,s = divmod(c,128)
    k = dot(P[i], V[t])
    return 1-2*(((s>>i)+(j&k).bit_count()+(r==31)*(t&1))&1)


def price(flat,hit):
    # Average over the eight signs, then multiply by 128.
    total = sum(comb(flat,i)*comb(hit,j)*abs(2*(flat-2*i)+4*(hit-2*j))
                for i in range(flat+1) for j in range(hit+1))
    quotient, rem = divmod(128*total, 1<<(flat+hit))
    if rem:
        raise ArithmeticError('nonintegral sign sum')
    return quotient


def verify():
    groups = []
    for g in range(8):
        reps = {}
        for signs in product((1,-1),repeat=4):
            values = tuple(abs(sum(signs[j]*entry(4*g+j,128*t) for j in range(4)))
                           for t in range(64))
            assert set(values) <= {0,2,4}
            reps[values] = signs
        groups.append(reps)
    assert list(map(len,groups)) == [5]*7+[8]
    cost = [[price(f,h) for h in range(9-f)] for f in range(9)]
    def options(reps):
        return [(sum(1<<i for i,v in enumerate(a) if v==2),
                 sum(1<<i for i,v in enumerate(a) if v==4),s)
                for a,s in reps.items()]
    parts = list(map(options,groups))
    best = -1
    for first in product(*parts[:7]):
        f = sum(bool(x) for x,y,s in first)
        hist = [(1<<64)-1]
        for flat,hit,_ in first:
            if flat:
                assert flat == (1<<64)-1 and not hit
                continue
            hist = [(x&~hit)|(y&hit) for x,y in zip(hist+[0],[0]+hist)]
        for flat,hit,signs in parts[7]:
            score = sum((mask&flat).bit_count()*cost[f+1][h]
                      + (mask&hit).bit_count()*cost[f][h+1]
                      + (mask&~(flat|hit)).bit_count()*cost[f][h]
                        for h,mask in enumerate(hist))
            if score > best:
                best = score
                alpha = sum((s for x,y,s in first),())+signs
    return best,alpha


"""Exact sign optimum for two independent H32 column indices and a relative sign."""

def block64():
    from itertools import permutations, product

    def walsh(x):
        a = list(x)
        d = 1
        while d < len(a):
            for i in range(len(a)):
                if not i & d:
                    a[i], a[i+d] = a[i]+a[i+d], a[i]-a[i+d]
            d *= 2
        return a

    # Every sign function on F_2^5 splits into two independent sign halves
    # (u,v) on F_2^4. Multiplying both halves by the same affine character
    # shifts all frequencies together and optionally negates all outputs.
    # Exactly one such character makes u positive at 0,e1,e2,e3,e4.
    # Independently negating v swaps the two output halves, so take v[0]=1.
    def spectra(free, signed=False):
        out = {}
        for signs in product((1,-1), repeat=len(free)):
            x = [1]*16
            for i,t in zip(free,signs):
                x[i] = t
            out.setdefault(tuple(walsh(x) if signed else map(abs,walsh(x))), x)
        return out
    left = spectra([i for i in range(16) if i.bit_count() >= 2],True)
    right = spectra(range(1,16))
    # Common permutations of the four coordinate bits permute the Walsh
    # indices in both halves and preserve all normalization conditions.
    perms = [[sum(1 << p[j] for j in range(4) if i & (1 << j))
              for i in range(16)] for p in permutations(range(4))]
    hist = {}
    for a,u in left.items():
        if any(tuple(a[i] for i in p) < a for p in perms):
            continue
        for b,v in right.items():
            # For the two H32 outputs with this low index, absolute
            # values are |x|+y and ||x|-y|. Flipping position zero replaces x by x-2.
            values = []
            changed = []
            for x,y in zip(a,b):
                changed.extend((abs(x-2)+y,abs(abs(x-2)-y)))
                x=abs(x)
                values.append(x+y)
                values.append(abs(x-y))
            hist.setdefault((tuple(sorted(values)),tuple(sorted(changed))),u+v)


    singles = sorted({h for pair in hist for h in pair})
    assert len(singles) == 40
    cost = {(a,b):2*sum(max(x,y) for x in a for y in b)
            for a in singles for b in singles}
    best=-1
    for (a,aa),u in hist.items():
        for (b,bb),v in hist.items():
            val=cost[a,b]+cost[aa,bb]
            if val>best:
                best,witness=val,u+v
    return best,witness,len(hist)

def _order(signs, n):
    if len(signs) != n-1 or any(type(t) is not int or t not in (-1, 1) for t in signs):
        raise ValueError("expected n-1 integer BFS signs")
    # Number the heap from 1; once we reach n, the node is a leaf.
    stack = [1]
    while stack:
        v = stack.pop()
        if v >= n:
            yield v-n
        else:
            first = 2*v + (signs[v-1] < 0)
            stack.append(first ^ 1)
            stack.append(first)


def crossing_count(matching, left, right):
    n = len(matching)
    if n <= 0 or n & (n-1):
        raise ValueError("leaf count must be a power of two")
    position = [0]*n
    for i, leaf in enumerate(_order(right, n), 1):
        position[leaf] = i
    used = bytearray(n)
    tree = [0]*(n+1)
    inversions = 0
    for seen, leaf in enumerate(_order(left, n)):
        y = matching[leaf]
        if type(y) is not int or not 0 <= y < n or used[y]:
            raise ValueError("matching must be a permutation of 0,...,n-1")
        used[y] = 1
        # Count previously seen matches strictly to the right of y.
        inversions += seen
        i = position[y]
        while i:
            inversions -= tree[i]
            i &= i-1
        i = position[y]
        while i <= n:
            tree[i] += 1
            i += i & -i
    return inversions


HEIGHT = 19
N = 1 << HEIGHT


def dot_sign(x, y):
    return 1 - 2*((x & y).bit_count() % 2)


def latin():
    # Latin square graph on Z/6. Sign -1 marks distinct adjacent cells.
    def a(i, j):
        x, y = divmod(i, 6)
        u, v = divmod(j, 6)
        return 1 - 2*int(i != j and (x == u or y == v or (x+y-u-v) % 6 == 0))

    H = [[a(i,j) for j in range(36)] for i in range(36)]
    assert all(sum(x*y for x,y in zip(u,v)) == 36*(i==j)
               for i,u in enumerate(H) for j,v in enumerate(H))
    keep = [i for i in range(36) if i not in (0,3,18,21)]
    M = [[H[i][j] for j in keep] for i in keep]
    w = [-1,1,1,-1,1,-1,-1,-1,1,1,-1,1,1,-1,1,-1,
         1,-1,-1,1,-1,1,-1,1,-1,1,1,-1,1,1,-1,-1]
    assert all(abs(sum(x*y for x,y in zip(w,col))) == 6 for col in zip(*M))
    return M, w


def layer(m):
    r = 1 << m
    c = (N//2)//r
    if m <= 3:
        def cell(i,j):
            return 1 if not i else 1-2*((j>>(i-1))&1)
        best = c if r == 1 else (r*c*comb(r,r//2))//(1<<r)
        alpha = [1]*r
    elif m == 4:
        # x_0=1, x_1,...,x_14 unrestricted, product x_1...x_7*x_15=1.
        def cell(i,j):
            if i == 15:
                return 1-2*((j & 127).bit_count()%2)
            return 1 if not i else 1-2*((j>>(i-1))&1)
        sums = [sum(cell(i,j) for i in range(r)) for j in range(c)]
        scores = [sum(abs(x-2*b*cell(15,j)) for j,x in enumerate(sums))
                  for b in range(2)]
        best = max(scores)
        alpha = [1]*15 + [1-2*scores.index(best)]
    elif m == 5:
        cell = entry
        best, alpha = verify()
    elif m == 6:
        def cell(i,j):
            tag = -1 if j>=2048 and i%32==0 else 1
            if i < 32:
                return tag*dot_sign(i,j&31)
            return tag*dot_sign(i-32,(j>>5)&31)*(1-2*((j>>10)&1))
        best, alpha, types = block64()
        assert types == 156
    else:
        if m == 8:
            M,w = [[1]],[1]
            q = 16
        else:
            M,w = latin()
            q = 2 if m == 7 else 4
        d = q*q
        assert len(M)*d == r
        def cell(i,j):
            return M[i//d][(j%r)//d]*dot_sign(i%d,j%d)
        alpha = [w[i//d]*dot_sign((i%d)//q,i%q) for i in range(r)]
        best = c*q*(6 if m != 8 else 1)
    assert len(alpha)==r and set(alpha)<= {-1,1}
    rows = [bytes(int(cell(i,j)<0) for j in range(c)) for i in range(r)]
    sums = [sum(a*(1-2*b) for a,b in zip(alpha,col)) for col in zip(*rows)]
    assert sum(map(abs,sums)) == best
    beta = [1 if x>=0 else -1 for x in sums]
    print(json.dumps(dict(rows=r,cols=c,score=best)))
    return rows,list(alpha),beta,best


def pack(bits):
    raw = bytearray((len(bits)+7)//8)
    for i,b in enumerate(bits):
        raw[i//8] |= b << (i%8)
    return base64.b64encode(zlib.compress(raw,9)).decode('ascii')


def main():
    blocks = [layer(i) for i in range(10)]
    left, right = [], []
    total = 0
    for k in range(HEIGHT):
        rows,a,b,score = blocks[min(k,18-k)]
        total += score
        left.extend(a if k<=9 else b)
        right.extend(b if k>=9 else a)
    y = [0]*N
    for t in range(HEIGHT):
        k = 18-t
        rows = blocks[min(k,t)][0]
        for x,v in enumerate(y):
            u = x>>(t+1)
            bit = rows[u][v] if k<=t else rows[v][u]
            y[x] = 2*v + (((x>>t)&1)^bit)
    assert sorted(y) == list(range(N))
    pairs = N*(N-1)//2
    assert (pairs-total)%2 == 0
    result = (pairs-total)//2
    assert result > (pairs//2 - HEIGHT*N//4)
    assert crossing_count(y,left,right) == result
    # Both parent arrays use a single common delta stream, root omitted.
    print(json.dumps(dict(n=N,parents_delta=pack(bytes(i%2 for i in range(2*N-3))),
                          matching_prefix=[pack(b''.join(b[0])) for b in blocks],
                          left_flips=pack(bytes(x<0 for x in left)),
                          right_flips=pack(bytes(x<0 for x in right)))))
    print(json.dumps(dict(interval=[str(result)]*2)))


if __name__ == '__main__':
    main()
