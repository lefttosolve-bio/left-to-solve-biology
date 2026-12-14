"""CETRISx2 | exact minimum crossing counts on three rectangular trees.
Python 3.12 and NumPy. Numerical inputs and derivations are in README.md.
"""
import base64
import json
import lzma
from functools import cache
import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

# 16 x 384. A 7-bit character table and two extra translates.
P = (0,1,2,4,8,16,32,64,55,69,9,67,70,17,25,30)
# Points reported by sturdy4days, PR 543
Q = (0,1,2,4,8,16,32,64,128,256,246,216,297,436,135,434)
R = (0,1,2,4,8,16,32,64,128,225,94,171,205,119,219,51,208,68,
     47,89,124,181,54,230,147,25,142,6,250,241,197,125)
# 64 x 64 ternary design and 32 x 192 shifts reported by woud420, PR 301
WORD = "2213030133033012303002001222202320022021032233231331212213022201"
PERM = ((0,1,2),(0,2,1),(1,0,2),(2,1,0))
SHIFT = (660049918,2265280681,740026213)


def char_table(points, count, offsets=(0,)):
    base = [sum(((x & j).bit_count() % 2) << i for i,x in enumerate(points))
            for j in range(count)]
    return [c ^ u for u in offsets for c in base]


def max_score(r, cols):
    # Quotient by sign translations. Verify each generator on the full set.
    full = (1 << r) - 1
    signed = set(cols) | {full ^ c for c in cols}
    assert 0 in signed and len(signed) == 2*len(cols)
    pivots = {}
    for g in sorted(signed, reverse=True):
        z = g
        while z and z.bit_length()-1 in pivots:
            z ^= pivots[z.bit_length()-1]
        if z and all(c ^ g in signed for c in signed):
            pivots[z.bit_length()-1] = z
    f = [i for i in range(r) if i not in pivots]
    assert len(f) <= 25
    a = np.array([[1-2*((c >> i) & 1) for c in cols] for i in range(r)],
                 dtype=np.int8)
    def sums(ix):
        bits = (np.arange(1 << len(ix))[:,None] >> np.arange(len(ix))) & 1
        return (1-2*bits).astype(np.int8) @ a[ix]
    cut = len(f)//2
    left, right = sums(f[:cut]), sums(f[cut:])
    left += a[list(pivots)].sum(axis=0,dtype=np.int8)
    peak, mask = -1, 0
    for start in range(0,len(left),8):
        s = np.abs(left[start:start+8,None,:] + right[None,:,:]).sum(axis=2,dtype=np.int16)
        v = int(s.max())
        if v > peak:
            u,w = divmod(int(s.argmax()),len(right))
            number = (start+u) | (w << cut)
            mask = sum(((number >> b) & 1) << i for b,i in enumerate(f))
            peak = v
    return peak, mask


@cache
def base_block(r, wide):
    if r < 16:
        cols = list(range(0,1 << r,2))
        mask, peak = 0, max(sum(abs(r-2*(x ^ c).bit_count()) for c in cols)
                            for x in range(1 << r))
    elif r <= 32:
        if wide:
            cols = char_table(Q,512) if r == 16 else char_table(R,256)
        elif r == 16:
            cols = char_table(P,128,(0,106 << 8,143 << 8))
        else:
            g,u,v = SHIFT
            cols = char_table(range(32),32,(0,u,v,g,g^u,g^v))
        peak, mask = max_score(r,cols)
    else:
        assert r in (64,128)
        cols = char_table([i % 64 for i in range(r)],64)
        # Six-bit Walsh block, repeated vertically if r = 128.
        mask = sum((((i & (i >> 1) & 21).bit_count())%2) << i for i in range(r))
        peak = 8*r
    dots = [r-2*(mask ^ c).bit_count() for c in cols]
    assert sum(map(abs,dots)) == peak
    return cols,peak,mask,[int(v < 0) for v in dots]


def layers(bits,n):
    ans = []
    for k in range(bits):
        r = 1 << k
        cols,val,x,y = base_block(r,n==49152)
        m,rem = divmod(n,2*r*len(cols))
        assert m > 0 and not rem
        ans.append((cols*m,val*m,x,y*m))
    return ans


def ternary_check():
    M = []
    for letter in WORD:
        p = PERM[int(letter)]
        a = [[0,0],[0,0]]
        for x,y in ((0,1),(0,2),(1,2)):
            a[x][min(p[x],p[y])] += 1 if p[x]<p[y] else -1
        assert a[1][0]==a[0][1]
        M.append((a[0][0],a[0][1],a[1][1]))
    assert len(M)==64
    for h in range(64):
        u,v,w = [sum(m[k]*(-1)**((h & i).bit_count()) for i,m in enumerate(M))
                 for k in range(3)]
        for s in [-1,1]:
            a,c = 20+s*u,12+s*w
            assert min(a,c)>=0 and a*c>=v*v
        if not h:
            assert u+2*v+w==32
    return 64*32


def bottom_map(bundle,blocks):
    # Invertible rule between opposite top labels and positions in a bundle.
    size = 1 << len(blocks)
    out = []
    for i in range(size):
        w = 0
        for l,(cols,_,_,_) in enumerate(reversed(blocks)):
            col = (bundle << l) | w
            toggle = (cols[col] >> (i >> (l+1))) & 1
            w = 2*w + (((i >> l) & 1) ^ toggle)
        out.append(w)
    for l in range(len(blocks)+1):
        assert len({(i >> l, w >> (len(blocks)-l)) for i,w in enumerate(out)})==size
    return out


def positions(top,other):
    out = []
    for i in range(1 << len(top)):
        a = 0
        for k,(_,_,x,_) in enumerate(top):
            d = len(top)-1-k
            a = 2*a + (((i >> d) ^ (x >> (i >> (d+1)))) & 1)
        for c in range(3):
            bundle = 3*i+c
            for w in range(1 << len(other)):
                b = 0
                for l,(_,_,_,y) in enumerate(reversed(other)):
                    d = len(other)-1-l
                    j = (bundle << l) | (w >> (d+1))
                    b = 2*b + (((w >> d) & 1) ^ y[j])
                out.append(((3*a+c) << len(other)) + b)
    assert sorted(out)==list(range(len(out)))
    return out


def inversions(a):
    bit = [0]*(len(a)+1)
    inv = 0
    for x in reversed(a):
        k = x
        while k:
            inv += bit[k]
            k -= k & -k
        k = x+1
        while k<len(bit):
            bit[k] += 1
            k += k & -k
    return inv


def tree(groups,width):
    def pair(a,b):
        return '('+a+','+b+')'
    def join(v):
        while len(v)>1:
            v = [pair(a,b) for a,b in zip(v[::2],v[1::2],strict=True)]
        return v[0]
    def bundle(j):
        return join([str(j*width+i) for i in range(width)])
    return join([pair(bundle(b),pair(bundle(b+1),bundle(b+2)))
                 for b in range(0,3*groups,3)]) + ';'


def certify(b,expected):
    A,B = 64,1 << b
    n = 3*A*B
    L,H = layers(6,n),layers(b,n)
    U = [bottom_map(u,H) for u in range(3*A)]
    V = [bottom_map(v,L) for v in range(3*B)]
    match = [-1]*n
    for i in range(A):
        for j in range(B):
            for c,d in enumerate(PERM[int(WORD[i ^ (j%64)])]):
                u,v = 3*i+c,3*j+d
                x,y = u*B+U[u][j],v*A+V[v][i]
                assert match[x]==-1
                match[x] = y
    assert sorted(match)==list(range(n))
    scores = [t[1] for t in L]+[ternary_check()*(B//64)]+[t[1] for t in reversed(H)]
    X,Y = positions(L,H),positions(H,L)
    order = [None]*n
    for i,j in enumerate(match):
        order[X[i]] = Y[j]
    crt = inversions(order)
    assert crt==expected and 2*crt+sum(scores)==n*(n-1)//2
    print(n,scores,sum(scores),crt)
    return dict(n=n,L=tree(A,B),R=tree(B,A),matching=match,scores=scores,minimum=crt)


if __name__=='__main__':
    data = [certify(6,37729272),certify(7,150955248),certify(8,603898964)]
    raw = json.dumps(data,separators=(',',':')).encode()
    packed = base64.b64encode(lzma.compress(raw)).decode()
    assert json.loads(lzma.decompress(base64.b64decode(packed)))==data
    assert len(packed)<990000
    print(packed)
    print(json.dumps(dict(interval=[str(data[-1]['minimum'])]*2)))
