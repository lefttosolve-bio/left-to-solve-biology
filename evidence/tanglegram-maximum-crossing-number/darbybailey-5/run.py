"""CETRISx2 | exact minimum crossing counts on three ternary constructions.
Python 3.12 and NumPy. Numerical inputs and derivations are in README.md.
"""
import base64
import json
import lzma
from functools import cache
import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

import hashlib

# First two sets from dotneet PR 513. Last two in native orbit order, PR 615.
P16 = [0,1,2,4,8,16,32,64,128,256,512,679,978,633,461,387]
P32 = {
    9: (0,1,2,4,8,16,32,64,128,256,45,116,147,429,71,479,
        480,444,285,54,248,451,235,65,314,245,226,442,404,90,139,303),
    10: (768, 0, 234, 65, 92, 159, 104, 358, 494, 324, 341, 409, 214, 62, 116, 37, 185, 814, 948, 981, 825, 886, 758, 654, 676, 533, 713, 310, 382, 292, 437, 473),
    11: (1024, 1792, 68, 105, 94, 229, 150, 347, 483, 402, 333, 359, 1617, 1775, 1690, 1612, 1640, 546, 573, 695, 635, 723, 1806, 1797, 1798, 1796, 1801, 1112, 1249, 1183, 1098, 1132)
}

# New designs found by a separate search. Verification requires no search.
PERM = ((0,1,2),(0,2,1),(1,0,2),(2,1,0))
DESIGN = {
    128: (28,20,"32100202232210012030022323322201230323033032001230233113002210222020311013303013302332303320201020032222302033030232331012033321"),
    256: (44,28,"0032323223303331233300210330332030322232002231332221232300301233213231020032230031030213022321302323031020320130320210333030223202212003330220200112232211331222023310003212213233222031022101302132002033033231200213133303203333230213222222010120001012010312"),
}
SEEDS = (
    0x4e4e34c61abc60ac7d5b5013cd48115c,
    0xeaa64d1bc5e91494002d67a93ca414d9,
    0x8ac13024487096bb8798be09d7019fc9,
)

def circulants():
    cols = []
    D = [12,12,14]
    G = [[3192*int(i==j) for j in range(128)] for i in range(128)]
    for seed,d in zip(SEEDS,D,strict=True):
        assert 128-2*seed.bit_count()==d and seed.bit_length()<=128
        C = [(seed >> k) | ((seed & ((1 << k)-1)) << (128-k)) for k in range(128)]
        cols += C
        for i in range(128):
            for j in range(128):
                G[i][j] -= (84//d)*(128-2*(C[i]^C[j]).bit_count())
    assert all(sum(row)==0 for row in G)
    # Bareiss elimination of leading 127-square block. Each pivot is
    # a leading principal minor. Exact division is checked entry by entry.
    den=1
    for k in range(127):
        pivot=G[k][k]
        assert pivot>0
        for i in range(k+1,127):
            for j in range(i,127):
                q,r = divmod(pivot*G[i][j]-G[k][i]*G[k][j],den)
                assert r==0
                G[i][j]=q
        den=pivot
    return cols,128*sum(D),0

def char_table(points, count):
    return [sum(((x & j).bit_count() % 2) << i for i,x in enumerate(points))
            for j in range(count)]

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
    for start in range(0,len(left),2):
        s = np.abs(left[start:start+2,None,:] + right[None,:,:]).sum(axis=2,dtype=np.int32)
        v = int(s.max())
        if v > peak:
            u,w = divmod(int(s.argmax()),len(right))
            number = (start+u) | (w << cut)
            mask = sum(((number >> b) & 1) << i for b,i in enumerate(f))
            peak = v
    return peak, mask



@cache
def base_block(r,d):
    if r < 16:
        cols = list(range(0,1 << r,2))
        mask,peak = 0,max(sum(abs(r-2*(x^c).bit_count()) for c in cols)
                          for x in range(1 << r))
    elif r==16:
        if d==9:
            cols = char_table(P16,1024)
        else:
            cols = [c for c in range(0,65536,2)
                    if all((c&m).bit_count()%2==0 for m in (0xaaaa,0xcccc,0xf0f0,0xff00))]
        peak,mask = max_score(r,cols)
        assert peak==(3232 if d==9 else 6440)
    elif r==32:
        cols = char_table(P32[d],1<<d)
        peak,mask = max_score(r,cols)
        assert peak=={9:2396,10:4708,11:9308}[d]
    elif r==128:
        cols,peak,mask=circulants()
    else:
        assert r in (64,256)
        cols=char_table(range(r),r)
        mask=sum(((i&(i>>1)&85).bit_count()%2)<<i for i in range(r))
        peak=r*(8 if r==64 else 16)
    dots=[r-2*(mask^c).bit_count() for c in cols]
    assert sum(map(abs,dots))==peak
    return cols,peak,mask,[int(v<0) for v in dots]


def layers(bits,n):
    ans=[]
    for k in range(bits):
        r = 1<<k
        d = (n//192).bit_length()-1 if r in (16,32) else 0
        cols,val,x,y=base_block(r,d)
        m,rem = divmod(n,2*r*len(cols))
        assert m>0 and not rem
        ans.append((cols*m,val*m,x,y*m))
    return ans


def ternary_check(A):
    P,Q,word=DESIGN[A]
    M = []
    for letter in word:
        p = PERM[int(letter)]
        a = [[0,0],[0,0]]
        for x,y in ((0,1),(0,2),(1,2)):
            a[x][min(p[x],p[y])] += 1 if p[x]<p[y] else -1
        assert a[1][0]==a[0][1]
        M.append((a[0][0],a[0][1],a[1][1]))
    assert len(M)==A
    for h in range(A):
        u,v,w = [sum(m[k]*(-1)**((h & i).bit_count()) for i,m in enumerate(M))
                 for k in range(3)]
        for s in [-1,1]:
            a,c = P+s*u,Q+s*w
            assert min(a,c)>=0 and a*c>=v*v
        if not h:
            assert u+2*v+w==P+Q
    return A*(P+Q)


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
    n=3*groups*width
    p=np.zeros(2*n-1,dtype='<u4')
    nxt=n
    def pair(u,v):
        nonlocal nxt
        z=np.arange(nxt,nxt+len(u),dtype='<u4')
        nxt+=len(u)
        p[u]=p[v]=z
        return z
    level=np.arange(n,dtype='<u4')
    while len(level)>3*groups:
        level=pair(level[::2],level[1::2])
    level=pair(level[::3],pair(level[1::3],level[2::3]))
    while len(level)>1:
        level=pair(level[::2],level[1::2])
    assert nxt==2*n-1 and level[0]==2*n-2
    assert np.all(p[:-1]>np.arange(2*n-2))
    assert np.all(np.bincount(p[:-1])[n:]==2)
    return p[:-1]


def certify(a,b,expected):
    A,B = 1 << a,1 << b
    n = 3*A*B
    L,H = layers(a,n),layers(b,n)
    U = [bottom_map(u,H) for u in range(3*A)]
    V = [bottom_map(v,L) for v in range(3*B)]
    match = [-1]*n
    for i in range(A):
        for j in range(B):
            for c,d in enumerate(PERM[int(DESIGN[A][2][(i ^ j)%A])]):
                u,v = 3*i+c,3*j+d
                x,y = u*B+U[u][j],v*A+V[v][i]
                assert match[x]==-1
                match[x] = y
    assert sorted(match)==list(range(n))
    scores = [t[1] for t in L]+[ternary_check(A)*(B//A)]+[t[1] for t in reversed(H)]
    X,Y = positions(L,H),positions(H,L)
    order = [None]*n
    for i,j in enumerate(match):
        order[X[i]] = Y[j]
    crt = inversions(order)
    assert crt==expected and 2*crt+sum(scores)==n*(n-1)//2
    # Negative control: interchange two neighboring left leaves (siblings).
    # Their relative order changes once. The chosen order must be optimal.
    order[0],order[1] = order[1],order[0]
    changed = inversions(order)
    assert changed == crt + 1
    print(n,scores,sum(scores),crt,'one cherry reversed:',changed,flush=True)
    # Store every edge as a pair of leaf IDs. Sorting by bundle and
    # right group makes the lossless encodings smaller.
    labels=np.arange(n,dtype='<u4')
    partners=np.asarray(match,dtype='<u4')
    key=(labels//B)*B+(partners//(3*A))
    idx=np.argsort(key)
    assert np.all(key[idx]==labels)
    arrays=[tree(A,B),tree(B,A),labels[idx],partners[idx]]
    encoded=[]
    for t in arrays:
        raw=t.tobytes()
        # Reversible bit-plane shuffle. No reconstruction from the design.
        bits=np.unpackbits(t.view(np.uint8).reshape(-1,4),axis=1).T
        shuffled=np.packbits(bits).tobytes()
        packed=lzma.compress(shuffled,preset=3)
        check=np.unpackbits(np.frombuffer(lzma.decompress(packed),dtype=np.uint8))
        assert np.packbits(check.reshape(32,-1).T).tobytes()==raw
        encoded.append(dict(sha256=hashlib.sha256(raw).hexdigest(),
                            data=base64.b64encode(packed).decode()))
    return dict(n=n,L=encoded[0],R=encoded[1],matching=encoded[2:],scores=scores,minimum=crt)




if __name__=='__main__':
    records=[certify(7,8,2415757324),certify(8,8,9663351388),certify(8,9,38654049788)]
    payload=json.dumps(records,separators=(',',':'))
    assert len(payload)<980000
    print(payload)
    print(json.dumps(dict(interval=[str(records[-1]['minimum'])]*2)))
