"""Exact tanglegram minimum on 2**24 leaves. Python 3.12 and NumPy.
No network, no stored inputs, one process. For a decoder see README.md.
"""
import base64
from collections import Counter
from functools import cache
import hashlib
import json
from math import comb
import lzma
import sys
import numpy as np

if not __debug__:
    raise RuntimeError("run with assertions")
N=1<<24
D=1<<12

# The order-512 table is the matching construction in our preceding witness,
# commit 978e80f8b14ffc28b9899d172dc5f887fad34e88.
@cache
def walsh_spectra():
    # All 32-coordinate spectra, divided by two and in absolute value,
    # encoded by their cumulative histograms at 0 through 15.
    H=np.array([[1-2*((i&j).bit_count()&1) for i in range(16)] for j in range(16)],dtype=np.int16)
    U=1-2*((np.arange(65536)[:,None]>>np.arange(16))&1).astype(np.int16)
    V=np.unique(abs(U@H),axis=0)
    assert len(V)==2261
    # A common character translates the two spectra. Permuting the four
    # bits jointly also preserves the resulting multiset of magnitudes.
    reps=[]
    import itertools
    permutations=np.array([[sum(((j>>q)&1)<<p[q] for q in range(4)) for j in range(16)] for p in itertools.permutations(range(4))])
    for t in V:
        if max(t)!=t[0]:continue
        if tuple(t)==max(tuple(w) for w in t[permutations]):reps.append(t)
    catalog=set()
    for u in reps:
        Z=np.sort(np.c_[u+V,abs(u-V)]//2,axis=1)
        catalog.update(map(tuple,np.unique(Z,axis=0)))
    assert len(catalog)==40
    return (np.array(sorted(catalog))[:,:,None]<=np.arange(16)).sum(axis=1)

def char_table(points, count):
    return [sum(((x & j).bit_count() % 2) << i for i,x in enumerate(points))
            for j in range(count)]

def weighted_profiles(A,limit):
    # For each sorted list of 32 weights with values 0..8 retain the
    # least deficit 3072 + sum_i (24 w_i^2 - 17 a_i w_i), up to limit.
    result={}
    for i,a in enumerate(A):
        C=[[24*w*w-17*x*w for w in range(9)] for x in a]
        R=[0]*33
        for j in range(31,-1,-1):
            R[j]=R[j+1]+min(C[j])
        assert R[0]+3072>=0
        def generate(j,p,w,b):
            if b+R[j]>limit:
                return
            if j==32:
                v=tuple(p.count(q) for q in range(9))
                if v not in result or result[v][0]>b:
                    result[v]=(b,i)
                return
            for q in range(w+1):
                generate(j+1,p+[q],q,b+C[j][q])
        generate(0,[],8,3072)
    return result


def parent_profiles(u,v,need=False):
    # Match equal-parity weights i,j with i+j <= r. Replace each pair
    # by (i+j)/2 and |i-j|/2 in the parent list.
    r=len(u)-1
    S=[0]*(r//2+1)
    seq=[]
    V=list(v)
    def choose(i):
        if i<=1:
            if sum(V[::2])!=u[0] or sum(V[1::2])!=u[1]:
                return
            L=S.copy()
            for j,t in enumerate(V):
                L[j//2]+=t
                L[(j+1)//2]+=t
            tail=[(j%2,j,t) for j,t in enumerate(V) if t]
            yield tuple(L),tuple(seq+tail) if need else None
            return
        if u[i]==0:
            yield from choose(i-1)
            return
        def split(j,n):
            if not n:
                yield from choose(i-1)
                return
            if j<0:
                return
            low=max(0,n-sum(V[i%2:j:2]))
            hi=min(V[j],n)
            for h in range(low,hi+1):
                V[j]-=h
                S[(i+j)//2]+=h
                S[abs(i-j)//2]+=h
                if need and h:
                    seq.append((i,j,h))
                yield from split(j-2,n-h)
                if need and h:
                    seq.pop()
                V[j]+=h
                S[(i+j)//2]-=h
                S[abs(i-j)//2]-=h
        yield from split(r-i,u[i])
    if sum(u[1::2])==sum(v[1::2]):
        yield from choose(r)


def weight_merge(P,limit):
    groups={}
    out={}
    for x,item in P.items():
        groups.setdefault(sum(x[1::2]),[]).append((item[0],x))
    for grp in groups.values():
        grp.sort()
        for j,(hi,v) in enumerate(grp):
            for i in range(j+1):
                lo,u=grp[i]
                c=lo+hi
                if c>limit:
                    break
                for w,_ in parent_profiles(u,v):
                    if w not in out or c<out[w][0]:
                        out[w]=(c,u,v)
    return out


@cache
def matrix512():
    A=sorted(tuple(2*sum(int(t)<32-j for t in row) for j in range(32))
             for row in walsh_spectra())
    P=weighted_profiles(A,112)
    Q=weight_merge(P,112)
    R=weight_merge(Q,112)
    assert min(t[0] for t in R.values())==68
    S=weight_merge(R,224)
    assert tuple(map(len,(P,Q,R,S)))==(4857,1450,91,19)
    best,start=min((S[w][0]+S[w[::-1]][0],w) for w in S if w[::-1] in S)
    assert best==316
    peak=2*(98304-best)//17
    assert 17*peak==2*(98304-best) and peak==11528

    # Materialize the pairing tree. At a leaf, larger magnitudes are
    # assigned larger weights. All ties are resolved deterministically.
    known={1:859574016,2:902170368,9:205456128,20:66846720,23:104464640}
    def construct(depth,w):
        if depth==0:
            i=P[w][1]
            mask=known[i]
            L=char_table(range(32),32)
            L.sort(key=lambda c:abs(32-2*(c^mask).bit_count()))
            assert tuple(abs(32-2*(c^mask).bit_count()) for c in L[::-1])==A[i]
            seq=[]
            for count in w:
                seq.append(L[:count])
                del L[:count]
            return mask,seq
        if depth==4:
            u,v=start,start[::-1]
            pairs=[(1,0,u[1]),(0,1,u[0])]
        else:
            _,u,v=(P,Q,R,S)[depth][w]
            pairs=next(t for z,t in parent_profiles(u,v,True) if z==w)
        left,B=construct(depth-1,u)
        right,C=construct(depth-1,v)
        r=32<<(depth-1)
        mask=left+(right<<r)
        seq=[[] for _ in w]
        for i,j,count in pairs:
            for _ in range(count):
                x=B[i].pop()+(C[j].pop()<<r)
                y=x^((1<<r)-1)
                if abs(r-(x^mask).bit_count())<abs(r-(y^mask).bit_count()):
                    x,y=y,x
                if depth==4:
                    seq[0].extend((x,y))
                else:
                    seq[(i+j)//2].append(x)
                    seq[abs(i-j)//2].append(y)
        assert all(not t for t in B+C) and tuple(map(len,seq))==w
        return mask,seq
    mask,(cols,)=construct(4,(512,))
    return cols,peak,mask



# All matrices below have rows indexed by the shorter prefix. Bit 1 means -1.
def parity(n):
    v=np.zeros(n,np.uint8)
    p=1
    while p<n:
        v[p:2*p]=v[:p]^1
        p*=2
    return v

def bits(x,r):
    return np.array([(x>>i)&1 for i in range(r)],np.uint8)

def walsh(n):
    j=np.arange(n,dtype=np.uint32)
    return parity(n)[j[:,None]&j]

def dual32():
    labels=[1<<j for j in range(18)]+[
        166457,192600,26045,212179,127770,56359,14597,171075,
        256863,37708,202623,181959,29164,0]
    index=np.arange(1<<18,dtype=np.uint32)
    P=parity(1<<18)
    cols=np.stack([P[index&i] for i in labels])
    # Fourier transform of |32-2wt(x)| at a weight-j character.
    C=np.array([sum((-1)**a*abs(32-2*a-2*b)*comb(j,a)*comb(32-j,b)
                    for a in range(j+1)for b in range(33-j))for j in range(33)],np.int64)
    X=np.zeros(1,dtype=np.int32)
    for i in labels[18:31]:
        X=np.r_[X,X^i]
    wt=np.array([i.bit_count() for i in range(1<<18)],np.int16)
    w=wt[X]+wt[:1<<13]
    f=C[w+(w&1)]
    for b in range(13):
        v=f.reshape(-1,2,1<<b)
        t=v[:,0].copy()
        v[:,0]+=v[:,1]
        v[:,1]=t-v[:,1]
    assert np.all(f%(1<<14)==0)
    assert int(f.max())==1174960*(1<<14)
    return cols,bits(int(f.argmax())<<18,32),1174960

def paired(C):
    """Stack each ordered pair of columns with both relative signs."""
    a=C.shape[1]
    T=np.vstack((np.repeat(C,a,axis=1),np.tile(C,(1,a))))
    U=T.copy()
    U[:C.shape[0]]^=1
    return np.hstack((T,U))

def truncated64():
    H=1-2*walsh(16).astype(np.int16)
    V=1-2*((np.arange(65536)[:,None]>>np.arange(16))&1).astype(np.int16)
    P=np.unique(abs(V@H),axis=0)
    assert len(P)==2261
    # Remove positions 0,1,2 in the first half. Normalize the signs on
    # five affinely independent remaining points by a signed character.
    fixed=[3,4,5,6,8]
    assert len(set(tuple(row[fixed]*s)for row in H for s in [1,-1]))==32
    free=[i for i in range(3,16)if i not in fixed]
    profiles=set()
    for z in range(256):
        u=np.ones(16,np.int16)
        u[:3]=0
        u[free]=1-2*bits(z,8).astype(np.int16)
        g=u@H
        R=np.sort(np.c_[abs(P+g),abs(P-g)],axis=1)
        profiles.update(row.tobytes()for row in R)
    assert len(profiles)==283
    A=np.stack([np.frombuffer(row,np.int16)for row in sorted(profiles)])
    count=np.zeros((len(A),17),np.int64)
    for j in range(4):
        m=abs(A+3-2*j)//2
        for t in range(17):count[:,t]+=comb(3,j)*(m==t).sum(axis=1)
    D=np.maximum(np.arange(17)[:,None],np.arange(17)[None,:])
    score=4*int((count@D@count.T).max())
    assert score==852416
    G=walsh(32)
    U=np.hstack([G^bits(j,32)[:,None]for j in range(8)])
    return paired(U),bits(382403200+(66389504<<32),64),score

def bent(n):
    k=n.bit_length()//2
    assert n==1<<(2*k)
    return np.array([((j&(j>>k)).bit_count()%2)for j in range(n)],np.uint8)

def tensor(A,B):
    return (A[:,None,:,None]^B[None,:,None,:]).reshape(len(A)*len(B),-1)

def vector(a,b):
    return (a[:,None]^b).reshape(-1)

def core32():
    def circulant(m):
        v=[(m>>i)&1 for i in (3,2,1,0)]
        u=[0]+v+v[::-1]
        return np.array([[u[(i-j)%9]for j in range(9)]for i in range(9)],np.uint8)
    parts=[circulant(m)for m in [7,11,13,14]]
    scheme=[[1,2,3,4],[-2,1,-4,3],[-3,4,1,-2],[-4,-3,2,1]]
    A=np.block([[parts[abs(j)-1]^int(j<0)for j in row]for row in scheme])
    H=1-2*A.astype(np.int16)
    assert np.array_equal(H@H.T,36*np.eye(36,dtype=int))
    active=np.arange(36)%9!=0
    x=np.array([int(ch=='-')for ch in '-+--++-++-+-+-+---++--++----++++'],np.uint8)
    y=H[:,active]@(1-2*x.astype(np.int16))
    assert np.array_equal(abs(y),active*6)
    return A[active][:,active].T,x

def complete(k):
    n=1<<k
    col=np.arange(1<<(n-1),dtype=np.uint32)
    F=np.zeros((n,len(col)),np.uint8)
    for i in range(1,n):F[i]=(col>>(i-1))&1
    return F,np.zeros(n,np.uint8),1 if n==1 else n*comb(n,n//2)//2

def layers():
    B,x=core32()
    H=walsh(4)
    def base(k):
        if k<=4:return complete(k)
        if k==5:return dual32()
        if k==6:return truncated64()
        if k in (7,8):
            Y,z=(walsh(16),bent(16))if k==7 else (B,x)
            A=tensor(H,Y)
            a=vector(bent(4),z)
            b=vector(np.zeros(4,np.uint8),z)
            C=paired(A)
            return C,np.r_[a,b],C.shape[1]*(10 if k==7 else 15)
        if k==9:
            c,s,t=matrix512()
            return np.stack([bits(z,512)for z in c],axis=1),bits(t,512),s
        if k==10:return walsh(1024),bent(1024),32768
        assert k==11
        return tensor(walsh(64),B),vector(bent(64),x),48*2048
    tables=[]
    for k in range(12):
        U,a,s=base(k)
        r,w=U.shape
        assert r==1<<k and len(a)==r and not (N//2)%(r*w)
        assert U.dtype==np.uint8 and U.max()<=1
        z=r-2*(U^a[:,None]).sum(axis=0,dtype=np.int32)
        assert int(abs(z).sum())==s
        b=(z<0).astype(np.uint8)
        copies=(N//2)//(r*w)
        print(k,r,w,copies,s*copies,flush=True)
        tables.append((U,a,b,s*copies))
    return tables

def build_suffix(T):
    # Index by the two upper words u,v, see README.md.
    u=np.arange(D,dtype=np.uint32)[:,None]
    y=np.tile(np.arange(D,dtype=np.uint32),(D,1))
    for k in range(11,-1,-1):
        A=T[k][0]
        i=u>>(12-k)
        bit=((u>>(11-k))&1)^A[i,y&(A.shape[1]-1)]
        y=y*2+bit
        # One match per pair of prefixes whose lengths sum to 24.
        flat=((i<<(24-k))+y).ravel()
        assert np.all(np.bincount(flat,minlength=N)==1)
        del flat
    return (y&(D-1)).astype(np.uint16)

def perm(R):
    # Low right suffix at (u,v) is R[u,v], low left suffix is R[v,u].
    p=np.arange(D,dtype=np.uint32)<<12
    L=p[:,None]+R.T
    Y=p[None,:]+R
    assert np.all(np.bincount(L.ravel(),minlength=N)==1)
    assert np.all(np.bincount(Y.ravel(),minlength=N)==1)
    a=np.empty(N,np.uint32)
    a[L]=Y
    assert np.all(a[a]==np.arange(N,dtype=np.uint32))
    return a

def layout(T):
    order=np.empty(N,np.uint32)
    for lo in range(0,N,1<<20):
        x=np.arange(lo,lo+(1<<20),dtype=np.uint32)
        p=x.copy()
        for k,(_,a,b,s) in enumerate(T):
            p^=a[x>>(24-k)].astype(np.uint32)<<(23-k)
            p^=b[(x>>(k+1))&(len(b)-1)].astype(np.uint32)<<k
        order[lo:lo+len(x)]=p
    assert np.all(np.bincount(order,minlength=N)==1)
    return order

def inversions(a):
    # Stable partition each current block by the next bit. For its zeros
    # the sum of current indices less their packed indices equals the
    # number of 1-before-0 pairs in that block.
    n=len(a)
    h=n.bit_length()-1
    assert n==1<<h
    count=0
    for k in range(h-1,-1,-1):
        m=1<<k
        g=n//(2*m)
        zero=(a&m)==0
        count+=int(np.flatnonzero(zero).sum(dtype=np.int64))
        count-=m*m*g*(g-1)+g*(m*(m-1)//2)
        b=np.empty_like(a)
        B=b.reshape(g,2*m)
        B[:,:m]=a[zero].reshape(g,m)
        B[:,m:]=a[~zero].reshape(g,m)
        a=b
    assert np.array_equal(a,np.arange(n))
    return count

def check_layout(T,M):
    p=layout(T)
    mapped=np.empty(N,np.uint32)
    mapped[p]=p[M]
    del p
    t=inversions(mapped)
    assert 2*t+2*sum(q[3]for q in T)==N*(N-1)//2
    assert mapped[0]<mapped[1]
    return t

def pack(v):
    return base64.b64encode(lzma.compress(v,preset=3)).decode('ascii')

def unpack(v):
    data=lzma.decompress(base64.b64decode(v,validate=True))
    return np.unpackbits(np.frombuffer(data,np.uint8),bitorder='little')

def digest(a):
    return hashlib.sha256(a.astype('<u4',copy=False).tobytes()).hexdigest()

def encode(R,M):
    # Each perfect tree numbers leaves first, then successive levels.
    parents=N+np.arange(2*N-2,dtype=np.uint32)//2
    assert np.all(parents>np.arange(2*N-2,dtype=np.uint32))
    assert np.array_equal(parents[::2],np.arange(N,2*N-1,dtype=np.uint32))
    assert np.array_equal(parents[1::2],parents[::2])
    delta=np.diff(parents)
    assert delta.max()==1 and delta.min()==0
    tree=dict(start=N,count=len(parents),data=pack(np.packbits(delta.astype(np.uint8),bitorder='little').tobytes()),
              sha256=digest(parents))
    del parents,delta
    V=R.copy()
    V[1:]^=V[:-1].copy()
    V[:,1:]^=V[:,:-1].copy()
    data=b''.join(np.packbits(((V>>i)&1).astype(np.uint8),bitorder='little').tobytes()for i in range(12))
    match=dict(side=D,data=pack(data),sha256=digest(M))
    return dict(codec='parent-delta1-suffix12',n=N,L=tree,R=tree,matching=match)

def decode_tree(t):
    a=np.zeros(t['count'],dtype=np.uint32)
    a[0]=t['start']
    a[1:]=unpack(t['data'])[:len(a)-1]
    np.cumsum(a,dtype=np.uint32,out=a)
    assert digest(a)==t['sha256']
    return a

def decode_matching(t):
    assert t['side']==D
    V=np.zeros((D,D),np.uint16)
    for i,b in enumerate(unpack(t['data']).reshape(12,D,D)):
        V|=b.astype(np.uint16)<<i
    np.bitwise_xor.accumulate(V,axis=1,out=V)
    np.bitwise_xor.accumulate(V,axis=0,out=V)
    a=perm(V)
    assert digest(a)==t['sha256']
    return a

def emit_vector(a):
    print('[',end='')
    for i in range(0,len(a),65536):
        if i:print(',',end='')
        print(','.join(map(str,a[i:i+65536].tolist())),end='')
    print(']',end='')

def expand():
    t=next(json.loads(line)for line in sys.stdin if line.startswith('{"codec"'))
    assert t['n']==N
    print('{"L":',end='')
    emit_vector(decode_tree(t['L']))
    print(',"R":',end='')
    emit_vector(decode_tree(t['R']))
    print(',"matching":',end='')
    emit_vector(decode_matching(t['matching']))
    print('}')

def main():
    if sys.argv[1:]==['--expand']:
        expand()
        return
    T=layers()
    assert [q[3]for q in T]==[8388608,4194304,3145728,2293760,1647360,1174960,
                              852416,655360,491520,368896,262144,196608]
    R=build_suffix(T)
    M=perm(R)
    actual=check_layout(T,M)
    assert actual==70368716311696
    print('leaves',N,'agreement',2*sum(q[3]for q in T),'minimum',actual,flush=True)
    t=encode(R,M)
    payload=json.dumps(t,separators=(',',':'))
    t=json.loads(payload)
    for key in ('L','R'):
        assert np.array_equal(decode_tree(t[key]),N+np.arange(2*N-2,dtype=np.uint32)//2)
    assert np.array_equal(decode_matching(t['matching']),M)
    print(payload)
    print(json.dumps(dict(interval=[str(actual)]*2)))

if __name__=='__main__':
    main()
