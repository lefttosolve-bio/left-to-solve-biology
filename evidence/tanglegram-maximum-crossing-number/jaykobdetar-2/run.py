from functools import lru_cache
from itertools import permutations,combinations
import numpy as np
from math import factorial
import json
import random

@lru_cache(None)
def shapes(n):
    if n==1:return (None,)
    out=[]
    for l in range(1,n//2+1):
        a,b=shapes(l),shapes(n-l)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                if l<n-l or i<=j:out.append((x,y))
    return tuple(out)

def tree_info(root,n,pairs):
    N1=0
    nodes=[]
    equiv=[]
    def rec(t):
        nonlocal N1
        if t is None:
            N1+=1
            return (N1-1,)
        a,b=rec(t[0]),rec(t[1])
        if t[0]==t[1]: equiv.append((a,b))
        nodes.append((a,b))
        return a+b
    rec(root)
    L=np.zeros((n,n),dtype=np.uint8)
    masks=[]
    k=0
    pair_indices={v:i for i,v in enumerate(pairs)}
    leftout=np.ones(len(pairs),dtype=np.bool_)
    for idx,(a,b) in enumerate(nodes):
        if len(a)==len(b)==1:
            leftout[pair_indices[a[0],b[0]]]=False
            continue
        L[np.ix_(a,b)]=L[np.ix_(b,a)]=k+1
        masks.append(sum(1<<pair_indices[i,j] for i in a for j in b))
        k+=1
    # Root is final mask; reversing both sides allows its flip to be fixed.
    bits=[0]
    for m in masks[:-1]:
        bits += [x^m for x in bits]
    return L,leftout,np.array(bits,dtype=np.uint64),equiv,k

def masks(P,Q,equiv):
    a=np.ones(len(P),dtype=np.bool_)
    b=a.copy()
    for x,y in equiv:
        a &= P[:,x[0]]<P[:,y[0]]
        b &= Q[:,x].min(axis=1)<Q[:,y].min(axis=1)
    return a,b

def solve_pair(P,x,y,pairs,best):
    l,keep,layouts,_,nL=x
    r,_,_,_,nR=y
    # P maps left leaves to right leaves. A group contains pairs whose
    # right-tree flip is determined by a specified noncherry vertex.
    group=np.zeros((len(P),nR+1),dtype=np.uint64)
    inv=np.zeros(len(P),dtype=np.uint64)
    rr=np.arange(len(P))
    for idx,(a,b) in enumerate(pairs):
        if not keep[idx]: continue
        val=np.uint64(1)<<np.uint64(idx)
        c,d=P[:,a],P[:,b]
        group[rr,r[c,d]] |= val
        inv |= np.where(c>d,val,np.uint64(0))
    group=group[:,1:].copy()
    count=np.bitwise_count(group)
    minima=np.full(len(P),len(pairs),dtype=np.uint8)
    for flip in layouts:
        z=np.bitwise_count((inv^flip)[:,None]&group)
        v=np.minimum(z,count-z).sum(axis=1,dtype=np.uint8)
        minima=np.minimum(v,minima)
        ok=v>best
        if not ok.any():return best,None
        if not ok.all():
            minima,inv,group,count,P=minima[ok],inv[ok],group[ok],count[ok],P[ok]
    i=minima.argmax()
    return int(minima[i]),[int(a) for a in P[i]]

def run(n,seed=None):
    pairs=tuple(combinations(range(n),2))
    P=np.fromiter((v for p in permutations(range(n)) for v in p),dtype=np.uint8,
                  count=n*factorial(n)).reshape(-1,n)
    Q=P.argsort(axis=1).astype(np.uint8)
    T=shapes(n)
    K=[tree_info(t,n,pairs) for t in T]
    M=[masks(P,Q,k[3]) for k in K]
    if seed is None:
        best=-1
        witness=None
    else:
        i,j,p=seed
        require(len(p)==n and sorted(p)==list(range(n)),'seed matching permutation')
        best=brute(T[i],T[j],p)
        witness=seed
    cnt=0
    for i,x in enumerate(K):
        for j in range(i,len(T)):
            y=K[j]
            C=P[M[i][0]&M[j][1]]
            cnt+=len(C)
            cand,p=solve_pair(C,x,y,pairs,best)
            if cand>best:
                best=cand
                witness=(i,j,p)
    return best,witness,len(T),cnt

def require(test,label):
    if not test:
        raise ArithmeticError(label)

def leaf_orders(t):
    cur=0
    def rec(k):
        nonlocal cur
        if k is None:
            v=cur;cur+=1
            return [(v,)]
        A=rec(k[0]);B=rec(k[1])
        return [u+v for a in A for b in B for u,v in [(a,b),(b,a)]]
    return rec(t)

def brute(left,right,p):
    n=len(p)
    L=leaf_orders(left);R=leaf_orders(right)
    rr=[[q.index(i) for i in range(n)] for q in R]
    return min(sum(r[p[l[i]]]>r[p[l[j]]] for i in range(n) for j in range(i+1,n))
              for l in L for r in rr)

def controls():
    rng=random.Random(29457)
    for n in range(3,8):
        pairs=tuple(combinations(range(n),2))
        for _ in range(8):
            x=rng.choice(shapes(n));y=rng.choice(shapes(n))
            p=rng.sample(range(n),n)
            exact=brute(x,y,p)
            P=np.array([p],dtype=np.uint8)
            check,_=solve_pair(P,tree_info(x,n,pairs),tree_info(y,n,pairs),pairs,-1)
            require(check==exact,'independent direct leaf orders')
    require(run(8)[0]==9,'published eight-leaf reference control')

if __name__=='__main__':
    controls()
    require(run(9)[0]==11,'independent run control at nine leaves')
    best,(i,j,p),trees,candidates=run(10,(61,92,[3,8,2,7,1,6,0,9,4,5]))
    require(trees==98 and candidates==201037909,'enumeration coverage controls')
    require(best==15,'maximum crossing count')
    require(brute(shapes(10)[i],shapes(10)[j],p)==best,'winning witness direct all-layout check')
    print('ten leaves; shape count:',trees,'retained matching candidates:',candidates)
    print('winning shape indices and matching:',(i,j,p))
    print(json.dumps({'interval':[str(best),str(best)]}))
