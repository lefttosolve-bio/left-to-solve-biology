"""Arithmetic certificate for a last-occurrence twisted-cylinder estimate."""
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict
from bisect import bisect_left
import sys,json
if not __debug__: raise RuntimeError('Assertions must be enabled')
# Geometry data from justinehler's PR #1311, commit d6c357a.
DATA = '''1 0 34
0 1 54
0 2 29
1 1 31
1 2 25
0 3 23
2 0 24
2 1 23
3 0 22
2 2 22
3 1 21
1 3 21
2 3 20
0 4 19
4 0 19
3 2 19
1 4 17
2 4 17
3 3 18
3 4 16
4 1 18
4 2 17
5 0 17
4 3 15
4 4 14
5 1 15
5 2 14
6 0 14
6 1 13
7 0 12
5 3 13
5 4 12
6 2 12
6 3 11
7 1 11
8 0 10
6 4 10
7 2 10
7 3 9
8 1 9
9 0 8
7 4 8
8 2 8
9 1 7
8 3 7
10 0 6
9 2 6
10 1 5
11 0 4
9 3 5
10 2 4
11 1 3
11 2 2
12 0 2
12 1 1
13 0 0'''
zero = (0,0)
def proj(w): return w[0]+27*w[1]
def canon(w): return max(w,(-w[0],-w[1]))
def sub(v,u): return (v[0]-u[0],v[1]-u[1])
D = {}
cap = {}
for line in DATA.splitlines():
    x,y,c = map(int,line.split())
    v = (x,y)
    S = set()
    bottom = -((8-y)//2)
    for i in range(-6,x+7):
        for j in range(bottom,bottom+9):
            u = (i,j)
            if (cap.get(canon(u),-1)>= c+abs(y-j)
                and cap.get(canon(sub(v,u)),-1)>= c+abs(j)):
                S.add(u)
    assert len(set(map(proj,S|{zero,v})))==len(S)+2
    D[v]=S
    cap[v]=c
    if x*y:
        D[x,-y]={(i,-j) for i,j in S}
        cap[x,-y]=c

# Parents and split offsets. Keep both arcs even when the children agree.
arcs = defaultdict(set)
for v,A in D.items():
    for u in A:
        for a,b in ((zero,u),(u,v)):
            root = min(a,b)
            arcs[canon(sub(b,a))].add((v,-proj(root)))

# Enumerate compatible ancestor offsets via packed-bit set translations.
K = 1+len(D)*max(abs(q) for links in arcs.values() for _,q in links)
def move(bits,delta):
    return bits<<delta if delta>=0 else bits>>(-delta)
def offsets(t):
    holes = sum(1<<(K+proj(u)) for u in D[t])
    roots = defaultdict(int)
    roots[t] = 1<<K
    out = {}
    for v in D:
        b = roots[v] & ~(holes | move(holes,-proj(v)))
        if not b: continue
        for par,delta in arcs[v]:
            roots[par] |= move(b,delta)
        d,y=v
        if y: continue
        # Gap emptiness at all intermediate projections
        for j in range(1,d): b &= ~((1<<(K-j))|(1<<(K+proj(t)-j)))
        if b:
            vals = []
            while b:
                low = b&-b
                vals.append(low.bit_length()-1-K)
                b -= low
            out[d] = vals
    return out

# Sweep vertical slices. Tags indicate connected components of occupied
# sites within the explored region. Empty positions have tag 0.
@lru_cache(maxsize=300000)
def add(front,j,take):
    a = list(front)
    prev = a[j]
    if not take:
        a[j] = 0
        if prev and prev not in a:
            return () if any(a) else 'done'
        return tuple(a)
    up = a[j-1] if j else 0
    if up and prev and up!=prev:
        for k,value in enumerate(a):
            if value==prev: a[k]=up
    a[j]=up or prev or len(a)+1
    m={0:0}
    return tuple(m.setdefault(v,len(m)) for v in a)

# The sums for full-height lens fillings are exact rationals at 1/Lmax.
P,Q0=2001268,500000
def bridges(v):
    shape = D[v]|{zero,v}
    xmin=min(x for x,_ in shape); xmax=max(x for x,_ in shape)
    bot=min(y for _,y in shape); top=max(y for _,y in shape)
    empty = (0,)*(top-bot+1)
    ws={empty:1}; finished=0; den=1
    for i in range(xmin,xmax+1):
        for j in range(bot,top+1):
            u=i,j
            if u in shape:
                den *= P
                finished *= P
            now=defaultdict(int)
            for state,val in ws.items():
                if u in shape:
                    nxt=add(state,j-bot,True)
                    now[nxt]+=val*(P if u==zero else Q0)
                if u not in (zero,v):
                    nxt=add(state,j-bot,False)
                    if nxt:
                        mult=val*(P if u in shape else 1)
                        if nxt=='done':
                            if (i,j)>v: finished+=mult
                        else: now[nxt]+=mult
            ws=now
    return Q(finished+sum(val for st,val in ws.items() if max(st)==1),den)

R=Q('3.91975')
z=1/R
op=1+z
E={g:op**(-min(g-1,25)) for g in range(1,28)}
B={d:op**25/(1-z)*(2321500+op**(26-d)*(426550+z)) for d in range(1,14)}

def printg(*a): print(*a,file=sys.stderr,flush=True)
C=Q("4.00253176")
L=Q("4.0025318249")
a0=Q(501,500)
scale=10**25
powers=[scale]
for i in range(110000):
    powers.append(powers[-1]*501//500)
def ceil(x): return -(-x.numerator//x.denominator)
def assign(need):
    b=bisect_left(powers,ceil(need*scale))
    assert b<len(powers)
    return b

# Cumulative product over free sites. For each earlier seed and all
# later seeds, these prefix weights factor the intervening string sum.
@lru_cache(None)
def short(k,ds):
    return sum(B[d]*(E[d] if d>=k else z*op**(k-d-1)*sum(E.values())) for d in ds)
def price(v):
    o=offsets(v)
    lo=min(x[0] for x in o.values()); hi=max(x[-1] for x in o.values())
    h=hi-lo+1
    k=max(12,h//5)
    holes=set(map(proj,D[v]))
    must={0,proj(v)}
    # first(i)*last(j) counts the forced and free positions on [i,j).
    fixed=holes|must
    bot=min(fixed)
    top=max(fixed)
    @lru_cache(None)
    def free(n): return op**n
    @lru_cache(None)
    def first(a):
        start=max(a,bot)
        return free(start-a)*op**sum(j not in fixed for j in range(start,top+1))*z**sum(j in must for j in range(start,top+1))
    @lru_cache(None)
    def last(a):
        stop=min(a,top+1)
        return free(a-stop)*op**(-sum(j not in fixed for j in range(stop,top+1)))*z**(-sum(j in must for j in range(stop,top+1)))
    scale=10**55
    suffix=defaultdict(int)
    for d,W in o.items():
        for u in W: suffix[u]+=ceil(scale*E[d]*last(u))
    for u in range(hi-1,lo-1,-1): suffix[u]+=suffix[u+1]
    V=short(k,tuple(o))
    for d,W in o.items():
        for r in W:
            if d>=k and r+d<=hi:
                V+=B[d]*z*sum(E[e] for e,W2 in o.items() if r+d in W2)
            if r+max(k,d+1)<=hi:
                V+=B[d]*z*z*suffix[r+max(k,d+1)]*first(r+d+1)/scale
    assert -339 <= lo <= hi <= 339
    return V,k

def trial():
    fills={}
    for v in D:
        fills[v] = Q((bridges(v) if v[1]>=0 else fills[v[0],-v[1]])*10**14//1,10**14)
    Z=sum(1/f for f in fills.values())
    costs={}; rate=0
    for v in D:
        w,k=price(v)
        c=assign(w*Z*fills[v])
        rate=max(rate,(c+k-1)//k)
        costs[v]=c
        printg(v,k,c,int(c/fills[v]))
    M=sum(costs[v]/fills[v] for v in D)
    printg('M',ceil(M),rate,max(costs.values()))
    span=[proj(u) for v in D for u in D[v]|{zero,v}]
    assert max(span)-min(span)<=224
    budget = max(costs.values())+(224+2*339)*rate
    N=ceil(M*M/(M-budget))+max(costs.values())+1
    assert budget<M and 1<R<C<L<Q(P,Q0)
    assert Q(1,N-max(costs.values())) < (M-budget)/(M*M)
    assert R**1000*a0**10460<C**1000
    assert (L/C)**1000 < (1+Q(1,N))**10460
    printg('budget',budget,'N',N)
    C2=Q('4.0025354023')
    L2=Q('4.0025354672')
    assert C2**50*(1+Q(1,2**24))**487 < Q('4.002537726')**50
    assert C<C2<L2<Q(P,Q0)
    assert (L2/C2)**1000<(1+Q(1,N))**10460


import numpy as np
from fractions import Fraction as Q
R=Q("3.91975")
z=1/R

def words(h):
    # Add older sites to the right. Open runs represent exposed blocks
    # of a noncrossing partition of occupied positions.
    def rec(pos,names,last,key):
        if pos>h:
            if key: yield key
            return
        b=16**(pos-1)
        yield from rec(pos+1,names,0,key)
        if last:
            yield from rec(pos+1,names,last,key+b*last)
        else:
            yield from rec(pos+1,names+(pos,),pos,key+b*pos)
            for j,c in enumerate(names):
                yield from rec(pos+1,names[:j+1],c,key+b*c)
    return np.sort(np.fromiter(rec(1,(),0,0),dtype=np.int64))

def rows(h):
    base=words(h)
    start=base[base%16==1]
    mask=16**h-1
    def find(keys,query,good=None):
        if good is None: good=np.ones(len(query),bool)
        dst=np.full(len(query),-1,np.int32)
        found=np.searchsorted(keys,query[good])
        assert np.all(keys[found]==query[good])
        dst[good]=found
        return dst
    # Slide one place, either joining the two incident components or
    # simply forgetting the oldest site. Label by youngest position.
    def step(x,left,down):
        absent=np.zeros_like(x)
        occupied=np.ones_like(x)
        for a in range(1,h):
            y=(x>>(4*(a-1))) & 15
            w=np.where(y==0,0,y+1)
            absent|=w<<(4*a)
            join=(y!=0)&((y==left)|(y==down))
            occupied|=np.where(join,1,w)<<(4*a)
        return absent,occupied
    # States at vertical offset i just before the first scan site.
    entry=[start]
    skip=[]
    for i in range(h-1):
        x=entry[i]
        y,_=step(x,0,0)
        ok=(x>>(4*h-4))!=h
        yy=np.unique(y[ok])
        skip.append(find(yy,y,ok))
        entry.append(yy)
    stages=[]
    x=start
    for i in range(h+1):
        prefix=16**i-1
        left=(x&15) if i else np.zeros_like(x)
        bottom=x>>(4*(h-1))
        can_drop=bottom!=h
        can_zero=can_drop & ((x&prefix)!=0)
        a,b=step(x,left,bottom if i<h else 0)
        nx=np.union1d(np.union1d(a[can_zero],b),entry[i+1]) if i<h-1 else base
        stop=left!=0
        for j in range(i,h):
            stop &= ((x>>(4*j))&15)!=j+1
        stages.append((find(nx,a,can_zero),find(nx,b,can_drop if i==h else None),
                       np.flatnonzero(stop),find(start,x[stop]&prefix),
                       find(x,entry[i]) if i<h else None,np.flatnonzero(left)))
        x=nx
    seeds=[]
    for i in range(h):
        wired = (sum(16**(i+j)*(i+1) for j in range(h-i) if code&(1<<j))
                 for code in range(1,1<<(h-i),2))
        seeds.append(find(entry[i],np.fromiter(wired,dtype=np.int64)))
    printg('row sizes',list(len(x[0]) for x in stages))
    return stages,skip,seeds
def verify_strip():
    h=14
    stages,skip,seeds=rows(h)
    scale=100000
    def apply(a,b,vector):
        assert 0<=vector.min() and vector.max()<2**50
        return np.concatenate([vector[a]+(4000*vector[b]+15678)//15679, [0]])
    def bound(early,long_payment):
        # Scan the final row, without further gaps. Unrestricted
        # overpayment for suffixes beyond the old frontier.
        end=np.full(len(stages[-1][0])+1,long_payment,dtype=np.int64)
        end[-1]=0
        last={}
        for i in reversed(range(h)):
            a,b,_,_,ix,left=stages[i]
            end=apply(a,b,end)
            end[left]+=early
            last[i]=end[ix]
        def update(front,tail):
            assert 0<=tail.min() and tail.max()<2**50
            starts={}
            for i in reversed(range(h+1)):
                a,b,idle,link,ix,_=stages[i]
                front=apply(a,b,front)
                front[idle]+=tail[link]
                if i==h: newfront=front
                else:
                    subtree=front[ix]+last[i]
                    starts[i]=subtree[seeds[i]]
                    if i<h-1: subtree+=following[skip[i]]
                    assert subtree.max()<2**50
                    following=np.append(subtree,np.int64(0))
            return newfront,following,starts
        f=np.zeros(len(stages[h][0])+1,dtype=np.int64)
        t=np.zeros(len(stages[0][0])+1,dtype=np.int64)
        for _ in range(64):
            f,t,_=update(f,t)
        nf,nt,_=update(f,t)
        gf,gt,_=update(nf,nt)
        # Acceleration chooses a candidate only. The componentwise
        # comparison below is the certificate.
        x,y=int((gf-nf).max()),int((nf-f).max())
        printg('step',x,y)
        assert 0<x<y
        k=(103*x)//(100*(y-x))+1
        assert max(int(gf.max()),int(gt.max()))*(k+1)<2**62
        f=gf+k*(gf-nf)
        t=gt+k*(gt-nt)
        for _ in range(64):
            nf,nt,starts=update(f,t)
            if (nf<=f).all() and (nt<=t).all(): break
            f,t=nf,nt
        assert (nf<=f).all() and (nt<=t).all()
        # Compare the long-first-block bound with all admissible
        # m=0 cases. External occupancy may still reach the second
        # block if the first block is shorter than the old frontier.
        base=sum(sum(int(w) for i,w in enumerate(starts[j]) if i.bit_count()==c)*z**(1+c)
                 for j in range(h) for c in range(h-j))/scale
        extra=Q(0)
        for g in range(1,h):
            groups=[0]*(h+1)
            for j in range(h-g):
                for idx in range(1<<(h-j-g-1)):
                    bits=(idx<<1)+1
                    padding=((1<<(h-j))-1) ^ ((1<<(bits.bit_length()+g-1))-1)
                    dest=(bits|padding)>>1
                    groups[bits.bit_count()]+=max(0,int(starts[j][dest])-int(starts[j][idx]))
            adj=sum(w*z**c for c,w in enumerate(groups))*(1-z)/op**(26-g)/scale
            printg('g',g,'adjustment',ceil(adj))
            extra=max(extra,adj)
        return base+extra
    first=bound(scale,0)
    second=bound(0,(scale*15679+11678)//11679)
    printg('bounds',int(first)+1,int(second)+1)
    return first,second

if __name__=='__main__':
    a,b=verify_strip()
    assert a<2321500 and b<426550
    trial()
    print(json.dumps({'interval':['4.0025318249','4.5238']}))
