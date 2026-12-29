# Exact n=8, n=9, and n=10 HSPR diameters, from the problem's definitions.
import json

import numpy as np


def h8_all_parent_keys(n):
    """Every tree's sequence of merging two active branches, in rank order."""
    keys = np.zeros(1, dtype=np.uint64)
    active = np.arange(n, dtype=np.uint8)[None,:]
    for k in range(n, 1, -1):
        rank = 2*n-k
        a, b = np.triu_indices(k, 1)
        remaining = np.array([[j for j in range(k) if j != l and j != r]
                              for l, r in zip(a, b)], dtype=np.intp)
        keys = (keys[:, None]
                | (np.uint64(rank) << (4*active[:, a].astype(np.uint64)))
                | (np.uint64(rank) << (4*active[:, b].astype(np.uint64)))).reshape(-1)
        new_active = np.empty((active.shape[0], len(a), k-1), np.uint8)
        new_active[:, :, :-1] = active[:, remaining]
        new_active[:, :, -1] = rank
        active = new_active.reshape(-1, k-1)
    return np.sort(keys)


def h8_graph(n):
    keys = h8_all_parent_keys(n)
    N = len(keys)
    assert N == np.prod([k*(k-1)//2 for k in range(2,n+1)])
    assert (keys[:-1] < keys[1:]).all()
    deg = (n-1)*(n-2)
    root = 2*n-2
    adj = np.empty((N, deg), dtype=np.int32)
    reps = []
    for j in range(0,N,32768):
        ks=keys[j:j+32768]
        shift=np.arange(root,dtype=np.uint64)*4
        p=((ks[:,None]>>shift)&15).astype(np.uint8)
        reps.extend(j+np.flatnonzero((p[:,1:n]>=p[:,:n-1]).all(axis=1)))
        pos=0
        axis=np.arange(len(ks))
        for v in range(n,root):
            kids=np.nonzero(p[:,:v]==v)[1].reshape(len(ks),2)
            above=np.nonzero(p[:,:v]>v)[1].reshape(len(ks),root-v)
            assert np.all(p[axis[:,None],kids]==v)
            # Parent of v and parent of the target can coincide; original
            # target, v and promoted child remain three distinct nodes.
            vs=np.uint64(4*v)
            cs=(4*above).astype(np.uint64)
            vp=p[:,v].astype(np.uint64)
            cp=p[axis[:,None],above].astype(np.uint64)
            halfway=ks[:,None] ^ ((cp ^ vp[:,None])<<vs) ^ ((cp ^ np.uint64(v))<<cs)
            for b in kids.T:
                ns=halfway ^ ((vp ^ np.uint64(v))<<(4*b.astype(np.uint64)))[:,None]
                loc=keys.searchsorted(ns)
                assert (loc<N).all() and np.array_equal(keys[loc],ns)
                d=above.shape[1]
                adj[j:j+len(ks),pos:pos+d]=loc
                pos+=d
        assert pos==deg
    adj.sort(axis=1)
    if deg:
        assert (adj[:,1:]>adj[:,:-1]).all()
    assert len(reps)==(0,1,1,1,2,5,16,61,272)[n]
    return keys,adj,reps


def h8_eccentricity(adj, s):
    N=len(adj)
    visited=np.zeros(N,dtype=bool)
    visited[s]=True
    nxt=visited.copy()
    frontier=np.array([s],dtype=np.int32)
    count=1
    distance=0
    while count < N:
        # A round marks every successor (duplicates are all writes of True).
        # Batch to keep ndarray gather temporaries small.
        for j in range(0,len(frontier),65536):
            nxt[adj[frontier[j:j+65536]]]=True
        frontier=np.flatnonzero(nxt & ~visited)
        assert len(frontier)
        visited[frontier]=True
        count+=len(frontier)
        distance+=1
    return distance,int(frontier[-1])


def h8_diameter(n):
    keys,adj,reps=h8_graph(n)
    worst=0
    for s in reps:
        dist,t=h8_eccentricity(adj,s)
        if dist>worst:
            worst=dist
            print(f'n={n} distance {dist} from 0x{keys[s]:x} to 0x{keys[t]:x}', flush=True)
    return worst



"""Exact quotient BFS for one explicit nine-leaf HSPR pair."""
import functools
import math



# Parent arrays indexed by zero-based leaves 0..8 followed by ranks 1..8.
# Each nibble stores the rank of that node's parent, not its array index.
# Four fixed-source cherry swaps are (1 2),(3 4),(5 6),(7 8) in leaf labels.
SOURCE=0x8877665544332211
TARGET=0x8785765211443362


@functools.lru_cache(None)
def fixed_trees(free, paired):
    """Number fixed by swapping the leaves in each of paired specified pairs."""
    if free+2*paired==1:
        return 1
    return ((math.comb(free,2)*fixed_trees(free-1,paired) if free>=2 else 0)
            +(paired*fixed_trees(free+1,paired-1) if paired else 0))


def all_parent_keys(n, pairs):
    keys = np.zeros(1, dtype=np.uint64)
    active = np.arange(n, dtype=np.uint8)[None,:]
    for k in range(n, 1, -1):
        vertex = 2*n-k
        r=np.uint64(vertex-n+1)
        l, h = np.triu_indices(k, 1)
        remaining = np.array([[j for j in range(k) if j!=a and j!=b]
                              for a,b in zip(l,h)], dtype=np.intp)
        # All histories have a unique active set and root labels in increasing order.
        # Prune whenever the odd-labelled member of a switched pair is assigned a
        # lower parent rank than its partner: if the partner is still active, it
        # must be selected in the same merge instead. Thus each orbit is generated
        # exactly once, likewise when sibling labels already have the same rank.
        next_keys=[]
        next_active=[]
        for i in range(0,len(keys),65536):
            aa=active[i:i+65536]
            av,bv=aa[:,l],aa[:,h]
            at=np.bitwise_or.reduce(np.uint32(1)<<aa,axis=1)[:,None]
            asleep=((av<2*pairs)&((av&1)>0)&(((at>>(av^1))&1)>0))
            bsleep=((bv<2*pairs)&((bv&1)>0)&(((at>>(bv^1))&1)>0)&((bv^1)!=av))
            kept=~(asleep|bsleep)
            next_keys.append((keys[i:i+len(aa),None] | (r<<(4*av.astype(np.uint64))) |
                               (r<<(4*bv.astype(np.uint64))))[kept])
            filt=aa[:,remaining][kept]
            na=np.empty((len(filt),k-1),dtype=np.uint8)
            na[:,:-1]=filt
            na[:,-1]=vertex
            next_active.append(na)
        keys=np.concatenate(next_keys)
        active=np.concatenate(next_active)
    return np.sort(keys)


def canonical(keys,pairs):
    out=keys
    for i in range(pairs):
        j=8*i
        a=(out>>np.uint64(j))&np.uint64(15)
        b=(out>>np.uint64(j+4))&np.uint64(15)
        u=np.where(a>b,a^b,np.uint64(0))
        out=out^(u<<np.uint64(j))^(u<<np.uint64(j+4))
    return out


def graph(n,pairs):
    keys=all_parent_keys(n,pairs)
    N=len(keys)
    burnside=sum(math.comb(pairs,j)*fixed_trees(n-2*j,j)
                 for j in range(pairs+1))
    assert burnside==(1<<pairs)*N
    assert np.all(keys[1:]>keys[:-1])
    assert np.array_equal(canonical(keys,pairs),keys)
    deg=(n-1)*(n-2)
    root=2*n-2
    adj=np.empty((N,deg),dtype=np.int32)
    shift=np.arange(root,dtype=np.uint64)*4
    for begin in range(0,N,16384):
        ks=keys[begin:begin+16384]
        p=((ks[:,None]>>shift)&np.uint64(15)).astype(np.uint8)
        axis=np.arange(len(ks))
        pos=0
        for v in range(n,root):
            r=v-n+1
            kids=np.nonzero(p[:,:v]==r)[1].reshape(len(ks),2)
            target=np.nonzero(p[:,:v]>r)[1].reshape(len(ks),root-v)
            rp=p[:,v].astype(np.uint64)[:,None]
            cp=p[axis[:,None],target].astype(np.uint64)
            v_delta=(cp^rp)<<np.uint64(4*v)
            target_delta=(cp^np.uint64(r))<<(4*target.astype(np.uint64))
            for b in kids.T:
                promoted_delta=(rp^np.uint64(r))<<(4*b.astype(np.uint64))[:,None]
                ns=canonical(ks[:,None]^v_delta^target_delta^promoted_delta,pairs)
                out=keys.searchsorted(ns)
                assert (out<N).all() and np.array_equal(keys[out],ns)
                d=target.shape[1]
                adj[begin:begin+len(ks),pos:pos+d]=out
                pos+=d
        assert pos==deg
    return keys,adj


def dist(adj,s,t):
    visited=np.zeros(len(adj),dtype=bool)
    visited[s]=True
    nxt=visited.copy()
    frontier=np.array([s], dtype=np.int32)
    d=0
    while not visited[t]:
        for i in range(0,len(frontier),65536):
            nxt[adj[frontier[i:i+65536]]]=True
        frontier=np.flatnonzero(nxt&~visited)
        assert len(frontier)>0
        visited[frontier]=True
        d+=1
        print('depth',d,'frontier',len(frontier),'target',bool(visited[t]),flush=True)
    return d


def witness():
    n=9
    pairs=4
    # Each generating leaf swap fixes the source (the two leaves are siblings).
    for j in range(pairs):
        assert (SOURCE>>(8*j))&15 == (SOURCE>>(8*j+4))&15
    keys,adj=graph(n,pairs)
    assert len(keys)==4960824
    print('quotient vertices',len(keys),flush=True)
    s=int(keys.searchsorted(np.uint64(SOURCE)))
    t=int(keys.searchsorted(np.uint64(TARGET)))
    assert keys[s]==SOURCE and keys[t]==TARGET
    d=dist(adj,s,t)
    return d



N,ROOT=10,18
WIDTH=np.array([4]*10+[3]*4+[2]*2+[1,0],dtype=np.uint64)
SHIFT=np.cumsum(WIDTH)-WIDTH
LIMIT=(np.uint64(1)<<WIDTH)-np.uint64(1)
BASE=np.array([1]*10+list(range(2,10)),dtype=np.uint8)

def canonical10(x):
    for i in range(0,40,8):
        j=np.uint64(i)
        a=(x>>j)&np.uint64(15)
        b=(x>>(j+np.uint64(4)))&np.uint64(15)
        d=np.where(a>b,a^b,np.uint64(0))
        x=x^(d<<j)^(d<<(j+np.uint64(4)))
    return x

def moves10(x):
    size=len(x)
    p=((x[:,None]>>SHIFT)&LIMIT).astype(np.uint8)+BASE
    out=np.empty((size,72),dtype=np.uint64)
    cursor=0
    seq=np.arange(size)[:,None]
    for v in range(N,ROOT):
        rank=v-N+1
        kids=np.nonzero(p[:,:v]==rank)[1].reshape(size,2)
        dest=np.nonzero(p[:,:v]>rank)[1].reshape(size,ROOT-v)
        pv=p[:,v,None]
        pd=p[seq,dest]
        d0=((pv-BASE[v]).astype(np.uint64)^(pd-BASE[v]).astype(np.uint64))<<SHIFT[v]
        d1=((pd-BASE[dest]).astype(np.uint64)^(rank-BASE[dest]).astype(np.uint64))<<SHIFT[dest]
        for k in kids.T:
            kbase=BASE[k,None]
            d2=((pv-kbase).astype(np.uint64)^(rank-kbase).astype(np.uint64))<<SHIFT[k,None]
            out[:,cursor:cursor+ROOT-v]=x[:,None]^d0^d1^d2
            cursor+=ROOT-v
    assert cursor==72
    return canonical10(out.ravel())

def extend10(f,seen):
    blocks=[]
    for k in range(0,len(f),131072):
        shard=[]
        for j in range(k,min(k+131072,len(f)),16384):
            shard.append(np.unique(moves10(f[j:min(k+131072,j+16384)])))
        blocks.append(np.unique(np.concatenate(shard)))
    c=np.unique(np.concatenate(blocks))
    new=np.setdiff1d(c,seen,assume_unique=True)
    return new,np.concatenate((seen,new))

def ball10(x,d):
    f=seen=canonical10(np.array([x],dtype=np.uint64))
    for i in range(d):
        f,seen=extend10(f,seen)
        seen.sort()
        print('layer',i+1,'front',len(f),'closed',len(seen),flush=True)
    return f,seen


SOURCE10=0x164dc0044332211
TARGET10=0xf41100743322

def witness10():
    assert all((SOURCE10>>(8*i))&15==(SOURCE10>>(8*i+4))&15
               for i in range(5))
    _,a=ball10(SOURCE10,6)
    _,b=ball10(TARGET10,6)
    assert len(a)==4542710
    assert np.intersect1d(a,b,assume_unique=True).size==0
    print('Ten-leaf disjoint radius-six balls:',len(a),len(b),flush=True)
    return 13

if __name__ == '__main__':
    for k in range(2, 8):
        assert h8_diameter(k) == 3*(k-2)//2
    diam8=h8_diameter(8)
    print('HSPR diameter at 8 leaves:',diam8,flush=True)
    print('9-leaf witness parent ranks:',hex(SOURCE),hex(TARGET),flush=True)
    dist9=witness()
    # Lemma in README: any two rank-1 cherries can be aligned in <= 2 moves,
    # then contracted and the smaller HSPR path lifted. Thus D(9)<=D(8)+2.
    assert dist9==diam8+2
    print('HSPR diameter at 9 leaves:',dist9,flush=True)
    print('10-leaf witness compressed parent keys:',hex(SOURCE10),hex(TARGET10),flush=True)
    dist10=witness10()
    # The two disjoint closed radius-six balls imply d>=13; the
    # contraction upper bound gives D(10)<=D(9)+2=13.
    assert dist10==dist9+2
    print('HSPR diameter at 10 leaves:',dist10,flush=True)
    print(json.dumps({'interval':[str(dist10),str(dist10)]}))
