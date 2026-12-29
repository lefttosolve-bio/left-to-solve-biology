"""Ranked subtree prune and regraft, with fixed ranks and labelled leaves."""
from itertools import permutations
import json
from collections import Counter

# Reference pair, two auxiliary orders and path from woud420 PR 296.
SOURCE = '0003 000c 0030 00c0 0300 0c00 1030 20c0 0c0c 1033 0f0c 60c0 70f3 7fff'
TARGET = '0c00 0300 5000 7000 7040 000c 0003 0030 7340 734c 00b0 734f 0cb0 7fff'
ORDERS = [(28,17,26,21,15,24,20,23,16,19,27,25,18,22),
          (28,17,26,21,24,27,15,20,23,16,19,25,18,22)]
PATH = [(15,0,11),(15,1,10),(16,2,9),(16,3,8),(17,5,12),(17,4,14),
        (18,7,13),(18,6,17),(19,3,6),(19,16,18),(20,15,2),(20,1,3),
        (21,5,0),(21,4,1),(22,7,5),(22,16,4),(26,19,25),(25,23,7),
        (25,20,24),(24,22,20),(23,21,19),(23,15,16)]

def parents(masks):
    parts = [int(m,16) for m in masks.split()]
    n = len(parts)+1
    live = {1<<i:i for i in range(n)}
    p = [0]*(2*n-2)
    for v,m in enumerate(parts,n):
        a,b = [x for x in live if x&m]
        assert a|b == m
        p[live.pop(a)] = p[live.pop(b)] = v
        live[m] = v
    assert list(live)==[(1<<n)-1]
    return bytes(p)

def masks(p):
    n=len(p)//2+1
    a=[1<<i for i in range(n)]+[0]*(n-1)
    for i,j in enumerate(p):
        assert i<j and j>=n
        a[j]|=a[i]
    s=' '.join(f'{m:04x}' for m in a[n:])
    assert parents(s)==p
    return s

def move(p,r,x,y):
    assert len(p)//2<r<len(p) and 0<=x<r and 0<=y<r and p[x]==r<p[y]
    u=bytearray(p)
    u[x],u[r],u[y]=p[r],p[y],r
    return bytes(u)

def replay(p,path):
    for m in path:
        p=move(p,*m)
    return p

P,Q=parents(SOURCE),parents(TARGET)

def shared(i,j):
    # New shared leaf 15. Align the cherries by promoting i and grafting j.
    # After that, contraction must recreate P,Q with j replaced by vertex 16.
    assert 0<=i<15 and 0<=j<15 and i!=j
    p,q=(bytearray(x+2 for x in t[:15])+bytearray([16,0])+bytearray(x+2 for x in t[15:]) for t in (P,Q))
    p[16],p[i]=p[i],16
    q[16],q[j]=q[j],16
    def lift(x):
        return x+2 if x>=15 else 16 if x==j else x
    path=[(16,i,j)]+[tuple(map(lift,m)) for m in PATH]
    assert replay(bytes(p),path)==bytes(q)
    return bytes(p),bytes(q),path

def key(p,q):
    n=len(p)//2+1
    return p[n:],q[n:],tuple(sorted(zip(p[:n],q[:n])))

def cases():
    seen={}
    for i,j in permutations(range(15),2):
        p,q,path=shared(i,j)
        seen.setdefault(key(p,q),[]).append((i,j))
    for group in seen.values():
        i,j=group[0]
        yield group,*shared(i,j)

def score(p,q,order):
    n=len(p)//2+1
    assert sorted(order)==list(range(n,len(p)+1))
    z={v:i for i,v in enumerate(order)}
    return sum(z[q[i]]<z[p[i]] for i in range(n))+sum(
        (z[i]<z[p[i]])-(z[i]<z[q[i]]) for i in range(n,len(p)))

def orders():
    for order in ORDERS:
        a=tuple(x+2 for x in order)
        for k in range(len(a)):
            yield a[:k]+(16,)+a[k:]

def relay(p,q,cap,aux):
    n=len(p)//2+1
    root=len(p)
    aux=list(aux)
    assert 0<=cap<=40 and n<=24 and aux
    unit=sum(1<<(8*i) for i in range(len(aux)))
    flag=128*unit
    def pack(values):
        return sum(x<<(8*i) for i,x in enumerate(values))
    z=[{v:j for j,v in enumerate(o)} for o in aux]
    slack=flag+cap*unit-pack(score(p,q,o) for o in aux)
    W=[[pack(v[t]<v[s] for v in z) if min(s,t)>=n else 0
        for t in range(root+1)] for s in range(root+1)]
    stats=Counter()
    seen={}
    u=bytearray(p)
    def advance(r,budget,free):
        if free&flag!=flag: return
        while r<root:
            x=u.index(r)
            y=u.index(r,x+1)
            if q[x]!=r or q[y]!=r: break
            h=u[r]
            free-=W[h][q[r]]-W[h][r]+W[q[r]][r]
            if free&flag!=flag: return
            r+=1
        if r==root:
            assert u==q
            return []
        if not budget: return
        # A step with promoted child a, held child b and new child c
        # costs P(a,h) + Q(c,k) in slack. Pay P for the next move early.
        def chain(a,b,h,left,F):
            key=bytes(u),a
            if seen.get(key,-1)>=left: return
            seen[key]=left
            stats[r]+=1
            final=q[b]==r
            wh=W[r][q[b]]
            for c in range(r):
                k=u[c]
                if k<=r: continue
                end=final and q[c]==r
                if not end and left<=1: continue
                g=F+W[k][q[c]]-W[r][q[c]]-W[k][r]
                if not end: g+=wh-W[k][q[b]]+W[k][r]-unit
                if g&flag!=flag: continue
                u[a],u[c],u[r]=h,r,k
                if end:
                    path=advance(r+1,left-1,g-W[k][q[r]]+W[k][r]-W[q[r]][r])
                else:
                    path=chain(b,c,k,left-1,g)
                u[a],u[c],u[r]=r,k,h
                if path is not None: return [(r,a,c)]+path
        h=u[r]
        for a,b in ((x,y),(y,x)):
            f=free+W[r][q[a]]-W[h][q[a]]+W[h][r]-unit
            if f&flag!=flag: continue
            result=chain(a,b,h,budget,f)
            if result is not None: return result
    path=advance(n,cap,slack)
    if path is not None: assert replay(p,path)==q and len(path)<=cap
    return path,dict(stats)

def main():
    assert replay(P,PATH)==Q
    orbits, labelled = Counter(),Counter()
    for group,p,q,upper in cases():
        path,_=relay(p,q,22,orders())
        if path is None:
            path=upper
        else:
            assert len(path)==22 and relay(p,q,21,orders())[0] is None
        d=len(path)
        assert replay(p,path)==q
        orbits[d]+=1
        labelled[d]+=len(group)
        print(json.dumps([group,masks(p),masks(q),path]))
    assert orbits=={22:44,23:51} and labelled=={22:102,23:108}
    print(json.dumps({"interval":[str(max(orbits))]*2}))

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
