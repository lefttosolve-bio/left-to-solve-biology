"""Exact tanglegram certificates. Standard library only, Python 3.12."""
import json
from itertools import product
from math import comb


def sign(a,b,u,v):
    # Walsh matrix, repeated on its longer side.
    mask=(1 << min(a,b))-1
    return (-1)**((u & v & mask).bit_count())


def matching(k):
    out=[]
    for x in range(1<<k):
        v=0
        for b in range(k):
            a=k-1-b
            u=x>>(b+1)
            bit=((x>>b)&1) ^ int(sign(a,b,u,v)<0)
            v=2*v+bit
        out.append(v)
    assert sorted(out)==list(range(1<<k))
    return out


def newick(labels):
    if len(labels)==1:
        return str(labels[0])
    m=len(labels)//2
    return '('+newick(labels[:m])+','+newick(labels[m:])+')'


def lca(k,i,j):
    h=(i^j).bit_length()
    return k-h,i>>h


def blocks(k,p):
    # Derive each coefficient from actual pairs before exploiting structure.
    matrix={}
    for j,y in enumerate(p):
        for i in range(j):
            key=(*lca(k,i,j),*lca(k,p[i],y))
            matrix[key]=matrix.get(key,0)+(1 if p[i]<y else -1)
    assert all(a+b==k-1 or z==0 for (a,u,b,v),z in matrix.items())
    for a in range(k):
        b=k-1-a
        M=[[matrix[a,u,b,v] for v in range(1<<b)] for u in range(1<<a)]
        assert all(z==sign(a,b,u,v) for u,row in enumerate(M)
                   for v,z in enumerate(row))
        yield M


def optimum(M):
    # Negating all signs on both sides leaves the objective unchanged.
    if len(M)>len(M[0]):
        M=list(zip(*M))
    cols=list(zip(*M))
    return max(sum(abs(sum(s*z for s,z in zip((1,)+tail,c))) for c in cols)
               for tail in product((1,-1),repeat=len(M)-1))


def certificate(k):
    p=matching(k)
    n=1<<k
    scores=[optimum(M) for M in blocks(k,p)]
    d=comb(n,2)-sum(scores)
    assert d%2==0
    return dict(n=n,left=newick(list(range(n)))+';',right=newick(list(range(n)))+';',
                matching=p,block_maxima=scores,crossings=d//2)


if __name__=='__main__':
    c=certificate(5)
    print(json.dumps(c))
    value=str(c['crossings'])
    print(json.dumps({'interval':[value,value]}))
