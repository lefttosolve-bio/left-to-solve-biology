"""Exact full leaf-pair switch calculation for the supplied finite witnesses."""
from itertools import combinations
from math import comb
import json

def traverse(t,path=(),out=None):
    if out is None:out={}
    if isinstance(t,int):
        if t in out:raise ValueError('duplicate leaf')
        out[t]=path
    else:
        if len(t)!=2:raise ValueError('non-binary vertex')
        for i,s in enumerate(t):traverse(s,path+(i,),out)
    return out

def lca(a,b):
    for k,(x,y) in enumerate(zip(a,b)):
        if x!=y:return a[:k],1-2*x
    raise ValueError('one leaf is ancestor of another')

def matrix(A,B):
    a,b=traverse(A),traverse(B)
    n=len(a)
    if set(a)!=set(b) or set(a)!=set(range(n)):raise ValueError('leaf mismatch')
    rows=sorted({a[i][:k] for i in a for k in range(len(a[i]))})
    cols=sorted({b[i][:k] for i in b for k in range(len(b[i]))})
    m=[[0]*(n-1) for _ in range(n-1)];ri={p:i for i,p in enumerate(rows)};ci={p:i for i,p in enumerate(cols)}
    for i,j in combinations(range(n),2):
        u,s=lca(a[i],a[j]);v,t=lca(b[i],b[j]);m[ri[u]][ci[v]]+=s*t
    return rows,cols,m

def eliminate(m):
    n = len(m)
    factors = []
    graph = {k: set() for k in range(2*n)}
    for i, row in enumerate(m):
        for j, w in enumerate(row, n):
            if w:
                factors.append(((i,j), (w,-w,-w,w)))
                graph[i].add(j)
                graph[j].add(i)
    total = width = 0
    while graph:
        def rank(v):
            nbr = graph[v]
            return (len(nbr), sum(y not in graph[x] for x,y in combinations(nbr,2)), v)
        v = min(graph, key=rank)
        nbr = tuple(sorted(graph[v]))
        width = max(width, len(nbr))
        active = [(scope,table) for scope,table in factors if v in scope]
        factors = [(scope,table) for scope,table in factors if v not in scope]
        order = (v,)+nbr
        joint = [0]*(1<<len(order))
        for scope, table in active:
            pins = tuple(order.index(u) for u in scope)
            for ix in range(len(joint)):
                sub = sum(((ix>>p)&1)<<k for k,p in enumerate(pins))
                joint[ix] += table[sub]
        reduced = tuple(max(a,b) for a,b in zip(joint[::2],joint[1::2]))
        if nbr:
            factors.append((nbr,reduced))
        else:
            total += reduced[0]
        for u in nbr:
            graph[u].remove(v)
            graph[u].update(w for w in nbr if w!=u)
        del graph[v]
    return total,width


def audit(trees):
    a,b,m = matrix(*trees)
    norm,width=eliminate(m)
    count=comb(len(a)+1,2)
    assert (count-norm)%2 == 0
    return ((count-norm)//2, width)


WITNESSES = {21: [[[[[0, 3], 5], [[[1, 2], 6], 4]], [[[[[7, 13], 9], 12], [[8, 11], 10]], [[[[14, 18], 17], 20], [[15, 19], 16]]]], [[[[0, 14], 7], [[1, 8], 15]], [[[[2, 16], 9], [[3, 17], 10]], [[[4, 11], 18], [[[5, 19], 12], [[6, 13], 20]]]]]], 24: [[[[[0, 7], [2, 5]], [[1, 6], [3, 4]]], [[[[8, 15], [11, 12]], [[9, 13], [10, 14]]], [[[16, 21], [19, 22]], [[17, 20], [18, 23]]]]], [[[[[0, 8], 16], [[1, 17], 9]], [[[2, 10], 18], [[3, 19], 11]]], [[[[4, 20], 12], [[5, 13], 21]], [[[6, 14], 22], [[7, 23], 15]]]]], 25: [[[[[0, 3], [[1, 2], 4]], [[[5, 7], 9], [6, 8]]], [[[10, 14], [[11, 12], 13]], [[[[15, 18], 17], [16, 19]], [[[20, 22], 24], [21, 23]]]]], [[[[0, 15], [[5, 10], 20]], [[[1, 11], 21], [6, 16]]], [[[2, 22], [[7, 12], 17]], [[[[3, 18], 13], [8, 23]], [[[4, 14], 24], [9, 19]]]]]]}

def newick(tree):
    if isinstance(tree,int):
        return str(tree)
    return "(" + ",".join(newick(child) for child in tree) + ")"

if __name__=="__main__":
    for size, trees in WITNESSES.items():
        score, width = audit(trees)
        print(json.dumps({"n":size,"left":newick(trees[0])+";","right":newick(trees[1])+";",
                          "matching":[[v,v] for v in range(size)],"minimum":score,"width":width}))
        if size==25:
            primary=score
    print(json.dumps({"interval":[str(primary),str(primary)]}))
