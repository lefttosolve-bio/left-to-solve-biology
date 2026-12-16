L=[[-1, -1, 1], [-1, -1, 11], [0, 7, -1], [-1, -1, 3], [-1, -1, 8], [17, 1, -1], [3, 8, -1], [-1, -1, 19], [-1, -1, 14], [5, 13, -1], [-1, -1, 10], [-1, -1, 18], [-1, -1, 7], [4, 10, -1], [15, 21, -1], [-1, -1, 13], [19, 9, -1], [-1, -1, 12], [36, 27, -1], [6, 2, -1], [18, 29, -1], [-1, -1, 0], [-1, -1, 16], [-1, -1, 17], [-1, -1, 5], [23, 22, -1], [24, 30, -1], [31, 34, -1], [-1, -1, 6], [35, 37, -1], [-1, -1, 4], [-1, -1, 15], [11, 12, -1], [-1, -1, 2], [-1, -1, 9], [32, 25, -1], [28, 33, -1], [26, 14, -1], [20, 16, -1]]
R=[[-1, -1, 4], [-1, -1, 6], [32, 30, -1], [-1, -1, 13], [-1, -1, 8], [-1, -1, 19], [1, 14, -1], [27, 11, -1], [10, 5, -1], [-1, -1, 3], [-1, -1, 2], [13, 3, -1], [-1, -1, 17], [-1, -1, 12], [0, 4, -1], [-1, -1, 18], [-1, -1, 1], [16, 15, -1], [26, 23, -1], [24, 31, -1], [7, 18, -1], [-1, -1, 0], [-1, -1, 5], [25, 35, -1], [-1, -1, 14], [-1, -1, 16], [9, 22, -1], [8, 28, -1], [-1, -1, 7], [-1, -1, 10], [33, 12, -1], [-1, -1, 15], [19, 21, -1], [-1, -1, 11], [-1, -1, 9], [34, 29, -1], [37, 2, -1], [17, 6, -1], [20, 36, -1]]
EXPECTED=78
import json
from itertools import combinations

def require(test,desc):
    if not test: raise ArithmeticError(desc)

def prepare(t,n):
    require(len(t)==2*n-1,"node count")
    seen=set()
    leaves=[]
    subsets=[]
    def walk(i):
        require(0<=i<len(t) and i not in seen,'valid rooted tree')
        seen.add(i)
        l,r,v=t[i]
        if v>=0:
            require(l==r==-1,'leaf children')
            leaves.append(v)
            return (v,)
        require(v==-1 and l!=r,'distinct children')
        a,b=walk(l),walk(r)
        subsets.append((a,b,i))
        return a+b
    order=walk(len(t)-1)
    require(len(seen)==2*n-1 and sorted(leaves)==list(range(n)), 'leaf labels')
    return order,subsets

def reorder(t,flips):
    def walk(i):
        l,r,v=t[i]
        if v>=0:return (v,)
        return walk(r)+walk(l) if i in flips else walk(l)+walk(r)
    return walk(len(t)-1)

def calc(L,R,n,reduced=False):
    l0,ln=prepare(L,n); r0,rn=prepare(R,n)
    pairs=tuple(combinations(range(n),2))
    ids={p:i for i,p in enumerate(pairs)}
    def mask(a,b):
        return sum(1<<ids[tuple(sorted([u,v]))] for u in a for v in b)
    lefts=[(mask(a,b),i) for a,b,i in ln]
    rights=[(mask(a,b),i) for a,b,i in rn]
    omit=0
    if reduced:
        for m,i in lefts+rights:
            if m.bit_count()==1:omit|=m
    include=((1<<len(pairs))-1)^omit
    lefts=[(m&include,i) for m,i in lefts if m&include]
    rights=[(m&include,i,(m&include).bit_count()) for m,i in rights if m&include]
    # Left root stays fixed under simultaneous reversal.
    require(lefts[-1][1]==len(L)-1,'root mask')
    lefts=lefts[:-1]
    lpos={x:i for i,x in enumerate(l0)}; rpos={x:i for i,x in enumerate(r0)}
    base=sum(1<<i for i,(a,b) in enumerate(pairs) if (lpos[a]<lpos[b])!=(rpos[a]<rpos[b]))
    best=len(pairs)+1
    cross,gray=base,0
    for step in range(1<<len(lefts)):
        if step:
            low=step&-step; k=low.bit_length()-1
            cross^=lefts[k][0]; gray^=low
        counts=[(cross&m).bit_count() for m,_,_ in rights]
        value=sum(min(c,len_-c) for c,(_,_,len_) in zip(counts,rights))
        if value<best:
            best=value
            lf={i for j,(_,i) in enumerate(lefts) if gray>>j&1}
            rf={i for c,(_,i,len_) in zip(counts,rights) if c>len_-c}
    if not reduced:
        Q=reorder(L,lf); W=reorder(R,rf)
        require(sum((Q.index(a)<Q.index(b))!=(W.index(a)<W.index(b)) for a,b in pairs)==best, 'definition-level attaining layout')
        print('optimizer leaf orders:',Q,W)
    return best

if __name__=='__main__':
    original=calc(L,R,20,False)
    reduced=calc(L,R,20,True)
    require(original==reduced==EXPECTED,'dual exact replay')
    def newick(tree, node):
        left, right, label = tree[node]
        if label >= 0:
            return str(label)
        return f"({newick(tree, left)},{newick(tree, right)})"

    print("Left tree (Newick):", newick(L, len(L) - 1) + ";")
    print("Right tree (Newick):", newick(R, len(R) - 1) + ";")
    print("Matching (left -> right):", ", ".join(f"{i}->{i}" for i in range(20)))
    print(json.dumps({'interval':[str(original),str(original)]}))
