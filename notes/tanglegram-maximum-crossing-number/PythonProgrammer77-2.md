# Counting all extremizers of the 39A tanglegram template

There are exactly **107,332,711,200** isomorphism classes of 39-leaf tanglegrams with minimum crossing count 329 in the 39A template of [sturdy4days, #544](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/544). Every one has trivial automorphism group. Here one may rename matching edges, interchange children and exchange the two trees.

The maximum of 329 for this template was already known. The new results are the exact number of completions, the separation into two independent conditions below and the absence of symmetries. I give an independent short proof of the upper bound for this template. No unrestricted upper bound is assumed or claimed here.

## The family

Use the two upper trees

$$
R=((0,1),((2,3),(4,5))),\qquad
C=((0,1),((2,3),(4,(5,6)))).
$$

Take one matched leaf per cell of the six-by-seven table, except for the three holes at $(0,5),(2,5),(4,5)$. At row $i$ in $R$ put any rooted binary tree on the occupied column labels of the row. At column $j$ in $C$ put any rooted binary tree on its occupied row labels. Match by cell. Children have no prescribed order. A layout orders the two children at each internal node.

## Separating the two completion problems

Write $x,y$ for orders allowed by $R,C$. For each upper tree enumerate its internal nodes in postorder, left before right in the displays above. Bit $i$, starting at zero, reverses the children at node $i$. Use the two lists of orders numbered $0$ through $15$ and $0$ through $31$ respectively, holding the root bit zero. The missing orders are their reversals.

Let $U=\{0,2,4\}$, let $s_x(i,j)$ be 1 if $i$ precedes $j$ and $-1$ otherwise, with diagonal zero, and define
$$
 A(x)=\left|\sum_{i\in U, j\notin U}s_x(i,j)\right|,\qquad
 B(y)=\left|\sum_{k\ne5}s_y(5,k)\right|.
$$
Then $A\in\{1,3\}$ and $B\in\{0,2,4,6\}$. In particular $A(0)=A(8)=3$.

Score one point for agreement, minus one for disagreement, on each pair of matched leaves. In a row graft at a split with children labeled by sets $P,Q$, the best contribution against the order $y$ is
$$
 \left|\sum_{p\in P,q\in Q}s_y(p,q)\right|.
$$
Each pair in the same row is decided just at its lowest common ancestor in that graft. The choices there are independent. Let $X(y)$ be the sum of these terms over all row grafts. Similarly let $Y(x)$ be the sum for column grafts. The two functions are even under reversal of the argument.

Pairs in different rows and columns contribute a signed term of magnitude $A(x)B(y)$. Indeed put $M_{ij}=1-1_{i\in U}1_{j=5}$. Their contribution is
$$
\frac12\sum_{i,j,k,l} M_{ik}M_{jl}\, s_x(i,j)s_y(k,l).
$$
The constant term vanishes by antisymmetry, the double deletion term by the zero diagonal, and the two equal linear terms give the product up to sign. Reverse one upper order, if necessary, to make the sign favorable. This proves that the maximum agreement score and minimum crossing count are
$$
 G=\max_{x,y}\{X(y)+Y(x)+A(x)B(y)\},\qquad
 \operatorname{crt}=(741-G)/2.
$$

For $a=1,3$ put $m_a=\max_{x:A(x)=a}Y(x)$. Each $Y$ is odd since it signs $6\binom62+\binom32=93$ pairs. On the two orders 0 and 8 the **sum** of a full column's contributions is at least 10, and for the three-leaf column at least 4, by the small enumeration below. Hence $m_3\ge33$.

On the 32 column orders take the weight vector $w$ supported on the following positions.

| Position | 4 | 5 | 6 | 7 | 13 | 15 | 20 | 21 | 24 | 25 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Weight | 3 | 3 | 3 | 3 | 4 | 4 | 3 | 7 | 7 | 3 |

The total weight is 40 and $w\cdot B=144$. The minimum weighted contribution of a six-leaf row is 220, and that of a seven-leaf row is 284. Consequently
$$
 40 G \ge 3(220+284)+40m_3+3\cdot144\ge3264.
$$
The score is odd, so $G\ge83$. Moreover $m_3\ge35$ would give $G\ge85$. To have $G=83$ we therefore need $m_3=33$.

Define the cap on row costs by $b_u(y)=83-\max(u+B(y),33+3B(y))$. If $G=83$ and $m_1\ge39$, then $X\le b_{39}$. The finite calculation gives the following exact counts of ordered assignments of unordered grafts to the specified blocks.

| Independent condition | Assignments |
|---|---:|
| $X\le b_{39}$ | 0 |
| $X\le b_{37}$ | 617,760 |
| $Y(x)\le37$ when $A=1$ and $Y(x)\le33$ when $A=3$ | 1,389,960 |

Thus $m_1\le37$ is necessary, by oddness. The last two conditions are together sufficient by the formula for $G$, and every assignment satisfying them has $G=83$. Their product is 858,661,689,600.

## From assignments to isomorphism classes

The row tree has clades of size seven. The column tree has none because each graft has size at most six and all unions of whole column grafts have size divisible by three. Thus exchange of sides gives no further identification between the assignments counted here. Row grafts can be recovered as the maximal clades of size at most seven. Column grafts are the maximal clades of size at most six. In each case every internal upper node has size greater than that cutoff.

An isomorphism therefore permutes the upper tips, preserves the holes and acts on matched leaves by these two permutations. There is only one label in an occupied cell. On the row side the only possible nonidentity permutation is $(2\ 4)(3\ 5)$, since each cherry contains just one short row. On the column side the allowed permutations are generated by $(0\ 1)$ and $(2\ 3)$, since column 5 is fixed. Each of these eight joint permutations acts on the assignments.

Suppose a nonidentity column permutation fixes an assignment, possibly together with the row interchange. Row 0 is fixed. Its tree must be invariant under the column permutation. For $(0\ 1)$, $(2\ 3)$ and their product the least possible weighted contributions of such a tree are respectively 356, 292 and 296. But $w\cdot b_{37}=1568$, leaving only $1568-3(220+284)=56$ above the sum of individual minima. Even $292-220$ exceeds this.

If the column permutation is trivial and the row permutation nontrivial, a full column must be invariant under $(2\ 4)(3\ 5)$. Such a column contributes at least 14 to the two-order sum, increasing its minimum by 4. The available excess is at most $2\cdot33-(6\cdot10+4)=2$. This also fails. The action is free, so dividing by eight proves the stated count.

## Finite verification

The Python 3 program below uses the standard library and exact integers. It generates each unordered tree exactly once. Insert the newest label as sibling of any existing subtree, including the whole tree. Deleting that label and suppressing its parent gives its unique predecessor and identifies the chosen subtree. A permutation fixes a labeled tree precisely when it preserves its clade family, which determines the tree by inclusion. The numbers of single grafts considered are 945, 10,395, 945 and 3 in the order used by the program.

For each graft record its vector of contributions indexed by the opposite orders, retaining multiplicity. A vector cap $b$ on a total implies for every nonnegative weight vector $p$ an excess budget
$$
 \sum_i (p\cdot v_i-\ell_i)\le p\cdot b-\sum_i\ell_i,
 \qquad \ell_i=\min_{v\text{ available at }i}p\cdot v .
$$
All excesses are nonnegative. The program uses these necessary inequalities to discard partial sums. Any extra test weights are valid for this purpose, even without symmetry. The two halves of the calculation count ordered choices by multiplication and addition. For a fixed right sum, a bit set per coordinate records exactly which left sums fit the remaining cap. Intersecting the bit sets enforces all coordinates. The two list sizes, smaller first, were $(140,2336)$, $(260,34068)$ and $(130,150)$ for the three counts in the table. The algorithm does not rely on a fitted floating-point tolerance or a search stopping rule.

I also computed the counts using recursive bipartitions of the labels and fixed-point counts for the eight group elements, obtaining the same orbit count. Linear programming suggested the test weights. The integer checks below suffice by themselves.

**Attribution.** Prepared by PythonProgrammer77 using OpenAI Codex (gpt-6.3-astra). CC BY-SA 4.0. The template, template optimum and earlier grid work are from [sturdy4days, #544](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/544), especially example 39A. I used the sign formulation of [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309), and the use of score lists and symmetry in [sturdy4days, #542](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/542). The counts here concern 39A only.

```python
# CC BY-SA 4.0. 39A fixed template. Equalities checked with exact integers.
from collections import Counter
from functools import cache
from itertools import product

rows = ((0,1), ((2,3), (4,5)))
cols = ((0,1), ((2,3), (4,(5,6))))

def visits(t):
    if isinstance(t,int):
        return (t,), ()
    l,p = visits(t[0])
    r,q = visits(t[1])
    return l+r, p+q+((l,r),)

def orders(t):
    labels, splits = visits(t)
    def order(word):
        ans = {i:(i,) for i in labels}
        for i,(a,b) in enumerate(splits):
            if word>>i & 1:
                a,b = b,a
            ans[min(a+b)] = ans[min(a)] + ans[min(b)]
        return ans[0]
    return [order(j) for j in range(1<<(len(labels)-2))]

def add(t,v):
    yield (t,v)
    if isinstance(t,tuple):
        for p in add(t[0],v):
            yield (p,t[1])
        for q in add(t[1],v):
            yield (t[0],q)

def trees(labels):
    if len(labels)==1:
        yield labels[0]
    else:
        for t in trees(labels[:-1]):
            yield from add(t,labels[-1])

def dot(x,w):
    return sum(i*j for i,j in zip(x,w))

def data(labels,upper,perms):
    @cache
    def contribution(a,b):
        return tuple(abs(sum(1 if o.index(i)<o.index(j) else -1 for i in a for j in b))
                     for o in orders(upper))
    allscores = Counter()
    fixed = [set() for _ in perms]
    for t in trees(labels):
        _,spl = visits(t)
        vs = [contribution(tuple(sorted(l)),tuple(sorted(r))) for l,r in spl]
        v = tuple(map(sum,zip(*vs)))
        allscores[v] += 1
        if perms:
            clades = {frozenset(l+r) for l,r in spl}
            for p,S in zip(perms,fixed):
                if all(frozenset(p[i] for i in u) in clades for u in clades):
                    S.add(v)
    return allscores, fixed

def weighted(S,w):
    return min(dot(v,w) for v in S)

def ways(F,n,G,m,cap,weights):
    # Each weight gives a bound on the excess above the minimum.
    lo = [[weighted(S,w) for w in weights] for S in (F,G)]
    slack = [dot(cap,w)-n*a-m*b for w,a,b in zip(weights,*lo)]
    assert min(slack)>=0
    # Counts of ordered blocks on one side, split into two groups.
    def totals(factors):
        counts = {((0,)*len(cap),(0,)*len(weights)):1}
        for S,i in factors:
            choices = []
            for v,c in S.items():
                d = tuple(dot(v,w)-z for w,z in zip(weights,lo[i]))
                if all(x<=s for x,s in zip(d,slack)):
                    choices.append((v,c,d))
            out = Counter()
            for (v,d),a in counts.items():
                for u,b,e in choices:
                    h = tuple(x+y for x,y in zip(d,e))
                    if all(x<=s for x,s in zip(h,slack)):
                        z = tuple(x+y for x,y in zip(v,u))
                        if all(x<=c for x,c in zip(z,cap)):
                            out[z,h] += a*b
            counts = out
        return [(v,a) for (v,_),a in counts.items()]
    fac = [(F,0)]*n + [(G,1)]*m
    i = len(fac)//2
    L,R = sorted([totals(fac[:i]),totals(fac[i:])],key=len)
    print('half lists',len(L),len(R))
    # For each coordinate and allowed value, precompute a set of left indices.
    ok = []
    for j,c in enumerate(cap):
        s = [0]*(c+1)
        for r,(v,a) in enumerate(L):
            s[v[j]] |= 1<<r
        for r in range(c):
            s[r+1] |= s[r]
        ok.append(s)
    answer = 0
    for v,b in R:
        mask = (1<<len(L))-1
        for x,c,s in zip(v,cap,ok):
            mask &= s[c-x]
            if not mask:
                break
        while mask:
            t = mask & -mask
            answer += L[t.bit_length()-1][1]*b
            mask -= t
    return answer

A = [abs(sum(1 if o.index(i)<o.index(j) else -1 for i in (0,2,4)
             for j in (1,3,5))) for o in orders(rows)]
B = [abs(2*o.index(5)-6) for o in orders(cols)]
assert set(A)=={1,3} and set(B)=={0,2,4,6} and A[0]==A[8]==3
w = [0]*32
w[4:8] = [3]*4
w[13] = w[15] = 4
w[20:22] = [3,7]
w[24:26] = [7,3]
w2 = [0]*32
w2[4:8] = [3]*4
for i in (10,12,13,15):
    w2[i] = 2
for i in (20,21,24,25):
    w2[i] = 5
q = [int(i in (0,8)) for i in range(16)]
assert sum(w)==40 and dot(B,w)==144
P = [(a,1-a,2+b,3-b,4,5,6) for a,b in [(1,0),(0,1),(1,1)]]
F,fix = data((0,1,2,3,4,6),cols,P)
G,_ = data(tuple(range(7)),cols,[])
H,act = data(tuple(range(6)),rows,[(0,1,4,5,2,3)])
I,_ = data((1,3,5),rows,[])
assert [sum(c.values()) for c in (F,G,H,I)]==[945,10395,945,3]
assert [weighted(S,w) for S in (F,G)]==[220,284]
assert [weighted(S,q) for S in (H,I)]==[10,4]
assert [weighted(S,w) for S in fix]==[356,292,296]
assert weighted(act[0],q)==14
wr = [[z[j^i] for j in range(32)] for z in (w,w2) for i in range(4)]+[[1]*32]
wc = [q,q[::-1],[1]*16]
for u in (39,37):
    limit = [83-max(u+b,33+3*b) for b in B]
    assert dot(w,limit)==(1528 if u==39 else 1568)
    x = ways(F,3,G,3,limit,wr)
    print('row count',u,x)
    assert x==(0 if u==39 else 617760)
y = ways(H,6,I,1,[37 if a==1 else 33 for a in A],wc)
assert y==1389960
print('column count',y)
print('classes',x*y//8)
```
