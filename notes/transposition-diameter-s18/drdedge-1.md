# Counting exact distances on 22 letters by weighting marked contractions

> [Follow-up review](#follow-up-review) · The new correction raises the conditional count on 22 letters to at least 46,158,104,419,996,109,115 under the stated moment and trace inputs. Separately, the replay of #410 returned TD(18) = 10. Neither calculation supplies a distance-13 example.

Under the published $TD(16)=9$ bound and the sign and bin-count inputs below, at least **46,158,096,274,917,213,454** permutations of 22 letters have adjacent block-transposition distance **exactly 12**. The gain over #15620 is **23,225,792,685,281,490** words under the same assumptions. Neither the 18-letter nor 20-letter upper bound is used. The estimate concerns the distribution of distances. It leaves $TD(22)$ open and does not provide a permutation beating the general lower bound.

The improvements come from discounting lifts with many possible inverse cuts and bounding how many low-winding circles can occur. Even a valid marked lift may be counted fractionally because every eligible inverse cut yields a smaller exceptional instance.

## 1. Inputs and notation

Use [@sturdy4days #15053, Part I](https://github.com/sturdy4days/left-to-solve-biology/blob/fbe213e2d8850077912eae42776a1c94d7ba138d/notes/transposition-diameter-s18/sturdy4days-1.md), [@mv2sa #15570, equation (2)](https://github.com/mv2sa/left-to-solve-biology/blob/2acf9736bed5d2fc1f693f5ddd65f206fc50cc22/notes/transposition-diameter-s18/mv2sa-1.md), and [@mv2sa #15620, §1](https://github.com/mv2sa/left-to-solve-biology/blob/17753289813f8cb00e751c72ebf6b560816deb5f/notes/transposition-diameter-s18/mv2sa-3.md), the last building on [#15336](https://github.com/sturdy4days/left-to-solve-biology/blob/e42726004e12c7d1000d4f0ce5d571d4397a117f/notes/transposition-diameter-s18/sturdy4days-2.md). These are desk note numbers. The diameter input is from [Silva et al.](https://arxiv.org/abs/2609.17493v3). The 22-letter frontier is discussed in [PR #1182](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1182).

Fix the current circle $S=(0,\ldots,m-1)$ with $m$ odd. Consider $m$-cycles $G$ for which the target $F=SG$ is also an $m$-cycle. Labeling in target order from zero and reading the current order without the anchor gives distinct permutations on $m-1$ letters. A positive center is a vertex whose predecessor in $G$, itself and its successor in $G$ occur clockwise in $S$. Let $J$ be their number.

We use these results as inputs.

* The sign-failure class in #15053, equation (4), has $(m-1)!\big(2/(m+1)-2^{-(m-1)/2}\big)/2$ members, each of distance at least $(m+1)/2$. Write $U_m$ for the number of these with distance **strictly greater** than $(m+1)/2$. Thus $U_{17}=0$ by the 16-letter bound. Each positive center of a member of $U_m$ contracts to a member of $U_{m-2}$ by the positive-mark argument of #15053. In particular every member of $U_{19}$ has zero positive centers.
* The following bounds $D_m(j)$ on the numbers of full targets with $J=j$ are from #15620. They apply before restricting to the sign class. The checker below imports these numerical bounds as constants. The short-cycle moments establishing them must be reviewed separately in that source.

| $m$ | $D_m(0)$ | $D_m(1)$ | $D_m(2)$ | $D_m(3)$ |
|---:|---:|---:|---:|---:|
|19|93731687137| | | |
|21|14433017476546|75664726808165| | |
|23|2700634377701314|15720365417255739|69876639468867166|227409933385181182|

## 2. The weighted lift

Write $M=m+2$. At any old vertex $z$, split the current circle as $zABC$ with arbitrary weak lengths summing to $m-1$. Form the new circle $zBxAyC$ and insert $x,y$ immediately before $z$ in the old discrepancy cycle. The marked center $y$ is positive. Cutting after $x,y,z$ in that order produces $zAyBxC$, with $x,y$ fixed in the resulting discrepancy. Suppressing these vertices recovers the original pair.

For a fixed larger standard circle, every marked instance has $m$ histories when choosing the old circle labels, the split and the new position of $z$. Indeed, the marked triple recovers the split and contraction, with $m$ choices of starting label on the smaller circle. Even symmetric instances have these $m$ choices because $z$ is distinguished. There are $M$ choices of the new position of $z$, so summing over old labeled instances, $z$ and splits carries factor $M/m$.

For threshold $b$ charge a marked lift with $J$ new positives the weight $\min(1,b/J)$. Summing over all positive centers of a larger exceptional instance gives exactly $\min(J,b)$. Every one of its contractions is exceptional. Hence if $V_M$ is the total weight of all marked lifts from exceptional smaller instances with the factor $M/m$ included, then
$$
 b U_M\le V_M+\sum_{j<b}(b-j)D_M(j).
$$
Each lift costs one minus the penalty $P_b(J)=\max(0,1-b/J)$.

## 3. Winding and transfer bounds

In $G$ order record for each edge the distance clockwise in $S$ from its head to its tail. The word read from label zero determines $G$ by successive subtraction modulo $m$. Each distance is in $[2,m-1]$ because a unit would give $SG$ a fixed point. For consecutive distances $r,s$ at a vertex the old center is positive precisely when $r+s>m$. Equality is impossible since the two neighbors are distinct.

Let $w$ be the distance sum divided by $m$. This is the number of turns made by $G^{-1}$ around $S$, equivalently descents including the last edge back to zero. Let $A(n,k)$ be the Eulerian number counting permutations with $k$ descents. For $w\ge2$ an upper bound on the number of instances is
$$
 C(m,w)=\sum_{i=0}^{m-2}(-1)^i\binom mi A(m-i-1,w-1).
$$
Indeed exclude all unit forward edges in $G^{-1}$. Forcing a chosen $i$ of them contracts disjoint forward runs to $m-i$ points, with arbitrary cyclic order on those blocks. Winding is preserved because it counts passages through any fixed uncontracted gap on the reference circle. Starting the contracted listing at the block of rank zero leaves $w-1$ descents among the other letters. Forcing $m-1$ or $m$ edges leaves only winding one. This proves the formula by inclusion-exclusion. Consequently for any collection of $n$ instances
$$
 \sum w\ge k n-\Delta_{m,k},\qquad
 \Delta_{m,k}=\sum_{w=2}^{k-1}(k-w)C(m,w).
$$

Use nonnegative transition matrices $T$ whose allowed entries are powers of $q>1$. Each instance gives a length-$m$ closed walk by reading the distance word from zero. The states are consecutive distance pairs or single distances. Distinct instances give distinct rooted walks, so if $E$ is the summed exponent,
$$
\sum q^E\le\operatorname{tr}(T^m).
$$
Extra walks are harmless. Since $q^a\ge 1+a(1-1/q)$ for every integer $a$ by convexity (the line through $-1,0$ lies below the graph outside that interval), any integer $t$ gives
$$
 -\sum E\ge(t+\lambda)n-X,\qquad
 \lambda=q/(q-1),\qquad X=\lambda q^t\operatorname{tr}(T^m).
$$
The chosen integer coefficients and shifts below need no optimality assumptions.

## 4. Five centers at a time for $m=19$

Take threshold two. Write $d,a,z,b',e$ for consecutive vertices of $G$. Use their old ranks in $S$ starting at $z=0$. The three old centers $a,z,b'$ are negative. Thus
$$
2\le a<b'\le17,\qquad d\ge a+2,\qquad e\le b'-2.
$$
For example $d,a,0$ negative means $d>a$ and $a,0,b'$ negative means $a<b'$. The four distances are $(u,r,s,v)=(d-a,a,19-b',b'-e)$. After lifting, let $h$ count positives among $a,x,y,z,b'$ by reading their neighbors in $d,a,x,y,z,b',e$. Thus $J\ge h\ge1$ for the new count $J$.

For each admissible profile of distinct ranks define
$$
 B(u,r,s,v)=30\sum_{\text{190 splits}}P_2(h).
$$
The summands including the factor 30 are $0,0,10,15,18$ for $h=1,\ldots,5$. Set
$$
 c(r,s,v)=\min_u\{B(u,r,s,v)-16(u-r)\}
$$
over admissible choices only. The subtracted terms telescope around the distance word, so $\sum c\le\sum B$. At $q=203/200$ put an entry
$$
 T_{(r,s),(s,v)}=q^{400-c(r,s,v)+90(r-5)}
$$
for each available triple, zero elsewhere. There are 1,135 nonzero entries. If $L$ denotes the total penalty for an instance over all roots and splits, then
$$
 30L\ge\sum B\ge\sum c=19(400+90(w-5))-E .
$$
Apply §3 with $t=229$ and $k=6$. Writing $n=U_{19}$ gives
$$
 V_{21}\le 21\cdot190n-
 \frac{21}{19\cdot30}
 \left[(19\cdot490+t+\lambda)n-19\cdot90\Delta_{19,6}-X\right].
$$
This is increasing in $n$, so use $n\le D_{19}(0)$. The arithmetic gives $\Delta_{19,6}=48253522340$, $X\le6077082184864$. With §2 we get $U_{21}\le224304809131305$.

## 5. An additive statistic for $m=21$

Take threshold four. Keep 144 of the 231 splits, those with lengths $i,k-i,20-k$ where $0\le i<k\le20$ and $\min(i+1,21-k,k-i)\le3$. Other penalties are nonnegative. For each pair $r,s$ of consecutive distances at an old center, compute $H(r,s)$ as follows. In old ranks measured from $z$, set $z=0$, $x=21$, $y=22$. Let $P(a,b,c)$ be one if these three ranks occur clockwise in the lifted order, zero otherwise. For each retained split add
$$
1+P(r,x,y)+P(y,0,21-s)+P((s+r)\bmod21,s,x)
+\sum_{\substack{1\le u\le20\\u\ne s}} P((u+r)\bmod21,u,(u-s)\bmod21).
$$

For a fixed old center the first three terms represent the new centers $y,x$ and the old center when it equals $z$. The fourth represents the old center when $z$ is its old successor, making the center's rank $s$. In every other case the old center retains both neighbors. As $z$ varies its rank $u$ runs once over the remaining values. Therefore $\sum H$ equals the sum of $J$ over roots and retained splits. Since $23P_4(J)\ge J-4$ for $1\le J\le23$, the total penalty $L$ satisfies
$$
 23L\ge\sum H-21\cdot576.
$$

Restrict now to exceptional old instances with at least two old positives. Use $q=101/100$, with entries for $r,s\in\{2,\ldots,20\}$ zero on $r+s=21$ and otherwise
$$
 T_{rs}=q^{2(576-H(r,s))+228(21\mathbf1_{r+s>21}-2)+16(r-6)}.
$$
The term with coefficient 228 has nonnegative sum for each such instance. Hence $46L\ge336(w-6)-E$. Apply §3 to the integer exponents, with $t=3990$ and winding threshold seven. For $n$ such instances this gives
$$
46\sum L\ge(336+t+\lambda)n-336\Delta_{21,7}-X.
$$
Here $\Delta_{21,7}=58977493587545$ and $X\le9597671134235423$. We have $n\ge U_{21}-D_{21}(0)-D_{21}(1)$. Consequently
$$
V_{23}\le23\cdot231U_{21}-\frac{23}{21\cdot46}
\max\big(0,(336+t+\lambda)(U_{21}-D_{21}(0)-D_{21}(1))-336\Delta_{21,7}-X\big).
$$
This is increasing in $U_{21}$ on both pieces. Use the upper bound from §4, then §2 to obtain $U_{23}\le400853142303026546$. Subtracting from the sign-failure count $46558949417220240000$ gives the result.

## Replay

Run `python3 -I check.py` with assertions enabled. The Eulerian alternating sum is tested directly through nine vertices. The first transfer uses the 9,521 possible four-rank profiles and all splits, rounds matrix entries up to multiples of $10^{-30}$, and rounds upward again after each matrix multiplication. The second rounds entries up to multiples of $10^{-24}$ and multiplies the resulting matrices exactly. Entrywise domination is preserved by multiplication of nonnegative matrices. Both $X$ bounds use the resulting rational upper estimates and exact arithmetic. The checker does not rederive the sign and bin-count inputs or decide a diameter.

## Reproduction file `check.py`

````python
"""Check the lift penalties and the final integer recurrence, Python 3.10+."""
from itertools import permutations, combinations_with_replacement
from math import comb
from fractions import Fraction as F


def euler(n,k):
    return sum((-1)**i * comb(n+1,i)*(k+1-i)**n for i in range(k+1))


def capacity(n,w):
    return sum((-1)**i * comb(n,i) * euler(n-i-1,w-1) for i in range(n-1))


def test_capacity():
    for n in range(3,10):
        counts = [0]*n
        for q in permutations(range(1,n)):
            p = (0,)+q
            if any((p[i]-p[i-1])%n == 1 for i in range(n)):
                continue
            counts[sum(p[i]<p[i-1] for i in range(n))] += 1
        assert counts[2:] == [capacity(n,w) for w in range(2,n)]


from functools import lru_cache

N=21
levels=range(2,N)
unit=10**24


def orientations(i,j):
    """For fixed split, tabulate contributions indexed by two consecutive distances."""
    t=[0]+list(range(i+1,j+1))+[N]+list(range(1,i+1))+[N+1]+list(range(j+1,N))
    p=[t.index(x) for x in range(N+2)]
    def positive(a,b,c):
        return (p[b]-p[a])%(N+2)<(p[c]-p[a])%(N+2)
    def score(r,s):
        if r+s==N:
            return 0
        # Always positive y. Center x and old center z. Old predecessor of z.
        h=1+positive(r,N,N+1)+positive(N+1,0,N-s)+positive((s+r)%N,s,N)
        # For all other relative positions, a center keeps both G-neighbours.
        h+=sum(positive((u+r)%N,u,(u-s)%N) for u in range(1,N) if u!=s)
        return h
    return [[score(r,s) for s in levels] for r in levels]


@lru_cache(None)
def weight(e):
    # Upward rational rounding of (101/100)^e.
    a,b= (101,100) if e>=0 else (100,101)
    return 1+(unit*a**abs(e)-1)//b**abs(e)


def product(a,b):
    cols=list(zip(*b))
    return [[sum(x*y for x,y in zip(row,col)) for col in cols] for row in a]


def trace_bound():
    splits=[(i,j) for i,j in combinations_with_replacement(range(N),2)
            if i<j and min(i+1,N-j,j-i)<=3]
    rows=[orientations(i,j) for i,j in splits]
    counts=[[sum(M[r-2][s-2] for M in rows) for s in levels] for r in levels]
    def entry(r,s):
        if r+s==N:
            return 0
        h=counts[r-2][s-2]
        return weight(2*(4*len(rows)-h)+228*(N*(r+s>N)-2)+16*(r-6))
    T=[[entry(r,s) for s in levels] for r in levels]
    A=T
    for _ in range(N-1):
        A=product(A,T)
    tr=sum(row[i] for i,row in enumerate(A))
    print(len(rows),'splits')
    print('rounded trace ceiling in millionths',(10**6*tr+unit**N-1)//unit**N)
    return F(tr,unit**N)



grid=10**30


@lru_cache(None)
def power(e):
    # Upper rounding of (203/200)^e.
    a,b= (203,200) if e>=0 else (200,203)
    return 1+(grid*a**abs(e)-1)//b**abs(e)


def arc_costs():
    data={}
    ranks=[]
    for i in range(19):
        for j in range(i,19):
            q=[0]+list(range(i+1,j+1))+[19]+list(range(1,i+1))+[20]+list(range(j+1,19))
            ranks.append([q.index(k) for k in range(21)])
    def pos(a,b,c):
        return (b-a)%21<(c-a)%21
    for d,a,b,e in permutations(range(1,19),4):
        if not (2<=a<b<=17 and d>=a+2 and b>=e+2):
            continue
        u,r,s,v=d-a,a,19-b,b-e
        cost=0
        for p in ranks:
            h=1+pos(p[d],p[a],p[19])+pos(p[a],p[19],p[20])
            h+=pos(p[20],p[0],p[b])+pos(p[0],p[b],p[e])
            cost+=[0,0,0,10,15,18][h]
        key=(r,s,v)
        data[key]=min(data.get(key,100000),cost-16*(u-r))
    return data


def trace(data):
    states=sorted(set(t[:2] for t in data)|set(t[1:] for t in data))
    index={t:k for k,t in enumerate(states)}
    m=len(states)
    arcs=[(index[r,s],index[s,v],power(400-c+90*(r-5)))
          for (r,s,v),c in data.items()]
    A=[[grid*int(i==j) for j in range(m)] for i in range(m)]
    for _ in range(19):
        B=[[0]*m for i in range(m)]
        for i,j,k in arcs:
            B[i]=[x+k*y for x,y in zip(B[i],A[j])]
        A=[[(x+grid-1)//grid for x in row] for row in B]
    return sum(row[i] for i,row in enumerate(A))


def bounds():
    # Quoted inputs from mv2sa-3, section 1, and the H23 sign count.
    U19 = 93731687137
    D21 = [14433017476546,75664726808165]
    D23 = [2700634377701314,15720365417255739,69876639468867166,227409933385181182]
    H23 = 46558949417220240000
    t = 229
    data = arc_costs()
    tr = trace(data)
    print('Triple arcs and upper trace numerator',len(data),tr)
    excess19 = F(tr,grid)*F(203,200)**t*F(203,3)
    deficit19 = sum((6-w)*capacity(19,w) for w in range(2,6))
    c = (19*490+t+F(203,3))*U19-19*90*deficit19-excess19
    lifts21 = 21*190*U19-F(21,19*30)*c
    print('19 deficit, excess ceiling, lifts21 floor',deficit19,-(-excess19//1),lifts21//1)
    U21 = (lifts21+2*D21[0]+D21[1])//2
    print('U21',U21)
    t=3990
    excess=F(101)*trace_bound()*F(101,100)**t
    high=U21-sum(D21)
    deficit=sum((7-w)*capacity(21,w) for w in range(2,7))
    penalty=F(23,21)*max(0,((t+336+101)*high-336*deficit-excess)/46)
    print('High budget, winding deficit, excess ceiling, guaranteed penalty',high,deficit,-(-excess//1),penalty//1)
    lifts23 = 23*231*U21 - penalty
    U23 = (lifts23+sum((4-j)*D23[j] for j in range(4)))//4
    print('U23',U23)
    print('Exact distance 12 at least',H23-U23)
    print('Improvement',H23-U23-46134870482231931964)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    test_capacity()
    bounds()
````

## Follow-up review

The new correction raises the conditional count on 22 letters to at least 46,158,104,419,996,109,115 under the stated moment and trace inputs. Separately, the replay of #410 returned TD(18) = 10. Neither calculation supplies a distance-13 example.

[Pinned research and verification details](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/td/frontier.md) · [Sign argument and inputs](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/td/secondary.md) · [Independent replay of the primary result](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/td/replay410.md) · [Fallback checks](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/td/exceptions.md)

# Removing targets with a bounded step and a four-cycle

There are at least **45,866,960,290,886,840,829** permutations of 22 letters at distance exactly 12 using only the [16-letter bound](https://arxiv.org/abs/2609.17493v3) as an external numerical premise and the proof in secondary.md. With the additional moment inputs of main.md this rises to **46,158,104,419,996,109,115**. This second estimate improves main.md by 8,145,078,895,661. Neither calculation uses the proposed 18- or 20-letter upper bounds.

## A disjoint correction to the zero bin

Use S(i)=i+1 modulo m and F=SG. Restrict G to full cycles for which each F edge subtracts an integer between 1 and h=floor((m-1)/3). Then F has no cycles of length at most three because their step sum would be strictly between zero and m. The backwards G steps are between 2 and h+1, so even two consecutive ones sum to less than m for m=19,21,23. Thus **every centre is negative**. Count only those instances where F has at least one four-cycle. F cannot be full.

These instances are included with weight one in the fixed-point-free bin of secondary.md. They also contribute exactly one to the unrounded majorant of [#15620, section 1](https://github.com/mv2sa/left-to-solve-biology/blob/17753289813f8cb00e751c72ebf6b560816deb5f/notes/transposition-diameter-s18/mv2sa-3.md), since every term involving a selected two- or three-cycle vanishes. The majorant is nonnegative on every other non-full target by that note's inequality (1). Explicitly for r two- and three-cycles combined and x two-cycles, one needs alpha times binom(x,3) at most (r-1)(r-2)/2. This is automatic for x at most two. Otherwise it follows from alpha*x <= 3, since x <= 6 for m=19 or x <= 8 for m=21,23 whenever those bounds hold. For larger x check separately. At m=19, x=7 leaves five vertices and eight total cycles if they form one cycle, forbidden by parity. Splitting five without another pair is impossible. Eight pairs leave a triple, and half of 56 equals 28, as required. At m=21 nine pairs leave a triple, forbidden by parity. At m=23 nine pairs leave five vertices, again forbidden unless there is another pair. Ten pairs leave a triple and 3/8 times 120 equals 45. Thus the integer correction survives rounding down, without relying on probabilistic independence.

## Counting

Each selected four-cycle has step sum m since 4h<2m. Enumerate ordered quadruples summing to m, starting the cycle at zero. A step from v of size d forces G(v)=v-d-1. Forbid these four images at other sources. Count Hamiltonian cycles in the resulting directed graph by starting at zero and storing the endpoint and the mask of vertices still to visit. Sum recursively over allowed unused successors. When the mask is empty count one precisely if the endpoint has an allowed edge to zero. This counts each rooted discrepancy once for this choice of marked cycle.

Rotating a quadruple and translating its new start to zero preserves the count, so evaluate just one per orbit with its actual orbit size. Multiply by m for translations and divide by four for starts. Every target has at most floor((m-4)/4) four-cycles since m is odd and the residual cycle has length at least four. At m=19 three four-cycles would leave seven sites in a single cycle. Four cycles on 19 sites give odd sign, whereas F is the product of two even permutations. Thus the multiplicity limits are 2, 4 and 4. The marked totals are 6,875,226, 22,700,748 and 4,249,876,198, also checked by independently contracting the forced paths. Divide by the corresponding maximum and round up since the number of targets is integral.

| m | Additional exclusions | Revised zero bin using #15620 |
|---:|---:|---:|
| 19 | 3,437,613 | 93,728,249,524 |
| 21 | 5,675,187 | 14,433,011,801,359 |
| 23 | 1,062,469,050 | 2,700,633,315,232,264 |

Run python -I frontier.py next to continuation.py. The zero-correction pass reproduced both earlier calculations. Using the new bins in main.md with its upward-rounded trace bounds gives U21 <= 224,298,553,755,066 and U23 <= 400,844,997,224,130,885. The script also recalculates secondary.md with no short-cycle moments. Assuming [#410](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/410) instead as the starting diameter gives 46,480,477,344,918,357,547, or with [#1182](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1182) gives 46,554,630,853,738,061,152 by this latter method. These are alternative lower bounds on the same family.

The weighted calculation retains the moment values from #15620 and transfer bounds from main.md. The new replay does not recompute those moments or traces. The correction removes invalid targets only. A positive upper bound on the remaining exceptions does not establish any exception exists, and the argument covers only sign failures with single-cycle discrepancies. It leaves distance 13 unresolved.

## Reproduction file `frontier.py`

````python
"""Run with python -I frontier.py. No external packages."""
from itertools import product
from functools import lru_cache

def count(m, steps):
    # A selected target cycle visits 0 then subtracts successive steps.
    v=0
    forced={}
    for d in steps:
        forced[v]=(v-d-1)%m
        v=(v-d)%m
    assert not v and len(forced)==len(steps)
    banned=sum(1<<v for v in forced.values())
    allowed=[1<<forced[i] if i in forced else
             sum(1<<((i-d-1)%m) for d in range(1,(m-1)//3+1)) & ~banned
             for i in range(m)]
    @lru_cache(None)
    def visit(i,left):
        if not left:
            return allowed[i]&1
        choices=allowed[i]&left
        total=0
        while choices:
            bit=choices&-choices
            choices-=bit
            total+=visit(bit.bit_length()-1,left-bit)
        return total
    result=visit(0,(1<<m)-2)
    visit.cache_clear()
    return result

def extra(m):
    total=0
    for p in product(range(1,(m-1)//3+1),repeat=4):
        if sum(p)!=m:continue
        orbit={p[i:]+p[:i] for i in range(4)}
        if min(orbit)==p:
            total+=len(orbit)*count(m,p)
    assert m*total%4==0
    multiplicity = 2 if m == 19 else (m-4)//4  # parity excludes 4+4+4+7 at 19
    return (m*total//4 + multiplicity - 1)//multiplicity

if __name__=='__main__':
    from fractions import Fraction as Q
    from math import comb
    e=[extra(m) for m in (19,21,23)]
    print("extra exclusions",e)
    assert e==[3437613,5675187,1062469050]
    for row in ([0,0,0],e):
        a,b,c=row
        u=93731687137-a
        penalty=(19*490+229+Q(203,3))*u-19*90*48253522340-6077082184864
        d=14433017476546-b
        f=75664726808165
        v=(21*190*u-Q(21,570)*penalty+2*d+f)//2
        p=Q(23,21*46)*max(0,4427*(v-d-f)-336*58977493587545-9597671134235423)
        bins=[2700634377701314-c,15720365417255739,69876639468867166,227409933385181182]
        w=(23*231*v-p+sum((4-i)*x for i,x in enumerate(bins)))//4
        print("weighted",u,v,w,46558949417220240000-w)
        import runpy
        from pathlib import Path
        lib=runpy.run_path(str(Path(__file__).with_name("continuation.py")))
        A=dict(enumerate(lib["bins"](23),3))
        for base in (17,19,21):
            bad=0
            for m in range(base+2,24,2):
                bins=lib["fixed"](A,m)
                bins[0]-=row[(m-19)//2]
                bad=min((m*comb(m-1,2)*bad+sum((t-j)*x for j,x in enumerate(bins[:t])))//t for t in range(1,m+1))
            print("fixed",base-1,46558949417220240000-bad)
````

## Reproduction file `continuation.py`

````python
"""Supplementary verification of exact-distance lower bounds beyond 22 letters."""
from math import factorial,comb
from fractions import Fraction
from collections import defaultdict
from itertools import accumulate, permutations

def bins(limit):
    shift=factorial(limit).bit_length()
    mask=(1<<shift)-1
    row={(1,1,2):1<<shift,(2,2,1):1}
    for size in range(3,limit+1):
        totals=sum(v << (shift*((b<c)+(c>a))) for (a,b,c),v in row.items())
        data=[(totals>>(shift*i))&mask for i in range(size+1)]
        assert sum(data)==factorial(size-1)
        yield data
        if size==limit:break
        groups=defaultdict(lambda:[0]*size)
        for (a,b,c),v in row.items():groups[a,c][b]=v
        nxt=defaultdict(int)
        for (a,c),data in groups.items():
            prefix=[0]+list(accumulate(data))
            total=prefix[-1]
            for r in range(1,size+1):
                oriented=prefix[c]-prefix[r]+(total if c<r else 0)
                nxt[a+(a>=r),c+(c>=r),r]+=total-oriented+(oriented<<shift)
        row=nxt

def fixed(A,m):
    a=A[m].copy()
    for n in range(3,m):
        for j,v in enumerate(A[n]):
            if not v:continue
            for i in range(min(j,n-1)+1):
                a[i]+=(-1)**(m-n)*Fraction(m,n)*v*comb(j,i)*comb(m-j-1,n-i-1)
    a[0]+=sum((-1)**(m-i)*comb(m,i) for i in range(3))
    assert all(v>=0 and int(v)==v for v in a)
    return list(map(int,a))

def brute(m):
    all_counts=[0]*(m+1)
    no_fixed=[0]*(m+1)
    for q in permutations(range(1,m)):
        g=(0,)+q
        j=sum((g[i]-g[i-1])%m<(g[(i+1)%m]-g[i-1])%m for i in range(m))
        all_counts[j]+=1
        if all((g[i]+1)%m!=g[i-1] for i in range(m)):
            no_fixed[j]+=1
    return all_counts,no_fixed


def main(limit):
    A={i:v for i,v in enumerate(bins(limit),3)}
    for i in range(3,10):
        assert brute(i)==(A[i],fixed(A,i))
    assert fixed(A,23)[:4]==[4318564544647898,26463572361787453,121498077193125118,407928021230227349]
    for first in [400853142303026546,2700634377701314]:
        bad=first
        for m in range(25,limit+1,2):
            p=fixed(A,m)
            h=(2*factorial(m-1)//(m+1)-factorial(m-1)//(2**(m//2)))//2
            bad,t=min(((m*comb(m-1,2)*bad+sum((t-j)*v for j,v in enumerate(p[:t])))//t,t) for t in range(1,m+1))
            if bad>=h:break
            print(m-1,t,h-bad,(h-bad)*1000000//factorial(m-1))
        print()
if __name__=="__main__":
    if not __debug__:raise RuntimeError("Enable assertions")
    main(45)
````

## Round Five supplementary results

The [prefix audit](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/td/audit/README.md) identifies shared generation assumptions with #410. For the separate 22-letter question, the [updated orbit correction](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/td/check/README.md) raises the conditional count at distance 12 to 46,171,801,395,014,111,875 under the stated moment, trace and smaller-diameter inputs. This supplies neither a distance-13 witness nor a replacement TD(18) certificate.
