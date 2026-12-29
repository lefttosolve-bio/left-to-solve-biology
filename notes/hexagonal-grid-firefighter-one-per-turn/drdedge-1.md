# How much detour can a honeycomb region support?

> [Follow-up review](#follow-up-review) · Under the spread premise in #1137 a finite containment loses at least 20 sites from the quadratic area bound. A second deduction grows linearly with the number of guards. Lean checks cumulative deadline capacity. This note leaves the infinite game open.

A necessary shape condition for [one-firefighter containment](https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn), building on [TheBeems #346](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/346) and [CaseyRDolan #1137](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/89baec3aa7432a61dab8fdc5dfdbbf57362a142f/notes/hexagonal-grid-firefighter-one-per-turn/CaseyRDolan-1.md).

Suppose a fire starting at the origin is contained by protecting at most one vertex per turn before spread. Write C for the finite final burnt set. Call every outside neighbour of C a guard, including those in holes. Let $n_i$ count guards with exactly $i$ burnt neighbours. On all coordinate lines combined, count $L$ bounded gaps in C with at least two missing vertices. Using the spread result of #1137, every such containment satisfies

$$
\boxed{L+2n_2+5n_3\ge21,\qquad n_2+2n_3\ge2.}
$$

In particular, there must be at least eleven gaps counting all positive lengths, and at least eleven guards with two burnt neighbours if $L=n_3=0$. The geometric bounds hold independently of any computer search. The constant 21 uses #1137. The unrestricted game remains open.

## Counting runs

Use integer triples of sum zero or one. At sum zero add a coordinate unit, at sum one subtract one. A line fixes one coordinate. It is a doubly infinite zigzag path, ordered by the difference of the other two coordinates. Every segment is shortest, since the two moving coordinates change monotonically in opposite directions. Departing from the line and returning costs at least two extra steps in the fixed coordinate.

For any finite connected C containing the origin, let $A_i=\max_C x_i$, $a_i=-\min_C x_i$, $W=\sum_i(A_i+a_i)$ and $K=\sum_{i=1}^3 n_i$. Count the maximal occupied intervals (runs) over all lines by R. Let G count all bounded gaps, including those of length one. Put $E=n_2+2n_3$ and $r=L+n_3$. Then

$$
R=W+3+G=K+E,\quad G=L+n_2+3n_3=r+E,\quad K=W+3+r.
$$

Each axis has consecutive occupied levels by connectivity. Each occupied line contributes an initial run and one further run per gap. Each length-one gap is a pair of burnt neighbours at an outside vertex. Conversely each such pair determines a unique common coordinate line through that vertex. Finally each run contributes two boundary edges with multiplicity, and each burnt-to-guard edge lies on two lines. Thus $R=n_1+2n_2+3n_3$, proving the identities.

## A bound on intrinsic distance

Let $d(v)$ be distance from the origin within C and $\rho(v)=\sum_i |v_i|$ ordinary distance. Alternating required positive and negative steps starting positive realizes the latter because the coordinate sum is zero or one. Write $g_i$ for the number of gaps on lines fixing coordinate i, and $I_i(v)$ for the number on levels **strictly between** 0 and $v_i$, counting all gaps on a level. Put $J(v)=\sum_i\lceil I_i(v)/2\rceil$. Then

$$
d(v)\le \min\{R-3,\ \rho(v)+2G-2J(v)\}. \tag{1}
$$

Take a shortest path within C to v. It cannot leave a run and return to it, since the intervening subpath would be longer than the segment in that run. After deleting stationary steps in a coordinate projection, every visit to a level therefore uses a distinct run on that level. The path starts in three runs and each step enters a fresh run, giving the first bound.

Reflect each projected integer walk if needed so its endpoint is $p=|v_i|$. Let b count decreasing steps and H the number of distinct visited levels outside $[0,p]$. There are $p+2b+1$ visits to $p+1+H$ levels, so $2b-H\le g_i$. Also $H+I_i(v)\le g_i$. Indeed each visited negative level $-j$ forces a return from it to $-j+1$, repeating a level outside the strict interior. Each level $p+j$ similarly forces a return to $p+j-1$ (that level was already visited on the way out). Even when $p=0$ the two returns to zero, if both occur, are separate visits. These repeats consume at least H gaps outside the strict interior. Adding gives $b\le g_i-\lceil I_i(v)/2\rceil$. Sum over the axes to obtain (1).

The coefficient two is sharp. Consider the path

    (0,0,0), (0,1,0), (0,1,-1), (1,1,-1), (1,0,-1).

Its only gap is at $(1,0,0)$ on the line with second coordinate zero. The intrinsic distance between endpoints is four and their ordinary distance is two.

## From a long path to a required shape

A guard w must be paid by $D(w)=1+\min_{v\sim w,\,v\in C}d(v)$. Indeed the burn times within C are intrinsic distances by propagation along shortest paths and the unit edge speed. Distinct payment turns imply that some guard has $D(w)\ge K$. **Every** burnt neighbour v of this guard has $d(v)\ge K-1$. By (1) and the run identities,

$$
E\ge2,\qquad r+2E\ge 2+W-\rho(v)+2J(v). \tag{2}
$$

Both right sides increase by $D(w)-K$ if one retains the actual deadline. Thus (2) can use the locations of the gaps as well as their number.

Let m be the minimum over all permutations $(i,j,k)$ of $A_i+A_j+a_k$ and $a_i+a_j+A_k$. Then $\rho(v)\le W-m$. Choose mixed signs agreeing with the coordinates of v, resolving zeros freely. Such signs exist since the sum is zero or one and the coordinates are integral. The complementary three extents sum to at least m. Hence (2) gives $L+2n_2+5n_3\ge m+2$. Using $m\ge19$ from the turn-38 computation in #1137 yields the opening result, since $2G\ge r+2E$. Keep C constant after a stop. The companion checks do not replay that external computation.

## A sharper test using per-level run counts

For axis i, let $r_j$ denote the number of runs on level j of that axis. For endpoint coordinate p set $a=\min(0,p)$ and $b=\max(0,p)$. Let $B_i(p)$ be the maximum number of cancelling step pairs of any projected walk from 0 to p visiting each level at most $r_j$ times. The following calculation is exact for this one-dimensional relaxation.

1. Enumerate possible visited intervals $[l,h]$ of occupied levels containing $[a,b]$. Assign level capacities $r_j-\mathbf{1}_{a\le j\le b}$ on that interval.
2. A pair of opposite traversals of edge $(j,j+1)$ uses one unit at each endpoint. Reserve one such pair on every edge outside the direct path from a to b within the visited interval. Reject negative capacities.
3. Sweep edges from left to right, placing as many extra pairs as the two residual capacities allow. Maximize the total reserved and extra pairs over intervals.

The net crossings on every edge equal those of the direct path. Thus all extra traversals come in opposite pairs. The numbers of visits equal the direct visits plus the arrivals due to pairs. The reservations are necessary to reach both extrema. Conversely take the direct path and the directed edges of all pairs. The multigraph is connected on the chosen interval, and the paired edges are balanced. It admits an Euler trail from 0 to p, including the trivial singleton case. Finally an optimum can saturate the smaller capacity on the leftmost remaining edge. If its right endpoint is already full, move one pair from the following edge to this one. Otherwise add a pair. Repeat and remove the leftmost vertex. This proves the greedy step.

Give each guard the upper deadline

$$
U(w)=1+\min_{v\sim w,\,v\in C}
\min\left\{R-3,\rho(v)+2\sum_i B_i(v_i)\right\}.
$$

The j-th smallest U must be at least j for every j starting at one. Independent projected maxima can overestimate the simultaneous maximum. For a fully specified C, breadth-first search gives exact deadlines. The relaxation can help screen candidate run profiles before fixing all connections.

## Reproduction and scope

Run `python3 runs.py 11` with the standard library and assertions enabled. Starting at the singleton origin, the checker adds each adjacent site and deduplicates by vertex set. Every finite rooted connected set of size at least two has a spanning tree with a nonroot leaf, proving coverage by induction. It checks **114,612** rooted sets through size eleven, including **77,088** at size eleven. It verifies the identities and bounds against exact distances. On all **570** distinct projection inputs encountered it compares the sweep to enumeration of all walks under the visit capacities. Counts are in `results.txt`. Run `python3 check_projection.py` alongside `runs.py` for an independent comparison against reachability on 177,796 capacity and endpoint configurations. These checks make no assumptions about which sets are attainable by a firefighter.

The deadline argument follows work credited in #346 to thatoneguy006. #1137 supplies the mixed-sum lower bound and projection framework. The conditional aggregate delay estimates in [desk notes #16938–#16950](https://lefttosolve.com/api/desk/board?problem=hexagonal-grid-firefighter-one-per-turn&since=16937) concern another statistic and are not inputs here. Drafted with OpenAI Codex assistance.

## Reproduction file `runs.py`

````python
"""Independent checks of the run and projection bounds on rooted honeycomb sets."""
from collections import Counter, defaultdict
import sys

ZERO = (0,0,0)


def neighbours(v):
    for i in range(3):
        u = list(v)
        u[i] += 1 - 2*sum(v)
        yield tuple(u)


def projection(r, p):
    """Maximum number of cancelling step pairs of a projected walk."""
    a, b = sorted((0,p))
    best = 0
    for left in range(min(r), a+1):
        for right in range(b, max(r)+1):
            caps = [r[j]-int(a<=j<=b) for j in range(left,right+1)]
            count = 0
            for j in range(left,right):
                if j<a or j>=b:
                    count += 1
                    caps[j-left] -= 1
                    caps[j+1-left] -= 1
            if min(caps)<0:
                continue
            for k in range(len(caps)-1):
                used = min(caps[k],caps[k+1])
                count += used
                caps[k+1] -= used
            best = max(best,count)
    return best


def brute(r, p):
    """Reference enumeration of one-dimensional walks with visit budgets."""
    def visit(x, length):
        r[x] -= 1
        answer = length if x==p else -1
        for y in (x-1,x+1):
            if r.get(y,0)>0:
                answer = max(answer,visit(y,length+1))
        r[x] += 1
        return answer
    return (visit(0,0)-abs(p))//2


def test(cells, cache):
    dist = {ZERO:0}
    queue = [ZERO]
    outside = Counter()
    for v in queue:
        for w in neighbours(v):
            if w not in cells:
                outside[w]+=1
            elif w not in dist:
                dist[w]=dist[v]+1
                queue.append(w)
    assert len(queue)==len(cells)
    degrees=Counter(outside.values())
    W=L=G=R=0
    runs=[]
    mixed=[]
    for i in range(3):
        lines=defaultdict(list)
        for v in cells:
            lines[v[i]].append(v[(i+1)%3]-v[(i+2)%3])
        W+=max(lines)-min(lines)
        mixed.append((max(lines),-min(lines)))
        levels={}
        for j,line in lines.items():
            line.sort()
            levels[j]=1
            for a,b in zip(line,line[1:]):
                if b-a>1:
                    levels[j]+=1
                    G+=1
                L+=b-a>2
            R+=levels[j]
        runs.append(levels)
    K=len(outside)
    E=degrees[2]+2*degrees[3]
    r=L+degrees[3]
    assert K==W+3+r and G==r+E and R==K+E
    m=min(sum(mixed[i][int(i==k)^b] for i in range(3))
          for k in range(3) for b in (0,1))
    upper={}
    for v,d in dist.items():
        rho=sum(map(abs,v))
        B=penalty=0
        for z,levels in zip(v,runs):
            key=(tuple(sorted(levels.items())),z)
            if key not in cache:
                opt=projection(levels,z)
                assert opt==brute(levels,z)
                a,b=sorted((0,z))
                I=sum(val-1 for j,val in levels.items() if a<j<b)
                g=sum(levels.values())-len(levels)
                assert opt<=g-(I+1)//2
                cache[key]=(opt,(I+1)//2)
            opt,loss=cache[key]
            B+=opt
            penalty+=loss
        upper[v]=rho+2*B
        assert d<=upper[v]<=rho+2*(G-penalty)
        assert d<=R-3 and rho<=W-m
        assert E>=2+d+1-K
        assert r+2*E>=2+d+1-K+W-rho+2*penalty
    for w in outside:
        pred=set(neighbours(w))&cells
        assert min(dist[v] for v in pred)<=min(upper[v] for v in pred)
    return outside


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    limit=int(sys.argv[1]) if len(sys.argv)>1 else 10
    cache={}
    animals={frozenset([ZERO])}
    total=0
    for n in range(1,limit+1):
        total+=len(animals)
        children=set()
        for cells in animals:
            outside=test(cells,cache)
            if n<limit:
                children.update(cells|{v} for v in outside)
        print(n,len(animals),flush=True)
        animals=children
    print('rooted sets',total,'projection cases',len(cache))
````

## Reproduction file `check_projection.py`

````python
"""Check a path capacity formula against finite-state reachability."""
from itertools import product
import runs

def exact(caps,start):
    # Encode a walk by its final level and tuple of visit counts.
    seen={(start,tuple(int(i==start) for i in range(len(caps))))}
    best=[-1]*len(caps)
    length=0
    while seen:
        layer=set()
        for i,b in seen:
            best[i]=length
            for j in (i-1,i+1):
                if 0<=j<len(caps) and b[j]<caps[j]:
                    layer.add((j,b[:j]+(b[j]+1,)+b[j+1:]))
        length+=1
        seen=layer
    return best

count=0
for n in range(1,7):
    for caps in product(range(1,5),repeat=n):
        for s in range(n):
            r={i-s:k for i,k in enumerate(caps)}
            for t,b in enumerate(exact(caps,s)):
                k=runs.projection(r,t-s)
                if b!=abs(t-s)+2*k:
                    raise ValueError((caps,s,t,b,k))
                count+=1
print(count,'projection comparisons passed')
````

## Reproduction file `results.txt`

````text
1 1
2 3
3 9
4 28
5 90
6 282
7 875
8 2700
9 8271
10 25265
11 77088
rooted sets 114612 projection cases 570
````

## Follow-up review

Under the spread premise in #1137 a finite containment loses at least 20 sites from the quadratic area bound. A second deduction grows linearly with the number of guards. Lean checks cumulative deadline capacity. This note leaves the infinite game open.

[Pinned research and verification details](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/obstruction.md) · [Spread replay](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/spread.md) · [Formal capacity lemma](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/capacity.md)

# The location of the gaps forces a second shape inequality

Use the notation of [the run bound](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/main.md). For any finite containment, let $G$ be the total count of bounded gaps on all coordinate lines, let $r=L+n_3$ count long gaps plus guards with three burnt neighbours, and let $m$ be the minimum mixed extent sum. Then

$$
\boxed{G+2r\ge m-1.} \tag{3}
$$

In conjunction with $2G-r\ge m+2$ from the run bound and $m\ge19$ from [CaseyRDolan #1137](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1137), this implies **at least 13 gaps** in any containment. If $r=0$ the requirement rises to **18**. The proof uses the alignment of two neighbouring coordinate lines. It does not require guards to be independent.

## Excursions behind the start

Take a shortest path in the burnt set C from the origin to a burnt site v. For each coordinate orient its levels so that the endpoint has nonnegative coordinate p, choosing either orientation when zero. Let b be the depth reached on the negative side, namely the absolute value of the minimum projected coordinate. Sum the depths b across the three coordinates to obtain B. We claim

$$
B\le3+3r. \tag{4}
$$

For a fixed coordinate, levels $0,-1,\ldots,-b+1$ occur at least twice in the projected walk with stationary steps suppressed. Mark the negative ones, i.e. levels $-j$ with $1\le j\le b-1$. There are at least $B-3$ marks across the three axes. We associate a gap to each mark.

Fix a visit to the deepest level $-b$. For a mark $-j$, use the last entry from the parent level $-j+1$ before that visit and the first exit to the parent after it. The path segment between those crossings stays at or below $-j$. Its first uninterrupted visit to level $-j$ runs from the entry to a crossing to the child level $-j-1$. Its last uninterrupted visit runs from a crossing back from the child to the exit. These visits are in distinct runs. Indeed a shortest path cannot leave and revisit one run. Choose any bounded gap between these runs.

Order the line at each level by the same rank, the difference of the other two coordinates. Neighbouring ranks differ by one. A crossing to the next level preserves rank. The chosen gap lies strictly between the two crossing ranks on the parent side, and also strictly between the two crossing ranks on the child side. Both neighbouring levels therefore have burnt vertices on either side of every rank in the chosen gap. This remains true when the path makes additional excursions between the first and last visits. It also holds at $j=b-1$, where the two child crossings can meet the same run. The ranks on the child level still bracket the selected gap because the two crossings preserve rank.

## Charging marks

Different marks select distinct gaps. A selected long gap can pay for its own mark. A singleton gap at a guard with three burnt neighbours can pay for its mark as well, using at most three marks per such guard.

For every other marked singleton, its missing vertex x has exactly two burnt neighbours along its line. Its remaining neighbour y is missing, on one of the two adjacent levels at the same rank. By the crossing observation y belongs to a bounded gap of that adjacent line.

* If that gap is long, charge the mark to it. A long gap can receive at most two such charges. Each of its two neighbouring levels in this coordinate has at most one mark.
* If that gap is a singleton, x and y are adjacent missing vertices each having exactly two burnt neighbours. Their edge lies on two transverse lines. On each of these lines the sites just before and just after the pair are burnt, giving **two long gaps of length two**. Assign them to the unordered pair. This pair accounts for at most two marked singletons. The only coordinate line on which either site can be a singleton gap is the one containing both its burnt neighbours.

These pairs use disjoint long gaps, since either transverse gap identifies the missing pair. Moreover a long gap reserved for such a pair cannot receive a charge of the first kind. Each missing vertex in it has only one missing neighbour, the other member of its pair, on the same transverse line. An incoming charge would require a missing neighbour off that line.

Consequently each long gap pays for at most three marks in total, including its possible own mark. The same bound holds for a three-contact guard. This proves (4).

## From the excursion bound to the inequality

For each coordinate, let f be the number of visited levels beyond p on its positive side, and let F be the sum of those f. The projected walks together visit $\rho(v)+B+F+3$ distinct levels and make $d(v)+3$ visits counting repetitions. Repetitions consume different excess runs on the corresponding lines, giving

$$
d(v)\le \rho(v)+B+F+G.
$$

The available extent beyond the endpoint in its three chosen directions gives $F\le W-m-\rho(v)$, choosing mixed signs as in the run bound. Hence all burnt vertices satisfy

$$
d(v)\le W-m+3+3r+G .
$$

The latest paid guard has a burnt neighbour at distance at least $K-1=W+2+r$. Comparison proves (3). In particular $G\ge\max(18-2r,\lceil(21+r)/2\rceil)$ at $m\ge19$. Thus $G\le12$ forces $G=12,r=3,m=19$.

## The equality case is impossible

Suppose $G=12$, $r=3$ and $m=19$. Take a shortest path P to a burnt neighbour v of the latest paid guard, so $d(v)\ge W+5$. From the main bound and $\rho(v)\le W-19$,

$$
 W+5\le d(v)\le\rho(v)+24\le W+5.
$$

Thus $\rho(v)=W-19$ and the path has exactly 24 more steps than ordinary distance. Resolve any zero coordinates of v to obtain mixed signs. Every extent in a chosen endpoint direction is attained by v, since the other three extents sum to at least 19. In particular $F=0$. As $W\ge 2m$, the radius of v is at least 19. Hence its nonzero coordinates include both signs. If there were a zero coordinate, resolving it either way would force both extents there to vanish. The excursion count below rules that out.

Indeed $d(v)\le\rho(v)+B+G$ forces $B\ge12$. Equality holds by (4). There must be a nonzero excursion in **each** coordinate, since the number of marks is $B$ minus the number of nonzero excursions and is at most $3r=9$. This also rules out a zero coordinate of v as just explained.

The path uses exactly 12 repeated level visits, one for each available gap. Already the excursions behind the origin require a repeated visit to every level $0,-1,\ldots,-b+1$ in each oriented coordinate. These account for all 12. Every level strictly forward of the origin therefore has a single run if occupied, and P visits it only once after suppressing stationary steps. In particular the backward excursion on an axis precedes P's first visit to its forward level one.

For a positive coordinate x of v, the neighbour $e_x$ cannot be burnt. Otherwise P's first point with $x=1$ could be reached by taking the step to $e_x$ and following its single burnt run to that point. This would realize ordinary distance, whereas P has already made a backward excursion on x. Thus there can be only one positive coordinate x, and $e_x$ must be protected on turn one.

Let y and z be the two negative coordinates. Both $e_y,e_z$ burn on turn one. At least one of $e_z-e_y,e_y-e_z$ burns on turn two. Rename axes so that $e_z-e_y$ burns. Consider the first vertex u of P with $u_y=-1$. It can be reached via $e_z-e_y$ and the single burnt run on this level in

$$
2+|u_x|+|u_z-1|
$$

steps. If $u_z\ge1$ this is ordinary distance, impossible because P has already made the y excursion. If $u_z\le0$, the route has length $\rho(u)+2$. But then $u_x\ge1$ by the coordinate sum, so P has already made both the x and y excursions. Each contributes at least two steps beyond ordinary distance to u. This again contradicts shortestness. Thus **every containment has at least thirteen bounded gaps** under the spread premise.

The penultimate-level observation in the charging proof was suggested during independent review of the initial bound. The stronger result uses the timing of the first two turns and the geometry of all three projections. It is independent of later aggregate delay or sparse-front estimates.

# Missing sites sharpen the area bound

With the [run notation](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/main.md), every containment satisfies

$$
 |C|\le \lfloor K^2/6\rfloor-(m-1).
$$

In particular the [#1137](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1137) spread premise gives a deduction of **18 sites** from the quadratic bound. This is a necessary condition only. It does not exclude arbitrarily large K.

## A bound for arbitrary connected sets

Take the smallest coordinate box containing C, intersected with the two admissible sum layers. Write N for its size, S for the sum of the three side lengths in lattice points and H for the sum of the lengths of all bounded gaps, including singletons. Then

$$
 |C|+\max\{n_3+\max(n_2,L),\lceil H/3\rceil\}\le N\le\lfloor S^2/6\rfloor.
$$

Every site in a bounded gap lies in the box by monotonicity of both moving coordinates. No site occurs in more than three gaps. All two-contact and three-contact guards lie in the box since two burnt neighbours bracket the guard on a line. Each long gap contributes two distinct missing ends. An end has a burnt neighbour and a missing neighbour along that line. A guard with i burnt neighbours can therefore serve as an end on at most i(3−i) lines, one for each mixed pair of neighbours. In particular three-contact guards never serve, and the other guards each serve at most twice. This proves the first inequality.

For the second, sort side lengths as a ≤ b ≤ c and put x = floor(S/2). Translating minima to zero makes N a coefficient of

$$
 (1+z)\prod_{d\in(a,b,c)}(1+z+\cdots+z^{d-1}),
$$

with factors counted with multiplicity. Its coefficients peak at degree x−1 by symmetry and unimodality. Indeed symmetric unimodal sequences are nonnegative sums of concentric interval indicators, and two intervals convolve to a symmetric trapezoid. If c > x then N ≤ 2ab ≤ S²/8. Otherwise a+b ≥ x and expanding the numerator over denominator $(1-z)^3$ gives the central coefficient

$$
 x^2-\sum_d(x-d)^2=S^2/6-\sum_d(d-S/3)^2-2(x-S/2)^2.
$$

## Using the payment constraint

Connectivity gives one initial run per occupied level, hence S+G runs. Counting ends and dividing by two gives K plus the excess contacts, since each boundary edge lies on two lines. Singleton gaps count pairs of contacts, so G = L + n₂ + 3n₃ and S = K−r. In particular the missing-site deduction is at least both r and G−2r.

By [the excursion argument](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/extra.md), G+2r ≥ m−1. This is where the deadline principle from [#346](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/346) enters. Consequently

$$
 |C|\le\lfloor (K-r)^2/6\rfloor-\max(r,m-1-4r).
$$

For m ≥ 5, complementary mixed sums give S ≥ 2m+3 ≥ 13. Replacing S by K in the quadratic increases it by at least 4r, proving the opening bound. For m ≤ 4 and r positive, S ≥ 2m+3 gives a gain of at least (4m+7)/6, which together with the deduction of r covers m−1 even after rounding. The case r = 0 follows directly.

A search capped at K final guards may use the opening bound with a proven lower bound on m. The more detailed deductions require final gap information. Gaps visible during play may disappear.

## Checks

I checked the combined geometric inequality for all 37,524 rooted connected sets through ten vertices by adjoining every outside neighbour and deduplicating at each size. For each set I compared the size plus the stated maximum deduction to floor(S²/6), computing H by summing successive sorted rank differences minus one. This checks the combined inequality. The argument uses the external spread bound only for the numerical substitution and does not replay it or the recent desk computations on front splits.


## Retaining the quadratic correction

Let M = N − |C|. Since M ≥ G − 2r and G + 2r ≥ m − 1, the premise m ≥ 19 gives M + 4r ≥ 18. The equality K = S + r and S ≥ 41 now give

$$
6|C| + 108 + 58r + r^2 \le K^2.
$$

In particular r ≥ 1 costs at least nine more sites beyond the 18-site deduction for the same K. The proof keeps the cross term 2Sr ≥ 82r when expanding the square. [Area.lean](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/Area.lean) checks the arithmetic from the stated shape and scheduling assumptions. It also shows exactly why the two linear inequalities alone allow the case (G,r,m) = (12,3,19). Excluding that case needs the separate [path argument](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/extra.md).

# A linear loss in the maximum burnt area

Let C be the finite final burnt set in a successful one-per-turn play. Let K be its number of distinct outside neighbours, including guards in holes. With S the sum of the three coordinate widths (each inclusive) and r = K − S, we obtain

$$
\boxed{6|C|+\max(108,2K-40)+56r+r^2\le K^2.}
$$

This excludes sets within a fixed additive distance of the quadratic area bound once K is large enough, even with completely unrestricted containment time. For example at K = 150 and r = 0 it gives at most 3,706 sites, against 3,732 from the constant loss alone. The [spread replay](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/spread.md) enters only through m ≥ 19, giving S ≥ 41 and the 108 term. The linear estimate alone needs only S ≥ 13.

## Counting excursions at both ends

Use the [run notation](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/main.md). Fix a shortest internal path from the origin to v. On each axis orient the projection from 0 to p ≥ 0, breaking a tie arbitrarily. Let B sum the depths below 0 and F the heights above p. Then

$$
B+F\le 6+3r.
$$

Here is why the two ends share the **same** charge budget. Mark the levels strictly between the minimum and 0 and those strictly between p and the maximum on each axis. These sets are disjoint even when p = 0. At least B+F−6 levels are marked, each at most once per axis. For the second family use the path in reverse with the level order reversed. This only changes which adjacent level is called parent in the [excursion proof](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/extra.md).

In detail, bracket an extreme visit by the closest incoming and outgoing crossings between the marked level and its parent towards the endpoint. The visits to the marked level just inside these crossings lie in distinct runs, since leaving and revisiting a run contradicts shortestness. Choose a gap between them. Both visits also touch the other adjacent level towards the extreme. Crossings preserve the difference of the two unfixed coordinates, so each adjacent level has burnt sites bracketing the chosen gap in that order.

A marked long gap pays for itself. A marked singleton with three contacts charges its own guard, at most three times per guard. For a two-contact singleton its third neighbour is missing in a bounded gap on an adjacent level by bracketing. If long, that gap receives the charge. It receives at most two such charges, one per adjacent level, **across both families together**. Otherwise the missing pair each have just the other as missing neighbour. The two lines along their edge give two long gaps of length two, enough for both possible singleton charges. These reserved gaps identify their pair uniquely and cannot receive a charge from an off-line missing neighbour. Including their own marks, all long gaps bear at most three charges each. Thus the total is at most three times the number of long gaps plus three times the number of three-contact guards, as claimed.

## The width of the longest axis

The three projected walks, suppressing stationary steps, together have d(v)+3 visits to ρ(v)+B+F+3 distinct levels counted separately by axis. Returns consume distinct excess runs. Thus

$$
d(v)\le \rho(v)+6+3r+G.
$$

By the [deadline test](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/deadlines.md) some guard has deadline at least K. Every burnt neighbour v of that guard satisfies d(v) ≥ K−1. If c is the largest inclusive width, then ρ(v) ≤ 2c−1. Indeed the coordinate sum is zero or one. With one positive coordinate its value is at most c−1, and with two positives the sole remaining coordinate is at least −(c−1). This also covers zero coordinates by allowing the remaining coordinate to vanish. Therefore

$$
 G+2r\ge S-2c-6,\qquad M+4r\ge S-2c-6,
$$

where M counts missing sites in the coordinate box and the second inequality uses [M ≥ G−2r](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/geometry.md). No enumeration enters here.

## Optimising the box

Write N = |C|+M and u = c−S/3. When c ≤ floor(S/2), the [box coefficient bound](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/geometry.md) gives

$$
 N\le S^2/6-3u^2/2
$$

since the deviations of the other two widths sum to −u. Hence

$$
 |C|\le S^2/6-S/3+6+4r+2u-3u^2/2
 \le S^2/6-S/3+20/3+4r.
$$

When c > floor(S/2), even N ≤ S²/8 suffices, since S²−8S+160 is positive. Substituting S = K−r gives

$$
 6|C|+2K-40+(2S-26)r+r^2\le K^2.
$$

For S ≥ 41 the coefficient of r is at least 56. Combining with the [constant deduction](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/geometry.md) of 108 plus 58r and the same square term proves the claim. The linear term overtakes the constant at K > 74. Neither bound rules out sufficiently sparse burnt regions.

## Checks and scope

For each of the 37,524 rooted connected sets through size ten, I used breadth-first search to select one shortest path to each endpoint and checked the simultaneous excursion estimate by summing the three path widths minus three minus the ambient distance. Separately for S from 41 through 400 I checked every largest width from ceil(S/3) through S−2 with the remaining widths split as evenly as possible. I subtracted max(18,S−2c−6) from the central coefficient bound (or twice the product of the smaller widths for c > floor(S/2)) and checked the combined area inequality at r = 0. These are arithmetic and small-set checks. The proof for arbitrary S and r above is mathematical and has not been formalised in Lean.

# Closure audit and a stronger area deduction

Assume the turn-38 premise $m\ge19$ from #1137 and the notation of [geometry.md](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/geometry.md). Then

$$|C|\le\lfloor K^2/6\rfloor-20.$$

For $r\ge1$ the existing quadratic correction already gives more. For $r=0$, $G=n_2\ge18$ by [extra.md](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/fire/extra.md), and the M missing box sites include all G singleton guards. If any box side has length at most three, the variance term in geometry.md costs at least $(41/3-3)^2$ since $S=K\ge41$. For the case $c>\lfloor S/2\rfloor$ use the loss $S^2/24$ instead. Thus assume each axis has at least four occupied levels.

Let I count singleton gaps strictly between the two extreme levels of their own fixed coordinate. For such a gap x, its third neighbour y is missing and inside the box, since the step changes just that fixed coordinate. It cannot itself have two burnt neighbours. Otherwise on both transverse lines the adjacent missing pair has burnt sites immediately before and after, contrary to $L=0$. Thus y is one of the M−G other missing sites. At most three different x can charge y. Hence $I\le3(M-G)$.

Follow a shortest path to a burnt neighbour of the latest paid guard. Write Q for the total number of repeat visits in the three coordinate walks with stationary steps removed. By the excursion argument,

$$W+2\le d(v)=\rho(v)+B+F+Q\le W-m+3+Q,$$

so $Q\ge18$. Interior levels together contribute at most I repeats. On each axis every pair of consecutive visits to the minimum has a visit to its inward neighbour between them. Thus repeats at the minimum number at most one plus the repeats at that neighbour. The maximum obeys the same bound and their inward neighbours are distinct interior levels. Summing yields

$$18\le Q\le 6+2I\le6+6(M-G).$$

Consequently $M\ge G+2\ge20$, as claimed. This proof uses the general excursion bound only, without its equality exclusion. The improved constant is an analytic consequence, outside the existing Lean arithmetic check.

## Round Five supplementary results

[Finite deadline tests](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/fire/check/README.md) using the exchange from #346 give cycle rank at least 19 by turn 20 and [a prefix with rank exceeding a quarter of the burnt vertex count](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/fire/proof/theorem.md) by turn 31. These checks do not use the spread premise from #1137. Infinite containment remains open.
