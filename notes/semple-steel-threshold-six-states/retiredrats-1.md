# Reassigning cuts at the ends of binary trees

This note concerns the indexed loss variant of the Semple–Steel question. I obtain a uniform additive bound of **three** at all positive even orders above the capacity boundary. The previous bound in [PR 1247](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1247) for that range was five. There are also new exact cases. In particular **seven observations always suffice and are necessary when $m=3q+1$, $q\ge2$, and any one observation may be lost**.

## Statement

Let $T$ be an unrooted binary tree on $n$ distinctly labelled leaves. A character is a partition of these labels into at most $r$ nonempty states. It is convex if the minimal subtrees connecting the labels of the different states are pairwise vertex-disjoint. An indexed list has order $t$ if it is convex on $T$ and every different phylogenetic tree on those labels violates convexity in at least $t$ positions. Rival internal degrees may exceed three. Repeated positions are allowed and count separately. This is equivalent to unique recovery after any fewer than $t$ deletions.

Let $K$ be the minimum length for the given tree. Put $m=n-3$, $q=r-1\ge1$ and $L=\lceil tm/q\rceil$. The bound improves to $L+2$ whenever $m$ is divisible by three. The main result is

$$
 L\le K\le L+3\qquad(m\ge3q+1,\ t=2h,\ h\ge1).
$$

One exact range, with $a=m-3q>0$, is
$$
ta\le \min\{q,q+1-\lfloor(m-1)/4\rfloor\}\quad\Longrightarrow\quad K=3t+1=L.
$$
Another sufficient condition is $ta\le\lfloor q/3\rfloor$. The proof also gives exact cases for very large $t$ by using remainders in place of whole excesses. I make no new claim for the original order-one threshold, which already has a proposed [formalization in PR 525](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/525).

The indexed variant and cyclic splitting come from [Darby Bailey, Desk 13164](https://github.com/darbybailey/left-to-solve-biology/blob/dbb9dca102a05debbe8174f6d84f97eff47e7ced/notes/semple-steel-threshold-six-states/darbybailey-1.md), which gives equality for $m\ge4q$ and sharper results for small $q$. My argument uses the local reduction from [magnusbjorklof, PR 1208](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1208), complementary layers from [sturdy4days, Desk 15391](https://github.com/sturdy4days/left-to-solve-biology/blob/b17616d4495086aa6a29d7b38b9e584c803dfced/notes/semple-steel-threshold-six-states/sturdy4days-1.md) and the balanced load profiles from [drdedge, PR 1247](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1247). See also [mv2sa, Desk 15668](https://github.com/mv2sa/left-to-solve-biology/blob/99d6933ed8903d490df588fae0b77a859baed914/notes/semple-steel-threshold-six-states/mv2sa-1.md) for the boundary with bounded cores. I include the arguments needed here. The local split proof below works even when the six labels cannot be separated into two layers.

## Local recovery

Let $H$ be the tree induced on the internal vertices of $T$. It has $m$ edges and maximum degree at most three. A fork is a vertex of degree three in $H$. A core is a connected component of the induced forest on the forks. Keep a core $D$, including each outgoing edge, but replace the external endpoints by formal terminal leaves. This is a binary terminal tree $S(D)$. The outside endpoints are distinct since $H$ is a tree, and each is adjacent in $T$ to an original labelled leaf.

A matching of edges of $H$ gives a character by cutting those edges in $T$. Every internal vertex retains degree at least two and every component is spanned by its leaves. Thus at most $q$ cuts give at most $r$ states. Restriction to the edges of $S(D)$ gives a partition of the terminals, including any resulting singletons.

The lower bound $K\ge L$ applies to arbitrary characters. An internal edge needs at least $t$ positions with its endpoints in two different state hulls, or contracting it gives a rival with fewer than $t$ violations. One character can do this for at most $q$ edges. To see this, grow its disjoint state hulls to a connected partition of the tree and contract each part. There are at most $r-1$ edges left between parts.

We use the sufficient direction of the local criterion. After the deletions suppose all edges are still covered by matching cuts, and on every core the surviving restrictions determine $S(D)$. Then the whole tree is determined. It suffices to consider binary rivals since convexity survives resolution of a multifurcation, which has several resolutions.

Indeed choose one actual labelled leaf adjacent to the outside endpoint of each outgoing edge of a core. On these leaves the rival must display the same terminal tree. Its image of each core vertex belongs, for every surviving position, to the hull of the vertex's original state. There are at least two uncut directions in the terminal tree and each leads along uncut edges to a representative leaf. For a nonfork use the neighbour of an incident labelled leaf in the rival. This vertex too lies in every required hull because no whole-tree state is a singleton. The images are distinct since any path between different vertices contains a covered edge. They therefore exhaust the $n-2$ internal vertices of the rival. For adjacent original vertices the path between their images lies in every state hull from a position that does not cut their joining edge. A third image on that path is impossible. Cover the first edge towards that third vertex off the original joining edge. Its position does not cut the joining edge, by matching, and separates the third vertex. Leaf attachment is forced by the same separation. This proves the criterion.

## A local order-two lemma without a layer assumption

Give every edge of a terminal tree a two-element subset of six labels. At each internal vertex the three subsets partition the six labels. Suppose **the two partitions at the ends of any internal edge differ**. I claim that after any one of the six labels is erased, the other five characters determine the terminal tree. A character cuts all edges carrying its label.

For a fixed label, the uncut edges form disjoint paths pairing terminals, with singletons at cut terminal edges. On a split displayed by a compatible binary rival at most one pair per retained label straddles the split. Two such paths of one label in the rival would intersect. Mark the two sides of the split on the terminals by bits. Call a straddling pair a crossing. On an original edge there are four or three retained crossings, according as one or two of its cut labels survive.

Here is a useful restriction on an edge seen only in the rival. It has **at least four retained crossings**. To prove this, first find an original edge with both bits on each side. Otherwise the hulls of the two bit classes share no edge, so by trivalence they share no vertex. An edge between them gives the original split, a contradiction.

Look at the two branches on opposite sides of such an edge, using that edge as the entering stem of each. Each branch is mixed. For each label outside the stem mask the stem carries one open path to a terminal in the branch. At a fork, labels in the entering mask complete pairs between the two children. Other open paths are inherited from one child.

A mixed branch contains at least one completed retained crossing. Choose a deepest fork with mixed descendants, so its two children are monochromatic and opposite. At least one of the two labels on its entering edge survives and completes a crossing there. If the branch contains exactly one completed retained crossing, this fork must be its first fork. Indeed otherwise its sibling branch at the next fork up is monochromatic, or contributes another crossing. The entering mask at the deepest fork contains the erased label. The four open paths going upwards carry two zeros and two ones according to the two child masks. The next fork's entering mask picks one from each child mask, since the two partitions differ and share the joining mask. Both picked labels survive. Comparing their different bits with the monochromatic sibling gives another crossing, impossible.

Suppose there are at most three retained crossings in total. Some side then has just one completed crossing. Its stem mask contains the erased label, and its two children are opposite and monochromatic. The opposite side cannot have just one completed crossing too, because both would use the same retained stem label. It must have two, leaving no crossing on any open path through the common stem. Hence the four open bits agree across that stem. By the different partitions, the two open bits leading into each opposite child are different. Thus each such child is mixed. Neither child mask contains the erased label, so by the preceding observation each child contributes at least two completed crossings. This contradiction proves the restriction.

For each split in the rival, record the set of retained labels crossing it. At a rival fork the three sets have zero symmetric difference. Each terminal pair path traverses zero or two incident edges. If two incident edges were new, their sets would each have size at least four among five labels, so the third set would have size at most two. This is impossible even for an old edge. Hence new edges are isolated. Around a new edge the four hanging branches have original splits. Contract them to terminals in both trees. The two resulting quartets must differ. A retained label on the original central edge pairs the two branches on each side, and in the rival the two paths would meet. This final contradiction proves the lemma.

## Balanced pairs

We need the following profiles from PR 1247. Write $m=3s+d$ with $d=0,1,2$. There are two proper three-edge-colourings of $H$. Give their colours disjoint label sets and use the pair of labels on each edge as its mask. We can require the adjacent-fork condition of the preceding lemma while attaining these loads up to independent permutations of the colours.

| $d$ | First layer | Second layer |
|---|---|---|
| 0 | $(s,s,s)$ | $(s,s,s)$ or $(s-1,s,s+1)$ |
| 1 | $(s,s,s+1)$ | $(s,s,s+1)$ |
| 2 | $(s,s+1,s+1)$ | $(s,s+1,s+1)$ |

For completeness the following short finite induction verifies existence. Root $H$ at a leaf. A nonempty branch consists of a stem edge with two child branches below it, either of which may be empty. Number the three colours of each layer modulo three. Normalize the stem to zero in both layers and assign child stems the same indices $1,2$ in both layers, allowing either order. At a child with index $j$, rename its own indices $i$ by $j+i$ in the first layer and $j-i$ in the second. At neighbouring forks the correspondence of the two sets of labels differs by a reversal. Hence the two partitions differ.

For each layer subtract its smallest load from all three entries. The constant that was subtracted is immaterial for future sums and the exact loads can be recovered from the number of edges. A row records a residue of the branch size modulo three and a set of attainable normalized pairs of triples. The empty branch has row zero. For each unordered pair of child rows form the normalized sums with the new stem and both possible assignments of children. Discarding some outcomes cannot invalidate attainment. If the outcome contains a previously recorded row of the same residue, use that row. Otherwise keep the new row. The computation checks the required balanced profile at every transition. It closes with eight rows and 36 unordered transitions, so induction applies to arbitrarily large branches. When the balanced component of the zero-residue case is the second layer, exchange layers.

## Reassigning peripheral cuts

Call an edge of $H$ peripheral when at least one endpoint is a nonfork. Such an edge is either absent from a terminal tree or pendant there. Removing a pendant cut from a matching on that terminal tree merges a singleton with another state. Convexity for the merged partition implies convexity for the earlier one, since a terminal does not lie on a path between other terminals.

Here is a form also allowing the splitting of a position into several positions. Let $M_i$ for $1\le i\le6$ be the matchings from the balanced pair. Start with multiplicity $h$ on every member of each $M_i$. For each $i$ make some dedicated positions, all subsets of $M_i$. Each nonperipheral member of $M_i$ must occur in $h$ of them. Peripheral members can be assigned lower multiplicities, provided that all missing occurrences are placed into additional shared positions, each itself a matching. The size limit on each position is $q$.

This gives order $2h$. Every edge is covered $2h$ times, so it is covered following any $2h-1$ losses. On any core a different terminal tree violates at least two of the six original positions by the local lemma. For each such violation, two original states have intersecting hulls in the rival. Neither is a singleton. Select a cut separating them on the terminal tree. This is necessarily a core-internal edge, since a pendant edge cannot separate two nonsingleton states. Each of the $h$ dedicated positions containing that cut still separates the two states and only enlarges their hulls. The rival thus violates at least $2h$ dedicated positions. The local criterion gives the desired global result. Notice that the shared positions are needed here for coverage only.

Let $s_i=|M_i|$. The table gives $s_i\ge q$ in our range $m\ge3q+1$. Put
$$
b_i=\lfloor hs_i/q\rfloor,\qquad r_i=hs_i-b_i q.
$$
We have $b_i\ge h$. If a residual $r_i$ is reassigned, remove one copy of each of $r_i$ different peripheral members of $M_i$. The remaining $b_i q$ occurrences fit in $b_i$ dedicated positions. List occurrences of each edge consecutively and distribute the entire list cyclically over these positions. No edge repeats in a position since its multiplicity is at most $h$. An unreassigned positive residual uses $b_i+1$ dedicated positions for the full multiset, by the same procedure. A zero residual uses exactly $b_i$.

**Forest selection.** Any $k$ matchings of size at least $k$ in a forest have pairwise disjoint representatives, one edge from each, even if the matchings are repeated. Take a leaf edge in their union. Use it for any request containing it and delete both endpoints. Every other matching loses at most one edge, because in the union the leaf has only that one neighbour. Induction proves the claim.

Write $p_i$ for the number of peripheral members in $M_i$. Thus any group of positive residuals with sum $k\le q$ can share one position whenever every participating $p_i\ge k$. Make $r_i$ requests for the peripheral part of matching $M_i$ and apply forest selection. We can do this for disjoint groups of indices independently.

For the stated exact range, let $D$ be the number of forks. We have $2D+1\le m$ by summing degrees in $H$. A matching contains at most $\lfloor D/2\rfloor$ nonperipheral edges. Therefore, for a positive residual,
$$
p_i\ge q+1-\lfloor(m-1)/4\rfloor.
$$
If $ta\le q$, the total excess of the six multiplicities over $hq$ each is $ta$. If some excess equals $q$, all remainders vanish. Otherwise their sum is $ta$. The stated sufficient condition now puts all remainders into one extra position. For $t=2$, $a=1$ and $q\ge2$ the condition holds, proving the seven-position claim.

## Two shared positions and the uniform bound

Suppose first $D>0$. Write $g$ for the number of cores, $w$ for the number of degree-two vertices in $H$, and $c_i$ for the number of edges of $M_i$ joining two nonforks. Then
$$
 m=2D+w+1,\quad p_i=2s_i-D-c_i,\quad
 \sum_{i\text{ in one layer}}c_i=w+1-g.
$$
The second formula counts incidences at forks, with one incident edge of each colour. For the last, there are $D-g$ edges between forks. Counting all fork incidences shows that $D+2g$ edges have just one fork endpoint. Subtract both counts from $m$. In particular $p_i\ge 2s_i-m+D+g$ and $p_i\ge s_i-D/2$. Adding the first inequality to twice the second gives
$$
3p_i\ge4s_i-m+g.
$$
For $r_i>0$ this gives $p_i\ge\lfloor q/3\rfloor$. Indeed for $m=3s+d$ the table has $s_i\ge s$ except possibly for $d=0$ and $s_i=s-1$. In the ordinary case $s_i\ge q+1$ gives $4s_i-m+g\ge q$. In the exceptional case $s\ge q+2$ gives $4s_i-m+g\ge q-1$. Together with forest selection this proves the second exact range in the statement.

For two distinct colours $i,j$ from one layer with third colour $k$, the same counts give
$$
p_i+p_j\ge2(s_i+s_j)-m+g=m-2s_k+g\ge q.
$$
The last inequality follows entry by entry from the load table using $m\ge3q+1$. If $D=0$ every edge is peripheral, so both bounds on the $p_i$ hold directly.

We now show that **a layer with three positive residuals of sum at most $q$ needs at most two extra positions**.

* If some $r_i>p_i$, the other two residuals have sum less than $q-p_i$. Both of their peripheral pools have at least $q-p_i$ members by the pair bound. Merge these two residuals by forest selection and keep colour $i$ dedicated.
* Otherwise move $r_i$ different peripheral edges of each colour $i$ to a pool to be split into two matchings. The entire peripheral graph is a forest. Its only degree-three vertices are the isolated forks, meaning the one-vertex cores. At each such fork omit one incident edge from the pool. This is possible with the prescribed counts. The total number of omissions available is
$$
 \sum_i(p_i-r_i)\ge m-D+g-q\ge g
$$
where the sum is in this layer. Assign to each isolated fork any colour with an omission still available. The chosen edges are distinct because a peripheral edge cannot touch two forks. After these omissions, take any $r_i$ of the remaining edges of each colour. Their union has maximum degree two. Alternating along each path splits it into two matchings, each of size at most $q$ since the entire pool has size at most $q$.

Put $P=\#\{i:r_i>0\}$ and $J=\lceil\sum_i r_i/q\rceil$. We have $L=\sum_i b_i+J$. Initially use $P$ extra positions, one per positive residual. There is nothing to do if $P-J\le3$. The only other cases are the following.

| $P$ | $J$ | Savings |
|---:|---:|---|
| 5 | 1 | The full layer has total residual at most $q$. Save one. |
| 6 | 1 | Both layers have total residual at most $q$ each. Save two. |
| 6 | 2 | Some layer has total residual at most $q$. Save one. |

In all cases the final length is at most $L+3$.

There is an immediate exact test for this construction when the entire residual sum is small. If it vanishes or is positive and at most $\min(q,\min_{r_i>0}p_i)$, the number of shared positions equals $J$. This condition depends on $h$ only modulo $q$, so every exact case it detects extends to all orders $t+2jq$, $j\ge0$.

## An improvement when the number of edges is divisible by three

For $m=3s\ge3q+1$ the uniform additive bound drops to **two**. Here is a useful refinement to the two-position argument.

Suppose one layer has all loads $s$ and hence all residuals equal to $x>0$, with $2x\le q$. We can reassign the three residuals into two shared positions. If all $p_i\ge x$, the preceding pool argument still works. Indeed $m-D+g-3x\ge g$ since $3x\le3q/2<m/2$. The two matchings of the resulting paths can be made equitable by alternating the starting colour over odd-length components, so they each have at most $q$ edges.

Otherwise just one colour $i$ has a shortage $\delta=x-p_i>0$. There is a nontrivial core, since some edge of $M_i$ joins two forks. In particular the number of isolated forks is at most $g-1$. Each other colour $j$ has
$$
 p_j-x\ge s+g-p_i-x\ge g+\delta.
$$
The first inequality uses the pair count $p_i+p_j\ge m-2s+g$.

There are at least $2\delta$ edges in $M_i$ incident to leaves of $H$. Indeed the number of such leaf incidences is at least $2s-D-w=2s-m+D+1$. Using $D\ge2(s-p_i)$, this is at least $s+1-2p_i\ge2\delta$. The edges are distinct since $H$ has more than one edge. We also have $h\ge2$. Otherwise $x=s\bmod q$ and $p_i\ge(s+1)/3$ would be at least $x$ for $s\ge3q/2$. For $q<s<3q/2$, $x=s-q<s/3$ as well.

Take every peripheral edge of colour $i$ once, and take a second copy of $\delta$ of the leaf edges just found. Omit all other-colour edges meeting a doubled edge. This costs at most $\delta$ omissions per other colour since each doubled edge has a leaf endpoint. Also omit one available other-colour edge where needed at each isolated fork. There is enough slack. Now choose any $x$ remaining peripheral edges of each other colour. The selected multiset has maximum degree two and is a union of paths and isolated doubled edges. Split it equitably into two matchings. In the dedicated positions take the original $h$ occurrences minus the one or two selected copies of each edge. Cyclic distribution still applies.

To finish, let $x=hs\bmod q$ be the common residual in the first layer. The other layer contains at least one copy of $x$. Its residual sum $S_2$ is one of $3x-q,3x,3x+q$, since the exceptional pair of loads $s-1,s+1$ has the same sum as two copies of $s$. The first layer has sum $S_1=3x$. It remains to handle $P-J\ge3$.

* If $J=1$, then $P\ge4$ implies $x>0$. Both sums are positive and their total is at most $q$, so $S_1=S_2$ and $x\le q/6$. Pairing four equal residuals into two pairs saves two positions by forest selection. If $P=6$, all six are positive. When the other two residuals are unequal they still sum to $2x$, as they do when equal. Thus all three pairs can be merged. If $P=5$ only two savings were needed.
* If $J=2$, then $P\ge5$. When both layer sums are at most $q$, each full layer saves one position. Otherwise $S_1>q$ implies $S_2=S_1-q$ and $x\le q/2$. The refinement saves one position in layer one, and the preceding argument saves another if the other layer is full. If instead $S_2>q$, then $S_2=S_1+q$ and $x\le q/6$. Use the four equal residuals for two savings.
* If $J=3$, then $P=6$. For $x\le q/2$ the refinement saves one in layer one. For $x>q/2$ we have $S_2=S_1-q$ and $6x-q\le3q$. Thus $S_2\le q$ and this layer saves one.

These cases give $K\le L+2$.

## Reproduction and scope of the checks

The eight-row induction is the finite part of the proof. Save the first Python listing below as `loads.py` and run `python3 -I loads.py`. The output gives the child transition table, concluding with eight rows and 36 transitions. The other arguments above are mathematical and require no further computer assumptions. The two optional checks use only the standard library on Python 3.12.

* Save the second listing as `terminals.py` and run `python3 -I terminals.py`. It exercises the local argument by generating every unordered shape with a specified terminal on 4 through 8 terminals. Fix the three masks at the first fork. At every next fork try all ways to partition the remaining labels into two ordered pairs while changing the partition. The script counts straddling pairs directly for every nonoriginal split. For a split with violations in at most one label it checks that at least five labels originally straddle, hence at least four after an erasure. There are 13,028 tested assignments. In 11,104 of them the six labels cannot be separated into two three-colour layers.
* To check the allocation on small actual trees, append the third listing to the **first** one in a file `build.py` and run `python3 -I build.py 15`. It uses all unordered rooted branch shapes with $4\le m\le15$, every integer $q$ satisfying $3q+1\le m\le4q$ and $1\le h\le q$. Different root choices can represent the same unrooted tree. It reconstructs the two layers from the finite induction, makes the transfers and outputs a histogram of the excess over the counting lower bound. It checks the matching and capacity of every position, multiplicities on every edge and the dedicated positions preserving every core-internal cut. These are the hypotheses of the local proof. The run made 76,800 construction checks. A positive excess for the constructed list does not prove that a shorter list is impossible.

### Finite induction


```python
"""Finite induction for balanced double covers of rooted subcubic trees."""
if not __debug__:
    raise RuntimeError("Checks require assertions")
from itertools import product

def trim(z):
    return tuple(x-min(z) for x in z)

def combine(x,y):
    def layer(offset,sign):
        u=x[offset:offset+3]
        v=y[offset:offset+3]
        return trim(tuple((i==0)+u[sign*(i-1)%3]+v[sign*(i-2)%3]for i in range(3)))
    return layer(0,1)+layer(3,-1)

def type_ok(r,z):
    a,b=sorted(z[:3]),sorted(z[3:])
    if r==0:
        return a==[0,0,0] and b in [[0,0,0],[0,1,2]] or b==[0,0,0] and a==[0,1,2]
    return a==b==[int(k>=3-r) for k in range(3)]

rows=[(0,{(0,)*6})]
transitions={}
count=0
for i,(a,A)in enumerate(rows):
    records=[]
    for j in range(i+1):
        b,B=rows[j]
        r=(1+a+b)%3
        C={combine(x,y)for U,V in [(A,B),(B,A)] for x,y in product(U,V)}
        C={z for z in C if max(z)<=2}
        assert all(sum(z[:3])%3==sum(z[3:])%3==r for z in C)
        if not any(type_ok(r,z) for z in C):
            raise RuntimeError((i,j,r,C))
        for k,(d,D)in enumerate(rows):
            if d==r and D<=C:break
        else:
            k=len(rows)
            rows.append((r,C))
        transitions[i,j]=transitions[j,i]=k
        records.append(k);count+=1
    print('row',i,'size',len(A),'mod',a,'children produce',records)
print('checked',len(rows),'rows and',count,'transitions')
```

### Small terminal trees


```python
"""Independent check of the local order-two argument on small terminal trees."""
from functools import cache
if not __debug__:
    raise RuntimeError("Checks require assertions")
from itertools import combinations,product
@cache
def branches(n):
    if n == 1:return ((),)
    return tuple((a,b) for i in range(1,n//2+1)
                 for a in branches(i) for b in branches(n-i)
                 if i != n-i or a <= b)

def options(excluded):
    r=63^excluded
    return [x for x in range(64) if x&r==x and x.bit_count()==2]

def labelled(t,incoming,other):
    if not t:
        yield [(incoming,0)]
        return
    a,b=t
    for x in options(incoming):
        y=63^incoming^x
        if other in (x,y):continue
        for left,right in product(labelled(a,x,incoming),labelled(b,y,incoming)):
            yield [(incoming,0)]+[(m,p+1)for m,p in left]+[(m,1 if p==0 else p+1+len(left))for m,p in right]

def assignments(t):
    a,b=t
    for left,right in product(labelled(a,12,3),labelled(b,48,3)):
        yield [(3,0)]+[(m,p+1)for m,p in left]+[(m,1 if p==0 else p+1+len(left))for m,p in right]

def verify(edges,n):
    # Edge zero runs from terminal zero to node zero.
    tips=[i for i in range(len(edges)) if i not in {p-1 for m,p in edges[1:]}]
    assert len(tips)==n-1
    routes=[1]
    for t in tips:
        path=0
        while t:
            path|=1<<t
            t=edges[t][1]-1
        routes.append(path)
    old=set()
    for j in range(len(edges)):
        old.add(sum(1<<i for i,r in enumerate(routes) if (r>>j)&1))
    pairs=[]
    for i,j in combinations(range(n),2):
        mask=63
        for e,(m,_)in enumerate(edges):
            if (routes[i]^routes[j])>>e&1:mask&=~m
        if mask:pairs.append((i,j,mask))
    novel=0
    for side in range(1,1<<(n-1)):
        if side in old or ((1<<n)-1)^side in old:continue
        used=duplicate=0
        for i,j,m in pairs:
            if ((side>>i)^(side>>j))&1:
                duplicate|=used&m
                used|=m
        if duplicate.bit_count()>=2:continue
        assert used.bit_count()>=5
        novel+=1
    layers=any(all((x&m).bit_count()==1 for m,_ in edges)
               for x in range(64) if x.bit_count()==3)
    return int(not layers),novel
for n in range(4,9):
    total=novel=general=0
    for t in branches(n-1):
        for edges in assignments(t):
            g,k=verify(edges,n)
            total+=1;general+=g;novel+=k
    print(n,'assignments',total,'without two layers',general,'compatible new splits',novel,flush=True)
```

### Construction on small rooted trees


```python

# Optional verification on every unordered rooted branch up to a chosen size.
from functools import cache
from itertools import combinations
from collections import Counter
import sys

@cache
def shapes(edges):
    if not edges:
        return ((),)
    return tuple((u,v) for j in range((edges+1)//2) for u in shapes(j)
                 for v in shapes(edges-j-1) if j!=edges-j-1 or u<=v)

@cache
def state(t):
    if not t:
        return 0
    return transitions[state(t[0]),state(t[1])]

def double_cover(t):
    parent=[None]
    roles=[None]
    def trace(t,z,p,left,right):
        if not t:
            return
        v=len(parent)
        parent.append(p)
        roles.append((left[0],right[0]))
        for u,w in (t,t[::-1]):
            for x,y in product(sorted(rows[state(u)][1]),sorted(rows[state(w)][1])):
                if combine(x,y)==z:
                    for j,child,profile in [(1,u,x),(2,w,y)]:
                        trace(child,profile,v,tuple(left[(j+i)%3]for i in range(3)),
                              tuple(right[(j-i)%3]for i in range(3)))
                    return
        raise AssertionError('branch reconstruction')
    residue,profiles=rows[state(t)]
    z=next(a for a in sorted(profiles) if type_ok(residue,a))
    trace(t,z,0,(0,1,2),(3,4,5))
    return parent,roles

def make_problem(t,m):
    parent,roles=double_cover(t)
    assert len(parent)==m+1
    E=range(1,m+1)
    vertices=range(m+1)
    ends={e:{e,parent[e]} for e in E}
    inc={v:{e for e in E if v in ends[e]} for v in vertices}
    deg={v:len(inc[v]) for v in vertices}
    assert all(1<=d<=3 for d in deg.values())
    forks={v for v in vertices if deg[v]==3}
    core={e for e in E if ends[e]<=forks}
    for v in vertices:
        assert len({i for e in inc[v] for i in roles[e]})==2*deg[v]
    for e in core:
        assert {roles[j]for j in inc[e]}!={roles[j]for j in inc[parent[e]]}
    M=[{e for e in E if i in roles[e]}for i in range(6)]
    P=[x-core for x in M]
    loads=list(map(len,M))
    assert type_ok(m%3,trim(loads[:3])+trim(loads[3:]))
    isolated={v for v in forks if not inc[v]&core}
    return E,ends,inc,deg,core,isolated,M,P

def spread(copies,b):
    assert max(copies.values(),default=0)<=b
    result=[set() for _ in range(b)]
    k=0
    for edge,times in sorted(copies.items()):
        for _ in range(times):
            result[k%b].add(edge)
            k+=1
    assert sum(map(len,result))==sum(copies.values())
    return result

def check(tree,m,q,h):
    E,ends,inc,deg,core,isolated,M,P=tree
    b,r=zip(*(divmod(h*len(group),q) for group in M))
    live=tuple(i for i in range(6) if r[i])
    @cache
    def cost(ids):
        if not ids:
            return (0,())
        answers=[]
        for size in range(1,len(ids)+1):
            for tail in combinations(ids[1:],size-1):
                group=(ids[0],)+tail
                total=sum(r[i]for i in group)
                full=group in ((0,1,2),(3,4,5))
                twice=full and m%3==0 and 2*r[group[0]]<=q and len({len(M[i])for i in group})==1
                if size==1:
                    kind=0
                elif total<=min(q,min(len(P[i])for i in group)):
                    kind=1
                elif full and (total<=q or twice) and (all(r[i]<=len(P[i])for i in group) or twice):
                    kind=2
                else:
                    continue
                c,plan=cost(tuple(i for i in ids if i not in group))
                answers.append((c+max(1,kind),((kind,group),)+plan))
        return min(answers)
    extra,plan=cost(live)
    removed=[Counter()for _ in M]
    shared=[]
    single=set()
    def drop(i,e):
        assert e in P[i]
        removed[i][e]+=1
    for kind,group in plan:
        if kind==0:
            single.add(group[0])
        elif kind==1:
            selected=set()
            free=set(E)
            req=Counter({i:r[i] for i in group})
            while sum(req.values()):
                pool=set().union(*(P[i]&free for i in req if req[i]))
                leaf=next(v for v in sorted(inc) if len(inc[v]&pool)==1)
                edge,=inc[leaf]&pool
                i=next(i for i in req if req[i] and edge in P[i])
                req[i]-=1
                drop(i,edge)
                selected.add(edge)
                for v in ends[edge]:
                    free-=inc[v]
            shared.append(selected)
        else:
            available={i:set(P[i]) for i in group}
            deficient=[i for i in group if len(P[i])<r[i]]
            doubled=set()
            if deficient:
                i,=deficient
                assert h>=2
                delta=r[i]-len(P[i])
                choices=sorted(e for e in P[i] if min(deg[v]for v in ends[e])==1)
                assert len(choices)>=delta
                for e in choices[:delta]:
                    doubled.add(e)
                    drop(i,e)
                    for j in group:
                        if j!=i:
                            for v in ends[e]:
                                available[j]-=inc[v]
            pool=set().union(*available.values())
            for v in sorted(isolated):
                if len(pool&inc[v])==3:
                    i=next(i for i in group if len(available[i])>r[i])
                    e,=available[i]&inc[v]
                    available[i].remove(e)
                    pool.remove(e)
            selected=set()
            for i in group:
                assert len(available[i])>=min(len(P[i]),r[i])
                for e in sorted(available[i])[:r[i]]:
                    drop(i,e)
                    selected.add(e)
            assert doubled<=selected
            bins=[set(doubled),set(doubled)]
            selected-=doubled
            while selected:
                v=next(v for v in sorted(inc) if len(inc[v]&selected)==1)
                side=int(len(bins[1])<len(bins[0]))
                while selected&inc[v]:
                    e,=selected&inc[v]
                    selected.remove(e)
                    bins[side].add(e)
                    v,=ends[e]-{v}
                    side^=1
            shared.extend(bins)
    result=list(shared)
    for i in range(6):
        copies={e:h-removed[i][e]for e in M[i]}
        assert min(copies.values())>=0
        bins=spread(copies,b[i]+int(i in single))
        assert all(B<=M[i] for B in bins)
        for e in core&M[i]:
            assert sum(e in B for B in bins)==h
        result.extend(bins)
    assert len(result)==sum(b)+extra
    assert all(len(B)<=q and len(set().union(*(ends[e]for e in B)))==2*len(B)for B in result)
    assert all(sum(e in B for B in result)==2*h for e in E)
    lower=(2*h*m+q-1)//q
    gap=len(result)-lower
    assert 0<=gap<=2+int(m%3!=0)
    if sum(r)<=q//3 or 2*h*(m-3*q)<=min(q,q+1-(m-1)//4):
        assert gap==0
    return gap

limit=int(sys.argv[1]) if len(sys.argv)>1 else 14
tested=0
for m in range(4,limit+1):
    histogram=Counter()
    for t in shapes(m):
        tree=make_problem(t,m)
        for q in range((m+3)//4,(m-1)//3+1):
            for h in range(1,q+1):
                histogram[check(tree,m,q,h)]+=1
                tested+=1
    print('edges',m,'shapes',len(shapes(m)),'gaps',dict(sorted(histogram.items())),flush=True)
print('Construction checks passed',tested)
```
