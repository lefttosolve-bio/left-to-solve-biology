# Packing side cherries across ranked tree rows

The labelled pair specified by `run.py` has **13,081,896 leaves** and
**HSPR and RSPR distance 26,163,754**. The singleton interval measures
this pair's HSPR distance. Both diameters are at least this large.
The proposed formula $\lfloor3(n-2)/2\rfloor$ gives 19,622,841. We do not determine either diameter.

Compared with [#618 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/618),
the new construction increases the exact pair distance by 503,898.
It uses nine consecutive rows in the default source. From the bottom
up their side-cherry counts are 624,224, 173,940, 43,987, 1,237, 1,627,
443, 45, 20 and 4. A side cherry can be an existing vertex, or part
of an insertion with an entire extra subtree. This is why the gain
in leaves differs from the number of side cherries.

* At deficit 34 the gain over the caterpillar capacity is **420,782**
  leaves with **364,902** side cherries. The bound $2n-36$ reaches
  5,108,096 leaves.
* At deficit 36 the gain is **1,011,970** leaves with **845,527**
  side cherries. The bound $2n-38$ reaches 13,081,896 leaves.
* Over deficits 13 through 36 the improvement over the single-score
  caterpillar bound covers **2,718,193** distinct leaf counts, including
  740,470 beyond #618.

Let $K(t)$ be the largest size at which one ascent score with a
caterpillar endpoint can give a gap of at least $2n-2-t$. For all
sufficiently large integers $t$ we prove

$$
 \Delta_{\rm RSPR}(n)\ge 2n-2-t
 \quad\text{for all }2\le n\le\frac{127114}{100000}K(t).
$$

The previous multiplier was $11176/10000$. The proof uses branch
replacements with cherries on ten rows. We also give a simultaneous
extension to an unbounded number of rows in which every fixed height
eventually has a positive fraction of side cherries.

There is a ceiling on the exponential base. The unrestricted single-score
capacity theorem of [TheBeems, #434](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/434)
bounds the number of leaves at deficit $t$ by $F_{t+1}$, with $F_1=F_2=1$.
This applies before imposing any swap conditions. Since $K(t)$ has order
$\phi^t/\sqrt t$ for $\phi=(1+\sqrt5)/2$, the ratio is at most
$O(\sqrt t)$ within this method. A larger exponential base would require
an argument outside this single-score framework. The stronger HSPR-only
constructions of #434 and [#465 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/465)
address the graph without rank swaps.

## Moves and scores

Write $N=n-1$. Internal indices $0,\ldots,N-1$ have ranks
$N,\ldots,1$. The root is 0 and leaves have rank zero. Use the
ascent score of [#298 (woud420)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298)
with a fixed total order $z$ of indices and leaf labels. For the
parent map $P$ write

$$
 C(x,y)=[z(x)<z(y)],\qquad A(P)=\sum_{x\ne0} C(x,P[x]).
$$

We use [Collienne–Whidden–Gavryushkin (2023), Ranked Subtree Prune and Regraft, Theorems 2 and 10](https://doi.org/10.1007/s11538-023-01244-2).
In a nontrivial HSPR move at $v$, promote child $x$ to $h=P[v]$
and carry its sibling with $v$ onto the edge from $k=P[y]$ to $y$
spanning the rank of $v$. The new parents of $x,v,y$ are $h,k,v$.
Reattachment at the root above the root makes no change.
For $B(x,v,h)=C(x,v)+C(v,h)-C(x,h)$, transitivity gives
$B\in\{0,1\}$. The drop is $B(x,v,h)-B(y,v,k)\le1$.

A shortest RSPR path exists with all rank swaps first and only HSPR
moves thereafter. A swap interchanges consecutive ranks of nonadjacent
vertices. Throughout this prefix, each physical vertex uses the index
of its current rank for scoring.

## Paying for swaps across any number of rows

We extend the two-row argument of #618. In the source $S$ the side
cherries have indices in $V$. For each $v\in V$, vertices $v,v+1$
are siblings with parent $v-1$. All remaining internal vertices form
one spine, in increasing index order. The parent of a nonroot internal
$x$ is $x-1-[x-1\in V]$.

Partition a suffix of the indices into consecutive intervals called
rows. The following conditions suffice.

1. All of $V$ lies in these rows. Members are at least two apart.
   In a row $[a,b)$ each member satisfies $a<v<b-2$. At each
   boundary $b$ between rows, the last ten positions of the preceding
   row are spine vertices, the next two positions are spine vertices,
   and $z(b-1)<z(b)$.
2. Within each row $z$ decreases with index except possibly at
   $v,v+1$ with $v\in V$. Call $v$ exceptional if $z(v)<z(v+1)$
   and ordinary otherwise. Comparisons at distances two and three
   must decrease, which implies the same at every distance at least
   two by addition. If $v,v+2\in V$, then $v+2$ is exceptional.
3. Both leaves at $v\in V$ precede $v$. At least one precedes
   $v+2$ for an exceptional cherry or $v+1$ for an ordinary one.
   At an exceptional cherry, every leaf at $v+1$ precedes $v$ too.

All orders of physical vertices resulting from legal swaps respect
ancestry. A spine vertex is an ancestor of every originally later
vertex, so it can only move left, toward smaller indices. The prefix
before the first side cherry stays fixed. Every inversion of the
original order starts with a side cherry.

For a physical side cherry originally at $v$ let $r$ count later
spine vertices now before it, $e$ later side cherries now before it,
and $l$ earlier side cherries now after it. Its signed displacement
to the right is $d=r+e-l$.

### Losses accounted for within rows

Originally all internal edges within rows score one because exceptional
pairs are siblings. After reranking a zero within a row is possible
only on an edge from position $v$ to $v+1$ at an exceptional pair.
Charge it to the original cherry $v$. It receives at most one such
charge and none if any side cherry now occupies slot $v$. The earlier
prefix and the edge entering the first row are fixed.

Defer leaf losses of vertices that change rows. A spine vertex staying
in its row cannot lose leaf points by moving left. Condition 3 covers
the single exceptional step. A side cherry moving left within its row
cannot cross an exception in a one-step move by spacing. A stationary
cherry owes nothing. A left mover can use one of its $l$ inversions
for a possible internal charge.

A right mover owes at most $\min(d,3)$ for the subtotal of leaf losses
and internal charge. At an exceptional cherry the leaf loss is zero
at $d=1$, at most one at $d=2$, and at most two thereafter. An
ordinary cherry has no internal charge and loses at most one leaf
point at $d=1$. These bounds still apply to this subtotal when leaf
losses are deferred. Use the cherry's own spine inversions first.
They suffice if $e=0$ or $r\ge3$.

When $e>0$, every passing cherry follows all the intervening spine
vertices, so these count in $r$. Each passer has a distinct intervening spine vertex immediately before it in the original order. By spacing, $1\le e\le r$.
Consider the only shortfalls that could remain.

* For $r=1$ the only possible passer is $c=v+2$. Only $d=2$
  can need another unit, and then $v$ ends at position $c$.
* For $r=2$ only $d=3,4$ matter. At $d=3$ with $v+2\in V$,
  condition 2 gives $z(v+2)<z(v+3)$. An exceptional $v$ thus
  keeps at least one leaf point if it stays in its row, and an
  ordinary $v$ has no charge. Two units suffice. Without a cherry
  at $v+2$, the only possible passer is $c=v+3$, and $v$ ends
  at $c$. At $d=4$ both passers are necessary. They have to be
  $v+2,v+4$ and $v$ ends at $c=v+4$.

In every case requiring another unit, use inversion $(v,c)$.
Slot $c$ holds a cherry, so the original $c$ has no internal charge.
If $c$ moved left it has no use for this inversion. If it moved
right it uses its own spine inversions or a pair with a later cherry.
Hence no pair is spent twice.

### A separate account at each boundary

At a boundary $b$, let $k_b$ vertices cross from indices below $b$
to indices at least $b$. They are all side cherries. Exactly $k_b$
vertices cross the other way. The deferred leaf losses over all rows
are at most $4\sum_b k_b$, counting a vertex changing several rows
at least once.

Originally the only edge across $b$ joins $b-1$ to $b$ and scores
zero. Afterwards at most one spine edge crosses it. A crossing edge
ending at a side cherry either ends at one of the $k_b$ displaced
cherries or at a cherry originally on the right whose spine parent
moved left across $b$. There were no side edges across $b$ originally.
There are at most $k_b$ such parents, each with at most one side cherry.
Thus at most $1+2k_b$ internal edges cross. Summing these bounds can
count a new zero edge more than once, while the original zeros at the
boundaries are all distinct. Subtracting them leaves at most
$2\sum_b k_b$ additional internal losses.

For each rightward crossing by a cherry, that cherry originally
preceded the last ten spine vertices of the row just before $b$.
They stay on the left of $b$, so all ten give inversions with it.
These sets are disjoint for different crossings, even when the same
cherry crosses many rows, because the ten positions belong to
different original rows. At most three per cherry were used inside
rows. At least seven per crossing remain, enough for the six units
per crossing above.

Consequently after $s$ swaps ending at $U$,
$A(S)-A(U)\le\#\text{inversions}\le s$. The HSPR suffix to $T$
needs at least $A(U)-A(T)$ moves. This proves the score lower bound
for both graphs.

## Branch recipes

We use the caterpillar comparison from
[TheBeems, #384](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/384)
and [lucasfreund2-cmd, desk 4346](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/5136455d2dd10d1a3679279eb22069771c74a564/evidence/ranked-spr-hspr-diameter/lucasfreund2-cmd-2).
With out-of-range binomial coefficients zero, the formulas are

$$
 P(h,j)=\sum_{i=0}^j\binom hi,\qquad
 Z(s)=\max_{0\le j\le s}P(s-j,j),\qquad
 K(t)=1+\sum_{s=0}^{t-2} Z(s).
$$

The table `A` stores $P$. The unedited branch $B(h,j)$ is empty at
zero height or width. Otherwise visit its root at height $h$ and
then its subbranches $B(h-1,j-1)$ and $B(h-1,j)$ in order, omitting
empty children. It has $P(h,j)-1$ internal vertices.

Here is the change from #618. Within one target branch we can make
a pair at its root and use up to **three** recursively edited branches
one row lower. The end of one branch may supply the early leaf needed
at the start of another. This allows nested insertions and adjacent
pairs in the same construction.

`TOP[h,j]` selects a recipe in `TREE`, with index 0 denoting empty.
A recipe is $(h,b,L,M,R)$, with child recipe indices $L,M,R$.
The auxiliary order of the internal vertices is their visit order.

* At kind 0 or 2 visit a single vertex $x$ at height $h$, then its
  nonempty internal children $M,R$. Kind 2 makes $x$ an ordinary
  side cherry in the source, kind 0 a spine vertex. Here $L=0$.
* At kind 1 visit $v$ at height $h$, its optional child $L$, then
  its other child $x$ at height $h$, then the children $M,R$ of
  $x$. Each of $L,M,R$, when present, starts at height $h-1$.
  Within height $h$ the two vertices $(v,x)$ form one block.
  In the source $v$ is exceptional and $x$ is its spine sibling.

Assign indices in decreasing height order, reversing the block order
at each height but preserving the order within a block. Thus $x=v+1$
at a pair. Every target edge within a recipe goes to a larger index
and forward in auxiliary order. Each row decreases in $z$ apart from
the exceptional pairs.

### How the recipes were found

The search kept two bits per active row at a cut of the auxiliary
traversal. These say whether the previous and next blocks are marked
(kind 1 or 2). In row order along the traversal let these bits be
$a,b'$ before a block and $b',c$ afterwards. A marked block needs
one leaf early at the preceding block and frees one leaf at the
following block. Ordinary marks in the search have unmarked neighbors.
The demand at the start of a block is therefore $1+[b=1]-a+c$
after moving any demand of the spine sibling to the pair's start.

A useful width is the number of available slots plus the sum of the
two bits over active rows. For example at a pair with width $j$, after
meeting the demand the slots left, plus the bits of the other rows,
number $j-3-c$. A nonempty extra child there returns one net slot,
as does an empty child slot. The next two branches can then use
widths $j-2-c$ and $j-1-c$. The search concatenated compatible states
and kept large branches, trying several restrictions on active bits
and heights. We also reselected the heights of backward steps using
the resulting sizes. The tables encode witnesses. Neither search
optimality nor the search recurrences are premises of the proof.

## Exact finite certificates

`SEEDS[t]` gives the chain height $m$, width $w=t-m$ and the set of
backward heights. The distinguished chain visits heights $m$ down
to 1. At current height $h>1$ and width $j>1$ attach a side branch
as well as the continuing chain. For a forward step visit the branch
`TOP[h-1,j-1]` just after the chain vertex. For a backward step attach
`TOP[h,j-1]` and reduce the continuing width by one. All backward
branches are visited before the chain, in increasing height order.
Each chain vertex is a singleton spine block. At width one there is
only the continuation, and height one ends the chain.

### Labels and direct scoring

Each index $x$ has slots $2x,2x+1$. In the source put the internal
children first in increasing index order. Label the remaining slots
$1,\ldots,n$ consecutively. In the target use the first slots for
internal children in the order just specified, side branch before
continuation on the chain. The array $F$ maps each source slot to
the target slot of its child, specifying every label in both trees.

Scan the internal vertices in auxiliary order. Match each source
leaf demand to the oldest available target leaf slot. One leaf at
each exceptional $v$ is due at $v+2$, and one at each ordinary $v$
is due at $v+1$. Any leaf at the sibling $v+1$ of an exceptional
cherry is due at $v$. Other leaves are due at their own parent.
`generate` processes the early demands before the remaining slots,
then adds the available target slots at the current vertex. Begin
with $w+1$ minus the number of backward steps in placeholders.
Replace those by the unused final target slots in order. Put each
leaf immediately after its target parent in $z$, breaking ties by
target slot. Its net score contribution is one exactly when its
target parent precedes its source parent.

`validate` checks the permutation of internal positions, every row
hypothesis from the first edited row onward, and the leaf inequalities
on the finished labelling. It verifies that $F$ is bijective and
every internal child has a strictly older target parent. The source
formula accounts for each nonroot internal vertex exactly once.
The two slots per parent, strict ranks and unique root thus give
two binary trees. The verifier sums the score difference directly
over all slots. It does not infer the finite deficit from any width
calculation.

### Matching path

Name every nonroot vertex by its target slot. Let $F$ now map current
slots to those names and $G=F^{-1}$. Process $v=N-1,\ldots,1$.
At the start of its turn $v$ is still in its original incoming slot
$r=2v-2-[v-1\in V]$. Prior moves changed the parents only of their
moving vertices and younger children.

For each missing desired child $y$ find $k=G[y]$ and select slot $i$
of $v$ with an unwanted child $x$. Let $p=F[r]$, the name of $v$.
Perform

$$
 (F[r],F[k],F[i])\gets(x,p,y),\qquad
 (G[x],G[p],G[y])\gets(r,k,i).
$$

The new incoming slot is $k$. The verifier checks the older parents
of $r,k$. The target rank check guarantees $y$ is younger than $v$.
Its edge spans the rank of $v$ and lies outside its subtree. The
three slots are distinct even when the two older parents coincide.
This is precisely promotion of $x$ and regrafting of its sibling
beside $y$. Each finished pair is checked and later moves alter
only slots of older parents. The root pair is checked last.

Two bits at offset $2v$ of `CODES[t]` choose the preferred outgoing
slot and first requested child for $v\le5000$. At larger indices
the choice is zero except for the entries of `CHANGES`. Those choices
only specify a path. The checked length equals the score gap, so
the HSPR upper bound and RSPR lower bound coincide. This certificate
uses a path and a proved lower bound in place of whole-graph BFS.

For speed, above all nondefault choices, if both desired children
are missing and at older parents, `replay` composes the two moves.
Write $a=2v$, $k=G[a]$, $l=G[a+1]$ and $(p,x,q)=(F[r],F[a],F[a+1])$.
The checks give $r,k,l<a$, with distinct slots since their contents
are $p,a,a+1$ and $p<a$. The first move sends $x$ to $r$, $p$ to
$k$ and $a$ to its own slot. It leaves $l$ untouched. The second
sends $q$ to $k$, $p$ to $l$ and $a+1$ to its own slot. The code
writes this final permutation and inverse and counts two moves.

## Asymptotic construction

Set $m+w=t$ with $w$ nearest to $t/(\phi+2)$. Use $B(m,w)$ alone,
without backward steps. The seed has $P(m,w)$ leaves. As before,
reverse within each height by blocks. In the unedited source the
youngest internal vertex, first at height one in auxiliary order,
needs two leaves and every other vertex one.

Begin with $w+1$ placeholders. At entry to an unedited nonempty
branch of width $j$ the available count is $j$ plus one if the
youngest vertex has not yet been visited. Indeed a two-child root
consumes one net slot, a one-child root consumes zero, and a
completed branch contributes one net slot, less one if it contains
the youngest vertex. The last assertion follows by counting the
free target slots, one more than the number of internal vertices.
These facts give the entry formula by induction, including when a
left branch is empty. There is enough for every demand.

### Replacing whole branches

Select the disjoint height-12 branches of widths $4\le j\le30$.
Exclude branches meeting the first $w+2$ visited vertices, the
youngest vertex, or any of the first or last twelve original vertices
in any of the bottom twelve rows. This excludes $O(t)$ branches of
bounded size. Substitute `TOP[12,j]` in every remaining selected
branch. There are no placeholders left when these are reached.
The branch root is a singleton and the edge entering it from above
still has increasing index and goes forward in the visit order.

Here is what `tile` verifies, separately for every width. Expand
the recipe, recording the number of free target slots at every
vertex. Extract each row's blocks, reverse them and recover its
local index order. Check the spacing, types, distance-two and
distance-three comparisons and the adjacent-cherry condition. For
each marked position $v$ demand one leaf there and one at the
required early position. For each spine vertex demand one leaf
unless it is the parent of a side cherry, in which case it needs
none. Move the demand of an exceptional cherry's spine sibling,
if present, to the cherry. The code checks that every marked
position has its predecessor and its early position inside the
row segment. In particular no mark is first or last, and the
sibling of a final exceptional pair cannot be last either. Thus
the one-leaf convention for both exterior joins is valid. Every
adjustment lies inside this branch, even for touching pairs.

In visit order the code checks every demand against the available
slots before adding the target supply there. Starting at $j$ it
ends at $j+1$, the unedited exit count. This proves composability
by induction over substitutions. All reservations have genuinely
earlier target parents. The untouched ends of rows protect every
boundary. Between blocks all comparisons in a row decrease with
index. Across a boundary the earliest visited vertex of the higher
row precedes the last visited vertex of the lower row, since the
latter has a parent above it in the original traversal and the
extremes are untouched. Hence the original boundary edge scores
zero as required.

Every internal target edge goes forward in auxiliary order.
Within rows every internal source edge scores one, since exceptional
pairs are siblings. Only $m-1$ row boundaries and at most $w+1$
placeholder leaves can lose points. The deficit is at most
$m-1+w+1=t$, and the swap proof applies.

### Limiting multiplier

Write $M_j$ for the increase in internal vertices, equivalently in
leaves, returned by `tile(12,j)`. For $j=4,\ldots,30$ in order they are

```
3 33 168 532 1204 2180 3433 4922 6688 8820 11304 14188 17484
21209 25412 30062 35114 40439 45983 51679 57581 63565 69364
74825 79811 84072 87490
```

There are $\binom{m-12}{w-j}$ candidate branches before exclusions.
Each path has $m-12$ steps with $w-j$ left turns and the final
positive width ensures the path exists. Let $\rho=1/\phi$. Then
$w/m\to\rho^2$ and $(m-w)/m\to\rho$. For fixed $j$,

$$
 \frac{\binom{m-12}{w-j}}{\binom mw}
 \longrightarrow (\rho^2)^j\rho^{12-j}.
$$

This follows by cancellation of factorials, using reciprocal products
when $j>12$. Successive downward binomial ratios from $w$ tend to
$\rho$ for each fixed offset and are uniformly bounded away from
one for large $t$. Thus $P(m,w)/\binom mw\to1/(1-\rho)=1/\rho^2$
by geometric domination. By the leading asymptotics in #384,
$P(m,w)\sim Z(t)\sim K(t)$ for this rounding. The bounded shift
from the maximizing width has limiting ratio one. The excluded
$O(t)$ replacements have negligible total size. The lower limit
of the new leaf count divided by $K(t)$ is therefore at least

$$
 1+\sum_{j=4}^{30} M_j\rho^{14+j}>1+\frac{27114}{100000}.
$$

`asymptotic_check` checks $r^2+r<1$ for $r=618033988/10^9$ and
the strict inequality with $r$ substituted for $\rho$, using
`Fraction`. All coefficients are nonnegative. The strict margin
gives the eventual statement without a numerical cutoff.

### Simultaneous extension to arbitrary heights

Here is an optional additional family of edits proving that the
number of packed rows need not be bounded. For every
$1\le k\le\lfloor t/20\rfloor$, take all original branches
$B(k+2,J_k)$ where $J_k=2k+32$. They are full binary branches.
They are disjoint even across different $k$. A descendant at
height $l+2$ for $l<k$ has width at least
$J_k-(k-l)>J_l$. They are also disjoint from the height-12
replacements. If a new branch is below height 12, its ancestor
has width greater than 30. If it is at or above that height,
every height-12 descendant, including itself where appropriate,
has width greater than 30.

Protect the first $w+2$ visits, the youngest vertex and the first
and last twelve vertices of every row up to height
$\max(12,\lfloor t/20\rfloor+2)$. Exclude any candidate meeting
these positions, also for the original height-12 replacements.
There are $O(t)$ protected vertices and the candidates are disjoint.
All these rows eventually have enough vertices, for example by
following an initial path of right turns and branching freely on
the last $\lfloor t/20\rfloor$ steps before reaching each row.

Each remaining new branch has four original vertices of height
$k$ in visit order. Subdivide the incoming target edge of the
second one with a vertex at the same height, visited immediately
before it. Make this a kind-1 pair with empty $L$. Its early leaf
is due at the first vertex and the third vertex loses its source
leaf. The second vertex's original demand moves to the new parent.
The new parent has one free target slot. Thus the extra early
demand costs one slot until the third vertex, and moving the
second demand forward costs at most one more temporarily. Every
original entry has at least $J_k-(k+1)$ available slots by the
width formula, far more than the two extra units plus the original
demand. The exit count is unchanged. Comparisons and all leaf
conditions follow as before. This adds one leaf per new branch
without decreasing the proved multiplier.

For each fixed $k$, the number of such side cherries is at least
$\binom{m-k-2}{w-J_k}-O(t)$. Dividing by $P(m,w)$ gives a positive
limiting lower bound $\rho^{k+4+J_k}$ by the same cancellation.
The total size is $O(P(m,w))$ because the original replacements
have bounded sizes and the additional branches are disjoint.
Hence a positive fraction of the vertices at every fixed height
are side cherries, with the fraction allowed to depend on height.
This also illustrates why counting gains on more rows does not
by itself multiply the exponential growth rate.

## Diameter consequences and finite results

For either graph $\Delta(k+1)\le\Delta(k)+2$. To see this, align
the two youngest cherries with at most two HSPR moves at rank one,
one per missing leaf. Contract the common cherry. A path between
contracted trees lifts by replacing the contracted leaf by the
cherry, shifting the other internal ranks up together. Edges used
for regrafting still span their required ranks and consecutive
nonadjacent swaps remain legal. Working backwards thus extends
each endpoint lower bound $2n-2-t$ to $2k-2-t$ at every smaller
$k\ge2$, including in the asymptotic construction.

Each table row has $K(t)<n\le K(t+1)$. On $K(t)<k\le n$ the
caterpillar single-score ceiling is $2k-3-t$. The improvement
intervals are disjoint and sum to the reported count. Only the
last pair supplies the default JSON.

| Deficit | K(t) | Extra leaves | Side cherries | Leaves | Exact pair distance in both graphs |
|---:|---:|---:|---:|---:|---:|
| 13 | 277 | 3 | 8 | 280 | 545 |
| 14 | 440 | 6 | 14 | 446 | 876 |
| 15 | 696 | 9 | 21 | 705 | 1,393 |
| 16 | 1,082 | 29 | 47 | 1,111 | 2,204 |
| 17 | 1,720 | 56 | 80 | 1,776 | 3,533 |
| 18 | 2,744 | 86 | 121 | 2,830 | 5,640 |
| 19 | 4,330 | 124 | 244 | 4,454 | 8,887 |
| 20 | 6,840 | 292 | 408 | 7,132 | 14,242 |
| 21 | 10,936 | 493 | 622 | 11,429 | 22,835 |
| 22 | 17,412 | 730 | 896 | 18,142 | 36,260 |
| 23 | 27,361 | 1,590 | 1,667 | 28,951 | 57,877 |
| 24 | 43,745 | 2,728 | 2,712 | 46,473 | 92,920 |
| 25 | 70,078 | 4,142 | 4,102 | 74,220 | 148,413 |
| 26 | 111,304 | 6,594 | 7,594 | 117,898 | 235,768 |
| 27 | 176,840 | 12,483 | 12,476 | 189,323 | 378,617 |
| 28 | 283,602 | 20,104 | 19,176 | 303,706 | 607,382 |
| 29 | 453,368 | 29,820 | 28,218 | 483,188 | 966,345 |
| 30 | 717,318 | 56,878 | 50,374 | 774,196 | 1,548,360 |
| 31 | 1,149,228 | 95,458 | 81,572 | 1,244,686 | 2,489,339 |
| 32 | 1,845,088 | 146,260 | 124,788 | 1,991,348 | 3,982,662 |
| 33 | 2,942,878 | 233,513 | 223,237 | 3,176,391 | 6,352,747 |
| 34 | 4,687,314 | 420,782 | 364,902 | 5,108,096 | 10,216,156 |
| 35 | 7,529,540 | 674,043 | 565,536 | 8,203,583 | 16,407,129 |
| 36 | 12,069,926 | 1,011,970 | 845,527 | 13,081,896 | 26,163,754 |

## Reproduction and checks

Run `python -I run.py` with Python 3.12. Use `--deficit 34` to check
another row and optionally `--witness` at deficits 13 through 20
to print the side mask, internal order and target slot names.
For every size `generate` returns $N$, the row ends, $F$, $z$ and
the side mask. The mask includes a zero sentinel. The default
SHA-256 before replay, in mask, $z$, $F$ order with single mask bytes
and little-endian signed 32-bit entries, is
`86db08d0fbd243f45cb46ee8f5e64b8409bda3876a09aa77ece17ce7fba21b2b`.

The verifier uses only the standard library. Counts use Python
integers, arrays have a checked signed 32-bit bound including the
packed visit words, and the asymptotic comparison is rational.
The error radius is zero. All 23 smaller rows were replayed under
Python 3.12 and matched the table.

Separate development checks were used to test the proof and code.

* A C++ implementation decoded the slot names, maintained explicit
  parent arrays, checked rank inequalities and a score drop of one
  at every individual HSPR move, and checked final parent equality
  at deficits 13, 26, 34 and 36. At 36 the scores were 26,163,764
  and 10.
* A small enumeration checked 1,428 single-row patterns from 4 to 13
  internal vertices and 1,073,990 legal rerankings. An additional
  40 three-row tests used 35 internal vertices with boundaries at
  14 and 28, side cherries at 1, 3, 16, 30 and 32, eight choices of
  types and five auxiliary row interleavings per choice. The checks
  used the latest leaf positions allowed by the inequalities. All
  12,403,200 rerankings in these tests satisfied the inversion bound.
  The general proof above covers arbitrary numbers of rows and sizes.

Two runs of the staged program returned identical output in 49.66
and 56.86 seconds wall time with only `run.py` mounted read-only in the offline,
single-CPU image `lts-biology-run:ba0c7bb96b07`. A separate run
under the same limits reproduced the output and reported a cgroup
peak of 239,697,920 bytes, below 229 MiB. Both `-O` and `-OO`
returned status 1.

## Prior work

The source construction, deadlines, inversion analysis and replay
build on [#618 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/618),
which expanded the one-level matching of
[#606 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/606)
and the earlier side-cherry argument of
[#582 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/582).
The HSPR extension [#465 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/465)
builds on the Fibonacci capacity of
[TheBeems, #434](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/434).
The original ascent score, caterpillar results and move theorems
are credited where used above.
