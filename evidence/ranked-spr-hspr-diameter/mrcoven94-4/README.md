# Packing side cherries on two levels of a ranked tree

The labelled pair from `run.py` has **12,829,947 leaves** and exact distance
**25,659,856 in both HSPR and RSPR**. The singleton interval in
`claim.json` measures this pair's HSPR distance. The proposed diameter
formula gives 19,244,917. The pair gives lower bounds on both diameters.

[PR #606 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/606)
matched disjoint gaps along one level. Here neighboring gaps can both
be used, and some insertions on the next level each add two internal
vertices. A separate edit turns an existing spine vertex into a cherry.
Consequently the number of side cherries in the source and the number
of leaves gained over the caterpillar construction are different.

* At deficit 34 we obtain **323,302 side cherries and 300,042 extra
  leaves**. The bound $2n-36$ now reaches 4,987,356 leaves, up from
  4,916,857 in #606.
* At deficit 36 there are **819,985 side cherries and 760,021 extra
  leaves**. The bound $2n-38$ reaches 12,829,947 leaves.
* Across deficits 13 through 36 we improve the single-score caterpillar
  RSPR lower bound by one move at **1,977,723 leaf counts**, including
  460,029 beyond the intervals of #606.

Let $K(t)$ be the largest leaf count where a single ascent score with
a caterpillar endpoint can give gap at least $2n-2-t$. For all sufficiently
large integers $t$ we obtain

$$
\Delta_{\rm RSPR}(n)\ge 2n-2-t
\quad\text{for every }2\le n\le \frac{11176}{10000}K(t).
$$

The multiplier in #606 was $1077/1000$. The exponential base stays the
same. The unrestricted HSPR-only constructions in #434 and #465 give
stronger HSPR lower bounds. The results here concern the additional
difficulty of allowing rank swaps. Neither diameter is claimed exact.

## Scores and moves

Write $N=n-1$ and use internal indices $0,\ldots,N-1$ of respective
ranks $N,\ldots,1$. The root is 0. Each leaf has rank zero. Fix a total
order $z$ on the indices and individual leaf labels. For a parent map
$P$, use the score of [woud420, #298](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298),

$$
 C(x,y)=[z(x)<z(y)],\qquad A(P)=\sum_{x\ne0}C(x,P[x]).
$$

In a nontrivial HSPR move at $v$, promote child $x$ to $h=P[v]$
and carry its sibling with $v$ onto the edge from $k=P[y]$ to $y$
spanning the rank of $v$. The new parents of $x,v,y$ are $h,k,v$.
Root reattachment leaves the split unchanged. Put
$B(x,v,h)=C(x,v)+C(v,h)-C(x,h)$. Transitivity gives $B\in\{0,1\}$,
so the drop $B(x,v,h)-B(y,v,k)$ is at most one.

For the move description and the rank-swap normal form we use
[Collienne, Whidden and Gavryushkin, Ranked Subtree Prune and Regraft, Theorems 2 and 10](https://doi.org/10.1007/s11538-023-01244-2).
There exists a shortest RSPR path with all swaps of consecutive
nonadjacent ranks first, followed by HSPR moves. In scoring the
reranked tree the order stays fixed on indices. Each physical vertex
uses its new index.

## Why the swaps cannot close the gap faster

The source $S$ has a set $V$ of side cherries. At each $v\in V$ the
vertices $v,v+1$ are siblings with parent $v-1$. The other internal
vertices form the spine in increasing index order. Equivalently, the
parent of every nonroot internal $x$ is $x-1-[x-1\in V]$. Members of
$V$ are at least two apart.

Use two consecutive index intervals $[f,L)$ and $[L,N)$ called the
upper and lower rows. Only these last two rows are relevant. Here
are the hypotheses verified in `validate`.

1. All cherries in $V$ have $f<v<N-2$. None belongs to
   $[L-10,L+2)$. We have $z(L-1)<z(L)$.
2. Within either row $z$ decreases with index, except at some pairs
   $v,v+1$ with $v\in V$. Call $v$ **exceptional** if $z(v)<z(v+1)$
   and **ordinary** otherwise. All comparisons at distance at least
   two decrease. Testing distances two and three suffices by addition.
   If $v,v+2\in V$, the latter is exceptional.
3. Both leaves of $v\in V$ precede $v$ in $z$. If $v$ is exceptional,
   at least one precedes $v+2$, and any leaf of $v+1$ precedes $v$.
   If $v$ is ordinary, at least one of its leaves precedes $v+1$.

Consider a legal reranking. Spine vertices keep their relative order
and can move only to the left (smaller indices). Every spine vertex
originally before a side cherry is its ancestor. Hence inversions
always have a side cherry as their originally earlier member. The
prefix strictly before the first side cherry stays fixed.

For a physical cherry originally at $v$ write $r$ for the number of
originally later spine vertices now before it, $e$ for the number of
later side cherries now before it, and $l$ for the number of earlier
side cherries now after it. Its displacement to the right is
$d=r+e-l$. We pay for score losses with distinct inversions.

### Losses inside the rows

Count internal edges scoring zero after reranking within the rows.
Such an edge can only have parent index $v$ and child index $v+1$
at an exceptional pair. Charge this unit to the original cherry $v$.
It receives at most one charge, and none if any cherry now occupies
index $v$. The original internal edges within the rows all score one,
because the exceptional pairs were siblings. Edges outside the rows
and the edge entering $f$ are fixed.

For now count leaf losses only for vertices remaining in their row.
A spine vertex moving left cannot lose a point, even on the single
exceptional step from $v+1$ to $v$, by hypothesis 3. A cherry moving
left cannot land one step back across an exception because of spacing.
A stationary cherry pays nothing. A left mover can pay its possible
internal charge with one of its $l$ inversions.

A right mover owes at most $\min(d,3)$ for leaves and charge combined.
At an exceptional pair its leaf loss is zero for $d=1$, at most one
for $d=2$, and at most two thereafter. An ordinary cherry has no
charge and loses at most one leaf point for $d=1$. These bounds also
hold for the subtotal if the cherry changes rows, since we defer those
leaf losses. Use its $r$ spine inversions first. These suffice if
$e=0$ or $r\ge3$.

For $e>0$, each passing cherry follows all spine vertices originally
between it and $v$. Those vertices therefore count toward $r$.
By spacing, $1\le e\le r$. The two remaining cases explain why
neighboring gaps can be used.

* If $r=1$, the sole passer is $c=v+2$. Only $d=2$ might require
  another unit. Then $v$ ends in slot $c$.
* If $r=2$, only $d\ge3$ matters. For $d=3$, if $v+2\in V$,
  then $z(v+2)<z(v+3)$. An exceptional $v$ therefore still keeps
  one leaf point, and an ordinary $v$ has no charge. Two units suffice.
  Otherwise the only possible passer is $c=v+3$, and $v$ ends in
  slot $c$. For $d=4$ both possible passers are needed. They must
  be $v+2,v+4$, so $v$ ends in the slot of $c=v+4$.

Whenever the argument needs one more unit, the inversion $(v,c)$
is available. Slot $c$ holds a cherry, so the original $c$ has no
internal charge. In particular, if $c$ moved left it has no use for
this inversion. If it moved right it uses spine inversions or an
inversion with a still later cherry. This prevents double counting.

### Crossings of the row boundary

Let $k$ upper-row vertices finish in the lower row. All are side
cherries, and exactly $k$ lower-row vertices move up. The deferred
leaf losses are at most $4k$. Initially there is just one internal
edge across the boundary, from $L-1$ to $L$, and it scores zero.
Afterwards at most one spine edge crosses. Crossing edges to side
cherries can end at one of the $k$ displaced upper cherries, or at
an original lower cherry whose spine parent moved up. There are at
most $k$ such parents, each with at most one side cherry. Thus the
net additional internal loss is at most $2k$, including when $k=0$.

Each displaced upper cherry has passed at least the last ten upper
spine vertices. They all stay above the boundary and originally
followed the cherry. At most three of those spine inversions were
needed inside the rows. The remaining ones cover the $6k$ bound.

This proves $A(S)-A(U)\le s$ after any prefix of $s$ swaps ending at
$U$, since adjacent swaps create at most $s$ inversions. The HSPR
suffix to $T$ needs at least $A(U)-A(T)$ moves. Hence the score
gap $A(S)-A(T)$ is a lower bound in both graphs.

## Construction of the finite pairs

For comparison use [TheBeems, #384](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/384)
and the caterpillar analysis of
[lucasfreund2-cmd, desk 4346](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/5136455d2dd10d1a3679279eb22069771c74a564/evidence/ranked-spr-hspr-diameter/lucasfreund2-cmd-2).
With binomial coefficients outside their natural range set to zero, write

$$
 P(h,j)=\sum_{i=0}^j\binom hi,\quad Z(s)=\max_{0\le j\le s}P(s-j,j),
 \qquad K(t)=1+\sum_{s=0}^{t-2}Z(s).
$$

The array `A` in the code stores $P$. Start with the same optimal
caterpillar seed as #606. An ordinary target branch $B(h,j)$ is empty
if $h=0$ or $j=0$. Otherwise its auxiliary order visits its root at
height $h$, then $B(h-1,j-1)$, then $B(h-1,j)$. Nonempty subbranches
are its internal children. It has $P(h,j)-1$ internal vertices.

The distinguished chain starts at height $m$ and width $w=t-m$.
At height $h$ and current width $j$ a forward step contributes
$B(h-1,j-1)$ after the chain vertex, before continuing at height
$h-1$. A backward step contributes $B(h,j-1)$ as a child of that
vertex but puts the branch at the front of the auxiliary order,
decreasing the continuing width by one. Backward branches are thus
visited in increasing height order. The recursion `spine` maximizes
the seed size with these two choices. The program checks its size
against $K(t)$ separately. The finite distance certificates use
the actual trees and do not require optimality of this seed.

### Editing the ordinary branches

Number original bottom (height-one) vertices from zero in auxiliary
order. At each split with both children present let $b$ be the first
bottom position in the right child. The left child ends at $b-1$.
The recursive `select` processes left child, split, right child.
Here are the marks used by the generator.

* If $j\ge4$ and $2\le h\le j+1$, select $b-1$ unless $b-2$
  already carries mark 1. Write mark 1 for $j=4$ and mark 2 for
  $j>4$. Both subdivide the incoming target edge of the marked
  vertex $a$ with a new bottom vertex $v$, immediately preceding
  $a$ in auxiliary order. The distinction allows a selected gap of
  greater width to be followed immediately by another selected gap.
* For $j=5$ and $5\le h\le7$, clear the subdivision at $b-3$ and
  write mark 3 at $b-2$. The left child ends with a $B(2,4)$ whose
  root is $a$ and whose bottom positions are $b-2,b-1$. Replace
  that branch by a new height-two vertex $v$ with two internal
  children, a fresh bottom vertex and the old branch rooted at $a$,
  in that auxiliary order. Relative to the single subdivision that
  was removed, this gains one more leaf.
* For $j=4$ and $h\ge6$, mark 4 at $b-2$ makes that existing vertex
  an ordinary side cherry by giving its spine child to its parent.
  This leaves the vertex count unchanged.

Assign indices by decreasing height. Within a height, group every
inserted pair $(v,a)$ as one block. Reverse the auxiliary sequence of
blocks, preserving the order inside each block, so $a=v+1$.
All newly paired $v$ are exceptional side cherries in $S$. The
extra bottom vertex under the mark-3 target parent is a singleton
block on the bottom row. Unpaired vertices other than mark 4 stay
on the spine. The construction of $S$ now follows the parent formula
above, regardless of the target topology.

### Labelling, checking and replaying

Each internal vertex $x$ has slots $2x,2x+1$. Place the internal
children of $S$ in increasing index order before any leaves. Assign
leaf labels $1,\ldots,n$ by increasing free source slot. The permutation
$F$ maps each source slot to the target slot of its child. It fully
specifies the other labelled tree. In the target, internal children
occupy the first available slots.

Scan vertices in auxiliary order. Match each required source leaf
slot to the oldest available target leaf slot. Make one leaf of an
exceptional cherry due at $v+2$ and one of an ordinary cherry at
$v+1$. A leaf of the spine sibling of an exceptional cherry is due
at the cherry. Other leaves are due at their own parent. At each
vertex process demands before adding its free target slots. Start
with $w+1$ minus the number of backward steps in placeholder slots,
replacing them by the final unused target slots in order.
Place each leaf immediately after its target parent in the auxiliary
order, breaking ties by target slot. Its net contribution to the gap
is one exactly when its target parent precedes its source parent.

The verifier checks that $z$ permutes the internal positions, $F$
is bijective, and all target parents of internal vertices are strictly
older. The source formula uses each nonroot internal child once.
Thus both trees are binary with the stated labels and root. The
program checks the full score difference and all swap hypotheses
on the final arrays, independently of the choices used to build them.

For replay, name each nonroot vertex by its target slot. Let $F$
now send current slots to these names and let $G$ be its inverse.
Fix the children of $v=N-1,\ldots,1$ in that order. Initially on
its turn $v$ is still at source slot $r=2v-2-[v-1\in V]$. Moves
at younger ranks change only the moving vertex and younger children.
For each missing name $y$ of the desired pair, find $k=G[y]$ and
choose a slot $i$ at $v$ holding an unwanted child $x$. Put $p=F[r]$,
the name of $v$. The update is

$$
 (F[r],F[k],F[i])\gets(x,p,y),\qquad
 (G[x],G[p],G[y])\gets(r,k,i).
$$

The new incoming slot is $k$. The parents of $r,k$ are checked to
be older than $v$. The desired child is younger by the target check.
Its edge therefore spans the rank of $v$ and lies outside its subtree.
The three slots are distinct, including when the older parents coincide.
This promotes $x$ and regrafts its sibling beside $y$. The verifier
checks each completed pair and finally the root. Later turns change
only slots at older parents, so all matches persist up to sibling order.

The two bits starting at bit $2v$ of `CODES[t]` choose the preferred
outgoing slot and the first desired child. These choices were found
by trying orientations near the root. Their only role is to select
a path. Its checked length equals the score gap, proving both exact
distances. This is a score-plus-path certificate for human review
in place of an infeasible whole-graph BFS at these sizes.

## Asymptotic capacity

Use just $B(m,w)$ with $m+w=t$ and $w$ nearest to $t/(\phi+2)$,
where $\phi=(1+\sqrt5)/2$. Its seed has $P(m,w)$ leaves. Use the
same height and index convention. For large $t$ each of the last
two rows has many vertices. The first bottom vertex in auxiliary
order is the youngest internal vertex in the seed. It needs two
source leaves and every other vertex needs one.

Start with $w+1$ placeholders. In the unedited tree the queue just
before a branch of width $j$ contains $j$ slots, plus one if the
youngest vertex has not yet been visited. A two-child root consumes
one net slot and a one-child root consumes zero. Each complete
nonempty branch adds one net slot, less one if it contains the
youngest vertex, by counting its target leaf slots. These facts
give the stated entry counts recursively, including when the left
child is empty. There is enough for each demand.

### A finite check of reusable branches

Take all disjoint height-12 branches of widths $4\le j\le28$.
Leave unedited any that intersect the first $w+2$ internal positions
in auxiliary order, contain the youngest vertex, or touch the first
or last twelve original vertices of either bottom row in row order.
This discards $O(t)$ branches of bounded size. It keeps edits away
from the row boundaries, with all placeholders already consumed.
In each remaining branch use `select` independently, erase any mark
at its first bottom vertex, and ignore mark 4. In particular there
are only exceptional side cherries for this proof.

The function `tile(12,j)` constructs the local auxiliary list, the
free target slot counts and the two row subsequences. At a bottom
subdivision the new parent has one free slot and its child has two.
At the upper insertion the new parent has none and its extra bottom
child has two. An old nonbottom vertex has one free slot precisely
at width one. These are exactly the entries of `supply`.

Each pair starts at a position $i$ of its row subsequence in auxiliary
order. The code checks that the pair has a preceding and a following
block in that row. The first vertex of the preceding block is index
$v+2$. The spine vertex of the following block is $v-1$, the common
parent in $S$. Consequently no demand adjustment leaves the branch.
Start with one source leaf per vertex. For each inserted pair:

1. Add one demand at the start of the preceding block for the early
   leaf of $v$. Its other demand remains at $v$.
2. Move any demand of $a=v+1$ to $v$.
3. Remove one demand at the spine vertex of the following block.

The row scan processes the preceding pair first, so step 2 moves
zero if $a$ has already lost its leaf. Later early demands are
added directly at their deadlines. This implements both leaf
comparisons of the swap proof. Starting with $j$ available slots,
the program checks every demand before the corresponding supply
and an exit count of $j+1$. Thus each edited branch can replace
the original without changing the outside counts. The initial
unmodified part guarantees genuine earlier slots for all reservations.

The row reversal gives exactly the exceptional comparisons required,
including when pairs touch. The unedited boundary from the earliest
height-two vertex to the latest bottom vertex scores zero in $S$.
Within each height every internal edge of $S$ scores one, since the
exceptional pairs are siblings. Only the $m-1$ height boundaries
can lose internal points. Every internal target edge goes forward
in auxiliary order. At most $w+1$ leaf points are lost to the
placeholders, giving total deficit at most $m-1+w+1=t$. The swap
proof applies even to rerankings spanning both edited rows.

### Limiting count

Write $M_j$ for the increase in internal vertices of a checked branch,
which is also the increase in leaves. The code subtracts $P(12,j)-1$
from the local list length. For example $M_4=3$, $M_5=32$,
$M_6=149$ and $M_{15}=2046$. A path down to the root of such a
branch has $m-12$ steps, exactly $w-j$ of them left turns. Each
such path exists because its final width is positive. The number
of available branches is therefore $\binom{m-12}{w-j}$ before exclusions.

Let $\rho=1/\phi$. We have $w/m\to\rho^2$ and $(m-w)/m\to\rho$.
For each fixed $j$,

$$
 \frac{\binom{m-12}{w-j}}{P(m,w)}\longrightarrow \rho^{14+j}.
$$

Indeed cancellation against $\binom mw$ gives limiting ratio
$(\rho^2)^j\rho^{12-j}$, also for $j>12$ by using reciprocal
products. The successive downward binomial ratios starting at
$w$ tend to $\rho$ for fixed offsets and are uniformly bounded
away from one for large $t$. Thus $P(m,w)/\binom mw\to
1/(1-\rho)$ by geometric domination, and $1-\rho=\rho^2$.

By the leading asymptotics in #384, $P(m,w)\sim Z(t)\sim K(t)$
for this rounding. The maximizer differs from the rounded width by
a bounded amount, with limiting ratio one. The excluded $O(t)$
edits are negligible. Hence the lower limit of the leaf count
divided by $K(t)$ is at least

$$
 1+\sum_{j=4}^{28} M_j\rho^{14+j}>1+\frac{1176}{10000}.
$$

The last comparison in `asymptotic_check` uses exact fractions,
substituting $r=618033988/10^9$ and checking $r^2+r<1$. The
coefficients are nonnegative. This proves the eventual multiplier
without specifying a numerical cutoff.

## Finite consequences

In either graph, align the two youngest cherries by at most two
HSPR moves, one per missing leaf. Contract the common cherry.
A path between the contracted trees lifts by replacing the contracted
leaf with that cherry. Higher ranks all shift together and consecutive
nonadjacent swaps remain legal. Thus $\Delta(k+1)\le\Delta(k)+2$.
Working backwards extends each endpoint lower bound $2n-2-t$ to
$2k-2-t$ for every $2\le k\le n$, also in the asymptotic argument.

In each row $K(t)<n\le K(t+1)$. Thus for $K(t)<k\le n$ the
single-score caterpillar ceiling is $2k-3-t$. The improvement
intervals are disjoint and their lengths sum to the total reported
above. Only the last row supplies the default JSON.

| Deficit | K(t) | Extra leaves | Side cherries | Leaves | Exact pair distance in both graphs |
|---:|---:|---:|---:|---:|---:|
| 13 | 277 | 3 | 6 | 280 | 545 |
| 14 | 440 | 6 | 12 | 446 | 876 |
| 15 | 696 | 9 | 19 | 705 | 1,393 |
| 16 | 1,082 | 12 | 27 | 1,094 | 2,170 |
| 17 | 1,720 | 38 | 60 | 1,758 | 3,497 |
| 18 | 2,744 | 67 | 101 | 2,811 | 5,602 |
| 19 | 4,330 | 99 | 151 | 4,429 | 8,837 |
| 20 | 6,840 | 248 | 317 | 7,088 | 14,154 |
| 21 | 10,936 | 429 | 533 | 11,365 | 22,707 |
| 22 | 17,412 | 645 | 809 | 18,057 | 36,090 |
| 23 | 27,361 | 899 | 1,156 | 28,260 | 56,495 |
| 24 | 43,745 | 1,863 | 2,221 | 45,608 | 91,190 |
| 25 | 70,078 | 3,081 | 3,633 | 73,159 | 146,291 |
| 26 | 111,304 | 4,594 | 5,475 | 115,898 | 231,768 |
| 27 | 176,840 | 9,332 | 10,500 | 186,172 | 372,315 |
| 28 | 283,602 | 15,583 | 17,367 | 299,185 | 598,340 |
| 29 | 453,368 | 23,686 | 26,602 | 477,054 | 954,077 |
| 30 | 717,318 | 34,027 | 38,841 | 751,345 | 1,502,658 |
| 31 | 1,149,228 | 64,328 | 71,066 | 1,213,556 | 2,427,079 |
| 32 | 1,845,088 | 104,970 | 115,530 | 1,950,058 | 3,900,082 |
| 33 | 2,942,878 | 158,627 | 175,998 | 3,101,505 | 6,202,975 |
| 34 | 4,687,314 | 300,042 | 323,302 | 4,987,356 | 9,974,676 |
| 35 | 7,529,540 | 495,114 | 531,074 | 8,024,654 | 16,049,271 |
| 36 | 12,069,926 | 760,021 | 819,985 | 12,829,947 | 25,659,856 |

## Reproduction and checks

Run `python3 -I run.py` using Python 3.12. To reproduce another row
use, for instance, `python3 -I run.py --deficit 34`. The optional
`--witness` for deficits 13 through 20 prints the side-cherry mask
(with a zero sentinel), internal order positions and slot permutation.
For every size these same arrays are returned by `generate` as
`special`, `z` and `F`. The default SHA-256 of their concatenation
in that order, with mask bytes and little-endian signed 32-bit integers,
is `0f3c94f1cf60fee963977526e59e53942d5237dc0b2b85b7f5d7414df26c831c`.
The hash identifies the pair before replay. All counts use Python
integers, slot and position entries are bounded by $2N$ with a
signed storage check, and the rational inequality uses `Fraction`.
The error radius is zero. Disabled assertions cause an immediate
nonzero exit.

The staged default program ran in 30.90 seconds wall time with
only `run.py` mounted read-only in the offline one-core Docker
image `lts-biology-run:ba0c7bb96b07`. A separate replay under the
same limits reported a cgroup peak of 251,027,456 bytes, below
240 MiB. Both `-O` and `-OO` returned status 1. All smaller rows
were replayed with Python 3.12.

Additional development checks, separate from the submitted verifier:

* A second implementation in C++ decoded the labels and replayed
  the slot choices with explicit parent arrays at deficits 13, 21,
  34 and 36. It checked the rank inequalities, unit score drop
  at every move and final parent equality. At deficit 36 the
  endpoint scores were 25,659,866 and 10.
* For a single row of 4 through 13 internal positions, an exhaustive
  check tried all placements of ordinary and exceptional side cherries
  satisfying the spacing and endpoint conditions with a fixed first
  spine position. It placed each leaf as late as its required comparison
  allowed. Across 1,428 patterns and 1,073,990 legal rerankings
  the score drop never exceeded the inversion count. The general
  argument above handles arbitrary sizes and two rows.

## Prior work

The generator and slot replay adapt
[#606 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/606),
which extended the side-cherry argument of
[#582 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/582).
The earlier HSPR extension in
[#465 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/465)
built on [TheBeems, #434](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/434),
which gives the Fibonacci capacity for unrestricted HSPR ascent
scores and illustrates the obstruction from swaps. The binomial
and caterpillar results and the original ascent score are cited above.

For the related RNNI metric see Collienne–Gavryushkin (2021),
[Computing nearest neighbour interchange distances between ranked phylogenetic trees](https://doi.org/10.1007/s00285-021-01567-5).
The RSPR normal form used here is from the joint paper with Whidden
cited in the move argument.
