# Exact ranked SPR distances at every size in a Fibonacci range

For every integer $t\ge2$ we give an integer $M_t$ satisfying both bounds

$$
M_t\ge\frac{5335}{10000}F_{t+1},\qquad
M_t\ge\frac{193}{500}\phi^t,
\quad \phi=(1+\sqrt5)/2.
$$

For **every integer $t\le n\le M_t$**, we construct a labelled pair on
exactly $n$ leaves with

$$
d_{\rm RSPR}=d_{\rm HSPR}=2n-2-t.
$$

The same HSPR path is shortest in both graphs. We use $F_0=0,F_1=1$
and $F_{k+2}=F_{k+1}+F_k$. Both diameters are at least $2n-2-t$
for $2\le n\le M_t$. Indeed for $n<t$ apply the theorem with deficit
$n$, giving distance $n-2$. No exact diameter is asserted.

The singleton interval in claim.json is the **exact HSPR distance** of
the following pair, specified by the grammar and the leaf matching below.

$$
t=1915,\qquad n=5\cdot10^{399}+958,\qquad d=10^{400}-1.
$$

Here $n>2t-2$ gives $d>\lfloor3(n-2)/2\rfloor$. The program verifies
this particular cut through the grammar, including the counts on both
sides of the cut. The certificate is compressed and requires review of
the induction. It does not enumerate the graph or expand this pair.

[#671 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/671)
gave $3\phi^t/8$ from $t=38$ and exact distances at the constructed
endpoints. Here the coefficient increases from 0.375 to 0.386, the
threshold falls to the minimum feasible budget of the score, and a
truncation argument supplies matching upper certificates throughout
the stated intervals. The changes include unequal initial height and
width, composition over whole binary subtrees and a way to complete
a partially consumed block without paying another unit of deficit.

| Deficit | $M_t$ | Exact distance at $M_t$ |
|---:|---:|---:|
| 24 | 40,144 | 80,262 |
| 38 | 34,484,968 | 68,969,896 |
| 39 | 56,113,238 | 112,226,435 |
| 40 | 91,650,965 | 183,301,888 |
| 50 | 10,932,479,509 | 21,864,958,966 |
| 76 | 2,954,949,512,642,468 | 5,909,899,025,284,858 |

At deficit 39 the endpoint in #671 was 53,179,833. Thus there are
2,933,405 further consecutive leaf counts beyond that endpoint here.

## Scope of the result

[TheBeems #434](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/434)
gives $F_{t+1}$ as the unrestricted capacity at deficit $t$ of a single
ascent score. Even a reranking-dependent order must handle the empty swap
prefix. The single-order gap there cannot give a larger exponential base.
More generally [woud420, desk 2607](https://github.com/woud420/left-to-solve-biology/blob/7d6731b1f928317c9c6e0129135820e3b3dba014/evidence/ranked-spr-hspr-diameter/woud420-10/README.md)
derives $\Delta(n)\le 2n-\log_\phi n+O(\log\log n)$ using the local bound of
[desk 2569](https://github.com/woud420/left-to-solve-biology/blob/6aa03bc4dc8b29946a39cacf83f9a8b909ed9c68/evidence/ranked-spr-hspr-diameter/woud420-9/README.md).
That estimate rules out every fixed base $a>\phi$, since $n$ of
order $a^t$ would require $t\ge t\log_\phi a-O(\log t)$.
Neither external estimate is needed for our certificates. The general
diameter upper bound and the exact large diameters remain open to improvement.

## A pair of trees from an ordered list of blocks

Write $N=n-1$. Use internal indices $0,\ldots,N-1$ with ranks $N-i$.
Leaves have rank zero. Use rows of heights $m,m-1,\ldots,1$, oldest
first. A branch of height $h$ can be empty, meaning one target leaf slot.
Otherwise it has a block of $b-1$ vertices and $b$ ordered branches at
height $h-1$, for even $b\ge2$. At height zero only empty is possible.

* A singleton ($b=2$) has two target branches. Visit it, then its branches.
* In a comb ($b=2q+2$, $q\ge1$), the **index order** is
  $v_1,x_1,\ldots,v_q,x_q,y$ with consecutive indices.
  Set $v_{q+1}=y$. The target children of $v_i$ are $v_{i+1},x_i$.
  Visit all the $v_i$ in order, then $y,x_q,\ldots,x_1$. At each of
  these last $q+1$ vertices visit its next two branches before going on.

At each height give the blocks indices in reverse order of visit, keeping
the indicated order inside each block. The target $T$ has strictly
increasing indices towards the leaves. Call the set of all $v_i$ positions
$V$. In the source $S$ the parent of internal $j>0$ is

$$
 S[j]=j-1-[j-1\in V].
$$

Thus the vertices outside $V$ form a spine in index order. The $v_i$
are side cherries, each a sibling of its $x_i$. In a comb, $x_i$ for
$i<q$ has internal children $v_{i+1},x_{i+1}$, and $x_q$ has just $y$.
Unused child slots are for leaves. Every row begins and ends in singletons
in the constructions below, and the youngest vertex is a singleton.
The order of internal visits gives the internal part of an auxiliary
order $z$. Insert each leaf immediately after its target parent, breaking
ties by leaf label.

## Matching leaves and closing cycles at the same time

Use positive integers $m,w$ with $m+w=t$. The last branch
at each step from the root gives a distinguished chain of singletons
reaching height one. Each chain vertex is the last visit of its height.
When combs are present the penultimate visit of each row
below the binary cap is also a singleton. The sections on size below enforce these
and the other boundary conditions.

Take the two copies of each internal index, directing source edges up
and target edges down. Suppress each leaf into an arc from its target
parent to its source parent. At each nonroot index add one cross arc
from source to target. Identify the two roots. Each vertex now has
indegree and outdegree two. We give a color to each arc so that each
color entering a vertex leaves it exactly once. This is the reversal
of the graph used in [woud420 #298](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298).

Use $w$ ordinary colors $0,\ldots,w-1$ and $m$ row colors
$R_h=w+h-1$. At the first visit of row $h>1$ its source spine input
from row $h-1$ has color $R_h$. We must send that color out of row
$h-1$ at the end. At the first visit of row 1, the youngest vertex
has an extra source leaf taking the place of this spine input. Give
that demand a separate placeholder of color $R_1$.

Maintain an ordered pool of available target leaf slots, initially
just one placeholder for each ordinary color in increasing order.
A demand takes the oldest available entry unless a particular color
is specified. Give successive demands leaf labels $1,\ldots,n$.
A real entry matches that leaf to the indicated target slot. For a
placeholder remember the source leaf until the end, when it takes the
remaining target slot of that same color. An empty branch adds its
slot, carrying its incoming target color, to the pool on traversal.

### Ordinary blocks

In each row the spine input passes through all ordinary spine vertices
unchanged. A comb also leaves a second source wire, from its $v_1$,
for the next block visited on that row. Call this wire a pending bit.
It replaces one leaf demand there. All source leaf demands of a block
are taken before traversing any of it. At the youngest singleton take
the extra $R_1$ demand first.

For a non-chain singleton use the pending wire if present, otherwise
take one demand. Send this color across and into the first target branch.
The incoming target color $P$ goes into the second. Clear the bit.

For a comb take the following inputs, in order.

1. At $y$ use the pending wire or take a demand. At $x_q$ take one demand.
   Send both inputs across at their respective vertices.
2. At each $v_i$ in increasing order take two demands. Send the first
   along its source edge and the second across at $v_i$. The first
   demand at $v_1$ becomes the new pending wire. For $i>1$ the first
   goes across at $x_{i-1}$ after traversing the source edge.
3. On the target side $v_i$ sends its cross color to $v_{i+1}$ and its
   incoming target color to $x_i$. Each of $y,x_q,\ldots,x_1$ sends
   its cross color to its first branch and its incoming target color
   to its second.

Thus all colors used at entry, including $P$ and any old bit, occur once
among the branch colors and the new bit. The spine color is separate.
In particular $P$ goes to the last branch. Inductively $P$ is available
in the pool at return, since it reaches the last empty slot with no
intervening use after that slot. This also holds for an ordinary chain
with an empty first branch at each step. The program's `route` implements
these local bijections and `check_routes` tests them on distinct symbols
with either input bit at every required arity.

### Distinguished chain

At the root, send $R_m$ into the first target branch and one ordinary
demand into the continuation. At each subsequent chain vertex at height
$h$ there is no pending wire at that height. Demand specifically
$R_{h+1}$ and send it up the source spine into the next row. It is
available because the previous chain vertex sent it into the first
branch, which just returned. Send $R_h$ across into the first branch.
Pass the incoming target color down the continuation, using a leaf
slot at the bottom. In particular the first branch may itself be empty.

For clarity, the invariant is conservation of distinct colors on the
open ends. Start with the $w$ placeholders, the $m-1$ boundary inputs
and the reserved $R_1$. Treat a boundary output as retired when
connected back to its input. Visiting a block replaces its inputs by
a permutation on new ends, leaving all other ends alone. An ordinary
branch cannot use a color reserved on another end. At termination every
row bit is clear, all boundary colors have closed, and the remaining
colors are exactly the $w+1$ placeholder colors, each once.
The size constructions below spend all placeholders before any comb.
Thus every source leaf of a comb uses a real earlier slot.

After closing the placeholders, each of the $t$ colors has a nonempty
balanced subgraph, hence a directed cycle. The two root colors are
distinct, so at least $t-2$ arc-disjoint cycles avoid the root. This
argument needs no assumption about connectivity of a color.

## An explicit shortest path by following colors

We specialize the cycle-packing idea of #298. The following observation
gives deterministic moves for these pairs, with no search, even at
a rank with a shared child.

Put the order $z$ around a circle. Both copies of an index have the
same position. Give each directed tree edge its strictly positive
clockwise length, using the two edges through a leaf for its arc.
Give a cross arc length zero. Take the circumference to be one.
The total length is the number of crossings of the cut just before
the first position, since all positions are balanced. Indeed the sum of endpoint positions
minus starting positions cancels, leaving just the added full turns. For each nonroot
identifier $x$ the two edge contributions to this count are

$$
 [x<_z T[x]]+1-[x<_z S[x]].
$$

Thus the sum is $2N-A_z(S)+A_z(T)\le t$ by the score count below.
Every color has at least one cycle, and each cycle has strictly
positive integer length because cross arcs alone cannot cycle.
There are $t$ colors. Consequently each color is a single cycle of
length **exactly one**. This is also a useful sufficient criterion
for other pairs with balanced colorings.

Align the youngest cherry and contract, iterating to two leaves.
Keep the color cycles on the remaining graph. A current leaf stands
for a positive-length directed path from its target parent copy to
its source parent copy. Bypassing removed vertices concatenates these
paths and the intervening arcs, preserving lengths.

At rank vertex $v$, put $a=S[v]$, $b=T[v]$. Let $s$ be the color
going to the source parent, $p$ the color coming from the target
parent, and $c$ the cross color. The two source children have colors
$s,c$, the two target children $p,c$. Here $s\ne c$ and $p\ne c$.
A shared child goes from the target copy of $v$ to the source copy
at the same position with positive length, hence at least one turn.
The rest of that cycle must have length zero. Only the cross arc
can close it. Thus a shared child has color $c$ and there can be
at most one.

* With disjoint cherries, promote the source child of color $s$
  and graft at the target child of color $c$. Then promote the
  original source child of color $c$ and graft at the target child
  of color $p$. Contract the now common cherry to a leaf named $v$.
  The first promotion extends the path of color $s$ to $a$.
  The first graft site is the new parent edge of $v$ before the
  second move, so the second promotion joins the two $c$ paths via
  the cross arc. The contracted leaf extends the $p$ path from $b$
  through the second graft site. These bypasses keep all cycles.
  In fact $s=p$ is impossible
  here. A unit cycle visiting both copies at one position needs
  a zero-length connection between them, which can only be the cross
  arc, already colored $c$.
* With a shared child, promote the source child of color $s$ and
  graft at the missing target child of color $p$. Contract as above.
  The same $s,p$ bypasses remain, and exactly the cycle of color $c$
  disappears.

At a disjoint turn the first move promotes one old child and
places the other with the requested $c$ child. Hence the second
requested leaf is still outside that cherry. Each graft uses a leaf
outside the current cherry whose parent is older
than $v$. These operations lift to the full trees by retaining aligned
cherries as subtrees. Equivalently in decreasing index order, give a
finished vertex the target edge color and use it as a child in later
steps. Only younger vertices and their children have had their incoming
edges changed before a turn. The two leaves at the root at termination
carry the two surviving colors. Consequently exactly $t-2$ of the
$n-2$ turns cost one move, the rest two. The HSPR upper bound is

$$
 2(n-2)-(t-2)=2n-2-t.
$$

## Lower bound, including all rank swaps

We use [Collienne, Whidden and Gavryushkin, Theorems 2 and 10](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/).
For an order $z$ put $C(x,y)=[z(x)<z(y)]$ and
$A_z(U)=\sum_{x\ne0} C(x,U[x])$ for parent map $U$.
In a nontrivial HSPR move at $v$ promote a child $x$ to $a=U[v]$
and regraft $v$ with the other child on the rank-spanning edge from
$b=U[y]$ to $y$. The new parents of $x,v,y$ are $a,b,v$.
Reattachment above the root at root rank has no effect. By transitivity
$B(x,v,a)=C(x,v)+C(v,a)-C(x,a)$ is zero or one. The drop in the
score of #298 is $B(x,v,a)-B(y,v,b)\le1$.

In our order every target edge goes forward. Each source internal edge
within a row scores one. All source leaves except possibly the placeholder
matches score one. There are $m-1$ row boundaries, so

$$
 A_z(S)-A_z(T)\ge 2N-(m-1)-(w+1)=2N-t.
$$

By Theorem 10 some shortest RSPR path first swaps consecutive ranks
of nonadjacent internal vertices and then uses only HSPR. We use
the order-change argument of #644 with the five-position
guard of #671. On the suffix starting with the highest row containing a comb,
the first two and last five positions of each row in index order are
singletons. The first visit of a higher row precedes the last visit of
the row below, so the original source edge across each boundary scores
zero. All positions through the first vertex of the suffix are fixed.
If there are no combs no swap is possible.

Suppose $s$ swaps give $U$, naming vertices by their new rank indices.
A spine vertex is ancestor of every originally later internal vertex.
Spine vertices preserve order and move only left. Only side cherries
can move right. At the cut after $j$ let $f_j$ count vertices from
indices at most $j$ now beyond it. Just as many crossed left.
Give each right mover one unit per crossed cut. Their total
$\sum_j f_j$ is the sum of positive displacements, at most the final
inversion count, hence at most $s$. Indeed a positive displacement is
bounded by the number of originally later vertices now before that
vertex, counting distinct inversions.

For each $i<q$ in each comb with $f_{v_i}>0$, relocate the index
$v_i$ immediately before $x_i$ in the auxiliary order. Leave all
other comparisons among unmoved elements intact. Each relocation goes
later and its destination is unmoved. In this order $z'$ the target
can gain at most one point per relocation. A child moving later cannot
create a gain at a fixed parent, and $x_i$ still follows its relocated
parent. Charge one unit at $v_i$.

For source internal edges within one suffix row, only a parent at
a side position can have a zero, since all larger indices of the row
precede each spine position in $z'$. At $f_{v_i}=0$ a spine vertex
cannot occupy $v_i$, as it would have had to cross left from at
least $x_i$. A physical side cherry has no internal child.

* At a relocated $v_i$ the only possible zero child is now at $x_i$.
  A second unit at $v_i$ pays if $f_{v_i}\ge2$. When $f_{v_i}=1$
  the only possible spine parent there is the original $x_i$, since
  a later spine would have crossed together with $x_i$. Its internal
  child now at $x_i$ must come from beyond $x_i$, so $f_{x_i}\ge1$
  and we use this separate cut.
* At the final $v_q$ the only possible zero children are at $x_q,y$.
  If $f_{v_q}=1$ the original $x_q$ is the only possible spine
  there and has just one internal child. Otherwise the units at $v_q$
  suffice. The cuts after $x_q$ and $y$ remain free.

Within a row a move to an earlier block in index order only raises
the auxiliary position of a leaf's parent. All comb leaves precede
every position of their own block, including after the relocations,
since real slots came from previously visited target parents.
Singleton leaf comparisons are unchanged at fixed indices. A right mover ending in a later
block of the same row crossed both free cuts of its original comb,
paying for both of its leaves with its own units.

At a boundary $b$ let $k=f_{b-1}$. There is at most one crossing
spine edge after the swaps, covered by the original zero at that
boundary. Each crossing side edge either ends at a cherry crossing
right or has a parent crossing left from the right side. This uses
the singleton ends at the boundary. Each of the $k$ right crossings
can pay for two leaf losses and one such side edge. Each of the $k$
left crossings can pay for its leaf losses and its crossing side
children with **two** units in total, because these are disjoint
child slots. Counting an edge or a vertex at more than one boundary
only overestimates the loss. Thus $5k$ units suffice. Each right
crossing started before the five final singleton positions and has
its own units on those five cuts. They are disjoint across boundaries
and unused by the within-row charges. This proves

$$
 [A_z(S)-A_z(T)]-[A_{z'}(U)-A_{z'}(T)]\le s.
$$

Keep $z'$ fixed for the HSPR suffix. Its length plus $s$ is at
least $2N-t$. Together with the cycle bound and the inclusion of HSPR
moves in RSPR, this proves both equalities.

## Constructing many leaves

### Width and the small productions

For a branch at height $h$, width $j$ counts the pool of ordinary
available slots, including unused ordinary placeholders, plus the
pending bits on rows $1,\ldots,h$. Exclude the separate $R_1$ demand.
Width counts slots of any color in the pool. The distinguished chain
has the particular colors it needs by the routing proof.

If the current row bit is $a$, a singleton needs $1-a$ pool entries,
a comb needs $b-a$. Remove the top bit from the account while visiting
children. Every completed child adds exactly one unit to the width
available for the next child. An empty branch supplies one slot.
A singleton restores two units after debiting one. A comb restores
$b$ after debiting $b$, and leaves a new top bit. This proves the
net increase by induction. Thus child widths in order are

$$
 (j-1,j)\quad\text{or}\quad (j-b,j-b+1,\ldots,j-1).
$$

The initial debit must be feasible in actual pool entries. Equivalently
the first child width must cover all lower bits. A production feasible
for a given input mask at width $j$ works at that same width for any
subset of the mask. Missing bits are replaced by actual pool entries.
On overwriting a bit both runs agree there, and on untouched rows
the subset relation persists. The width changes identically. This
comparison concerns numerical feasibility. The actual matching uses
the actual bits, and its color invariant was proved separately.

The program's `small(h,j,r)` tabulates productions for an input
with the highest $r$ of the $h$ bits set. An entry indexed by $u$
gives a leaf count and a sequence of child exit states with the highest
$u$ bits set on exit from the production. An empty branch keeps the
mask and contributes one leaf. Otherwise try a singleton and then
even arities 4 through 18 in order, subject to the cash test. Start
the children with $\max(0,r-1)$ bits and compose their tables at the
listed widths. For a singleton require zero lower bits at exit.
For a comb allow up to six leading lower bits and add the top bit.
Maximize counts separately at each exit state. Throughout the code,
iterate dictionaries in insertion order and retain the first maximum.
The function `steps` composes consecutive widths from left to right,
caching common suffixes. The bound uses only attainable values.

The independent bit-mask evaluation `verify_small` checks the chosen
debits, child inputs, output and internal count. A block adds $b-1$
to the sum of its child internal counts. Hence its leaf count is the sum
of the child leaf counts. A call with no block contributes a single leaf.

### Binary pairs and the lower end of the interval

For $m\ge w\ge1$ use only singletons. Expand at positive height
whenever the width is positive. The number of leaves is

$$
B(m,w)=\sum_{i=0}^{w}\binom mi.
$$

This follows by Pascal's identity since the two child widths are
$w-1,w$ and the boundary counts at height or width zero are one.
Keep the all-first path of $w$ vertices and the all-last path of $m$
vertices. They meet just at the root, so together give $t-1$ vertices.
For any $n$ from $t$ to $B(m,w)$ keep also the first $n-t$ remaining
vertices in traversal order. This set is ancestor closed and every
retained width is unchanged. The first path spends all ordinary
placeholders. The last path supplies the distinguished chain. With
no combs the source has no possible swap and no row guards are needed.
This includes $m=w=1$, where both demands are at the root.

For $2\le t<24$, define $M_t$ as the maximum of $B(m,t-m)$ over
$\lceil t/2\rceil\le m<t$, choosing the largest $m$ on ties.

### The full construction for $t\ge24$

Write $l$ for a binary depth, $h=m-l$, $w=t-m$. Use

* $24\le t<96$ with $l=\min(\lfloor(t-1)/3\rfloor,14)$ and
  $m=\min(\lfloor(t+l-1)/2\rfloor,l+35)$.
* $t\ge96$ with $l=L=20$, $m=\lfloor t/2\rfloor$.

In both cases $h\ge2$, $w>l$, $w-1\ge h$ and $w\le m+h$.
These are checked in the finite range and immediate from the formulas
in the infinite range.

Start with $l$ full levels of singletons. Call this part the cap.
Number the positions below it by their binary words $k=0,\ldots,2^l-1$
in traversal order. At position $k$ the width is

$$
 j_k=w-l+\operatorname{popcount}(k).
$$

Indeed the first child costs one unit and the second costs zero.
Use a chain of $h$ singletons with empty first branches and a continuation
in each of the first five and last two positions. Each contributes $h+1$
leaves. The last of them continues the distinguished chain from the cap.
Each lower row now has the required five initial and two final singleton
visits. The cap itself has no combs. The first five positions start with
clear bits and need only positive width. The final two have widths
$w-1,w\ge h$, so their chains work for any input mask. At a chain
singleton of remaining height $g$ the width is at least $g$, and at most
$g-1$ lower bits are set. The empty first branch restores the width for
the continuation. This clears every bit by the end of the penultimate
chain.

All ordinary placeholders are spent before any comb. The first $l$
cap singletons spend $l$ of them. The first chain spends up to $h$
more and the second can spend any remainder since $w\le l+2h$.
New slots go behind unused placeholders. The separate row-one
placeholder is used on the first chain. For boundaries between rows
the first visit of the higher row precedes every visit of the next row,
giving the zero required by the swap argument.

For $24\le t<96$ use small productions at the interior positions.
Start with zero bits and carry the exit state of each position to
the next. Require the state to fit the next width. This also suffices
at intervening cap singletons. Between two positions, after returning
from the first one, any new cap singletons on the descent to the next
position have successive first-child widths at least the next width.
There are no cap bits. The last two chains accept the final state.

The function `segment(h,j,l,p,q,r)` handles a binary interval with
widths $j+\operatorname{popcount}(k)$ for local indices $k$, ignoring
the first $p$ and last $q$ positions. The initial call uses
$(h,w-l,l,5,2,0)$. A wholly skipped interval is the identity with
count zero. A single included position uses the small table.
Split any larger interval into halves with base widths $j,j+1$,
clipping the skipped ranges to the halves. For each input and output
maximize the sum over the common middle state, then maximize over
final states at the root. The function `certify` checks each selected
sum recursively down to `verify_small`. This works because the leading
bit mask is determined by its length. Define $M_t$ by adding $7(h+1)$
to the interior sum.

### The large productions

Let $A(h,d)$ be the number of leaves produced at width $j=h+d$,
$d\ge0$, for **any** input mask. At $H=28$ and $0\le d\le40$
use the largest entry of `small(H,H+d,H)`.
The all-ones input dominates every possible input. For $d>40$
use the empty branch. At $h>H$ take the larger of

$$
 A(h-1,d)+A(h-1,d+1),\qquad
 \sum_{i=d+1-b}^{d}A(h-1,i),\quad b=2\lfloor(d+1)/2\rfloor.
$$

The first choice is a singleton, preferred on ties. Use the second
only for $d\ge3$. It is a comb whose first child has width at
least $h-1$, so even all lower bits are allowed. Every later child
can likewise accept all bits. This explains why one integer per
state suffices above height 28. The function `levels` verifies
the first width and number of terms and computes the comb sum by
subtracting the omitted prefix from a running sum.

For $t\ge96$, write $e=t-2m$. The interior positions use these
productions with $d=e+\operatorname{popcount}(k)$. Every cap
descent has enough cash since even the first position has width
at least $h$. Define $M_t$ by summing the interior leaf counts
and adding $7(h+1)$. The function `counts` groups the $2^L$
positions by the number of ones and subtracts the seven exclusions.

## Cutting the construction to any requested size

We prove that all the intermediate counts are attainable. A cut
can leave pending wires on several rows. Retaining the full binary
cap after such a cut could require spending unavailable pool entries.
The following choice of retained vertices avoids that problem.

Fix the seven chains and just their ancestors in the cap. At distance
$k$ above the positions, for $1\le k<l$, the first five chains have
$1+\lfloor4/2^k\rfloor$ ancestors and the final two have one more,
distinct from these. At distance $l$ there is only the root. The
fixed vertices alone therefore give the leaf count

$$
 C=2+7h+\sum_{k=1}^{l-1}(2+\lfloor4/2^k\rfloor).
$$

Regard each other block, including any other cap singleton, as optional
with cost $b-1$ internal vertices. Optional vertices have no fixed
descendants. For $C\le n\le M_t$ take optional blocks in preorder,
parents before children, until the next cost exceeds the remaining
budget out of $n-C$, or there is nothing left to spend. Omit all
later optional blocks. A missing subtree is one empty branch.

If the remaining budget $r$ is positive, the first unaffordable block
is a comb. Replace it by an isolated block of cost $r$ for odd $r$,
or $r-1$ for even $r$, with all branches empty. An isolated block
of cost one is a singleton. Every larger odd cost is the prescribed
even arity minus one. The new initial debit is at most the old one.
When one vertex is still missing put a singleton with empty branches
in the first branch of the top vertex of the penultimate chain.

Here is the feasibility argument, including the effects of the cut.

1. Until the first omitted or shortened block the full construction
   applies. In any ordinary call, completed children add one unit
   each even when empty. Thus a shortened call with empty children
   also returns one net unit, regardless of the bit it leaves.
   Already debited ancestors need no further demands of their own.
2. All fixed cap vertices visited after the optional region starts
   and still to be entered lie on the all-last path to the final
   two positions. Indeed ancestors of the first five have all been
   entered. Only rows at heights at most $h$ can have pending bits.
   Any all-last cap vertex is entered at width $w$, because each
   earlier sibling returns one net unit. Its debit leaves $w-1\ge h$.
   No subsequent descent through optional cap levels is required.
3. The penultimate chain starts at width $w-1\ge h$. The optional
   extra singleton, when used, starts at width $w-2\ge h-1$ at
   height $h-1$. It is feasible for every lower mask, and supplies
   the same net increment as an empty branch. The rest of the chain
   clears all lower bits. Its visits still precede the distinguished
   chain and supply the required singletons. All first five chains,
   placeholder uses and boundary guards remain valid. Thus the proof
   of exact distance still applies.

For $t\le n\le C$ use the binary construction with height
$\max(m,w)$ and initial width $\min(m,w)$. The verifier checks
$t\le C\le B(\max(m,w),\min(m,w))$ for $24\le t<296$.
For $t\ge296$, $l=20$, so $C=7(m-20)+43=7m-97$
and $w=m$ or $m+1$. The binary count is at least $2^m$, by
monotonicity in height. At $m=148$ this exceeds $C$ and doubling
preserves the inequality. Also $C\ge2m+1\ge t$ there and thereafter.

### Checking a cut without expanding it

For an ordinary production its optional weight is leaf count minus
one. For an interval of $2^l$ positions with $p,q$ excluded at the
ends, sum the ordinary weights on the included positions. Add the
number of cap vertices whose whole interval of descendants is included.
At each $k=1,\ldots,l$ this adds

$$
 \max\{0,\lfloor(2^l-q)/2^k\rfloor-\lceil p/2^k\rceil\}.
$$

These are exactly the aligned subintervals of length $2^k$ inside
$[p,2^l-q)$. The code uses the certified middle states in the finite
case and binomial multiplicities in the large case. At the root it
checks that the resulting weight plus $C$ equals $M_t$.

For example the default cap has $m=957,w=958,l=20,h=937$
and $C=6602$. The optional budget is $5\cdot10^{399}-5644$.
The default cut needs no extra singleton.

The function `cut` descends only where the budget ends. At each
step it checks the decomposition into the cost at that node plus
the child weights. It skips a child only after accounting for its
entire weight. A fixed cap vertex costs zero in this calculation.
A whole skipped interval of excluded positions has weight zero.
At a partial block the code checks the smaller debit and accounts
for the last vertex separately. Induction on this descent verifies
the specified count. The same preorder rule in `events` expands the
pair using the computed ordinary budget and the extra-vertex flag.

## Uniform estimate without a large loss in the exponent

Write $G(h,d)=F_{2h+d+1}$. We claim for $h\ge128$, $d\ge0$,

$$
 A(h,d)\ge c_hG(h,d)-2^{h+d},\qquad
 c_h=\frac{5341}{10000}+\frac1{10000}(9/10)^{h-128}.
$$

The verifier checks $h=128$ for $0\le d\le200$ by integer arithmetic.
At $d=200$ already $2^{h+d}\ge G(h,d)$, so all larger $d$ follow
from the Fibonacci growth factor being at most two.

For the step to $h\ge129$ use $\phi>8/5$ and
$\phi^{k-2}\le F_k\le\phi^{k-1}$ for $k\ge1$, by induction from 1 and 2 using $\phi^2=1+\phi$.
In either of the following choices the excess error divided by $G$
is at most $2(7/8)^h$, which is at most
$c_{h-1}-c_h=(9/10)^{h-129}/100000$. The last comparison holds at
129 and persists by the ratio test.

* If $d\le h/2$, the singleton combines the two Fibonacci terms
  exactly. Its two absolute errors sum to $2^{h+d}+2^{h+d-1}$.
  The excess divided by $G$ is at most
  $2^{h+d-1}/\phi^{2h+d-1}=(\phi/2)(2/\phi^2)^h(2/\phi)^d$,
  bounded by $\big(2(5/8)^2\sqrt{5/4}\big)^h$, using $\phi/2<1$.
  The square of this base is $4(5/8)^5<(7/8)^2$.
* If $d>h/2$, the comb sum starts at 0 or 1. The sum of
  $F_{2h-1+i}$ through $i=d$ therefore lacks at most $F_{2h+1}$
  from $G$, by telescoping $F_j=F_{j+2}-F_{j+1}$. Its absolute errors sum to less than $2^{h+d}$.
  Since $c_{h-1}<1$, the normalized loss is at most
  $\phi^{1-d}\le2(\sqrt{5/8})^h\le2(7/8)^h$.

At $t=2(h+L)+e$ the sum of all cap Fibonacci terms is $F_{t+1}$
by repeated Fibonacci addition. After dropping seven positions at
least $999F_{t+1}/1000$ remains. Indeed each term is $F_{t-2L+i+1}$
for a fixed popcount $i$, so the inequality propagates by Fibonacci
addition from $t=296,297$, both checked. The full sum of absolute
errors is $2^{h+e}3^L\le F_{t+1}/100000$. Check the same two cases
and then increment $t$ by two, which doubles the left side and more
than doubles the right. Consequently the retained fraction is at least
$(5341/10000)(999/1000)-1/100000>5335/10000$.

The verifier checks the remaining cases $2\le t<296$ directly at
factor $5335/10000$. For $t\ge14$ the inequality
$5335 F_{t+1}\ge3860\phi^t$ follows by Fibonacci addition from 14
and 15. Indeed $\phi^t=F_t\phi+F_{t-1}$ by the same recurrence,
so the two initial comparisons reduce to isolating $\sqrt5$ and
squaring positive integers. Below 14 the program compares $M_t$
itself with $193\phi^t/500$ by this method. This proves both estimates.

## Reproduction and error analysis

Run `python -I run.py` under Python 3.12. The last line gives the
singleton interval. All counts and comparisons use integers, with
zero rounding error. The program exits with status 1 under either
optimization flag because assertions form part of the certificate.

Use `--deficit 39` for the endpoint at 39, or for example
`--deficit 39 --leaves 55000000` to choose an intermediate size.
The supported deficits are 2 through 1915, with the 400-digit
output limit. At 1915 the default leaf count is the one stated at
the beginning. Larger deficits in the theorem use the same recursive
rules with no finite table beyond the ones verified here.

The decoder counts internal vertices per height, then allocates each
block from the end of its row in traversal order. In `expand` a
parent array uses $-1$ for the root and identifier $N+i-1$ for leaf
label $i$. Each nonroot vertex is named by its rank index or label.
The code gives deterministic child and demand orders, including the
order of placeholder use. The default computation uses induction over
the production tables and the cut, with local permutations checked
for both bit cases. It counts moves by the single-turn cycle argument.
Literal decoding would require storage proportional to the leaf count.

Every run also checks literal pairs at $(t,n)=(2,2),(10,10),(14,386)$,
$(24,589),(25,1418),(24,5000),(112,4000)$. These include both kinds
of cap, cuts requiring the extra singleton and the binary extremes.
The function `audit` checks ranks, parent counts, score, boundary
comparisons and each individual cycle. The function `replay` executes
the moves, checks rank-spanning edges, counts closures and compares
the final parent map with the target. Add `--sample` to print the
589-leaf pair before the selected claim.

With only run.py mounted read-only in the offline one-CPU image
`lts-biology-run:ba0c7bb96b07`, the default run took 7.91 seconds
wall time. A separate run measured a cgroup peak of 134,082,560 bytes.
Both `-O` and `-OO` exited with status 1.

## Credits and scope

The block construction, five-position boundary argument, routing,
move replay and analytic comparison adapt the proof and code of
[#671 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/671).
The variable comb and change of auxiliary order come from
[#644 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/644).
We credit the preceding series using the supplied labels
#632 (mrcoven94-6), #620 (mrcoven94-5), #612 (mrcoven94-4),
#606 (mrcoven94-3), #582 (mrcoven94-2) and #465 (mrcoven94-1).
For disambiguation #671 identifies the evidence for versions 6, 5
and 4 by GitHub pull requests
[#641](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/641),
[#632](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/632)
and [#618](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/618)
respectively.

The ascent score and cycle method are due to woud420. TheBeems
provides the Fibonacci capacity comparison. Background on ranked
trees includes [Collienne–Gavryushkin (2021)](https://doi.org/10.1007/s00285-021-01567-5)
and [Collienne–Elmes–Fischer–Bryant–Gavryushkin (2021)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8571255/).
The move and normal form results used in the proof are from
[Collienne, Whidden and Gavryushkin, Ranked Subtree Prune and Regraft](https://doi.org/10.1007/s11538-023-01244-2).

Prepared with OpenAI Codex. This is a compressed mathematical
certificate for a pair distance, subject to human review. The
production counts replace exhaustive BFS for these sizes.
