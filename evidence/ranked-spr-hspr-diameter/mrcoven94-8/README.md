# Exact ranked SPR pairs at a constant fraction of Fibonacci capacity

For each integer $t\ge38$ we construct a labelled pair with $n_t$ leaves and

$$
d_{\rm RSPR}=d_{\rm HSPR}=2n_t-2-t,\qquad
n_t\ge\frac{519}{1000}F_{t+1}\ge\frac38\phi^t.
$$

Here $F_0=0$, $F_1=1$, $F_{i+2}=F_{i+1}+F_i$ and
$\phi=(1+\sqrt5)/2$. For $t\ge76$ the factor 519/1000 improves to
**528/1000**. Both diameters satisfy
$\Delta(n)\ge2n-2-t$ throughout $2\le n\le n_t$.
This replaces the earlier sufficient range $n\le\phi^{t-156}/2$
in [#644 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/644).
The new pairs have matching upper certificates for every such $t$.

The singleton interval reports the **exact HSPR distance of the pair at
$t=512$**. The two numbers below are respectively its leaf count and its
distance in either graph.

```
38406077438970166195645771874178695958296385633897471635124856393165846085199816045777202501636516356107362
76812154877940332391291543748357391916592771267794943270249712786331692170399632091554405003273032712214210
```

| Deficit | Leaves | Exact distance in both graphs |
|---:|---:|---:|
| 38 | 33,044,713 | 66,089,386 |
| 39 | 53,179,833 | 106,359,625 |
| 40 | 86,952,379 | 173,904,716 |
| 50 | 10,826,103,464 | 21,652,206,876 |
| 76 | 2,920,141,384,582,146 | 5,840,282,769,164,214 |

The construction is compressed. A recursive specification fixes both
trees, every label and a routing through their edges. That routing packs
$t-2$ cycles away from the root, giving the HSPR upper bound by cherry
contraction. The ascent score and the reranking argument give the reverse
inequality. The computer checks the recursive productions and the integer
inequalities used below. The proof needs human review. There is no BFS
or enumeration of the default pair's vertices or moves.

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

Use $m=\lfloor t/2\rfloor$, $e=t-2m$ and $w=m+e$. The last branch
at each step from the root gives a distinguished chain of singletons
reaching height one. Each chain vertex is the last visit of its height.
At height $h<m$, the block immediately preceding this last visit on
that row is also a singleton. The sections on size below enforce these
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
colors are exactly the $w+1$ placeholder colors, each once. The first
visits along the all-first-child descent use $m$ ordinary demands and
the extra $R_1$. When $e=1$ the next singleton at height one uses the
last ordinary placeholder. These initial visits are forced singletons.
In particular all comb leaves use real earlier slots.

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
the first position, since all positions are balanced. For each nonroot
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
  through the second graft site. This follows the three local
  bypasses even if $s=p$. All cycles survive.
* With a shared child, promote the source child of color $s$ and
  graft at the missing target child of color $p$. Contract as above.
  The same $s,p$ bypasses remain, and exactly the cycle of color $c$
  disappears.

Each graft uses a leaf outside the current cherry whose parent is older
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
of nonadjacent internal vertices and then uses only HSPR. We adapt
the order-change argument of #644, reducing its ten-position guard
to five. On the suffix starting with the highest row containing a comb,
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
every position of their own block. A right mover ending in a later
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
the subset relation persists. The width changes identically.

The program's `small(h,j,r,k)` tabulates productions for an input
with the highest $r$ of these $h$ bits set. The key $k$ specifies
boundary constraints below. An entry indexed by $u$ gives a leaf count
and a sequence of child exit states, with the highest $u$ bits set
on exit. The empty production keeps the mask and gives one leaf.
Otherwise try a singleton or an even arity from 4 to 14. Start the
children with $\max(0,r-1)$ bits and compose their tables at the listed
widths. For a singleton require zero lower bits at exit. For a comb
allow up to six leading lower bits and add the new top bit. Maximize
counts at each exit state, retaining the first ties in program order.
There is no optimality assumption. The independent bit-mask evaluation
`verify_small` checks every selected production's debit, child inputs,
output, boundary restrictions and internal count. An empty branch
counts zero internal vertices. A block adds $b-1$ to its children's
internal count, so the leaf count is the sum of their leaf counts.

### Two ways to enforce the ends of the rows

Start at width $w=m+e$ and height $m$. Under $l$ complete binary
levels of singletons the position numbered $i$ from zero, in traversal
order, has height $h=m-l$ and width
$j=h+e+\operatorname{popcount}(i)$. Indeed each zero in the length-$l$
binary word costs one unit of width and each one costs zero.
All these visits are feasible since $j\ge h$ along the binary levels.
No upper-row bit is set.

For $38\le t<76$ use $l=4$. The sixteen positions carry their lower
bits from one to the next, starting and ending at zero. `bridge`
maximizes the total over the stated tables with these transitions.

* The first five positions have flags $k=0,1,2,3,4$. At positive
  height each forces a singleton, passing flags $2k,2k+1$ capped
  at 5. Flag 5 is unrestricted. Thus the first five visits on each
  lower row are singletons. Positions 5 through 13 have flag 5.
* Position 14 has flag $-1$, forcing just a singleton with unrestricted
  children. Position 15 has flag $-2$, forcing a singleton with flags
  $-1,-2$. These give the final two singleton visits on all lower rows.

For $t\ge76$ use $l=L=16$. Put a chain of $h$ singletons in each
of the first ten and last two positions. Each has an empty first branch
and a continuation, ending in two empty branches. It needs width at
least $h$, since its top demand is followed by the empty slot and
it then descends with no smaller width. Each such chain supplies
$h+1$ leaves. The last two clear the bits and provide the end
conditions. All other positions use the productions below. Both
constructions force the first two and last five singleton positions
in index order on every row where a comb can occur and every row below.
The distinguished chain starts each row in index order. The initial
descent and this chain also verify the boundary comparisons.

### The large productions

Let $A(h,d)$ be the number of leaves produced at width $j=h+d$,
$d\ge0$, for **any** input mask. At $H=22$ and $0\le d\le28$
use the largest entry of `small(H,H+d,H)` with unrestricted flag.
The all-ones input dominates every possible input. For $d>28$
use the empty branch. At $h>H$ take the larger of

$$
 A(h-1,d)+A(h-1,d+1),\qquad
 \sum_{i=d+1-b}^{d}A(h-1,i),\quad b=2\lfloor(d+1)/2\rfloor.
$$

The first choice is a singleton, preferred on ties. Use the second
only for $d\ge3$. It is a comb whose first child has width at
least $h-1$, so even all lower bits are allowed. Every later child
can likewise accept all bits. This explains why one integer per
state suffices above height 22. `levels` computes the sums by prefixes,
and `check_dag` follows every reachable choice, verifying the widths
and summing child counts directly. The number $n_t$ is obtained by
summing over the cap positions with the twelve chain replacements.
`counts` groups positions by the number of ones in their words.

## Uniform estimate without a large loss in the exponent

Write $G(h,d)=F_{2h+d+1}$. We claim for $h\ge128$, $d\ge0$,

$$
 A(h,d)\ge c_hG(h,d)-2^{h+d},\qquad
 c_h=\frac{5286}{10000}+\frac1{2000}(9/10)^{h-128}.
$$

The verifier checks $h=128$ for $0\le d\le200$ by integer arithmetic.
At $d=200$ already $2^{h+d}\ge G(h,d)$, so all larger $d$ follow
from the Fibonacci growth factor being at most two.

For the step to $h\ge129$ use $\phi>8/5$ and
$\phi^{k-2}\le F_k\le\phi^{k-1}$ for $k\ge1$.
In either of the following choices the excess error divided by $G$
is at most $2(7/8)^h$, which is at most
$c_{h-1}-c_h=(9/10)^{h-129}/20000$. The last comparison holds at
129 and persists by the ratio test.

* If $d\le h/2$, the singleton combines the two Fibonacci terms
  exactly. Its two absolute errors sum to $2^{h+d}+2^{h+d-1}$.
  The excess divided by $G$ is at most
  $\big(2(5/8)^2\sqrt{5/4}\big)^h$, using $\phi/2<1$.
  The square of this base is $4(5/8)^5<(7/8)^2$.
* If $d>h/2$, the comb sum starts at 0 or 1. The sum of
  $F_{2h-1+i}$ through $i=d$ therefore lacks at most $F_{2h+1}$
  from $G$. Its absolute errors sum to less than $2^{h+d}$.
  Since $c_{h-1}<1$, the normalized loss is at most
  $\phi^{1-d}\le2(\sqrt{5/8})^h\le2(7/8)^h$.

At $t=2(h+L)+e$ the sum of all cap Fibonacci terms is $F_{t+1}$
by repeated Fibonacci addition. After dropping twelve positions at
least $999F_{t+1}/1000$ remains. Indeed each term is $F_{t-2L+i+1}$
for a fixed popcount $i$, so the inequality propagates by Fibonacci
addition from $t=288,289$, both checked. The full sum of absolute
errors is $2^{h+e}3^L\le F_{t+1}/100000$. Check the same two cases
and then increment $t$ by two, which doubles the left side and more
than doubles the right. Consequently the retained fraction is at least
$(5286/10000)(999/1000)-1/100000>528/1000$.

The program checks all remaining deficits 76 through 287 directly
at factor 528/1000, and 38 through 75 at 519/1000.
Finally $F_{t+1}\ge(125/173)\phi^t$ follows by Fibonacci addition
from 38 and 39, checked by isolating $\sqrt5$ and squaring positive
quantities. Multiplying by 519/1000 gives exactly $3/8$.

For both graphs $\Delta(k+1)\le\Delta(k)+2$. Align the youngest
cherries at cost at most two, contract and lift a shortest path.
Consecutive nonadjacent swaps remain legal under expansion and
rank-spanning edges remain rank-spanning. Applying the inequality
backwards gives the stated bound for all smaller leaf counts.

## Reproduction and checks

Run `python -I run.py` with Python 3.12. The final line gives the exact
interval for deficit 512. Use `--deficit 39` for the 53,179,833-leaf
example. All deficits from 38 to 512 are selectable. Arithmetic is
integral, including the comparisons involving $\phi$. Error radius zero.

The program defines both trees by the productions in `events`, the
demand order in `expand`, and the local color rules. For expansion,
first count internal indices by height, then allocate each block from
the end of its row on its visit. Identifier $N+i-1$ means leaf label
$i$. A parent array uses $-1$ at the root. State tables and the
production rules above suffice to regenerate the pair without any
external data. Literal expansion would take space proportional to
the leaf count and is practical only for small tests.

For the large pair verification is by induction over the production
rules, with the finite base and integer comparisons in the program.
The abstract state retains widths, bits and the distinguished last
color, since the other incoming colors can be renamed arbitrarily.
The two input-bit cases for the local color permutation are checked
separately. The program counts the entire path by the two cases in
the cycle proof. It does not allocate a path of that length.

As checks on the construction and the proof, every run also expands
four smaller pairs. For the four-level cap it uses the same finite
rules at deficits 20 and 21. For the second test it uses five binary
levels, the same twelve chain positions, and the large recurrence down
to height zero with one leaf at each base state. The latter two pairs
have 2,976 and 4,656 leaves. `audit` checks the parent maps, scores,
boundary comparisons and full cycle decomposition. `replay` performs
the actual moves at all ranks, checking spanning edges, cycle closures,
length and final equality. The four path lengths are 9,874, 15,163,
5,930 and 9,289. Add `--sample` to print both parent arrays for each
of the last two tests before the selected claim.

With only `run.py` mounted read-only, the network-disabled one-CPU
image `lts-biology-run:ba0c7bb96b07` returned the default singleton
in 9.57 seconds wall time. A repeat measured a cgroup memory peak of
44,138,496 bytes. Both `-O` and `-OO` exited with status 1.

## Prior work

The combs and the post-swap order build directly on
[#644 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/644).
The new ingredients are the simultaneous routing of the boundary and
leaf colors, the single-turn path rule, the five-position guard and
the quantitative comparison for the width recurrence. The earlier
series includes [#641 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/641),
[#632 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/632)
and [#618 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/618).

For reference, the earlier labels #586 (mrcoven94-3), #534 (mrcoven94-2)
and #426 (mrcoven94-1) correspond by evidence directory to the ranked
SPR submissions [#606](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/606),
[#582](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/582)
and [#465](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/465)
respectively. The three earlier numbers themselves currently point to
unrelated problems.

The ascent score and cycle-packing method are due to woud420 as
cited above. The Fibonacci comparison is due to TheBeems.
Background includes [Collienne–Gavryushkin (2021)](https://doi.org/10.1007/s00285-021-01567-5)
on ranked nearest-neighbour interchange and Bordewich–Semple (2005)
on rooted unranked SPR. The moves and normal form used here are from
[Collienne, Whidden and Gavryushkin, Ranked Subtree Prune and Regraft](https://doi.org/10.1007/s11538-023-01244-2).

Prepared with OpenAI Codex. The numerical interval concerns one pair,
and no independent review or exact large diameter is claimed.
