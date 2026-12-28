# Two bounds for fixed square lattice animals

The interval in `claim.json` is
$$
\left[\frac{200126588000000001}{50000000000000000},
      \frac{83159}{20000}\right]
=[4.00253176000000002,4.15795].
$$

The upper certificate is independent of the lower result. The lower
argument uses one published numerical theorem, the width-27 bound
$C=4.00253176$. The exact new increment over that input is only
$2/10^{17}$. The local computation checks the inequalities for this
increment. It does not reproduce the original large cylinder computation.

The upper calculation revises the 16-row strip proof in
[mrcoven94-1, #416](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/416).
It charges some vertical edges missed by the pieces, passes additional
vacancies back across a seam, and uses one common upper vector for long
marks. It uses $\rho=11/7$, $\beta=b=0.291154$, $Q=1.14636$. All decimal
prices are exact rationals.

## Counting convention and credits

A fixed animal is a finite nonempty edge-connected set of cells of
$\mathbb Z^2$ modulo translation. Rotations and reflections act on these
classes. Write $n$ for area and $P$ for the number of exposed unit edges,
including edges of holes. The arguments bound the limsup of the $n$th
roots of the counts, which gives the stated bounds for the limit in
the question.

The code and strip argument build directly on #416, including its
documentation and the packed geometry by
[TheBeems, #400](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/400).
Credit also goes to the preceding submissions by
[xor2k, #397](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/397),
[mnewlin, #238](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/238)
and [TheBeems, #206](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/206).
Further antecedents credited by #416 include
[woud420-10](https://github.com/woud420/left-to-solve-biology/tree/8858c704f57949766fb3a4952b67b0a9677c143f/evidence/klarner-constant-lattice-animals/woud420-10)
and perimeter ideas of lucasfreund2-cmd (#4164) and darbybailey (#4355).

## Lower bound by filling gaps in a lift

Project by $f(x,y)=x+27y$. The quotient graph has vertex set $\mathbb Z$
and steps $\pm1,\pm27$. Let $c_n$ count its connected $n$-sets translated
to have minimum zero. The external input is
$\limsup c_n^{1/n}\ge C$, from the width-27 computation of Barequet,
Rote and Shalah. See [the authors' account](https://barequet.cs.technion.ac.il/lambda.html)
and [Shalah's thesis, Section 3.2.4, printed pages 29 to 30](https://barequet.cs.technion.ac.il/theses/mira-shalah-phd-thesis.pdf#page=44).
The precision matters. Section 6 of the
[conference PDF](https://geometry.stanford.edu/lgl_2024/papers/brs-lg4-15/brs-lg4-15.pdf)
prints 4.0025176, while the thesis and project page explicitly give
4.00253176 after error analysis. We invoke the latter result. We do
not use the larger uncorrected numerical ratio as a bound.

The width here is the helical step. Unwrapping the cylinder
enumerates horizontal neighbours one integer apart and vertical
neighbours 27 integers apart. The generator of the kernel of $f$
is $(27,-1)$, so the projection identifies precisely the cells
related by the twist. Every integer shift lifts to a plane translation.

For clarity, in the cylinder method one can scan increasing integers,
retaining the last 27 occupancy bits and the partition induced by
connectivity in the prefix. Occupation connects to the previous
integer and the one 27 back when present. Forgetting the last
representative of a component ends the scan or rejects as in the strip
proof below. After an occupation, a step to the next occupation chooses
0 to 26 intervening vacancies. With the minimum fixed at zero there
is one path per set, ending at a connected state. On reachable states
admitting completion, the nonnegative matrix $T$ counts such steps.
If $Tv\ge Cv$ for a nonzero nonnegative vector, iteration gives
$T^m v\ge C^m v$. From a positive coordinate the path count is at least
$C^m v_i/\max v$. Prepend one fixed path to that coordinate and append
a fixed completion for each terminal state of these paths. Lengths
change by a bounded amount and the path segment is recoverable. This
gives the indicated growth bound. The numerical witness for this part
is external, reported at about 450 GB.

For each quotient set choose a deterministic spanning tree, for example
breadth first with steps in increasing signed order. Lift it from the
origin by replacing steps $1,27$ with east and north and negatives with
their opposites. The result is a connected plane set with one site
per occupied projection, and its projection recovers the input.
Let $V$ be the number of vertical edges of this plane set, including
any outside the tree.

First discard lifts with $V<n/6$. To count them, explore each from the
origin with a fixed queue and direction order, querying each unlabelled
neighbour once. Record horizontal and vertical answers in separate
strings. Their interleaving is determined by the exploration. If there
are $r$ horizontal runs then $r\le V+1$ by connectedness. At most
$n-r$ horizontal answers are positive since there are only that many
horizontal edges. At most $2r$ are negative, by the two ends of each
run. Thus the horizontal string has length at most $n+V+1$.
The vertical string has length at most $2n$ with at most $V$ ones.
Pad both with zeros to the indicated uniform ceilings using $V\le n/6$,
since the exploration stops on its own. The second string has at most
$11^{n/6}(1+1/11)^{2n}$ possibilities by weighting ones by $1/11$.
The resulting growth rate is below 4 by
$2^7 12^{12}<4^6 11^{11}$. The retained lifts therefore have limsup
growth at least $C$.

List the occupied projections in increasing order. Across consecutive
values $s,s+d$ with different lifted heights call the gap eligible.
Here $1\le d\le27$ by connectedness. A vertical edge projects to an
interval $[t,t+27]$ whose two ends have different heights. It contains
an eligible gap. Assign it to any one of them. A gap of size $d$ can
receive at most $28-d$ edges, by the choices for $t$ and uniqueness of
the lift at $t$. Consequently
$$\sum_{\text{eligible gaps}}(28-d)\ge V\ge n/6.$$

Independently at each eligible gap, either do nothing or adjoin $d$
successive sites due east from the lift at $s$. The intermediate
projections were empty and the last new site differs from the old one
at $s+d$ by height. The added intervals $(s,s+d]$ are disjoint in
projection. The output is still connected and the only doubled
projections are the right ends of filled gaps. Its minimum projection
is still zero with unique site at the origin, fixing translation.

Given the output and the list of filled lengths in order of doubled
projection, one recovers the input. At the doubled value $u$, the old
site at $u-d$ is known, because any doubling there has already been
resolved. Remove the $d$ new sites on its horizontal line. This procedure
also handles consecutive filled gaps and $d=1$. Thus assigning a weight
$w_d$ per filled gap with $\sum_d w_d\le1$ makes the total preimage
weight of any output at most one, by summing over all length lists of
the known size. This applies even across different input areas.

Set $L=C+2/10^{17}$ and $w_d=9(28-d)L^{d-27}/16$. The function
`gap_bound` checks the weight sum and all 27 strict inequalities
$$1+w_d L^{-d}>(L/C)^{6(28-d)}.$$
Since the list is finite, there is a common $a_0>L/C$ for which the
right sides can be replaced by $a_0^{6(28-d)}$. Summing the output
weights times $L^{-\text{area}}$ gives at least
$L^{-n}\prod_d(1+w_d L^{-d})\ge(a_0/L)^n$ per retained lift, with
one factor per eligible gap. The total diverges because
$Ca_0/L>1$. The preimage bound shows that $\sum_n A(n)L^{-n}$ diverges,
so $\lambda\ge L$.

## Upper bound for small perimeter

Here is the argument of #400 in detail. Let $V$ denote the set of vacant
edge-neighbours, and set $E=P-|V|$. Thus each vacancy touching $k$
occupied cells contributes $k-1$ to $E$.

Translate the lexicographically least cell to the origin. Label it occupied
and put it in a queue. Always process a queued cell $u$ with the most
processed neighbours, resolving ties lexicographically. Query each
unlabelled neighbour once in fixed direction order, recording its label
and enqueuing it if occupied. Declare $u$ processed. By connectivity we
recover the whole animal in $N=n+P-E-1$ queries. The decision strings
are prefix-free because the state and stopping rule depend only on answers
already given.

For a query at $u+d$, look for a processed $u+f$ with $f$ perpendicular
to $d$. If several qualify use the first in fixed order. Copy the known
label of $u+d+f$ with probability $s=6180339/10^7$, reversing it with
probability $1-s$. With no such $f$ take a fair bit. An erroneous copy
involves exactly one vacancy in this unit square of sites. Charge it
to that vacancy. When the vacancy is itself queried in error it already
has two known occupied neighbours. Whenever it is the copied site, it
has already been labelled, has a known occupied neighbour and gains a
new distinct known occupied neighbour. Thus it takes at most $k-1$
charges in total whether or not its discovery was an error. The error
count $M$ satisfies $M\le E$.

Let $m$ be the number of processed neighbours when a cell is processed.
There are at most four fair queries at the root, at most one at $m=1$
(only the opposite direction), and none at $m\ge2$. For each maximal
consecutive block of $b_0$ cells with $m\ge2$, let $w$ precede it.
This cell has $m=1$ because just after processing the root all queued
cells have one processed neighbour. Before processing $w$ all cells in
the block have at most one processed neighbour by priority. Let $k$
count those adjacent to $w$ that already had one, and $e_0$ count edges
internal to the block. Then
$$
Z=\sum_{\rm block}(m-1)\le k+e_0,\qquad
e_0\le\sum_{\rm block}(4-m)=3b_0-Z .
$$
The second bound counts later neighbours. If $k\le2$ this gives
$Z\le8b_0/5$ for $b_0\ge10$. For smaller blocks $k+e_0$ is bounded
by the number of edges spanned by the block and $w$. On $r$ sites
there are at most $2r-\lceil2\sqrt r\rceil$ edges by subtracting one
per nonempty row and column, whose counts have product at least $r$.
For $r=2,\ldots,10$ this gives $1,2,4,5,7,8,10,12,13$, respectively,
all at most $8(r-1)/5$. If $k=3$, then $Z\le3(b_0+1)/2$ and $w$
had no query since every neighbour was labelled. We can count $w$
as an additional lost fair bit for this block.

Every internal edge contributes once to the sum of $m$, so the sum of
the $Z$ is $2n-P/2-(n-1)$. The number of fair bits therefore satisfies
$$
F\le n+3-5(n+1-P/2)/8\le 3+(6n+5P)/16 .
$$
As $2s\ge1$ and $1-s\ge s^2$, each transcript has probability at least
$$
2^{-F}s^{N-F-M}(1-s)^M
\ge(2s)^{-F}s^{N+M}
\ge(2s)^{-3}2^{-(6n+5P)/16}s^{(10n+11P)/16}.
$$
The probabilities sum to at most one. Hence for $P\le\rho n$ the
upper growth rate is at most $2^{(6+5\rho)/16}s^{-(10+11\rho)/16}$.

## Strip decomposition and edge weights

Use $W=16$, $D=W-1=15$. Place the lowest occupied row at a chosen
height in $0,\ldots,D-1$. The strips are the closed bands between
successive seam rows $y=kD$. On a seam a run is a maximal horizontal
interval of occupied cells.

Take the component of the leftmost lowest cell in the strip from 0 to
$D$ as the root piece. Visit all its cells. Every newly visited seam run
calls the strip across that seam. For a call on $R$, take the component
of $R$ within the new strip using only $R$ and cells still unvisited.
Visit the piece, marking $R$ in it. This can be just the mark. Recursively
process its new runs before returning. Use the lower seam first. On a
seam with no mark proceed left to right. On a marked seam treat the mark
as already processed, then go outwards on the left from nearest to
farthest, then likewise on the right. The mark never calls back.

Horizontal edges ensure by induction that a run is first taken in full.
Each new run causes just one call and the procedure terminates. Interior
cells cannot leave an unvisited neighbour within their strip. On seams
the call covers every remaining neighbour on the other side. Thus no
edge joins the final visited set to another occupied cell outside it.
Connectivity gives full coverage. Record pieces up to horizontal
translation with their marks and ordered children. The shared run fixes
each child's displacement and strip. Taking the union reconstructs
the animal, so this is injective for each placement.

For each interior site of row $i=1,\ldots,D-1$ pay $z_i$. For each
horizontal occupied edge on that row pay $h_i$. For each vertical
occupied edge from row $i-1$ to $i$ pay $v_i$, $1\le i\le D$.
All prices are positive and symmetric under vertical reflection.
Pay $\beta^l/Q$ once for a seam run of length $l$, at its mark.
This defines the actual placement weight. In summing piece trees, count
the interior sites and the indicated edges present within each piece.
Every edge between two interior sites belongs to exactly one piece
by the component rule. A vertical edge incident to a seam occurs at
most once since its interior endpoint occurs only once. It might be
missing, but $v_1=v_D=t\le1$. Omitting it only increases the weight. Below we restore a subset of
these missing payments. Every restored edge must be absent from all
pieces, and we must charge it only once.

Put
$$
B=\prod_{i=1}^{D-1}h_i\prod_{i=1}^D v_i,\qquad
J=\beta B\prod_{i=1}^{D-1}z_i,\qquad K=QB .
$$
Across all $D$ phases and both the original and transposed orientations,
each cell receives every site price twice, including $\beta$. Each
internal edge receives the product $B$ once, since it is horizontal
in one orientation and vertical in the other. There are $2n-P/2$
such edges. Horizontal and vertical run counts sum to $P/2$ by counting
their exposed end edges. Thus the product of the $2D$ actual weights
is $J^{2n}K^{-P/2}$. If each placement sum is finite, arithmetic
mean bounds geometric mean for each animal. Summing gives
$$
\sum_A J^{n/D}K^{-P/(4D)}<\infty .
$$
For $0<K\le1$ the growth rate for $P>\rho n$ is at most
$J^{-1/D}K^{\rho/(4D)}$.

## Passing a restriction to the next call

At each end of a run, distances are measured outwards in columns from
that endpoint, which is at distance zero. All observations are local to
one piece. Let $S_d$ and $I_d$ denote occupancy at distance $d$ on the
seam and on the adjacent interior row, respectively. A gap is short
if the nearest run has one or two intervening vacancies. Otherwise
the end is wide, including when there is no such run.

For a run making a call, its first end faces the mark on a marked seam,
or left on the other seam. The second faces the opposite way. At the
first end a short-gap neighbour is already processed. At the second
end a short-gap neighbour will be processed later. Use the following
indices for the two ends, called $i,j$ respectively. The tests and
multipliers in the table concern the corresponding end of the child's
mark. The seam price array is $p=\texttt{pr}$ with $p_0=1$.
A wide parent end uses index zero if $I_2+2I_3=0$, otherwise
$2+I_2+2I_3$.

| Index | Parent description | Required child vacancies | Extra multiplier |
|---|---|---|---|
| 0 | wide | none | 1 |
| 3 | wide | $S_2$ | $p_7/p_2$ if $S_3=1$, else 1 |
| 4 | wide | $S_3$ if $S_2=0$ | 1 |
| 5 | wide | $S_2,S_3$ | 1 |
| 1 | first, gap one | $S_2,S_3,I_2$ | 1 |
| 2 | first, gap two | $S_2,S_3,S_4,I_3$ | 1 |
| 6 | second, gap one | $S_2,S_3$ | $t^{I_2}(p_7/p_1)^{[I_1+I_2>0]}$ |
| 8 | second, gap two | $S_2,S_3,S_4$ | $t^{I_3}(p_7/p_2)^{I_2}$ |
| 7 | restricted first, either short gap | $S_2,S_3,I_0,I_1,I_2$ | 1 |

Here are the reasons for the tests.

* Each $S_1$ is automatically vacant. A parent interior bit prevents
  the child from adding the corresponding seam site. It would have
  joined the parent. For index 4 we deliberately relax this to
  forbidding a gap of exactly two vacancies. A child run starting at
  distance 2 is allowed even when it continues through distance 3.
  This only enlarges the sum and matches the restart tests in the code.
  At a short gap of size $r$, the neighbouring seam
  site at $r+1$ and both sites immediately beside it cannot be newly
  added by the child. They would be part of an already visited run.
* On the first side of such a gap, the neighbour's previous call has
  already taken any available interior neighbour at $r+1$. If that
  run was the mark, the piece that supplied the mark already covered
  that side. This gives the interior vacancy for index 1 or 2.
* Suppose two successive ordinary runs face across a short gap of
  size $r$. In the earlier run's child, look at the interior cell at
  distance $r$ towards the later run. If occupied, it lies one column
  before the later endpoint. The later child cannot use this cell or
  either horizontal neighbour. Any occupied sites among the three
  would already be visited by the end of the earlier call. This gives
  index 7 on the later run, dropping any other restrictions from the
  first end except those displayed. The multiplier on the earlier
  child accounts for replacing $p_r$ by $p_7$ in the later price.
* For a one-vacancy gap there is another way to trigger 7. If
  $I_2=1$ in the earlier child, then the later child loses its
  $I_0,I_1$ by occupation and horizontal adjacency. Its $I_2$ is
  already unavailable by the ordinary first-side rule. Both triggers
  together cause just one change of price.
* For either gap, $I_{r+1}=1$ in the earlier child witnesses a missing
  vertical edge to the later run. That seam site has been visited in
  the parent and is absent from this child, while the interior site
  belongs only to this child. Hence this edge has no payment within a
  piece. Restore $t$ here. The interior site determines the child and
  the side of the mark, so no other such restoration can use this edge.
* When the earlier run is the mark, there is no sibling call at that
  run. Usually we keep the default index 1 or 2. For incoming index 3
  we know that the piece supplying the mark contained the interior
  site two columns out. If $S_3=1$ in the present piece, its next run
  starts across a gap of two. Its call back to the supplying strip
  must avoid that interior site and both horizontal neighbours. Any
  occupied ones would have been visited when the mark was supplied,
  or earlier. Thus the first index on this new run can be 7, giving
  the $p_7/p_2$ multiplier. This observation applies on either end
  of a mark.

Each test in the table concerns sites in the child piece itself. A
site missing from the child can of course be in some other piece.
The restoration argument only uses occupancy that is actually recorded.

Brackets around a condition denote its zero or one indicator.
Write $d=\texttt{discount}$ and
$$
A(1)=a,\quad A(l)=ag e^{l-2}\ (l\ge2),\qquad
X(l,i,j)=A(l)p_i p_j d^{[l=1]([i\in\{1,2,7\}]+[j\in\{6,8\}])}.
$$
The ordinary weight of a piece is its site and edge payments times
$X$ for each run other than the mark, using the default first codes
(without 7). The mark itself has no run payment in this weight. Let
$H(l,i,j)$ sum ordinary weights of connected strip sets with one
bottom run of length $l$ marked starting at column zero, imposing the
two tests with the first end on the left, including the table's extra
multipliers. There are no endpoint restrictions at the root. Require a
finite unmarked ordinary sum modulo horizontal translation and
$$
\beta^l H(l,i,j)\le Q X(l,i,j) \qquad(l\ge1). \tag{1}
$$

To see sufficiency, orient a call's mark at the bottom by reflection.
A short gap between two ordinary runs has a factor $p_r p_{4+2r}$
and a factor $d$ for each incident singleton, regardless of which run
comes first. Before the table multipliers, a short gap incident to the mark has only $p_r$ and
the possible singleton discount for the other run. Wide factors are
independent of order. Hence reversing a seam's processing direction
under reflection leaves the product unchanged, with the boundary tests
reflected as well.

Induct on allowed tree depth. For a given piece, sum over children
retaining the indicated tests and the rule triggering index 7. We
may drop all other consistency checks. On each outward list of runs
sum from last back to first. Once the later subtrees are bounded by
their $X$ prices, a triggering observation changes the next price by
exactly $p_7/p_r$, since its singleton exponent is unchanged. Thus
the sum for the current call, including that possible factor, the
restored edge price and any index 3 adjustment on its own children, is at
most $\beta^l H(l,i,j)/Q$ by the bound at smaller depth on its own
descendants. This is bounded by (1), for either incoming restriction.
The last run has no pending neighbour. At depth one the same bound
holds by retaining only pieces with no new runs. The root is therefore
bounded by the unmarked sum. Nonnegativity lets the depth tend to
infinity, proving the required finiteness.

## Reflection and the weight of a scan

Only ordinary runs receive the following changes. Move all wide-end
prices to the right by squaring right wide prices and omitting left
ones. Move the singleton discounts to the left by squaring those on
the left and omitting those on the right. Leave gap prices and the
table's tests and multipliers unchanged. Call the resulting marked
sums $H^{\ast}(l,i,j)$. For each piece, the geometric mean of its modified
weight and that of its horizontal reflection with exchanged tests is
the desired weight. Restore the mark's location by translation. Thus
$$
H(l,i,j)\le\tfrac12(H^{\ast}(l,i,j)+H^{\ast}(l,j,i)). \tag{2}
$$
The same argument applies without a mark.

## Geometry of the finite computation

Scan a strip by columns from left to right, bottom to top, keeping
the last site read on each row. When advancing a site, the previously
read neighbours that can touch it are the old site to its left and the
new one below. Keep the partition of occupied frontier sites by paths
in the scanned region. Occupation joins both neighbour classes, one,
or a new singleton as appropriate. A vacancy erases a representative.
When a class loses its last representative, no future site can connect
to it. Reject if another class remains, otherwise accept and stop, with
all remaining sites implicitly vacant. A nonempty first column is
required. Starting at the leftmost column of a connected set, this
rule accepts exactly its scan, with trailing vacancies as necessary.
The other direction follows because no component can have vanished
before acceptance.

The bottom two sites are processed together. Any nonempty pair is
connected and the old pair meets the new one precisely when their
occupancy masks overlap. If they do not meet, forget the entire old
pair before introducing the new one, rejecting closure when the new
pair is nonempty. The last two sites at the top are also grouped,
using the two successive site rules, so acceptance at the first
requires the second vacant. Every other step is just one site.

The packed word has one four-bit label per row, with zero for
vacancies. A component uses its minimum frontier row with 0 replaced
by 1. The bottom two rows are always aligned at stored layers, so this
identifies no distinct classes. At an interior occupied update, a
nonempty left neighbour's label is at most the current row. A
nonempty neighbour below has label strictly below the current row.
Either label can be smaller when the components differ. Taking
the minimum of present labels and changing all equal fields is the
union operation. After erasure take the least remaining row in the
class and relabel. In `_same` folding the four disagreement bits
onto the low bit of each field detects equality. Isolating the lowest
flag uses unsigned subtraction modulo $2^{64}$. Powers $16^i$ for
$0\le i<16$ have distinct nonzero residues modulo 67, checked at
startup, giving the index. The two special words cannot be states
since the low field is at most one.

For the initial column boundary the code proposes all noncrossing
partitions of occupied vertical runs, plus the empty word. It starts a
new block or returns to an exposed block, hiding intervening blocks.
The correctness check does not depend on a counting formula or even
completeness of this proposal in isolation. It contains the empty
state, and all nonterminal images at every step are looked up by
full-word equality, including the return to the proposed boundary.
Intermediate lists consist of distinct sorted images. Thus induction
covers all scans from the initial state.

For speed, `groups` sorts each layer by the two seam occupancy bits
and then by local bits. For a single cell these are the occupied
neighbours below and to the left. At the bottom pair only the previous
adjacent interior bit is needed, and at the top pair also the bit on
the row below the pair. The seam status determines which histories
can occur. Each admissible history pair gets a separate vector of geometric
ranks, plus acceptance and rejection slots. For a given local class
and choice, the destination ranks are shared by every history pair.
Each destination seam status and rank range is checked. In particular
the large interior layers do not replicate the index arrays for every
history. Extra unreachable states cause no loss of coverage.

## Scan weights and ordinary sums

An occupied interior cell pays its site price, its horizontal price
if the old cell was occupied, and the vertical price for an occupied
neighbour below. For a seam pair, choice $o$ has seam bit $o\bmod2$
and adjacent bit $\lfloor o/2\rfloor$. The common factor includes the
interior site and horizontal edge, and $t$ if both bits are set.
The upper pair additionally accounts for the bond to the row below.
These rules include precisely the site and edge payments within a
piece other than the seam run prices. In the code the leading ones
in the arrays for site and edge prices are unused. The interior
lists are completed by reflection, with the middle vertical edge
price used once.

At either seam, history 0 is initial or at least three vacancies,
1 and 2 count vacancies after a run, and 3 and 4 are occupied.
A vacancy changes 3 or 4 to 1, then 1 to 2, then 2 to 0. At the third
vacancy read $I_2,I_3$ from the old and new adjacent bits and charge
the squared wide price. This works also for a scan that stops before
that vacancy. In that case $I_3$ is absent and a nonzero $I_2$ would
still be on the frontier at closure. Thus any omitted price is one.

At an ordinary run start take $f=a$ after history 0, or
$f=a p_r p_{4+2r}$ following gap $r=1,2$. Write $C=1$ for history
0 and $C=d^2$ otherwise. Split the start into two positive alternatives
with the same geometry,
$$
3:\ f(C-g/e),\qquad 4:\ fg/e .
$$
History 3 must stop that run, while 4 continues at cost $e$ per cell.
All subsequent vacancies have the same behaviour from either. Hence
a singleton receives $fC$ in total, and for $l\ge2$ the surviving
alternative gives $fg e^{l-2}$. This realizes the reflected singleton
rule with just two active histories. The finite sums count weighted
alternatives, whose combined weight for a set is exactly the specified
modified weight.

Two nonnegative supersolutions bound ordinary scans. At the start of
a column, $F$ dominates its forward image through a column of surviving
transitions plus one at the empty initial state. Just after a bottom
pair, $G$ dominates the backward sum through the rest of that column
and the next bottom pair, with value $G$ on survival, one on acceptance
and zero on rejection. Iterating the respective affine maps from zero
bounds every finite prefix sum and terminating suffix sum by $F$ and
$G$. Taking limits is valid by nonnegativity. In particular, one
initial bottom pair followed by $G$ bounds the entire modified
unmarked sum.

## Inserting a mark and bounding the infinite tail

Work at the layer just after a bottom pair. During the mark use history
3 as a fixed flag with special transitions. Suppress all ordinary charges
for the mark itself, retaining all site and edge factors. An ordinary
run separated from the mark by short gap $r$ pays $p_r$ on that
gap before any index 3 adjustment, plus the reflected singleton factor
if applicable.

* The start vector $S_i$ includes the first marked pair, starting from
  $F$ with an inactive bottom. Index 0 adds all three gap possibilities,
  3 excludes gap one and pays $p_7$ instead of $p_2$ on gap two.
  Index 4 excludes gap two and 5 requires wide. To require
  a vacancy pattern before the mark, propagate $F$ through the
  corresponding vacant-bottom columns and add the initial unit after
  each to include shorter prefixes. For 1 and 7 use two such columns,
  with the first adjacent bit absent for 1 or both absent for 7.
  For 7 also force the marked pair's adjacent bit absent. For 6 pass three vacant-bottom columns, paying $t$ for
  $I_2$ and testing the disjunction at the next pair using both
  adjacent bits. For 2 and 8 begin with bottom inactive four steps
  back and pass three vacant-bottom columns, imposing the $I_3$
  vacancy for 2 or paying $t^{I_3}$ and the $I_2$ multiplier for 8. In all these cases require wide when
  starting the mark. Earlier columns outside the scan are vacant.
  In these constrained passes a missing history has zero mass.
  Starting with the allowed histories, retain all moves from present
  keys and allocate every resulting target. Other keys remain zero
  since the forward update is linear. The empty history is always
  included for the initial unit.
* The suffix $T_{j,1}$ begins just after the last marked pair. The
  bottom must next be vacant. Explicitly check possible restarts at
  distances 2 and 3, using the short-gap tests and the ordinary start
  split with $f=a p_r$. If there is no restart, check the wide mask
  without any wide charge for the mark. For 3 a restart at distance 3 pays
  $p_7$ in place of $p_2$. For 6 the two-bit test and edge payment
  take place at distance 2. If $I_1$ was present, it prevents
  acceptance before this test. For 8 apply the price change at
  distance 2 and edge payment at distance 3. For 2 and 8 require another
  vacancy at distance 4. For 7 impose the first two adjacent vacancies
  and filter the starting layer by its row-one bit to test distance
  zero. After the prescribed steps use $G$. Earlier acceptance fills
  all later positions with vacancies and costs one. The backward
  steps between pairs preserve bottom history, so only its prescribed
  slice needs updating. Restart destinations use the ordinary $G$.
* Let $M$ complete the column and append another marked bottom pair
  in the backward sum, multiplying by $b/e$. The occupied mark prevents
  any intervening acceptance. Require $T_{j,l+1}\ge M T_{j,l}$. Then
  cutting at the first marked pair yields
  $$(b/e)^{l-1}H^{\ast}(l,i,j)\le S_i\cdot T_{j,l}.$$

For lengths one through six the suffixes are separate. At length
seven take a common vector $Y_7$ dominating all $T_{j,7}/p_j$
componentwise. Thereafter use $Y_{l+1}\ge M Y_l$. Nonnegativity and
linearity give $T_{j,l}=p_jY_l$ as valid bounds from length seven
on. Linearity holds on the marked slice since the mark cannot vanish
during a continuation. At the first $m$ for which the rounded next
vector is no larger than $Y_m$, reuse $Y_m$ indefinitely. Failure to
find such a vector is fatal.

Set $C_1=a$ and $C_l=ag/e$ for $l\ge2$. The check for each length is
$$
\frac{b(\beta/b)^l (S_i\cdot T_{j,l}+S_j\cdot T_{i,l})}
{2 C_l p_i p_j d^{[l=1]([i\in\{1,2,7\}]+[j\in\{6,8\}])}}\le Q.
$$
This implies (1) by (2). The verifier checks all 42 ordered price
pairs at every length through $m$. For larger lengths the same
comparison suffices since $\beta=b$.

## Exact arithmetic and independent checks

Run `python3 -I run.py` with Python 3.12 and NumPy 2.2.6. Optimized
Python is refused. The short rational price lists in the program
specify the entire computation. Floating point extrapolation after 19
iterations proposes two arrays only. The four coefficients for each
direction were selected offline. Accumulating a linear combination as
the last four vectors arrive reduces memory use. Even arbitrary proposed integers
would suffice if they pass the range and supersolution checks. The
local checks, including all comparisons in the strip proof, use integers
and rational arithmetic. The cylinder input is the cited theorem.
No extrapolated scalar, tolerance, or asymptotic fit enters the proof.

* The units for $F,S$ are $2^{-45}$ and for $G,T$ are $2^{-34}$.
  For $L=2^{24}$, each price $r$ becomes $k=\lceil Lr\rceil$,
  checked between zero and $2L$. For a discounted left prefix we round up
  again after multiplying the rounded coefficient by the extra factor. Nonnegative inputs and coefficients make
  these replacements safe. A vector entry $x$ becomes
  $\lceil xk/L\rceil$. The fast path uses unsigned multiplication if
  $k\max x<2^{64}-L$, tested with unbounded integers. The ceiling
  offset fits as well, and after the right shift the result is below
  $2^{59}$ and can be read as signed. Otherwise split off the low
  24 bits. The high quotient times $k$ is below $2^{59}$, the low
  numerator including offset below $2^{50}$. The result is at most
  $2x$ even after rounding.
* All input arrays are checked nonnegative signed 64-bit with entries
  below $2^{58}$. The two backward boundary slots, set to the unit and
  zero, meet that limit too. At most six alternatives contribute per
  source, including the two possible start histories for each interior
  bit. Thus even a backward sum is below $12\cdot2^{58}$. For forward
  scatter the sum over all inputs is bounded by
  $2^{24}\sum_x(1+\lfloor x/2^{24}\rfloor)<2^{59}$, checked before
  every such pass. Each shifted array sum fits since its length is
  below $2^{27}$ and each term below $2^{34}$. The outer sum is in
  Python integers. Hence every scatter, including repeated contributions
  in discarded slots, is below $12\cdot2^{59}<2^{63}$. There is
  room for the initial unit. Even the sum of three start groups fits,
  as each group has just two alternatives per input. Subtraction for
  the slack test is between nonnegative signed integers.
* Geometry group ranks are below $2^{26}$ with two extra slots, so
  signed 32-bit destinations suffice. All unsigned geometry operations
  describe fields or flags, independent of the price arithmetic.
  To normalize the suffixes at length seven, divide by $p_j$
  with the same upward rule. For index 7 use $1/(2p_7)$, then
  double in integers. All inputs to normalization are checked below
  $2^{58}$, so even this result is below $2^{60}$, with a separate
  range check before further propagation.
* To store the nine start vectors, check each entry against $2^{48}$
  before saving the low 32 bits. Within each block of $2^{14}$ entries
  also store the index and full value of every entry at least $2^{32}$.
  Restoring these exceptions in signed 64-bit arrays exactly recovers
  each original block before any products are taken.
* Each dot product uses two digits of 24 bits on the start vector
  (checked below $2^{48}$) and two or three on the suffix (below
  $2^{59}$). Blocks have at most $2^{14}$ entries, so a digit
  product sum is below $2^{62}$. Reassembly, division by
  $2^{45+34}$ and all remaining comparisons use unbounded integers
  and exact fractions.
* For $\rho=p/q$ the final strict tests against $U$ are
  $$U^{16q}s^{10q+11p}>2^{6q+5p},\qquad U^{4Dq}J^{4q}>K^p.$$
  Both classes thus have growth rates strictly below $U$. The sum of
  their counts has limsup growth rate at most the larger one, as
  the factor two in twice the larger count has $n$th root tending
  to one. This proves $\lambda<U$.

For independent small cases the program grows every fixed animal by
one boundary cell, translating by its least site and deduplicating.
Deleting a leaf of a spanning tree shows completeness by induction.
The encoding $32y+x$ is unambiguous for these sets and neighbours
since displacements have magnitude at most 10 in either coordinate.
The exploration checks the error count, fair count and recovered sets
for all 50,148 animals of areas 1 through 10. It uses the known count
sequence only as a regression check. Independently, the scan sums an
integer polynomial through area 10 at each width from 4 through 8,
adding four to the perimeter per occupied site and subtracting two per
previously occupied neighbour. At most ten occupied columns and one
padding column suffice. Against enumeration each shape of height $h$
has $\max(0,W-h+1)$ placements. The 27 nonzero area-perimeter
coefficients agree at every width, with total counts 34,183, 73,654,
120,953, 170,662 and 220,776. These diagnostics are separate from
the proof for unbounded size.

## Reproduction

Run `python3 -I /work/run.py` from the mounted evidence directory with
the image `lts-biology-run:ba0c7bb96b07`. Use one CPU, a 2 GiB limit,
a 256-process limit, no network and a read-only mount. The verifier
writes wall seconds, process CPU seconds and Linux peak RSS in KiB
to stderr. It needs only the script. Its stdout must match `claim.json`.

The fixed-count check covers areas one through ten with counts
$1,2,6,19,63,216,760,2725,9910,36446$. The largest ordinary layer
has 16,516,707 entries. Each marked vector has 4,533,582 entries.
The minimum forward and backward slacks were 7,029 and 682 in the
respective integer units. The common tail test passed at length 12.
All 504 comparisons passed, with the largest ratio rounded up to
999,972,124 billionths at length 1 for indices $(0,0)$.

In the successful repeat run the program reported 224.64 seconds wall
time, 217.88 CPU seconds and 1,048,632 KiB peak RSS, about 1.00 GiB.
The process exited 0. A run of the same code under heavier contention
also passed but took 306.49 seconds, so the wall time varies.

| Step | Elapsed seconds in repeat run |
|---|---:|
| Scalar tests and small counts | 3.07 |
| Build geometry and transition groups | 15.61 |
| Construct and check forward vector | 56.26 |
| Insert marked starts | 14.41 |
| Construct and check backward vector | 49.91 |
| Check marked lengths and common tail | 85.38 |

The only stdout line was

```json
{"interval": ["200126588000000001/50000000000000000", "83159/20000"]}
```

Additional development checks were separate from the verifier. For
helical widths 3, 5 and 27, enumeration through area eight tried every
subset of eligible gaps and checked the decoder on 19,045, 35,391
and 37,036 instances respectively. A separate three-row strip test
took connected subsets of a four-by-four box and a five-by-three box
touching the bottom and left edges, testing both phases in each box.
It checked that the restored edges were distinct and absent from all
pieces. The 27,810 placements included 626 restorations at a gap of
one and 56 at a gap of two. These finite tests help catch errors in
the reasoning. Neither replaces the argument for arbitrary area.

For comparison, an unchanged #416 run in the same image with the same
limits exited 0 after 384.19 seconds, peaking at 1,454,392 KiB. The
graph finished at 19.36 seconds, the forward check at 69.67, the starts
at 90.47 and the backward check at 141.63. Its nine separate marked
tails ran through 384.12 seconds, accounting for 242.49 seconds.
The lower endpoint in that script is a literal, with no cylinder
computation to time. The new verifier reduces the number of separate
length calculations and the amount of stored history. These measurements
come from different runs on a shared host, so the timing difference
also reflects changes in host load.
