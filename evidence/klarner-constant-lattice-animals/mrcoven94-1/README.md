# A 16-row upper bound for Klarner's constant

The interval is $[400253/100000,103969/25000]$. The strict upper
bound is 4.15876. The split is at $\rho=30/19$, with
$\beta=0.29089$, $b=0.291$, $Q=1.14636$. All input decimals are
exact. The main savings come from pricing occupied edges by row and
using one call's observed cells to restrict the next call across the
same seam.

## Counting convention and sources

A fixed animal is a finite nonempty edge-connected subset of the square
lattice modulo translation. Rotations and reflections act on these
classes. Write $n$ for area and $P$ for the number of exposed unit edges,
including edges of holes. We bound the limsup of the $n$th roots of
the counts, so the proof does not require a ratio-limit theorem.

The lower endpoint comes from [Barequet, Rote and Shalah](https://geometry.stanford.edu/lgl_2024/papers/brs-lg4-15/brs-lg4-15.pdf)
(Section 6), as in the problem. The computation certifies the new upper
endpoint. Its starting points are [woud420-10, desk #3485](https://github.com/woud420/left-to-solve-biology/tree/8858c704f57949766fb3a4952b67b0a9677c143f/evidence/klarner-constant-lattice-animals/woud420-10),
the perimeter ideas of lucasfreund2-cmd (#4164) and darbybailey (#4355),
and [TheBeems-2, PR #400](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/400).
The packed geometry routines through `geometry` come from #400. We use
its priority exploration and its reflection method. The pair weights,
conditional prices linking successive calls, single-cell run correction,
and sharing of geometric transitions across histories are important for
this calculation.

## Small perimeter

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
missing, but $v_1=v_D=t\le1$. Omitting it only increases the weight.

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
| 3 | wide | $S_2$ | 1 |
| 4 | wide | $S_3$ if $S_2=0$ | 1 |
| 5 | wide | $S_2,S_3$ | 1 |
| 1 | first, gap one | $S_2,S_3,I_2$ | 1 |
| 2 | first, gap two | $S_2,S_3,S_4,I_3$ | 1 |
| 6 | second, gap one | $S_2,S_3$ | $p_7/p_1$ if $I_1=1$, else 1 |
| 8 | second, gap two | $S_2,S_3,S_4$ | $p_7/p_2$ if $I_2=1$, else 1 |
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
  If the earlier run is the mark itself we simply use index 1 or 2.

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
comes first. A short gap incident to the mark has only $p_r$ and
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
the sum for the current call, including that possible factor, is at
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
nonempty left neighbour's label is at most the current row and the
neighbour below has smaller minimum, or both already agree. Taking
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
run separated from the mark by short gap $r$ pays only $p_r$ on that
gap, plus the reflected singleton factor if applicable.

* The start vector $S_i$ includes the first marked pair, starting from
  $F$ with an inactive bottom. Index 0 adds all three gap possibilities,
  3 excludes gap one, 4 excludes gap two and 5 requires wide. Index
  6 takes wide with the multiplier on the old adjacent bit. To require
  a vacancy pattern before the mark, propagate $F$ through the
  corresponding vacant-bottom columns and add the initial unit after
  each to include shorter prefixes. For 1 and 7 use two such columns,
  with the first adjacent bit absent for 1 or both absent for 7.
  For 7 also force the marked pair's adjacent bit absent. For 2 and
  8 begin with bottom inactive four steps back and pass three
  vacant-bottom columns, imposing the $I_3$ vacancy for 2 or the
  multiplier at $I_2$ for 8. In all these cases require wide when
  starting the mark. Earlier columns outside the scan are vacant.
* The suffix $T_{j,1}$ begins just after the last marked pair. The
  bottom must next be vacant. Explicitly check possible restarts at
  distances 2 and 3, using the short-gap tests and the ordinary start
  split with $f=a p_r$. If there is no restart, check the wide mask
  without any wide charge for the mark. The multipliers for 6 and 8
  are applied at distances 1 and 2. For 2 and 8 require another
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

For each index the code actually finds $L_j\ge2$ at which the
upward-rounded next vector is componentwise no larger than the
current one. Therefore $M T_{j,L_j}\le T_{j,L_j}$ and that vector can
be reused for all later lengths. With $C_1=a$ and $C_l=ag/e$ for
$l\ge2$, (1) follows from (2) if
$$
\frac{b(\beta/b)^l (S_i\cdot T_{j,l}+S_j\cdot T_{i,l})}
{2 C_l p_i p_j d^{[l=1]([i\in\{1,2,7\}]+[j\in\{6,8\}])}}\le Q .
$$
The verifier checks all 42 ordered price pairs at every length through
the largest cutoff, freezing each vector at its own cutoff. Thereafter
only $(\beta/b)^l$ varies, and $0<\beta\le b$. This proves all lengths.

## Exact arithmetic and independent checks

Run `python3 -I run.py` with Python 3.12 and NumPy 2.2.6. Optimized
Python is refused. The short rational price lists in the program
specify the entire computation. Floating point extrapolation after 26
iterations proposes two arrays only. Even arbitrary proposed integers
would suffice if they pass the range and supersolution checks. Every
inequality used for certification is recomputed with integers.
No extrapolated scalar, tolerance, or asymptotic fit enters the proof.

* The units for $F,S$ are $2^{-45}$ and for $G,T$ are $2^{-34}$.
  For $L=2^{24}$, each price $r$ becomes $k=\lceil Lr\rceil$,
  checked between zero and $2L$. For the discounted left prefix of
  index 8 it suffices to round up again after multiplying the rounded
  coefficient by $p_7/p_2$. Nonnegative inputs and coefficients make
  these replacements safe. A vector entry $x$ becomes
  $\lceil xk/L\rceil$. Below $2^{37}$ the direct numerator with
  rounding offset $L-1$ is below $2^{63}$. Otherwise split off the low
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
  signed 32-bit destinations suffice. All unsigned word operations
  describe fields or flags, independent of the price arithmetic.
  Each dot product uses three digits of 20 bits on both operands,
  checked below $2^{59}$. Blocks have at most $2^{16}$ entries, so
  a digit product sum is below $2^{56}$. Reassembly, division by
  $2^{45+34}$ and all remaining comparisons use unbounded integers
  and exact fractions.
* For $\rho=p/q$ the final strict tests against $U$ are
  $$U^{16q}s^{10q+11p}>2^{6q+5p},\qquad U^{4Dq}J^{4q}>K^p.$$
  Both classes thus have growth rates strictly below $U$. For example, the first inequality already
  holds with $U=4158147/1000000$. The sum of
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

## Observed verification

The official `tools/oma.sh check klarner-constant-lattice-animals`
Docker run on this host exited 0 in 177 seconds with a one-CPU quota,
2 GiB limit, read-only filesystem and no network. Linux
`resource.getrusage(0).ru_maxrss` reached 1,441,756 KiB (about 1.375 GiB).
Timings and memory use can vary. The program logs seconds and peak
KiB on stderr. Its only stdout line was

```json
{"interval": ["400253/100000", "103969/25000"]}
```

The largest ordinary layer contained 16,516,707 entries. The minimum
prefix and suffix slacks in their respective integer units were 6,066
and 683. There were 4,533,582 entries per marked vector. The nine tail
cutoffs in index order were 11, 13, 13, 11, 11, 12, 12, 15, 13.
Of the 630 extension comparisons the largest ratio to the permitted
price, including the seam adjustment, rounded up to 999,968,129
billionths at length one. The separate `biology_claim.py` comparison
with the problem JSON also exited 0 and reported `target established`.
These tools check reproducibility and the stated numerical target.
The mathematical justification for the computed inequalities is above.
