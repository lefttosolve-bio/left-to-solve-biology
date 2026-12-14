# Shorter margins in cylinder lifts and a second estimate for single children

The interval is $[4.00253176000338,4.157807]$.

This extends [#576 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/576).
The proof and verifier below adapt its transfer code and exposition.
The lower argument reserves 12 positions at each end of a segment
to keep all edges crossing a long core change inside that segment.
Vacancies forced just outside an end block improve the
count again. These two estimates reduce the required density threshold
denominator from 4132 to 3271. In other words, it suffices to retain
sets with at least one short change per 3271 occupied projections.
The increment over the published
cylinder theorem is $338/10^{14}$.

For pieces with exactly one child, the 16-row upper computation uses
a separate bound for each child length and pair of endpoint tests.
A second, ten-row transfer bounds
the resulting savings together with the loss from averaging reflections.
All these terms are recomputed. The actual seam charge is smaller than
the parameter used to sum marked continuations.

**Verification scope.** Run `python3 -I run.py` in the specified
Python 3.12 image with NumPy 2.2.6. There is one verification path.
It reads no tables, vectors or data files. All calculations use
integer arrays, Python integers and rational numbers. The sole
external numerical theorem is the published width-27 cylinder
bound of Barequet, Rote and Shalah cited below. The program proves
the increment over that input. It does not regenerate their
cylinder eigenvector.

## Counting convention and credits

A fixed animal is a finite nonempty edge-connected set of cells of
$\mathbb Z^2$ modulo translation. Rotations and reflections act on these
classes. Write $n$ for area and $P$ for the number of exposed unit edges,
including edges of holes. The arguments bound the limsup of the $n$th
roots of the counts, which gives the stated bounds for the limit in
the question.

The published cylinder estimate is due to Barequet–Rote–Shalah.
For background see [Barequet–Barequet (2015)](https://eurocomb2015.w.uib.no/files/2015/08/endm1903.pdf)
on upper bounds, [Barequet–Shalah–Zheng (2019)](https://doi.org/10.1007/s10878-018-0336-0)
on the related triangular lattice, and Klarner–Rivest (1973) on
twig enumeration. No enumeration tables from those papers are used.
The reference sometimes given as #422/#416 (mrcoven94-1) is
[#416](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/416)
in this repository. [#422](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/422)
concerns a different problem.
The lower construction extends the gap injection of #478 and the
normalized gap weights used by [#503 (Nyovelt)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/503).
The short-change transfer replaces the vertical-density estimate.
The upper decomposition, scan and perimeter argument are adapted
from [#478 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/478)
and [#416 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/416).
For the earlier convolution bound see [Vuong Bui](https://arxiv.org/abs/2511.00461).
The scan adapts the packed geometry by
[#400 (TheBeems)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/400).
Credit also goes to the preceding submissions by
[#397 (xor2k)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/397),
[#238 (mnewlin)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/238)
and [#206 (TheBeems)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/206).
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

Call a gap between consecutive occupied projections a change when the
two lifted heights differ. Each gap has length at most 27, since some
edge crosses the cut. Call a change short if its length is at most 14.
All of this refers to the particular lift. A quarter turn preserves
the class of all plane animals, but need not preserve injectivity under
$f$ or the family of chosen lifts. We use no rotation argument here.

### A weighted count of segments

Split the projection word at every short change. A segment records only
its relative occupied projections, with the first at zero and both ends
occupied. There is no need to reconstruct the lift from a segment.
The list of such words and the separating gap lengths determines the
quotient set, which in turn determines the lift. We give a uniform
upper bound $B_0$ on the sum of $z_0^{\#\text{occupied}}$ over possible
distinct segments, with $R=3.94$ and $z_0=1/R$. Counting several possible
descriptions of a word only increases the sum.

In a segment with endpoints $u,v$, take the occupied projections in
$[u+12,v-12]$ as the core. Group the core into maximal consecutive
blocks of equal height, reading just the occupied projections. Each
change within this core is upwards by exactly one. Indeed some
occupied edge crosses it, necessarily vertical since its gap is at
least 15. For a change from $t$ to $t+d$ a crossing vertical edge starts
at or after $t+d-27\ge t-12$ and ends at or before $t+27\le t+d+12$.
Both projections therefore belong to the segment. An interval of
length 27 in the segment cannot contain two
changes, since each has length at least 15. Its endpoints therefore
witness precisely this one change, and the higher projection of the
vertical edge is one row higher. Thus the blocks are successive rows.
If a block ends at projection $t$ and the next begins at $t+d$,
its first column relative to the last column of the preceding row is
$d-27$, in $[-12,0]$.

For any such block with extreme projections $p,q$, every integer of
$[p+27,q-27]$ must be occupied. Otherwise an edge crossing the vacancy
has to be vertical, with both projections in $[p,q]$, where their
heights would be equal. Consequently one block, counting positions
relative to its start, has weight sum at most
$$
T=z_0+z_0^2\sum_{j=0}^{52}(1+z_0)^j+
 z_0^2(1+z_0)^{52}\frac{z_0}{1-z_0}.
$$
The three terms treat lengths 1, 2 through 54, and 55 or more.

For two or more blocks the first and last admit a smaller bound.
Let $q$ be the last projection of the first block. The next 14
projections are empty. If a vacancy lay in $[p+27,q-12]$, an edge
crossing it would be vertical. Its lower projection would be at least
$p$, and its upper one at most $q-12+26=q+14$. The empty interval
forces the upper projection to be at most $q$, a contradiction since
the two endpoints in the block are at equal height. Reversing the
projection gives the same conclusion for the last block with the
margins exchanged. Now only 37 intermediate bits are free once the
span reaches 39 positions. The bound for either end block becomes
$$
T_e=z_0+z_0^2\sum_{j=0}^{37}(1+z_0)^j+
 z_0^2(1+z_0)^{37}\frac{z_0}{1-z_0}.
$$

### Scanning the intermediate blocks

For at least two blocks, pay $T_e$ separately for the first and last.
The following transfer counts the intervening blocks with all choices
of inter-block shifts, including the shift into the last block.
Put $w=13$. Start with a fictitious wired row of $w$ occupied sites
ending at the end of the first block. This contracts the prefix and
even fills missing frontier sites. Stop just after choosing the
first column of the last block, before reading its occupancy.

To justify this boundary convention, every projected edge crossing
a core change crosses just that one change. Its lower end is in the
last 13 positions before the gap, its upper end in the first 13
positions after it, and the edge joins equal columns. At the first
change this may involve sites in the left margin, all covered by the
fictitious row. At the last change the target might be in the right
margin, for which we impose no further conditions. No edge can skip
an intermediate block. Within an intermediate block all edges are
horizontal. Contracting the entire prefix, including any components
that are not yet connected, can only add connections.

Here is the invariant for `transfer`. The frontier contains $k$ remaining
old positions followed by $w-k$ positions of the current row, left
padded with zeros. The first old site, when present, is below the
next query. Nonzero labels give connectivity in the scanned part,
canonicalized in order of first appearance. At a row end we may
discard the remaining old positions and left pad the current row to
$w$. Choosing the new start $i$ positions from the left drops that
prefix of the padded row, puts the remaining $w-i$ positions in the
old part and initializes the new part with zeros. This corresponds
to gap $15+i$. The first query of the new row must be occupied.
A row can end only on an occupied site.

An occupancy joins the left and lower classes, taking either class
if only one is present and a new label if neither is present.
A vacancy does not join anything. Each query drops the first
position and appends the answer. Once $k=0$ this slides a window
along the new row. Any position lost in that slide is too far left
to touch the next row even if the current row ends immediately.
The tests in `survives` never allow a class to disappear. In an
occupied move the dropped lower site, if present, is represented by
the new site. For a slide the code also allows retaining its class
through the left neighbour. At a row change, old sites and skipped
positions cannot have any further neighbours in the unscanned part.
Only the current row can touch the following row.

These rules retain all required sequences. At each cut before stopping,
some unscanned site still remains, at least in the last block. In the
connected lift each component of the scanned prefix has an edge to
the future. The crossing observations above keep all possible source
sites represented, including at the final choice of start. Adding the
dummy prefix cannot cause loss of a required class. In particular
a component connected to the prefix is still represented if its only
remaining edge to the future is from another site of the prefix.
The dummy row itself remains represented across the first change
by an actual crossing. This also explains why a single isolated
block was counted separately.

For state $s$ let $N_s,Y_s$ be its vacancy and occupancy successors,
and $D_s$ the list of start choices. Rejection has value zero.
With $P/Q_{\rm row}=R$, the integer test in `core_bound` computes a vector $x$
and a positive integer $c$ satisfying
$$
P x_s\ge P x_{N_s}+ Q_{\rm row} x_{Y_s}
           + P\sum_{d\in D_s}(x_d+c).
$$
It first checks $c=1$, then takes a common integer slack per start
choice. The power iterations only propose this vector. By induction
on a finite step cutoff, $x_s/c$ bounds the weight of paths that
stop at a start choice, since each such choice can terminate or
continue. Taking the increasing limit covers unbounded paths of
finite length. There are 1,274,754 states and the initial bound,
rounded up, is $M=4615254911$.

For the proposal start with $10^{13}$ on each non-rejected state
and zero on rejection. Each of 115 iterations adds the vacancy
value, the ceiling of the occupancy value divided by $R$ and the
sum over start choices. The last sum uses groups of at most 13
nonnegative entries. If the previous maximum is $A$, the verifier
checks $15A<2^{63}$ and $Q_{\rm row}A+P<2^{63}$ before the step,
so all signed 64-bit products, sums and ceiling offsets fit.
The positivity check and the final affine inequalities use Python
integers directly on the original transition lists, independent of
the array representation of these groups.

### End corrections and growth rate

If the core is empty, an interval of 27 vacant positions between
occupied endpoints is impossible. Hence the segment length is at
most $12+26+12=50$. Allow 51 lengths and 24 free margin bits, including
the case of overlapping margins. Otherwise record the first and last
12 bits and, on each side, the distance from the nearest occupied
margin site to the extreme core site. Each margin includes the occupied
segment endpoint and each distance has at most 27 choices. Together
with the core description this recovers the word. Thus
$$
 B_0=(1+z_0)^{24}\left(51+27^2(T+T_e^2 M)\right).
$$

With $k$ short changes the total weight is at most
$B_0(14B_0)^k$. Set $m=3271$. For $k<n/m$ the count at area $n$
is bounded by $(n+1)B_0 R^n(14B_0)^{n/m}$. The exact test
$14 B_0 R^m<C^m$ puts its limsup growth below $C$. Therefore
the retained quotient sets with at least $n/m$ short changes
have limsup growth at least $C$.

### Filling short changes

Independently at each short change $s,s+d$, either do nothing or adjoin $d$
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

Set $L=4.00253176000338$ and $w_d=3L^{d-14}/4$ for $1\le d\le14$.
The code checks $\sum w_d\le1$ and
$$
1+w_d L^{-d}=1+3L^{-14}/4>(L/C)^{3271}.
$$
For a retained set of area $n$, sum over all fillings the products
of the list weights times $L^{-\text{output area}}$. This gives
at least $L^{-n}(1+3L^{-14}/4)^{n/3271}$ by independence of the
choices. Summed over retained inputs this diverges by the limsup
bound and the strict comparison. The preimage weight bound implies
that $\sum A(n)L^{-n}$ diverges, hence $\lambda\ge L$.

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

Use $\rho=63/40$, $\beta=0.29084$, $Q=1.1417$ and $b=0.291154$.
The marked scan uses $b$ for its tail test. The seam payment uses
$\beta$. All terminating decimals are exact.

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
multipliers. There are no endpoint restrictions at the root. A first sufficient condition is a
finite unmarked ordinary sum modulo horizontal translation together with
$$
\beta^l H(l,i,j)\le Q X(l,i,j) \qquad(l\ge1). \tag{1}
$$

We will weaken (1) below. To see its sufficiency, orient a call's mark at the bottom by reflection.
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

### Reusing the slack on a single child

Write $\bar H=(H^\ast(l,i,j)+H^\ast(l,j,i))/2$. The strip scan
below supplies an upper bound $U_{lij}$ on $\bar H$ for each
length and pair. For $1\le m\le8$ form
$$
 R_{muv}=\max\left(0,1-\frac{\beta^m U_{muv}}{Q X(m,u,v)}\right).
$$
For a singleton with $u=7$ use one in place of $U$ here.
In this case the mark cannot have an interior neighbour and is
the entire piece. Set $R=0$ for other lengths. These numbers are
called `rebate` in the program.

We now prove the inductive bound $X$ for every depth using a weaker
test than (1). Assume the bound through depth $k-1$, starting with
zero for a subtree with no available depth. Any child with at most
$k-1$ levels also satisfies the uncorrected one-step estimate
$\beta^m U_{muv}/Q$. Indeed, the earlier summation over its children
only requires the $X$ bounds through depth $k-2$. For an empty
subtree the assertion is automatic. Taking the smaller of the two
estimates bounds that child by $X(m,u,v)(1-R_{muv})$.

Apply this saving only to pieces with exactly one ordinary run and
only in the finite subfamily described next. No sibling follows
that run, so the two child codes are fixed by the piece and its
incoming tests. In particular there is no interaction with the rule
that reduces a later sibling's price. In the index 3 case, use the
actual code 7 on the sole child across a two-vacancy gap. The
multiplier already in $H$ turns the ordinary price into precisely
the corresponding $X$. For every other piece retain the earlier
$X$ bound. Write $H'$ for the resulting majorant before paying
$\beta^l/Q$ for the mark. It suffices to check
$\beta^l H'(l,i,j)\le Q X(l,i,j)$ in place of (1). This proves
the step at depth $k$. All inputs to $R$ are fixed before the
induction, so this argument needs no assumption of convergence.

### Lower bounding the savings

In `reflection_gain` all the counted pieces lie in rows 0 through 9 of
the original strip. Row 9 carries the usual **interior** charges.
Besides the bottom mark of length one through four, they have exactly
one ordinary run, also on the bottom, of length $m$ between 1 and 8.
Count first the case with this run to the right, starting at distance
$r$ from the mark's right endpoint. Keep the two endpoint tests $i,j$
on the mark. Left-right reflection gives the case with the run on
the left by exchanging $i,j$. These two families are disjoint.

Let $o$ be the outer wide price of the ordinary run. If the inner
end is also wide call its price $u$. Write $V$ for all common factors
of the reflected pair, including the site and edge prices,
$A(m)$, the mark tests' multipliers and, on a short gap, the
factor $p_{r-1}$ (adjusted to $p_7$ for index 3 at distance 3).
Let $R$ be the rebate for the child's own length and codes. The
outer code is always the wide code. The inner code is the wide code
of the inward mask for $r\ge4$. For $r=2,3$ it is $r-1$ unless the
adjustment just described selects 7. The arithmetic mean minus the
reduced contribution to $H'$ is exactly
$$
V\begin{cases}
 (1-d^{[m=1]}o)^2/2+d^{[m=1]}oR,&r=2,3,\\
 (u-o)^2/2+uoR,&r\ge4.
\end{cases}
$$
Indeed on a short gap the two directional factors are
$d^{2[m=1]}o^2$ and 1. On a wide gap they are $o^2$ and $u^2$.
The geometric mean factor in either case is multiplied by $1-R$.
Every saving is nonnegative. A lower sum over any subset therefore
suffices, with no correction needed for the remaining pieces.

Here are details of the lower sum $G(l,i,j)$ for the right-hand family.

* The column scan below is run forwards through the mark and backwards
  to its right. There are up to 32 columns of free interior at each
  extreme beyond the three test columns. The bottom is vacant
  except for the two specified runs. The left scan includes shorter
  prefixes by adding the empty unit at each possible starting column.
  The backward scan accepts through the end of the free suffix. Accepting
  earlier represents implicit vacancies. Where subsequent prescribed
  bits might conflict with acceptance the program suppresses it.
  This can discard contributions, which is safe for a lower sum.
  In particular, the scan never accepts before the ordinary run.
* On the left the three distances are read in order 3, 2, 1. On
  the right the ordinary run's outer mask is fixed by two bits
  at distances 3 and 2. Then the run is read backwards. Combine
  the four possible outer masks using the displayed losses,
  keeping the inner mask separate in the wide case.
* For $r=2,3$ use the allowed restart test and charge the short
  factor. For $r=4$ indices 2 and 8 prohibit the restart. For
  $4\le r\le6$ the inner mask bits are at distances $r-2,r-3$
  from the mark. Apply any mark tests at those same positions,
  counting each column once. The ordinary run's near vacancy at
  $r-1$ needs no interior test for $r\ge5$. For $r=4$ the only
  tests of $I_3$ are already excluded by the restart prohibition.
  For $r\ge7$ there are two disjoint three-column windows separated by
  zero through 31 free bottom-vacant columns. The recurrence for
  `far` sums those 32 possibilities once each.
* `gap_step` imposes adjacent vacancies and extra edge and price
  factors at the distances in the table. For index 6 the factor
  $p_7/p_1$ is always included, a lower bound even if neither bit
  is present. For index 7 the additional $I_0$ test is made at
  the first marked pair on the left and by filtering the last
  marked pair on the right. Products of the prefix and suffix
  entries count compatible scans at that cut. Each accepted scan
  fixes its two runs, lengths, masks, starting and stopping
  columns. None is counted twice.
* Here we round **down**. With $S=2^{66}$, a nonnegative factor
  $f$ is replaced by $\lfloor Sf\rfloor/S$ and the result of
  each multiplication is rounded down again to a multiple of
  $1/S$. Vector entries are nonnegative integers in these units.
  The final dot product uses denominator $S^2$. All arithmetic
  uses Python integers and fractions.

For $1\le l\le4$ set $D_{lij}=G(l,i,j)+G(l,j,i)$, using the
corrections just computed. For $l\ge5$ take $D_{lij}=0$.
Consequently
$$
 \frac{\beta^l H'(l,i,j)}{X(l,i,j)}
 \le \frac{\beta^l (U_{lij}-D_{lij})}{X(l,i,j)}.
$$
When $i=7,l=1$ use $\beta/X$ directly and check $U_{lij}\ge1$.
The verifier compares every resulting ratio with the same fixed $Q$.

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
class and relabel. Both the scalar `move` used for the reflection
corrections and the vectorized `_update` used for the 16-row scan
fold all four disagreement bits onto the low bit of the field
to test equality. The scalar code isolates the low flag and uses
its bit length. In the vectorized code unsigned subtraction
modulo $2^{64}$ isolates that flag in the same way. The residues
of $16^i$ modulo 67 for $0\le i<16$ are checked to be nonzero and
distinct. They identify the row of a nonempty match mask. A zero
mask uses a separate closure rule. The special words $2^{64}-1$
and $2^{64}-2$ cannot be regular frontiers because their low
fields exceed one. They become signed indices $-2,-1$ before
the grouping step.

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

For lengths one through seven the suffixes are separate. At length
eight take a common vector $Y_8$ dominating all $T_{j,8}/p_j$
componentwise. Thereafter use $Y_{l+1}\ge M Y_l$. Nonnegativity and
linearity give $T_{j,l}=p_jY_l$ as valid bounds from length eight
on. Linearity holds on the marked slice since the mark cannot vanish
during a continuation. At the first $m$ for which the rounded next
vector is no larger than $Y_m$, reuse $Y_m$ indefinitely. Failure to
find such a vector is fatal.

In real units the arithmetic mean bound used above is
$$
 U_{lij}=\frac{(e/b)^{l-1}}{2}
       (S_i\cdot T_{j,l}+S_j\cdot T_{i,l}).
$$
This undoes the normalization for the $l-1$ continuations.
The code computes all 42 ordered ratios at each length through $m$.
For $l\ge m$, $U_{lij}$ using the frozen vector grows by a factor
$e/b$ per step and $X(l,i,j)$ grows by $e$. Hence the ratio after
multiplication by $\beta^l$ changes by the factor $\beta/b\le1$. No reflection correction
is subtracted in this range. This proves that the finite maximum
covers all lengths.

## Integer arithmetic in the strip calculation

The proposal for each ordinary vector uses 19 integer iterations.
The last four are combined with fixed signed coefficients of
denominator $10^8$. These parameters only select candidate vectors.
The code requires nonnegativity and checks one whole unperturbed
column against each proposal, including the source or terminal term.
Failure in any coordinate rejects the certificate.

Before perturbing, entries are checked below $2^{51}$. The added
term is $\lceil 7x/200000\rceil$ plus 10556 or 688, with an
additional forward unit at the empty initial state. These operations
fit in signed 64 bits. The proposal entries used for extrapolation
are below $2^{52}$. For a signed numerator $k$ with
$|k|<81\cdot10^8$ the code splits each entry at $10^8$ and computes
$$
 \lfloor x/10^8\rfloor k+
 \lfloor (x\bmod 10^8)k/10^8\rfloor.
$$
The low product has magnitude below $81\cdot10^{16}$. The high
product has magnitude below $81\cdot2^{52}$. Even the sum of
four rounded terms fits in signed 64 bits.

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
  To normalize the suffixes at length eight, divide by $p_j$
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

## Final scalar tests

For $\rho=p/q=63/40$, the fixed $Q$ in the placement formula, and $U=4.157807$,
the strict tests are
$$
 U^{16q}s^{10q+11p}>2^{6q+5p},\qquad
 U^{4Dq}J^{4q}>K^p,\qquad 0<K<1.
$$
Both perimeter classes have growth rate strictly below $U$.
The sum of their counts has limsup growth at most the larger of
the two rates.

## Reproduction and checks

From the working directory with the staged directory alongside it, run

```sh
docker run --rm --network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 \
  --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges \
  -v "$PWD/../klarner4_stage/run.py:/work/run.py:ro" -w /work \
  lts-biology-run:ba0c7bb96b07 timeout -k 5 600 python -I run.py
```

The output is

```json
{"interval": ["4.00253176000338", "4.157807"]}
```

The program writes only the JSON claim to stdout. It reports integer
elapsed milliseconds and peak RSS in KiB to stderr, along with the
two minimum slacks, the stopping length and each length's largest
corrected ratio rounded upwards in units of $10^{-10}$. It compares each
unrounded rational ratio to the fixed value $Q=1.1417$.

The sandbox output matched `claim.json` byte for byte. The verifier
checked 504 ratios before reusing the tail at length 12. The largest
ratio was at length 3 with codes $(2,6)$ and rounded up to
$1.1415147291$ at ten decimal places. The minimum integer slacks
for the forward and backward inequalities were 8425 and 407.

On local sandbox run 1, the verifier reported 510,612 ms through the
last comparison and 1,036,888 KiB peak RSS. The highest observed
cgroup `memory.peak` reading was 1,063,874,560 bytes.

On local sandbox run 2, the verifier reported 214,595 ms through the
last comparison and 1,044,456 KiB peak RSS. The highest observed
cgroup `memory.peak` reading was 1,062,211,584 bytes.

The two optimization modes `python3 -O -I run.py` and
`python3 -OO -I run.py` both exited with status 1 and empty stdout
in this image.

Separate development checks compared the packed computation with
a scalar implementation using Python integers at widths 5 through 8
with reduced test prices. All marked records agreed exactly.
Tests of fixed-point multiplication and the split dot products
also agreed with unbounded integer arithmetic, including inputs
requiring the high digits.

The default checks also include the following finite tests.

* Generate quotient sets by adjoining one neighbour and translating
  the minimum to zero. Through area 8 at widths 3, 5 and 27 try
  every subset of all changes, including those longer than the
  cutoff. The decoder recovers the original lift on 19,045, 35,391
  and 37,036 inputs respectively. At widths 3 and 5 the checks
  also trace the core decomposition through the row transfer with
  short-change cutoff $\lceil w_{\rm cyl}/2\rceil$.
* Generate plane animals through area 10 in the same way. At each
  size removing a leaf of a spanning tree proves that the previous
  size suffices for generation. The counts are
  $1,2,6,19,63,216,760,2725,9910,36446$. A stride of 32 separates
  the rows since the displacements from the origin are at most
  10 in either coordinate. Check the perimeter transcript inequalities
  and recovery on all 50,148 sets. In each strip of width 4 through
  8 independently compare the full area-perimeter polynomial through
  area 10 to this list, weighted by the number of vertical placements.
  The scan adds four perimeter edges per site and subtracts two
  per earlier occupied neighbour. Eleven columns suffice including
  the terminating vacancies.

In a separate test, 5,000 connected width-27 inputs grown randomly
or from stacks of overlapping intervals yielded 17,429 segments.
The revised check visited 52,212 intermediate blocks. The longest
trace in one segment had 24 intermediate blocks.

A four-row check independently enumerated columns and merged adjacent
occupied cells for marks of lengths 1 through 4, ordinary run lengths
1 and 2, distances 2 through 7 and one free column at either end.
To test the child-code lookup it used a different rational rebate
$(100m+10u+v)/500$ for each length and pair of codes. Across all
324 mark cases, the rounded-down correction never exceeded the
independent sum and fell short by less than $10^{-12}$. Both versions
used the unconditional index 6 factor for this check.

These finite tests are diagnostics. The counting arguments and
the inequalities for the infinite tails give the bounds for arbitrary
area.
