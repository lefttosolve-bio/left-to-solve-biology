# Filling empty regions of cylinder lifts and pricing return calls

For `mrcoven94-5` the claimed interval is $[4.00253176275,4.15749]$.

This extends [#608 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/608)
and [#576 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/576).
The strip construction, parts of the exposition and verification code
come from those submissions.

For the lower bound, each sufficiently short change in a lifted set
leads to two sites with inconsistent lifts and an empty region between
them. We count connected fillings of this region, including ones that
branch off a shortest path. A weighted count of disjoint windows pays
for decoding the changes. A 14-position transfer controls the parts
between windows. This gives an increment of $275/10^{11}$ over the
published cylinder estimate.

For the upper bound, a call back into the previous strip must avoid
some sites of that strip. We price these return calls with two passes
of a ten-row scan, then test all endpoint pairs in a sixteen-row scan.
We set $L=4.00253176275$ and use $4.15749$ for the upper endpoint.
The calculations use integer arrays, Python integers and fractions.
The sole external numerical bound is the width-27 cylinder theorem
described below. Its large eigenvector computation is not repeated.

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

For the pattern insertion approach see [Neal Madras (1999),
A pattern theorem for lattice clusters](https://arxiv.org/abs/math/9902161).
Here the density and decoding estimates are explicit. We also
credit [Barequet–Shalah](https://arxiv.org/abs/1906.11447) for
the development of the Klarner–Rivest twig bounds.

## Lower bound by filling empty regions in a lift

Project by $f(x,y)=x+27y$. The quotient graph has vertex set $\mathbb Z$
and steps $\pm1,\pm27$. Let $c_n$ count its connected $n$-sets translated
to have minimum zero. The external input is
$\limsup c_n^{1/n}\ge C=4.00253176$, from the width-27 computation of Barequet,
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
edge crosses the cut. Call a change short if its length is at most 13.
All of this refers to the particular lift. A quarter turn preserves
the class of all plane animals, but need not preserve injectivity under
$f$ or the family of chosen lifts. We use no rotation of the lift here.

### A weighted count of segments

A segment is any consecutive part of the occupied list without an internal short change. It records only
its relative occupied projections, with the first at zero and both ends
occupied. There is no need to reconstruct the lift from a segment.
We give a uniform upper bound $B_0$ on the sum of $z_0^{\#\text{occupied}}$ over possible
distinct segments, with $R=3.93$ and $z_0=1/R$. Counting several possible
descriptions of a word only increases the sum.

In a segment with endpoints $u,v$, take the occupied projections in
$[u+13,v-13]$ as the core. Group the core into maximal consecutive
blocks of equal height, reading just the occupied projections. Each
change within this core is upwards by exactly one. Indeed some
occupied edge crosses it, necessarily vertical since its gap is at
least 14. For a change from $t$ to $t+d$ a crossing vertical edge starts
at or after $t+d-27\ge t-13$ and ends at or before $t+27\le t+d+13$.
Both projections therefore belong to the segment. An interval of
length 27 in the segment cannot contain two
changes, since each has length at least 14. Its endpoints therefore
witness precisely this one change, and the higher projection of the
vertical edge is one row higher. Thus the blocks are successive rows.
If a block ends at projection $t$ and the next begins at $t+d$,
its first column relative to the last column of the preceding row is
$d-27$, in $[-13,0]$.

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
Let $q$ be the last projection of the first block. The next 13
projections are empty. If a vacancy lay in $[p+27,q-13]$, an edge
crossing it would be vertical. Its lower projection would be at least
$p$, and its upper one at most $q-13+26=q+13$. The empty interval
forces the upper projection to be at most $q$, a contradiction since
the two endpoints in the block are at equal height. Reversing the
projection gives the same conclusion for the last block with the
margins exchanged. Now only 38 intermediate bits are free once the
span reaches 40 positions. The bound for either end block becomes
$$
T_e=z_0+z_0^2\sum_{j=0}^{38}(1+z_0)^j+
 z_0^2(1+z_0)^{38}\frac{z_0}{1-z_0}.
$$

### Scanning the intermediate blocks

For at least two blocks, pay $T_e$ separately for the first and last.
The following transfer counts the intervening blocks with all choices
of inter-block shifts, including the shift into the last block.
Put $w=14$. Start with a fictitious wired row of $w$ occupied sites
ending at the end of the first block. This contracts the prefix and
even fills missing frontier sites. Stop just after choosing the
first column of the last block, before reading its occupancy.

To justify this boundary convention, every projected edge crossing
a core change crosses just that one change. Its lower end is in the
last 14 positions before the gap, its upper end in the first 14
positions after it, and the edge joins equal columns. At the first
change this may involve sites in the left margin, all covered by the
fictitious row. At the last change the target might be in the right
margin, for which we impose no further conditions. No edge can skip
an intermediate block. Within an intermediate block all edges are
horizontal. Contracting the entire prefix, including any components
that are not yet connected, can only add connections.

Here is the invariant for `row_graph`. The frontier contains $k$ remaining
old positions followed by $w-k$ positions of the current row, left
padded with zeros. The first old site, when present, is below the
next query. Nonzero labels give connectivity in the scanned part,
canonicalized by the newest representative. At a row end we may
discard the remaining old positions and left pad the current row to
$w$. Choosing the new start $i$ positions from the left drops that
prefix of the padded row, puts the remaining $w-i$ positions in the
old part and initializes the new part with zeros. This corresponds
to gap $14+i$. The first query of the new row must be occupied.
A row can end only on an occupied site.

An occupancy joins the left and lower classes, taking either class
if only one is present and a new label if neither is present.
A vacancy does not join anything. Each query drops the first
position and appends the answer. Once $k=0$ this slides a window
along the new row. Any position lost in that slide is too far left
to touch the next row even if the current row ends immediately.
The survival tests never allow a class to disappear. In an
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

### Two vectors for the row transfer

The program packs the newest position in the low nibble and the oldest
in the high used nibble. A label is the one-based position of the newest
representative of the class, counted from the low end. The starting list
for a full new row is proposed by the noncrossing run partitions used
in the strip calculation below. The conversion from its minimum-row
convention increments labels at least two, and increments label one
only when row zero is empty. The list for possible ends consists of
words occupied at the low end. It includes the fully wired row.

For $k$ old positions, the low $w-k$ fields contain the new row,
including its padding. A slide increments all nonzero labels and shifts
one field, dropping the oldest. Labels before increment are at most
14, so fields cannot carry. A vacancy is allowed only with an active
new row and when the oldest field is not labelled $w$. Occupation
merges the classes of the new row's last site and, for $k>0$, the
oldest site. All retained representatives of either nonempty class
get label one, as does the inserted site. At $k=0$ a disappearing
oldest class still rejects. Ending the row requires that no old
field is its own newest representative. Dropping the old fields now
leaves the correct labels. To implement all possible starts we
repeatedly skip one more old position by the vacancy slide with a
survival check, inserting zero padding. The first occupied query
distinguishes the actual row from its padding.

All source lists at $0<k<w$ include both the preceding layer's
nonrejected images and the possible starts there. Ranks are obtained
by sorted search with a full equality check, including images back
into the proposed lists and the wired starting point. Rejection uses
a separate permanently zero slot. Skip maps use the inverse indices
returned by the same unique-word operation that constructs their
target list. Merging identical states does not merge the alternatives
in a sum.

There are two unknown vectors. Write $V$ for the values at $k=0$
and $U$ for the values just after ending a row, before choosing the
next start. Given these, compute layer zero using $V$ for the next
query, then layers $1,\ldots,14$ using the preceding computed layer.
At every state sum the vacancy value, the occupation value times
$1/R$ rounded up to an integer, and, if an end is allowed, the
corresponding entry of $U$. The new $V$ is the layer-zero result.
The new $U$ sums the computed state value plus a constant $c$ for
every legal start. This is evaluated by adding the skip successor
sum to the unskipped term, shortest remaining old part first.
The constant permits stopping at a start instead of reading the
last block.

From $10^{10}$ on regular entries, 32 iterations with $c=0$ give
a proposal. The final pass with $c=1248$ checks both output vectors
are bounded by their inputs coordinatewise. Expanding paths until
the next reference to an unknown vector is finite, since the layers
between references decrease. Induction on the number of references,
then monotone passage to the limit, bounds the total weight by the
proposed vectors divided by $c$. At the wired row the ceiling gives
$M=115378753721$. Before each update, for $R=p/q$ and previous
maximum $A$, the code checks that $qA+p$ and $2A+\max U$ fit in
signed 64 bits. Each skip addition has a separate maximum check.
The slack subtraction is between nonnegative signed entries.

### Counting segments

If the core is empty, there are at most $13+26+13=52$ positions,
since a gap cannot contain 27 consecutive vacancies. Record the
length and the two margin words, using fixed zero padding for missing
positions. Overlaps are harmless. Otherwise record both margin words
and, on each side, the distance from the innermost occupied margin
position to the extreme occupied core position. Both margins include
an occupied endpoint, and each distance has at most 27 choices.
Together with the core description this recovers the relative word.
An upper bound on the segment sum, allowing also an empty word, is
$$
B_0=1+(1+z_0)^{26}\left(53+27^2(T+T_e^2 M)\right).
$$

### From a short change to an empty region

Let $P_s$ be the unique lifted site over an occupied projection $s$.
A pair $(s,v)$ is a conflict if $s$ and $s+f(v)$ are occupied but
$P_s+v\ne P_{s+f(v)}$. We use $1\le d=\|v\|_1\le13$.
A short change of length $d$ gives a conflict with $v=(d,0)$.
The projection is injective on the closed radius-13 lattice ball
because every nonzero kernel vector has norm at least 28.

For a conflict consider
$$
D(v)=\{u:\ \|u\|_1<d,\quad \|u-v\|_1<d\}.
$$
If some $s+f(u)$ with $u\in D(v)$ is occupied, at least one of
$(s,u)$ and $(s+f(u),v-u)$ is a conflict. Otherwise the two
equalities for lifted sites would contradict the initial conflict.
Choose deterministically, breaking ties lexicographically. The norm
strictly decreases, so eventually the entire projected interior
$s+f(D(v))$ is empty. Call the resulting pair a witness.

The possible offsets of the original short-change start from the
witness start are bounded by `ancestors`. Start with offset zero for
each $(d,0)$. In decreasing norm order, for every interior $u$
propagate all offsets unchanged to $u$ and shifted by $-f(u)$ to
$v-u$. This includes every possible descent. Write $b_v$ for the
maximum minus minimum offset plus one for a final type $v$.
There are 241 types. Every absolute offset is at most
$A=27(1+\cdots+12)=2106$.

Use the first short change whose start is still uncovered. If its
start is $t$ and witness has type $v$, take the integer window
$[t,t+b_v-1]$, then continue to its right. Windows are disjoint.
A given witness cannot be chosen twice, since any two of its possible
starts differ by less than $b_v$. The portions between windows are
segments as counted above. A change going across a cut is immaterial.

Set $a_0=101/100$. A window of type $v$ has integer cost
$h_v=c_0+e_0 b_v$, where the code checks
$$
a_0^{c_0}\ge241\cdot27^2 B_0,\qquad a_0^{e_0}\ge 1+z_0.
$$
Indeed record in order the intervening segments, each window type
and its $b_v$ occupancy bits. The window starts occupied. The gap
between consecutive nonempty words has at most 27 choices, with
at most two such gaps per window. The record recovers the quotient
set and hence the deterministic lift. For a fixed sequence of $k$
types, the weight sum is at most
$B_0\prod_v(a_0^{h_v}/241)$, with repetitions counted.
If total cost is below $183n/100$, summing over the at most $241^k$
sequences at each $0\le k\le n$ bounds the count by
$(n+1)B_0 R^n a_0^{183n/100}$. The code checks
$R^{100}a_0^{183}<C^{100}$. Thus the retained inputs, of cost at
least $183n/100$, have limsup growth at least $C$.

### Connected fillings and reconstruction

For type $v$ take any connected subset of $D(v)\cup\{0,v\}$
containing both endpoints, within the smaller rectangle specified
below. Translate it by $P_s$ and adjoin all sites except the already
present first endpoint. All interior projections were empty and
the last site doubles exactly the projection $s+f(v)$. The output
is connected. Allow simultaneous fillings only when the chosen
witness starts differ pairwise by more than 702. Each filling
including its first endpoint projects into $[s-351,s+351]$, so
their relevant regions are disjoint.

Given a translated output and the sequence of chosen types in
increasing order of doubled projection, reconstruct as follows.
At a doubled projection $t'$ with type $v$, the site over
$s=t'-f(v)$ is unique. Delete its translate by $v$ and all sites
over $s+f(D(v))$. The deleted set also recovers the filling.
This determines the original set up to translation even when a
new projection lies to the left of the old minimum. Normalize
the recovered projection to minimum zero. The chosen windows
are then identifiable because the witnesses in their list are
distinct. In particular this is an injection for each fixed type
sequence across all input sizes.

To lower bound the sum of $L^{-\#\text{new sites}}$ for each type,
map the displacement by a fixed signed coordinate permutation to
$(x,y)$ with $x\ge y\ge0$. In this local coordinate system place
the first site at $(0,h)$, $h=\lfloor(10-y)/2\rfloor$, and use
columns 0 through $x$ and rows 0 through 10. Transform back before
projection. In `bridges` the column geometry proved below requires
the endpoints, permits the interior bits and rejects all other
occupations. Discard both terminal slots during this scan, and at
the last column require that all occupied fields have the label of
the last endpoint. Since a required site occurs in the last column,
earlier component closure cannot occur in a valid scan.

Start with $2^{47}$ units and multiply by $1000/4003\le1/L$,
rounding down, once per occupied site except the first endpoint.
The final sum divided by $2^{47}$ gives $B_v>0$. Before each pass
the maximum is below $2^{53}$, so multiplication by 1000 fits.
The length plus the sum of entries shifted down 16 bits is below
$2^{44}$, so the total mass is below $2^{60}$ and four choices fit
even in a single destination. The shifted sum itself fits since the
frontier list has fewer than $2^{24}$ entries (even all subsets
times all noncrossing partitions of at most six runs suffice).

### Independent choices with overlapping neighborhoods

Let $T_* = \sum_v h_v/B_v$. For each chosen type charge a decoding
weight $w_v=h_v/(T_* B_v)$. These weights sum to one. Since the
output fixes the length of the type sequence, its total preimage
weight is at most one by reconstruction. A selected window has
weighted filling sum at least $t_v=h_v/T_*$.

Join two windows in a conflict graph when their witness starts
differ by at most 702. For any one window, its neighbors' window
starts are in an interval of $m=2(702+A)+1$ positions about its
witness start. Their disjoint windows have combined length at most
$m+\max b_v$. Thus the sum of the neighbor activities $t_v$ is
at most $(mc_0+(m+\max b_v)e_0)/T_*<3/200$.

Insert the windows in order into the independent-set sum with
activities $t_v$. If the old sum is $Z$ and the sum after removing
the previous neighbors is $Z_0$, then
$Z\le Z_0\prod_{\rm neighbors}(1+t_v)\le Z_0/(1-\sum t_v)$,
by allowing all subsets of neighbors and using the geometric series.
Adding the window therefore multiplies the sum by at least
$1+197t_v/200$. For $N=2650000000$ the code checks
$1/(N-\max h_v)<197/(200T_*)$. By the binomial expansion bounded
by a geometric series,
$$
(1+1/N)^{h_v}\le 1+h_v/(N-h_v)\le1+197t_v/200.
$$
For each retained input the output sum with decoding weights is
at least $L^{-n}(1+1/N)^{183n/100}$. The verifier checks
$(L/C)^{100}<(1+1/N)^{183}$. Summing over the retained inputs
diverges. By the preimage bound the plane animal series at $1/L$
diverges as well, proving $\lambda\ge L$.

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

Use $\rho=63/40$, $\beta=0.29100$, $Q=1.13992$ and $b=0.291154$.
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

### Two estimates for calls back into a strip

Write $U_{lij}$ for the scan's upper bound on the arithmetic mean
in (2). Replace it by one for a singleton with $i=7$, checking that
the original bound is at least one. Its only possible piece is the
mark, since its adjacent interior site is forbidden. Use
$$
D_{lij}=\frac{\beta^l U_{lij}}{Q X(l,i,j)},\qquad
R_{lij}=\max(0,1-D_{lij}).
$$
The code uses these ratios through length eight. In this section
a price includes the entire subtree rooted at the indicated mark.

The induction is on the number of permitted levels. Suppose the $X$
bound has been proved at all smaller depths. An ordinary child can
therefore use $X$ and can also use $XD$, since the latter estimate
only requires $X$ on its own children. This gives the price
$X(1-R)$. At depth zero the available sum for a required child is
zero. The following refinements apply only when the current piece
has **exactly one** ordinary run, on the same seam as the mark.
Thus the child has an outward wide end and no pending sibling.
For every other piece keep the original $X$ majorant and (2).

Place the ordinary run to the right, starting at distance $r$ from
the right endpoint of the mark. The incoming test at this endpoint
is $j$, which may be either kind of index after reflection. The
ordinary run has length $m$, outer index $o$ and inward index $k$.
In the short cases $r=2,3$ use $k=r-1$ except for $j=3,r=3$,
where $k=7$. This absorbs the table multiplier $p_7/p_2$.
For $r\ge4$ use both wide codes from the two interior masks.
The following facts permit further bounds.

* If $j=1,6$ let $s=2$, and if $j=2,8$ let $s=3$. There was a
  visited seam cell at distance $s$ in the piece supplying the
  mark. For $r-s=2$ or 3 we can use an alternative inward test
  $k'=r-s-1$. In the strip to which the sole child returns, the
  visited cell and its horizontal neighbors cannot be newly taken.
  Its adjacent interior cell was visited already if occupied,
  because the supplying piece covered that side. These are exactly
  the required vacancies for the alternative code. No other
  multiplier is required on this end. Use the smaller of the
  ordinary price and $X(m,k',o)D_{mk'o}$. In particular the latter
  estimate uses the full one-step ratio, with no truncation at one.
  Only the local tests have been established for this alternative.
  No subsequent inference about an actual sibling is made from it.
* For $j=4,5$ the supplying piece contained the interior site at
  distance three. For $r=4,m=1$ the returning mark's interior
  neighbor is therefore unavailable by horizontal adjacency.
  Only the singleton piece is possible, with price $\beta/Q$.
  For $j=4,r=2$ the same conclusion holds when $m=1$. When $m>1$
  this latter case is impossible because the seam site at distance
  three would have joined the supplying piece. These are valid
  deductions even though the main scan deliberately allows a
  restart at two to continue through three for index 4.
* There are two optional refinements. If $j=0$ and the supplying
  piece had its distance-one interior site occupied, then for
  $r=2$ the returning child loses $I_0,I_1,I_2$ by occupation
  and horizontal adjacency. Its mark already loses $S_2,S_3$.
  We may replace first code 1 by 7. Separately, for $j=1,2$
  if the run supplying the neighboring seam site at $s$ had
  length at least two extending away from the current mark,
  there was a visited site at $s+1$ too. A restart at $s+2$
  is then impossible by horizontal adjacency.

In each use of horizontal adjacency, an occupied neighbor either
was visited earlier or joined the component when the indicated
site was taken. For the revised price with code 7 we need only
the code 7 tests, since neither extra assumption concerning a
neighboring seam run is made at that end. The deductions for codes
1, 2, 6 and 8 concerning the supplying piece are used only for
actual short gaps. They do not depend on the choice of scan direction.

### Computing the two passes

Here is the accounting behind `reflection_gain`. Restrict to pieces
in rows 0 through 9 of the original strip. Row 9 retains its interior
prices. Use lengths $1\le l,m\le8$. Write $u=p_k$ for a wide inward
end and $v=p_o$ for the outer end. Let $P$ be the selected upper price
of the sole child. With the interior charges and the mark's other
test factors left outside, subtract the following quantity from the
directional arithmetic mean.
$$
\begin{cases}
A(m)p_k(1+(d^{[m=1]}v)^2)/2-P,&r=2,3,\\
A(m)(u^2+v^2)/2-P,&r\ge4.
\end{cases}
$$
The first mean uses directional factors 1 and $d^{2[m=1]}v^2$,
the second $u^2$ and $v^2$. In each case the original $X$ price
is their geometric mean times the common factors. Taking the minimum
with any further upper price keeps the saving nonnegative.
For an impossible configuration take $P=0$. The computations for
a left-hand child exchange $i,j$. The two subfamilies are disjoint.

In the first pass start with $P=X(1-R)$, applying the alternative
test and singleton bounds above. The `trigger` term computes the
additional saving for the optional distance-one observation, namely
the positive part of the current price minus
$X(m,7,o)(1-R_{m7o})$. The `impossible` term saves exactly the
remaining price after the alternative test for the optional longer
neighbor. Each extra saving uses the same paths as the corresponding
ordinary correction. The code applies the first optional term at
the outward end of the incoming mark and the second at its inward
end, hence these corrections refer to disjoint families.

Let $G$ be the sum of the two directional savings including any
applicable optional terms, rounded down as described below. The
resulting upper estimate for that call is
$\beta^l(U_{lij}-G)/Q$. In the code `revised` converts it to a rebate
by dividing by $X$ and subtracting from one, clipped below at zero.
For a singleton with first code 7 keep the exact estimate throughout.

The second pass uses the revised rebate in place of $R$ for the
actual sole child. The outer observation is now known from the
current piece, and the longer-neighbor condition is used only
across a short gap with current mark length at least two, for
incoming test zero on the side facing the child. In that case the
current mark itself is the longer neighbor. Alternative first
codes still use the original untruncated one-step estimate. The
singleton and impossible cases for $j=4,5$ still apply. No further
optional corrections are added to the second pass.

This is a finite-depth induction. The one-step estimate at any
smaller depth needs only earlier $X$ bounds. The first pass for a
child uses those estimates for its own children and the earlier
$X$ bounds. The second pass thus bounds the current call assuming
only the induction hypothesis. With $G'$ the second-pass savings,
the required check is $\beta^l(U_{lij}-G')\le Q X(l,i,j)$.
Use $G'=0$ for $l>8$. For a singleton with first code 7 check
$\beta\le QX$ directly. This proves the induction step also when
some possible subtrees are too deep to occur, since their allowed
contribution is zero.

### Implementation of the lower sums

* The column scan below is run forwards through the mark and backwards
  to its right. There are up to `span` columns of free interior at each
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
  zero through `span-1` free bottom-vacant columns. The recurrence for
  `far` sums those `span` possibilities once each.
* `gap_step` imposes adjacent vacancies and extra edge and price
  factors at the distances in the table. For index 6 the factor
  $p_7/p_1$ is always included, a lower bound even if neither bit
  is present. For index 7 the additional $I_0$ test is made at
  the first marked pair on the left and by filtering the last
  marked pair on the right. Products of the prefix and suffix
  entries count compatible scans at that cut. Each accepted scan
  fixes its two runs, lengths, masks, starting and stopping
  columns. None is counted twice.
* The span is 25 for the first pass and 32 for the second. The
  second pass separates the outer distance-one bit into two
  disjoint choices. In the first pass the two optional terms
  use the same end tests and gap multipliers as the main term.
  All conditional terms are selected before summing over the
  relevant observations.
* These are lower sums. Vectors have unit $2^{-36}$. Each site,
  edge and savings multiplier is rounded down in units of
  $2^{-24}$, as is the product forming each transition factor.
  Those intermediate factors use at most six prices below two
  and the final transition coefficient is checked at most $2^{24}$.
  To multiply an entry by a fixed-point coefficient split at 24
  bits as in the upper computation, dropping the ceiling offset.
  Vector entries before a transfer are below $2^{47}$. For the
  forward scatter either the length is below $2^{13}$ or the sum
  is separately checked below $2^{60}$, so at most four alternatives
  fit even if all scatter to one slot. The backward update has at
  most four terms per entry. Vector additions use inputs below
  $2^{52}$ with a coefficient at most $2\cdot2^{24}$, so both the
  shifted high product and the low product fit signed 64 bits,
  as does the addition. All final dot products use Python integers
  with denominator $2^{72}$. Nonnegativity makes rounding down
  safe at each step.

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
class and relabel. The vectorized `_update` used by all three column scans folds all four disagreement bits onto the low bit of the field
to test equality. Unsigned subtraction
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

For lengths one through six the suffixes are separate. At length
seven take a common vector $Y_7$ dominating all $T_{j,7}/p_j$
componentwise. Thereafter use $Y_{l+1}\ge M Y_l$. Nonnegativity and
linearity give $T_{j,l}=p_jY_l$ as valid bounds from length seven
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
is subtracted beyond length eight. The stopping length here is 12.
This proves that the finite maximum
covers all lengths.

## Integer arithmetic in the strip calculation

The proposal for each ordinary vector uses 19 integer iterations.
The last four are combined with fixed signed coefficients of
denominator $10^8$. These parameters only select candidate vectors.
The code requires nonnegativity and checks one whole unperturbed
column against each proposal, including the source or terminal term.
Failure in any coordinate rejects the certificate. During backward iterations and the final
backward check the code releases temporary input arrays after
their last use, counted from the transition list. The proposed
vector itself is preserved.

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
  24 bits. The high quotient times $k$ is below $2^{60}$, the low
  numerator including offset below $2^{50}$. The result is at most
  $2x$ even after rounding.
* The `safe` function checks signed 64-bit entries by taking the
  unsigned maximum, required to be below $2^{58}$. This excludes
  negative values too. For forward scatter it also checks
  $2^{24}\sum_x(1+\lfloor x/2^{24}\rfloor)<2^{59}$, an upper
  bound on total mass. Each shifted sum fits since the list length
  is below $2^{27}$ and each shifted entry below $2^{34}$. The
  outer sum uses Python integers. The backward boundary slots
  receive the unit and zero. With at most six alternatives per
  source and scaled prices at most two, backward sums are below
  $12\cdot2^{58}$, and forward scatter even to a single discarded
  slot is below $12\cdot2^{59}$. There is room for the source unit.
  Each start group uses at most two alternatives per input, leaving
  room for the sum of three groups. The final slack subtraction
  uses two nonnegative signed integers.
* During proposal iterations and marked continuations the program
  can carry a bound through consecutive layers. It starts with the
  same check and repeats it if the carried bound reaches $2^{59}$
  forward or $2^{58}$ backward. Thus a forward entry when using
  a carried total can itself be as large as that total, still
  below $2^{59}$. For each source history the rank intervals
  are identical or disjoint, by construction from the group
  boundaries. Sum the integer coefficients per history and interval
  and let $b_*$ be the maximum sum divided by $2^{24}$. Given a
  total bound $A$ and input length $r$, the next total is at most
  $\lfloor A b_*\rfloor+6r$, since each source can incur at most
  six ceiling errors. Backward an entry bound $A$ gives the new
  maximum bound $\lfloor\max(A,\text{unit}) b_*\rfloor+6$.
  These calculations use Python integers and check the result
  below $2^{63}$. They include all additions before discarded
  slots are cleared. For backward products the gathered array
  is a temporary copy and can be overwritten.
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
  The high 16 bits of these exceptions are used separately.
* For each dot product split the suffix into 16-bit digits, using
  three or four digits according to the checked maximum below $2^{59}$.
  Multiply each digit by the dense low 32 bits of the start array,
  and separately by the sparse high digits at their recorded positions.
  Each block has at most $2^{14}$ entries. Each digit sum is below
  $2^{14+32+16}=2^{62}$. Shift and add in Python integers, offsetting
  the high terms by another 32 bits. Division by $2^{45+34}$ and
  all remaining comparisons use Python integers and exact fractions.

## Final scalar tests

For $\rho=p/q=63/40$, the fixed $Q$ in the placement formula, and $U=4.15749$,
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
  -v "$PWD/../klarner5_stage/run.py:/work/run.py:ro" -w /work \
  lts-biology-run:ba0c7bb96b07 timeout -k 5 600 python -I run.py
```

The output is

```json
{"interval": ["4.00253176275", "4.15749"]}
```

The program writes only the JSON claim to stdout. It reports integer
elapsed milliseconds and peak RSS in KiB to stderr, along with the
two minimum slacks, the stopping length and each length's largest
corrected ratio rounded upwards in units of $10^{-10}$. It compares each
unrounded rational ratio to the fixed value $Q=1.13992$.

In the specified offline image with only the script mounted, the
complete Docker command took 238.286 seconds wall time on the
passing run. The last check was logged at 237,470 ms, peak RSS was
978,344 KiB, and the largest observed cgroup `memory.peak` was
991,977,472 bytes (0.924 GiB). The cgroup swap peak was zero.
Runtime varied with machine load. Two earlier runs of the same
script took 271.302 and 474.309 seconds, over the 240-second target.
All three returned the same 43 bytes as `claim.json`. Both
`python -O -I run.py` and `python -OO -I run.py` exited with
status 1 and empty stdout.

The forward and backward minimum slacks were 8425 and 407. The
largest of the 504 ratios through the tail test at length 12
occurred at length one, codes $(0,0)$, and rounded up to
$1.1398771459$. The lower calculation gave $c_0=6544$, $e_0=23$,
$\max h_v=43919$ and $\lceil T_*\rceil=2597962232$.


In separate development tests the marked results agreed with the
scalar strip implementation at widths 5 through 8 with reduced site
prices. The fixed-point products and sparse dot products agreed with
Python integers, including tests using high digits. Direct enumeration
of every subset in the clipped regions for $1\le d\le5$ gave the
same filling sums as the lower transfer to within $10^{-9}$ from
below. For displacement $(3,2)$ this enumerated 1,958 connected
fillings. These checks supply no input data to the verifier.


For a separate test of the return-call savings we used a four-row
strip with one free column at either extreme, mark lengths 1 through 4
and ordinary run lengths 1 and 2. An independent column enumeration
used whole-column masks and direct component merging. With synthetic
rational prices for both rebate tables and the alternative one-step
ratios, the first-pass savings, optional terms and second-pass savings
were bounded above by the corresponding exact sums, with gaps below
$10^{-5}$ in all 324 endpoint and mark-length cases.

The program also generates plane animals through area 10 by adjoining
one neighbor and translating the minimum to zero. Removing a leaf of
a spanning tree proves that every animal is generated. The counts are
$1,2,6,19,63,216,760,2725,9910,36446$. A stride of 32 separates
the rows since the displacements from the origin are at most
10 in either coordinate. It checks the perimeter transcript inequalities
and recovery on all 50,148 sets. For widths 4 through 8 it compares
the strip area-perimeter polynomial against this enumeration, weighted
by the number of vertical placements. These checks are diagnostics.
The counting arguments and the inequalities for the infinite tails
give the bounds for arbitrary area.
