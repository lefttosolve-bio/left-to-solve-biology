# Segment transfer and return bounds for square lattice animals

For `mrcoven94-17` the certified interval is
$$4.002531805478\le\lambda\le 4.154440.$$

The starting point is [#961 (mrcoven94-16)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/961), which gave
$[4.002531805473,4.154710]$. We use its code and proof, including
its forced singleton bound, interior masks and return estimates.
This version uses the location of a previously occupied site at
code 7, the payments left on single returns when a sibling is pending,
and more precise weights on excluded leaves. The lower calculation
uses a smaller starting vector and six more iterations. It retains
the published width-27 cylinder estimate as an external input.
The verifier uses rational comparisons and directed integer bounds.

## Earlier submissions

We credit [#959 (mrcoven94-15)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/959)
for $[4.00253180541,4.154974]$, including the extension of connected
bases, the gap coding and the implementation of the weighted scan.

We credit [#951 (mrcoven94-14)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/951) for $[4.00253180530,4.155249]$ and its offset-dependent coding, short block
analysis, path exclusions and return estimates. Its predecessor
[#950 (mrcoven94-13)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/950) gave $[4.00253180482,4.155553]$ and developed the
window, seam, pending-neighbor and transfer methods used here.

We credit [#947 (mrcoven94-12)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/947)
for $[4.00253180186,4.155993]$, including its boundary condition,
forced singleton and longer lists. It improved on $[4.00253180154,4.156292]$
from [#938 (mrcoven94-11)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/938).

An earlier interval $[4.00253180107,4.1564932]$ was given by
[#920 (mrcoven94-10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/920).

Earlier versions include
[#912 (mrcoven94-9)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/912),
[#895 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/895),
[#870 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/870)
and [#825 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/825).

We also credit the earlier submissions
[#649 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/649),
[#608 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/608),
[#576 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/576),
[#478 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/478),
[#416 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/416),
[#503 (Nyovelt)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/503),
[#400 (TheBeems)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/400),
[#397 (xor2k)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/397),
[#238 (mnewlin)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/238),
[#206 (TheBeems)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/206),
[#165 (Zjjj10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/165), and
[#70 (rhadbangto)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/70).
In the literature, we credit Klarner (1967) for the growth constant,
Klarner–Rivest (1973), Barequet–Barequet–Rote (2010), and Barequet–Shalah (2022)
for twig and upper-bound methods, Madras (1999) for the pattern theorem,
Barequet–Rote–Shalah (2016) for the width-27 cylinder lower bound, and
[Barequet–Ben-Shachar (2024)](https://assets-eu.researchsquare.com/files/rs-4304962/v1_covered_cf75181e-d13a-4796-aa5a-ea8d4a75d526.pdf)
for work on polyomino enumeration.

## Counting convention and credits

A fixed animal is a finite nonempty edge-connected set of cells of
$\mathbb Z^2$ modulo translation. Rotations and reflections act on these
classes. Write $n$ for area and $P$ for the number of exposed unit edges,
including edges of holes. The arguments bound the limsup of the $n$th
roots of the counts, which gives the stated bounds for the limit in
the question.

The published cylinder estimate is due to Barequet–Rote–Shalah (2016).
For background see Barequet–Barequet–Rote (2010) and
[Barequet–Barequet (2015)](https://eurocomb2015.w.uib.no/files/2015/08/endm1903.pdf)
on upper bounds, [Barequet–Shalah–Zheng (2019)](https://doi.org/10.1007/s10878-018-0336-0)
on the related triangular lattice, and Klarner–Rivest (1973) on
twig enumeration. No enumeration tables from those papers are used.
The lower construction extends the gap injection of #478 and the
normalized gap weights used by [#503 (Nyovelt)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/503).
The short-change transfer replaces the vertical-density estimate.
The upper decomposition, scan, and perimeter argument are adapted
from [#478 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/478)
and [#416 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/416).
For the earlier convolution bound see [Vuong Bui](https://arxiv.org/abs/2511.00461).
The scan adapts the packed geometry by
[#400 (TheBeems)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/400).
Credit also goes to the preceding submissions
[#397 (xor2k)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/397),
[#238 (mnewlin)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/238),
[#206 (TheBeems)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/206),
[#165 (Zjjj10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/165), and
[#70 (rhadbangto)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/70).
Further antecedents credited by #416 include
[woud420-10](https://github.com/woud420/left-to-solve-biology/tree/8858c704f57949766fb3a4952b67b0a9677c143f/evidence/klarner-constant-lattice-animals/woud420-10)
and perimeter ideas of lucasfreund2-cmd (#4164) and darbybailey (#4355).

For the pattern insertion approach see [Neal Madras (1999),
A pattern theorem for lattice clusters](https://arxiv.org/abs/math/9902161).
Here the density and decoding estimates are explicit. We also
credit [Barequet–Shalah (2022)](https://arxiv.org/abs/1906.11447) for
the development of the Klarner–Rivest twig bounds.

## Lower bound by filling empty regions in a lift

Project by $f(x,y)=x+27y$. The quotient graph has vertex set $\mathbb Z$
and steps $\pm1,\pm27$. Let $c_n$ count its connected $n$-sets translated
to have minimum zero. The external input is
$\limsup c_n^{1/n}\ge C=4.00253176$, from the width-27 computation of Barequet,
Rote and Shalah (2016). See [the authors' account](https://barequet.cs.technion.ac.il/lambda.html)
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
distinct segments, with $R=3.91975$ and $z_0=1/R$. Counting several possible
descriptions of a word only increases the sum.

Partition the entire segment into maximal blocks of equal lifted
height in occupied order. Consecutive blocks have gap $d$ between
14 and 27. Give the blocks consecutive formal row numbers $j$ and
put projection $s$ of block $j$ in column $s-27j$. Thus if a block
ends at $t$ and the next starts at $t+d$, their column difference
is $d-27\in[-13,0]$. This assignment is only for counting the word.
At the outermost gaps a crossing edge might start or finish outside
the segment, so we need no assertion about the actual difference
in heights there.

For any such block with extreme projections $p,q$, every integer of
$[p+26,q-26]$ must be occupied. Otherwise an edge crossing the vacancy
at $r$ has to be vertical. Its endpoints are strictly on opposite
sides of $r$, hence in $[r-26,r+26]$. This puts both projections in $[p,q]$, where their
heights would be equal. Consequently one block, counting positions
relative to its start, has weight sum at most
$$
T=z_0+z_0^2\sum_{j=0}^{50}(1+z_0)^j+
 z_0^2(1+z_0)^{50}\frac{z_0}{1-z_0}.
$$
The three terms treat lengths 1, 2 through 52, and 53 or more.

For two or more blocks the first and last admit a smaller bound.
Let $q$ be the last projection of the first block. The next 13
projections are empty. If a vacancy lay in $[p+26,q-13]$, an edge
crossing it would be vertical. Its lower projection would be at least
$p$, and its upper one at most $q-13+26=q+13$. The empty interval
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
Put $w=14$. Start with a fictitious wired row of $w$ occupied sites
ending at the end of the first block. This contracts the prefix and
even fills missing frontier sites. Stop just after choosing the
first column of the last block, before reading its occupancy.

Consider the full lift, even outside the segment. At a change
from $t$ to $t+d$, every crossing edge must have projection step 27.
Its lower projection lies in $[t-13,t]$ and its upper projection
in $[t+d,t+d+13]$. No edge crosses two such changes since $28>27$.
For two intermediate blocks these edges therefore join equal formal
columns of successive rows. Within a block all edges are horizontal
by equality of lifted heights.

Contract the entire prefix of the full lift through the first block.
At the first cut the wired row represents every possible lower
projection, including those before the segment, by assigning the
same column formula with the first block's row number. All its
edges into an intermediate block are therefore available. At the
last cut the unscanned suffix includes all sites from the last
block onwards, even beyond the segment. The possible upper projections
start at the chosen first column of that row in the formal coordinates.
Retaining the old frontier from this column on thus keeps every
possible source of an edge to the suffix. When there are just two
blocks these arguments apply to the same cut. The row transfer then
needs only the choice of the gap. This explains why the two end
blocks can be counted in full without recording any extra margins.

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

For an inter-block gap $14+i$ put
$D_i=(1+z_0)^{-\min(12,i)}$. In the transfer replace the
constant payment for stopping at a legal start by
$\lceil cD_i\rceil$, where $i=w-k$ if $k$ old positions
remain at that start. This weights the final gap. The skip
successor still has its own payment at its own gap.

From $645\cdot10^7$ on regular entries, 57 iterations with $c=10^7$ give
a proposal. The final pass with $c=10^7$ checks both output vectors
are bounded by their inputs coordinatewise. Expanding paths until
the next reference to an unknown vector is finite, since the layers
between references decrease. Induction on the number of references,
then monotone passage to the limit, bounds the total weight by the
proposed vectors divided by $c$.

To weight the first gap, follow the successive skips from the wired
state, checking that none rejects. On the final pass save each unskipped
summand $u_i$ there before adding the skip successor. Thus $u_i/c$
bounds paths starting at this particular gap, including the payment
for the final gap. Use $M=\lceil\sum_i D_i u_i/c\rceil=7900190$.
For two blocks the single gap is weighted twice because it constrains
two different blocks. Before each update, for $R=p/q$ and previous
maximum $A$, the code checks that $qA+p$ and $2A+\max U$ fit in
signed 64 bits. Each skip addition has a separate maximum check.
The slack subtraction is between nonnegative signed entries.

### Counting segments

A nonempty segment either has one block, or is described by two
end blocks and the row transfer, which specifies all intervening
words and gaps. The formal columns recover relative projections
by adding back $27j$. Each occupied position is paid for exactly
once. For nonempty segments we may therefore use
$$
B_0=T+T_e^2 M.
$$

We now condition on the gap $g$ into the first occupied site of
the segment and the gap $d$ out of its last occupied site. Use 1 for
a missing gap. Write $E(g)=(1+z_0)^{-\min(25,g-1)}$. The sharper sum
for a nonempty segment is at most $B_0 E(g) E(d)$.

Indeed, for any block $[p,q]$ whose flanking gaps have lengths at least
$u,v$, all positions of $[p+27-u,q-27+v]$ are forced. A vacancy there
would need a crossing edge with both endpoints between $p-u+1$ and
$q+v-1$. Both would be in the block, contradicting equal height.
Thus at most $k=\max(26-u,0)+\max(26-v,0)$ interior bits are free
for any fixed length. Summing lengths as above gives
$$
T(k)=z_0+z_0^2\sum_{j=0}^{k}(1+z_0)^j+
z_0^2(1+z_0)^k\frac{z_0}{1-z_0}
=\frac{z_0}{1-z_0}(1+z_0)^k.
$$
For one block take $(u,v)=(g,d)$. For two or more, if the first
and last gaps between blocks are $14+i$ and $14+j$, take
$(g,14+i)$ and $(14+j,d)$ on the end blocks. Relative to
$T_e=T(37)$ the factors are $E(g)D_i$ and $D_j E(d)$.
The factors $D_i D_j$ are already in $M$. This proves the
claimed bound for every number of blocks, using $T=T(50)$.
For the possibly empty final segment the bound with incoming gap $g$
is $(1+B_0) E(g)$ if an empty segment is given only the dummy gap 1.
This covers the empty choice because $E(1)=1$.

### From a short change to an empty region

Let $P_s$ be the unique lifted site over an occupied projection $s$.
A pair $(s,v)$ is a conflict if $s$ and $s+f(v)$ are occupied but
$P_s+v\ne P_{s+f(v)}$. The list `order` in `lenses` gives a finite order on pairs
$(x,y)$, $0\le x\le13$, $0\le y\le4$, excluding zero. Each pair
stands for both signs of $y$. In particular all $(d,0)$ for
$1\le d\le13$ occur, and a short change gives such a conflict.
The projection is injective on the box $[0,13]\times[-4,4]$
since a nonzero kernel vector has horizontal component of absolute
value at least 27.

The third entry of each triple in `table` defines a nonnegative integer
$a(x,y)$, extended by symmetry in the second coordinate. It is used
to select splits. For $v=(x,y)$ with $y\ge0$ let $h=\lfloor(8-y)/2\rfloor$.
Take as $D(v)$ all earlier signed displacements $u$ for which
$v-u$ is also earlier, $-h\le u_y\le8-h$, and
$$
 a(u)\ge a(v)+|y-u_y|,\qquad a(v-u)\ge a(v)+|u_y|.
$$
These filters limit drift when replacing either endpoint. In
particular the sum of absolute vertical changes of the two endpoints
along a descent is at most the increase of $a$ along it. The
calculation below uses the actual interval hulls for this filtered
table. We need no optimality assertion about the table. Use the reflected
region for negative $y$. At $y=0$ the region is symmetric. Both
endpoints are excluded. No property of the order beyond these
finite rules is needed. If $s+f(u)$ is occupied for any $u\in D(v)$,
at least one of $(s,u)$ and $(s+f(u),v-u)$ is a conflict, by adding
the two putative lift equalities. Choose the first eligible $u$
lexicographically, preferring the first conflict if both qualify.
The order strictly decreases, so eventually $s+f(D(v))$ is empty.
The resulting conflict is a witness.

For each signed type compute bounds on the offset of the original
short-change start relative to the current start. Initialize the
horizontal types with interval $[0,0]$. In reverse order pass the
current interval to type $u$ and its translate by $-f(u)$ to type
$v-u$ for every $u\in D(v)$, taking interval hulls. Induction covers
all descents. Let $b_v$ be the number of integers in the resulting
interval. There are 99 reached types, the maximum $b_v$ is 661,
and the maximum absolute offset is $A=337$.

Use the first short change whose start is still uncovered. If its
start is $t$ and witness has type $v$, take the integer window
$[t,t+b_v-1]$, then continue to its right. Windows are disjoint.
A given witness cannot be chosen twice, since any two of its possible
starts differ by less than $b_v$. The portions between windows are
segments as counted above. A change going across a cut is immaterial.

### Coding the first gap

Write $v=(x,y)$ for the witness type and $d$ for the original short
gap at $t$. Each split has nonnegative horizontal parts summing to
the old horizontal displacement. Hence $\max(1,x)\le d\le13$.

Start a segment at the first occupied position after the previous
window (the minimum initially). End it at $t$, which it pays for.
It has no internal short change by the choice of $t$. A segment
may be a single occupied site. After the last window use one final
segment, possibly empty. With no windows this records the entire word.

Record the type and $d$ at each cut. If $d\ge b_v$, all remaining
window bits are zero and the next segment starts at $t+d$. Otherwise
pay $z_0$ for the occupation at $t+d$ and record the remaining
$m-1=b_v-1-d$ bits. Pad with zeros beyond the end. For a nonempty
next segment specify the gap $g$ from the last occupied site in
the window to the first of the next segment. This describes the
word and therefore its deterministic lift. Each occupied site is
paid for once.

Charge the preceding segment's outgoing factor and the next
segment's incoming factor to this window. When $d\ge b_v$ the two
gaps are the same. When $d<b_v$, number the remaining bits from 1
through $m-1$, with known occupancy at 0. The last occupied index
plus $g$ must be at least $m$. If $g<m$, remove the words in which
the last $g$ bits are all zero. Hence use
$$
 U_m=\sum_{g=1}^{27} E(g)\left((1+z_0)^{m-1}
 -[g<m](1+z_0)^{m-1-g}\right),\qquad
 W_v=\sum_{d=\max(1,x)}^{13} E(d)
 \begin{cases}
 E(d)& d\ge b_v,\\
 z_0 U_{b_v-d}&d<b_v .
 \end{cases}
$$
For $m>28$ every summand scales from its predecessor by $1+z_0$.
For an empty final segment use a separate termination option with
no next gap. Its remaining bits have weight at most $(1+z_0)^{m-1}$,
at most $5U_m$ by the $g=1$ term since $(1+z_0)/z_0<5$.
Thus one factor 6 for the entire word covers both endings.

For $b_v=n_0\ge84$ we tighten this estimate. Write $r=t-s$ for
the offset from the final witness start. The code propagates the set
$O_v$ of possible offsets, retaining all shifts separately instead
of just the interval hull. This is a superset of the actual offsets
by the same descent induction. Write $l_v=\min O_v$ and
$h'_v=\max O_v$, so $n_0=h'_v-l_v+1$.

For $0\le q\le \lfloor n_0/2\rfloor$ consider a window of length
$n_0-q$. It captures all later starts for this witness provided
$q\le r-l_v$, since every such start is at most
$t+h'_v-r$. We always have $n_0-q\ge42$, and $d\le13$, so
$U_{n_0-q-d}=U_{n_0-d}/(1+z_0)^q$. Thus the unrestricted cost of
this window is $W_v/(1+z_0)^q$.

Condition now on the recorded $d$. At offset $r$, discard the
description if either $r$ or $r+d$ is in $f(D(v))$, or if either
$0$ or $f(v)$ is strictly between $r$ and $r+d$. Indeed these
are contradictions between the empty region or its endpoints and
the first gap. For each surviving offset keep the positions
$d<j<n_0-q-27$ relative to $t$. These lie after the known
occupation and before the last 27 bits, so they are independent
of the crossing test for every $g$, including the empty-ending
bound. Each $f(u)-r$ in this range for $u\in D(v)$ must be vacant,
and each of $-r,f(v)-r$ there must be occupied. The positions
are distinct by injectivity. If their counts are $a,c$ respectively,
the cost for this offset relative to the full $d$ summand of
$W_v$ is bounded by
$$
 z_0^c(1+z_0)^{-a-c-q}.
$$

For each $d$ separately visit offsets in increasing order. At each
one take $q=\min(r-l_v,\lfloor n_0/2\rfloor)$. We may give this
offset and all remaining ones the same window with that $q$,
at relative cost $(1+z_0)^{-q}$ ignoring the tests. Alternatively
add the individual fraction above to a running sum, using zero
for a discarded description. The candidate at a cutoff is the
preceding sum plus the shared term. If all offsets are exhausted
the individual sum alone is also a candidate. Stop at the cap or
when the accumulated sum reaches the best candidate. The initial
candidate one uses the full window. Choose the least tested bound.

For the cutoff calculation write $R=p/q_R$ in lowest terms and
$D_0=(p+q_R)^{661}$. Every term has the form
$z_0^c/(1+z_0)^j$ with $0\le c\le2$ and $c\le j\le661$.
Indeed the tested positions are distinct and lie inside the
shortened window, so adding the shortening to their count never
exceeds the full length. The scaled value is
$q_R^c p^{j-c}(p+q_R)^{661-j}$. The program checks each used
table range for exact equality, sums and compares integers, and
divides by $D_0$ when applying the chosen factor.

The description identifies an individual offset or the shared option.
Since it already gives $d$, the decoder knows which rule and length
to use. The end factor 6 is still needed only once. Sum the resulting
bounds over $d$ with their respective full summands to obtain $W'_v$.
Take $b'_v$ to be the minimum length used across all these choices.
For $n_0<84$ use $W'_v=W_v$ and $b'_v=n_0$.

Use the positive lower sums $B_v$ of connected fillings defined below
and set $Z_B=\sum_v 1/B_v$, $q_v=1/(Z_B B_v)$. These coding weights
sum to one. For $a_0=501/500$ assign integer costs
$h_v$ by checking $a_0^{h_v}\ge B_0 W'_v/q_v$.
The verifier finds $h_v$ by binary search on lower bounds for powers
of $a_0$, starting at $10^{20}$ units and rounding down after every
multiplication. This implies $B_0W'_v\le q_v a_0^{h_v}$.

For a fixed sequence of $k$ types, including repetitions, the sum of
input weights is at most $6(1+B_0)\prod_v(q_v a_0^{h_v})$. If total cost
is below $10460n/1000$, sum over sequences using $(\sum_v q_v)^k=1$,
then over $0\le k\le n$. The count of these inputs is at most
$6(n+1)(1+B_0)R^n a_0^{10460n/1000}$. The code checks
$R^{1000}a_0^{10460}<C^{1000}$. The retained inputs of cost at least
$10460n/1000$ therefore have limsup growth at least $C$.

### Connected fillings and reconstruction

For type $v$ take any connected subset of $D(v)\cup\{0,v\}$
containing both endpoints, within the smaller rectangle specified
below. Translate it by $P_s$ and adjoin all sites except the already
present first endpoint. All interior projections were empty and
the last site doubles exactly the projection $s+f(v)$. The output
is connected. Allow simultaneous fillings only when the chosen
witness starts differ pairwise by more than 229. Each filling
including its first endpoint projects into $[s-108,s+121]$, so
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
reflect negative $y$ into positive $y$ locally. For $x=0$ the
code checks that the region consists exactly of the intervening
vertical sites. Take the straight path, of weight at least
$(50000/200127)^y$. Otherwise place the first site at $(0,h)$ in
columns 0 through $x$ and rows 0 through 8. In `bridges` the
column geometry proved below requires both endpoints and permits
only the translated interior bits in addition. Discard both
terminal slots and at the last column require that all occupied
fields have the label of the last endpoint. A valid filling cannot
close earlier since it must extend through the last column.

Start with $2^{47}$ units and multiply by $50000/200127\le1/L$,
rounding down, once per occupied site except the first endpoint.
The final sum divided by $2^{47}$ gives $B_v>0$. Before each pass
the maximum is below $2^{53}$, and the product is evaluated by dividing the entry by 200127 first.
Multiply the quotient by 50000 and add the floored contribution
of the remainder. The remainder product is below $2^{34}$ and the
result is no larger than the entry.
The length plus the sum of entries shifted down 16 bits is below
$2^{44}$, so the total mass is below $2^{60}$ and four choices fit
even in a single destination. The shifted sum itself fits since the
frontier list has fewer than $2^{24}$ entries (even all subsets
times all noncrossing partitions of at most five runs suffice).

### Independent choices with overlapping neighborhoods

Let $T_* = \sum_v h_v/B_v$. For each chosen type charge a decoding
weight $w_v=h_v/(T_* B_v)$. These weights sum to one. Since the
output fixes the length of the type sequence, its total preimage
weight is at most one by reconstruction. A selected window has
weighted filling sum at least $t_v=h_v/T_*$.

Join two windows in a conflict graph when their witness starts
differ by at most 229. Insert windows by increasing window start.
For a window at $t$ with witness start $s$, each previous neighbor
has window start at least $s-229-A$ and less than $t\le s+A$.
The next window starts at least $\max(x,b'_v)$ positions after a window of
type $v=(x,y)$, since it begins on an occupied site and the first gap
has length at least $x$. For each previous neighboring window except the last,
charge its cost to the distance to the next neighbor in increasing
order. The code checks $h_v\le1022\max(x,b'_v)$ and $\max h_v=94250$.
Thus the total activity of previous neighbors is bounded by
$$
 \frac{(229+2A)\cdot1022+94250}{T_*}
 =\frac{1017116}{T_*}<\frac1{900}.
$$
Here $\lceil T_*\rceil=919453930$. The program compares the
unrounded rational $T_*$.

Insert the windows in order into the independent-set sum with
activities $t_v$. If the old sum is $Z$ and the sum after removing
the previous neighbors is $Z_0$, then
$Z\le Z_0\prod_{\rm neighbors}(1+t_v)\le Z_0/(1-\sum t_v)$,
by allowing all subsets of neighbors and using the geometric series.
Adding the window therefore multiplies the sum by at least
$1+899t_v/900$. For $N=920570933$ the code checks
$1/(N-\max h_v)<899/(900T_*)$. By the binomial expansion bounded
by a geometric series,
$$
(1+1/N)^{h_v}\le 1+h_v/(N-h_v)\le1+899t_v/900.
$$
For each retained input the output sum with decoding weights is
at least $L^{-n}(1+1/N)^{10460n/1000}$. The verifier checks
$(L/C)^{1000}<(1+1/N)^{10460}$ for $L=4.002531805478$. Summing over the
retained inputs diverges. By the preimage bound the plane animal
series at $1/L$ diverges as well, proving $\lambda\ge 4.002531805478$.

## Upper bound for small perimeter

We use the exploration of #400 with a sharper count for short blocks. Let $V$ denote the set of vacant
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
The second bound counts later neighbours.
If $k\le2$ then $Z\le(3b_0+2)/2\le19b_0/12$ for $b_0\ge12$.
For $b_0=11$ integrality gives $Z\le17$. For shorter blocks
$k+e_0$ is bounded by the number of edges spanned by the block and
$w$. On $r$ sites there are at most $2r-\lceil2\sqrt r\rceil$ edges
by subtracting one per nonempty row and column, whose counts have
product at least $r$. For $r=2,\ldots,11$ this gives
$1,2,4,5,7,8,10,12,13,15$, all at most $19(r-1)/12$.
If $k=3$ then $Z\le3(b_0+1)/2$ and $w$ had no query since every
neighbor was labelled. Count $w$ as an additional lost fair bit.

Each internal edge contributes once to the sum of $m$, so the sum of
the $Z$ is $2n-P/2-(n-1)$. Thus the number of fair bits satisfies
$$
 F\le n+3-12(n+1-P/2)/19\le 3+(7n+6P)/19 .
$$
Since $2s\ge1$ and $1-s\ge s^2$, each transcript has probability at least
$$
 2^{-F}s^{N-F-M}(1-s)^M\ge(2s)^{-F}s^{N+M}
 \ge(2s)^{-3}2^{-(7n+6P)/19}s^{(12n+13P)/19}.
$$
The probabilities sum to at most one. For $P\le\rho n$ the upper
growth rate is at most $2^{(7+6\rho)/19}s^{-(12+13\rho)/19}$.

Use $\rho=71/45$, $\beta=0.291154$, $Q=1.11012$ and $b=0.291154$.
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
The arrays in `run.py` give the prices explicitly. In units of $10^{-7}$
the first halves of the interior arrays are
$$
\begin{aligned}
(z_1,\ldots,z_7)&=(2672568,2427533,2374036,2345332,2329495,2320700,2319210),\\
(h_1,\ldots,h_7)&=(8930000,9690000,10040000,10220000,10310000,10360000,10380000),\\
(v_2,\ldots,v_8)&=(9490000,10050000,10360000,10520000,10610000,10650000,10670000).
\end{aligned}
$$
Use $v_1=t=0.782$ and reflect by $z_i=z_{15-i}$, $h_i=h_{15-i}$,
$v_i=v_{16-i}$.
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
  joined the parent. For index 4 the prefix treats a restart at two more
  generously than the suffix. The forced singleton argument below
  explains both choices. At a short gap of size $r$, the neighbouring seam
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
The run prices are $a=1.3000243\cdot9866/10000$,
$g=0.3491063\cdot10016/9866$ and $e=0.4111809$. The product $ag$ is
scaled by $10016/10000$ relative to #870. Use $d=0.9296457\cdot10047/10000$.
Use $p_3=0.886\cdot10014/10000$, $p_4=0.885\cdot993/1000$, $p_5=0.8554179$ and $p_7=0.4641$.
Multiply the old
$p_1=0.772$ and $p_2=0.782$ by $10076/10000$ and $10097/10000$,
respectively. Divide the old $p_6=0.779$ and $p_8=0.793$ by the
corresponding factors. Further multiply $p_6$ by $(998/1000)(991/1000)$.
Finally multiply $p_4,p_5$ by $9993/10000$,
$p_6$ by $9981/10000$ and $p_8$ by $9992/10000$.
The program checks $g/e<d^2$.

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

### The forced singleton at index 4

If the supplier has index 4, its adjacent site at distance three
is occupied. In the present piece a run starting at two cannot
continue through three, since the seam site there would have joined
the supplier. Moreover, in the call back across the seam on this
singleton, the interior neighbor at two is unavailable by adjacency
to the site at three. That call consists of the mark alone and cannot
trigger a change on a later sibling. Its exact cost is $\beta/Q$.

Use the ordinary price including $p_1$ for this run as a reference.
In the left prefix of the scan multiply by $1/4$, allowing even
longer runs in this direction. In the right suffix require a singleton
and multiply by $315/500$. Thus the geometric mean retains a fraction
$\sqrt{315/2000}$ on a singleton. The program checks
$$
 (\beta/Q)^2\le(315/2000)\left(a p_1 d^2
 \min_{k\in\{0,3,4,5,6,8\}}p_k\right)^2 .
$$
This proves the required majorization including the possible
discount and price of the other end. A longer restart has true
weight zero, so the extra positive prefix paths are harmless.
These arguments work at both ends simultaneously. In (2) and
the subsequent use of $H$ at index 4, give this restart its exact
singleton cost and discard impossible continuations on the left
side of the inequality. Use the modified scans on the right.

When the restart at two facing index 4 is the only ordinary run,
we can recover some of the excess in this estimate. Write $m$ for
its length, $o$ for its outer wide index, and $d$ for the singleton
discount. The prefix direction assigns it $A(m)p_1/4$ because the
outer wide factor is moved away from the left end. The suffix
direction allows only $m=1$ and pays
$(315/500)a p_1 d^2 p_o^2$. The common interior factors and the
other end of the mark are left outside. The excess of the mean over
the required price is therefore
$$
 \frac{A(m)p_1}{8}
 + [m=1]\left(\frac{315}{1000}a p_1 d^2 p_o^2-\frac{\beta}{Q}\right).
$$
For $m>1$ the actual contribution is zero. For $m=1$ the true
price is at most $\beta/Q$ even with a depth cutoff. The code
checks nonnegativity before accumulating this quantity in
`forced4`. It scans one vacant column back to the mark. There is no
other restart deduction at this position. In particular the
multiple-run sums omit it, as do the residual restart tables.
This refinement applies separately in each one-run pass.
For the unmarked root neither change is necessary.

### Estimates for calls back into a strip

Write $U_{lij}$ for the scan's upper bound on the arithmetic mean
in (2). Replace it by one for a singleton with $i=7$, checking that
the original bound is at least one. Its only possible piece is the
mark, since its adjacent interior site is forbidden. Use
$$
D_{lij}=\frac{\beta^l U_{lij}}{Q X(l,i,j)},\qquad
R_{lij}=\max(0,1-D_{lij}).
$$
As inputs to later passes the code uses these ratios through length eleven. In this section
a price includes the entire subtree rooted at the indicated mark.

The induction is on the number of permitted levels. Suppose the $X$
bound has been proved at all smaller depths. An ordinary child can
therefore use $X$ and can also use $XD$, since the latter estimate
only requires $X$ on its own children. This gives the price
$X(1-R)$. At depth zero the available sum for a required child is
zero. The first refinements apply when the current piece
has exactly one ordinary run, on the same seam as the mark.
Thus the child has an outward wide end and no pending sibling.
At this first stage, for every other piece keep the original $X$ majorant and (2).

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
  For $j=4,r=2$ the main scan already uses the forced singleton
  estimate and the lower sums omit this restart.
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
site was taken. For the revised price with code 7 we use its tests and the
earlier contact established by the trigger. Neither extra assumption
concerning a neighboring seam run is made at that end. The deductions for codes
1, 2, 6 and 8 concerning the supplying piece are used only for
actual short gaps. They do not depend on the choice of scan direction.

### Computing the first two passes

Here is the accounting behind `reflection_gain`. Restrict to pieces
with a connected base in rows 0 through 11 of the original strip
($H=12$), with optional extensions described below. Row 11 retains its
interior prices. Use $1\le l\le15$ and $1\le m\le11$. Write $u=p_k$ for a wide inward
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
For an impossible configuration take $P=0$. At index 4 and distance two use the separate excess formula above instead of the short formula. The computations for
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
current mark itself is the longer neighbor. For alternative first
codes we can also subtract the first-pass savings for a sole ordinary
run on the outward side of the return, including the distance-one
observation if available. These use only the alternative vacancy
tests on the inward side. In particular no assumption about a
previous sibling in that direction enters the calculation. In
`alt` this gives the untruncated ratio
$$
 D_{mk'o}-\beta^m G_{\rm out}/(Q X(m,k',o)).
$$
The outer tests, including a possible pending sibling's multiplier,
are retained throughout. The
singleton cases at $r=4$ for $j=4,5$ still apply. The following refinements also enter the second pass.

### Removing leaves on a return

In a non-root piece every ordinary run has an occupied adjacent
interior site along it. Otherwise it would be a component by itself,
disconnected from the mark. Thus the piece supplying a singleton
mark contains the interior site at its column. For a length-two
mark the supplying piece touches at least one of its ends. These
facts hold at every call below the first generation of the tree.
We deal with the root separately below.

Consider a sole child at distance $r=2$ or $3$ on a side with
incoming index zero. Its piece returns into the supplying strip.
Measure inward distances now from the near end of that child's mark.
The previous mark occupies distances $r$ through $r+l-1$. At these
columns any occupied interior site on this side was already visited.
The default first test forbids the interior site at $r$. If $l\ge2$
we can also forbid the site at $r+1$. If the supplying piece touched
the near endpoint, the site at $r$ was occupied and neither of its
horizontal neighbors can be newly taken. Thus in this case both
$r-1$ and $r+1$ are forbidden even when $l=1$.

The first-pass estimate for the returning piece subtracts savings
only on pieces having one ordinary run. Its leaves, with no ordinary
run at all, still enter at their full interior weight. In a leaf
there is no directional change and the outer wide tests and
multipliers are automatic. Compute a lower sum $E$ of leaves failing
the additional tests but satisfying the original ones. Let $J_r$
denote the site one row farther into the supplying strip
than $I_r$. If the supplying piece touches the near endpoint,
$J_r$ too was visited if occupied, by vertical adjacency.
The array `avoided` counts the following two cases, always imposing
$I_r=0$.

* For a touched near endpoint count $I_{r+1}=1$, then the disjoint
  case $I_{r+1}=0,J_r=1$, then $I_{r+1}=J_r=0,I_{r-1}=1$.
  The scan checks $J_r$ at the next layer after the bottom pair.
* For $l\ge3$ the previous mark covers both $r+1$ and $r+2$.
  For $l=2$ with the near endpoint untouched, the far endpoint
  was touched. Its interior neighbor at $r+1$ rules out $I_{r+2}$
  by horizontal adjacency. In either situation count $I_{r+2}=1$
  or $I_{r+2}=0,I_{r+1}=1$.

For $l=1$ take the first sum. For $l\ge2$ take the smaller sum,
which is valid whichever case applies. Each pattern reads towards
the mark from the farthest test, adding a new empty prefix only
until the first required occupation. A common backward scan reads
three vacant seam columns after the mark with a free interior suffix,
then the $m$ marked columns in reverse. All columns outside the
mark have vacant seam. Consequently
one can subtract $\beta^m E/Q$ from the untruncated first-pass price
of the returning piece. Equivalently increase its rebate to at least
$$1-D' + \frac{\beta^m E}{Q X(m,r-1,o)},$$
where $D'$ is the first-pass price divided by $X$, before taking
the minimum with $X$. The code checks the rebate is at most one.
Use the longer-neighbor correction of the first pass for the
ordinary $l\ge2$ estimate. This correction and the deleted leaves concern
disjoint families, so we retain both even when the near end is touched.

The array `long` uses the unconditional bound for $l\ge2$, and
`touched` uses the near-end exclusion with the same longer-neighbor
correction. For $l=1$ the array `solo` uses the near-end exclusion
alone. At $l=2$ with two zero indices at least one end
has the stronger test available. The program compares the sum of
the two ordinary savings with the smaller of the two mixed sums,
taking the larger valid lower bound. It compares complete rounded
sums, so no difference of two lower bounds is used in isolation.

In the last one-run pass and the multiple-run sums, for a previous
mark of length two we
improve the unconditional leaf bound. When its near end was
untouched the far end was touched, so the site $J_{r+1}$ is
unavailable too. Add the disjoint event
$I_{r+2}=I_{r+1}=I_r=0, J_{r+1}=1$ to the far sum before
taking its minimum with the near sum. In `double` the verifier
adds just the increase of the clipped saving using this new
minimum, at fixed outer mask, run length and distance. In
particular, the difference of leaf bounds replaces the old
lower sum in the same expression. It is not used as a bound
on a separate event. For the mixed estimate replace the whole
unconditional value by the touched value on the selected side,
including the wide-gap bonus there. This explains the cancellation
of `dot(double0)` in the corresponding difference.

There is a related deduction for the alternative code $k'=1$.
A restart at $r=s+2$ is impossible if the supplying piece's
neighboring run continues through $s+1$. Otherwise that run is a
singleton. The supplying piece contains two distinct runs, so
connectivity forces the singleton to be touched on its interior
side. The new child returns into precisely this strip. Relative to
the child's mark the touched site is at distance 2. Its own site,
its two horizontal neighbors and the site one row farther in
are unavailable. Subtract the near-end forbidden leaves for
distance 2 from the untruncated alternative estimate, which has
only deducted outward one-run pieces. For an impossible restart
this nonnegative upper price is still valid, and its remaining
value is available for the longer-neighbor correction when applicable.

The corresponding alternative at distance three uses the two
possible contacts of a short neighboring run. The exact `corner`
bound is given under the return refinements below.

### A further deduction for wide gaps

Suppose the sole ordinary run starts at distance $4\le r\le10$
and uses the ordinary wide estimate without an alternative test
or a singleton cap. In the returning piece the near endpoint of
the previous mark is at distance $r$ looking inwards. Its interior
neighbor cannot occur in the return. The site $I_{r+1}$ is also
forbidden. For $l\ge2$ this follows from the next mark column,
and for $l=1$ from horizontal adjacency to the interior site that
touched the singleton.

For a child of length $m$ count leaves with $I_{r+1}=1$ or
$I_{r+1}=0,I_r=1$. Read all other intervening columns with
vacant seam and arbitrary interior. The two test columns give the
same initial vector for every $r$. Advancing this vector by $r-1$
vacant seam steps gives the prefix for distance $r$. Use the same backward scan
as for short gaps. These leaves pass both wide tests with multiplier
one. Their weights are identical in the two directional sums.
The first pass deducts only pieces with one ordinary run, including
in its conditional terms. Thus this disjoint lower sum $E_{mr}$ can
be deducted from the unclipped first-pass allowance for this child.

More explicitly, for inward and outward factors $u,v$ and first-pass
ratio $D'$ the second pass uses, in units of $A(m)$,
$$
 \min\left\{uv\min(1,D'),\,
 uvD'-\frac{\beta^m E_{mr}}{Q A(m)}\right\}.
$$
The code checks nonnegativity. In `wide`, slots 4 through 10
implement these prices. Slots 1 through 3 retain the alternative
estimates. Slot zero is still used in the first pass and for the
second pass at distances at least eleven. Each distance selects just one
slot. There is no deduction for an earlier mark in the common tail.

### Two ordinary runs on the marked seam

First consider three disjoint families of pieces
with exactly two ordinary runs, both on the seam of the mark. There
are no other runs on either seam. Choose the near ordinary run on the
right as the one whose allowance we reduce. Its outer end is wide in the first two families. Keep the default price of the other ordinary run.

* In the first family (`both == 1`) there is one ordinary run on each
  side. Summing the outward lists separately makes the two calls
  independent for a product upper bound. We relax any conflicts
  between them.
* In the second family (`both == 2`, nonnegative side index) the two runs are on the right,
  separated by at least three vacant seam positions. There is no
  short-gap price change between the two. After bounding the farther
  run by its default price we can again apply the improved estimate
  to the nearer run.
* In the third family (`both == 2`, negative side index) the two runs on the right have
  a short gap $s=1,2$ between them. Their default facing codes are
  $j_0=4+2s$ for the nearer and $s$ for the farther. As in the
  depth induction, bound the farther run first. If the nearer
  run's call triggers code 7, the price change for the farther
  run is included through the multiplier on that call. Thus we
  may keep the default price on the farther run outside the sum
  and reduce the price of the nearer run with second code $j_0$.

To justify using the one-run estimates, fix the piece. All conditions
for the right-hand return used in the second pass concern the mark,
its supplier, the returning run, its gap to the mark and the adjacent
interior bits at its ends. In the first two families the three vacant seam positions at the
outer end suffice for the outer test and the optional distance-one
observation. Here there is no pending short-gap sibling of that return.
Any earlier visit to the supplying strip can only remove available
cells. In particular the restrictions from the supplier and from
the covered columns of the mark still hold. The estimates for an
impossible restart or a singleton blocked by the supplier also hold.
In the initial multiple-run sums use no further pending-neighbor
saving. For a length-two mark begin with the unconditional long
estimate. Below we strengthen these estimates for the final comparison.

Let $X_R$ be the right-hand near run's price, including any index
3 substitution, and $P_R$ the reduced price used for it above. Let
$X_E$ be the extra run's price with the same convention. The arithmetic
mean of the two directional weights dominates the ordinary product
$X_E X_R$ after factoring out common interior and test weights. Thus
the saving is at least
$$
 X_E(X_R-P_R).
$$
This explains the use of the geometric price (the term $u$ in the
short calculation, or $u v$ for wide ends) in place of the arithmetic
mean when `both` is nonzero. Both factors are nonnegative. An
overcount in the original scan which cannot actually occur has
zero contribution to the desired sum, so the same deduction remains
valid for it.

To describe the construction first use $p_* = \min(p_0,p_3,p_4,p_5)$ for each wide
end. Use ordinary lengths 1 through 11 in all three families. In the first family
read the extra run forwards from a free prefix. Keep two sums with
factor $A(m)p_*$, one including the singleton discount and the other
without it. For a short gap insert the discounted sum with the
corresponding short price just before reading the one or two
vacancies. For a wide gap use another factor $p_*$, read zero to
`span-1` extra vacant seam columns, then the three test columns.
For indices 2 and 8 insert one more vacancy to rule out distance
four. Read the mark with the usual endpoint constraints. In the
second family read the extra run backwards from a free suffix with
factor $A(m)p_*^2$. Read zero to `span-1` further vacancies before
the near run's three outer test columns. Suppress acceptance through
these columns because the extra run must occur. Each scan determines
its run lengths and gaps, and the remaining steps use the same
lower arithmetic as in the one-run calculation.

The third family reads the extra run of length $n'$ backwards with
factor $A(n')p_* d^{[n'=1]}$, then multiplies by $p_s$ and reads
$s$ vacant seam columns. Acceptance is again suppressed. For the
near run the outer factor is now $p_{j_0}d^{[m=1]}$ in place of
the wide factor $v$, including its singleton discount even if
the inward gap is wide. The arithmetic mean estimate still uses
the geometric price as its lower bound. All untruncated alternative
and revised prices use the actual second code $j_0$ of the near run.
We use no optional outer observation. The first pass for that
return already includes the regular multipliers and tests for
$j_0$. The alternative inward test is independent of these outer
tests. For a blocked singleton its piece is just the mark, so
there is no change to the exact price $\beta/Q$.

For the forbidden-leaf correction in this third family the returning
piece has vacant seam outside its mark. It therefore passes all
outer seam tests for $j_0$, but its leaf weight includes the outer
multipliers. These are at least $t c_s$ in every case. Multiply each
forbidden-leaf lower sum by this factor before subtracting it from
the untruncated revised allowance. No correction for a pending
neighbor beyond these basic multipliers is needed.

### More runs beyond the nearest one

In this version each extra run in the three families above can be
the nearest member of a list of one through eight runs. All are on
the marked seam. Between consecutive extra runs use gaps of one,
two or $3,\ldots,\texttt{span}+2$ vacancies. Use the actual short-gap
product and both singleton discounts. Across a wide gap use
$p_*$ at the new end and the lower price specified below for the
previous end. At the farthest end use the mask price described below. These prices are lower
bounds on the default prices multiplying a saving on the near
run. The rule holds in either direction since the short-gap product
does not depend on the processing order. In particular after the
first possible pending trigger we need only the default suffix
bound. We take no savings on the extra list itself.

Here is the recurrence in `chain`. Write $V$ for scanning a vacant
seam column and $O$ for an occupied one, with the interior weights.
Let $E$ be the free exterior vector. Start with $R=D'=0$. At each of
eight rounds form
$$
 P=E_{\rm wide}+p_*V^3R,\qquad
 G=p_1p_6 VD'+p_2p_8 V^2D'.
$$
The new list has either a single member or a unique next gap into
the old list. The singleton term is $S=aO(P+dG)$. Put
$$
 F'=S+\sum_{m=2}^{11} A(m)O^m(P+G),\quad
 D'=dS+\sum_{m=2}^{11} A(m)O^m(P+G),\quad
 R=p_*\sum_{h=0}^2 V^h F'+
 \sum_{h=3}^{\texttt{span}-1} V^{h-3} W F'.
$$
Use $D'$ to attach across a short gap and $R$ across a wide one
with the remaining three vacancies. Here $W$ reads three vacant
seam columns away from the last run in scan order. It leaves the
first adjacent bit free, branches on the next two bits, and pays
$1,p_3,p_4,p_5$ for masks $0,1,2,3$ respectively, where the second
column supplies the low bit. In code this is `masked_near`.
For $h\ge3$ the two mask positions are entirely inside the $h$
extra columns, so these bits do not overlap the last three
vacancies. For $h<3$ the minimum price is safe even when observation
windows overlap. In either case $R$ already includes the price for
this end. When joining directly to the mark or the near run we
use $R$ without any further minimum factor. This refines the
initial construction with $p_*$ described above.
All interior steps between required runs suppress acceptance.
Reflection gives the other scan direction. The multiple-run savings omit restarts at two facing code 4.
Only the separate one-run estimate uses that excess.

Here $E_{\rm wide}$ is calculated by extending $E$ through three
vacant seam columns. Sum over the four masks for $I_3,I_2$, leaving
$I_1$ free, and pay the corresponding wide price once. In the forward
direction add an empty start after a step only if all prescribed bits
so far are zero. In reverse allow termination only if the prescribed
bits farther out are zero. This partitions the possible exteriors
with implicit vacant columns and replaces the crude $p_*E$ bound.
The outer list in the second and third families uses one shared
backward scan. Negative side indices supply the two short gaps,
the others supply the wide gaps. These cases are disjoint.

There is a stronger estimate when both lists are nonempty.
Fix the current piece. Let $x,y\in[0,1]$ be the relative savings
on the nearest run on the right and left, each with its own
list continued at the default prices described above. Set a
missing saving to zero. We may bound the two lists simultaneously
by the product of their reduced prices. Indeed, all restrictions
used on each list come from the present piece, its supplier or
runs on that list. We can ignore conflicts with the other list.
Equivalently, for each possible earlier list the later list has
the same upper bound. Summing it out leaves the earlier list
with precisely its own estimate. Only the basic mark multipliers
are used, with no extra pending-neighbor correction. For length
two the unconditional exclusion works on both sides. If we know a
particular end is touched, we can also use that fact on its side.

Thus the relative saving on the product is at least
$$
 x+y-xy \ge (x-x^2/2)+(y-y^2/2).
$$
The difference is $(x-y)^2/2$. A side with just one ordinary
run uses this improved share. With two or more ordinary runs
we keep the simpler $x/2\le x-x^2/2$. In the first family the
code computes the original price factor $u$ and saved factor $v$
at each fixed length and mask, checks $0\le v\le u$, and replaces
$v$ by $2v-v^2/u$ before the final division by two. This realizes
the improved share with $x=v/u$. The other list enters at its
lower price in the saving as before. In the second and third
families the prefix combines the empty side at full weight and
the opposite list at half weight. A piece with runs on only one
side uses the full directional saving on that side.

### Using the one-run prices in the list calculation

The verifier calls `update_prices` twice. The first call follows
the second one-run pass, before either list calculation. It sets
the ratios for first codes 0 through 5 and wide outer codes from
the one-run savings alone. For short first codes it retains the
longer-neighbor option. It uses the optional outward observation
at all lengths. Alternative prices also take the smaller
bound using just the outward one-run deduction. At this point all
the residual tables from `capture` are available.

For a near run with a wide outer end the same leaf, outward,
inward and alternative exclusions used in the last one-run
calculation below are valid in the list calculation. They concern the returning child and depend only on the local
observations already available in the current piece. For the outward observation we know the three vacant
columns and the measured interior bits. The previous mark and
supplier exclusions on the inward side still hold, including
when an extra list is on the other side of the previous mark.
Thus for these wide outer ends we include `out` for the short
return, `res` and `out` for the wide return and `alt` for the
alternative. We omit these residual deductions for outer codes
6 and 8. No additional pending-run estimate enters here.

The second call includes the two list sums in the input ratios
for the last one-run pass. The lists are disjoint from the
one-run pieces in the residual tables. Consequently those
tables still describe exactly the same one-run payments.
The alternatives continue to use the outward one-run bound
alone. This order uses only previously established bounds at
smaller tree depths.

### The pending neighbor

For a call with second code 6 or 8 there is a pending run in the
supplying piece starting at distance $s=2$ or 3 respectively.
Its length is fixed before we sum over the current call. In the
last pass we form five savings for that call and take their
minimum after summing over its pieces. The following deductions
concern only this pending side.

On a leaf of the current call, enumerate all adjacent interior bits
$I_1,\ldots,I_{s+4}$ with the seam vacant outside the mark.
Use $k=7$ if the usual trigger fires and $k=s-1$ otherwise.
The leaf already carries $(p_k/p_{s-1})t^{I_s}$. Say a column
$c$ is blocked if one of $I_{c-1},I_c,I_{c+1}$ is occupied. The
pending call cannot take the interior site at a blocked column
because it was either occupied here or adjacent to an occupied
site here. Put $p_{\min}=\min_{o\in\{0,3,4,5,6,8\}}p_o$.

* If the pending run has length one and column $s$ is blocked,
  its piece is just its mark and has cost $\beta/Q$. Replace
  its allowance by at most the fraction
  $\beta/(Qa p_k d^2 p_{\min})$. The two discounts cover even
  a singleton with short gaps at both ends.
* For length two, restore the additional missing edge at $s+1$
  when $I_{s+1}=1$, retaining the fraction $t^{I_{s+1}}$.
  If both $s$ and $s+1$ are blocked, multiply this fraction
  by $\beta^2/(Qag p_k p_{\min})$ as well. The pending piece
  then consists of its two marked cells alone. The restored
  edge is separate from the price of that piece.
* For length three restore the edges at $s+1$ and $s+2$, retaining
  $t^{I_{s+1}+I_{s+2}}$. If all three columns are blocked, multiply
  this by $\beta^3/(Q a g e p_k p_{\min})$ since only the mark remains.
* For length four restore three edges, retaining
  $t^{I_{s+1}+I_{s+2}+I_{s+3}}$. When all four columns are
  blocked multiply also by $\beta^4/(Qag e^2 p_k p_{\min})$.
* For length at least five retain $t^{I_{s+1}+I_{s+2}+I_{s+3}+I_{s+4}}$,
  restoring four additional edges.

These extra edges have the same uniqueness proof as the edge
at $s$. A blocked run consisting of its mark alone cannot trigger
a change on the next sibling. Thus in the reverse summation the
allowance used in each fraction really is available, with the
usual default bound for subsequent siblings. For each mask the
code subtracts one minus the retained fraction, times the
trigger-adjusted leaf weight. It reads the bits in reverse and
permits earlier termination only if all remaining prescribed
bits are zero. For code 6 these leaf terms already include the exact trigger multiplier.

On pieces with one ordinary run on this side, the pending run of
length at least two rules out a restart at $s+2$. For length
at least three it also rules out a restart at $s+3$. In each
case the preceding seam cell is already in the pending run
and a restart there would have been visited with it. For these
two different positions the verifier keeps the exact remaining
upper prices from alternative slots 1 and 2 in the calculation
of the saving. It adds their lower sums on the impossible pieces
to the corresponding branches. Thus the price already deducted
is never deducted again. These two families are disjoint from
one another and from every leaf event. The wide-return additions
at distances seven and above cannot overlap them either.

For these same two impossible positions, include the remaining
payments on the side having at least two ordinary runs (`multi`).
This side was charged from the geometric price. If there is no
opposite list, the residual can be removed in full. With an opposite
list, count half of the residual. Indeed the saving already assigned
on this side is $x/2$, so adding $(1-x)/2$ brings its share to
$1/2$. The other share is at most $1/2$ even for the improved
quadratic rule. The computation uses the same list prices and
prefixes as the underlying saving. These pending deductions first
enter in the last pass, never in their own input prices.

This is a finite-depth induction. The one-step estimate at any
smaller depth needs only earlier $X$ bounds. The first pass for a
child uses those estimates for its own children and the earlier
$X$ bounds. The second pass thus bounds the current call assuming
only the induction hypothesis. With $G'$ the final savings after the third pass below,
the required check is $\beta^l(U_{lij}-G')\le Q X(l,i,j)$.
For $l>15$ only the code 7 leaf correction below is used, and only through length 20. For a singleton with first code 7 check
$\beta\le QX$ directly. This proves the induction step also when
some possible subtrees are too deep to occur, since their allowed
contribution is zero. At a depth cutoff one may enlarge the
sum by allowing fictitious continuations at their proved bounds
before deleting impossible cases.

### A third pass through the one-run pieces

For a return with outer code $0,3,4,5$ and first code other than 7,
the second pass has left all leaf contributions intact.
For a singleton with outer code 0 and the optional outer distance-one
observation, use the trigger on a sole outward run at distance 2.
In units of its ordinary price, the remaining fraction after the
`solo` deduction is $1-\texttt{solo\_rebate}$. The alternative fraction
is at most $(p_7/p_1)(1-\texttt{revised}[m,7,o,\mathrm{adj},0])$,
by the same three unavailable interior sites used in the first pass.
The positive part of the difference gives an additional saving.
Here `adj` refers to the returning run's own outer bit.
For a longer mark apply the same rule using the remaining
fraction in `long`. When applying this optional price the code skips the
mixed-contact improvement. When collecting residual prices for outward
restarts, exclude distance two at this observation for every length. When the first code is 1 or 2 and the neighboring run
is known to continue, the additional saving for an impossible restart
at $s+2$ is still available. Use the second-pass remaining payment
on the one-run family only. This is `gain[l,j,i,1]` in the reflected
direction and is separate from both multiple-run pieces and leaves.
Use this untruncated second-pass estimate when removing impossible
pieces in the last pass.

Repeat the one-run calculation with these revised prices. The
multiple-run deductions are kept unchanged and added once. Alternative
first codes use only the outward one-run improvement detailed below. When there is a
pending sibling (outer code 6 or 8), the earlier price used for
leaf deletion stays unchanged, so that no deduction for a pending run is needed at that depth. Each replacement uses an estimate at a
smaller depth with the same $X$ induction hypothesis. The final
comparison uses this third pass.

### Removing returns with another ordinary run

Use the second-pass estimate before clipping whenever the outer
code is wide and the inward code is $0,1,2,3,4,5$. At this point the
one-run pieces in that estimate have already received some deductions.
We can still remove their remaining allowance when an additional
test makes the whole piece impossible. The following describes the
accounting precisely. Distances in this paragraph and the next are
from the returning mark. Call the first direction inward and the
second outward.

Fix a one-run piece in the return. Factor out all its site, edge
and mark test factors. Write $A_*$ for its directional arithmetic
mean and $P$ for the unrounded price left by the second pass.
The second pass subtracted a lower sum for $A_*-P$ on a finite
set of paths. Even on a path outside that set the price $P$ is at
most the geometric price and hence at most $A_*$. On impossible
pieces a further deduction of any lower bound on $P$ is valid in
both cases. The comparison is to the exact path sums before
rounding. All lower sums round down separately. No subtraction
of rounded approximations is used to estimate $P$.

The program builds the following lower sums while evaluating the
second pass (`capture`). For a wide restart at distance $h=4,\ldots,10$
it uses exactly the remaining payment `fee0 * pay` in
`rem_wide` for distance $h$, with the same observed masks and
outer distance-one bit. At distance eleven it can use the payment
for four, since that payment is bounded by the uncorrected base
payment used at eleven. Here the end facing the restart has code
$0,3,4,5$. We omit distance four under codes 4 and 5, which might
have the singleton cap.

For restarts at two or three with code 0 on the facing end,
`short_rem` uses the smallest of the three remaining prices from
`solo`, `long` and `touched`. This also covers a choice between
the two length-two estimates. When the facing end has code 3
only the restart at three occurs, with the code 7 payment already
including the trigger. Skip short restarts under 4 and 5.
For the outward direction, skip distance two at code 0 if the
distance-one observation might have given a further reduction.
These rules account for all optional deductions on the side in
question. In particular the observation on the outer side is
never used for the inward restart. Store short sums separately
for minimum run lengths one, two and three.

Apply the following deletions in the third pass and in the wide-outer
list cases described above, with $r$ the
distance from the returning mark to the previous mark.

* For an inward restart under wide tests (`res`), $4\le r\le10$,
  the seam site at $r$ is already visited. No new run can start
  at $r-1,r,r+1$. For a wide restart use these three possible starts
  in $4,\ldots,11$ with three vacant seam columns for its mask and
  $h-4$ additional vacancies. For a short restart $h=2,3$ use
  $4\le r\le h+3$ and require length at least $r-h$. Such a run
  reaches $r-1$. Read the $h-1$ intervening vacancies and pair the
  resulting vector with the forward mark vector for the opposite
  end, reflecting to read inwards. The forbidden restarts satisfy
  the original wide tests, including the relaxed test at 4.
* For an outward restart (`out`), use the same forbidden inward
  interior patterns as for deletion of leaves. Read the outward
  run with the above remaining price, through its gap, and then
  through the returning mark. Pair with the forward forbidden
  prefix instead of the ordinary free prefix. These pieces have
  vacant seam on the inward side. For a short return, take the
  minimum over the relevant patterns separately for this deduction
  and the leaf deduction. The longer-neighbor exclusion concerns
  inward restarts only. For a wide return, use the two-bit exclusion
  for $I_r,I_{r+1}$. These outward restarts are disjoint from all
  the inward restarts. In either direction, a piece with two ordinary
  runs receives none of these extra deductions.
* For an alternative inward code $k=1,2$, the untruncated alternative
  bound only removed outward restarts. In addition to the leaf
  deletion we may remove an inward run starting at $k+3$ or $k+4$. The
  previous mark is at $k+3$ or $k+4$, so both starts are impossible.
  For this lower sum (`alt` in `avoided`), use the wide payment
  for four, bounded above by the geometric price. The mask must
  have its distance-two or distance-three bit zero, respectively,
  to enforce the alternative vacancy at $k+1$. Read another $k-1$
  or $k$ vacant seam columns, respectively, before the mark. No new sibling assumption enters this estimate.

The sums just described omit the returning mark's own payment.
Multiply them by $\beta^m/Q$ before subtracting from the corresponding
unclipped estimate, and take the smaller of that result and the
previous cap. In particular the program never subtracts again from
a price already clipped to $X$. Each saved amount is used with
its corresponding untruncated estimate. The additional one-run
deletions are used only with a wide outer code, so there is no
pending sibling deduction in the return.

### More exclusions for wide returns

For a singleton previous mark, or a known touched endpoint, the
supplying piece contained the interior site at the previous endpoint.
Among leaves with $I_{r+1}=I_r=0$, the events $J_r=1$ and
$J_r=0,I_{r-1}=1$ are therefore also impossible. The extra scan
reads these three columns then $r-2$ free columns with vacant seam.
Use the gain at facing code 0 for a singleton and on the touched
side of the mixed length-two estimate. At code 3 the shifted test
below replaces it.

At facing code 2 or 8 and $7\le r\le10$ there was a second
supplier run three columns closer to the return. Let $d=r-3$.
Inward restarts forbidden by the same seam test at $d$ provide
another `res` sum. The intervals of wide starting positions
$[d-1,d+1]$ and $[r-1,r+1]$ are disjoint, and no short restart
was counted for $r\ge7$. The leaf test also strengthens. In the
case $I_{r+1}=I_r=0$ the return cannot have $I_d$ or $I_{d-1}$.
The latter is excluded by the second site of the supplier run
if it continues, or by adjacency to the interior neighbor of a
touched singleton otherwise. Read two unrestricted interior bits
between the old pair and this new pair. Require $I_d=1$ or
$I_d=0,I_{d-1}=1$ and then read $r-5$ more vacant seam columns.
The code is allowed to omit some empty prefixes in a lower sum.

In each case the additional saving is the positive part of the
old payment minus the new cap. The gap calculation for the extra
sum uses exactly the same inward masks and endpoint multipliers
as the original calculation. At code 2 or 8 the three near-mark
columns are separate from the three mask columns. These two
additional savings enter only in the third pass.

### Path and restart refinements from `mrcoven94-14`

The following rules specify which of the preceding return savings are
strengthened. They do not change the upper scan. Call the parent piece the supplier of the current mark. A return goes
back into that supplying strip. In the next paragraphs measure
distances from the returning mark towards the current mark, unless
otherwise specified. Write $I$ for the first interior row and $J$
for the second. The near endpoint of the current mark is at $r$.
A cell of the supplier and all its edge neighbors are unavailable
to a return in the same strip. A seam cell already visited by any
piece, together with its two seam neighbors, is likewise unavailable.
These statements concern new cells, apart from the prescribed mark.

For the leaf sums with $r=2,3$ the original test requires $I_r=0$.
The following additional events always refer to leaves satisfying
that test. Each pattern reads the columns in decreasing order of
distance. Omitted interior bits are free. The same vacant exterior
and marked suffix are used as for the original leaf calculation.

* If the supplier touches the near end and contains $J_r$, both
  $J_{r+1}$ and $J_{r-1}$ are unavailable. In addition to the near
  events, require all three $I$ bits centered at $r$ and $J_r$ zero
  and count either of those two $J$ bits occupied, taking the farther
  one first to make the cases disjoint. This is event 6.
* For length two with just the far end touched, the supplier contains
  $I_{r+1}$. To be connected to another seam run it must continue
  from there to $J_{r+1}$ or $I_{r+2}$. The other two neighbors are
  on the mark and at the untouched end. The ordinary length-two far
  exclusion already counted occupation of either $I_{r+2},I_{r+1}$
  or, with both vacant, $J_{r+1}$. With all these vacant the vertical
  continuation also forbids $J_{r+2},J_r$, and the horizontal one
  forbids $I_{r+3},J_{r+2}$. Count the union in each pair by testing
  the first site and then the second with the first vacant. Add the
  smaller sum to the length-two far exclusion and take the minimum
  with the near exclusion. This is entry 7 in `avoided`.
* For length at least three the original far exclusion counts
  $I_{r+1}$ or $I_{r+2}$ occupied. If the near end is untouched,
  either the next column is touched, forbidding $J_{r+1}$, or
  $I_{r+3}$ is unavailable. Indeed for length three in the latter
  case the last end must be touched, and for longer marks the
  column is covered. Add the smaller of those two extra sums with
  the first two bits absent, then take the minimum with the near
  exclusion. This gives entry 8.

For a singleton with both incoming indices zero, a path from its
interior contact to a different run has to use one of the two
side neighbors or the next interior row. The first case permits
the distance-one trigger on that side. The second permits event 6
on both sides. Take the smaller of these two improvements after
summing over pieces. For length two with both indices zero, choose
a touched endpoint with a departure to the next row or outwards
along the first row. Such an endpoint exists by following a path
to another run until it leaves the two adjacent sites. For a
restart at two use the smaller of the event 6 improvement and the
improvement from changing to code 7. The other end keeps entry 7.
Compare this mixed sum with the sum using entry 7 on both ends.
In these comparisons the differences in `gain` cancel the complete
old terms before including the replacement bounds.

For length two in the multiple-run families, apply the length-two
leaf improvement with $J_{r+1}$ as well. At code zero form the two
versions with the unconditional and the near-contact pattern,
using the same outer penalty as before. In the final mixed comparison
include the near version on the chosen touched side in all three
families. The replacement in `newlong` recomputes exactly the old
short-gap vector, removes it and inserts the new one. The unchanged
wide summands were added by integer addition with unit coefficient.
The two short-gap summands for $r=2,3$ are rounded exactly as when
first added, since code zero has no gap tests or multipliers.

A short return facing code zero also admits further inward deletions.
The second pass extended-neighbor test already removes a restart at
$r+2$. When the current mark has length at least three the start
$r+3$ is impossible too, by the seam cell at $r+2$. For length two
and opposite index $1,2,6,7,8$ the far side of the current mark has
a visited seam neighbor at $r+3$ or $r+4$, ruling out both starts.
This includes code 7 produced by a substitution at a short gap.
Opposite index 5 puts supplier interior sites in both columns, and
index 4 puts one at $r+4$, excluding just that start in the latter
case. In `capture` save the remaining second-pass one-run prices
at $r+3$ (alternative slot 2) and $r+4$ (ordinary wide slot).
In the first case the distance-three bit in the mask is $I_r$
and is forced vacant. In the second case the extra vacant columns
include the test at $r$. These are disjoint from the outward
deletions and all leaf deletions.

For each extra exclusion the code subtracts payments from the
unclipped upper price. In rebate units, if $u$ is the previous
unclipped rebate, $v$ its improved value after clipping below at
zero, and $c$ an additional deletion, the increment is
$\max(0,u+c-v)$. Two disjoint increments based on the same $u,v$
can be added, since their sum is at most $\max(0,u+c_1+c_2-v)$
when $v\ge u$. All leaf replacements use the new lower bound in
the same expression as the old one. This explains the incremental
terms in `depart`, `double` and `farther`.

For incoming code 3 use the known supplier contact at offset two.
For 4 or 5 use the contact at offset three. For a wide return at
distance $r\le10$ with the contact at distance $d\ge2$ from the
return, its leaf cannot use $I_{d+1}, I_d, J_d, I_{d-1}$.
Read those four tests in order, requiring all previous ones vacant
when counting a violation. The step at $d$ reads both rows. Use
this lower sum in place of the previous two-bit leaf sum if the
resulting price improves. This is `shifted`. The gap is at least
four for index 3 and five for 4 or 5. No alternative or singleton
slot is involved. This change applies only in the final one-run
pass and on the side with at least two runs. For a singleton at
code 3 it replaces the earlier optional wide bonus.

For alternative slot 2 (`corner`) the neighboring supplier run starts three
columns from the return. If it has three or more cells the return
cannot occur. Otherwise the site at three is touched, giving the
near exclusion, or the site at two is touched. In the latter case
either $I_2$ occupied or $I_2=0,I_1=1$ is forbidden, always with
$I_3=0$. Take the smaller sum. In the last pass either alternative
can also use the one-run outward part of the second pass. More
precisely take the smaller of the previous untruncated ratio and
$D_{mk'o}-\beta^m G^{(2)}_{\rm out}/(Q X(m,k',o))$. Here
$G^{(2)}_{\rm out}$ excludes both `extra` and half of `second`,
so the only ordinary run is on the outward side. This
requires only the incoming vacancy test on the inward side.
It uses the ordinary outward observations, with the distance-one
trigger for every length. The alternative inward deletion and
the leaves remain disjoint from these outward pieces.

For clarity, the path test in the mixed length-two comparison is
used only at $(i,j)=(0,0)$. In `ratio` the two directions must both
have an entry with final key 2. Those entries are made only at a
zero facing index. For $l=1$ the optional observation at $j=0$
can be used directly when the outer distance-one bit is known to
be present. If that bit is unknown or absent and $i=j=0$, the minimum
over the two departure cases suffices by reflection.

The departure arguments require that the supplier connect the run to
another seam run. This always holds in a non-root supplier, since it
has its own mark. A root with no seam runs has no calls.
If it has two or more, each
run connects to another one. For roots with a single seam run use the uncorrected
marked estimate $\beta^l U_{lij}/Q$ for the only child, using the proved
$X$ bounds for its descendants. Its two wide indices can be
nonzero. For each fixed pair the bound is finite, and beyond the
tail cutoff it is bounded by a common constant times $X$ by the
same tail check. Hence it is at most a constant times the ordinary
run price uniformly in length and indices. Summing these roots
against the ordinary root sum costs only a constant factor.

### The earlier contact at index 7

All uses of index 7 come with information about a previously
visited interior site on the side now being explored. Measure
distances from the first end of the mark, positive outwards.
For the usual trigger, the earlier visit took $I_1$. This also
holds for the substitution at index 3 and the optional observation
at a zero end. For the additional one-vacancy trigger it may instead
have taken $I_0$. In the first case $J_1$ is unavailable by vertical
adjacency. In the second case $I_{-1}$ is unavailable by horizontal
adjacency. The latter lies along the mark for $l\ge2$. The identity
of this blocking site is fixed before summing over pieces of the
current call. If either option is possible, the lesser saving is valid.

For $2\le l\le20$ compute two lower sums of leaves under the usual
code 7 vacancies $I_2=I_1=I_0=0$. The entry in `seven` with mode 1
requires $J_1=1$, while mode 0 requires $I_{-1}=1$. Both only use
the marked run and otherwise vacant seam, including the opposite
seam. Read the three leading columns into the mark, restricting
row two at distance one for mode 1. In mode 0 restrict row one in
the second marked column. Do not add a later empty start after
a required occupation. The end of the mark is paired with the
free vacant-seam suffix for a wide outer code. For outer indices
6 and 8 first read three extra vacant seam columns backwards with
all eight possibilities for the row-one bits. The multipliers are
exactly the ones in the table. Acceptance at a step requires that
all prescribed bits there and farther out are zero. The usual base
and extension rules apply to these lower sums.

Take the minimum of the two leaf sums in `ratio` whenever applying
a corrected bound at index 7. The raw ratio does not use either.
The one-run and list savings have no leaves. For the pending
calculation in the final pass, use its leaf terms only for mode 1
and require $J_1=0$ in their prefix (`clear`). The restart terms
in those branches still use their original prefix. Additional
one-run exclusions for mode 1 are described below. If the two
leaf sums are $E_0,E_1$, the code checks $E_0\ge E_1$ when
combining these refinements. It adds at most
$\min(E_0-E_1,D)$ to $E_1$, where $D$ is the sum of valid further
savings for mode 1, including the minimum over pending lengths
when applicable. The result is $\min(E_0,E_1+D)$. This uses
complete lower bounds for both options.

### Returns next to a known occupied column

For incoming 4 or 5 and restart distance four the supplier's
interior site at three forbids the first adjacent site of the
returning mark. Retain the singleton cap for $m=1$. For $2\le
m\le11$ count leaves with this first site occupied, reading the
first marked column with that bit set, then the other marked
columns. Free exteriors have vacant seam. These leaves satisfy all
wide tests. Subtract their payment from the unclipped return price
before taking the smaller cap, using the lower multiplier $t c_s$
when a second short gap of size $s$ follows. These are not the
ordinary wide slots 4 through 10. This change is confined to slot
3, omitted from the inward residual tables as above.

For the short return facing zero with previous length two, opposite
index 3 places a supplier interior cell at $r+3$. Thus a restart
there is impossible because the seam site would already have
joined the supplier. Use the same start-three deletion as for
length at least three. The analogous tests for other opposite
indices are unchanged.

### Weighted forbidden leaves before another short gap

In the short-list case there is no need to pay only the minimum
multiplier on every removed leaf. For $j_0=6,8$ reuse the weighted
three-column suffix from the code 7 calculation, without any
code 7 restriction at the first end. Prepend the $m$ occupied
seam columns. Pair this with the forbidden prefixes for the
near, far and length-two tests, the two corner alternatives and
the wide two-bit test. Take the same sums of disjoint cases
and minima over possible contacts as in the unweighted calculation.
This gives `deletion` for the two short-list cases. For the shifted
replacement keep the lower multiplier $t c_s$ on the new leaf sum,
removing the entire old weighted deduction before testing the new
cap. No pending savings have entered these input prices.

### Payments remaining on single returns

In the final one-run pass, after all ordinary deductions for a
piece with exactly one ordinary run, we can keep a lower bound on
the price that those deductions leave. We use this only to measure
a further saving. As with the earlier residual sums, compare to the
unrounded saving on each configuration before summing. The ordinary
deduction has subtracted the directional excess over the reduced
price. Any rounding down, or omission of that configuration from
the lower sum, leaves at least that reduced price available. This
works for the full class of pieces, independently of the choice
of connected base in each sum.

The six entries of `floor_price` are minima in units of $A(m)$,
for $1\le m\le11$. Take the minimum over all masks and outer
observations, including the outer wide factor. Starting a minimum
at one can only weaken it. With the distance measured from the
current mark, these are the six uses.

* Facing 2 at distance five or six, entries 1 and 2 take the
  remaining payments for alternatives 1 and 2. These uses have
  no extension condition on the neighboring run.
* Facing 0 at two or three for $l\ge2$, entries 3 and 4 start with
  $p_k u$ times the fraction left by `long`. Here $u$ is the
  outward factor with any singleton discount for the inward gap.
  Deduct the length-two improvement, both departure improvements
  for lengths two and at least three, and the restart increment
  for flag 7, all in the same relative units. This overestimates
  the deductions for either length class. In fact the sum of the
  length-two improvement and the flag 7 increment dominates
  the flag 3 increment alone by the formula for clipping, since
  flag 7 adds another restart to flag 3. The code checks the total
  fraction removed is at most one. These prices are used only
  opposite 6, 8 or 7, so there is no mixed-contact test, optional
  observation or longer-neighbor bonus on this zero end.
* Facing 2 at distance seven or greater, entry 5 takes the minimum
  of the remaining payments with and without the offset bonus
  and of the uncorrected wide slot for larger distances.
* Facing 0 ($l\ge2$ opposite 6, 8 or 7), or facing 7, entry 6
  uses the ordinary wide payments at distances four through ten
  and the uncorrected payment beyond ten. No extra wide bonus
  applies in these cases.

For 0 and 2 opposite a pending end, add a forward prefix
containing one ordinary run to the empty-side prefix only when
computing the five pending leaf terms. The run starts after a free
exterior. Use entries 3 and 4 with one and two vacant columns
respectively at a zero end. At a 2 end use entries 1 and 2 with
four and five vacancies, requiring the interior vacancy at
distance three. For wide slot 6 use three to seventeen vacancies.
For slot 5 use six to twenty, again testing distance three. The
other seam is vacant. Charge the corresponding minimum times
$A(m)$ and read the mark. For any fixed piece, reducing the
opposite child's price is compatible with the pending reduction:
the latter depends only on the current piece and the pending
run. Earlier visits may further restrict the subtrees. Thus
if the opposite price left is $P$ and the fraction saved on the
pending run is $f$, we may subtract at least the computed lower
bound on $P$ times $f$. The trigger and edge multipliers are
already included in the pending mask sum. The terms for impossible
restarts on the pending side use the unaugmented prefix.

For index 7 and mode 1, the piece itself is impossible whenever
$J_1=1$. Count an inward single run using entry 6 and three to
seventeen vacancies, imposing $I_2=I_1=I_0=0,J_1=1$. Pair the
result with the same outer suffix as for the excluded leaves.
At a zero outer end also count one outward run and no inward run,
using entries 3, 4 and 6 in reverse, paired with the excluded
leaf prefix. These two one-run families are disjoint. We remove
only the remaining payment on each. They are separate from the
pending leaf and restart terms for this index. These deductions
and the augmented pending terms are used through length 15 only.

For the length-two mixed-contact comparison there is a further
case at $r=3$. A horizontal departure toward the return uses
$I_2$ in the returning coordinates. It forbids $J_2$ and $I_1$
in addition to the near exclusion. With $I_4,I_3,J_3,I_2$
all vacant, count $J_2=1$ or $J_2=0,I_1=1$. Use the lesser of
this improvement and the vertical departure improvement. When
a second-pass price uses the optional outer observation it omits
the mixed-contact comparison so the two do not overlap.

### Later impossible restarts

On the pending side at 6 and pending length at least four, seam
column five belongs to the pending run. Thus a restart at six
is impossible as well. Take one ordinary run with that start and
use entry 6 of the minimum price table. The ordinary payment at
this distance uses wide slot six with no offset adjustment. Read
five vacant columns with $t$ when $I_2=1$ and use $c_1$ in every
case as a lower bound on the trigger factor. This excludes a
different run position than in either preceding deletion. Add
this contribution to the last two pending branches only, using
the original prefix.

In the one-run short return facing zero, use both restart
deletions $r+3,r+4$ for $l\ge4$. The previous mark covers
$r+3$, preventing either restart. When $l=3$ and the opposite
code is 1, 2, 6, 7 or 8, the previous mark covers $r+2$ and a
visited neighbor lies at $r+4$ or $r+5$. Thus both deletions
still apply. Flag 8 uses both restart amounts with the ordinary
long baseline and no length-two leaf term. The bound in the
minimum price table remains valid since the length-two improvement
plus flag 7 dominates flag 8 as well.

### Extensions above a connected base

For each lower sum in `reflection_gain` choose a connected base
in rows 0 through 11. Call its occupied sites in row 11 anchors.
Add cells in rows 12 through 14 only, leaving the opposite seam
vacant. All strips here have the mark on row zero. Extensions
change neither the seam data nor the first two interior rows,
so all savings and exclusions used on the base still apply.
An extension may widen a piece. The span bounds apply only to
the base. Deleting the three added rows recovers it uniquely.

For each anchor allocate its column and, if the immediately
preceding column has no anchor, that column too. The left exterior
is implicitly vacant. These blocks are disjoint. Within a block
allow any subset of the three upper rows connected to the anchor
when the anchor is included. This includes the empty choice. The
union with the base is connected, and the fixed blocks make the
choices recoverable. Charge the exact site prices and vertical
edges, including the edge down to the anchor. In a two-column block only the anchor column can have an edge
down to the base. Charge horizontal edges within the
block exactly. At each new site in its leftmost column, also pay
$\min(1,h_y)$. This covers the possible horizontal edge to the
previous block, even when that edge is absent. Thus multiplying
the block payments gives a lower bound. In each scan direction we
can choose the blocks using the left neighbor in that scan's
coordinates. Each directional saving is bounded separately, so
the choices need not be invariant under reflection.

For a single column the connected subset is a stack. Its sum is
$A_{12}$ where $A_{15}=1$ and
$$A_y=1+z_y v_y\min(1,h_y)A_{y+1}.$$
For two columns the verifier enumerates all 64 subsets, grows
the reachable set from the anchor for as many rounds as there
are chosen sites, and sums the indicated payments for the
connected choices. Write $P$ for that sum. When row 11 is
occupied multiply its site price by $A_{12}$ and, if the old bit
is zero, multiply by $P/A_{12}$. The code checks the ratio lies
between one and two. Both multiplications round down. The
initial scaled factor is at most the scale since $z_{11}A_{12}<1$
by the displayed recurrence and prices. Products before shifts
are below $2^{51}$ since the scale is $2^{24}$ and all subsequent
individual multipliers are at most two. The completed transition
is checked to be at most one.

### Accounting for the two trigger bits

Write $c=p_7/p_1$. On side 6 the required multiplier is exactly
$$ t^{I_2}\big(c+(1-c)[I_1=I_2=0]\big). $$
Compute two sums, the ordinary one including $t^{I_2}$, and
a restricted one with both bits zero. The latter uses temporary
test 9 and the same seam rules as 6. Combine with coefficients
$c$ and $1-c$ before the marked columns on the left, or after
assembling the corresponding right gap vectors in `end_sum`.
The three-column mask can overlap either bit, so the restricted
sum checks the mask too. For the left list, 6 cannot have a
short restart and both passes begin with the same wide list.
On the right the longer-neighbor savings at distance four use
the same split. For the separate impossible restart at distance
five retain the lower multiplier $ct^{I_2}$ only. The pending
leaf masks already give both bits explicitly. There is no extra
factor in the final dot products. This change concerns the lower
sums only. The main scan continues to test both bits directly.

### Implementation of the lower sums

* The column scan below is run forwards through the mark and backwards
  to its right. The first two one-run passes use base height $H=12$ (rows 0 through 11).
  There are up to `span` columns of free interior at each extreme beyond the
  three test columns. These passes use `span = 30` and share their marked
  prefix vectors. Wide codes with no ordinary run in the prefix
  share the same vector because their tests all pass. The third pass reuses the same
  height, span, transfer layers, free exterior sums and marked
  prefix vectors. The revised prices enter only on the other side
  of the cut. The same parameters apply to the forbidden leaves and the
  multiple-run sums. This base and its extensions are used only for deductions.
  Omitting allowed paths from a nonnegative saving weakens the deduction
  and preserves its direction. The full upper scan still uses 16 rows.
  The bottom is vacant except for the mark and the specified ordinary runs. The left scan includes shorter prefixes by adding the empty
  unit at each possible starting column. The backward scan accepts through the
  end of the free suffix. Accepting earlier represents implicit vacancies.
  Where subsequent prescribed bits might conflict with acceptance the program
  suppresses it. This can discard contributions, which is safe for a lower sum.
  In particular, the scan never accepts before the ordinary run.
* In the revised one-run passes and the calculation with one run on
  the chosen side and a list on the opposite side, the right exterior
  is identical. Its successive occupied columns are indexed by the
  mask, the distance-one bit and the length. The weights for choosing
  a particular child are applied only after these columns, so these
  vectors can be shared. Backward steps reset the two terminal slots
  of their input and never change the other entries. The cache is
  bypassed for a right exterior with an additional list.
* For each fixed facing index, the one-run calculation caches scalar
  products of identical prefix and suffix arrays. The final pending
  sums bypass this cache because they also use temporary prefixes. Both arrays stay
  live for the whole inner loop, so their object identities suffice.
  The dot product excludes terminal slots, and the endpoint multipliers
  are applied after lookup. The cache is local to that facing index.
* On the left the three distances are read in order 3, 2, 1. On
  the right the ordinary run's outer mask is fixed by two bits
  at distances 3 and 2. Then the run is read backwards. Combine
  the four possible outer masks using the displayed losses,
  keeping the inner mask separate in the wide case.
* For $r=2,3$ use the allowed restart test and charge the short
  factor. For $r=4$ indices 2 and 8 prohibit the restart. For
  $4\le r\le6$ the inner mask bits are at distances $r-2,r-3$
  from the mark. Apply any mark tests at those same positions,
  counting each column once. In `merge` the code saves the result of
  reading the three seam vacancies for each price and mask. Each
  mask fixes the two relevant interior bits. Therefore for a given
  incoming test we can skip any incompatible masks and apply the
  corresponding product of extra factors to each remaining vector.
  The factors are constant on that mask, so this gives the same
  unrounded sum as applying them at their columns. The program
  rounds the new product and its application down. The same rule
  applies to the impossible-restart correction in slot $-1$.
  The ordinary run's near vacancy at
  $r-1$ needs no interior test for $r\ge5$. For $r=4$ the only
  tests of $I_3$ are already excluded by the restart prohibition.
  For $r\ge7$ there are two disjoint three-column windows separated by
  zero through `span-1` free bottom-vacant columns. The recurrence for
  `far` visits the distances in decreasing order. It inserts the
  corresponding merged mask sum for each distance, adding one free
  column to the accumulated terms for larger distances. This gives
  the correct $r-7$ free columns for each term.
* Outside the masked columns, `gap_step` imposes vacancies and extra edge and price
  factors at the distances in the table. Index 6 uses the two sums just described. For index 7 the additional $I_0$ test is made at
  the first marked pair on the left and by filtering the last
  marked pair on the right. Products of the prefix and suffix
  entries count compatible scans at that cut. Each accepted scan
  fixes its runs, lengths, masks, starting and stopping
  columns. None is counted twice.
* The second and third passes separate the outer distance-one bit into two
  disjoint choices at outer code 0. At all other outer codes the
  two estimates coincide, so a single free bit suffices. In the first pass the two optional terms
  use the same end tests and gap multipliers as the main term.
  All conditional terms are selected before summing over the
  relevant observations.
* These are lower sums. Array maxima use unsigned views so any
  negative entry fails the size check. The smaller transfer stores
  arc indices in NumPy’s native indexing type. Vectors have unit `scale` $=2^{36}$ (real unit $2^{-36}$).
  Each site, edge, and savings multiplier is rounded down in units of
  `RONE` $=2^{24}$ (`RBITS = 24`), as is the product forming each transition
  factor (checked in $[0,2^{24}]$). Vector entries before a transfer are
  checked nonnegative and below $2^{47}$. When `vmax * RONE < 2^64` (checked
  in unbounded Python integers), `step` multiplies using exact unsigned 64-bit
  arithmetic `(x * k) >> 24`. Otherwise it splits `x` at 24 bits, dropping any
  ceiling offset. For the forward scatter either length times maximum is below $2^{60}$
  or length plus `(vec >> 16).sum()` is checked below $2^{44}$, so total mass is below $2^{60}$ and at most four
  alternatives fit in signed 64 bits. Vector additions (`add`) assert inputs
  below $2^{52}$ and coefficient `k <= 2 * RONE`, using unsigned 64-bit
  multiplication when `max(y) * k < 2^64` and 24-bit splitting otherwise.
  In `exact_dot_vec` the length is below $2^{18}$ and both input
  maxima are below $2^{54}$. Bound the sum of the first vector by
  $S=2^{12}(n+\sum_i\lfloor x_i/2^{12}\rfloor)$. The shifted sum
  fits in 60 bits. Split the other vector into limbs of
  $k=63-\operatorname{bitlength}(S)$ bits, checked positive. Each
  limb dot product is less than $2^k S<2^{63}$. Recombine exactly
  in Python integers and use denominator $2^{72}$.
  Nonnegativity makes rounding down safe at every step.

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

To keep peak memory low during `geometry(W)` and `graph()`, transitions at
each layer are evaluated in chunks of `_CHUNK = 131072` states into a single
reusable `uint64` buffer, sorted per choice to extract the unique successor
frontiers. Retain one unsorted copy per choice for computing
`int32` target ranks. `groups` sorts each layer by
the two seam occupancy bits and then by local bits (occupied neighbours below
and to the left for a single cell, previous adjacent interior bit at the bottom
pair, and also the bit on the row below the pair at the top pair). The seam
status determines which histories can occur. Each admissible history pair gets
a separate vector of geometric ranks, plus acceptance and rejection slots. For
a given local class and choice, the destination ranks are shared by every
history pair. Each destination seam status and rank range is checked, and
`pieces` are kept in canonical `(s, r, o)` order. Extra unreachable states
cause no loss of coverage.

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
  Index 4 excludes gap two
  and divides the gap-one contribution by four, rounding up. Index 5
  requires wide. To require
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
  $p_7$ in place of $p_2$. For 4 only the gap-one restart
  is allowed among short gaps, with history 3 and factor
  $a p_1 d^2 (315/500)$, forcing the run to stop.
  For 6 the two-bit test and edge payment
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

For lengths one through nine use separate suffix vectors. Continue
the suffix for index 7 separately through length 21. For all other
indices take a common vector $Y_{10}$ dominating $T_{j,10}/p_j$
componentwise. Advance this vector by $Y_{l+1}\ge M Y_l$.
Nonnegativity and linearity make $p_jY_l$ valid upper vectors
for these indices from length ten on. Linearity holds on the
marked slice since the mark cannot vanish during a continuation.
At length 21 check both the index 7 vector and the common vector
separately. In each case the rounded next vector must be no
larger on every ordinary entry. Thus the same two upper vectors
can be reused indefinitely, retaining the corresponding factors.

In real units the arithmetic mean bound used above is
$$
 U_{lij}=\frac{(e/b)^{l-1}}{2}
       (S_i\cdot T_{j,l}+S_j\cdot T_{i,l}).
$$
This undoes the normalization for the $l-1$ continuations.
The code computes all 42 ordered ratios at each length through $m=21$,
using $i\in\{0,1,2,3,4,5,7\}$ and $j\in\{0,3,4,5,6,8\}$.
The array `records` is indexed by suffix, then length minus one,
then prefix. Interchanging the directions in the mean therefore
uses exactly the two scalar products above.
For $l\ge m$, $U_{lij}$ using the frozen vector grows by a factor
$e/b$ per step and $X(l,i,j)$ grows by $e$. Hence the ratio after
multiplication by $\beta^l$ changes by the factor $\beta/b\le1$. The last code 7 leaf correction is at length 20. No corrections
are subtracted at or beyond the stopping length, here 21.
This proves that the finite maximum covers all lengths.

## Integer arithmetic and memory architecture in the strip calculation

Every calculation in `run.py` uses exact integer and `fractions.Fraction`
arithmetic (zero floating-point literals, zero `float` calls, zero NumPy
floating-point dtypes), and the script exits with status 1 if run under `-O`
or `-OO`.

### Exact integer scaling and supersolution proposal

* The fixed-point multiplier scale is `ONE` $=2^{21}$ (`BITS = 21`). Each
  exact rational price $r\in[0,2]$ is rounded upwards to
  $k=\lceil 2^{21}r\rceil$, checked in $[0,2\cdot 2^{21}]$. For a discounted
  left prefix we round up again after multiplying by the extra factor.
  Nonnegative inputs and coefficients make upward rounding safe at every step.
  The units for $F,S$ are `FUNIT` $=2^{39}$ (real unit $2^{-39}$) and for
  $G,T$ are `GUNIT` $=2^{29}$ (real unit $2^{-29}$).
* All iterations use the same target prices. For $G$ use six
  perturbed ordinary steps, five Richardson steps with numerators
  $(717980,235100,235100,166667,81967)$, four perturbed ordinary
  steps, and a final unperturbed check. For $F$ use eight perturbed
  steps (the first supplied directly), five Richardson steps with
  numerators $(717650,235500,235500,166667,81967)$, three full
  perturbed steps and the final unperturbed check.

  A perturbed update adds $\lceil y/80000\rceil$ and 10 backward
  or 110 forward to the rounded image $y$. Forward, the initial unit
  is added after the perturbation in the first thirteen proposals
  and before it in the last three. Given this perturbed result $y'$
  a Richardson step with numerator $w$ takes
  $\max(0,x+\lfloor w(y'-x)/100000\rfloor)$ using quotient and
  remainder. None of the perturbations is used in a proof inequality.

  In the first thirteen forward proposals we retain output history
  pairs $(u,w)$ for which $u$ comes no later than $w$ in the list
  $(1,4,3,0,2)$. Only the intermediate pairs feeding those outputs
  are needed. To fill the others, reverse the rows of a frontier,
  label each class by its first reflected row with zero replaced
  by one, look up the word by equality, and take the entry with the
  histories exchanged. This is a proposal heuristic. The next three
  steps use all pairs. The independent check uses all pairs as well,
  and needs no symmetry of the proposals or of integer rounding.

  Write $T$ for the nonnegative affine transfer including its source,
  $x$ for the proposal and $y$ for the rounded image on the check pass.
  Since $T(x)\le y\le x$, also $T(y)\le T(x)\le y$. We retain
  the tighter $y$ as the supersolution, copying each checked slice
  after its last read as input. This is the same dependency order as
  the ordinary in-place iterations.

### Overflow guards and vectorized kernels

* In `fwd_pass`, `safe(x_in, forward=True)` verifies that every array has
  length $<2^{27}$, `dtype == int64`, unsigned maximum $<2^{58}$ (excluding
  negative entries), and $\sum(\text{len}(a)+\sum\lfloor a/2^{24}\rfloor)<2^{35}$
  (total mass $<2^{59}$). At each seam and interior layer, the unsigned maximum
  `mx` is checked $<2^{58}$. In `mul_add_at_chunked` (slices of `CHUNK = 32768`),
  when `mx * kv < 2^64 - ONE` (checked in unbounded Python integers), entries
  update via exact unsigned 64-bit `(x * kv + ONE - 1) >> 21`. Otherwise `x` is
  split at 21 bits, `(x >> 21) * kv + (((x & (ONE - 1)) * kv + ONE - 1) >> 21)`.
* In all backward kernels (`bwd_pass_u64`, `bwd_int_u64`, `bwd_rev_u64`,
  `compute_y28_u64`, `apply_end_seam0_u64`, `apply_more_u64`), inputs are
  checked nonnegative with `mx < 2^58` and `mx * max_k < 2^64 - ONE` in
  unbounded Python integers before executing exact unsigned 64-bit ceiling
  multiplies `(sub * kv + ONE - 1) >> 21` in L2-resident slices of
  `CHUNK64 = 8192`. With at most six alternatives per source and scaled prices
  at most $2$, every backward sum fits strictly inside signed 64 bits.
  In the backward interior chain we first check the source slices
  form a partition, with a unit transition and one transition of
  rounded weight at most $3/10$ per source. Thus an input bound $M$
  including the terminal unit propagates as $M+\lceil 3M/10\rceil$.
  The code takes the actual unsigned maximum at the start of the
  chain and again if this bound becomes too large for either check.
  The two preliminary one-run passes skip unused products above
  length eleven. All their price tables use only lengths one through
  eleven.
* Geometry group ranks are below $2^{26}$ with two extra terminal slots
  (`-2` accept, `-1` reject), so signed 32-bit destination indices suffice.

For the bottom seam one check at the start of a pass bounds all
input slices. Each is read for the last time before it is overwritten.
The top seam checks the intermediate vectors separately.
There are at most six terms of coefficient at most two per source,
so even a single output receiving all terms has mass below $2^{63}$
including rounding. For each interior chain start, sum the lengths
and the entries shifted down by 24, then multiply by $2^{24}$ to
upper bound its mass $M$. Each source has a vacancy of coefficient
one and an occupation of rounded coefficient at most $3/10$, checked
when compiling the interior layers. For input length $n'$ the next
mass is bounded by $\lceil 13M/10\rceil+2n'$. The code refreshes the
bound if needed and checks it is below $2^{63}$ before scattering.
The verified link ranges include both terminal slots. Thus the
`clip` mode of `np.take` never changes an index and avoids temporary
output buffering for error recovery.

### Order-B pipeline and certified upper-bound encodings

The large transfers run in the following order.

1. **Backward supersolution first (`dominate_bwd`)**

   This runs before $F$ or $S$
   are allocated, grouping states by the 4 seam-occupancy classes $s\in\{0,1,2,3\}$
   so each interior layer reads its `int32` link arrays only once per $s$.
   `bwd_pass_u64` interleaves the seam-0 read for $s=0,1$ with immediate flush
   and release of the $s=2,3$ outputs.
2. **Exact 32-bit ceiling-mantissa packing of $G$ (`encode_u32_mant26`)**

   Once `right_i64` ($G$) is certified, each nonnegative entry $v<2^{58}$ is
   encoded into a single `uint32` holding a 26-bit ceiling mantissa $m<2^{26}$
   and a 6-bit shift $\text{sh}\le 40$ (`(sh << 26) | m`), verified in 64K
   chunks by asserting `(m << sh) >= v` on every entry (relative upward slack
   $<2^{-25}\approx 3\cdot 10^{-8}$). The acceptance slot encodes
   `GUNIT` $=2^{29}$ exactly as `(4 << 26) | (1 << 25)`. The uncompressed
   `right_i64` arrays and full backward ping-pong pools are then freed.
3. **Single-$u$ forward supersolution (`dominate_fwd`) and packed starts (`starts`)**

   `fwd_pass` processes bottom-history slices in the exact cycle-breaking order
   $u=1\to 4\to 3\to 2\to 0$ so $F$ is updated in place without keeping a full
   second copy, and `fwd_int_chain` streams interior layers through two
   reusable 1D ping-pong buffers. In `starts()`, index $6$ runs first so
   $u\ge 3$ slices of $F$ are released immediately (`drop_ge3=True`). Each of
   the nine start vectors $S_i$ is checked to lie in $[0,2^{43})$.
   Store the low 27 bits in `uint32`. For each nonzero high part
   store its position and the remaining 16 bits in signed 64-bit
   integers, in increasing position order. This split is exact. It removes repeated mantissa
   decoding from the marked dot products. Then free the forward pools.
4. **Marked suffixes and common tail (`ending_one_u64`, `apply_more_u64`)**

   A compact single-$u$ 2D backward pool (`bwd_rev_u64`, freeing its input
   buffers before interior propagation) evaluates marked suffixes in order
   $j\in(2,0,1,3,4,5,6,7,8)$. The code runs $j=2$ before allocating the length-10
   envelope `env_u32` and frees `right_u32[0,1]` immediately after `y28` on
   $j=8$. `ending_one_u64` and `apply_more_u64` reuse idle pool memory for
   intermediate seam buffers, and `right_u32` is decoded on the fly in
   `CHUNK64` slices. At length 10, each normalized suffix $T_{j,10}/p_j$
   except index 7 is rounded up to a multiple of $2^8$,
   checked $<2^{32}$, and accumulated into `env_u32`, then shifted back by
   `<< 8` into `int64` `X_tail` for the tail iterations until $Y_{l+1}\le Y_l$
   at length 21.
5. **Exact dot products (`dots_vec_i64_2d`)**

   Read the five columns of `X2` in the same order as the start
   slices. Split each nonnegative suffix value below $2^{58}$ into
   20-bit digits. For the low part of each start, use blocks of
   at most 32,768 sites. Each signed 64-bit dot product is less
   than $2^{15+27+20}=2^{62}$. For the high part, binary searches
   give the sublist of nonzero entries in the current column.
   Gather those suffix entries and multiply each digit against
   the high parts. There are fewer than $2^{23}$ entries and
   the high parts are below $2^{16}$, so each of these sums is
   below $2^{59}$. Shift the high contributions by 27 extra bits
   and reassemble all digits in Python integers. The scale is
   `FUNIT * GUNIT` $=2^{68}$.

6. **Explicit phase-boundary cleanup**

   Freed NumPy scratch arrays are explicitly
   deleted and garbage-collected (`gc.collect()`) at phase boundaries with pure
   Python standard library + NumPy only (no external allocator calls),
   keeping peak memory well below the sandbox limit without affecting the arithmetic.

## Final scalar tests

For $\rho=p/q=71/45$, the fixed $Q=1.11012$ in the placement
formula, and $U=4.154440$, the strict tests are
$$
 U^{19q}s^{12q+13p}>2^{7q+6p},\qquad
 U^{4Dq}J^{4q}>K^p,\qquad 0<K<1.
$$
To show the margin, bisection using the same integer comparisons
puts the small-perimeter bound strictly between $4.154261616$
and $4.154261617$, and the large-perimeter bound strictly between
$4.154438578$ and $4.154438579$. Both are strictly below $U$.
The sum of their counts has limsup growth at most the larger of
the two rates.

## Separate checks

Across the two short gaps we found seven triggering patterns
of adjacent interior occupancy through the neighboring endpoint.
In all seven patterns the three required sites were unavailable
and the trigger supplied a contact at zero or one. We also
checked the restart distances against the covered seam sites and
their two horizontal neighbors in 84 cases, covering mark lengths
two through fifteen, both short distances and both possible
short offsets or none.

For the forced restart we checked all 44 pairs of run length
and outer mask by comparing the two directional payments with
the actual allowance and the stated excess. For wide gaps of
3 through 32 vacancies we enumerated 1,784 choices of the first
and last three interior bits, identifying overlaps for the
shorter gaps. The new list factor never exceeded the actual
product, whether the joining end paid a minimum or its mask price.

As a development check, direct traversal of the witness splits
gave the same 13,337 type and offset pairs as the propagated sets.
For all 13,316 pairs with $n_0\ge84$ the capped length exceeds
$h'_v-r$ and leaves at least 29 positions starting at the first
gap endpoint. Direct enumeration of words through $m=12$ agreed
with $U_m$, and $5U_m\ge(1+z_0)^{m-1}$ through 661.

I also checked 6,912 pending cases by enumerating all adjacent
bit patterns for distances two and three, lengths one through
six and the six outer codes. In each case the retained fraction
was at least the one required by direct counting of missing
edges and fully blocked columns with unspecified bits vacant.
For top-row words 11, 101, 1001 and 111, I enumerated 1,200
extension choices in total. For each word all resulting sets were
distinct, every added component touched an anchor, and each
product of block charges was at most the actual extension weight.
The split dot products were also checked against direct Python
integer sums on nine rows of 249,564 entries with nonzero high
parts and three suffix digits. None of these separate checks
supplies an input to the verifier.

## Reproduction and checks

From the directory with the three files, run the following command.
It mounts only `run.py`, read-only.

```sh
docker run --rm --network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 \
  --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges \
  -v "$PWD/run.py:/work/run.py:ro" -w /work \
  lts-biology-run:ba0c7bb96b07 timeout -k 5 600 python -I run.py
```

To test the optimization guard, insert `-O` or `-OO` after `-I`.
The explicit `__debug__` test exits before NumPy is loaded if
assertions have been disabled.

The single line on stdout matches `claim.json` byte for byte.

```json
{"interval": ["4.002531805478", "4.154440"]}
```

The program writes only the JSON claim to stdout (45 bytes including the trailing
newline). It logs integer elapsed milliseconds, peak RSS in KiB, cgroup
`memory.peak` and `memory.swap.peak`, `cpu_ms`, the two ordinary minimum
slacks, the stopping length, and each length's largest required $Q$ rounded
upwards in units of $10^{-10}$ to stderr. It compares every unrounded rational
ratio against the exact value $Q=1.11012$.


An earlier verifier for the same interval used two tail checks
at length 23. It matched the claim and certified 966 inequalities
with 176.993 seconds of process CPU, 389.754 seconds of Docker
wall time, 389.159 seconds of internal elapsed time, 891,504 KiB
peak RSS and 903,942,144 bytes cgroup peak with zero swap.
That version exceeded the 300 second wall target. Its SHA-256 was
`8d546831e1ae906c9219ca7d181cca055239aee2693db341c7114d6afe677245`.
The staged verifier uses length 21, propagates the interior
maximum bound and omits unused preliminary scalar products.
### Offline Docker verification

The command above mounted only `run.py` (SHA-256 `d8ce3e12f0b60ef0018ed2c941df5b97dca188bea6d802921633ccc9d7963ee8`).
The image used NumPy 2.2.6. Both optimized invocations exited 1
with empty stdout. The file audit found no banned imports and
no floating-point constants. All times are seconds. Wall time
includes Docker startup and teardown. CPU is process time from
the Python process clock. Elapsed time is from the verifier's
monotonic clock. Peak RSS comes from the Linux process, and the
last two columns use cgroup counters.

| Run | CPU | Wall | Elapsed | Peak RSS (KiB) | Peak (bytes) | Swap peak (bytes) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 233.117 | 341.874 | 341.242 | 903100 | 916807680 | 0 |
| 2 | 170.459 | 191.822 | 190.766 | 903164 | 916246528 | 0 |

The final run exited 0, matched `claim.json` byte for byte and met
all three resource targets. The backward and forward minimum
slacks were 10 and 110. The verifier checked 882 rational
inequalities and proved both tail bounds at length 21.

| Length | Maximizing indices | Required $Q$ rounded up |
| ---: | :---: | ---: |
| 1 | (2, 8) | 1.1096916843 |
| 2 | (4, 0) | 1.1098516931 |
| 3 | (0, 8) | 1.1097277450 |
| 4 | (2, 8) | 1.1098251889 |
| 5 | (2, 8) | 1.1078403371 |
| 6 | (7, 8) | 1.1090120421 |
| 7 | (7, 8) | 1.1078261257 |
| 8 | (7, 8) | 1.1054099884 |
| 9 | (7, 8) | 1.1023249874 |
| 10 | (7, 0) | 1.1094061663 |
| 11 | (7, 0) | 1.1052376052 |
| 12 | (7, 0) | 1.1010445222 |
| 13 | (7, 0) | 1.0968562269 |
| 14 | (7, 0) | 1.0926862734 |
| 15 | (7, 0) | 1.0885408859 |
| 16 | (2, 6) | 1.1075578426 |
| 17 | (7, 6) | 1.1032545303 |
| 18 | (7, 6) | 1.0990321849 |
| 19 | (7, 6) | 1.0948321515 |
| 20 | (7, 6) | 1.0906539829 |
| 21 | (7, 6) | 1.1095322854 |
