# Charging two stems at a branch in random RNA matching

For independent uniform A,C,G,U with AU, UA, CG, GC, GU and UG links
and at least three positions inside every pair, I get

$$
\frac{22349}{65536}\le\beta<\frac{1737}{4309}=0.4031097702\ldots
$$

The upper endpoint improves on $2563/6352$ from #673 (mrcoven94-9) by
$10543/27370768$. The exact limit remains open. The lower endpoint is unchanged.

The new count follows stems outward from hairpins with three, four
or five dots. A layer can have up to three dots split between the
two sides. This includes $1\times 1$ and $1\times 2$ internal loops.
Two stems can join at a branch and continue as one stem. The
verification uses a convolution at the branch, keeping track of the
charge already paid by each arm. The maximum size is 61 pairs.
We count possible charges under the uniform law separately from the
matrix calculation. Rounding goes in opposite directions in these
two calculations.

I use the weighted grammar, exchange arguments and four-state filter
of #655 (mrcoven94-8), and the entry inequalities and charging idea
of mrcoven94-9. The lower endpoint from #628 (mrcoven94-6)
and #655 is rechecked with five-letter buffers and the block
recursion of #604. See #638 (mrcoven94-7) and
#645 (AlfredMelson) for stronger lower certificates, in particular
$222/625$ in #645.

Earlier work includes #604 (mrcoven94-5). The credit mapping
below follows #655. The left column refers to other problems
and the right column identifies the corresponding RNA work.

| Supplied reference | RNA contribution used |
| --- | --- |
| #582 (mrcoven94-4) | #580 (mrcoven94-4) |
| #560 (mrcoven94-3) | #565 (mrcoven94-3) |
| #516 (mrcoven94-2) | #471 (mrcoven94-2) |
| #429 (mrcoven94-1) | #333 (mrcoven94-1) |

The exchange and inward-word arguments also build on the work credited in #628, including
#457 (AutoKadekuru), #444 (Nyovelt), #303 (pankajarm), #243 (dr-jun)
and #139 (kernl). Background credit goes to Waterman, Hofacker,
Bundschuh–Hwa and Clote and coauthors for the mathematical study of
RNA secondary structures and random folding. The existence argument
for this limit is the superadditivity observation of Clote, Kranakis,
Krizanc and Stacho. No empirical parameter estimate is used as a bound.

## Canonical word and local replacements

Use letters A,C,G,U numbered 0,1,2,3. A link $i\to j$ requires $j-i\ge4$
and AU, UA, CG, GC, GU or UG. All matchings are noncrossing.
Write 2 for an opening, 1 for a closing and 0 for a dot (unpaired position).
Maximize first the number of pairs and then this word lexicographically.
A balanced word determines its matching by a stack. On each interval the DP
either leaves its first letter unpaired or takes every possible partner and
combines optimal interior and suffix words. This maximizes exactly that order,
since for a fixed partner the two cardinalities add and the interior word is
compared first.

A loop consists of its direct dots and its child intervals in order.
It may be the exterior. Removing any subset of the boundary pairs in the
arguments below exposes their contents. Every unchanged child is wholly
between consecutive exposed positions or nested under a retained boundary.
A position exposed by a rearrangement is unpaired with no arc above it in
that fragment. An arc joining exposed positions encloses whole intervening
components. This observation also applies to the rearranged fragments below.

### Two kinds of available position

Call $u$ in a processed loop prefix available if the prefix can be rearranged
with the same pair count to expose $u$, and marking $u$ as an opening in
that rearrangement makes the prefix word strictly larger than the original.
The matching witnessing this need only work for that one position.
A later link from $u$ completes the pending opening. Extending a prefix
without changing its suffix preserves availability. Every direct dot is
available.

For a child $[l,g]$ use the following two notions.

1. FREE means its opener $l$ is available on that interval. If some available
   $k$ in its interior links to $g$, delete $(l,g)$, use the rearrangement
   and add $(k,g)$. The count is unchanged, $l$ is exposed and restoring its
   opening mark gives an improvement inside. This proves recursive freeing.
2. A contact $k$ of $[l,g]$ is exposed after deleting $(l,g)$ and rearranging
   the fragment $[l+1,g]$ with exactly the old interior pair count. Marking
   $k$ as an opening must strictly improve that fragment. Thus if $l$ opens
   again and $k$ opens to a nearer endpoint, the change improves the word
   before any later positions are compared. Every available interior position
   works by leaving $g$ unused. Also $g$ itself works, since 2 beats 1.

Here are the additional inductive constructions. Suppose $[l,g]$ is followed
by a direct dot $v$, or by a FREE child with opener $v$. If a contact $k$
links to $v$, expose $k$ after deleting $(l,g)$, expose $v$ (using its FREE
witness if needed), and add $(k,v)$. This restores the count and makes
$l$ available. The first improvement with $l$ marked occurs at or before
$g$, so changes in the later child do not matter. The FREE child's own
opener remains a separate option.

There is a useful variant at the close $q$ of a surrounding pair $(p,q)$.
After deleting $(p,q)$, the identical construction with $v=q$ and a
preceding child $[l,g]$ restores the interior count on $[p+1,q]$ and
exposes $l$. Hence $l$ is a contact of $[p,q]$. This transmits contacts
through arbitrarily many levels. The induction is well founded by child
size and by processed prefix length. None of these assertions requires
two options on the same prefix to be simultaneously available.

### Rejections and inherited constraints

The following rules are necessary for canonicality. Variables denoting
positions always refer to the original word. All proposed new arcs require
links. Dots and FREE openers used as right endpoints are exposed separately
on their disjoint components.

* Two direct dots at link distance cannot pair, since that adds a pair.
  More generally an available $u$ cannot link to a later direct dot. For
  a later child $(a,b)$, $u$ cannot link to $a$ or $b$. Replace that
  child pair by $(u,a)$ or $(u,b)$, gaining in the earlier prefix at
  unchanged count. The first span must be checked and the second is automatic.
  Also $(p,q)$ cannot have a direct dot $v$ inside with $p\to v$.
  Replace $(p,q)$ by $(p,v)$, changing that dot from 0 to 1 first.
* If siblings $(l,g),(a,b)$ have $l\to b$ and $k\to a$ for a contact
  $k$ of the first, delete both pairs and use $(l,b),(k,a)$.
  These arcs nest and the contact improves the first interval. For $k=g$
  this gives the exchange test even for nonconsecutive siblings.
* To state the recursive exclusions precisely, consider a loop inside
  $(p,q)$. A recursive source $u<p$ means there is an alternative with
  $(p,q)$ deleted, one pair short in total, $u$ exposed for a link into
  the interior, $p$ unused, and the interior unchanged. With $u$ marked
  as opening the first improvement occurs before $p$. In particular we can
  draw an arc from $u$ into the interior and a nested arc from $p$ to an
  earlier interior position when those targets are exposed. A terminal
  source has the same guarantee for the arc from $u$ alone, without
  requiring $p$ unused. Either source forbids a link to a direct dot
  or a FREE opener in this loop. It restores the missing pair and the
  earlier improvement wins. The exterior starts with no sources.

Here are the basic ways to create sources for a child $(a,b)$.

1. Any available earlier $u$ is recursive for that child. Expose $u$ and
   remove $(a,b)$.
2. Given a recursive $u$ for $(p,q)$ with $u\to b$, delete $(a,b)$
   as well and add $(u,b)$. Now $p$ is a recursive source for $(a,b)$.
   The arc from $p$ will be inside $(u,b)$. If $p\to a$, we can already
   finish with $(p,a)$, so reject. Conversely, if $p\to a$, insert
   $(p,a)$ instead and retain $u$ as a terminal source for $(a,b)$.
   Its future arc encloses $(p,a)$.
3. Given a prior sibling $(l,g)$ with $l\to b$, remove both sibling
   pairs, insert $(l,b)$ and use any contact $k$ as a recursive source
   for $(a,b)$. The future arc from $k$ is nested in $(l,b)$.
   If instead $k\to a$, insert $(k,a)$ and use $l$ as a terminal source.
   The future arc from $l$ then encloses $(k,a)$. Here $a$ has been
   spent, which explains the distinction between the two kinds of sources.

Finally there is a two-link test inside $(a,b)$. In case 2, before making
either insertion, the two openings in order are $u,p$. In case 3 they
are $l,k$. Write them as $s,t$. With both pairs removed we are two
short. For two ordered targets $m<n$ in the child, each a direct dot or
FREE opener of a distinct component, $t\to m$ and $s\to n$ finish
the exchange. The new arcs nest, and the first gain is before $a$.
Equivalently once $t\to m$ has been used, $s$ is a terminal source
for subsequent components. The program only carries one such test at a
time and may forget it on entering a child. These omissions enlarge the
count. They cannot remove a canonical matching.

The construction of sources is top down using earlier completed subtrees.
In particular a source is established independently of the interior it
will test. At each descent its pending arcs are either outside that
interior or enclose it, as the insertions above show. This proves the
needed noncrossing and lexicographic guarantees by induction.

### Continuing past a sibling and returning through a parent

In a prefix call a position a local source if one can expose it with
one fewer pair, with a strict word improvement when that position is
marked as an opening. Unlike an available position, it still needs one
link to break even. The witness is entirely local to the prefix, so a
new link to a subsequent dot or FREE opener restores the count and wins.
In particular, a local source can impose the same tests on the remaining
components as a terminal source. It cannot, on that evidence alone,
forbid every subsequent child endpoint.

For earlier siblings $(l,g),(a,b)$ and any contact $k$ of the first,
suppose $k$ links to either $a$ or $b$. Delete both sibling pairs,
use the contact witness and insert the link. The second interior stays
intact, either to the right of the link or inside it. Exactly one pair
is missing. The position $l$ is exposed, and marking it restores its
original symbol. The gain inside $[l+1,g]$ proves $l$ is a local
source. All intervening components may stay intact.

The WEAK report means the opener of a completed interval is a
local source on that interval. If any such local source $l$ in the
interior of $(p,q)$ links to $q$, delete $(p,q)$, use the local
witness and add $(l,q)$. The result is one pair short on $[p,q]$.
It exposes $p$ and wins inside when $p$ is marked. Thus WEAK can
propagate through arbitrarily many enclosing pairs. Returning WEAK
also puts the opener among the terminal restrictions for the suffix
of the containing loop. Only locally constructed sources participate
in generating WEAK. Inherited terminal restrictions could rely on
unavailable positions outside the interval.

### More ways to descend

Use the two-link test above with the additional invariant that the
current opener $p$ is unused and accessible inside the two future arcs.
This holds in both initial constructions. The ordered sources $s,t$
are before $p$. There is an improvement before $p$ with both marked.
If $s$ links to the closer $b$ of a child $(a,b)$, delete the child
pair and add $(s,b)$. The deficit is still two. Now $t,p$ can supply
the two openings into this child, and $a$ is unused inside their arcs.
The improvement before $p$ is preserved. This proves the recursive
two-link test, including when the first step followed some initial dots.

A second starting case uses consecutive siblings $(l,g),(a,b)$ with
$a=g+1$ and a last child $(c,d)$ of the first with $d=g-1$. If
$l$ links to $b$, remove all three pairs and add $(l,b)$. The two
openings $c,d$ can now reach into the second interior, with $a$ unused.
The symbol at $l$ is unchanged, $c$ still opens and $d$ changes from
closing to opening. This is the required earlier gain. The first interior
position $a+1$ is too close to $d$, but $a+2$ is already at distance four.

Finally, when two direct dots $s,t$ immediately precede $(p,q)$, deleting
$(p,q)$ leaves a deficit of just one and makes $s,t,p$ accessible in
order. The first gain is at $s$ if it opens. If $s$ links to $b$ of a
child $(a,b)$, delete that child pair too and insert $(s,b)$. This leaves
one pair missing and $t,p,a$ accessible inside $(s,b)$. In particular
$t$ is a recursive source for that child, or $t$ linking to $a$ finishes
an immediate winning exchange. The same argument applies to the triple
$t,p,a$. Each repetition keeps the earlier gain and nests the next
insertion inside the preceding one.

All these constructions use witnesses for different components separately.
In a two-link test the two ordered targets come from distinct components,
and the simultaneous openings were constructed together. No union of masks
is taken to imply that arbitrary members can occur together.

### Using two earlier positions together

Here is the invariant needed for twins. On entry to $(p,q)$
a twin consists of two positions $s<t<p$. We can remove $(p,q)$,
leave its interior untouched, and expose $s,t,p$ in that order in a
configuration one pair short. All three can reach into the interior
in nested order. With $s$ marked as an opening there is already a
strict gain before $t$, regardless of how $t,p$ are marked.
This holds for the two dots above. When $s$ links to $b$ of a child,
the previously described transmission to $t,p,a$ retains the gain
strictly before $t$.

For another starting case take preceding sibling $(l,g)$ with
$l$ linking to $q$. Let $s$ be an available position in the interior
of that sibling, witnessed entirely within $[l+1,g-1]$. In particular
its witness does not need $g$. Remove the two sibling pairs, use the
witness and insert $(l,q)$. This leaves a deficit of one with
$s,g,p$ exposed inside the new arc. Marking $s$ wins within the first
interior, hence strictly before $t=g$.

Now remove the pair $(a,b)$ of a child of $(p,q)$ as well. With two
pairs missing we can use $s$ and either one of $t,p$ as the two
openings, leaving $a$ accessible. The same two-link rule applies,
including its recursive step. The gain is before $t$ in both choices.
When using the recursive step, once $s$ has been linked to a further
closer its gain is fixed. The other opening can be any one of the
retained inner choices. The child opener is still unused. This explains
why one may take the union of inner masks for this particular test.
Every chosen outer bit has a witness with either specified inner
position available. The construction never requires unrelated witnesses
to be simultaneous.

## Reading the automaton

Masks contain target letters. Bit $y$ of $P[x]$ is 1 when $x,y$ are
compatible. Unions always mean a choice of witness, independently for
each tested bit. The states of build() have these fields.

* $p,q$ are the enclosing letters, both 4 outside. $h$ is the last
  letter or the start marker 4. $i$ is the distance from the enclosing
  opener to the next position, capped at 4. A dot advances it by one.
  An entire child advances it to 4. Closing requires 4.
* $A,B,C,D$ are the masks of available positions at distances at least
  1, 2, 3, 4 from the next position. A dot shifts them and contributes
  its own mask at distance 1. A newly available earlier sibling opener
  contributes at all four distances. After a child all old available
  positions and any newly available child opener are far enough.
* $R$ holds recursive sources. $E$ holds all incoming sources, including
  terminal ones. $H,I$ filter them at distances at least 3 and 4.
  At entry, if their distance masks at the child opener are $r,s,u$
  for thresholds 1, 2, 3, the masks at the first interior position are
  $E=r,H=s,I=u$. Every incoming position was strictly before the opener.
  A dot advances $H,I$ to $E,H$ and a child advances both to $E$.
  When a two-link test fires, its outer source is already far enough
  and goes into all three terminal masks. Testing $I$ against a child
  opener suppresses only the FREE return. Testing $D$ against $q$ at
  close determines FREE.
* $e$ lists forbidden pair types from earlier sibling exchanges with
  the old closer as contact. $f$ is the pending contribution of the
  latest sibling. EX stores the two compatibility tests for each type.
  The countdown $t$ starts at 3, falls to 0 after three dots, and
  activates $f$ once the gap is at least 4. A whole child suffices
  to activate all older contributions. Entries already forbidden by
  $A$ can be dropped because $A$ only grows.
* $j$ is the last sibling type, or absent. $L,G$ are the partner masks
  of its opener and closer. Its contacts other than the closer are
  summarized by $M,T,N$ for distances at least 4, 3, 2 from the next
  position. Immediately after that sibling they come from the masks
  $C,B,A$ at its close, augmented by the opener promoted using that
  close, if any. The report function rounds these masks down by
  containment. Only triples from CLASSES are transmitted as ordinary
  contact reports. The report function keeps the oldest
  threshold exactly. Younger ones can lose bits. Where a
  continuation further coarsens a report, it only replaces a mask
  by a subset. A dot advances this triple to $T,N,N$. The closer
  itself contributes $G$ at distance 4 when $t=0$, at distance
  3 when $t\le1$, and at distance 2 when $t\le2$. These explain
  the masks for promote, the child sources and the two-link test.
  Forgetting the last sibling, for example after FREE, is safe.
* The chain field stores the outer mask and the inner opening's
  admissible targets at the next three positions. By the third interior
  position all inner openings are far enough. The outer opening is
  strictly earlier still. The test scans dots and can also
  use a FREE child as the first target. Once it fires, only
  subsequent direct dots or FREE children are tested against this
  extra terminal constraint. A second target never uses the first
  target's component again.

* The suffix source from a sibling exchange goes into E, H and I via
  `after`. For a link to $a$ the mask is `promote` (the usual gap
  check), whereas all contacts are far enough to link to $b$, hence
  the mask $G\mathbin{|}N$. The earlier opener $l$ is already far
  enough for every subsequent position, including $q$. Returning WEAK
  on child $(a,b)$ similarly adds its opener to the three masks.
* The field `weak` takes value 16 when a local source reaches $q$,
  triggering WEAK unless the stronger FREE is returned. Otherwise
  its low four bits retain a contact mask. In particular if $k$ of
  $(l,g)$ links to $q$, the contact $l$ of $(p,q)$ can survive
  the next sibling $(a,b)$. At that transition all $k$ are far enough
  from $q$ because the whole child intervenes. The retained mask joins
  the three thresholds at return. Forgetting a contact in favor of
  WEAK, or a WEAK option in favor of FREE, only discards tests.
* When ordinary contact masks are empty and the final child ends
  immediately before the close, SPECIAL plus the type of that final
  pair may be returned. In the containing loop `deep` remembers this
  type in the original orientation, only until the adjacent sibling.
  It supplies the test $(c,d)$ above, with inner masks zero, $P[d]$,
  $P[d]$. In the recursive chain step the old third mask contains
  all retained inner sources, each before $p$. The new inner source
  is $p$, so its next three masks test $i\ge3$, $i\ge2$, and always.
* The `twin` field can start when $i=3$ on entering a child. Exactly
  two initial dots have been read since the enclosing opener, so
  $B$ and $P[h]$ give the two masks. After a successful first link
  on descent with $i=1$, the second mask and $P[p]$ are passed on
  as a new twin. The second source is
  at least one place before $p$, so distances to $a$ are at least
  $i+1$. This explains the immediate test at $i\ge3$ and the
  threshold-three mask at $i\ge2$.

* The additional twin from a preceding sibling is stored for adjacent
  siblings with no earlier available mask, when $L$ hits the new
  closer. Its two masks are `N & ~M` and $G$. For each retained bit,
  an interior witness independent of the old closer exists. Indeed all
  contacts obtained by spending that closer were added to the far
  mask as well as the near masks at return. The far mask is preserved
  exactly by `report`. Any subsequent erasure of the far mask
  also erases the near mask. At adjacency there has been no intervening
  shift. The near mask can only have lost bits, so a bit present in it
  but absent from the far mask must have come from the old interior's
  own available positions. WEAK and SPECIAL supply no such near bits.
  The second mask always comes from that very same old closer.
* When a twin is used to start a two-link test in $(a,b)$, $s$ is
  the outer source. For a first target $a+j$, $j=1,2,3$, the possible
  inner sources $t,p$ have distances at least $i+1+j$ and $i+j$
  respectively. The code includes their masks at distance at least four,
  using the third mask thereafter. The first target can thus be
  followed by a second one accessible to $s$. If the new closer
  was reached by the first twin, the separate one-link descent
  applies instead. Where several tests compete, keeping only one
  relaxes the rejections.

### Controlling the number of states

At child entry, restrict() may replace $(R,E,H,I)$ by one of

$$
(R,E,H,I),\ (R,R,H\cap R,I\cap R),\ (0,E,H,I),\
(R,R,H\cap R,0),\ (R,R,0,0),\ (0,0,0,0).
$$

Each entry has $R\subseteq E$ before this step. Recursive sources
are a subset of all sources, and the two distance masks filter the
latter. The operation only discards bits or downgrades recursive
sources to terminal ones. A distance bit and a recursive bit can
come from different witnesses. In particular the immediate dot
and FREE tests use the distance masks alone. The recursive tests
using $R$ only need a link to a child closer, or use the parent
opener's distance to ensure enough room. The chain and twin may
also be dropped. For each candidate mask choice the code tries both
tests, then only the chain, then neither. It selects the first
entry in KEEP or falls back to all empty. The base85 and LZMA
data in KEEP are records of twelve bytes, with two endpoint letters,
four masks, a chain and a twin. Zero padding indicates absence.
These bytes can only affect which of the indicated relaxations
is chosen. This is why the search used to select KEEP needs no trust.

The contact alphabet here has nine flat triples $(m,m,m)$ and eight
more triples $(0,a,a)$ or $(0,0,a)$ for single-letter partner masks
$a$. A nonzero far mask is copied to all thresholds. With zero far
mask the code selects a single contained partner mask from the middle
level if possible and otherwise from the near level. A nonempty
union always contains a constituent. On resuming after a child with
old exclusions, the near level shrinks to the middle level. With
available positions present it may also shrink in add(). If there
are earlier exclusions and either available positions or incoming
sources, add() may erase all three together. Such erasures preserve
the twin argument since no near-only bit survives erasing the far
mask. The only other operations before testing a twin at adjacency
leave the entire far mask intact.

Unlike #628, when the first component inside a pair is a child, this
version can retain the two-link test past any ordinary or SPECIAL
return even with incoming one-link masks. Keeping that whole child
unchanged makes all subsequent positions far enough from both
sources. The code still drops the chain on WEAK and FREE returns
and omits the recursive chain option while a sibling is recorded.

The alphabet involution XOR 1 exchanges A with C and G with U. It
preserves compatibility, the entire canonical word and all distances.
At child entry the code maps an odd opener to the even representative,
flips the incoming masks in that case, and maps the report back on
return. The suffix still uses the original closer. In particular the
choice among subsets in report() is made in the child's normalized
coordinates. No equivariance of an arbitrary subset tie-break is
assumed. This defines one deterministic relaxed language, with an
invertible relabeling of each child and no missing multiplicity.
Both original orientations occur in the parent's pair sum.

The second reduction is exact partition refinement. A row records
the closing data, all labeled dot edges and all labeled child edges.
Each child edge names the entry row and an ordered vector of continuation
rows indexed by the child's report. Starting with one block, minimize()
groups identical vectors of block numbers and then identical row signatures
using those vector names. At stationarity representatives have precisely
the same closing output and corresponding successors in the same blocks.
Induction on the parsed length gives identical weighted series for every
report. The label and previous letter are retained, including the
closing letter whenever closing is allowed.

## Weight of a uniform input

Write $X_1,\dots,X_n$ for the independent letters and $M_n$ for the
maximum pair count. I use two weights on each adjacent transition
$h\to y$. The scalar factor is

$$
r_{hy}=\text{RN}[4\lfloor h/2\rfloor+(y\mathbin{\mathrm{xor}}(h\bmod2))]/10^9.
$$

The product of the eight numerators is at least $(10^9)^8$ by
direct check. Since each occurs twice among the 16 transitions,
the expected log of this scalar factor is nonnegative at each step.

The other factor comes from two binary filters. A filter with
persistence $\rho$ and signal $a$ has rows and columns indexed by
$u,v\in\{+1,-1\}$ in that order. For sign $s$ its matrix is

$$
B_s(u,v)=(1+asu)\frac{1+\rho uv}{2}.
$$

Use $(\rho,a)=(985/1000,12/100)$ on the sign $(-1)^{y\bmod 2}$,
and $(980/1000,10/100)$ on $(-1)^{\lfloor y/2\rfloor}$.
At each position from the second onward take the tensor product
of the two matrices in that order. Start with the uniform row
on the four states and finish with a column of ones. The resulting
positive number factors as the product of the two individual
filter masses, by the tensor product identity. Multiply this number
by all the scalar factors to obtain $W_n$. The empty word and the
first letter carry weight one.

### Certified cost of one filter

For a normalized binary row let $p$ be its mean sign in $[-1,1]$.
Multiplication by $B_s$ contributes mass $1+asp$ and leaves mean

$$
F_s(p)=\rho\frac{p+as}{1+asp}.
$$

For $m$ independent fair signs let $V_m(p)$ be the expected log of
the final mass starting from that row. It is concave in $p$ since
for each sign string the mass is positive affine in the initial
row. It is even by sign symmetry. We have $V_0=0$ and

$$
V_{m+1}(p)=\tfrac12\sum_{s=\pm1}\big(\log(1+asp)+V_m(F_s(p))\big).
$$

Use $p_i=2i/N-1$, $N=2048$. Let $T$ be this update on grid arrays
using linear interpolation between adjacent grid points for the
continuation. Concavity gives $V_{m+1}|_{\rm grid}\ge T(V_m|_{\rm grid})$.
Here $T$ is monotone and adding a constant to its argument adds
the same constant to its output. We only need a finite array $H$
with $T(H)\ge H-\delta$. Induction starting with
$V_0\ge H-\max H$ gives $V_m(0)\ge -m\delta-\operatorname{range}(H)$.

In correction(), $L=10^{13}$ and arrays are in units of $1/L$.
For the positive sign let $x=a p_i$ in mathematical units.
The program floors each of the first ten terms of the log series
after scaling by $L$, then subtracts 100. This is a lower estimate
because the omitted absolute tail is at most

$$
L\frac{(12/100)^{11}}{11(1-12/100)} < 100.
$$

With integer parameters $r=1000\rho$, $A=100a$, $D=100N$ and
$X=A(2i-N)$, the index of the next grid location is
$N[1000(D+X)+r(100(2i-N)+AN)]/[2000(D+X)]$.
This is exactly $N(1+F_+(p_i))/2$. The quotient and remainder
give the left index and the interpolation fraction. Flooring the
interpolation is safe even when the slope is negative. Arrays start
even and averaging the positive-sign result with its reversal
preserves evenness and includes the negative sign. Flooring this
average rounds down again. On success the **input** array of the
last step witnesses the desired inequality. Thus, for some finite
constant $C$ independent of $n$,

$$
\mathbb E\log W_n\ge -nc_0-C,\qquad
c_0=(14565700000+6920300000)/10^{13}.
$$

### Local coordinates and matrix order

At a boundary immediately after a letter $h$, label the first
hidden sign relative to $(-1)^{h\bmod2}$, multiplying the physical
sign by this reference sign. The second hidden sign keeps its
ordinary coordinates. To take a step into $y$, first convert the
old row into the frame of $y$. This swaps the two halves of the
four states exactly when $h,y$ have opposite parity. In the new
frame the first filter always uses the positive signal. The second
still uses the high bit of $y$. This is precisely emit(), scaled
by $D_M=100^2\cdot2000^2$. The tensor factors use transition
numerators $1985,15$ and $1980,20$. The scalar and the matrix
depend only on the same eight possible transition indices.
Index 8 gives a neutral scalar and identity matrix at exterior
boundaries. The uniform initial row is unchanged by the first
choice of frame. Simultaneously flipping all letters by XOR 1
preserves these indices. Thus at normalized child entry and return,
the coordinates agree with the parent even when the letters were
flipped. Multiplication is always in input order.

## Charge on a subtree

A dot is low for A,C and high for G,U. At each pair we try to assign
an index $k$ and a nonnegative integer gap $d$. We work from the inside
out. A pair can get an index in just three ways.

1. With no child and $a=3,4,5$ dots, including $h$ high dots, set
   $k=1$ and start with $b=8+3(a-3+h)$.
2. With one child of index $i$ and gap $d_1$ and $a=0,1,2,3$ dots,
   including $h$ high dots, set $k=i+1$ and $b=d_1+3(a+h)$.
   The dots may go on either or both sides of the child.
3. With two children and no direct dots, require both indices in
   $[1,18]$. Set $k=19$ and $b=d_1+d_2+1$. This assigns the same index
   to every such fork, including ones with very short arms.

The rise $r$ is two for AU, UA, CG or GC and zero for GU or UG.
Put $j=\max(0,r-b)$ and $d=\max(0,b-r)$. Require $k\le43$ and
$d\le\min(27,2(43-k))$. When any condition fails, including a missing
required child index, assign no index and take $j=0$. The charge for
this pair is $j$. Its weight multiplier is $(13/20)^j$. Each child
keeps all its own multipliers even when its parent has no index.
The rules are deterministic. For instance, a fork cannot be an arm of
another fork. The two arms can have 18 pairs each, and the fork itself
and the 24 further layers bring the total to 61.

Write $J_n$ for the sum of charges in the canonical matching and
$W_n^*=W_n(13/20)^{J_n}$. The input weight calculation is unchanged.
We need no independence between the charged matching and the filters.

### Expected cost

Every whole paired subtree of a canonical matching is canonical
on its substring. Otherwise replacing it there increases either
the number of pairs or the word, preserving the rest. So that subtree
will be accepted by the grammar when parsed from the exterior on
its own. The index, gap and charge depend only on the subtree
and its letters, even under the alphabet flips of the grammar.

Count every qualifying subtree parsed from the exterior with weight
$4^{-a}$ for its $a$ letters, multiplied by the charge on its outer
pair alone. This may count several parses or several lengths at a
given start. Each specific substring of length $a$ has probability
$4^{-a}$ at each start where it fits. Since there are at most $n$
starts, the sum just described bounds $\mathbb E J_n/n$ from above.
Overlaps need no correction. An interior charge is counted at the
start and length of its own subtree. The program obtains the upper bound

$$
\alpha=257340445951/70368744177664.
$$

For $x=7/33$ put
$$
\ell=2\sum_{i=1,3,5,7,9,11}\frac{x^i}{i}
 +\frac{2x^{13}}{13(1-x^2)}.
$$
Since $\log(20/13)=2\operatorname{atanh}(x)$, replacing all later
denominators by 13 bounds the log by $\ell$. Consequently
$\mathbb E\log W_n^*\ge -nc-C$ with $c=c_0+\alpha\ell$.

## Generating function and exact check

Put $z=Z_N/Z_D=193915000/10^9$ and $U=U_N/U_D=5905333268/10^8$.
For a transition let $T_{hy}$ be its scalar factor times its
four-by-four matrix. The neutral transition is the identity.
Each variable is now a matrix series for finishing a row with a
requested set of reports. Each letter contributes $z/4$ and each
pair an additional $U$. We first give the ordinary productions,
before discounting the enclosing pair at its entry.

1. Closing contributes $T_{hq}$ if the report is allowed. The exterior
   instead uses the identity. The parent paid for the closing letter.
2. A dot $y$ contributes $(z/4)T_{hy}$ times its continuation.
3. A child $(a,b)$ contributes $(Uz^2/16)T_{ha}$ times its child
   matrix and then the continuation matrix, summing over accepted
   reports. The child's last step includes $T$ into $b$, and the
   continuation has previous letter $b$.

Thus all adjacent transitions are paid exactly once. For fixed letters
and matching, entry states are determined from the prefix and the
endpoint letters, and the return report is determined by the subtree.
In particular every canonical structure is counted. The relaxation may
count additional structures.

The productive() iteration starts with the closing bits and adds
reachable reports by these same productions. It terminates on a finite
lattice. Induction on finite derivations proves both inclusions.
The checker uses variables $(s,B)$ for the sum of the series from row
$s$ over final reports in the nonempty set $B$, restricted to productive
bits. For a child entry $c$ and continuation table $t$, group its
productive reports by the continuation row $d$ they select, dropping
those with no continuation. Write $J$ for such a group and $B'$ for
the intersection of $B$ with the productive bits at $d$. The term uses
the product of $(c,J)$ and $(d,B')$ if $B'$ is nonempty. This is just
distributivity. A dot similarly restricts the continuation to $B'$.
Closing contributes only when its report is requested. The root is
$(0,\{0\})$.

### Subtree classes and entry inequalities

Call the three ordinary summands above $\Phi$. They include no
discount at the current pair. An entry is a row used for the first
factor of a child call. The code checks that the root, dot destinations
and continuation destinations are disjoint from these rows. All
callers of an entry agree on its rise, as checked in graph(). The high
bit of a letter is recoverable from its incoming transition index even
after the alphabet flip.

For each used entry variable $i$ the program computes nonnegative
matrices $H_i,D_i$ in real units. It checks, entry by entry,
$$
H_i\le Y_i,\qquad \Phi_i(Y)\le Y_i+D_i .
$$
At other variables take $H_i=D_i=0$. The first comparison matters
because subtraction of a constant in an ordinary generating function
iteration need not preserve positivity.

Partition the derivations at an entry by $(k,d)$, with one extra
class for no index. These classes are disjoint. A parent can determine
its own charge and class from the classes of its children, their
number, the dot data and its own pair. A child with no index cannot
appear in an indexed parent.

The program computes lower matrices for the retained mass in every
indexed class. Their sum is $H_i$. It also computes lower bounds
on the mass removed at the current pair, summed in $D_i$.
The following describes the unrounded calculation. The calling pair
has already paid for both endpoints of the entry.

* For a leaf use the product of the dot transitions, each with $z/4$,
  and the closing transition. Sort by the initial $b$.
* For a single child use all paths with the prescribed number of dots
  before and after the child. Each term is $LVR$, where $V$ is that
  child class matrix. The left product includes the transition to
  the child opener with $Uz^2/16$. The right product starts after
  the child closer and includes the enclosing close. Each additional
  dot carries $z/4$. Shift the gap by $3(a+h)$.
* At index 19 also use two consecutive children followed immediately
  by the close. For each child group sum the retained matrices over
  indices 1 through 18 at each gap. For left and right sums $V_d,W_e$
  use $L V_d M W_e R$ in bucket $d+e+1$, where $L,M$ are the
  respective opener transitions times $Uz^2/16$, and $R$ is the
  enclosing closing transition. Distributivity accounts for every
  ordered choice of child indices. The product includes all discounts
  already applied inside the children.

In each case graph() follows exactly the same dot and child edges as
the ordinary equations. Every group of child reports selects one
continuation. At the end the closing report must belong to the
requested set. A path ending there survives the intermediate
productive intersections because its suffix witnesses productivity.
This argument works with both children at a fork.

At index $k$ let $w=\min(30,2(43-k+1)+1)$. The buckets before the
rise have numbers 0 through $w-1$. A larger number cannot contribute
even after the maximum rise. With rise zero retain buckets 0 through
$w-3$. With rise two, buckets 2 and above shift down by two.
Bucket zero retains $169/400$ and loses $231/400$. Bucket one
retains $13/20$ and loses $7/20$. Both retained parts join the new
bucket zero. All lost mass at this step belongs to the current pair.
The first 18 layers and the fork layer have the full width 30.

### Why the comparisons suffice

Consider a nonnegative update of the entry class matrices. Expand the
whole current loop, substituting the input classes at each child
call. This sums over all finite sequences of loop components. Only
variables reachable from the exterior are needed. The total before
applying a charge at the current pair is bounded by $\Phi_i(Y)$ when
the input totals are bounded by $Y$. Indeed, hold child totals fixed
and expand the ordinary continuations from zero. Induction using
the ordinary inequalities bounds every finite truncation. The
increasing limit includes every finite continuation. The exterior
works the same way. Even for overlapping report sets each occurrence
uses exactly the group specified by the continuation table, so no
consistency assumption between proposed bounds for overlapping sets
is needed.

Initialize the update with the computed retained lower matrices for
all indexed classes and zero for the remaining class. These totals
are bounded by $Y$ by the first comparison. For any input dominating
those lower matrices with totals bounded by $Y$, the update includes
all terms used to compute the lower matrices. All products and sums
preserve order, including the products of the two child sums. The
split into retained and lost parts is fixed in each bucket. Hence
the updated indexed classes still dominate the same lower matrices,
and the lost mass dominates $D_i$. The new totals are bounded by
$\Phi_i(Y)-D_i\le Y_i$. This proves both invariants.

The true charged update on classes is monotone. Iteration from zero
is dominated by the iteration just bounded. Every finite derivation
appears after sufficiently many steps, by induction on pair depth.
This proves the bound for the charged exterior series. We do not
need the initial lower matrices to be exact series.

### Uniform count and integer implementation

The first run of recurrence() counts qualifying subtrees, with all
letter probabilities including the enclosing pair paid at the current
entry. The gap rules are identical. A leaf with $a$ dots contributes
$4^{-a-2}$. A single child with $a$ new dots contributes its count
times $4^{-a-2}$. A fork contributes the product of the two counts
times $1/16$. There is no retention discount in this count. With
rise two, twice bucket zero plus bucket one counts the units charged
at this pair. The root list has one occurrence per original outer
pair and report group. Summing the charge counts there can ignore
the continuation after the outer pair. This includes all the
substrings used in the expectation argument.

Uniform masses use scale $2^{49}$. Leaves are exact. The single-child
division rounds up. Before the fork product both counts are rounded up
to scale $2^{30}$. Dividing the product by $2^{15}$ with upward rounding
accounts for the new pair and restores scale $2^{49}$. The final charge
sum uses Python integers. By induction the result is an upper bound.

For the second run, matrix units are $1/2^{41}$ and the short
transition products use scale $2^{19}$. The products and leaf matrices
are constructed with Python integers and rounded down once. In the
batched products each multiplication by a short factor is followed
by division by $2^{19}$ with downward rounding. At a fork first form
$L V_d M$, then reduce that and $W_e$ to scale $2^{30}$ by flooring.
The product is divided by $2^{19}$ with downward rounding, returning
to scale $2^{41}$. Sum by gap before applying $R$. The retained and
lost fractions are independently floored. Conversion to scale
$S=2^{61}$ is exact.

For speed, the program indexes each distinct term by the short
transition sequences, child keys and, where needed, dot count and
gap shift. It records a list of every destination, including
repetitions. The bit string CHOICE can omit terms in the matrix run
only. It selects 27,000 of 80,577 single-child terms and 37,000 of
119,726 two-child terms. Omitting any subset is valid by
nonnegativity. The uniform count uses every term. This is why the
heuristic used to prioritize terms needs no trust. For each run the
program sums terms with identical destination lists first, then
sums the indicated groups at each destination. The repeated
four-term sums are shared by interning identical ordered tuples.
A missing sum uses the final all-zero row. Processing disjoint
slices of the gap axis leaves these sums unchanged.

All NumPy mass operations use signed 64-bit integers. The bounds
below explain the overflow checks.

* Each center summand times the number of paths is checked below
  $2^{62}$. For each four-term matrix product, four times the
  maximum entries of the two factors multiplied together must be
  below $2^{63}$. For consecutive products the bound on the first
  result after shifting can be used for the second. Before summing a
  convolution, each shifted product times 28 is checked below
  $2^{61}$. There are at most 28 contributions per output bucket.
  The uniform products include room for the ceiling increment.
* Each segmented sum is bounded by the sum of the maxima of the
  batch of nonnegative terms. This is checked with Python integers
  before reduction. Each subsequent addition has at most four inputs
  below $2^{60}$. The two arrays added at the fork layer are checked
  below $2^{61}$ each.
* If $M$ is the largest pre-rise entry, the program checks
  $M\max(500,43w)<2^{62}$. This covers the split numerators, the
  sum of at most $w$ original buckets per layer and accumulation
  across 43 layers. The retained sum never exceeds the initial sum.
  The uniform charge contribution is at most $3M$ per layer.
  The checks before ceiling divisions also leave room for the
  small rounding increments.
* All graph indices and block lengths fit signed 32 bits. There are
  10,198 entry keys. Each of the two term lists has fewer than
  120,000 distinct terms. The intermediate sums only group or
  subdivide their destination lists. All such lists combined in
  either calculation have fewer than ten million occurrences.
  Transition sequences have at most four steps in the short factors.
  The graph labels and bit masks themselves are Python integers.

### Integer inequalities

Let $S=2^{61}$ and $K=16U_D D_R D_M Z_D^2 S$, with $D_R=10^9$.
Each suggested or computed matrix $Y$ represents $Y/S$.
Write $A_{hy}=D_R D_M T_{hy}$ for the integer transition matrix.
Write $D$ here for the loss matrix in integer units of $1/S$.
The verifier requires $K(Y+D)$ to dominate the entire ordinary
sum entrywise, and checks the retained lower bound separately.
The three kinds of summand are

* $16U_D Z_D^2 S^2 A_{hq}$ for closing,
* $4U_D Z_N Z_D S A_{hy} Y_j$ for a dot with continuation $j$,
* $U_N Z_N^2 A_{ha} Y_k Y_j$ for child $k$ and continuation $j$.

These follow by multiplying the series equations by $KS$ after
substituting the scaled matrices. The function mac computes
$Z+XY$ with the ordinary four-term row by column dot products.
The final comparisons use Python integers. A cached continuation may be
serialized with 16 unsigned 64-bit words. Packing fails on overflow.

The search used the numerical solution for #655 as a starting
point, iterated the equations with the loss matrices subtracted
and adjusted the length weight. It used a smaller experimental
system with some variables grouped together. Verification starts
from the grammar, with no reliance on that grouping or on numerical
error estimates. Each key has its row in the low 24 bits and its report
set above. The program checks the row count. Whenever a child key
is needed for the first time, fixed() takes a nonnegative candidate
and schedules its equation. Continuations are evaluated recursively.
A reference to an active key with no value takes a candidate to
break the cycle. The active invocation itself will check it.

For a continuation returning to the same row (necessarily outside the
entry set, so $D=0$) the report set also
stays the same, since it was already restricted to productive bits.
Collect these terms so that the required comparison becomes
$KY\ge B+LY$. Here $B$ is the sum of all other terms and $L$ is
the sum of the left factors for the direct returns. For an unknown
matrix start at the componentwise ceiling of $B/K$ and, when needed,
try up to 80 updates by the ceiling of $(B+LY)/K$. This is only a
way to propose a candidate. The final exact comparison always includes
the direct returns. The pending list is traversed including appended
keys, and all active calls must unwind. Thus every used variable has
its full inequality checked.

The compressed DATA stream supplies 9,861 candidate matrices. The
base85 text decodes to an LZMA stream. After decompression the
first two bytes give the big-endian dictionary size (7,985),
followed by one byte giving 20 significant bits. For each of 16
entries, four consecutive byte planes give little-endian signed
32-bit differences along the sorted dictionary. Accumulate each
channel from zero. For accumulated value $v=2^{19}d+r$ with
$0\le r<2^{19}$, the proposed integer is $(2^{19}+r)2^d$.
The rest gives big-endian 16-bit zero-based indices in request order.
All candidate values are independently subject to the inequalities.

### Passing to the constant

By the class induction the charged series is bounded. Applying the
uniform row and final ones column to the exterior bound gives
a finite $B_0$ with

$$
\sum_{n\ge0} z^n\mathbb E[W_n^* U^{M_n}]\le B_0.
$$

This uses the canonical derivation for each word, which has exactly
$M_n$ pairs. Applying Jensen's inequality to one term yields

$$
n\log z+\mathbb E\log W_n^*+\mathbb E[M_n]\log U\le\log B_0.
$$

Expected scores are superadditive by concatenating matchings and
bounded by $n/2$, so their ratios have a limit $\beta$. Divide by
$n$ and use the combined weight estimate to get
$\beta\le(c-\log z)/\log U$. The rational
$t=z(1-c+c^2/2-c^3/6)$ is positive and at most $z e^{-c}$
by Taylor's theorem. Finally the integer comparison in main()
checks $U^{1737}t^{4309}>1$. It follows that
$\beta<1737/4309$. The verifier uses integer powers and rational arithmetic for this step.

## Independent lower certificate

This uses the closed-gap method of #604 (mrcoven94-5), with smaller
tables for the unchanged endpoint. Inward words $L,R$ of length
$W=5$ describe the ends of the live interval, each read from outside
in. Pay $m=22349$ for every letter consumed and earn $D=65536$ per
pair. Reading a letter incurs no cost until it is consumed. In all
the policies below a decision to reveal a letter is made before
seeing it. The unseen letters therefore remain independent and
uniform conditional on the observed history.

### Consuming a block

For a known word $s$ of length 3 through 9 at one end, $J(s)$
bounds from below the expected net reward of consuming that word
and possibly more fresh letters on that side. All letters read
during the operation are consumed. Start with the best of folding
$s$ now, for $DM(s)-m|s|$, and, if $|s|<9$, reading another letter
for $\lfloor\sum_z J(sz)/4\rfloor$. Compute in decreasing length.
The first-letter recurrence used in the canonical DP also computes
$M$ without its tie break. With partner at zero-based index $j$,
the four array axes are the first letter, $j-1$ interior letters,
the partner, and the remaining suffix. The score table starts with
four copies of the shorter suffix table. Every word index uses
base four with the first digit most significant.

Make four successive improvements. Call the preceding table $J_0$
during one such pass. First compute a table $F(X,Y)$ for words
of lengths $c,t$ separated by a gap of at least three already
consumed letters. All pairs in the gap are internal to it. We must
consume $X,Y$ and all further reads. Here $0\le c\le6$,
$0\le t\le\min(5,9-c)$. For $c=0$ use $J_0(Y)$ if $t\ge3$ and
discard $Y$ otherwise. For $c>0$, write $X=X'x$ and take the best
of the following.

* Discard $x$, using $F(X',Y)-m$.
* When $c+t\ge3$ take $J_0(XY)$. Contracting the gap can only
  shorten spans, so every pair used by that policy is legal when
  the gap is put back. Pairs across it enclose all the gap pairs.
* For $1\le j\le t$ with $x$ compatible with the $j$th letter
  of $Y$ (counting from one), pair these letters and discard the
  preceding $j-1$ letters of $Y$. Use
  $D-(j+1)m+F(X',Y_{j+1:t})$. The gap supplies the minimum
  span. It now includes this arc and the consumed letters.
* When allowed by the table size, extend $Y$ by one letter and
  average the four resulting values, flooring the result.

These options are computed by increasing $c$ and, for the last
option, decreasing $t$. In the code the repeat inserts the new
last letter of $X$. The five axes for pairing are $X'$, $x$, the
skipped letters, the target letter and the remaining tail.
The list out stores $F(X,\varnothing)$ for each prefix length.

Now improve $J(s)$ by keeping $J_0(s)$, offering the one-letter
extension with the improved longer table, and allowing every split
$s=XY$ with $X$ nonempty and $|Y|\ge3$. For the split use
$J_0(Y)+F(X,\varnothing)$. Consume the suffix and all its reads
first, creating the required gap, then operate on the saved prefix.
The new fresh letters for the second policy are still uniform.
Descending length ensures the shorter suffix table is from the
preceding pass. This proves the policy interpretation by induction.
All averages round down, including averages of negative values.

The first pass before improvements consumes at most nine letters.
If the previous bound is $B$, the gap routine uses at most six
saved letters, at most five tail letters for each of at most seven
values of $c$, and at most one call to the preceding policy. Thus
$41+B$ suffices, counting any initial letters as well. Allowing
a further nine letters and two old policy costs in total, the
next bound is $50+2B$. Four improvements give at most 894 letters.

### Five-letter buffers

Let $H(L,R)$ be a symmetric potential. Write $A(u,R)$ for the
floored average of $H(uz,R)$ over a fresh letter $z$. Let $C(u,v)$
be $D-2m$ plus the floored average of $A(u,vz)$ over $z$. Let
$g(R)$ be the successive floored averages of $A(u,R)$ over the
four letters of $u$. With $L=xu,R=yv$ take the largest of

* $A(u,R)-m$ for dropping the first left letter,
* $C(u,v)$ for pairing the extremes when compatible,
* $J(L)+g(R)$ for consuming a stopped block on the left.

Include the mirrored choices by maximizing with the transpose.
The update $Z$ is symmetric. Reflection preserves all links and
distances. Every candidate is at most the expected reward plus
continuation $H$ for its policy. A block operation replaces one
buffer by a fresh one. A pair of extremes encloses all later pairs.
These turns always leave a contiguous live interval. Start a turn
only with at least 1,024 letters remaining. This leaves room even
for the longest permitted block, both buffers and the refill.

All word scores fit signed eight bits. Block values and all
intermediate policy rewards have magnitude below $2^{26}$,
since fewer than 1,024 letters are involved and $D=2^{16}$.
The same bounds follow through floored averages using the integer
bounds on each input. For each sweep the input $H$ is checked
within $[-2^{27},2^{27}]$. Every candidate has magnitude below
$2^{28}$ and every four-way sum fits signed 32 bits. The arithmetic
right shifts implement floors. The score sum and block sum are
diagnostics. The proof uses the full entrywise check.

### Drift and passage to the limit

Start with $H=0$ and replace $H$ by $Z$ until $Z\ge H$ in every
state. Only a successful comparison can return. Under the maximizing
policy, a turn producing $p$ pairs, consuming $d$ letters and changing
state from $S$ to $S'$ then satisfies
$$
\mathbb E[Dp-md+H(S')\mid\text{history}]\ge H(S).
$$
Freeze after stopping. Each actual turn consumes at least one
letter, and at most 1,023 letters are left at the end. Summing
for $n$ turns for an input of length $n\ge1024$ gives
$$
D\mathbb E[M_n]\ge m(n-1023)-(\max H-\min H).
$$
The state space is finite. Dividing by $Dn$ and passing to the
limit proves $\beta\ge22349/65536$.

## Reproduction and checks

Run `python -I run.py` using Python 3.12 in
`lts-biology-run:ba0c7bb96b07`. The only external package is NumPy.
The proof calculations use integer and rational arithmetic. The
millisecond and memory reports are diagnostics.

The grammar has 256,829 reachable rows, 62,280 reduced rows and
10,198 entry keys. The verifier checks 335,746 four-by-four matrix
inequalities, or 5,371,936 scalar comparisons, plus the retained
mass checks. The filter inequalities pass on grid steps 209 and 193.
The lower routine checks the five-letter block sum $-44,265,700$ and
passes its drift comparison on sweep 19.

As controls, the verifier uses independent canonical interval DP
on all 87,380 nonempty strings through length eight and 1,200
seeded longer strings. It checks the direct tests and grammar, and
also checks two noncanonical examples. During development I checked
another 30,000 strings of lengths 11 through 53 against the direct
tests and reduced grammar using interval DP. For this additional
test I used Python's random.Random(126621), drawing each length
from range(11,54) and each letter from range(4).
The unrestricted proof uses the exchange arguments, the class
induction and the integer comparisons.

A separate fork check used 12,000 strings with two adjacent arms,
each with four AU, UA, CG or GC pairs around three low dots,
enclosed in one more such pair. The two gaps are zero at the
arm ends and the enclosing pair charges one. The designated
matching was canonical in 11,965 cases and accepted by the grammar
in 11,975, with every canonical case accepted. For reproduction use
random.Random(90216). Draw the enclosing opener, then for each arm
four openers in range(4) followed by three dots in range(2).
For each opener $x$ use the closer $3-x$, closing in stack order.

I also cross-checked the five-letter routine with scalar loops over
individual words, computing finite scores at the last letter and
checking both sides directly. The sum of the 1,024 five-letter
block values was $-44,265,700$. On sweep 19 the minimum of $Z-H$
was 13 in integer units.

As a separate rounding check I reused the path lists and recomputed
the uniform count without intermediate rounding. I packed the gap
coefficients in 800-bit lanes, with denominator $4^7$ for the leaves
and an extra factor $4^5$ per single-child step. At the fork I aligned
the arm sums to denominator $4^{92}$ each, giving $4^{186}$ after
adding the pair. The last denominator was $4^{306}$. The result
was below the verifier's $\alpha$ by less than $1.5\times10^{-9}$.
Only the upward-rounded count is needed by the certificate.

The final offline Docker test mounted only run.py, with networking
disabled, one CPU, 2 GiB memory and swap limits, 128 PIDs, a
read-only root, a 256 MiB temporary filesystem, all capabilities
dropped and no new privileges. It exited 0 in 121.198 seconds
including startup. Peak resident memory was 439,512 KiB. The
lower check took 149 ms. Output was 2,253 bytes. The last line
agreed with claim.json. Both optimized runs, with -I -O and
-I -OO, exited 1.
