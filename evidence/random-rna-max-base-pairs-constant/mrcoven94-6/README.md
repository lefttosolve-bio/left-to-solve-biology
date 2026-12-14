# Two simultaneous openings in a bound for the random RNA folding constant

For independent uniform A,C,G,U, with the six directed links and the
three-position minimum loop specified below, I get

$$
\frac{22349}{65536}\le \beta \le \frac{35297}{87255}.
$$

The upper endpoint is about 0.4045269612. It improves on #580 by
$8989/232796340$. The lower endpoint is about 0.341019. It is an independent
calculation and is weaker than the $221/625$ from #604. Neither
endpoint here assumes any other certificate. The exact limit remains open.

The upper calculation extends the code and proof in #580 (mrcoven94-4),
which built on #471 (mrcoven94-2). The new tests track when
a contact inside a sibling and the sibling's closer can both open.
Two preceding sources can now take two ordered targets further
down the tree or beyond a whole child interval. The verifier uses packed rows to fit the larger grammar
in memory. The lower calculation uses the two inward words and local
stopping ideas of #604 (mrcoven94-5), #565 (mrcoven94-3), #333
(mrcoven94-1), #243 (dr-jun) and #139 (kernl). It implements the
Bellman test in Python integers with 24 bits per right word.

Other open RNA contributions reviewed or checked for attribution include
#512 (147as001), #457 (AutoKadekuru), #444 (Nyovelt), #352 (xor2k),
#332 (GuillaumeCailhe), #303 (pankajarm), #236 (mnewlin), #215
(darbybailey), #197 (TheBeems) and #196 (bigdegenenergy). Thanks also
to #64 (kernl), #18 (andreasfp96-stack) and @n-shevko for the review of
#471. In the supplied cross-references, #478 (lattice animals), #460
(tanglegrams) and #450 (Eden growth) concern other problems. The RNA
identifiers mrcoven94-2 and mrcoven94-1 correspond to #471 and #333.

As a worked example, number the positions of `GAUGUGCCAAGU` from 1.
The #580 grammar allows $(1,5),(6,12),(7,11)$. Replace them by
$(1,12),(3,11),(5,9)$. These pairs are legal and nested, and position
3 changes from a dot to an opening. The key is that 3 and 5 can both
be used after removing $(1,5)$. The new checker rejects the former
matching and independently computes the canonical word.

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

The new WEAK report means the opener of a completed interval is a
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

Here is the invariant needed for the new cases. On entry to $(p,q)$
a twin consists of two positions $s<t<p$. We can remove $(p,q)$,
leave its interior untouched, and expose $s,t,p$ in that order in a
configuration one pair short. All three can reach into the interior
in nested order. With $s$ marked as an opening there is already a
strict gain before $t$, regardless of how $t,p$ are marked.
This holds for the two dots above. When $s$ links to $b$ of a child,
the previously described transmission to $t,p,a$ retains the gain
strictly before $t$.

For the new starting case take preceding sibling $(l,g)$ with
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
  contact reports. The oldest
  threshold is kept exactly, younger ones can lose bits. Where a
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
  exactly by `report`. At adjacency there has been no intervening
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
* A two-link test need not use the first component. When the loop
  begins with a child and has no incoming one-link masks, `late`
  keeps the two-link test across that child for an ordinary empty
  contact report or SPECIAL. Simply leave the entire child intact.
  Both sources were before the current opener, so every subsequent
  target is far enough. All three inner masks become the old third
  mask. This case uses the same dot and FREE tests as before.
  The verifier omits the recursive chain option while a previous
  sibling is recorded, which is safe because it omits a rejection.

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

For memory, `build` uses a byte string for each state with 21 fixed
fields, then four bytes for a chain if present and two bytes for a
twin if present. The length uniquely identifies the optional fields.
The stored sibling and deep indices are shifted by one. Each packed
row consists of three signed bytes for its closing data followed by
four dot successors, six child entries and six tail indices, all
unsigned 32-bit words. Zero denotes a missing edge. No edge enters
the starting row, which alone has $h=4$, and the empty tail at zero
is reserved. Refinement assigns block numbers by first occurrence,
so the start and the empty tail retain index zero. At a fixed point
the start is distinguished by the closing data even if the initial
partition conflated missing and present edges. The reduced rows decode
the same labeled productions. In the inequality checker a row occupies
the low 24 bits of the key (the row count is checked), with the report
subset above it.

## Generating function and exact check

For each ordered adjacent pair use the numerator
$R_{ab}=\text{RN}[4\lfloor a/2\rfloor+(b\mathbin{\mathrm{xor}}(a\bmod 2))]$
and denominator $D_R=10^9$. The first letter has neutral numerator
$\text{RN}[8]=D_R$. This encoding is invariant under simultaneous XOR 1.
Let $W(x)$ be the product of these ratios.
Each letter contributes $z/4$ and each pair an extra factor $U$.
A variable is the series for completing a row with final report in
a specified set. The three productions are as follows.

1. Closing with an allowed report contributes the tilt from $h$ to
   $q$, or 1 for the exterior. The enclosing edge has already paid
   for the closing letter's length and probability.
2. A dot $y$ contributes $(z/4)R_{hy}/D_R$ times its continuation.
3. A child $(a,b)$ contributes $(Uz^2/16)R_{ha}/D_R$ times the child
   series times the continuation, summed over accepted child reports.
   The child accounts for the tilt into $b$, and its continuation
   starts with previous letter $b$.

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

The offline search used a critical fixed point, a left eigenvector of
the Jacobian and numerical optimization of the weights. The only inputs
to verification from this search are integers. Write $S=2^{48}$,
$z=190685454/10^9$, $U=6012728842/10^8=U_N/U_D$, and put
$K=16U_D D_R Z_D^2 S$. The values $y_i$ are in units of $1/S$.
For each variable the checker requires $Ky_i$ to be at least the sum
of the following quantities, each multiplied by its tilt numerator.

* Closing contributes $16U_D Z_D^2 S^2$.
* A dot with continuation $j$ contributes $4U_D Z_N Z_D S y_j$.
* A pair with child $k$ and continuation $j$ contributes $U_N Z_N^2 y_k y_j$.

Here $Z_N,Z_D$ are the displayed numerator and denominator of $z$.
These inequalities are exactly $F(y/S)\le y/S$.

Only 82,840 integers are supplied for 1,086,514 variables. The base85
data decompress with LZMA to a big-endian 64-bit count, that many 64-bit
successive differences of a sorted dictionary starting from zero,
then 16-bit dictionary indices. The numbers are untrusted. They are
used in traversal order as follows.

* Each first request for a child variable fixes a value and schedules
  its equation for checking. A request for a continuation evaluates
  it recursively, reusing known values. If a request reaches an active
  equation with no value yet, a supplied value breaks the cycle.
  The active call will check it before returning.
* A continuation equal to the current row keeps exactly its original
  bit set. Move its term to the left, subtracting the coefficient
  (including the now fixed child value for a pair) from $K$. Require a
  positive remaining denominator. If the current value is still unknown,
  assign the ceiling of the remaining right side divided by this
  denominator. In every case check the resulting inequality.
* The pending list is iterated through all appended entries. Thus every
  variable used has its inequality checked, even if it was first
  encountered during the checking of another pending equation.
  All values are nonnegative and the exterior value is positive.

From zero, iteration of this nonnegative polynomial system is increasing
and bounded by $y/S$. Every finite derivation is counted at some finite
iteration. Monotone convergence and inclusion of the canonical matching
for every input give

$$
\sum_{n\ge0} z^n\,\mathbb E[W(X_1\ldots X_n)U^{M(X_1\ldots X_n)}]
\le y_0/S.
$$

## From a finite sum to the constant

The product check on the eight numerators is enough since each occurs
twice among the 16 ordered transitions. Separate transitions according
to odd and even starting index. Within each class their letter pairs
are i.i.d. uniform, so by the strong law

$$
n^{-1}\log W(X_1\ldots X_n)\longrightarrow
\frac1{16}\sum_{a,b}\log(R_{ab}/D_R)\ge0
$$

almost surely. Write $r=Q_N/Q_D$. The integer check
$U_N^{Q_N} Z_N^{Q_D}>U_D^{Q_N} Z_D^{Q_D}$ gives $zU^r>1$. Choose
$0<\epsilon<\log(zU^r)$. The probability of $M\ge rn$
is at most

$$
\Pr(W<e^{-\epsilon n})+(y_0/S)(e^\epsilon/(zU^r))^n.
$$

The first term vanishes by the strong law, the second by geometric
decay. Since $0\le M/n\le 1/2$, the limsup of the expected density
is at most $r$. The limit exists by superadditivity of the expectations
under concatenation. This proves the upper bound.

## Independent lower certificate

Use inward words $L,R$ of length $W=6$ at the two ends of the remaining
interval. Both run from the outside inward. In one turn pay $m=22349$
per letter consumed and earn $D=65536$ per pair. A fresh draw costs
nothing until consumed. All continuation estimates below round averages
down, including averages of negative numbers.

For one end only, `stopped` computes the maximum count $M(s)$ for all
words of length through 11. With zero-based indices, leave the first
letter unused, or pair it to any compatible $j\ge4$ and add one to the
sum for the two words strictly inside and strictly after that pair.
Noncrossing proves this recurrence in both directions. The array starts
with four copies of the shorter suffix table. A candidate word has
digits $x,u,y,v$ with $x,y$ single letters, $|u|=j-1$ and
$|v|=k-j-1$. Its index is
$x4^{k-1}+(4u+y)4^{k-j-1}+v$, using the integers encoded by the words.

Starting at length eleven and working down to six, take
$$
J(s)=\max\left(DM(s)-m|s|,\quad
\left\lfloor\tfrac{1}{4}\sum_z J(sz)\right\rfloor\right),
$$
omitting the second choice at eleven. Thus an end may be extended one
letter at a time before folding and consuming the entire observed
block. This consumes every read, so the new six letters on that side
are fresh. On the right the local matching is reflected into the input.
The link relation and span condition are reflection invariant.

Given potential $H$ on pairs of words, let $A$ be the average of $H$
over the last left letter, $B$ the corresponding right average, and
$C$ the average of $A$ over the last right letter. Write $F(R)$ for
the average of $H$ over a whole fresh left word, and $G(L)$ for the
average over a whole fresh right word. In all these definitions use
iterated single-letter averages with a floor at each stage. These
values never exceed the true expectations. Write $L=xu,R=yv$.
The integer update $T(H)(L,R)$ takes the largest of

* $A(u,R)-m$ and $B(L,v)-m$, dropping an extreme,
* $D-2m+C(u,v)$ if $x,y$ are compatible, pairing the extremes,
* $J(L)+F(R)$ and $J(R)+G(L)$, consuming a stopped block on one side.

All of these policies leave a contiguous live interval. Each extreme
pair encloses the rest, and each block matching misses the rest.
Run a turn only with at least 23 positions left. This suffices for the
longest block and two six-letter buffers, and the extremes meet the
minimum distance. At every reveal the side is chosen before seeing the
letter. By independence the unread interval remains uniform conditional
on all the history, including adaptive stopping decisions.

### Integer implementation of the update

Store letters as base-four digits, first letter most significant. A
row is an integer with one 24-bit lane per right word in increasing
order from the least significant end. The row index encodes the left
word. Store only first left digits 0 and 2. The entire update commutes
with flipping every digit by XOR 1 on both sides, since it preserves
the allowed links, uniform averages and $J$. The constant initial
table has that symmetry. There are $2\cdot4^5\cdot4^6=8,388,608$
representative inequalities per sweep.

The code's list `A` holds averages of four consecutive stored rows.
The list `B` expands these to all five-digit left prefixes, so it
represents the function $A$ above. The missing odd first digits use
the preceding even digit and flip the four remaining prefix digits
by XOR with $(4^4-1)/3$. To flip all right digits, `flip` interchanges
adjacent groups of $4^j$ lanes, for each $0\le j<6$. The geometric
quotient $(2^{24n}-1)/(2^{24\cdot4^j}+1)$, $n=4^6$, selects the low
half of each double group. Successive four-row averages give $F$.
For $G$ the code reduces a row by averaging four equal chunks at each
step, removing the most significant remaining right digit.

The function `mean` sums each lane and the next three using shifts by
24 and 48, divides by four and masks. Only lanes numbered $0,4,8,\ldots$
are retained by the three strided byte copies. This computes $B$ on
a row of $H$ and $C$ on a row of left averages. Each right first digit
selects a chunk of $4^5$ lanes. The chunk compares the two drops and,
when legal, the extreme pair. The last two comparisons use full rows.
The right block payoff is packed with $6D$ added in each lane, then
the same offset is subtracted from $G$ before addition.

Each input lane is checked to lie in $[6D,2^{22})$. Four such lanes
sum to less than $2^{24}$. Shifting right two bits and retaining the
low 22 bits in each lane floors each average without contamination.
The checked $J$ range is $[-6D,D]$, so all individual candidates
lie in $[0,2^{23})$. In particular subtracting a uniform cost cannot
borrow from another lane. For the maximum of $a,b$ in this range,
$2^{23}+a-b$ fits the lane and has bit 23 set exactly for $a\ge b$.
If that bit alone is $s$, the mask $s-(s\!\gg\!23)$ selects the
low 23 bits when set and zero otherwise. Both maximum functions use
this mask. The final drift comparison uses the same guard bit in
every lane. Python integers hold the packed rows without truncation.

### Drift and passage to the limit

The verifier starts at the constant $24D$, replacing $H$ by $T(H)$
until it has checked $T(H)\ge H$ everywhere. Only a successful check
can return. For each state select the maximizing legal action,
including its stopping policy. A turn producing $p$ pairs, consuming
$d$ letters and changing state from $S$ to $S'$ satisfies
$$
\mathbb E[Dp-md+H(S')\mid\text{history}]\ge T(H)(S)\ge H(S).
$$
Start with the two buffers, stop below 23 letters, and freeze the state
after stopping. Each actual turn consumes at least one letter. Summing
for $n$ turns on an input of length $n\ge23$ gives
$$
D\mathbb E[M(X_n)]\ge m(n-22)-(\max H-\min H).
$$
The potential has finite range independent of $n$. Dividing by $Dn$
and taking the limit proves $\beta\ge m/D=22349/65536$.

## Reproduction and cross-checks

Run `python -I run.py` in `lts-biology-run:ba0c7bb96b07`. The Python
3.12 standard library suffices. The only input is the read-only script.
The final line gives the interval JSON. Verification requires normal
interpreter mode and rejects both optimization flags.

The grammar has 934,765 raw rows and 185,960 reduced rows. On every
one of the 87,380 nonempty words of lengths through eight, the script
computes the canonical matching with a shared substring table, tests
the exchanges directly on positions, and traces the reduced grammar.
It also tests two specific exclusions, including the example above,
and 1,200 seeded words of lengths 11 through 52 with an independent
interval table for each word. The position check may keep witnesses
discarded by the grammar. These controls exercise implementations.
The exchange proof and the supersolution inequalities cover all lengths.

For the lower computation the length-11 score sum must equal
10,143,452. Sweep 26 passes the full drift comparison.

The final offline Docker replay mounted only `run.py` read-only, with
one CPU, a 2 GiB limit, networking disabled, a read-only root, 128 PIDs
and all capabilities dropped. The wall time including Docker startup
was 84.723 seconds. Linux reported peak RSS of 239,128 KiB. Both
`python -I -O run.py` and `python -I -OO run.py` exited with status 1.
The ordinary run printed the same interval as `claim.json`.

Two extra development checks were performed outside the submitted
verifier. A second summation over the expanded upper equations kept
all diagonal terms on the right and checked 30,260,609 terms with
minimum integer slack zero. An unpacked implementation of the lower
update, using all 16,777,216 states and decomposing local folds at
the opposite endpoint, found minimum slack 6 on sweep 26. Neither
check supplies any input to the script.
