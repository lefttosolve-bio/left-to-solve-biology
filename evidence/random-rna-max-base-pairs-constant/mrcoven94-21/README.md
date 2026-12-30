# An upper bound for the random RNA matching constant

For uniform independent A, C, G, U, allow AU, CG and GU in either
direction, disjoint endpoints, no crossings and at least three letters
inside each pair. For the limiting expected maximum pair count per
letter the certificate gives

$$
8/25\le\beta<1219/3028.
$$

The upper endpoint is about $0.40257595773$. It improves on
$281/698$ in mrcoven94-20 by exactly $3/1056772$.
The lower endpoint uses the same two-ended check as #863.

## Prior work and reuse

I used mrcoven94-20 ($281/698$) as my starting point, including its
proof, code, scalar weights, subtree enumeration and search tools.
It extends #946 (mrcoven94-19, $31/77$), which builds on #941 (mrcoven94-18, $246/611$), including its filter
parameters, checker, proof, and search tools. That version reuses
the checker and proof of #939 (mrcoven94-17, $304/755$), including
its Strassen multiplication. That work builds directly on #922 (mrcoven94-16) and Worker #313's
unstaged `pp` calculation, including their code and proof. Those
in turn use #901 (mrcoven94-15) and #863 (mrcoven94-14).
I reuse their canonical grammar, exchange proofs, filters, polynomial
packing, and integer matrix comparisons, including substantial parts
of the code and exposition. These build on #691 (mrcoven94-11),
#685, #673, #655, #628, #580 and #471. I also credit
#798 (mrcoven94-13), #752 (mrcoven94-12), #638, #604, #565 and #333
by mrcoven94, and #645 by AlfredMelson. The buffer method for
the lower check comes from the earlier lower-bound work.

Other contributions to this problem include #196 (bigdegenenergy),
#197 (TheBeems), #215 (darbybailey), #236 (mnewlin), #243 (dr-jun),
#303 (pankajarm), #332 (GuillaumeCailhe), #352 (xor2k), #444 (Nyovelt),
#457 (AutoKadekuru) and #512 (147as001). Earlier background includes
#139 (kernl) and the work of Waterman, Hofacker, Bundschuh and Hwa,
and Clote, Kranakis, Krizanc and Stacho.

## What changed

The discount at a pair now depends on its subtree index, which
end of the pair has the high letter, and the gap before applying
the rise. For example, an AU stack around three low dots first
gets a discount at the fourth pair. An equally long UA stack
gets a different discount. A pair can also receive a discount
when its rise exactly equals the gap. The previous rule gave
that case weight one.

I chose the table using a scalar approximation to the matrix
calculation. I propagated the effect of changing a discount
back through single children and junctions, then compared that
effect with the uniform frequency of the corresponding bucket.
The checker needs only the proposed rates. It recomputes the
uniform cost and the retained and lost matrices independently.
The junction indices are 8, 16, 25, 36, 49, 66. The final
index is 80 and the maximum gap is 28. The grammar, both filters,
the adjacent letter weights and the lower check are unchanged.

I used fixed-point iteration on a grouped system to propose matrix
values, starting from earlier search data. The search adjusts the
letter weight while keeping a weighted sum of entries fixed. It
mixes recent iterates to reduce the residual. The proposed values
are rounded up with some extra room for small entries. Only the resulting candidates are
needed to reproduce the certificate.
The single-file checker reconstructs the grammar and evaluates the
inequalities in integers.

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

Use $(\rho,a)=(985/1000,10/100)$ on the sign $(-1)^{y\bmod 2}$,
and $(980/1000,9/100)$ on $(-1)^{\lfloor y/2\rfloor}$.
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
c_0=(8271562795+4889528585)/10^{13}.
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
out. A pair can get an index in three ways.

1. With no child and $a=3,4,5$ dots, including $h$ high dots, set
   $k=1$ and start with $b=7+3(a-3+h)$.
2. With one child of index $i$ and gap $d_1$ and $a=0,1,2,3$ dots,
   including $h$ high dots, set $k=i+1$ and $b=d_1+3(a+h)$.
   The dots may go on either or both sides of the child.
3. With two indexed children and $a=0,1$ dots, let $t$ be the
   smallest member of $\{7,15,24,35,48,65\}$ at least as large as both
   indices. If it exists, set $k=t+1$ and $b=d_1+d_2+2+3(a+h)$.

The rise $r$ is two for AU, UA, CG or GC and zero for GU or UG.
Set $d=\max(0,b-r)$. Require $k\le 80$ and
$d\le\min(28,2(80-k))$. If a requirement fails, including absence
of a required child index, assign no index. Every assigned parent
index strictly exceeds every child index.

Let $f$ be the retained fraction at a pair. It is one unless
the pair is indexed, $r=2$ and $b\in\{0,1,2\}$. In these cases set
$$
f=\texttt{RETAIN}[k][o][b]/10000,
$$
where $o=0$ for AU and CG, and $o=1$ for UA and GC.
In the code the array named rise stores a type tag, zero for
GU or UG and $1+o$ otherwise. All factors are positive and at
most one. The charge of the pair is $-\log f$. Child factors stay
in force even when the parent has no index.

For example, wrap three low dots in five AU pairs. The gaps
after the first four pairs are $5,3,1,0$. Pair four sees $b=1$
and pair five sees $b=0$. Their factors are $6170/10000$ and
$4200/10000$, respectively. Two children of index 5 combine at
index 8. If this subtree and a child of index 7 meet at another
binary junction, the new index is 16. The first round where
both children fit determines the index.

Write $J_n$ for the sum of charges in the canonical matching and
$W_n^*=W_n\exp(-J_n)$. The input weight calculation is unchanged.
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
start and length of its own subtree. Call the upper bound computed
in scalar() $\alpha$. Here $\alpha=1077208384696141203289/343597383680000000000000$.

For $f=R/10000$ put $x=(10000-R)/(10000+R)$. The verifier
checks $2000\le R\le 10000$, so $0\le x\le 2/3$. Then
$$
-\log f=2\operatorname{atanh}x
\le 2\sum_{i=1,3,\ldots,65}\frac{x^i}{i}
 +\frac{2x^{67}}{67(1-x^2)}.
$$
This replaces every denominator in the tail by 67. The function
cost() takes the ceiling after multiplying the right side by
$10^{13}$. The scalar sum uses these integers and divides by
$10^{13}$ as well as the count scale. Thus $\alpha$ already includes
the log cost, and $\mathbb E\log W_n^*\ge -nc-C$ with $c=c_0+\alpha$.

## Generating function and exact check

Put $z=Z_N/Z_D=170285111/10^9$ and $U=U_N/U_D=8214130363/10^8$.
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
callers of an entry agree on its type tag, as checked in graph(). The high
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

For the lower matrices only, factor() uses $z_0=170283573/10^9$
in place of $z=170285111/10^9$. Since $0<z_0\le z$, this decreases
or preserves each factor. Monotonicity of sums and products of
nonnegative matrices preserves both retained and lost lower bounds.
All ordinary inequalities and the final comparison use $z$.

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
* At index $t+1$ form the gap polynomials $A$ summed over indices
  through $s$, $B$ over indices $s+1$ through $t$ and $C=A+B$.
  Here $s$ is the preceding threshold in the increasing list of
  allowed $t$ values, or zero at the first junction.
  With subscripts naming the two child groups, add
  $L B_1 M C_2 R + L A_1 M B_2 R$, shifting by $2+3(a+h)$.
  This partitions the ordered choices according to whether the
  first child is in the latest range. At the first junction $A=0$.
  The products $L,M$ include the transitions to the respective child
  openers and the factors $Uz^2/16$. The product $R$ finishes at the
  enclosing close. A direct dot, if present, comes first in one of
  the three products, contributing its transition and $z/4$.

In each case graph() follows exactly the same dot and child edges as
the ordinary equations. Every group of child reports selects one
continuation. At the end the closing report must belong to the
requested set. A path ending there survives the intermediate
productive intersections because its suffix witnesses productivity.
This argument works with both children at a fork.

At index $k$ keep the first $w=\min(29,2(80-k)+1)$ coefficients
after the rise. Before that shift only the first $w+2$ can matter.
With rise zero leave the coefficients unchanged. With rise two,
shift buckets three and higher down by two. For buckets zero,
one and two, use the three retained fractions at the given index
and orientation. The retained parts all have gap zero. The other
parts are the current loss. In integer units, write $L$ for the
sum of these three bucket amounts times their respective loss
numerators and $T$ for the sum of the amounts. The checker takes
$\lfloor L/10000\rfloor$ as loss and $T-\lceil L/10000\rceil$
as retained mass in gap zero. These round down separately. The
packed update includes bucket two in the shift before subtracting
the ceiling, which cannot exceed $T$. All junctions have full width.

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

The function scalar() counts qualifying subtrees, with all
letter probabilities including the enclosing pair paid at the current
entry. The gap rules are identical. A leaf with $a$ dots contributes
$4^{-a-2}$. A single child with $a$ new dots contributes its count
times $4^{-a-2}$. A fork contributes the product of the two counts
times $4^{-a-2}$ for $a$ direct dots. There is no retention discount
in this count. With
rise two, buckets zero through two are multiplied by their
respective upper log costs for the index and orientation.
The root list has one occurrence per original outer
pair and report group. Summing the charge counts there can ignore
the continuation after the outer pair. This includes all the
substrings used in the expectation argument.

### Integer polynomials

The verifier represents a polynomial by its evaluation at a power
of two. The digit at position $d$ stores the coefficient at gap $d$.
A left shift by a multiple of the digit width adds a gap. Multiplying
polynomials convolves gap counts when each coefficient fits a digit.
To divide each coefficient by $2^s$ and floor, shift right by $s$
and mask out the retained low bits of each digit. The number retained
plus $s$ never exceeds the digit width. For a ceiling, first add
$2^s-1$ at each digit. Only gaps through 30 are ever needed.

The full count uses 90-bit digits at scale $2^{37}$. This shorter
representation saves space and time. It introduces additional upward
rounding, which is included in the reported value of $\alpha$.
Leaf weights are exact. A unary term with $a$ dots divides by
$2^{4+2a}$, rounding up. A junction multiplies the two count
polynomials and divides by $2^{41+2a}$, rounding up to restore scale
and pay for the endpoints and dots. Grouped operands are checked below
$2^{42}$ per digit. Each convolution coefficient has at most 31 terms.
Even with the rounding offset its value is bounded by
$31\cdot 2^{84}+2^{44}<2^{90}$. The quotient fits the retained
$49-2a$ bits. Unary division shifts at least four bits, so 42 bits
suffice there. Each output sum fits a digit even before testing,
since at most $2\cdot10^7$ contributions of at most 49 bits enter it.
Outputs before and after the rise are checked below $2^{42}$ on
the required gaps. Sums over at most 17 levels and up to $10^7$ child
keys fit a digit before these tests.

For matrix lower bounds use 90-bit digits and scale $2^{46}$.
This gives three extra bits of precision relative to mrcoven94-16.
A leaf is floored once. Short products have scale $2^{28}$ and
are floored separately. The maxima for left and middle factors
are below $2^{27}$ and for right factors below $2^{30}$.
Child operands are below $2^{43}$ per entry and gap. The first product $LV$ has coefficients
below $4\cdot 2^{27+43}=2^{72}$. Shift right by 16 and keep 56 bits
in partial(). The result has scale $2^{58}$. After multiplication
by a right factor the coefficients are below $4\cdot 2^{56+30}=2^{88}$.
Shift right 40 and retain the low 43 bits. Discarding upper bits of a
nonnegative coefficient can only decrease a lower bound.

At a fork multiply the same partial product by the middle factor.
The result has scale $2^{86}$ and coefficients below $2^{85}$.
Shift right 44 and keep 43 bits. Group the right child matrices before shifting them down four bits.
Their 43-bit coefficient bound leaves at most 39 bits. Both operands now use scale
$2^{42}$. For each fixed tuple of left and middle factors and two child
lists, round these two arms separately on each block of
indices between consecutive thresholds. Add the rounded arms to their respective cumulative
totals. The checker verifies the cumulative 43-bit and 39-bit
digit bounds before multiplying. Each individual addition fits
a 90-bit digit even before that check.

The function convolution() uses one step of Strassen multiplication.
For two matrices with two-by-two blocks $A,B,C,D$ and $E,F,G,H$ in
row order, its seven products in order are
$$
(A+D)(E+H),\ (C+D)E,\ A(F-H),\ D(G-E),\ (A+B)H,\
(C-A)(E+F),\ (B-D)(G+H).
$$
Calling these $P_0$ through $P_6$, the output blocks are
$P_0+P_3-P_4+P_6$, $P_2+P_4$, $P_1+P_3$ and $P_0-P_1+P_2+P_5$.
Expansion gives the usual product in the original order. Every
intermediate is a signed Python integer. Only after recombination
are entries interpreted as packed digits. This reduces the number
of large integer multiplications per product from 64 to 56.

Write $X,Y$ for these rounded cumulative arms before a round,
and $x,y$ for the new rounded arms. The program uses
$$
(X+x)(Y+y)-XY=x(Y+y)+Xy.
$$
This is a coefficientwise nonnegative difference, even for matrix
products where order matters. Every new product uses at least one
arm in the new block. The right side shows that it is a lower bound
for the two corresponding exact products in the class recurrence.
The subtraction is on the full packed products before any shift,
so there is no borrow across digits. The convolution has at most
$4\cdot31=124$ terms
per digit and each term is below $2^{82}$. It fits 90 bits. Shift
right 38, keeping 52 bits, to restore scale $2^{46}$. Multiplication
by the last factor gives digits below $2^{84}$. Shift right 28 and
keep 62 bits. Both mass and loss round down separately at a charge.

The output list for a term records all parent keys, with repetitions.
Each destination receives at most the total number of paths. Each
level of shared sums represents a sublist of the terms in one such
destination. The program checks fewer than
$10^7$ occurrences for each term family, including multiplicities.
For clarity, even the larger 62-bit final mask at a junction cannot
overflow an aggregate. After the 38-bit shift the digits are below
$2^{52}$. The last short matrix and division give digits below
$2^{56}$, and $2\cdot 10^7\cdot 2^{56}<2^{90}$.
Leaf coefficients also fit. At most $4^3+4^4+4^5$ words occur per
row, each has at most six transitions, and each transition has
row sum below four (the largest scalar is below two and each binary
emission is at most $1.12$). Thus even ignoring all factors $z/4$,
a leaf sum is below $2^{46}(4^3+4^4+4^5)4^6<2^{90}$. Matrix terms use
only a subset, at most 38,500 linear and 68,000 fork terms before
destination multiplicity. The first round uses 68,000 fork terms
and each remaining round uses 25,000. The digit bounds above leave room to
add the terms. The verifier checks each required matrix coefficient
before and after the rise below $2^{43}$. A group of up to $10^7$ such
coefficients also fits before the check on grouped operands.
The sum over 80 levels and 29 gaps is below $2^{55}$, so summing
the digits by reduction modulo $2^{90}-1$ is exact. The verifier
can do that reduction either on one layer or after first adding
several layers. Each digit also fits throughout the addition.

The high-bit masks in fits() and the uniform count cover the
first 31 digits, including the two extra positions before the rise.
All grouped operands come from truncated arrays. Their sums and
the cumulative arms fit within those positions by the bounds above.

On unary steps a term shifted by more than $w+1$ gaps cannot affect
any retained coefficient, even after a rise of two. The checker skips
these terms in the matrix calculation.

A CHOICE bitmap can omit whole terms only in the matrix lower
calculation. The three masks start at bit offsets 0, 80584 and
468176, with the high bit first in each byte. They select unary,
first junction and subsequent junction terms. Their contents
need no trust by nonnegativity. For each common destination list
factor_terms() groups left child indices when every other factor
agrees. It then groups right child indices when the whole left list
and remaining factors agree. Multiplicities are preserved, so this
uses only distributivity. In the full count the short letter products
are absent, hence only dot count and gap shift are needed in addition
to the child indices. The scalar unary calculation and the matrix
calculations share sums of identical sublists. For each output,
the term indices are in increasing order with repetitions allowed.
The function circ() splits at the highest bit on which the first
and last indices differ. The resulting two contiguous sublists
partition the list. A list of equal indices is added with its
full multiplicity. The checker shares identical sublists, expands
single-use sums in their parents and evaluates dependencies before
their users. A temporary sum can be released only after all its uses,
including repetitions. Final indices stay live through the calculation.

For the uniform count, joined() takes the product of the two
cumulative polynomials and subtracts the previous such product.
The difference is exactly the ordered choices with at least one
new arm, using the already rounded child counts in both products.
It is nonnegative coefficientwise and monotone in those
individual child counts by the block identity above. The old
product is zero at the first round. The same term list is visited
every round. A cache with no eviction ensures that a given pair
of lists replaces its old product just once per round, even with
multiple dot shifts or targets. Both the difference and operand
caches are cleared at the end of each round.

For matrix products, joint() caches the product difference
within the round. A separate table keeps the cumulative factors and
their unshifted product from one junction to the next. The first
round can have a different term list from the later rounds. When a
tuple is first needed at the second round, its old product is formed
from the saved first block. Every later round uses the same list.
Many different products have the same left or right arm. The checker
shares each cumulative left arm by the two short products and its
child list, and each cumulative right arm by its child list. Each
new arm sum is formed once per round from the previous cumulative
arm plus the rounded contribution of the recent block. At the
first round only arms needed for later products need to be kept.
If an arm was absent at the first round, it can be reconstructed
from the saved first block in the second round. A product missing
from the first round still needs the product of both old arms
subtracted, even if either arm was saved for a different product.
The prefix and arm caches distinguish saved and recent blocks.
They are cleared after each round, before their values can change.
Their keys include all factors and child groups for the cached product.
All tuples on that list are visited because distribute() evaluates
each term before combining sums.

After the leaves, two keys with the same final sum indices in every
active term family and the same type tag have identical updates at that
step. On the steps without forks the partition is fixed, so the
verifier accumulates those steps' retained and lost totals once per
group and adds them to every member at the end. The leaves and
junction steps contribute separately to each key. Junction arm sums
also retain each key's own history.

While computing these polynomials the checker stores the reduced
grammar in a signed integer array. Each row starts with its three
header values and the counts of dot and pair edges. Each dot edge
occupies two integers and each pair edge occupies three. The same
counts restore the ordered rows before the ordinary inequalities.
An out-of-range field would raise an exception. All arithmetic on
polynomial coefficients and proposed bounds uses Python integers.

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
The final comparisons use Python integers. Continuations are stored as tuples of integers.

The numerical search varied the pair and transition weights and
the normalization of the proposed matrices. It used a smaller
system with some variables grouped together. Verification starts
from the grammar and checks the resulting integers without relying
on that grouping or on numerical error estimates. Each key has its row in the low 24 bits and its report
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
the direct returns. If an update reproduces its input, the most
recent numerator already includes these returns for the proposed
matrix. The pending list is traversed including appended
keys, and all active calls must unwind. Thus every used variable has
its full inequality checked.

The verifier can reuse the sum of child times continuation matrices
for a given child entry, continuation vector and mask. It only
caches this sum when the current row does not occur in the vector.
Then no summand is diverted to the direct returns. Every factor
already has an immutable value and its inequality is checked in
the same way as for an uncached sum. The transition to the child
opener is multiplied in separately after the lookup.

The compressed DATA stream supplies suggested matrices only.
The base85 text decodes to LZMA. The decompressed stream starts with
a two-byte big-endian dictionary size and a byte giving $b+1$.
For each matrix entry, four byte planes encode signed little-endian
32-bit differences down the dictionary. For cumulative value
$2^b d+r$ with $0\le r<2^b$, use $(2^b+r)2^d$ for nonnegative $d$
and $r$ for $d=-1$. The rest gives big-endian 16-bit indices in
request order. Every suggestion must pass its own inequality.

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
checks $U^{1219}t^{3028}>1$. It follows that
$\beta<1219/3028$. The verifier uses integer powers and rational arithmetic for this step.

## Independent lower check

Keep four letters at each end of a contiguous live interval, in
outside-to-inside order. Start a turn only if at least ten letters
remain. Discard either extreme or match the two if compatible.
A match encloses all later pairs and has enough space inside.
Refill the exposed ends with fresh independent letters. The observed
history concerns only letters already revealed, and the length
condition keeps these refills distinct.

Take $D=10000$, $m=3200$. For a symmetric integer potential $H$
on buffer pairs, $A$ averages the continuation over one new left
letter, rounding down. Symmetry gives the right discard value.
$C$ averages over the second refill too, rounding down, and adds $D$.
The two orders of averaging can give different floors. Both are
lower bounds on the same expectation by symmetry. Taking their
maximum restores symmetry. Subtract $m$ for each consumed letter
and maximize over the legal actions. Starting from zero preserves
symmetry at every step. After $t$ iterations all entries are at least
$-tm$ by discarding one letter, so the sentinel $-10^8$ can never win
during the 80 iterations. The program accepts only if the new table
dominates the old potential in every state.

For a successful comparison a maximizing turn taking $d$ letters
and making $p$ pairs satisfies
$\mathbb E[Dp-md+H(S')\mid\text{history}]\ge H(S)$.
Summing to termination, with at most nine letters left, gives
$D\mathbb E M_n\ge m(n-9)-(\max H-\min H)$. Division by $Dn$
and passage to the limit prove the lower endpoint.

Run with Python 3.12 using `python -I run.py`. The final line
is the exact interval. The timing and peak memory lines are
diagnostics only.

## Offline verification

From the directory with the three files, run

```sh
docker run --rm --network none --cpus 1 --memory 2g --memory-swap 2g \
  --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL \
  --security-opt no-new-privileges -v "$PWD/run.py:/work/run.py:ro" \
  -w /work lts-biology-run:ba0c7bb96b07 timeout -k 5 600 python -I run.py
```

The SHA-256 of run.py is
`8e43fa3ef64f56f9b620ab451214d7f6ae8f2a4b3c72e78d2e95062c21025616`.

With only run.py mounted on the default Docker daemon, the command
exited 0 in 238.73 seconds of host wall time. The checker reported
238,433 elapsed milliseconds, 125,724 CPU milliseconds and
555,800 KiB peak RSS on Linux. It checked 335,746 matrix inequalities.
The last line of the 2,395 bytes of stdout matched claim.json byte
for byte. Adding either `-O` or `-OO` after `-I` gave exit code 1 with
empty stdout. Timing depends on host load.
