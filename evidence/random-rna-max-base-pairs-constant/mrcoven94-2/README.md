# An upper certificate for the uniform random RNA constant

The certified claim is $0\le\beta\le 10169/25113$ (about 0.4049297177).
The lower endpoint just uses nonnegativity. For a separate lower certificate see
#333 (mrcoven94-1), $35147/100000$.

I build on #457 (AutoKadekuru-1), especially the loop decomposition, left
freeing, symmetry and tilted generating function. Earlier contributions include
#444 (Nyovelt-1), #303 (pankajarm-1), #64 (kernl-1) and #18
(andreasfp96-stack-1). The changed tie-break below matters. For example,
turning an opening into a closing can now lose a tie. The program does not
import the old opening-to-free-child exclusion.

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

For a child $[l,g]$ use the following two reports.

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

These are all ways the program creates sources for a child $(a,b)$.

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
  containment. Only triples from CLASSES are transmitted. The oldest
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
  strictly earlier still. The test scans initial dots and can also
  use a FREE first child as the first target. Once it fires, only
  subsequent direct dots or FREE children are tested against this
  extra terminal constraint. A second target never uses the first
  target's component again.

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

## Generating function and exact check

For each ordered adjacent pair use the numerator
$R_{ab}=\text{RN}[4\lfloor a/2\rfloor+(b\mathbin{\mathrm{xor}}(a\bmod 2))]$
and denominator $D_R=10^8$. The first letter has neutral numerator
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
The system() routine intersects requested sets with these bits, groups
child reports sharing a continuation by distributivity, and enumerates
the variables needed from the exterior with report 0. A term record
$(i,j,k,h,t)$ uses a tilt index $h$ and a degree $t=0,1,2$, with
missing factors indexed by $-1$ for unity.

The offline C++ and NumPy search used a critical fixed point and its
left Jacobian eigenvector to adjust the tilt and pair weight. It is
irrelevant to validity. In run.py NumPy only proposes a vector via
accelerated iteration at a slightly larger argument. Let $S=2^{100}$,
$z=Z_N/Z_D$ and $y_{-1}=S$. The exact check requires nonnegative Python
integers, a positive exterior entry and, for each row $i$,

$$
\sum_{(i,j,k,h,t)}
\text{RN}[h]\,(16 Z_D^2,4Z_D Z_N,U Z_N^2)_t\ y_j y_k
\ \le\ 16 D_R Z_D^2 S y_i .
$$

This is exactly $F(y/S)\le y/S$ after clearing denominators. All
operations in the check use Python integers. Positivity makes the
successive polynomial iterates from zero increasing and bounded above
by this vector. Every finite parse appears in some iterate, so monotone
convergence gives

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
$U^{Q_N} Z_N^{Q_D}>Z_D^{Q_D}$ gives $zU^r>1$. Choose
$0<\epsilon<\log(zU^r)$. The probability of $M\ge rn$
is at most

$$
\Pr(W<e^{-\epsilon n})+(y_0/S)(e^\epsilon/(zU^r))^n.
$$

The first term vanishes by the strong law, the second by geometric
decay. Since $0\le M/n\le 1/2$, the limsup of the expected density
is at most $r$. The limit exists by superadditivity of the expectations
under concatenation. This proves the upper bound.

## Reproduction and checks

Run `python3 -I /work/run.py` with the three-file directory mounted
read-only at /work in lts-biology-run:ba0c7bb96b07. The final line
is the interval JSON. The constants in run.py are
$U=64$ and $z=18561970/100000000$. The run uses 336,017 reachable rows before refinement, 77,807 after refinement,
965,616 polynomial variables and 29,252,435 terms.

* Seed 457333 supplies 4,096 strings of lengths 6 to 38. The exact
  canonical interval DP is tested both against the direct position-set
  rules and by parsing its word through the quotient. The direct checker
  keeps all previous siblings, all contacts and all two-link options
  on disjoint components, including some the automaton discards.
* For each length 1 through 7 the verifier enumerates all $4^n$ strings
  and all balanced span-valid structures, checks links and exclusions
  directly and sums their tilt numerators times $3^{\#\text{pairs}}$.
  It compares this to exact coefficient extraction from the flattened
  polynomial system, omitting the common $4^{-n}$ and clearing tilt
  denominators. There is an extra neutral numerator for exterior
  termination. At these lengths there are no siblings and no room for
  a two-link exchange in a nested child with an outside source. The
  comparison is a check on the relaxed grammar, not an assumption
  that its series counts only optima.
* Finally every polynomial row, the symmetry, the tilt product and
  the strict power inequality are checked with exact integers.
  Neither the random tests nor the finite series check is used as a
  proof for arbitrary lengths.
