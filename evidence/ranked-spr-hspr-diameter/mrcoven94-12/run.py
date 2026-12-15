"""
An explicit finite enclosure for the HSPR diameter. Proof of the recurrences
implemented below. The integer computation uses no input tables. The lemmas
are mathematical arguments for review, not a formalization in a proof assistant.

1. A labelled counterexample and the lower endpoint

Use consecutive internal identifiers 0,...,n-2 in descending rank, followed
by leaves in label order. The following decoder defines even the unexpanded
pair uniquely. Start with the root alone on a clockwise circle, read from
the root, with two child slots in each tree. Repeat t rounds. For every site
a with slots at the start of the round, in reading order, insert a new point
immediately after a. Give it target parent a and source parent the next
open site clockwise after a, wrapping around (possibly a itself). Use the
next identifier for each insertion. The first t-2 rounds create internal
points with two new slots per tree, the last two create leaves. Each old
open site spends one slot on each side per round. Thus the double and single
counts change from (d,s) to (d+s,d) on internal rounds and (0,d) on a leaf
round. All parents are older. The recurrences in witness count every edge
and give n=F[t+1] leaves with no vacancies.

Write C(u,v) for strict precedence in the final circular list cut at the
root. Score a tree by summing C(child,parent). An insertion in a nonwrapping
gap contributes one to source minus target, the unique wrapping gap zero.
Subsequent insertions preserve these comparisons. This gives 2n-2-t.

At rank v a horizontal move promotes one child x to h, the parent of v,
and grafts the other beside y with parent b, where y is below v and b
above v. Parents of x,v,y become h,b,v. These are precisely the nontrivial
moves by suppression and subdivision. At the root there is no change.
The score drop is B(x,v,h)-B(y,v,b) where
B(i,j,k)=C(i,j)+C(j,k)-C(i,k) is zero or one by transitivity.
This proves the lower bound for arbitrary paths without a sorting theorem.
The upper bound below applies to ALL pairs, not only to this example.

A limit of the round method: if an internal vertex can give at
most one child per round, then a subtree with r rounds left has
at most F[r+1] leaves. For r=0,1 it must be a leaf. Otherwise its
children have at most r-1 and r-2 rounds left, giving the claim by
induction. Consequently one fewer round under this rule cannot
give the required n. This does not rule out other lower bounds.

2. A graph for an arbitrary pair

Use actual ranks in the rest of the proof. Give each nonroot rank i a
source vertex S_i and target vertex T_i. Follow source edges downwards and
target edges upwards, splicing like leaves to single S-to-T arcs. Include
one cross arc T_i to S_i. Use a common vertex for both roots. This balanced
directed multigraph D has 2n-3 vertices, all with two arcs in each direction
(counting a loop both ways). Arcs are distinguished. Write d=2n-distance.

Let K be the maximum number of arc-disjoint directed cycles. They exhaust
the arcs since a nonempty balanced remainder contains a cycle (follow
unused arcs to a repetition). Thus K>=2. Deleting the root leaves at least
K-2 cycles. Replace its incidences by ports. Pair incoming and outgoing
arcs locally along the cycles, completing the pairings arbitrarily.

At the youngest rank r, pairings can be bypassed by aligning the cherries
and contracting. Each active leaf is a record (source parent,target parent).
Names H,K' denote the parents of r. With disjoint cherries write (r,D),
(r,A),(B,r),(E,r), in the order dictated by the pairings. The bypasses
are (H,D),(B,A),(E,K'). Promote the first and then second source leaf,
grafting at the first and then second target leaf. With one common child
and records (r,A),(B,r) the bypasses (H,A),(B,K') take one move. These
include the case where the shared child closes a cycle with the cross.
The alternative (H,K'),(B,A) takes two moves, promoting the common child
first and grafting it back second. Identical cherries contract directly
to (H,K'). A cycle wholly removed needs the cross, so at most one closes
here and in that event at most one move was needed. An aligned contracted
leaf can always be lifted as a whole subtree. This proves
    distance <= 2(n-2)-(K-2),  hence K <= d-2.
The same bypasses work with prescribed pieces of trails. Slot identities
can always be assigned to the realized records, even with equal parents.
The target labels stay fixed. The active leaves retain their
target slots and the contracted rank takes its own target slot.

3. Explicit bound on the number of arcs needed to break all cycles

Here is a derivation specialized to balanced graphs with indegree at most
two. It uses the spine and linkage comparison method of Galby, Sharma and
van der Steenhoven, with a direct small-cut construction in place of a
width theorem. We give details because the constants matter.

Assume d<=k+2, hence K<=k. A piece is a nonempty set of nonroot
vertices, retaining arcs between them or cutting some, with all missing
incidences made into ports. Use only acyclic pieces with at most k
inputs (and equally many outputs). Include singletons with all arcs cut.
A wire directly between ports can also be allowed: interpret this as
cutting out a short open segment of an arc, subdividing as necessary.
For the minimum below we need only pieces with no direct wires.

Contract such a piece to a hub, deleting its retained internal arcs.
Cut arcs with both ends there become hub loops. Let a be the MINIMUM,
over these pieces, of the packing number away from the hub, and
choose a minimizing piece with c inputs. Thus 0<=a<=K. Two consequences:

(I) For ANY piece, remove a disjoint directed cycles in the exterior.
Decompose what remains outside into output-to-input paths and cycles,
by balancing (a cut arc can be a path by itself). Close the piece by
that bijection. Its packing is at most k-a since every closed trail
lifts through those paths, avoiding the a cycles. Use pieces without
direct wires here, dropping any such wires first.

(II) For the minimizing piece the whole graph has a feedback arc set
of size at most k+(2u-1)m whenever a<=u and u>=1, with m specified
below. Indeed it suffices to cut the c incoming arcs of the piece
and kill cycles away from the hub. For a=0 just k cuts suffice.
Work in the connected balanced contracted graph, subdividing every
arc once to avoid loops. Subdivision preserves packing and a deletion
can be transferred back. The hub has degree c each way, all other
degrees are at most two each way.

Set q=u+1, p=ceil(7q/4), L=2X, m=k+2pL+L+4, where X is any positive
integer passing the loss test in exterior_feedback. In this section
we write X0 for this integer, reserving X for a vertex set.

Throughout we use the elementary unit-flow rule. Augment a family of
paths by following a source-to-sink path in unused forward and used
backward arcs, cancelling reverse uses. Discard cycles and decompose the
integral result into paths by following positive flow. If no augmentation
exists, the reachable set has all outgoing arcs used and no incoming flow,
so its cut equals the flow value. Parallel unit arcs implement capacities.
In a balanced graph, removing paths leaves a reverse flow of equal value
by the balances, after discarding cycles.

Suppose the exterior needs more than (2u-1)m cuts. Choose a subgraph
J of the exterior needing more than (2j-1)m cuts for its own positive
packing number j, minimizing j. Keep m fixed.

After deleting any <=m arcs, J has a strongly connected component still
packing j cycles. Otherwise the cyclic components have packing numbers
j_i<j summing to at most j. If there are two or more, the sum of their
feedback bounds is at most (2j-2)m, and this also holds for one smaller
component or none. Adding the deleted arcs contradicts the choice of J.

For a set X let b(X) count outgoing arcs in the full subdivided graph,
also the incoming count. For b(X)<=m exactly one side of the cut contains
a strongly connected subgraph of J packing j cycles. Delete outgoing arcs
to see existence. Two disjoint such sets are impossible. Call the opposite
side small. No family of small sets with sum of b at most m covers all
vertices, by deleting all their outgoing cuts at once. Subsets of small
sets of admissible boundary are small. Singletons are small.

Construct a small X, with b=b(X), such that every strictly larger small
set has larger b. Start with X empty. Maintain a directed spine in X with
free incoming and outgoing trails ending at all its boundary incidences,
one per arc of the cut. The spine edges themselves may be trails. All
trails are arc-disjoint and stay inside X except for the final cut arcs.
Initially choose the hub v. Subsequently take v outside X at the end
of an outgoing trail of the last spine vertex. For b<=k+2pL+1 the set
X plus v is small since deleting arcs out of X and v costs at most
b+2 (at most k initially) and confines a surviving strong subgraph
packing j cycles to the complement. Choose a small superset Y of this
union minimizing b(Y), breaking ties by maximal inclusion.

Then b'=b(Y)>b, and b'<=b+1 after the initial step since at least one
arc joins X to v. Initially 1<=b'<=c by connectedness.

Contract X and the complement of Y separately to s and t, omitting s
if X is empty. Every cut separating s from t has capacity >=b and
every cut separating both s,v from t has capacity >=b', by smallness
of subsets of Y. Send b units from s and b'-b from v to t using a
supersource with these capacities (the two cut tests suffice). Delete loops created by contraction. All arcs
out of s and into t are used. The reverse residual flow connects t to
s and v, using all incoming arcs of s. Thus the old trails extend through
the annulus Y minus X to the new cut, with b'-b extra trails each way
at v. For the chosen outgoing trail stop at v on the arc from s to v
and let its continuation be a further outgoing trail there. This gives
the next spine edge. At each noninitial v the incoming spine edge,
one additional incoming trail and two outgoing trails exhaust its degree.
Replace X by Y. This proves the invariant without requiring any external
linkage result.

Grow 2pL+2 vertices after the hub, so b<=k+2pL+2. Use only this
nonhub portion as spine, with an extra vertex at each end. Its middle 2pL
vertices have one spare trail in each direction. For any two disjoint
equal groups A,B among them, of size a<=L, the outgoing trails of A can be
joined to the incoming trails of B by a linkage of a arc-disjoint paths
outside X. Indeed, use these a outgoing and a incoming cut arcs as
separate source and sink connections. A deficient cut partitions the
exterior into Y,Z on the source and sink sides. If u source arcs end in
Z, v sink arcs start in Y and e arcs go from Y to Z, then u+v+e<a.
Thus b(Y)<=e+b-a+v<b, and b(Z)<=e+b-a+u<b by counting incoming arcs.
Maximality of X implies both Y and Z are small (if Y is large, X union Z
is small with smaller boundary, impossible even if Z is empty, and
similarly for Z).
Deleting the b arcs out of X and e arcs from Y to Z suffices to confine
each strongly connected component to one of the three small sets. This
costs <=b+L<=m and contradicts the choice of J.

Pair the arcs along the immersed spine and trails at intermediate visits,
splitting such visits into separate degree-two vertices. Pair remaining
arcs bijectively there. This gives a balanced graph whose cycles lift to
arc-disjoint closed trails, hence to at least as many cycles. Retain the
actual spine vertices, the hub and the exterior unchanged. The
nonhub spine and the spare trails at its middle vertices avoid
the hub: at the first step all constructed trails start or end
there (use simple flow paths), and extensions stay in new annuli.
Other intermediate visits to the hub, if any on unused arcs, just
leave unsplit. All subsequent routings avoid the hub. Split the middle
vertices into p consecutive groups of 2L, with a linkage from each last
half to its first, avoiding the spine. Linkages may overlap each other.

Comparison lemma. In a balanced graph as above with packing away
from the hub <=t, fix a linkage R of X0 paths and a second linkage
Q of l paths, X0<=l<=L, both avoiding the hub. The four terminal
sets are disjoint with indegree one. Keep R and reroute Q between
its sets, allowing a new bijection but still avoiding the hub.
Put Z=k+t and M=t*(t-1+2*k)/2. We claim at most
    X0 + Z*L + (Z-1)*M + Z*(Z-1)/2
pairs of paths, one from each linkage, need share any arc.
In all the following splits leave the hub alone.

Split vertices with two inputs into pairs of one-input vertices as
long as Q remains possible and the routing of R is preserved. A split
preserves balance and cannot raise the packing number. Arcs and overlaps
lift directly, erasing any cycles on lifting if needed. Take any full Q after these splits, using simple paths.
Every unsplit nonhub two-input vertex carries exactly one Q path. With zero or
two we could pair according to R and continue the Q flow, permuting tails
and deleting cycles if necessary. At such a vertex R must force the
opposite pairing from Q, or splitting would again be possible.

Every arc of Q is indispensable for a full flow. The initial arcs are
forced by degree one. If an incoming arc is forced but the following
outgoing one can be avoided, the alternative full flow must pair that
incoming arc to the other outgoing arc, so splitting according to R
would be possible. This proves the assertion by induction. In particular
there is no hub-free directed path of unused arcs bypassing a nonempty segment of
a Q path, since rerouting and cancelling cycles would avoid its arcs.

Color Q arcs red and all others blue. Decompose into a maximum number
z<=Z of cycles (exactly c visit the hub), minimizing the number
of nonhub vertices at which both cycles change color. Each pair has
at most one such switch. At two, exchange the segments between them,
getting two closed trails and removing both switches. The trails must
be simple by maximality. Two hub cycles cannot switch even once since
we can exchange also at the all-blue hub. Thus there are at most M
switches in total. Each pair visits its common vertices in the same
circular order. Otherwise a reversed triple gives three disjoint closed
trails by joining opposite segments, replacing two cycles.

On cycle i let a_i count Q terminals and w_i switches. There are
a_i+w_i color changes. Between successive common NONHUB vertices of
i,j the total number of changes strictly inside the two segments is
even, since the colors differ at both ends. Zero is impossible unless
the blue segment contains the hub, as it would bypass a red segment
of Q. To avoid this exception, count only gaps not passing the hub.
For pairs with at least two common nonhub vertices this loses at most
one gap: if both cycles visit the hub, their gaps containing it agree
by circular order. Pairs with just one common nonhub vertex cost at
most one without using any changes. Thus the number of two-input
vertices outside the hub is at most
    (z-1)(l+M) + z(z-1)/2.
Count red runs along R. Each begins at the start of a path, a Q
source, or the unique red outgoing arc at a nonhub two-input vertex.
Each run belongs to one Q path. This proves the comparison including the
term Z(Z-1)/2 for hub gaps, also after lifting, since erasing
cycles adds no overlaps.

Use the first surviving group repeatedly. Replace the remaining spine
by a single temporary arc between its ends, leaving all current terminals
strictly interior before removal of the spine, hence of indegree one
afterwards. Take L/2 paths of the first linkage as R. Compare separately
to all other surviving linkages, discarding at most one path per linkage
that uses the temporary arc after rerouting. After i cycles have been removed the
packing away from the hub is at most t=u-i since a circuit using the temporary
arc lifts along the spine. For t=0 the surviving linkage already
closes a further cycle in the original graph, a contradiction.
By averaging, some R path costs at most
 (p-1-i)(2X0+Z*L+(Z-1)*M+Z*(Z-1)/2)/X0
other paths, including temporary arc losses.
In the original graph this path closes with its own spine segment.
Remove that cycle, keeping the graph balanced. Keep a suffix of the
spine starting just before the next group (retain a buffer by subdividing
intergroup arcs once if necessary). The retained linkages avoid this
spine and the removed cycle. Drop groups with fewer than L/2 paths.
The sum of these bounds for 0<=i<u is at most (p-q)X0 by
exterior_feedback. Thus at most p-q
extra groups can ever drop, since each has lost more than X0 paths.
We obtain q cycles avoiding the hub, impossible.

4. Counting the schedule

Apply the following to any acyclic arrangement of gates on H strands
with ends joined by a bijection, giving a balanced graph of maximum
packing z. Choose a maximum cycle decomposition (it covers all arcs)
and follow those pairings through the gates to name the strands by
their input ends. Reading gates in topological order gives optional
exchanges of two strands. Rejoining cut ends initially gives a
permutation with z cycles. Call those cycles colors. A pair of strands
is available in an interval if a subsequence realizes exactly their
transposition. This cannot happen within one color, since that would
split the color and give z+1 closed trails, each containing a cycle.

Disjoint intervals allow independent choices of one available pair
in each. Equivalently, along each color circle list its strands in
permutation order, with chosen contacts on each strand in time order.
Join each contact to its mate by switching the two continuations.
This gives the same final circuit count as the subsequences, by
composition of the token permutations. Thus three contacts between
two colors cannot occur in opposite cyclic orders. Switching just
those three would replace the two circles by three, each following
one segment of each circle.

4a. Initial intervals for single strands

For each root strand r separately, write N(X) for the strands v
with (r,v) available in X. End a block as soon as N contains two
members of one color. Restart immediately after that gate. In each
completed block set aside its last gate. In what remains, including
the unfinished block, |N|<=z-1. We bound the TOTAL number of completed
blocks over all r, even though the partitions can overlap.

Assign each completion one offending color. Fix colors R,S distinct.
For each r of R list all its completions assigned S in time order. Choose one of the two options in each so
that consecutive choices are different. These intervals are disjoint
within the row for r. Thus the chosen strands of S occur in circular
order, by the three-contact restriction applied to any triple in
that row. More precisely their contact positions must have that cyclic
order since the positions on r do. There cannot even be a repeated
strand at nonconsecutive times: a triple s,t,s with t different
has the two s positions in chronological order on their single S
strand, hence the opposite cyclic order to the three on r. Thus all
chosen strands are distinct and in circular order.

Trim four entries at the start and two at the end, keeping nothing
for lengths <=6. For the longer rows the closed circular arcs from
the fifth to the third-last are disjoint, regarding each S strand as
one point. To prove this, denote one row by a_1,...,a_m. At most two
entries of any other row lie strictly on the forward arc from a_2
to a_(m-1). Indeed each such entry's time interval must meet BOTH
of the first two intervals or BOTH of the last two. Otherwise select
a disjoint one of each. The foreign contact lies between them on S
but outside them on R, a forbidden triple. Only one interval in the
other row can meet both members of a given disjoint ordered pair,
as it spans their gap. Now if two trimmed arcs met, lift their lists
to the real line modulo the circumference, aligning the meeting point.
Suppose a_2 is no later than the other row's second entry. Then the
other row's third through fifth entries are strictly after a_2 and
at or before the meeting point, strictly before a_(m-1), impossible.

Writing h_R for the number of strands of color R, there are at most
6h_R+h_S completions for R,S. Summing gives <=7(z-1)H. Alternatively
S must have at least two strands. There are at most H-z such colors
with at most 2(H-z) strands altogether. Each row assigned S has
length at most h_S by distinctness. Thus the total is also at most
2H(H-z). Add H unfinished blocks in either case.

4b. Covering the gates incident to r inside a remaining interval X

Use increasing (nonstrict) prices E(c) for a terminal interval whose
undirected gate component of r has at most c strands. Take that entire
component, ignoring all other gates. Each participating strand visits
one consecutive portion of itself. Cutting other incidences to ports
gives an acyclic piece with at most c inputs and outputs. If isolated
take nothing, still pricing the interval. Marks are single gate times
discarded in this partition. We count terminal intervals INCLUDING
empty ones, with at most one fewer marks than intervals. Indeed each
split at m marks gives m+1 runs. Price unused runs too.

Let T(b) bound total terminal prices for |N(X)|<=b. Take T(0)=E(0)
and T(1)=3E(2). In the latter case mark the first possible finish
and last possible start of the only pair (r,x), if available.
In any remaining run containing a gate on r there are copies of (r,x)
on both sides. A gate (x,y) with y outside {r,x} would by conjugation
give (r,y) in X. This gives at most three runs of component size <=2.

Let b>=2. Take the shortest prefix and shortest suffix with at least
b-1 neighbours each. If either is unavailable, use T(b-2). Remove the
last position of that prefix and the first of that suffix as marks.
The exterior tails cost at most 2T(b-2). If the prefix and suffix overlap,
use just the prefix mark and the two tails, since the remaining right
tail then also has at most b-2 neighbours. Otherwise call the interior
M. Pad N(X) to b with isolated dummy strands if needed. All but at
most one neighbour have a copy of their exchange with r before M,
and likewise after M. Call the possible exceptions x before and y
after. They can coincide.

Inside M mark the first finish for (r,x) in the whole X if there,
and the last start for (r,y) if there. In each of the at most three
runs call a neighbour stable if its exchange with r can be made on
both sides within X. At most two are unstable. If x still lacks a
left copy, (r,x) cannot be realized even in the prefix through that
run. The analogous suffix assertion holds for y. Let U consist of r
and the stable neighbours. Every available pair in the run joining U
to outside U goes to an unstable neighbour, since conjugation by
the two outside copies for its U endpoint would otherwise enlarge N(X).

An optional refinement uses 1<=l<b. In the portion of M before x's
first finish (all M if no finish yet), take the shortest suffix with
at least b-l neighbours. Remove this suffix, taking its
first gate as a mark and T(b-l-1) for the rest. If no such suffix exists,
remove the entire portion for T(b-l-1). Dually remove the shortest
prefix after y's last start, with the same convention. Do this only
for existing exceptions. Removed intervals can overlap or contain
one of the two marks. Pay for their union by restricting one to the
uncovered part. For two overlapping intervals with neither containing
the other this is an interval. In case of containment keep only the
larger. In applying
these charges take subintervals of the charged tails as necessary.
Each original run retains at most one subinterval since the first removal
takes a suffix of the portion before the x mark, and the other a
prefix of the portion after the y mark.

In a retained run where x lacks a left copy, at most l-1 stable u
can have (u,x) available. Indeed the removed suffix to its right
has at least b-l neighbours and cannot include x among them. Any
stable u included there would give (r,x) before its first finish
by using (r,u) before M, then (u,x), then (r,u) in that suffix. Direct
(r,x) is impossible too. Here u has a copy before M since the only possible exception on
that side is x itself. The dual applies to y. Thus with j unstable
neighbours there are at most j(l-1) available crossing pairs from U.
Without refinement use the bound jb, since |U|<=b for j positive.

Here is the improved count. Group direct gates from a stable u to
an unstable x lacking a left copy by u, across ALL retained runs
with this deficiency. There are <=l-1 groups since the SAME removed
suffix works for all. Do the dual for y lacking a right copy, assigning
either applicable side if both apply. Without refinement simply allow
b per side. Mark first and last direct gates in each group. For any
unmarked occurrence the stable endpoint u has exterior copies of
(r,u) before the first and after the last occurrence, since u was
stable in both their runs. Thus in a remaining subrun containing
the occurrence, no available pair can join its unstable endpoint to
outside the b+1 strands: conjugate by the two marked gates and then
by those exterior copies.

Only one original run can have two distinct unstable neighbours,
since one must lack a left and one a right copy. For EACH group,
inside the OPEN span from its first to its last occurrence intersected
with that retained two-unstable run, also mark the first and last
gates between the unstable vertices if present. Thus in any final
subrun with a crossing occurrence from this group and a gate between
the unstable vertices, an outside gate from the other vertex would
give an available outside exchange from the touched vertex WITHIN
the group span, using those two additional marks. This is forbidden
by the preceding conjugation. Without a gate between them only
unstable vertices directly touched from the stable set matter.
Thus every final nonrecursive run has component size <=b+1.

In addition to recursive calls there are at most 2 exterior marks,
2 exception marks, 2 refinement marks and 8(l-1) group marks.
There are at most three retained intervals before the group marks,
hence <=3+8(l-1) actual nonrecursive terminal runs. Budget 5+8(l-1)
terminal prices E(b+1), padding with empty runs as needed. Indeed,
besides the recursive partitions there are at most 6+8(l-1) marks.
The two exterior calls (even on empty tails) supply at least two
terminal intervals more than their own internal marks. Thus in total
terminal count exceeds mark count. The overlap case with just one
prefix mark already has this property. Without refinement use 8b+5.
The two exterior calls use b-2 and the optional two additional
calls b-l-1. Minimize over verified alternatives and take the maximum
with T(b-1) for convenience. A boundary without a mark is allowed.
A partition with D terminal intervals has at most 2D-1 parts
including marks.

5. Acyclic pieces and the Fibonacci bound

This section and the next reconstruct the local argument of woud420
(desk 2569). Consider any acyclic piece with c<=k ports each way, allowing
direct port wires. Every topological cut has c arcs, since a vertex takes
and gives two. Suppress vertices missing their cross partner by pairing
inputs to outputs arbitrarily. There are <=2c of them since each costs
a port. The types are preserved. At an unmatched S, any internal input
is from a higher S, and dually at an unmatched T any internal output
goes to a higher T. Suppressed paths expand disjointly. The remaining
graph has complete pairs, downward S edges, upward T edges and leaves
from S to T (including port endpoints).

Process pairs from high to low rank. The unexpanded source branches
starting at inputs or already processed vertices are source slots,
and analogously for target branches from outputs. Each side partitions
the leaves. Join slots by an undirected edge per common leaf, keeping
multiplicities. A step splits one slot on each side in two. The split
slots cannot share a leaf since that would give a directed path from
S_i to T_i, closing with the cross. Components only subdivide.

Call i eligible if each of the four new slots lies in a component with
an undirected cycle after the step (parallel edges count). Add the
reverse cross S_i to T_i at these ranks. We first bound the number of
pairs if there is no simple directed cycle other than a cross and its
reverse. Contract each eligible pair. A cycle in this contraction would
lift, so take a topological order and expand eligible pairs as consecutive
T_i,S_i. The ordinary graph respects this order. Write t,s for positions
of T_i,S_i, and V,U for the source and target parent locations. Always
V<s and t<U. At eligible steps V<t<s<U.

In each tree component distinguish one leaf edge as locked. Its slots
are occupied, all other slots are free. When a tree splits keep the
old lock and in the new component lock an edge at the fresh slot.
Do this one split at a time. For tree components newly formed out of
cyclic ones choose a lock at a fresh slot after the step. Every new
lock pairs one fresh slot with an older free one, since the two splitting
slots were disjoint. Splitting an occupied slot gives two occupied slots,
one inherited and one new.

Read free source slots as + and free target slots as - in topological
order. The running height is between 0 and c, ending at zero. Indeed,
remove processed vertices, retaining slots at their locations as ends.
Delete the paths corresponding to locks through the unprocessed forests.
These are arc-disjoint since different components have distinct slots.
The remaining flow across each cut equals that height, at most c.
Tied slots at one location have the same sign.

Put f(a)=F[a+2]-1. Sum f(height before) over minus signs, equivalently
f(height after) over plus signs by balancing level crossings. The initial
value is at most W=sum(f(a),a=1..c). Passing a plus rightward across
a minus strictly reduces the sum, as does deleting a plus and a later
minus. At an eligible step bring the two splitting free signs together
as +- at t,s and replace by --++. From starting height a>=2 this loses
f(a+1)-f(a)-f(a-1)=1.

Otherwise let i,j count new locks at fresh target and source slots.
Each target lock takes an older plus before t, each source lock an older
minus after s, by the corresponding path. At least one lock is new.
If both counts are positive, move any free splitting signs to t (minus)
and s (plus), deleting the older plus and minus used by the first two
locks. Each second lock additionally deletes a fresh sign and its
opposite older partner. The sum strictly drops. If only i is positive,
move the free splitting plus and the first lock's older plus to s.
Move the splitting minus from U to t if free. In that case a crossing
is strict, since either U<s and the older plus passes it or U>s and
the minus passes the new pluses. A second lock again deletes an ordered
pair. The case with only j positive is the reverse word with signs
interchanged. These changes only lower intermediate cut heights toward
their feasible final values. Thus equality requires an occupied splitting
slot on one side and two free signs of the other side sliding without
passing an opposite sign.

Here is a tighter count of equality steps. Give each tree component a
label at birth and retain that label in all its descendants. At birth
expand its slots through the unprocessed branches down to their leaves,
ignoring crosses. These connected graphs have disjoint arcs for distinct
births by refinement of the leaf partitions. If there are a source and
b target slots in a newborn tree then it has a+b-1 leaf edges. Thus
its two forests have exactly 2(a+b-1)-a-b=a+b-2 unprocessed internal
vertices, the number of free slots at birth. Charge each equality
step to the vertex splitting its occupied slot. This belongs to a
previously born tree and no vertex is charged twice. It suffices to
count all free slots at birth. Birth after initialization requires a
new lock from a previously cyclic component, hence on a free split.

Count a plus at its height after and a minus at its height before.
First count heights below H=46. Keep permanent cuts between locations
so that in each interval all free pluses precede all free minuses.
Initially none are needed. During the sign operations above put a cut
immediately after each stationary minus passed by a rightward plus,
or immediately before each stationary plus passed by a leftward minus.
For the eligible replacement put a cut between t and s. This preserves
the assertion since every new inversion is separated. Signs sliding
past several others can be treated one at a time, crossing an entire
tied group before stopping. At eligible steps bring the plus to t and
minus to s before replacement. In the case i>0,j=0 first slide the
splitting minus if free, then the pluses, and dually for j>0,i=0.

Every label touches at most one more interval at birth than the number
of cuts its connected graph crosses, counting also slot locations.
For a cut first installed at a step, the number of LATER labels that
can cross it is at most the free height there after the step. Indeed
any arc crossing in a later birth graph is still unprocessed (or a
slot arc) now, and belongs to leaves still in cyclic components, so
cannot be on a deleted lock path. Different labels use distinct arcs.
For current births we must also account for the possibility that
their own locks cross the new cuts. Thus at a newly installed cut
count the free height plus the number of current new locks crossing
it. These locks are the only additional deleted paths that can be
in birth graphs of this step. A lock crosses exactly the cuts between
its two slot locations, since its forest path is directed.

Use a second potential of the same form with weights g(0)=0, g(1)=2,
g(2)=3, g(a)=g(a-1)+g(a-2)+a-3 for a>=3. This pays for all those
cut charges and one per new label, as follows.

* An eligible replacement with peak a pays a-3, exactly the new valley
  height. No births occur there.
* Do all ordered pair deletions after the slides. Each pays at least
  two, enough for one birth per deleted pair or two for the first pair
  when both i,j are positive. Moreover the height BEFORE deletion
  includes one unit throughout the deleted span. For the first pair
  with both i,j positive this span covers both new lock spans, which
  are disjoint since t<s. Each additional deletion covers its own
  lock span. Thus for cuts made by slides it suffices to count height
  just after the crossing, before any deletions, except for a possible
  first lock in the one-sided case.
* For a crossing with peak a, the new cut has height at most a-2,
  and g(a)-g(a-1)>=a-1. Consider i>0,j=0, the other case being dual.
  Reserve the spare unit at each crossing cut for the first lock,
  from an older plus to t. If that lock creates a new label then the
  splitting minus was free. The older plus passes it at t, which pays
  for the birth with its spare unit since the cut AFTER t is outside that
  lock span. If the splitting minus was occupied, the first lock is
  in an old tree. This argument works also for repeated cuts, paying
  only on first installation. A cut installed in an earlier step
  already accounted for this label as a later birth.

Hence the total number of intervals touched, summed at label births,
is at most c+sum(g(a),a=1..c), including at most c initial labels.
There are at most 2(H-1) low free slots per such interval at that
time since there is at most one rise and one fall through each level.

For clarity we bound the remaining, high slots separately. Clip the
height to max(0,height-H+1), so the surviving signs have level >=H
in the original word. Use the f potential on clipped heights. Its
initial budget is W(G) where G=max(0,c-H+1). Crossings and eligible
replacements at peak >=H cost at least one (extend f by zero on
negative arguments). Deletions that cover any height >=H also cost
at least one because an endpoint is high or an intervening high
level crossing is lowered. All other operations are nonincreasing. In particular all heights
at fixed topological cuts are nonincreasing over time, as each slide,
deletion and eligible replacement lowers heights or leaves them fixed.

Mark both locations t,s of every step with a strict clipped drop.
In each interval excluding these marked locations the clipped heights
are unimodal at all stages. Indeed at a marked step the only new
signs are at marked locations. Removed signs and pointwise decreases
cannot turn a retained low sign into a high one. At an unmarked step
high pluses can slide right and high minuses left, but no high
inversion can be created inside an interval. In more detail, read
each slide as adjacent crossings and motion through empty spaces or
through signs of the same type. A low crossing has no high sign on
either side of that operation. A run of like signs sliding preserves
the order of their levels, assigning them in spatial order. A high
plus and high minus in inverted order after such slides were already
in that order, and their old locations were between their new ones.
Low deletions and low eligible replacements leave the high signs
unchanged. This proves the assertion inductively.

For a new label at an unmarked step, all cuts along its new lock
span have final height below H. For deletions this was shown above.
In the remaining one-sided case the older plus slides to s past the
free minus at t. If the final height anywhere from the older plus
up to t were high, the plus sliding from that cut onward must cross
a minus at high peak since height can only rise in the spatial
word up to the first such minus (at latest t). Perform this slide after
placing the minus at t, before any second deletion. The reverse
argument handles the other side. Thus the claim includes the cut
immediately before a locked target and just after a locked source.

There are at most 4W(G) free birth slots located at marked vertices
(each location supplies two slots only once). In any one unmarked
interval at most 2c labels can reach across its two boundary cuts
by arc disjointness. For a label entirely internal with any high
free slot, its birth was unmarked since each noninitial birth touches a
fresh slot, and port slots are treated as outside the intervals.
At birth its graph crosses a cut of maximum clipped height in that
interval. Indeed a high plus precedes such a cut, and a leaf from
that slot ends at a target slot beyond the cut. A free minus between
the high plus and the cut would be a high fall before a maximum,
and a locked minus there would violate the lock-span assertion.
The dual argument applies to a high minus. Use the cut just after
or before a location as appropriate, keeping tied slots together.
Here the intervals of locations include all the cuts immediately
before, within and after them. A birth graph with slots or vertices
both inside and outside necessarily meets a boundary cut.

For each positive maximum value in an interval fix a single maximizing
cut for all stages with that value. Take one at the last such stage,
using pointwise nonincrease. At most c birth graphs can cross it.
Thus at most (G+2)c labels contribute high slots inside the interval,
at most 2G slots per label by unimodality. Initial slots at ports,
if high, are charged separately by allowing 2c extra. Altogether
the number of complete pairs is at most
 B(c)=W(c)+2(H-1)(c+sum g)+2c+4W(G)+2G(2W(G)+1)(G+2)c.

6. Paying for reversed crosses

For each disjoint piece of c inputs exceeding 2B(c)+2c vertices choose a nontrivial
simple cycle in its reduced augmented graph minimizing reversed crosses.
There is at least one. A selected (reversed) rank i uses both parent arcs
on the cycle. We will arrange two common children there, so contraction
realizes that parent-to-parent passage for free.

At each selected i either S_i cannot reach another cycle vertex in the
ordinary graph or no other cycle vertex reaches T_i there. For one
reversal this follows from acyclicity. For several, follow a putative
path from S_i to its first other cycle vertex. It cannot hit the incoming
ordinary stretch by acyclicity. A shortcut skipping any other reversal
contradicts minimality (it is nontrivial, entering S_i from its parent).
So the hit is on the stretch ending at the next selected S_j, giving
ordinary reachability S_i to S_j. Dually a last hit before T_i gives
reachability from the preceding selected T_p to T_i. Together these
paths and the original cross at i bypass that reversal from T_p to S_j.
They give a nontrivial cycle with fewer reversals, even if p=j, since
the shortcut passes through both copies at i. More explicitly, take the
last departure on the previous stretch and first arrival on the next,
with interiors off the cycle. For two reversals the two stretches are
still distinct. The joined ordinary path cannot repeat by acyclicity.

Choose the source side in the first case and target side otherwise.
For a source choice request one path from each child branch down to a
leaf and up to a distinct lower T vertex, reserving its cross as a stop.
For a target choice reverse directions and exchange the forests. The
source routes have disjoint leaf sets, since nesting would reach a
cycle vertex. The same holds for target routes. Opposite families
cannot intersect or conflict at a reserved cross, since this gives an
ordinary path from a chosen S to a chosen T on the cycle. For the same
rank this would violate acyclicity. These paths avoid the rest of the
cycle by the side choice.

Here is why the requested stops exist. For the source family examine
the slot graphs just after each requested split in increasing rank order,
so slots coarsen. For an unassigned request take its cyclic component
and assign all still unassigned routes meeting it. Each such request
contains a whole source slot there by refinement. Choose one per request.
Orient an undirected cycle cyclically and a spanning forest toward it,
orienting remaining edges arbitrarily. Pick one outgoing leaf at each
chosen source slot. Every target slot has an outgoing edge and so has
an unpicked leaf. Within each target branch route picked leaves up,
stopping one at every merge receiving any, passing one on if two arrive.
Only an entirely picked branch can pass one out at its top, by induction.
So all stop at distinct lower ranks. Freeze these target branches.
Later assignments cannot use their leaves since all intersecting routes
were served. At coarser steps treat frozen branches as unpicked, so no
arc or stop inside is reused. This proves the routing assertion, including
the dual. Two paths meeting at a merge use different outputs, one taking
the cross. Expand suppressed paths back to the original graph. Suppressed
vertices use ordinary parent/child continuations, never their missing
cross. Cuts leave the prescriptions of different pieces arc-disjoint.

Now work up from the lowest rank, contracting as in section 2. Keep the
cycle, its planned reverse passages, and the routes as prescriptions. At each stop complete its path to a path from the selected S_i
to T_i with all intermediate ranks below i, using one current leaf and
otherwise forest edges in the current contracted graph. Bypassed paths
become distinct active leaf records. No other prescription uses the far
side of a reserved cross. At an ordinary rank use any bijections extending
the prescriptions. At a stop r on the source family's route, its arrival
at T_r is by an unshared record (B,r) since all lower merges have been bypassed,
and a passage from S_r to T_r inside the original request would contradict
acyclicity in the reduced piece. A suppressed vertex cannot be the stop.
The arrival still has its prescribed source branch, possibly contracted.

From an unused child incidence of T_i trace backwards through the
target forest, following free incidences. Such an incidence exists since
there are two routes and each earlier completion took just one.
At each higher-than-r vertex reached via a free parent edge, at most
one child is reserved, for the cross. A different selected vertex cannot
be entered this way since its parent edge is prescribed. The descent
stays below i. If it reaches the output of T_r, send (B,r) along that
output, releasing its stop. Otherwise it reaches a free record (U,W').
If U=r, simply send the arrival through the cross and this record.
Otherwise use the cross and exchange the target end of its bypass with
that of (U,W'), giving (B,W') and completing along the free suffix.
This does not disturb other routes since the cross continuation was
free. The target-family construction exchanges the source end instead.
In the one-shared-child case an isolated cross loop cannot be prescribed
since the cross is reserved. Both through routes are supported by the
exchange check in local_checks. Concretely the trials test both ordinary
one-shared-child bypasses and every exchange with an outside record on
a bypass touching an unshared child. With disjoint cherries they test
the middle bypass in all four orders. These are all cases, since the
stop requires an unshared child. They cost at most three moves, one extra.
The test symbols distinguish slots even when their parent ranks coincide.
All tested grafts are at outside active leaves, whose edges span r.

Thus by induction a selected rank has two shared children when reached,
and its free contraction pays for both possible extra moves. Each chosen
cycle still saves one further move. Its largest rank cannot be selected
because a reversed passage has higher parents on the cycle. Its last
remaining passage therefore closes using an ordinary cross and shared
leaf. This rank cannot be a stop as that would reserve the same cross.
Distinct closures need distinct crosses. This proves a saving of at least
one per disjoint oversized piece relative to 2(n-2), even if some other
cross partners were separated by the cuts.

7. Counting with multiplicities and closing pieces

Take a maximal collection of vertex-disjoint nonroot acyclic pieces
with c<=k inputs and exactly A(c)=2B(c)+2c+1 vertices. We need no
direct port wires in this selection. By Section 6 there are at most
d-4<=k-2 of them. After setting these vertices and the graph root
aside every remaining acyclic piece with c<=k inputs has fewer
than A(c) vertices. Otherwise take a topological prefix of A(c)
vertices, dropping direct wires. This uses c'<=c inputs. If needed
repeat with A(c') until the count stabilizes, contradicting maximality.

Here is the general schedule estimate. Suppose H<=h strands close
with maximum packing z<=k and all gate components considered are
pieces of the remaining graph (including after further cuts).
Let C(c) bound the size of each such piece for c<=k, increasing
nonstrictly. Take a multiplicity threshold D<=k and prices
    P = 2*h*A(D)*D,   E(c) = C(c)+P+1
with C(0)=0. If there are at most J initial blocks, the total
number of gates is at most floor(J*T(z-1)/D).

Indeed sum all terminal prices. Each strand's partition of the
entire time line, including the completion marks, has at most
twice as many parts as terminal intervals, because each completed
block has at least one terminal interval. Refine all these time
partitions together. With N terminal intervals summed over strands
there are at most 2N common parts (sum their boundary counts plus
one, omitting empty intervals). A part containing a mark is a
singleton. In any other part each connected component on >=D
strands is counted at least D times: for EACH participating strand
its own terminal component contains the entire common component.
The C charges pay for all these incidences, since components in
different common parts have disjoint gate times. Components on
fewer than D strands cost together at most h*A(D) per part, also
enough for a singleton. The P charges therefore pay D times this
exceptional cost. This proves the estimate.

First use the estimate INSIDE any remaining piece on c<=k strands,
closed as in (I). Any component in a time interval after choosing a
maximum decomposition is still a piece: each participating wire is
cut once at each end, and any gates sharing a wire within that
interval are in the same component. Closing edges are cut open
again before taking the schedule. Use h=k, C(c)=A(c) for positive c,
and J=k+2k(k-z) by 4a. Maximizing the estimate for
1<=z<=k-a gives a uniform cap on all remaining pieces. If k=a
no such nonempty piece can exist, since a closed nonempty balanced
graph packs at least one cycle.

Now cut D (the original graph of Section 2) by (II), also cutting
at the boundaries of the selected pieces and the graph root. More
precisely, first cut feedback arcs, reading the maximum decomposition
of Section 2 on the resulting strands. Delete the selected vertices
and root, retaining the original pairings there for reconnecting
the remaining strands. Each excised run on an original strand starts
at its beginning or at an incoming boundary to an excised piece or
root, except that an excision starting at the strand beginning does
not increase its number of remaining fragments. Thus at most
k*(k-2)+2 extra strands are needed. Equivalently each remaining
strand starts at a feedback cut or an outgoing boundary. Drop empty
strands. The resulting schedule is still maximally paired: any
increase in circuits would persist on reinserting the fixed routes,
with circuits wholly omitted added back. Thus z<=K<=k. For zero
strands the estimate is immediate. Apply the estimate with the
minimum of A(c) and the inner cap, and J=(7(k-1)+2)h (allowing
an extra h). Add one for the root and (k-2)A(k) for the selection.

The verifier covers the entire integer range 0<=a<=k in bands.
It uses the lower end for (I), the upper end for (II), with no
monotonicity assumption about computed feedback sizes. In every
case the total is strictly less than 2n-3, contradicting d<=k+2.

"""
if not __debug__:
    raise SystemExit(1)

import json
from itertools import permutations


def fibonacci(limit):
    seq = [0, 1]
    while len(seq) <= limit:
        seq.append(seq[-1] + seq[-2])
    return seq


def witness(t, F):
    # Internal identifiers start at zero, root first. An open site has
    # one or two slots in EACH tree. At each round the final gap wraps.
    double, single = 1, 0
    vertices = 1
    gap = 0
    for level in range(3, t+1):
        new = double + single
        vertices += new
        gap += new-1
        double, single = new, double
        assert double == F[level-1] and single == F[level-2]
        assert 2*double+single == vertices+1 == F[level+1]
    leaves = vertices+1
    for size in (double+single, double):
        gap += size-1
    assert leaves == double+single+double
    assert gap == 2*leaves-2-t and gap > 3*(leaves-2)//2
    return leaves, gap


def expand(t, F):
    # Direct independent small decodings of the round convention.
    n, gap = witness(t, F) if t >= 8 else (F[t+1], 2*F[t+1]-2-t)
    sites = [0]
    slots = {0: 2}
    order = [0]
    s, q = [-1], [-1]
    for phase in range(1, t+1):
        after = {}
        nxt = []
        for i, a in enumerate(sites):
            b = sites[(i+1) % len(sites)]
            v = len(s)
            after[a] = v
            q.append(a)
            s.append(b)
            slots[a] -= 1
            if slots[a]:
                nxt.append(a)
            if phase <= t-2:
                assert v < n-1
                slots[v] = 2
                nxt.append(v)
        order = [u for a in order for u in ((a, after[a]) if a in after else (a,))]
        sites = nxt
    assert not sites and sorted(order) == list(range(2*n-1))
    z = {x: i for i, x in enumerate(order)}

    def score(p):
        deg = [0]*(n-1)
        total = 0
        for x in range(1, 2*n-1):
            assert 0 <= p[x] < min(x, n-1)
            deg[p[x]] += 1
            total += z[x] < z[p[x]]
        assert all(a == 2 for a in deg)
        return total
    assert score(s)-score(q) == gap
    return tuple(s[1:]), tuple(q[1:])


def local_checks():
    # Circular score drop, including a possible equality of upper parents.
    for x, v, h, y, k in permutations(range(5)):
        for b in (k, h):
            drop = ((x < v)+(v < h)+(y < b)
                    -(x < h)-(v < b)-(y < v))
            assert -1 <= drop <= 1

    # Symbols for source and target parent slots are distinct even at
    # parallel incidences.  Test the bypass and the extra stop exchange.
    def trial(p, q, cost, records):
        def visit(u, left):
            if {x for x in u if u[x] == 'r'} == {x for x in q if q[x] == 'r'}:
                a = [(u[x], q[x]) for x in q if q[x] != 'r']
                a.append((u['r'], 'K'))
                if sorted(a) == sorted(records):
                    return True
            if not left:
                return False
            for x in q:
                if u[x] != 'r':
                    continue
                for y in q:
                    if u[y] == 'r':
                        continue
                    w = u.copy()
                    w[x], w['r'], w[y] = u['r'], u[y], 'r'
                    if visit(w, left-1):
                        return True
            return False
        assert visit(dict(p, r='H'), cost)

    trial(dict(x='r', y='r'), dict(x='r', y='r'), 0, [('H','K')])
    for shared in (False, True):
        if shared:
            p = dict(x='r', l='r', y='B')
            q = dict(x='A', l='r', y='r')
            moves = [(1, [('H','A'), ('B','K')]), (2, [('H','K'), ('B','A')])]
        else:
            p = dict(x='r', y='r', a='B', b='E')
            q = dict(x='A', y='D', a='r', b='r')
            moves = [(2, [('H',d), (b,a), (e,'K')])
                     for a,d in permutations('AD') for b,e in permutations('BE')]
        for cost, pairs in moves:
            trial(p, q, cost, pairs)
            for i, (u, w) in enumerate(pairs):
                if not shared and (u == 'H' or w == 'K'):
                    continue
                if (u,w) == ('H','K'):
                    continue
                trial(dict(p, z='U'), dict(q, z='W'), 3,
                      pairs[:i]+pairs[i+1:]+[(u,'W'), ('U',w)])

    # Two paths at a switch can be exchanged, and the elementary
    # conjugation used in the temporal partition fixes the middle one.
    seq = [0, 1, 2]
    for a,b in ((0,1), (1,2), (0,1)):
        seq[a], seq[b] = seq[b], seq[a]
    assert seq == [2,1,0]




def census():
    # Independent sanity check using the published rank convention.
    # Here leaves are 0..n-1 and internal IDs increase with rank.
    for n, expected, shapes, diameter in (
        (2, 1, 1, 0), (3, 3, 1, 1), (4, 18, 2, 3),
        (5, 180, 5, 4), (6, 2700, 16, 6), (7, 56700, 61, 7)
    ):
        root = 2*n-2
        states = []
        parents = bytearray(root)

        def build(active, r):
            if r == root:
                x, y = active
                parents[x] = parents[y] = r
                states.append(bytes(parents))
                return
            for i, x in enumerate(active):
                for j in range(i+1, len(active)):
                    parents[x] = parents[active[j]] = r
                    build(active[:i]+active[i+1:j]+active[j+1:]+[r], r+1)
        build(list(range(n)), n)
        index = {p: i for i, p in enumerate(states)}
        assert len(index) == len(states) == expected
        graph = []
        sources = []
        for i, p in enumerate(states):
            if list(p[:n]) == sorted(p[:n]):
                sources.append(i)
            adj = []
            w = bytearray(p)
            for v in range(n, root):
                children = [x for x in range(v) if p[x] == v]
                assert len(children) == 2
                for y in range(v):
                    if p[y] > v:
                        for x in children:
                            w[x], w[v], w[y] = p[v], p[y], v
                            adj.append(index[bytes(w)])
                            w[x], w[v], w[y] = v, p[v], p[y]
            assert len(set(adj)) == len(adj) == (n-1)*(n-2)
            graph.append(adj)
        assert len(sources) == shapes
        high = 0
        for i in sources:
            dist = bytearray(expected)
            dist[i] = 1
            queue = [i]
            for u in queue:
                for v in graph[u]:
                    if not dist[v]:
                        dist[v] = dist[u]+1
                        queue.append(v)
            assert len(queue) == expected
            high = max(high, dist[queue[-1]]-1)
        assert high == diameter

def exterior_feedback(k,u):
    if not u:
        return k
    q=u+1
    p=(7*q+3)//4
    # Sum the linear and constant parts of the loss numerator.
    linear=constant=0
    for i in range(u):
        t=u-i
        Z=k+t
        M=t*(t-1)//2+t*k
        assert 2*M==t*(t-1+2*k)
        linear+=(p-1-i)*2*(Z+1)
        constant+=(p-1-i)*((Z-1)*M+Z*(Z-1)//2)
    def ok(x):
        return linear*x+constant <= (p-q)*x*x
    x=1
    while not ok(x):
        x*=2
    low=0
    while x-low>1:
        mid=(low+x)//2
        if ok(mid):
            x=mid
        else:
            low=mid
    L=2*x
    loss=0
    for i in range(u):
        t=u-i
        z=k+t
        changes=t*(t-1+2*k)//2
        hits=(z-1)*(L+changes)+z*(z-1)//2
        loss+=(p-1-i)*(x+L+hits+x)
    assert loss==linear*x+constant <= (p-q)*x*x
    m=k+2*p*L+L+4
    return k+(2*u-1)*m

def budget(limit, F):
    # Three free-slot potentials. Check the elementary operations on
    # every possible level. Sorting the costs uses integers throughout.
    H = 46
    f = [F[i+2]-1 for i in range(limit+1)]
    g = [0, 2, 3]
    for i in range(3,limit+1):
        g.append(g[-1]+g[-2]+i-3)
    high = [f[max(0,i-H+1)] for i in range(limit+1)]
    W = [0]
    A = [1]
    mass = 0
    for c in range(1,limit+1):
        assert f[c] > f[c-1] and g[c] >= 2
        assert high[c]-high[c-1] >= int(c>=H)
        if c>=2:
            assert g[c]-g[c-1] >= c-1
        if c>=3:
            assert f[c]-f[c-1]-f[c-2] == 1
            assert g[c]-g[c-1]-g[c-2] == c-3
            assert high[c]-high[c-1]-high[c-2] == int(c>=H)
        W.append(W[-1]+f[c])
        assert W[c] == F[c+4]-c-3
        mass += g[c]
        G = max(0,c-H+1)
        low_slots = 2*(H-1)*(c+mass)
        high_slots = 2*c+4*W[G]+2*G*(2*W[G]+1)*(G+2)*c
        B = W[c]+low_slots+high_slots
        A.append(2*B+2*c+1)
        assert A[c]>A[c-1]
    return A


def prices(A,h,D,cap):
    assert 1<=D<len(A) and h>=1 and cap>=0
    P=2*h*A[D]*D
    E=[P+1]+[P+1+min(cap,v) for v in A[1:]]
    T=[E[0],3*E[2]]
    choices=(1,2,3,4,5,6,7,8,9,10,12,16,22,28,35,42,48,56,64,72,80)
    for b in range(2,len(A)-1):
        v=E[b+1]
        assert v>=E[b]
        best=(8*b+5)*v
        for l in choices:
            if l>=b:
                break
            groups=2*(l-1)
            runs=1+2+2+4*groups
            assert runs==8*(l-1)+5
            # Exception and refinement marks, exterior marks, group
            # marks. Even two empty exterior tails supply two runs.
            assert runs>=3+4*groups
            assert runs+2>=1+2+2+2+4*groups
            best=min(best,2*T[b-l-1]+runs*v)
        T.append(max(T[-1],2*T[b-2]+best))
    return T


def verify(k,F,n):
    A=budget(k,F)
    inner=450
    Q=prices(A,k,inner,A[k])
    caps=[0]
    for z in range(1,k+1):
        blocks=k+2*k*(k-z)
        caps.append(max(caps[-1],blocks*Q[z-1]//inner))
    start=0
    largest=0
    for u in [*range(0,61),65,70,80,90,105,125,145,165,200,k]:
        assert start<=u<=k
        h=exterior_feedback(k,u)+k*k
        assert k*(k-2)+2<=k*k
        D=430 if u<=200 else 370
        T=prices(A,h,D,caps[k-start])
        J=(7*(k-1)+2)*h
        total=1+(k-2)*A[k]+J*T[k-1]//D
        if total>largest:
            largest=total
            peak=(start,u)
        start=u+1
    assert start==k+1
    assert peak==(29,29) and largest*10000//(2*n-3)==9401
    return largest

def schedule_checks():
    # A selected exchange acts on the final strands of all tokens.
    from itertools import combinations, product
    identity = tuple(range(4))
    pairs = tuple(combinations(identity,2))

    def swap(a,b):
        return tuple(b if x==a else a if x==b else x for x in identity)

    gates = [swap(*p) for p in pairs]
    def compose(a,b):
        return tuple(a[x] for x in b)

    def cycles(p):
        seen = set()
        count = 0
        for x in range(len(p)):
            if x not in seen:
                count += 1
                while x not in seen:
                    seen.add(x)
                    x = p[x]
        return count

    for pi in permutations(identity):
        for (u,v),g in zip(pairs,gates):
            x = pi[u]
            while x != u and x != v:
                x = pi[x]
            assert cycles(compose(pi,g)) == cycles(pi)+(1 if x==v else -1)

    # Switch all three contacts on two circuits in every cyclic order.
    for order in permutations(range(3)):
        forward = (order[1]-order[0])%3 == 1
        p = [1,2,0,0,0,0]
        for i,x in enumerate(order):
            p[x+3] = order[(i+1)%3]+3
        assert cycles(p)==2
        assert cycles(p[3:]+p[:3]) == (1 if forward else 3)

    # Full subsequence sets for all words of length <=5. Test that
    # before/after copies always protect the middle interval, even
    # when a transposition itself is realized by several gates.
    reach = {(): {identity}}
    for size in range(1,6):
        for word in product(range(6),repeat=size):
            old = reach[word[:-1]]
            reach[word] = old | {compose(gates[word[-1]],p) for p in old}
    available = {w: vals.intersection(gates) for w,vals in reach.items()}
    checked = 0
    for word in product(range(6),repeat=5):
        for i,j in combinations(range(1,5),2):
            both = available[word[:i]] & available[word[j:]]
            for g in both:
                for p in available[word[i:j]]:
                    assert compose(g,compose(p,g)) in available[word]
                    checked += 1
    assert checked > 0 and len(reach)==9331

    # In a row r the triple s,t,s encounters its two s contacts in
    # time order on S. Test both rotations of the strand list.
    for row in ((0,2,1),(1,0,2)):
        assert (row[1]-row[0])%3==2
    # Nested protection of an outside gate. Allow five distinct
    # strands r,u,x,y,out. Test every renaming and both deficiencies.
    for r,u,x,y,out in permutations(range(5)):
        for two in (False,True):
            steps=[(r,u),(u,x)]
            if two:
                steps.append((x,y))
            tokens=list(range(5))
            for a,b in steps+[(y if two else x,out)]+steps[::-1]:
                tokens[a],tokens[b]=tokens[b],tokens[a]
            expected=list(range(5))
            expected[r],expected[out]=out,r
            assert tokens==expected

    # Independently count incidences in common time parts on four
    # wires for all five-gate words. Exhaust all interval endpoints.
    # An enclosing interval must count every component gate for
    # each root in it, even when other components are ignored.
    for word in product(range(6),repeat=5):
        scopes={}
        for i in range(5):
            for j in range(i+1,6):
                masks=[1<<v for v in identity]
                for pos in word[i:j]:
                    a,b=pairs[pos]
                    merged=masks[a]|masks[b]
                    masks=[merged if m&merged else m for m in masks]
                scopes[i,j]=masks
        for (i,j),ms in scopes.items():
            for left in range(i+1):
                for right in range(j,6):
                    bigger=scopes[left,right]
                    for v in identity:
                        assert ms[v]&bigger[v]==ms[v]
            for pos in word[i:j]:
                a,b=pairs[pos]
                assert ms[a]==ms[b]
                assert sum(bool(m&(1<<a)) for m in ms)==ms[a].bit_count()


def main():
    local_checks()
    schedule_checks()
    census()
    F = fibonacci(1920)
    for i in range(2,20):
        expand(i,F)
    n,lo = witness(1913,F)
    capacity=[1,1]
    for rounds in range(2,1914):
        capacity.append(max(1,capacity[-1]+capacity[-2]))
        assert capacity[-1]==F[rounds+1] and capacity[-1]>=capacity[-2]
    assert capacity[-2]<n==capacity[-1]
    limit = 2*n-3
    k=1837
    assert verify(k,F,n)<limit
    hi=2*n-k-3
    assert lo==2*n-1915 and hi==2*n-1840
    assert hi-lo==75 and (2*n-1800)-hi==40

    assert 0 < lo < hi and len(str(hi)) <= 400
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == '__main__':
    main()
