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

Suppose K<=k, for k satisfying the loss check below. Set q=k+1, p=ceil(7q/4), X0=floor(21q^2/10)+1,
L=2X0, m=2pL+L+4. We prove there is a
feedback arc set of size at most h=(2k-1)m. Subdivide each arc once first,
so the graph is loopless. Subdivision preserves cycle packings, and any
deletion can be transferred back to the original arc. We work in a
connected graph, as holds here by the two trees.

Throughout we use the elementary unit-flow rule. Augment a family of
paths by following a source-to-sink path in unused forward and used
backward arcs, cancelling reverse uses. Discard cycles and decompose the
integral result into paths by following positive flow. If no augmentation
exists, the reachable set has all outgoing arcs used and no incoming flow,
so its cut equals the flow value. Parallel unit arcs implement capacities.
In a balanced graph, removing paths leaves a reverse flow of equal value
by the balances, after discarding cycles.

Assume the feedback bound fails. Choose a subgraph J violating the bound
with its own positive packing number j in the factor (2j-1), minimizing
j. Keep m fixed at its original value for k.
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
Initially choose any vertex v. Subsequently take v outside X at the end
of an outgoing trail of the last spine vertex. For b<=2pL+2 the set
X plus v is small since deleting arcs out of X and v costs
at most b+2 and confines a surviving strong subgraph packing j cycles to
the complement. Choose a small superset Y
of this union minimizing b(Y), breaking ties by maximal inclusion.
Then b'=b(Y)>b, and b'<=b+1 after the initial step since at least one
arc joins X to v. Initially 1<=b'<=2 by connectedness.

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

Grow 2pL+1 vertices after the initial vertex, so b<=2pL+3. The middle 2pL spine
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
actual spine vertices and the exterior unchanged. Split the middle
vertices into p consecutive groups of 2L, with a linkage from each last
half to its first, avoiding the spine. Linkages may overlap each other.

Comparison lemma. In a balanced graph of indegree <=2 and packing <=t,
fix a linkage R of L/2 paths and a second linkage Q of l paths,
L/2<=l<=L. The four terminal sets are disjoint with indegree one.
Keep R and reroute Q between its sets, allowing a new bijection.
We claim at most L/2 + tL + t(t-1)^2/2 pairs of paths, one from each
linkage, need share any arc. Here t>=1.
Split vertices with two inputs into pairs of one-input vertices as
long as Q remains possible and the routing of R is preserved. A split
preserves balance and cannot raise the packing number. Arcs and overlaps
lift directly, erasing any cycles on lifting if needed. Take any full Q after these splits, using simple paths.
Every unsplit two-input vertex carries exactly one Q path. With zero or
two we could pair according to R and continue the Q flow, permuting tails
and deleting cycles if necessary. At such a vertex R must force the
opposite pairing from Q, or splitting would again be possible.

Every arc of Q is indispensable for a full flow. The initial arcs are
forced by degree one. If an incoming arc is forced but the following
outgoing one can be avoided, the alternative full flow must pair that
incoming arc to the other outgoing arc, so splitting according to R
would be possible. This proves the assertion by induction. In particular
there is no directed path of unused arcs bypassing a nonempty segment of
a Q path, since rerouting and cancelling cycles would avoid its arcs.

Color Q arcs red and all others blue. Decompose into a maximum number
z<=t of cycles, minimizing the number of vertices at which both cycles
change color. Each pair can have at most one such switch. At two, exchange
the segments between them, getting two closed trails and removing both
switches. The trails must be simple by maximality. Each pair visits its
common vertices in the same circular order. Otherwise a reversed triple
gives three disjoint cycles or closed trails by joining opposite segments
between successive members of the triple, replacing two cycles.

On cycle i with a_i terminals of Q there are at most a_i+z-1 color
changes, including switches. Between successive common vertices of i,j,
the total number of color changes strictly inside the two segments
is even, since the two colors differ at both ends. Zero would give
a red segment of Q a blue bypass. For a single common
vertex use z>=2. Hence each pair shares at most
(a_i+a_j+2(z-1))/2 vertices. Summing gives at most
(z-1)l+z(z-1)^2/2 two-input vertices. Count red runs along R. Each
begins at the start of a path, a Q source, or the unique red outgoing
arc at a two-input vertex. Each run belongs to one Q path. This proves
the claim, also after lifting, since erasing cycles adds no overlaps.

Use the first surviving group repeatedly. Replace the remaining spine
by a single temporary arc between its ends, leaving all current terminals
strictly interior before removal of the spine, hence of indegree one
afterwards. Take L/2 paths of the first linkage as R. Compare separately
to all other surviving linkages, discarding at most one path per linkage
that uses the temporary arc after rerouting. After i cycles have been removed the
packing here is at most t=k-i since a circuit using the temporary
arc lifts along the spine. For t=0 the surviving linkage already
closes a further cycle in the original graph, a contradiction.
By averaging, some R path costs at most
 (p-1-i)(2X0+tL+t(t-1)^2/2)/X0
other paths, including temporary arc losses.
In the original graph this path closes with its own spine segment.
Remove that cycle, keeping the graph balanced. Keep a suffix of the
spine starting just before the next group (retain a buffer by subdividing
intergroup arcs once if necessary). The retained linkages avoid this
spine and the removed cycle. Drop groups with fewer than L/2 paths.
The sum of these bounds for 0<=i<q is at most (p-q)X0 by
new_feedback (the final t=0 term is harmless). Thus at most p-q
extra groups can ever drop, since each has lost more than X0 paths.
We obtain q cycles, impossible.

4. Counting the schedule

Suppose d<=k+2. Cut at most h arcs of D as above, making a directed
acyclic graph. Cutting the K-cycle decomposition gives one strand per
cut, with distinct strands meeting at each vertex. Label by input cut
arc. Reading vertices in topological order gives optional exchanges
(gates) of two strands. Rejoining cut ends initially gives a permutation
with K cycles. Call those cycles colors. A pair of strands is available
in an interval if a subsequence realizes exactly their transposition.
This cannot happen within one color, since that would split the color
and give K+1 closed trails, each containing a cycle.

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

For each root strand r separately, work on either side of the graph
root gate, which we omit. Write N(X) for the strands v with (r,v)
available in X. End a block as soon as N contains two members of one
color. Restart immediately after that gate. In each completed block
set aside its last gate. In what remains, including the unfinished
block, |N|<=k-1. We bound the TOTAL number of completed blocks over
all r, even though the partitions can overlap.

Assign each completion one offending color. Fix colors R,S distinct.
For each r of R list all its completions assigned S on both sides
together, in time order. Choose one of the two options in each so
that consecutive choices are different. These intervals are disjoint
within the row for r. Thus the chosen strands of S occur in circular
order, by the three-contact restriction applied to any triple in
that row. More precisely their contact positions must have that cyclic
order since the positions on r do. Hence with at least three choices
the list moves strictly forward through at most one turn of the S
strand list, possibly ending on the initial strand again. A repeated
strand elsewhere would have adjacent occurrences in the cyclic list
because all positions of a strand are consecutive.

Trim four entries from each end, keeping nothing for lengths <=8.
For the longer rows the closed circular arcs from the fifth to the
fifth-last entry are pairwise disjoint, regarding each S strand as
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
8h_R+h_S completions for R,S. Sum over ordered distinct colors.
Together with up to two unfinished blocks per strand there are at
most (9(k-1)+2)h blocks.

4b. Covering the gates incident to r inside a remaining interval X

Here is an integer recurrence T(b) when |N(X)|<=b. The charge counts
set-aside gates at unit cost plus A(c)-1 per final piece of c strands,
where A(c)=2B(c)+2c+1 from Section 5. For a terminal interval take
the connected component of r in its undirected gate graph, ignoring
all other gates. If isolated, take nothing. Each participating strand
visits one consecutive portion of itself. Cutting all other incidences
to ports gives an acyclic piece with c inputs and c outputs. All
pieces for this r are disjoint in vertices. They cover its incidences
except for set-aside gates. A is increasing. This charge allows one
short remainder per piece, with full blocks paid separately in Section 7.

Take T(0)=1, T(1)=3A(2). In the latter case mark the first possible
finish and last possible start of the only pair (r,x), if available.
In any remaining run containing a gate on r there are copies of (r,x)
on both sides. A gate (x,y) with y outside {r,x} would by conjugation
give (r,y) in X. This gives at most three pieces of size two. Here
and below, to absorb the marks use the convention that a remainder
has at most A(c)-1 vertices, charging A(c)-1 for a piece and at most
one for a mark. A split by m marks gives m+1 runs including empty
ones, with room for m marks in (m+1)A(c). This convention also applies
to successive splits by adding their leaf counts before charging.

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
at least b-l neighbours. Remove this suffix, paying one for its
first gate and T(b-l-1) for the rest. If no such suffix exists,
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

Mark earliest finishes and latest starts within the retained interval
for these crossing pairs. In each new run every crossing gate has
copies on both sides within the retained interval. Let P be the
unstable vertices touched by crossing gates there. No available
exchange in that run from P goes outside the b+1 strands, since conjugating
by the corresponding crossing copies would contradict the restriction
on U. Thus if all unstable vertices are touched, or none are, we
can stop. If j=2 and only one is touched, mark the first and last
gates between the two unstable vertices, if present. In each remaining
part containing such a gate, any gate from the other unstable vertex
to the outside would give an available exchange from P by conjugation.
Without such a gate the other vertex is unreachable from U. Thus at
most three parts suffice, each with r component size <=b+1.

For j=0,1,2 the respective factors for the charge in A(b+1) are
1, 2(l-1)+1 and 3(4(l-1)+1). If x,y differ, the possible sequences
of j are subsequences of (1,2,1) or (1,0,1), allowing smaller values
when exceptions are absent. If they coincide all j<=1. Thus the sum
is at most 16(l-1)+5 (we allow 6 in place of 5). Without refinement
the same argument gives 16b+6. We use the minimum of these costs,
including the two extra tail charges where applicable. The recurrence
also takes the maximum with T(b-1) to allow fewer than b neighbours.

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

For each disjoint piece exceeding 2B(k)+2k vertices choose a nontrivial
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
source requests have disjoint leaf sets, since nesting would reach a
cycle vertex. The same holds for target requests. Opposite families
cannot intersect or conflict at a reserved cross, since this gives an
ordinary path from a chosen S to a chosen T on the cycle. For the same
rank this would violate acyclicity. These paths avoid the rest of the
cycle by the side choice.

Here is why the requested stops exist. For the source family examine
the slot graphs just after each requested split in increasing rank order,
so slots coarsen. For an unassigned request take its cyclic component
and assign all still unassigned requests meeting it. Each such request
contains a whole source slot there by refinement. Choose one per request.
Orient an undirected cycle cyclically and a spanning forest toward it,
orienting remaining edges arbitrarily. Pick one outgoing leaf at each
chosen source slot. Every target slot has an outgoing edge and so has
an unpicked leaf. Within each target branch route picked leaves up,
stopping one at every merge receiving any, passing one on if two arrive.
Only an entirely picked branch can pass one out at its top, by induction.
So all stop at distinct lower ranks. Freeze these target branches.
Later assignments cannot use their leaves since all intersecting requests
were served. At coarser steps treat frozen branches as unpicked, so no
arc or stop inside is reused. This proves the routing assertion, including
the dual. Two paths meeting at a merge use different outputs, one taking
the cross. Expand suppressed paths back to the original graph. Suppressed
vertices use ordinary parent/child continuations, never their missing
cross. Cuts leave the prescriptions of different pieces arc-disjoint.

Now work up from the lowest rank, contracting as in section 2. Keep the
cycle, its planned reverse passages, and the requests as prescribed
routes. At each stop complete its path to a path from the selected S_i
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
there are two requests and each earlier completion took just one.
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

7. Counting

For a fixed strand root cut each final piece of c strands into blocks
of A(c)=2B(c)+2c+1 gates in topological order with one possibly shorter
remainder. Preserve all c wires crossing either end, including direct
wires. All full blocks are disjoint for this root. By Section 6 there
are at most d-4<=k-2. The short remainders and set-aside gates within
each initial block cost at most T(k-1) plus one for its completion.
Sum over all strand roots, allowing overcounting and adding the omitted
graph root. The resulting necessary inequality is
  2n-3 <= 1+h((9(k-1)+2)(T(k-1)+1)+(k-2)A(k)).
We test this directly at k=1797. Failure gives d>=1800 by integrality.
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


def feedback(k):
    # Only for the numerical comparison with PR 847.
    # k is a ceiling for the number of cycles in a packing.
    q = k+1
    p = 2*q
    length = 40*q*q
    half = length//2
    m = 2*p*length+length+4
    # Mixed gates in a reduced comparison of two linkages.
    gates = (k-1)*2*length + k*(k-1)**2
    overlap = half + 2*length + 2*gates
    # Total losses in one round, averaged over the fixed paths.
    assert (p-1)*(overlap+half) <= half*half
    assert length % 2 == 0 and p-q >= q
    return (2*k-1)*m


def bound(k, F):
    h = feedback(k)
    # The first split protects the root, every subsequent split takes
    # place in a neighbourhood on at most k strands.
    depth = (k-1).bit_length()
    assert 2**depth >= k
    intervals = 2*h
    for j in range(depth):
        intervals *= 1+k*(k-1)
    # Free-slot potential and bound for one acyclic block.
    w = F[k+4]-3-k
    b = w+(2*w+1)*(2*k)*(14*k+4)
    block = 2*b+2*k+1
    # All final intervals together have fewer than 'intervals' marks
    # for each root. Count the boundary only once.
    return 1+h*((intervals+k-2)*block-1)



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

def new_feedback(k):
    q = k+1
    p = (7*q+3)//4
    half = (21*q*q)//10+1
    length = 2*half
    loss = 0
    for i in range(q):
        t = k-i
        # X = half. Weighted losses include the temporary arc.
        gates = (t-1)*length + t*(t-1)**2//2
        assert 2*gates == (t-1)*2*length + t*(t-1)**2
        loss += (p-1-i)*(half+length+gates+half)
    assert loss <= (p-q)*half*half
    return (2*k-1)*(2*p*length+length+4)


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
    T = [1,3*A[2]]
    for b in range(2,limit):
        a = A[b+1]
        middle = (16*b+6)*a+2
        for l in range(1,min(15,b)):
            m = l-1
            factors = (1,2*m+1,3*(4*m+1))
            assert max(sum(factors[z] for z in seq)
                       for seq in ((1,2,1),(1,0,1),(1,1,1))) <= 16*m+6
            middle = min(middle,2*T[b-l-1]+8+(16*m+6)*a)
        T.append(max(T[-1],2*T[b-2]+2+middle))
    return A,T


def count(k,A,T):
    return 1+new_feedback(k)*((9*(k-1)+2)*(T[k-1]+1)+(k-2)*A[k])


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


def main():
    local_checks()
    schedule_checks()
    census()
    F = fibonacci(1920)
    for i in range(2,20):
        expand(i,F)
    n,lo = witness(1913,F)
    limit = 2*n-3
    assert bound(1394,F) < limit <= bound(1395,F)
    A,T = budget(1798,F)
    k = 1797
    left,right = count(k,A,T),count(k+1,A,T)
    assert left < limit <= right
    assert (100*left//limit,100*right//limit) == (96,155)
    hi = 2*n-k-3
    assert lo == 2*n-1915 and hi-lo == 115
    assert 2*n-1397-hi == 403
    assert 0 < lo < hi and len(str(hi)) <= 400
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == '__main__':
    main()
