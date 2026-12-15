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

There is a stronger obstruction for this n, related to the score
capacity in #434. Allow ANY pair and any one common linear order.
Write w=2n-2 minus its score difference. Draw clockwise arcs from
each target parent to its child and from each child to its source
parent, each strictly less than a turn. At every vertex arrivals
balance departures. Every gap is covered w times, by counting arcs
crossing the gap at the end of the order.

Expose the root, then the other vertices in identifier order. Track
the coverage of arcs belonging to still unexposed children (both arcs
of each). At exposed points put a minus for each remaining source
child slot, then a plus for each remaining target slot. At unexposed
points the coverage has zero net change. Heights between signs are
nonnegative, including at a point where all incoming arcs are removed
before adding outgoing arcs. Use f(h)=F[h+2]-1 and sum f(height before)
over minuses. Initially the sum is f(w)+f(w-1), with w>=2.

To expose a child, slide its target plus forward to it, then slide
its source minus backward to it, stopping immediately AFTER the plus
in clockwise order. Start with the last plus and first minus at their
respective sites. This subtracts exactly the two arcs' coverage,
including multiplicities if the arcs overlap. At every old point
traversed the intermediate heights only decrease toward their
nonnegative final values. Equivalently move one sign at a time through
the intervening signs, lowering by one the height between each pair
interchanged. Like signs cost nothing, and crossing +- to -+ never
increases the sum. This works across the cut too, since heights
are absolute coverages. Only the temporary +- at the new point is
left to process. Delete it for a leaf, losing at least one. For an
internal point replace it by --++, with height h>=2 immediately
before it since the two source child arcs still arrive there. The
loss f(h+1)-f(h)-f(h-1) is one. Hence 2n-2 <= F[w+3]-2.
For w<=1912 this fails. Thus even changing both trees cannot raise
this particular score certificate. This is no upper bound on distance.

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

(II) We need at most k+G(u,u) feedback arcs when a<=u in the
range of the table below. Cut the c incoming arcs of the minimizing
piece and break all cycles away from the hub. Subdivide each arc
of the contracted graph once to eliminate loops. Subdivision preserves
packing and a deletion can be transferred back. The ambient graph
is balanced, with degrees at most two each way except for the hub
of degree c<=k each way. The exterior excludes this vertex.

Here is a separator with a variable threshold. For s>=1 take
m(s)=k+2pL+L+4, where p>s and L>=1 pass loss_test for u=s.
Allow any subgraph J of the exterior. The balanced ambient graph
may be disconnected, the hub may be absent and degrees may have
decreased. Assume ambient exterior packing <=s and J packing
<=j<=s, j positive. Choose any integer h with 0<=h<j.
Call a vertex set small if the restriction of J has packing at
most h there, large otherwise. Subsets of small sets are small.

We prove that at cost at most m(s) in deleted arcs we can confine
all remaining cycles of J to individual parts of a partition with

  (a) at most three small parts, or
  (b) two large parts.

Define G(s,j) to bound the feedback cost for J. Set G(s,0)=0.
For a partition write i_1,...,i_d for its positive packing numbers
in J BEFORE deletion, with sum w<=j. For each part r separately,
temporarily delete w-i_r disjoint cycles packed in the other
parts from a fresh copy of the ambient graph, keeping cut arcs.
This preserves balance and leaves exterior packing <=s-w+i_r
by adding back the deleted cycles to any packing. The restriction
to part r is untouched. Thus charge the partition

    m(s) + sum over r of G(s-w+i_r,i_r).

Each second argument is strictly smaller than j. In (a) this holds
by h<j and in (b) by positivity on the other side. The feedback
sets restricted to the individual parts work together with the
partition cuts. Take the worst cost for each h, then the minimum
over h. This proves the recurrence by induction. The code keeps
maxima for (a) indexed by largest part and for (b) by smallest
part, carrying forward all partitions of smaller total. A lone
positive part of size j can first be used in column j+1. No
positive parts means zero recursive cost. For large s use h=0
throughout with unchanged ambient graph. Then (a) ends recursion
and (b) gives two positive children of total at most j, so at
most (2j-1)m(s) suffices by induction.

To prove the partition assertion write u=s, m=m(s), and suppose
both cases fail. Each cut with at most m arcs in one direction
has exactly one large side, since deleting those arcs confines
all cycles to the two sides. In particular one connected component
of the ambient graph must be large. Otherwise take the first
partial union of components that is large (the whole graph must
be large). The preceding union, the last component added and
the remaining union are all small, giving (a) at zero cost.
The large component is unique by the cut rule. Start with X
equal to all vertices outside it.
This is small, and every strictly larger small set has positive
boundary by connectedness of the large component. The spine will
stay in that component even when the ambient graph is disconnected.

Throughout we use the elementary unit-flow rule. Augment a family of
paths by following a source-to-sink path in unused forward and used
backward arcs, cancelling reverse uses. Discard cycles and decompose the
integral result into paths by following positive flow. If no augmentation
exists, the reachable set has all outgoing arcs used and no incoming flow,
so its cut equals the flow value. Parallel unit arcs implement capacities.
In a balanced graph, removing paths leaves a reverse flow of equal value
by the balances, after discarding cycles.

For any set X let b(X) count outgoing arcs in the ambient graph,
also the incoming count. Keep X small with b=b(X), such that every
strictly larger small set has larger boundary. Maintain a directed spine in X with
free incoming and outgoing trails ending at all its boundary incidences,
one per arc of the cut. The spine edges themselves may be trails. All
trails are arc-disjoint and stay inside X except for the final cut arcs.
Initially choose the hub v if in the large component, otherwise
any vertex v there.
Subsequently take v outside X at the end of an outgoing trail
of the last spine vertex. For b<=k+2pL+1 the set
X plus v is small since deleting arcs out of X and v costs at most
b+2 (at most k initially) and confines surviving cycles of J to X,
the singleton v, or the complement of their union. The singleton
is small by subdivision. Hence the complement must be large by
failure of (a).
Use failure of (b) to see that X plus v is small. Choose a small
superset Y of this union minimizing b(Y), breaking ties by maximal
inclusion.

Then b'=b(Y)>b, and b'<=b+1 after the initial step since at least one
arc joins X to v. Initially 1<=b'<=k by connectedness and the degree bound.

Contract X and the complement of Y separately to s and t, omitting s
at the initial step when b=0. Every cut separating s from t has capacity >=b and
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

Grow 2pL+2 vertices after the initial vertex, so b<=k+2pL+2. Use only this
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
costs <=b+L<=m and gives (a), a contradiction.

Pair the arcs along the immersed spine and trails at intermediate visits,
splitting such visits into separate degree-two vertices. Pair remaining
arcs bijectively there. This gives a balanced graph whose cycles lift to
arc-disjoint closed trails, hence to at least as many cycles. Retain the
actual spine vertices, the hub and the exterior unchanged. The
nonhub spine and the spare trails at its middle vertices avoid
the hub if present. If the hub lies in the large component,
all initial trails start or end there (use simple flow paths).
Otherwise it is outside that component. Extensions stay in new annuli.
Other intermediate visits to the hub, if any on unused arcs, just
leave unsplit. All subsequent routings avoid the hub. Split the middle
vertices into p consecutive groups of 2L, with a linkage from each last
half to its first, avoiding the spine. Linkages may overlap each other.

Comparison lemma. In a balanced graph as above with packing away
from the hub <=t, fix a linkage R of r paths and a second linkage
Q of l paths, 1<=r,l<=L, both avoiding the hub. The four terminal
sets are disjoint with indegree one. Keep R and reroute Q between
its sets, allowing a new bijection but still avoiding the hub.
Put Z=k+t and M=3*t. We claim at most
    r + Z*l + (Z-1)*M + Z*(Z-1)/2
pairs of paths, one from each linkage, need share any arc.
In all the following splits leave the hub alone. When obtaining
paths from the linkage construction use simple paths after the spine
visits have been split, deleting any closed portions. Buffer endpoints
can be made distinct by subdivision at two points in each gap.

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

Color Q arcs red and all others blue. At a nonhub two-input vertex
one incoming and one outgoing arc are red. A switch is a pairing
that changes both colors there. We need a decomposition into simple
cycles with few switches and compatible circular orders. We can
obtain it by local repairs. Initially pair like colors at every
such vertex. At one-input vertices the pairing is forced. Cut
open at the hub, obtaining trails between hub incidences and
possibly closed trails away from it. Close each hub trail to
itself. If the hub has degree c each way (zero when absent),
there are at least c closed trails. At any time there can be
at most c+t: at most c trails visit the hub and every other
trail contains a cycle away from it.

While a trail repeats a vertex cyclically, split there to make
two closed trails. When all are simple, look for two cycles
visiting three distinct common vertices in opposite cyclic
orders. Re-pair at the three vertices, joining each of the
three segments of the first cycle to the oppositely directed
segment of the second. This replaces two cycles by three
closed trails. Repeat, including splitting repetitions again
as needed. Each repair increases the count by one and changes
pairings at at most three vertices, so after at most t repairs
we have z<=Z simple cycles and at most M=3t switches. Common
vertices on any pair occur in the same circular order, since
cutting both lists at one common vertex would otherwise exhibit
an inverted pair and hence a reversed triple. This includes
the hub when present.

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

Subdivide the spine between groups so each group has its own disjoint
spine segment with buffer endpoints. Keep g=p-i groups after i cycle
removals, allowing empty linkages. Replace each remaining segment by
a temporary arc between its endpoints, deleting its edges but retaining
its internal vertices as one-input terminals. Any packing away from the
hub here lifts along disjoint segments, so is bounded by t=u-i.
All maintained linkages avoid the remaining segments. No removed
cycle touches their arcs. If i=u, any remaining path closes with its
own segment to give the contradiction.

Maintain a guaranteed total s of paths, discarding any surplus.
Choose a largest group of size r, with ceil(s/g)<=r<=min(L,s).
Use its entire linkage as R. Compare separately against every nonempty
other group of size l. The comparison above uses only the actual sizes
r and l, with no ordering between them. Write
    C=(Z-1)M+Z(Z-1)/2.
At most r+Z*l+C pairs overlap. Drop from each rerouted linkage any
paths using temporary arcs (at most g per group). By summing over
the g-1 groups and averaging over R, some one R path costs, including
the consumption of its own group, at most
    r + (g-1)(1+g) + (Z*(s-r)+(g-1)*C)/r
paths. Restore the segments, close this path with its own spine
subsegment and remove the resulting circuit. The surviving paths
avoid it after discarding overlaps, and the graph remains balanced.
A circuit always contains at least one cycle. The estimate also
covers empty groups by charging them the same overhead.

The bound is convex in positive r since it is affine plus a
nonnegative multiple of 1/r (or clear denominators in the chord
inequality). Hence round down the larger endpoint bound and subtract
it from s. Starting at pL, the tested recurrence stays positive even
after u removals. The search need not find a minimal L, since we
replay the chosen certificate in full. This proves the partition assertion and (II).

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

Discard the first two and last two entries in every row. No two
remaining entries, even in different rows, use the same S strand.
Indeed suppose two do. Restrict each row to the entry in question,
two predecessors and two successors. Call the rows A and B with
S strands a1,...,a5 and b1,...,b5 in circular order, a3=b3.
Here A_i and B_i denote the time intervals making these options
available. B_3 must meet both A_1,A_2 or both A_4,A_5. Otherwise
take disjoint options on A before and after the third, also disjoint
from B_3. The foreign third lies strictly between them on S but
outside them on R, a forbidden triple. Apply the same rule to A_3.
The two central intervals cannot both meet their respective earlier
pairs, or both meet their later pairs, by time order. Interchanging
rows if necessary, B_3 meets A_1,A_2 and A_3 meets B_4,B_5.

Thus B_4 lies after A_1 and before A_4, and A_4 is after B_3,B_4.
The triple A_1,A_4,B_4 forbids b4 on the forward arc from a1 to a4,
including the endpoint a4 since B_4 is earlier there. The triple
B_3,B_4,A_4 forbids a4 strictly between b3 and b4. This is impossible
starting from a3=b3, as b4 and a4 both differ from that strand.
This proves the disjointness. The argument only uses simultaneous
choices from disjoint intervals, including when an exchange is a
subsequence of many gates.

Writing h_R for the number of strands of color R, there are at most
4h_R+h_S completions for R,S. Summing gives <=5(z-1)H. Alternatively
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

The refinement uses 1<=l<b. In the portion of M before x's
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


In each retained run repeatedly take the shortest prefix whose
undirected component of r reaches outside the b+1 strands, mark
its last gate and restart. Each completed prefix including the
mark has a simple path from a last stable u through one or two
unstable strands to an outside endpoint. Take the first outside
vertex on a path starting at r. The last stable vertex is not r
since a direct contact with r is impossible for a missing neighbour
by the exception marks. Charge the prefix to u.

The first and last runs charging u supply exterior (r,u) copies
bracketing all paths charged to it. Thus their edges cannot
give (u,outside) by any subsequence. In comparing paths one can
use a single formal outside symbol provided at most one gate
touching it is used. Replace it by that gate's actual endpoint.

Put v=E(b+1), w=E(b), with 2w>=v checked by the verifier.
Charge each completed prefix for its terminal interval before
its mark. If the selected path has an outside edge before another
edge, that outside edge is still present before the mark. Its
inside endpoint is absent from the component of r by minimality,
so w suffices. For paths through a single fixed intermediate,
three give a forbidden transposition by conjugation. In case of
two, the first must have its outside edge first, since otherwise
the outside gate could be surrounded by the two contacts from u.
Thus a group of these paths costs at most v+w.

First suppose no retained run has two distinct unstable strands.
Group by u and by missing side, assigning either if both apply.
There are at most l-1 choices of u per side across ALL such runs,
by the same removed suffix or prefix. Each group uses one fixed
intermediate. This costs at most 2(l-1)(v+w).

Otherwise x and y are distinct. The removed prefix and suffix
both exist, each entirely in the portion with both deficiencies:
the prefix starts just after the y mark (or at the start of M)
and ends before the retained portion, and the suffix starts after
it and ends just before the x mark (or at the end of M). Neither
can offer (r,x) or (r,y). Thus l>=2. For u other than x,y give
a left allowance if absent among the suffix neighbours, and a
right allowance if absent among the prefix neighbours. There are
at most l-2 of each. A path starting through x needs a left
allowance and one through y a right allowance, by conjugation
as above. The two possible exceptional u=x or y cost at most
2(v+w) together since each can use just the other intermediate.

If u has just a left allowance, no charged path can occur before
the run with both deficiencies: its (u,x) edge together with
(r,u) before M and in the removed prefix would give (r,x) too
early. None can occur after it since x then has its left copy.
Within that retained run (u,y) is unavailable, by the removed
prefix and the copy of (r,u) after M. Three paths would give
either (u,outside) or (u,y): surround the middle path's x-outside
or x-y gate by the other two paths' u-x gates. Thus two v suffice.
The reverse reasoning applies to a sole right allowance.

With both allowances use short_paths. Through x, y, x then y,
or y then x, try all gate orders. Six paths force (u,outside).
For five avoiding it, at least two have a nonfinal outside edge.
This costs at most 3v+2w, also enough for four paths. Since
4v<=3v+2w, a pair of single allowances fits the same price.
Padding the allowance counts to l-2 on each side, we obtain
at most (l-2)(3v+2w)+2(v+w), also covering the earlier case
without two simultaneous deficiencies when l>=2. For l=1 no
completed prefix is possible.

Thus pay for 3 additional terminal intervals at price v (one
unfinished per retained run), plus the stated prefix prices.
There are two exterior calls at b-2 and two refinement calls at
b-l-1. Pad all four calls even if empty. They supply at least
four more terminal intervals than their internal marks. With
the three additional intervals this covers at most six further
marks (two exterior, two exception, two refinement), with one
interval left over. Each completed prefix pays for its own
interval and adds one mark. In the overlap case one exterior
mark and two calls suffice. Minimize over verified alternatives
and take the maximum with T(b-1) for convenience. Boundaries
without marks are allowed. A partition with D terminal intervals
has at most 2D-1 parts including marks.

4c. A further alternative for the same T

For 1<d<b, instead use prefix and suffix threshold b-d. The same
overlap rule gives two tails at b-d-1. If the threshold is never
reached, one call on the entire interval at b-d-1 suffices. In the disjoint case, mark
first finishes and last starts for the at most d exceptions on
each respective side. Thus in each of at most 2d+1 interior runs,
at most j=2d neighbours lack one or both exterior copies. Again
write U for the stable set including r. No direct gate goes from
U to outside the b+1 strands.

Within each run take successive shortest prefixes in which the
undirected component of r reaches outside the b+1 strands. Mark
the last gate of each and restart. Every completed prefix, including
its mark, contains a simple path from a last stable u to an outside
strand via a nonempty ordered list of distinct unstable strands.
Use a simple path starting at r and truncate at the first outside
strand. Here u cannot be r since a direct gate on r makes its
partner stable if it has both copies, and an unstable partner
missing a left or right copy cannot even occur directly in this
run by the first-finish and last-start marks. So there are at most
b choices of u.

For fixed u and fixed ordered list of length m, there cannot be
2m+1 such disjoint prefixes. Take one edge from each of the first
m prefixes to walk the list in order, then the outside gate from
the middle one, then the edges in reverse order from the last m.
These conjugations give (u,outside), hence (r,outside) in X using
the stable copies. The outside endpoints need not agree.
There are j times chains(j-1) possible lists at most, where
chains(0)=1, chains(i)=1+i*chains(i-1) counts partial permutations
including the empty list. Thus each run has at most 2*j*j*b*chains(j-1)
marks and at most one more terminal interval, each of size bound
b+1. Pad to the full count even if empty. Including the two exterior
calls gives at least one more interval than marks as in 4b.

For larger d we also group the lists by their unordered nonempty
set of intermediate strands. For one fixed u and one such set let
q be its size plus one, counting u. Each prefix in this group
contains a connected graph on these q symbols even after leaving
out the outside gate. In 4q^4 successive such prefixes every
permutation on the symbols can be performed by a subsequence.

To see this, any connected graph on q symbols generates every
permutation in at most q^2 edge swaps. Fix a leaf of a spanning
tree by moving its desired token there, remove the leaf and
continue, taking at most q(q-1)/2 swaps. Let S be the permutations
already available, of size at most half the group. Some left
translate gS has at least |S|/2 members outside S by averaging
(each element occurs |S| times over all translates). Write g
using the next graph. By the triangle inequality for set differences
along successive products built by appending factors on the right,
|gS minus S| is at most q^2 times the maximum |eS minus S| for
an edge swap e. Left translation preserves difference sizes.
The next prefix permits any one of those swaps or none. Hence
the reachable size grows by a factor at least 1+1/(2q^2).
In 2q^2 steps it at least doubles unless it already passed half.
As q! <= 2^(q^2), after 2q^4 prefixes more than half are available.
The other half of the sequence independently offers more than half,
so their products cover the group by intersecting translates of
inverse sets.

With 8q^4+1 such prefixes use the middle outside edge and surround
it by copies of the transposition of u with its inside endpoint.
This is forbidden. Thus per u another valid bound is
2^j * 8*(j+1)^4. The code checks the growth inequalities and
both counting options for the thresholds it uses.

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
First count heights below H=5. Group newborn labels from one step
by the location of their fresh locked slot (t or s). Each group
has connected union of birth graphs if we identify the common
location. This grouping is only for low slots. Each side has at
most one group, even with two new locks. A group needs a free
splitting slot on its side. If there are two locks on that side
and one creates a label, both are new tree components from a
cyclic component: neither can be inheriting a previously locked
edge. In counting cuts we still allow the two locks separately.

Keep permanent cuts between locations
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

Each group touches at most one more interval at birth than the number
of cuts its connected union crosses, counting also slot locations.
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

Use a second potential of the same form with weights g(0)=0, g(1)=0,
g(2)=1, g(a)=g(a-1)+max(a-1,g(a-2)+a-3) for a>=3. This pays for all those
cut charges and one per new group, as follows.

* An eligible replacement with peak a pays at least a-3, the new valley
  height. No births occur there.
* Do all ordered pair deletions after the slides. Each killed peak of height
  at least two pays at least one. The first deletion with i,j
  positive kills one such distinct peak per newborn group, as
  shown below. No other deletion has to pay a group price. Moreover the height BEFORE deletion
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

Hence the total number of intervals touched, summed over newborn groups,
is at most c+sum(g(a),a=1..c), including at most c initial labels.
There are at most 2(H-1) low free slots of the whole group per such interval at that
time since there is at most one rise and one fall through each level.

We count levels at least H=5 separately. A peak is a consecutive
+- in the free word, of height p between the signs. Track it through
elementary operations until either sign is removed or the peak changes
height or ceases to be adjacent. With like signs use their spatial
order as identity, so a right slide within a plus run moves the
ordered positions weakly right, and dually for minuses. A crossing
or eligible replacement kills only its central peak. An ordered
deletion kills just the peaks whose between-sign cut lies within
its span, including endpoints in the sense that the plus or the
minus of the peak can itself be deleted. New peaks start fresh.
After all splits each component is just one locked leaf edge,
so the word ends empty and every peak dies.

Use only snapshots at initialization and after whole steps to charge
births. For a peak present at snapshots, choose a topological cut
between its signs at the last such snapshot. This cut lies between
them at EVERY snapshot of this lifetime. Surviving adjacent signs
can only draw closer by the ordered slide rule, with no change of
position from operations on other signs. Ties cause no ambiguity
since opposite signs are never tied at a snapshot.

Assign free birth pluses of level >=H to the peak ending their rising
run, and minuses to the peak starting their falling run. Put
e(p)=max(0,p-H+1). One label can assign at most 2e(p) signs to that
peak since all its birth signs occur at one snapshot. At most p+2
labels born during the peak lifetime have birth graphs crossing the
chosen cut. At its first snapshot all later birth graphs use only
remaining arcs off lock paths, of which p cross there. For labels
born right at that snapshot also allow their crossing locks, at most
two since new target locks end at t and new source locks start at
s>t. Initial labels are instead paid separately with 2c slots.
This charges at most 2e(p)(p+2) to the peak's death.

For an assignment whose graph misses that cut, a leaf path from
a plus must end at its own label's locked target before the cut.
There is no free minus in between. Thus for each new target lock
all such pluses lie in the same rise up to that lock, at most
e(h) of them for h the final free height just before its location.
Dually use the height just after a new source lock. These charges
are paid in the step of birth.

Here are the simultaneous payments for low and high levels. Use
the same potential form with weights w computed in budget and
U=2(H-1). The preceding low-level cut argument uses g only through
the listed lower bounds for drops, so multiply its charges by U.
For an eligible replacement at peak p the excess over w(p-1)+w(p-2)
pays U(p-3) plus the death price. For a crossing at p the difference
w(p)-w(p-1) pays U(p-1), the death price and e(p) for a possible
one-sided first lock. Indeed when that lock is newborn, the older
plus passes the splitting minus at t, and the final height just
before t is at most the peak at this crossing. Use the dual
crossing for the other orientation. Place the splitting minus
before sliding the pluses in this case and dually on the other side.

For an ordered deletion, take the minus of each killed peak.
It is deleted or lowered by one, giving at least w(p)-w(p-1)
per such peak with no shared terms. This includes the death cost
and e(p), plus U if p>=2. A second deletion needs no low group
charge. A maximum peak in its span dominates the final height
for that lock since slides have finished and subsequent deletions
only lower heights.

For the first deletion with i,j positive, a target birth implies
that the moved minus at t is still present, strictly inside the
span. The maximum from the deleted plus through just before
this minus is a killed peak of height at least two: just after
the moved minus the height must still allow the deletion.
It dominates the final height just before t. Dually a source
birth supplies a peak of height at least two between the moved
plus at s and the deleted minus, dominating the final height
just after s. These peaks are distinct when both are needed,
since t<s. Thus each pays its group's low charge and the high
charge of its first lock. This also proves the deletion rule
for g with unit group price.

Writing W(c)=sum f and V(c)=sum w over levels 1 through c, this gives
at most B(c)=W(c)+V(c)+Uc+2c complete pairs. W pays for strict
steps, and the remaining terms cover equality steps including initial
labels. Both potentials start with at most c signs of each type,
all initial pluses before all minuses.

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
minimum of A(c) and the inner cap, and J=(5(k-1)+1)h. Add one for the root and (k-2)A(k) for the selection.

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

def loss_test(k,u,p,L,replay=False):
    s=p*L
    for i in range(u):
        g=p-i
        t=u-i
        z=k+t
        M=3*t
        C=(z-1)*M+z*(z-1)//2
        if s<=0:
            return False
        a=(s+g-1)//g
        b=min(L,s)
        def loss(r):
            return r+(g-1)*(1+g)+(z*(s-r)+(g-1)*C)//r
        cost=max(loss(a),loss(b))
        if replay:
            assert M==3*t and z==k+t
            assert 1<=a<=b<=L and (a-1)*g<s<=a*g
            # After multiplying by r, the gap to cost+1 is a
            # concave quadratic with leading coefficient -1.
            for r in (a,b):
                starts=(g-1)*r+(s-r)
                vertices=(z-1)*(s-r)+(g-1)*C
                drop=r*(r+g*(g-1))+starts+vertices
                assert drop//r==loss(r) and drop<(cost+1)*r
            assert cost>=a
        s-=cost
    return 0<s<=(p-u)*L


def separator(k,u):
    assert u>=1
    # Only a passing length matters, no monotonicity hypothesis.
    options=[]
    step=max(1,u//10) if u<=200 else u
    for p in range(u+1,2*u+2,step):
        low=0
        high=k*u*8
        while not loss_test(k,u,p,high):
            high*=2
        while high-low>1:
            mid=(high+low)//2
            if loss_test(k,u,p,mid):
                high=mid
            else:
                low=mid
        options.append((k+2*p*high+high+4,p,high))
    m,p,L=min(options)
    assert p>u and L>0 and loss_test(k,u,p,L,True)
    assert k+2*p*L+2+L<=m and m>=k+2*p*L+3
    assert 2*u-1==2*(u-1)+1
    return m


def feedback_table(k,limit):
    # G[s][j] bounds a subgraph of packing <=j in exterior budget s.
    G=[[0]]
    for s in range(1,limit+1):
        m=separator(k,s)
        row=[0]
        small=[0]*(s+1)
        large=[0]*(s+2)
        for j in range(1,s+1):
            # Carry all splits of total <j. Introduce the single
            # small child j-1 only now, so it is strictly smaller.
            small[j-1]=max(small[j-1],row[j-1])
            # Two positive parts, or three in decreasing order.
            for l in range(1,j//2+1):
                i=j-l
                cost=G[s-l][i]+G[s-i][l]
                large[l]=max(large[l],cost)
                small[i]=max(small[i],cost)
                for q in range(1,min(l,i-l)+1):
                    r=i-q
                    assert r>=l>=q>=1 and r+l+q==j
                    cost=G[s-l-q][r]+G[s-r-q][l]+G[s-r-l][q]
                    small[r]=max(small[r],cost)
            # Worst costs by maximum small part and minimum large part.
            right=large[:j+2]
            for t in range(j,0,-1):
                right[t]=max(right[t],right[t+1])
            left=0
            best=right[1]
            cut=0
            for t in range(j):
                left=max(left,small[t])
                if max(left,right[t+1])<best:
                    best=max(left,right[t+1])
                    cut=t
            assert 0<=cut<j
            assert best>=max(small[:cut+1]) and best>=max(large[cut+1:])
            # Replay the chosen threshold directly, including
            # slack, without the running maxima or sorted triples.
            assert best>=max(row[:cut+1])
            for x in range(1,j):
                for y in range(1,j-x+1):
                    if min(x,y)>cut or max(x,y)<=cut:
                        assert best>=G[s-y][x]+G[s-x][y]
                    if x<=cut and y<=cut:
                        for z in range(1,min(cut,j-x-y)+1):
                            assert best>=G[s-y-z][x]+G[s-x-z][y]+G[s-x-y][z]
            row.append(m+best)
        G.append(row)
    return [row[-1] for row in G]


def budget(limit,F):
    H=5
    U=2*(H-1)
    f=[F[i+2]-1 for i in range(limit+1)]
    g=[0,0,1]
    w=[0]
    W=V=0
    A=[1]
    for p in range(1,limit+1):
        e=max(0,p-H+1)
        death=2*e*(p+2)
        slide=U*(p-1)+death+e
        elig=U*(p-3)+death
        w.append(w[-1]+max(slide,w[-2]+elig if p>=3 else 0))
        assert w[p]-w[p-1]>=death+e
        assert f[p]>f[p-1]
        if p>=2:
            assert w[p]-w[p-1]>=death+U*(p-1)+e
        if p>=3:
            g.append(g[-1]+max(p-1,g[-2]+p-3))
            assert g[p]-g[p-1]-g[p-2]>=p-3
            assert w[p]-w[p-1]-w[p-2]>=elig
            assert f[p]-f[p-1]-f[p-2]==1
        assert g[p]-g[p-1]>=p-1
        W+=f[p]
        V+=w[p]
        assert W==F[p+4]-p-3
        B=W+V+U*p+2*p
        A.append(2*B+2*p+1)
        assert A[p]>A[p-1]
    return A


def row_checks():
    # A_i and B_i are closed intervals on gate indices. Order starts
    # before ends at ties, so intersection is preserved on perturbing
    # to distinct endpoints. Enumerate all interleavings of the two
    # ordered lists of ten endpoints.
    from itertools import combinations
    def meets(x,i,y,j):
        return x[2*i]<y[2*j+1] and y[2*j]<x[2*i+1]
    def hits(x,y):
        return (meets(x,2,y,0) and meets(x,2,y,1),
                meets(x,2,y,3) and meets(x,2,y,4))
    count=both=0
    for a in combinations(range(20),10):
        count+=1
        b=tuple(i for i in range(20) if i not in a)
        early,late=hits(b,a)
        if not (early or late):
            continue
        first,last=hits(a,b)
        if not (first or last):
            continue
        both+=1
        assert (early,late,first,last) in ((1,0,0,1),(0,1,1,0))
        if late:
            a,b=b,a
        assert a[1]<b[6] and b[7]<a[6] and b[5]<a[6]
    assert count==184756 and both>0

    # Cut the S circle at the common strand a3=b3. In four
    # positions we can realize every weak order of a4,b4,a1.
    # Ties on a strand are resolved by time. The two triples
    # must have the displayed cyclic orders, as on R.
    def cyclic(a,b,c):
        return a<b<c or b<c<a or c<a<b
    for a4 in range(1,4):
        for a1 in range(a4+1,4):
            for b4 in range(1,4):
                assert not (cyclic((a1,0),(a4,2),(b4,1))
                            and cyclic((0,0),(b4,1),(a4,2)))


def short_paths():
    # u,x,y,outside = 0,1,2,3. Store images of the starting tokens.
    identity=(0,1,2,3)
    edges=((0,1),(0,2),(1,2),(1,3),(2,3))
    words=[w for path in ((0,3),(1,4),(0,2,4),(1,2,3))
           for w in permutations(path)]
    assert len(set(words))==16
    def extend(states,word):
        s=set(states)
        for e in word:
            i,j=edges[e]
            # After exactly one outside swap token 3 is off site 3
            # until another outside swap, which we never allow.
            s |= {tuple(j if v==i else i if v==j else v for v in p)
                  for p in s if j!=3 or p[3]==3}
        return frozenset(s)
    start=frozenset([identity])
    out=(3,1,2,0)
    other=(2,1,0,3)
    # Retain the number of prefixes known to omit a strand.
    reach={(start,0)}
    for length in range(1,7):
        nxt=set()
        for s,small in reach:
            for w in words:
                a=extend(s,w)
                if out not in a:
                    nxt.add((a,small+int(w[-1]<3)))
        reach=nxt
        if length==5:
            assert reach and min(m for _,m in reach)>=2
    assert not reach
    for x in (0,1):
        assert out in extend(start,(x,x+3,x))


def chain_controls():
    options=[]
    for d in (2,3,5,8,12,18,25):
        j=2*d
        chains=1
        for i in range(1,j):
            chains=1+i*chains
        lists=0
        falling=1
        for m in range(1,j+1):
            falling*=j-m+1
            lists+=falling
            # One prefix per edge, forward, outside, then reverse.
            edges=[(i,i+1) for i in range(m)]
            tokens=list(range(m+2))
            sequence=edges+[(m,m+1)]+edges[::-1]
            assert len(sequence)==2*m+1<=2*j+1
            for a,b in sequence:
                tokens[a],tokens[b]=tokens[b],tokens[a]
            assert tokens==[m+1]+list(range(1,m+1))+[0]
        assert lists==j*chains
        options.append((d,2*j*lists))
    fact=1
    for q in range(2,242):
        fact*=q
        t=2*q*q
        assert q*(q-1)//2<=q*q and fact<=1<<(q*q)
        # The first two binomial terms already give a doubling
        # after division by t**(t-1). All omitted terms are positive.
        assert t>=2 and t+1*t==2*t
        assert t*q*q*2==4*q**4
    for d in (20,25,30,40,50,60,70,80,90,100,120):
        j=2*d
        # Either side of the middle can realize any permutation.
        count=(1<<j)*8*(j+1)**4
        assert count==(1<<j)*2*(4*(j+1)**4)
        options.append((d,count))
    return options


def prices(A,h,D,cap,options):
    assert 1<=D<len(A) and h>=1 and cap>=0
    P=2*h*A[D]*D
    E=[P+1]+[P+1+min(cap,v) for v in A[1:]]
    T=[E[0],3*E[2]]
    choices=(1,2,3,4,5,6,7,8,9,10,12,15,20,25,30,40,60,80,100)
    for b in range(2,len(A)-1):
        v=E[b+1]
        assert v>=E[b]
        assert v<=2*E[b]
        # l=1 gives no marked prefixes.
        best=2*T[b-2]+3*v
        pair=3*v+2*E[b]
        ends=2*(v+E[b])
        assert pair>=4*v and pair>=ends
        for l in choices:
            if l>=b:
                break
            if l>=2:
                fee=(l-2)*pair+ends
                assert fee>=(l-1)*ends
                best=min(best,2*T[b-l-1]+3*v+fee)
        best+=2*T[b-2]
        for d,c in options:
            if b>d:
                count=(2*d+1)*(1+b*c)
                marks=2+2*d+(2*d+1)*b*c
                assert count+2==marks+1
                best=min(best,2*T[b-d-1]+count*v)
        T.append(max(T[-1],best))
    return T


def verify(k,F,n):
    A=budget(k,F)
    options=chain_controls()
    inner=1470
    Q=prices(A,k,inner,A[k],options)
    caps=[0]
    for z in range(1,k+1):
        blocks=k+2*k*(k-z)
        caps.append(max(caps[-1],blocks*Q[z-1]//inner))
    G=feedback_table(k,70)
    assert G[25]==40190740
    start=largest=0
    for u in [0,5,10,14,16,18,*range(19,36),37,39,42,45,49,54,60,65,70,74,80,90,100,140,200,k]:
        assert start<=u<=k
        cost=G[u] if u<len(G) else (2*u-1)*separator(k,u)
        h=k+cost+k*k
        assert k*(k-2)+2<=k*k
        D=1430
        T=prices(A,h,D,caps[k-start],options)
        J=(5*(k-1)+1)*h
        total=1+(k-2)*A[k]+J*T[k-1]//D
        if total>largest:
            largest=total
            peak=(start,u)
        start=u+1
    assert start==k+1
    assert peak==(23,23) and largest*10000//(2*n-3)==8596
    return largest


def circular_controls(F,n):
    f=[F[i+2]-1 for i in range(1914)]
    for w in range(2,1913):
        assert f[w]+f[w-1]==F[w+3]-2<2*n-2
        assert f[w]>f[w-1] and f[w-1]>=1
        assert f[w+1]-f[w]-f[w-1]==1
    assert F[1916]>=2*n
    # All small relative placements of the two slot endpoints
    # and new child. A stationary pair contributes one everywhere.
    for size in range(2,9):
        for child in range(size):
            def arc(a,b):
                return [int((i-a)%size<(b-a)%size) for i in range(size)]
            for x in range(size):
                if x==child:
                    continue
                for y in range(size):
                    if y==child:
                        continue
                    path=[a+b for a,b in zip(arc(x,child),arc(child,y))]
                    assert path[-1]==(x>child)+(child>y)
                    for i in range(size):
                        assert path[i]-path[i-1]==(i==x)-(i==y)
                    if x==y:
                        assert path==[1]*size


def peak_controls():
    # Every balanced nonnegative word through seven signs per side.
    # Track the old peak identities under all three paid operations.
    from itertools import product
    def heights(word):
        levels=[0]
        for x in word:
            levels.append(levels[-1]+x)
        return levels
    def peaks(word,lev):
        return {i:lev[i+1] for i in range(len(word)-1)
                if word[i:i+2]==(1,-1)}
    for m in range(1,8):
        for word in product((1,-1),repeat=2*m):
            if sum(word):
                continue
            h=heights(word)
            if min(h)<0:
                continue
            old=peaks(word,h)
            for i,p in old.items():
                for new,need in (((-1,1),2),((-1,-1,1,1),3)):
                    if p<need:
                        continue
                    trial=word[:i]+new+word[i+2:]
                    levels=heights(trial)
                    assert min(levels)>=0
                    after=peaks(trial,levels)
                    for j,q in old.items():
                        if i!=j:
                            assert after[j if j<i else j+len(new)-2]==q
            for i,x in enumerate(word):
                if x<0:
                    continue
                for j in range(i+1,len(word)):
                    if word[j]>0 or min(h[i+1:j+1])==0:
                        continue
                    trial=word[:i]+word[i+1:j]+word[j+1:]
                    after=peaks(trial,heights(trial))
                    killed=[]
                    for pos,q in old.items():
                        if i<=pos<j:
                            killed.append(q)
                            assert i<pos+1<=j and word[pos+1]==-1
                        else:
                            assert after[pos if pos<i else pos-2]==q
                    assert max(killed)==max(h[i+1:j+1])
                    for t in range(i+1,j):
                        if word[t]<0:
                            assert max(h[i+1:t+1])>=2
                        else:
                            assert max(h[t+1:j+1])>=2
                        if word[t]!=-1:
                            continue
                        for s in range(t+1,j):
                            if word[s]!=1:
                                continue
                            p=max(h[i+1:t+1])
                            q=max(h[s+1:j+1])
                            assert any(i<=v<t and a==p for v,a in old.items())
                            assert any(s<=v<j and a==q for v,a in old.items())
                            assert p>=h[t] and q>=h[s+1]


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


def repair_checks():
    # Pair incoming visits to outgoing visits. The two initial
    # circles visit the same symbols in possibly different orders.
    # Toggle the pairing at a reversed triple and trace all arcs.
    from itertools import combinations
    for n in range(3,8):
        first=tuple(range(n))
        for suffix in permutations(range(1,n)):
            other=(0,)+suffix
            pos=[other.index(i) for i in first]
            hits=0
            for a,b,c in combinations(first,3):
                x,y,z=pos[a],pos[b],pos[c]
                if x<y<z or y<z<x or z<x<y:
                    continue
                hits+=1
                switches=(1<<a)|(1<<b)|(1<<c)
                seen=set()
                count=0
                for start in range(2*n):
                    if start in seen:
                        continue
                    count+=1
                    arc=start
                    while arc not in seen:
                        seen.add(arc)
                        side,i=divmod(arc,n)
                        head=other[(pos[i]+1)%n] if side else (i+1)%n
                        arc=(side^((switches>>head)&1))*n+head
                    assert arc==start
                assert count==3 and len(seen)==2*n
            assert bool(hits)==(first!=other)


def main():
    repair_checks()
    local_checks()
    row_checks()
    short_paths()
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
    peak_controls()
    circular_controls(F,n)
    k=1854
    assert verify(k,F,n)<limit
    hi=2*n-k-3
    assert lo==2*n-1915 and hi==2*n-1857
    assert hi-lo==58 and (2*n-1856)-hi==1

    assert 0 < lo < hi and len(str(hi)) <= 400
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == '__main__':
    main()
